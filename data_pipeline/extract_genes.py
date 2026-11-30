#!/usr/bin/env python3
"""
extract_genes.py - pull target proteins out of each strain's annotation.

Reads the RefSeq panel downloaded by download_data_v2.sh, restricted to
the dereplicated representatives in panels/representatives.txt, and
writes one protein FASTA per target gene, ready for MAFFT.

Genes are matched in two passes, because NCBI's annotation pipeline only
assigns a gene symbol when it is confident:

  1. gene symbol in the GFF (gene=ompC), including historical synonyms
     such as rfaC for waaC
  2. product description (product=porin OmpC), for genes the pipeline
     left unnamed

Each strain contributes at most one sequence per gene. Many strains have
several candidates for a gene: related copies (paralogs) such as the
extra OmpC-family porins, or a second type I restriction system. A tree
needs the same gene (the ortholog) from every strain, so every candidate
is compared with BLAST to a reference protein and the closest one is kept.
Candidates with no significant similarity to the reference (for example
gmhB caught by the hldE product pattern) are discarded.

References come from K-12 MG1655 (REFERENCE_ASSEMBLY), the best studied
E. coli strain and the one T4 biology was worked out in. It is in the
download but not a representative, so it does not enter the trees. For
genes MG1655 lacks (gmrSD) the reference is the protein seen most often
in strains with a single candidate. References are written to
panels/reference_proteins.faa.

Outcomes recorded in results/gene_status.tsv, which doubles as a gene
presence/absence matrix:

  ok        found by gene symbol, same family as the reference
  ok:prod   found by product description only, same family
  other     annotated as this gene, but only a distant relative of the
            reference (another restriction family) or not similar at all
  pseudo    gene annotated but has no protein (pseudogene)
  -         not found

Only ok and ok:prod sequences go into genes/<gene>.faa.

results/gene_candidates.tsv has one row per strain and gene with a
BLAST hit: how many candidates there were, which was kept, its percent
identity and coverage against the reference, and whether it counts as
the same family (FAMILY_MIN_IDENT, FAMILY_MIN_COV).

Usage:  python data_pipeline/extract_genes.py
"""

import re
import csv
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data/ecoli/ncbi_dataset/data"
STRAIN_MAP = ROOT / "data/strain_map.tsv"
OUTDIR = ROOT / "genes"
STATUS = ROOT / "results/gene_status.tsv"
CANDIDATES = ROOT / "results/gene_candidates.tsv"
REFERENCES = ROOT / "panels/reference_proteins.faa"
REPS = ROOT / "panels/representatives.txt"

REFERENCE_ASSEMBLY = "GCF_000801205.1"   # E. coli K-12 substr. MG1655
MAX_EVALUE = 1e-5    # weaker BLAST hits are not counted as the gene

# "Same family as the reference". For the restriction genes, hits fall
# into two clear groups: 40-100% identity over the whole protein (the
# K-12 system and its variants), and 20-30% identity over about half of
# it (other restriction families that share one domain, such as the
# GTPase of McrB). The other families are not the same gene, so they are
# recorded as "other" and kept out of the gene FASTA files. The 40-50%
# hsdS group is EcoKI-family hsdS with different target recognition
# domains, so it is kept.
FAMILY_MIN_IDENT = 35.0   # percent identity to the reference
FAMILY_MIN_COV = 0.8      # aligned fraction of the reference

# Target genes. "names" are gene symbols to accept (first is canonical).
# "products" are case-insensitive regexes matched against product= when no
# symbol is present. Keep product patterns specific; a loose pattern will
# grab a paralog.
TARGETS = {
    "ompC": {
        "names": ["ompC"],
        "products": [r"^porin OmpC$", r"^outer membrane porin C$"],
    },
    "waaC": {
        "names": ["waaC", "rfaC"],
        "products": [r"lipopolysaccharide heptosyltransferase[ -]?I\b"],
    },
    "waaF": {
        "names": ["waaF", "rfaF"],
        "products": [r"lipopolysaccharide heptosyltransferase[ -]?II\b"],
    },
    "waaG": {
        "names": ["waaG", "rfaG"],
        "products": [r"glucosyltransferase I\b",
                     r"lipopolysaccharide.*glucosyltransferase"],
    },
    "hldE": {
        "names": ["hldE", "rfaE"],
        "products": [r"bifunctional protein HldE",
                     r"D-glycero-beta-D-manno-heptose"],
    },
    "wbbL": {
        "names": ["wbbL"],
        "products": [r"rhamnosyltransferase WbbL"],
    },
    "hsdS": {
        "names": ["hsdS"],
        "products": [r"restriction endonuclease subunit S",
                     r"type I restriction.*subunit S"],
    },
    "hsdM": {
        "names": ["hsdM"],
        "products": [r"type I restriction-modification system subunit M",
                     r"type I restriction.*methyltransferase"],
    },
    "hsdR": {
        "names": ["hsdR"],
        "products": [r"type I restriction enz[ym]*e subunit R",
                     r"type I site-specific deoxyribonuclease"],
    },
    "mcrB": {
        "names": ["mcrB"],
        "products": [r"5-methylcytosine.*McrB", r"\bMcrB\b"],
    },
    "mcrC": {
        "names": ["mcrC"],
        "products": [r"\bMcrC\b"],
    },
    "rnlA": {
        "names": ["rnlA", "yfjN"],
        "products": [r"\bRnlA\b", r"RNase LS"],
    },
    "lit": {
        "names": ["lit"],
        "products": [r"\bLit\b.*protease", r"late gene transcription"],
    },
    # Found while checking product names in CFT073; targets T4's
    # glucosylated hydroxymethylcytosine, so directly anti-T4.
    "gmrSD": {
        "names": ["gmrS", "gmrD", "gmrSD"],
        "products": [r"GmrSD restriction endonuclease"],
    },
}

GENES = list(TARGETS)
PRODUCT_RE = {g: [re.compile(p, re.I) for p in spec["products"]]
              for g, spec in TARGETS.items()}
SYMBOL = {n.lower(): g for g, spec in TARGETS.items() for n in spec["names"]}


def clean(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_")


def parse_attrs(field):
    out = {}
    for kv in field.strip().rstrip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
    return out


def read_fasta(path):
    """protein accession -> sequence, keyed on the first header token."""
    seqs, acc, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if acc:
                    seqs[acc] = "".join(buf)
                acc, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if acc:
        seqs[acc] = "".join(buf)
    return seqs


def labels_for(accessions):
    """assembly accession -> unique label.

    Strain names repeat across assemblies (several K-12, several
    O157:H7) and some are blank, so a bare strain name cannot key a
    FASTA header. Unique names are used as-is, repeated names get the
    accession appended, unnamed assemblies use the accession alone.

    Names come from strain_map.tsv rather than the downloaded
    assembly_data_report.jsonl: the download runs in batches, each batch
    zip ships its own report at the same path, and unzip -o leaves only
    the last batch's copy.
    """
    names = {}
    if STRAIN_MAP.exists():
        with open(STRAIN_MAP) as fh:
            next(fh, None)
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2 and p[0] and p[1].strip():
                    names[p[0]] = clean(p[1])
    else:
        print(f"warning: {STRAIN_MAP} missing, labelling by accession")

    counts = Counter(names[a] for a in accessions if a in names)
    out = {}
    for a in accessions:
        n = names.get(a)
        out[a] = a if not n else (n if counts[n] == 1 else f"{n}_{a}")
    return out


def scan_strain(gff_path):
    """Return (hits, genes_seen).

    hits: gene -> list of (start, protein_id, how) candidate CDS entries
    genes_seen: target genes with a gene-level feature present, used to
                tell a pseudogene from an absent gene
    """
    hits, genes_seen = {}, set()
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            kind, start, attrs = f[2], f[3], parse_attrs(f[8])

            target = SYMBOL.get(attrs.get("gene", "").lower())

            if kind == "gene":
                if target:
                    genes_seen.add(target)
                continue
            if kind != "CDS":
                continue

            how = None
            if target:
                how = "ok"
            else:
                product = attrs.get("product", "")
                if product:
                    for g, pats in PRODUCT_RE.items():
                        if any(p.search(product) for p in pats):
                            target, how = g, "ok:prod"
                            break
            if not target or not how:
                continue

            pid = attrs.get("protein_id")
            if not pid:
                genes_seen.add(target)       # annotated but non-coding
                continue

            try:
                pos = int(start)
            except ValueError:
                pos = 0
            hits.setdefault(target, []).append((pos, pid, how))
    return hits, genes_seen


def find_tool(name):
    path = shutil.which(name)
    if not path:
        sys.exit(f"Could not find {name} on PATH. Activate the conda "
                 f"environment (conda activate t4-conservation).")
    return path


def write_fasta(path, records):
    with open(path, "w") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def build_references(cands):
    """gene -> reference protein sequence.

    cands: strain -> gene -> list of (pos, pid, how, seq) for the panel,
    used as the fallback for genes the reference genome lacks.
    """
    refs = {}
    ref_dir = DATA / REFERENCE_ASSEMBLY
    if (ref_dir / "genomic.gff").exists():
        hits, _ = scan_strain(ref_dir / "genomic.gff")
        proteins = read_fasta(ref_dir / "protein.faa")
        for g, hs in hits.items():
            named = [h for h in sorted(hs) if h[2] == "ok" and h[1] in proteins]
            if named:
                refs[g] = proteins[named[0][1]]
    else:
        print(f"warning: reference genome {REFERENCE_ASSEMBLY} not found, "
              f"using the most common protein for every gene")

    for g in GENES:
        if g in refs:
            continue
        # strains with exactly one candidate are the least ambiguous
        single = Counter(c[0][3] for per in cands.values()
                         if len(c := per.get(g, [])) == 1)
        if single:
            refs[g] = single.most_common(1)[0][0]
            print(f"  {g}: not in reference genome, using the most common "
                  f"single-copy protein as reference")
    return refs


def blast_candidates(cands, refs):
    """BLAST every candidate against its gene's reference.

    Returns (strain, gene, index) -> (pident, ref_coverage, bitscore) for
    candidates with a significant hit to their own gene's reference.
    One blastp run for the whole panel, rather than one per strain.
    """
    blastp, makeblastdb = find_tool("blastp"), find_tool("makeblastdb")
    keys, queries = [], []
    for strain, per in cands.items():
        for g, cs in per.items():
            for i, c in enumerate(cs):
                queries.append((f"q{len(keys)}", c[3]))
                keys.append((strain, g, i))

    out = {}
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        write_fasta(tmp / "refs.faa", sorted(refs.items()))
        write_fasta(tmp / "query.faa", queries)
        subprocess.run([makeblastdb, "-in", str(tmp / "refs.faa"),
                        "-dbtype", "prot", "-out", str(tmp / "refs")],
                       check=True, capture_output=True)
        res = subprocess.run(
            [blastp, "-query", str(tmp / "query.faa"), "-db", str(tmp / "refs"),
             "-evalue", str(MAX_EVALUE), "-max_hsps", "1",
             "-outfmt", "6 qseqid sseqid pident length slen bitscore"],
            check=True, capture_output=True, text=True)

    for line in res.stdout.splitlines():
        q, ref_gene, pident, length, slen, bits = line.split("\t")
        key = keys[int(q[1:])]
        if ref_gene != key[1]:
            continue          # similar to a different target, not this one
        score = (float(pident), int(length) / int(slen), float(bits))
        if key not in out or score[2] > out[key][2]:
            out[key] = score
    return out


def main():
    if not DATA.is_dir():
        raise SystemExit(f"not found: {DATA} - run download_data_v2.sh first")

    OUTDIR.mkdir(exist_ok=True)
    dirs = sorted(p for p in DATA.iterdir() if p.is_dir())
    print(f"{len(dirs)} assembly directories")

    # Dereplication: keep one genome per near-identical cluster. NCBI's
    # complete-genome set contains large clonal groups from outbreak and
    # surveillance sequencing (the largest here is 65 genomes). Counting
    # them individually would weight every estimate by sequencing effort
    # and inflate any apparent gene-phylogeny correlation, since clonal
    # pairs share both. representatives.txt comes from derep.py.
    if REPS.exists():
        reps = {l.strip() for l in open(REPS) if l.strip()}
        before = len(dirs)
        dirs = [d for d in dirs if d.name in reps]
        print(f"dereplicated: {len(dirs)} of {before} genomes "
              f"({before - len(dirs)} clonal duplicates dropped)")
        missing = reps - {d.name for d in dirs}
        if missing:
            print(f"warning: {len(missing)} representatives have no "
                  f"assembly directory, e.g. {sorted(missing)[:3]}")
    else:
        print(f"warning: {REPS} missing, using all genomes without "
              "dereplication - run derep.py first")

    labels = labels_for([d.name for d in dirs])

    # pass 1: every candidate CDS per strain and gene
    cands, seen, strains = {}, {}, []
    for d in dirs:
        gff, faa = d / "genomic.gff", d / "protein.faa"
        if not gff.exists() or not faa.exists():
            print(f"skip {d.name}: missing genomic.gff or protein.faa")
            continue

        strain = labels[d.name]
        strains.append(strain)
        if len(strains) % 100 == 0:
            print(f"  ... {len(strains)}", flush=True)

        hits, seen[strain] = scan_strain(gff)
        proteins = read_fasta(faa)
        cands[strain] = {
            g: [(pos, pid, how, proteins[pid])
                for pos, pid, how in sorted(hs) if pid in proteins]
            for g, hs in hits.items()
        }

    # pass 2: compare candidates with the reference, keep the closest
    refs = build_references(cands)
    write_fasta(REFERENCES, sorted(refs.items()))
    scores = blast_candidates(cands, refs)

    status, multi, unrelated = {}, Counter(), Counter()
    collected = {g: [] for g in GENES}
    cand_rows = []
    for strain in strains:
        for g in GENES:
            cs = cands[strain].get(g, [])
            homologs = [(scores[(strain, g, i)], c) for i, c in enumerate(cs)
                        if (strain, g, i) in scores]
            unrelated[g] += len(cs) - len(homologs)
            if not homologs:
                if g in seen[strain]:
                    status[(strain, g)] = "pseudo"
                else:
                    status[(strain, g)] = "other" if cs else "-"
                continue
            # highest bitscore; ties go to a gene symbol, then position
            (pident, cov, bits), (_, pid, how, seq) = max(
                homologs, key=lambda h: (h[0][2], h[1][2] == "ok", -h[1][0]))
            if len(homologs) > 1:
                multi[g] += 1
            family = pident >= FAMILY_MIN_IDENT and cov >= FAMILY_MIN_COV
            if family:
                collected[g].append((f"{strain}|{g}", seq))
                status[(strain, g)] = how
            else:
                status[(strain, g)] = "other"
            cand_rows.append([strain, g, len(homologs), pid, how,
                              f"{pident:.1f}", f"{cov:.2f}", f"{bits:.0f}",
                              "yes" if family else "no"])

    with open(CANDIDATES, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["strain", "gene", "n_candidates", "protein_id", "how",
                    "pident_ref", "coverage_ref", "bitscore", "same_family"])
        w.writerows(cand_rows)

    # one FASTA per gene
    for g, recs in collected.items():
        path = OUTDIR / f"{g}.faa"
        if not recs:
            if path.exists():
                path.unlink()            # no stale file from a past run
            continue
        write_fasta(path, recs)

    # presence/absence matrix
    with open(STATUS, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["strain"] + GENES)
        for s in strains:
            w.writerow([s] + [status[(s, g)] for g in GENES])

    # report
    n = len(strains)
    print(f"\n{n} strains\n")
    print(f"{'gene':<8}{'found':>12}{'pct':>8}{'symbol':>9}"
          f"{'product':>9}{'other':>8}{'pseudo':>8}{'absent':>8}")
    for g in GENES:
        v = [status[(s, g)] for s in strains]
        found = sum(x.startswith("ok") for x in v)
        print(f"{g:<8}{found:>6}/{n:<5}{100 * found / n:>7.1f}%"
              f"{v.count('ok'):>9}{v.count('ok:prod'):>9}"
              f"{v.count('other'):>8}{v.count('pseudo'):>8}{v.count('-'):>8}")

    # one strain must never appear twice in a gene's FASTA
    dupes = False
    for g, recs in collected.items():
        seen = [h.split("|")[0] for h, _ in recs]
        d = {s for s in seen if seen.count(s) > 1}
        if d:
            dupes = True
            print(f"\nERROR {g}.faa has repeated strains: {sorted(d)[:5]}")
    if multi:
        print("\nmultiple candidates, kept the one closest to the reference:")
        for g, k in sorted(multi.items()):
            print(f"  {g}: {k} strains")
    if unrelated:
        print("\ncandidates discarded, no BLAST similarity to the reference:")
        for g, k in sorted(unrelated.items()):
            if k:
                print(f"  {g}: {k}")
    if not dupes:
        print(f"\nwrote {OUTDIR}/ and {STATUS}")


if __name__ == "__main__":
    main()