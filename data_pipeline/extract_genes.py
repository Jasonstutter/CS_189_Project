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

Each strain contributes at most one sequence per gene. Outcomes recorded
in results/gene_status.tsv, which doubles as a gene presence/absence matrix:

  ok        found by gene symbol
  ok:prod   found by product description only
  pseudo    gene annotated but has no protein (pseudogene)
  -         not found

Usage:  python data_pipeline/extract_genes.py
"""

import re
import csv
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data/ecoli/ncbi_dataset/data"
STRAIN_MAP = ROOT / "data/strain_map.tsv"
OUTDIR = ROOT / "genes"
STATUS = ROOT / "results/gene_status.tsv"
REPS = ROOT / "panels/representatives.txt"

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

    status, multi = {}, {}
    collected = {g: [] for g in GENES}
    strains = []

    for d in dirs:
        gff, faa = d / "genomic.gff", d / "protein.faa"
        if not gff.exists() or not faa.exists():
            print(f"skip {d.name}: missing genomic.gff or protein.faa")
            continue

        strain = labels[d.name]
        strains.append(strain)
        if len(strains) % 100 == 0:
            print(f"  ... {len(strains)}", flush=True)

        hits, genes_seen = scan_strain(gff)
        proteins = read_fasta(faa)

        for g in GENES:
            cands = sorted(hits.get(g, []))
            cands.sort(key=lambda c: 0 if c[2] == "ok" else 1)   # symbol first
            cands = [c for c in cands if c[1] in proteins]

            if not cands:
                status[(strain, g)] = "pseudo" if g in genes_seen else "-"
                continue

            _, pid, how = cands[0]
            if len(cands) > 1:
                multi[g] = multi.get(g, 0) + 1
            collected[g].append((f"{strain}|{g}", proteins[pid]))
            status[(strain, g)] = how

    # one FASTA per gene
    for g, recs in collected.items():
        path = OUTDIR / f"{g}.faa"
        if not recs:
            if path.exists():
                path.unlink()            # no stale file from a past run
            continue
        with open(path, "w") as fh:
            for header, seq in recs:
                fh.write(f">{header}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")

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
          f"{'product':>9}{'pseudo':>8}{'absent':>8}")
    for g in GENES:
        v = [status[(s, g)] for s in strains]
        found = sum(x.startswith("ok") for x in v)
        print(f"{g:<8}{found:>6}/{n:<5}{100 * found / n:>7.1f}%"
              f"{v.count('ok'):>9}{v.count('ok:prod'):>9}"
              f"{v.count('pseudo'):>8}{v.count('-'):>8}")

    # one strain must never appear twice in a gene's FASTA
    dupes = False
    for g, recs in collected.items():
        seen = [h.split("|")[0] for h, _ in recs]
        d = {s for s in seen if seen.count(s) > 1}
        if d:
            dupes = True
            print(f"\nERROR {g}.faa has repeated strains: {sorted(d)[:5]}")
    if multi:
        print("\nmultiple candidates, kept the first:")
        for g, k in sorted(multi.items()):
            print(f"  {g}: {k} strains")
    if not dupes:
        print(f"\nwrote {OUTDIR}/ and {STATUS}")


if __name__ == "__main__":
    main()