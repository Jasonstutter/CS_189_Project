"""
Pull each target gene's protein out of every strain's annotation.

See "Choosing one protein per strain" in the README for how candidates are
picked, and "Results" for the status codes in gene_status.tsv.
"""

import csv
import re
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data/ecoli/ncbi_dataset/data"
STRAIN_MAP = ROOT / "data/strain_map.tsv"
REPS = ROOT / "panels/representatives.txt"
REFERENCES = ROOT / "panels/reference_proteins.faa"
GENE_DIR = ROOT / "genes"
STATUS = ROOT / "results/gene_status.tsv"
CANDIDATES = ROOT / "results/gene_candidates.tsv"

REFERENCE_ASSEMBLY = "GCF_000801205.1"   # E. coli K-12 substr. MG1655
MAX_EVALUE = 1e-5         # weaker BLAST hits do not count
FAMILY_MIN_IDENT = 35.0   # percent identity to the reference
FAMILY_MIN_COV = 0.8      # fraction of the reference covered by the hit

# For each gene: the gene symbols to accept, and patterns for the product
# description (case-insensitive), used when a protein has no gene symbol.
# Keep the patterns specific: a loose one will grab a paralog.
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
    # Targets T4's glucosylated hydroxymethylcytosine, so directly anti-T4.
    "gmrSD": {
        "names": ["gmrS", "gmrD", "gmrSD"],
        "products": [r"GmrSD restriction endonuclease"],
    },
}
GENES = list(TARGETS)

# Gene symbol in lower case -> target gene, for example "rfac" -> "waaC"
SYMBOLS = {}
for gene, spec in TARGETS.items():
    for name in spec["names"]:
        SYMBOLS[name.lower()] = gene


def gene_from_product(product):
    """The target gene whose product pattern matches, or None."""
    for gene, spec in TARGETS.items():
        for pattern in spec["products"]:
            if re.search(pattern, product, re.IGNORECASE):
                return gene
    return None


def parse_attributes(text):
    """Turn a GFF attribute column 'ID=x;gene=ompC;...' into a dict."""
    attrs = {}
    for item in text.strip().split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attrs[key] = value
    return attrs


def find_candidates(gff_path):
    """Find the CDS entries in one GFF file that look like a target gene.

    Returns (hits, annotated):
      hits       gene -> list of (start, protein_id, how)
      annotated  genes with an annotation of their own, which tells a
                 pseudogene (annotated, no protein) from a missing gene
    """
    hits = {}
    annotated = set()
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            kind = fields[2]
            start = int(fields[3])
            attrs = parse_attributes(fields[8])
            gene = SYMBOLS.get(attrs.get("gene", "").lower())

            if kind == "gene":
                if gene:
                    annotated.add(gene)
                continue
            if kind != "CDS":
                continue

            how = "ok"
            if gene is None:
                gene = gene_from_product(attrs.get("product", ""))
                how = "ok:prod"
            if gene is None:
                continue

            if "protein_id" not in attrs:
                annotated.add(gene)
                continue
            hits.setdefault(gene, []).append((start, attrs["protein_id"], how))
    return hits, annotated


def read_proteins(path):
    """protein accession -> sequence"""
    return {rec.id: str(rec.seq) for rec in SeqIO.parse(path, "fasta")}


def write_fasta(path, records):
    """Write (header, sequence) pairs, 60 letters per line."""
    with open(path, "w") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def clean_name(name):
    """Make a strain name safe for FASTA headers and tree files."""
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("_")


def strain_labels(accessions):
    """assembly accession -> unique label for FASTA headers and tree tips.

    The label is the strain name. Names that repeat (several assemblies
    are called K-12) get the accession added, and assemblies without a
    name use the accession.
    """
    names = {}
    with open(STRAIN_MAP) as fh:
        next(fh)  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[1].strip():
                names[parts[0]] = clean_name(parts[1])

    counts = Counter(names[acc] for acc in accessions if acc in names)
    labels = {}
    for acc in accessions:
        name = names.get(acc)
        if not name:
            labels[acc] = acc
        elif counts[name] == 1:
            labels[acc] = name
        else:
            labels[acc] = f"{name}_{acc}"
    return labels


def pick_references(candidates):
    """gene -> reference protein sequence."""
    refs = {}

    # The K-12 MG1655 protein, found by its gene symbol
    ref_dir = DATA / REFERENCE_ASSEMBLY
    hits, _ = find_candidates(ref_dir / "genomic.gff")
    proteins = read_proteins(ref_dir / "protein.faa")
    for gene, gene_hits in hits.items():
        for start, protein_id, how in sorted(gene_hits):
            if how == "ok" and protein_id in proteins:
                refs[gene] = proteins[protein_id]
                break

    # Genes MG1655 lacks: the most common protein among strains with a
    # single candidate, since those are the least ambiguous
    for gene in GENES:
        if gene in refs:
            continue
        counts = Counter()
        for per_gene in candidates.values():
            cands = per_gene.get(gene, [])
            if len(cands) == 1:
                counts[cands[0][3]] += 1
        if counts:
            refs[gene] = counts.most_common(1)[0][0]
            print(f"  {gene}: not in the reference genome, using the most "
                  f"common single-copy protein as reference")
    return refs


def blast_against_references(candidates, refs):
    """BLAST every candidate against the reference proteins.

    Returns (strain, gene, i) -> (percent identity, coverage of the
    reference, bitscore) for the i-th candidate of a gene, when it has a
    significant hit to that gene's reference.
    """
    keys = []
    queries = []
    for strain, per_gene in candidates.items():
        for gene, cands in per_gene.items():
            for i, cand in enumerate(cands):
                queries.append((f"q{len(keys)}", cand[3]))
                keys.append((strain, gene, i))

    with tempfile.TemporaryDirectory() as tmp:
        write_fasta(f"{tmp}/refs.faa", sorted(refs.items()))
        write_fasta(f"{tmp}/query.faa", queries)
        subprocess.run(["makeblastdb", "-in", f"{tmp}/refs.faa",
                        "-dbtype", "prot", "-out", f"{tmp}/refs"],
                       check=True, capture_output=True)
        result = subprocess.run(
            ["blastp", "-query", f"{tmp}/query.faa", "-db", f"{tmp}/refs",
             "-evalue", str(MAX_EVALUE), "-max_hsps", "1",
             "-outfmt", "6 qseqid sseqid pident length slen bitscore"],
            check=True, capture_output=True, text=True)

    scores = {}
    for line in result.stdout.splitlines():
        query, ref_gene, pident, length, ref_length, bitscore = line.split("\t")
        key = keys[int(query[1:])]
        # skip hits to a different gene's reference
        if ref_gene == key[1]:
            scores[key] = (float(pident), int(length) / int(ref_length),
                           float(bitscore))
    return scores


def main():
    reps = set(REPS.read_text().split())
    dirs = sorted(d for d in DATA.iterdir() if d.name in reps)
    print(f"{len(dirs)} representative genomes")
    labels = strain_labels([d.name for d in dirs])

    # Step 1: every candidate protein per strain and gene
    strains = []
    candidates = {}   # strain -> gene -> list of (start, protein_id, how, seq)
    annotated = {}    # strain -> set of genes annotated in that strain
    for d in dirs:
        strain = labels[d.name]
        strains.append(strain)
        hits, annotated[strain] = find_candidates(d / "genomic.gff")
        proteins = read_proteins(d / "protein.faa")
        candidates[strain] = {}
        for gene, gene_hits in hits.items():
            candidates[strain][gene] = [
                (start, protein_id, how, proteins[protein_id])
                for start, protein_id, how in sorted(gene_hits)
                if protein_id in proteins]

    # Step 2: compare the candidates with the references
    refs = pick_references(candidates)
    write_fasta(REFERENCES, sorted(refs.items()))
    scores = blast_against_references(candidates, refs)

    # Step 3: keep the closest candidate if it is the same family
    status = {}                          # (strain, gene) -> status
    collected = {gene: [] for gene in GENES}
    candidate_rows = []
    for strain in strains:
        for gene in GENES:
            cands = candidates[strain].get(gene, [])
            homologs = []
            for i, cand in enumerate(cands):
                if (strain, gene, i) in scores:
                    homologs.append((scores[(strain, gene, i)], cand))

            if not homologs:
                if gene in annotated[strain]:
                    status[(strain, gene)] = "pseudo"
                elif cands:
                    status[(strain, gene)] = "other"
                else:
                    status[(strain, gene)] = "-"
                continue

            # highest bitscore; ties go to a gene symbol, then the first position
            best = max(homologs,
                       key=lambda h: (h[0][2], h[1][2] == "ok", -h[1][0]))
            (pident, coverage, bitscore), (start, protein_id, how, seq) = best
            same_family = (pident >= FAMILY_MIN_IDENT
                           and coverage >= FAMILY_MIN_COV)
            if same_family:
                collected[gene].append((f"{strain}|{gene}", seq))
                status[(strain, gene)] = how
            else:
                status[(strain, gene)] = "other"
            candidate_rows.append([strain, gene, len(homologs), protein_id, how,
                                   f"{pident:.1f}", f"{coverage:.2f}",
                                   f"{bitscore:.0f}",
                                   "yes" if same_family else "no"])

    # Write the outputs
    for gene, records in collected.items():
        if records:
            write_fasta(GENE_DIR / f"{gene}.faa", records)

    write_tsv(CANDIDATES,
              ["strain", "gene", "n_candidates", "protein_id", "how",
               "pident_ref", "coverage_ref", "bitscore", "same_family"],
              candidate_rows)
    write_tsv(STATUS, ["strain"] + GENES,
              [[s] + [status[(s, g)] for g in GENES] for s in strains])

    # Summary
    n = len(strains)
    print(f"\n{'gene':<8}{'found':>8}{'pct':>8}{'other':>8}{'pseudo':>8}"
          f"{'absent':>8}")
    for gene in GENES:
        values = [status[(s, gene)] for s in strains]
        found = values.count("ok") + values.count("ok:prod")
        print(f"{gene:<8}{found:>8}{100 * found / n:>7.1f}%"
              f"{values.count('other'):>8}{values.count('pseudo'):>8}"
              f"{values.count('-'):>8}")


if __name__ == "__main__":
    main()
