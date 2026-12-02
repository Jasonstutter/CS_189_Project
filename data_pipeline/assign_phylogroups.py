"""Assign each representative genome its Clermont phylogroup with ezclermont."""

import csv
import re
import subprocess
from collections import Counter
from pathlib import Path

from extract_genes import strain_labels

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data/ecoli/ncbi_dataset/data"
REPS = ROOT / "panels/representatives.txt"
OUT = ROOT / "results/phylogroups.tsv"

GROUP_RE = re.compile(r"\b(A|B1|B2|C|D|E|F|G|cryptic|Unknown|U/x|EC_control)\b")


def run_ezclermont(fna):
    """Return the phylogroup ezclermont calls for one genome."""
    result = subprocess.run(["ezclermont", str(fna)],
                            capture_output=True, text=True)
    # The call is the last line of the output, e.g. "GCF_000005845.2<tab>A"
    for line in reversed(result.stdout.splitlines()):
        parts = line.rstrip().split("\t")
        if len(parts) >= 2 and GROUP_RE.fullmatch(parts[-1].strip()):
            return parts[-1].strip()
    # Otherwise look for a phylogroup anywhere in the output
    match = GROUP_RE.search(result.stdout + "\n" + result.stderr)
    if match:
        return match.group(1)
    return "Unknown"


def main():
    accessions = REPS.read_text().split()
    labels = strain_labels(accessions)

    rows = []
    for i, acc in enumerate(accessions, start=1):
        fna = sorted((DATA / acc).glob("*_genomic.fna"))[0]
        rows.append([acc, labels[acc], run_ezclermont(fna)])
        if i % 25 == 0:
            print(f"  ... {i}/{len(accessions)}", flush=True)

    with open(OUT, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["accession", "label", "phylogroup"])
        writer.writerows(rows)

    print(f"\n{len(rows)} genomes typed -> {OUT.relative_to(ROOT)}\n")
    counts = Counter(row[2] for row in rows)
    for group, n in counts.most_common():
        print(f"  {group:<10}{n:>5}  {100 * n / len(rows):>5.1f}%")


if __name__ == "__main__":
    main()
