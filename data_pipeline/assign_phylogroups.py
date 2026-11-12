#!/usr/bin/env python3
"""
assign_phylogroups.py - Clermont phylogroup for each dereplicated genome.

Runs ezclermont over the nucleotide assemblies and writes one table that
joins to the tree tips:

  results/phylogroups.tsv   accession, label, phylogroup

The label column matters. Tree tips are strain names, not accessions,
and extract_genes.py appends the accession to names that repeat (several
assemblies are called K-12), so the join has to be on the same label the
extraction produced. This script reuses that function rather than
rebuilding the rule.

Phylogroups are A, B1, B2, C, D, E, F and G, plus cryptic clades and
"Unknown" when the quadruplex result is ambiguous.

Usage:
  python data_pipeline/assign_phylogroups.py              # all representatives
  python data_pipeline/assign_phylogroups.py --limit 5    # try a few first
  python data_pipeline/assign_phylogroups.py --show       # print raw output
"""

import argparse
import csv
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))

DATA = ROOT / "data" / "ecoli" / "ncbi_dataset" / "data"
REPS = ROOT / "panels" / "representatives.txt"
STRAIN_MAP = ROOT / "data" / "strain_map.tsv"
OUT = ROOT / "results" / "phylogroups.tsv"

# ezclermont writes the call to stdout and its logging to stderr. The
# call line ends with the phylogroup, e.g. "GCF_000005845.2\tA".
GROUP_RE = re.compile(r"\b(A|B1|B2|C|D|E|F|G|cryptic|Unknown|U/x|EC_control)\b")


def clean(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_")


def labels_for(accessions):
    """accession -> unique label, the same rule extract_genes.py uses."""
    from collections import Counter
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
    return {a: (a if not names.get(a)
                else names[a] if counts[names[a]] == 1
                else f"{names[a]}_{a}")
            for a in accessions}


def genome_path(acc):
    d = DATA / acc
    hits = sorted(d.glob("*_genomic.fna")) if d.is_dir() else []
    return hits[0] if hits else None


def run_ezclermont(fna, show=False):
    """Return the phylogroup string, or None if it could not be parsed."""
    proc = subprocess.run(["ezclermont", str(fna)],
                          capture_output=True, text=True)
    blob = (proc.stdout or "") + "\n" + (proc.stderr or "")
    if show:
        print(f"--- raw output for {fna.name} (exit {proc.returncode})")
        print(blob.strip() or "(empty)")
        print("---")
    # the call is the last stdout line; fall back to scanning everything
    for line in reversed([l for l in (proc.stdout or "").splitlines() if l.strip()]):
        parts = line.rstrip().split("\t")
        if len(parts) >= 2 and GROUP_RE.fullmatch(parts[-1].strip()):
            return parts[-1].strip()
    m = GROUP_RE.search(blob)
    return m.group(1) if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0,
                    help="only the first N genomes, for a trial run")
    ap.add_argument("--show", action="store_true",
                    help="print ezclermont's raw output for each genome")
    args = ap.parse_args()

    if not REPS.exists():
        sys.exit(f"not found: {REPS}")
    accs = [l.strip() for l in open(REPS) if l.strip()]
    if args.limit:
        accs = accs[:args.limit]
    labels = labels_for(accs)
    OUT.parent.mkdir(exist_ok=True)

    rows, counts, failed = [], {}, []
    for i, acc in enumerate(accs, 1):
        fna = genome_path(acc)
        if fna is None:
            failed.append((acc, "no *_genomic.fna"))
            continue
        group = run_ezclermont(fna, show=args.show)
        if group is None:
            failed.append((acc, "could not parse ezclermont output"))
            group = "Unknown"
        rows.append((acc, labels[acc], group))
        counts[group] = counts.get(group, 0) + 1
        if i % 25 == 0:
            print(f"  ... {i}/{len(accs)}", flush=True)

    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["accession", "label", "phylogroup"])
        w.writerows(rows)

    print(f"\n{len(rows)} genomes typed -> {OUT.relative_to(ROOT)}\n")
    for g, n in sorted(counts.items(), key=lambda kv: -kv[1]):
        print(f"  {g:<10}{n:>5}  {100 * n / len(rows):>5.1f}%")
    if failed:
        print(f"\n{len(failed)} failed:")
        for acc, why in failed[:10]:
            print(f"  {acc}: {why}")
        if len(failed) > 10:
            print(f"  ... and {len(failed) - 10} more")
        print("\nRun with --show --limit 1 to see what ezclermont actually prints.")


if __name__ == "__main__":
    main()