#!/usr/bin/env python3
"""
build_trees.py - build and draw a basic gene tree for each target gene.

For each gene, this script:

  1. reads genes/<gene>.faa (written by extract_genes.py)
  2. drops sequences whose length is far from the gene's median length,
     which are usually a different gene caught by the product patterns
     (for example gmhB recorded as hldE)
  3. optionally subsamples strains so the figure stays readable
  4. aligns the proteins with MAFFT
  5. builds an approximate maximum-likelihood tree with FastTree
  6. midpoint-roots the tree

Figures are drawn separately by plot_trees.py, so restyling a figure
does not mean recomputing an alignment.

Outputs, all in trees/:

  <gene>.input.faa   sequences that went into the alignment
  <gene>.aln.faa     MAFFT alignment
  <gene>.nwk         tree in Newick format (opens in iTOL, FigTree, etc.)

Every strain is used by default, because lineage_signal.py needs the
whole panel. Use --n for a smaller tree with readable labels.

Usage:
  python data_pipeline/build_trees.py                 # all genes, all strains
  python data_pipeline/build_trees.py waaC hldE       # chosen genes
  python data_pipeline/build_trees.py waaC --n 50     # 50 random strains
  python data_pipeline/build_trees.py waaC --n 50 --seed 7   # another 50
"""

import argparse
import random
import shutil
import statistics
import subprocess
import sys
from pathlib import Path

from Bio import Phylo, SeqIO

ROOT = Path(__file__).resolve().parent.parent
GENES = ROOT / "genes"
OUTDIR = ROOT / "trees"

MIN_SEQS = 20        # fewer strains say little about lineage (rnlA, wbbL)
LENGTH_TOLERANCE = 0.2  # keep sequences within 20% of the median length


def find_tool(*names):
    """Return the first of names found on PATH, or exit with a hint."""
    for name in names:
        path = shutil.which(name)
        if path:
            return path
    sys.exit(f"Could not find {' or '.join(names)} on PATH. Activate the "
             f"conda environment (conda activate t4-conservation) and, if "
             f"needed, run: conda env update -f environment.yaml")


def load_sequences(gene):
    """Read genes/<gene>.faa and relabel each record with its strain name.

    Headers look like '>536|hldE'; the tree only needs the strain part.
    """
    records = list(SeqIO.parse(GENES / f"{gene}.faa", "fasta"))
    for rec in records:
        rec.id = rec.id.split("|")[0]
        rec.name = rec.id
        rec.description = ""
    return records


def drop_length_outliers(records, gene):
    """Remove sequences more than LENGTH_TOLERANCE away from the median length."""
    median = statistics.median(len(r.seq) for r in records)
    lo, hi = median * (1 - LENGTH_TOLERANCE), median * (1 + LENGTH_TOLERANCE)
    kept = [r for r in records if lo <= len(r.seq) <= hi]
    dropped = [r for r in records if not lo <= len(r.seq) <= hi]
    if dropped:
        names = ", ".join(f"{r.id} ({len(r.seq)} aa)" for r in dropped[:10])
        more = f" and {len(dropped) - 10} more" if len(dropped) > 10 else ""
        print(f"  {gene}: dropped {len(dropped)} length outliers "
              f"(median {median:.0f} aa): {names}{more}")
    return kept


def subsample(records, n, seed):
    """Pick n records at random (reproducible with seed); n=0 keeps all."""
    if n <= 0 or len(records) <= n:
        return records
    picked = random.Random(seed).sample(records, n)
    return sorted(picked, key=lambda r: r.id)


def run(cmd, out_path):
    """Run a command and write its standard output to out_path."""
    with open(out_path, "w") as out:
        result = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        sys.exit(f"{Path(cmd[0]).name} failed:\n{result.stderr}")


def root_tree(tree_path):
    """Midpoint-root the tree in place.

    FastTree trees are unrooted. Rooting at the midpoint of the longest
    tip-to-tip path is the usual choice when there is no outgroup.
    """
    tree = Phylo.read(tree_path, "newick")
    tree.root_at_midpoint()
    tree.ladderize()
    Phylo.write(tree, tree_path, "newick")


def build_tree(gene, n, seed, mafft, fasttree):
    fasta = GENES / f"{gene}.faa"
    if not fasta.exists():
        print(f"  {gene}: skipped, {fasta.relative_to(ROOT)} not found")
        return

    records = load_sequences(gene)
    records = drop_length_outliers(records, gene)
    if len(records) < MIN_SEQS:
        print(f"  {gene}: skipped, only {len(records)} sequences")
        return
    records = subsample(records, n, seed)

    input_path = OUTDIR / f"{gene}.input.faa"
    aln_path = OUTDIR / f"{gene}.aln.faa"
    tree_path = OUTDIR / f"{gene}.nwk"

    SeqIO.write(records, input_path, "fasta")
    run([mafft, "--auto", "--quiet", str(input_path)], aln_path)
    run([fasttree, "-lg", "-quiet", str(aln_path)], tree_path)
    root_tree(tree_path)
    print(f"  {gene}: {len(records)} strains -> {tree_path.relative_to(ROOT)}")


def main():
    parser = argparse.ArgumentParser(description="Build a basic tree per gene.")
    parser.add_argument("genes", nargs="*",
                        help="genes to build (default: every file in genes/)")
    parser.add_argument("--n", type=int, default=0,
                        help="strains to subsample per gene, 0 for all (default 0)")
    parser.add_argument("--seed", type=int, default=1,
                        help="random seed for the subsample (default 1)")
    args = parser.parse_args()

    genes = args.genes or sorted(p.stem for p in GENES.glob("*.faa"))
    if not genes:
        sys.exit("No gene files in genes/. Run data_pipeline/extract_genes.py first.")

    mafft = find_tool("mafft")
    fasttree = find_tool("FastTree", "fasttree")
    OUTDIR.mkdir(exist_ok=True)

    print(f"Building trees for {len(genes)} genes")
    for gene in genes:
        build_tree(gene, args.n, args.seed, mafft, fasttree)


if __name__ == "__main__":
    main()
