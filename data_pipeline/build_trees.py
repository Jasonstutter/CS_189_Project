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
  6. midpoint-roots the tree and draws it as a PNG

Outputs, all in trees/:

  <gene>.input.faa   sequences that went into the alignment
  <gene>.aln.faa     MAFFT alignment
  <gene>.nwk         tree in Newick format (opens in iTOL, FigTree, etc.)
  <gene>.png         tree figure

Caution: for ompC, hsdS, hsdM and waaG, many strains had several
candidate proteins and extract_genes.py kept one arbitrarily (see Known
issues in the README). Trees for those genes may mix paralogs until
that is fixed. waaC, waaF and hldE are safe to start with.

Usage:
  python data_pipeline/build_trees.py                 # all genes, 50 strains each
  python data_pipeline/build_trees.py waaC hldE       # chosen genes
  python data_pipeline/build_trees.py waaC --n 0      # every strain
  python data_pipeline/build_trees.py waaC --seed 7   # a different subsample
"""

import argparse
import random
import shutil
import statistics
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # write files only, no display needed
import matplotlib.pyplot as plt
from Bio import Phylo, SeqIO

ROOT = Path(__file__).resolve().parent.parent
GENES = ROOT / "genes"
OUTDIR = ROOT / "trees"

MIN_SEQS = 4         # FastTree needs at least 3; fewer than 4 is not much of a tree
LENGTH_TOLERANCE = 0.2  # keep sequences within 20% of the median length
PARALOG_RISK = {"ompC", "hsdS", "hsdM", "waaG"}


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


def draw_tree(tree_path, png_path, gene, n_tips):
    """Midpoint-root, ladderize and draw the tree as a PNG."""
    tree = Phylo.read(tree_path, "newick")
    tree.root_at_midpoint()
    tree.ladderize()
    Phylo.write(tree, tree_path, "newick")  # save the rooted version

    height = max(4, 0.22 * n_tips)
    fig, ax = plt.subplots(figsize=(10, height))
    Phylo.draw(tree, axes=ax, do_show=False,
               branch_labels=lambda clade: None,  # hide FastTree support values
               label_func=lambda clade: clade.name if clade.is_terminal() else None)
    ax.set_title(f"{gene} protein tree ({n_tips} strains)")
    ax.set_xlabel("Substitutions per site")
    ax.set_ylabel("")
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(png_path, dpi=150)
    plt.close(fig)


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

    if gene in PARALOG_RISK:
        print(f"  {gene}: warning, may contain paralogs (see Known issues in README)")

    input_path = OUTDIR / f"{gene}.input.faa"
    aln_path = OUTDIR / f"{gene}.aln.faa"
    tree_path = OUTDIR / f"{gene}.nwk"
    png_path = OUTDIR / f"{gene}.png"

    SeqIO.write(records, input_path, "fasta")
    run([mafft, "--auto", "--quiet", str(input_path)], aln_path)
    run([fasttree, "-lg", "-quiet", str(aln_path)], tree_path)
    draw_tree(tree_path, png_path, gene, len(records))
    print(f"  {gene}: {len(records)} strains -> {png_path.relative_to(ROOT)}")


def main():
    parser = argparse.ArgumentParser(description="Build a basic tree per gene.")
    parser.add_argument("genes", nargs="*",
                        help="genes to build (default: every file in genes/)")
    parser.add_argument("--n", type=int, default=50,
                        help="strains to subsample per gene, 0 for all (default 50)")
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
