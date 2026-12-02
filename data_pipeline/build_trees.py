"""
Align each gene's proteins with MAFFT and build a tree with FastTree.

Usage:
  python data_pipeline/build_trees.py                 # all genes, all strains
  python data_pipeline/build_trees.py waaC hldE       # chosen genes
  python data_pipeline/build_trees.py waaC --n 50     # 50 random strains
"""

import argparse
import random
import shutil
import statistics
import subprocess
from pathlib import Path

from Bio import Phylo, SeqIO

ROOT = Path(__file__).resolve().parent.parent
GENE_DIR = ROOT / "genes"
TREE_DIR = ROOT / "trees"

MIN_SEQS = 20
LENGTH_TOLERANCE = 0.2

# bioconda calls the program FastTree, some other installs call it fasttree
FASTTREE = "FastTree" if shutil.which("FastTree") else "fasttree"


def build_tree(gene, n, seed):
    records = list(SeqIO.parse(GENE_DIR / f"{gene}.faa", "fasta"))
    # Headers look like ">536|hldE": the tree only needs the strain name
    for rec in records:
        rec.id = rec.id.split("|")[0]
        rec.description = ""

    # Proteins far from the usual length are usually a different gene or
    # a broken copy
    median = statistics.median(len(rec.seq) for rec in records)
    low = median * (1 - LENGTH_TOLERANCE)
    high = median * (1 + LENGTH_TOLERANCE)
    kept = [rec for rec in records if low <= len(rec.seq) <= high]
    if len(kept) < len(records):
        print(f"  {gene}: dropped {len(records) - len(kept)} proteins far "
              f"from the median length ({median:.0f} aa)")

    if len(kept) < MIN_SEQS:
        print(f"  {gene}: skipped, only {len(kept)} proteins")
        return

    if 0 < n < len(kept):
        kept = random.Random(seed).sample(kept, n)
        kept.sort(key=lambda rec: rec.id)

    input_path = TREE_DIR / f"{gene}.input.faa"
    aln_path = TREE_DIR / f"{gene}.aln.faa"
    tree_path = TREE_DIR / f"{gene}.nwk"

    SeqIO.write(kept, input_path, "fasta")
    with open(aln_path, "w") as out:
        subprocess.run(["mafft", "--auto", "--quiet", str(input_path)],
                       stdout=out, check=True)
    with open(tree_path, "w") as out:
        subprocess.run([FASTTREE, "-lg", "-quiet", str(aln_path)],
                       stdout=out, check=True)

    # FastTree trees are unrooted. With no outgroup, the usual choice is
    # the midpoint of the longest tip-to-tip path.
    tree = Phylo.read(tree_path, "newick")
    tree.root_at_midpoint()
    tree.ladderize()
    Phylo.write(tree, tree_path, "newick")
    print(f"  {gene}: {len(kept)} strains -> trees/{gene}.nwk")


def main():
    parser = argparse.ArgumentParser(description="Build a tree per gene.")
    parser.add_argument("genes", nargs="*",
                        help="genes to build (default: every file in genes/)")
    parser.add_argument("--n", type=int, default=0,
                        help="strains to subsample per gene, 0 for all")
    parser.add_argument("--seed", type=int, default=1,
                        help="random seed for the subsample")
    args = parser.parse_args()

    genes = args.genes or sorted(p.stem for p in GENE_DIR.glob("*.faa"))
    TREE_DIR.mkdir(exist_ok=True)
    for gene in genes:
        build_tree(gene, args.n, args.seed)


if __name__ == "__main__":
    main()
