#!/usr/bin/env python3
"""
lineage_signal.py - does each gene's tree follow the strains' ancestry?

A gene passed from parent to offspring sits in the same genome lineage
for its whole history, so strains with similar versions of the gene also
share a phylogroup. A gene that moves between strains (horizontal gene
transfer) carries its history with it, so similar versions turn up in
unrelated phylogroups.

For each tree in trees/, this script:

  1. labels every tip with its Clermont phylogroup (A, B1, B2, C, D, E,
     F, G) and drops tips with no phylogroup (Unknown, cryptic). Branches
     shorter than MIN_BRANCH (less than one amino acid change) are
     collapsed, so the tree only splits strains whose proteins differ.
  2. counts the fewest phylogroup changes needed to explain the labels on
     the tree (Fitch parsimony). A gene that follows ancestry keeps each
     phylogroup together and needs few changes.
  3. shuffles the labels across the tips many times and counts again.
     Shuffling keeps how many strains are in each phylogroup but destroys
     any link to the tree, so it shows what "no relationship" looks like.

Outputs:

  results/lineage_signal.tsv   one row per gene
  figures/lineage_signal.png   signal per gene, grouped by role

Columns:

  unique_seqs    distinct protein sequences among the tips. A gene with
                 few (hldE, waaF) barely varies, so its tree cannot
                 separate phylogroups well, and a low signal then means
                 "too conserved to tell" rather than "moved between strains"
  changes        fewest phylogroup changes on the real tree
  null_mean      mean over the shuffled labels
  min_possible   one change per extra phylogroup (each group in one clade)
  signal         (null_mean - changes) / (null_mean - min_possible):
                 1 = every phylogroup forms its own clade,
                 0 = no better than random
  p_value        share of shuffles with as few changes as the real tree
                 (one-sided, with the usual +1 correction)

Usage:
  python data_pipeline/lineage_signal.py
  python data_pipeline/lineage_signal.py --perms 9999 --seed 2
"""

import argparse
import csv
import random
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from Bio import Phylo, SeqIO

ROOT = Path(__file__).resolve().parent.parent
TREES = ROOT / "trees"
GROUPS = ROOT / "results" / "phylogroups.tsv"
OUT_TSV = ROOT / "results" / "lineage_signal.tsv"
OUT_PNG = ROOT / "figures" / "lineage_signal.png"

PHYLOGROUPS = ["A", "B1", "B2", "C", "D", "E", "F", "G"]
MIN_BRANCH = 0.001   # substitutions per site; one change in ~350 aa is ~0.003

# What each gene does for T4, for grouping the results.
ROLE = {
    "waaC": "LPS core (receptor, essential)",
    "waaF": "LPS core (receptor, essential)",
    "waaG": "LPS core (receptor, essential)",
    "hldE": "LPS core (receptor, essential)",
    "wbbL": "LPS core (receptor, essential)",
    "ompC": "OmpC (receptor)",
    "hsdR": "Restriction (defense)",
    "hsdM": "Restriction (defense)",
    "hsdS": "Restriction (defense)",
    "mcrB": "Restriction (defense)",
    "mcrC": "Restriction (defense)",
    "gmrSD": "Restriction (defense)",
    "rnlA": "Abortive infection (defense)",
    "lit": "Abortive infection (defense)",
}
ROLE_COLOUR = {
    "LPS core (receptor, essential)": "#257de0",
    "OmpC (receptor)": "#f47230",
    "Restriction (defense)": "#00b894",
    "Abortive infection (defense)": "#6a4ce2",
}
TEXT = "#191919"
MUTED = "#666666"


def read_groups():
    with open(GROUPS) as fh:
        return {r["label"]: r["phylogroup"]
                for r in csv.DictReader(fh, delimiter="\t")}


def compile_tree(tree):
    """Flatten the tree for fast repeated scoring.

    Returns (tips, internal), where tips are the terminal clades in a
    fixed order and internal is a postorder list of (node index, child
    indices). Tips take indices 0..len(tips)-1.
    """
    tips = tree.get_terminals()
    index = {id(t): i for i, t in enumerate(tips)}
    internal = []
    for clade in tree.find_clades(order="postorder"):
        if clade.is_terminal():
            continue
        index[id(clade)] = len(index)
        internal.append((index[id(clade)],
                         [index[id(c)] for c in clade.clades]))
    return tips, internal


def fitch(states, internal, n_nodes):
    """Fewest state changes on the tree (Fitch-Hartigan, any branching).

    states: one bitmask per tip, a single bit for its phylogroup.
    At each node the kept states are those found in the most children;
    every child without one of them costs a change.
    """
    sets = list(states) + [0] * (n_nodes - len(states))
    cost = 0
    for node, kids in internal:
        counts = {}
        for k in kids:
            s = sets[k]
            while s:
                bit = s & -s
                counts[bit] = counts.get(bit, 0) + 1
                s ^= bit
        best = max(counts.values())
        cost += len(kids) - best
        sets[node] = sum(b for b, c in counts.items() if c == best)
    return cost


def score_gene(gene, groups, perms, rng):
    tree = Phylo.read(TREES / f"{gene}.nwk", "newick")
    untyped = [t.name for t in tree.get_terminals()
               if groups.get(t.name) not in PHYLOGROUPS]
    for name in untyped:
        tree.prune(name)
    tree.collapse_all(lambda c: c.branch_length is not None
                      and c.branch_length < MIN_BRANCH)
    seqs = {r.id: str(r.seq)
            for r in SeqIO.parse(TREES / f"{gene}.input.faa", "fasta")}

    tips, internal = compile_tree(tree)
    bit = {g: 1 << i for i, g in enumerate(PHYLOGROUPS)}
    states = [bit[groups[t.name]] for t in tips]
    n_nodes = len(tips) + len(internal)

    observed = fitch(states, internal, n_nodes)
    null = []
    shuffled = states[:]
    for _ in range(perms):
        rng.shuffle(shuffled)
        null.append(fitch(shuffled, internal, n_nodes))

    null_mean = sum(null) / len(null)
    min_possible = len(set(states)) - 1
    span = null_mean - min_possible
    return {
        "gene": gene,
        "role": ROLE.get(gene, ""),
        "n_tips": len(tips),
        "n_phylogroups": len(set(states)),
        "unique_seqs": len({seqs[t.name] for t in tips}),
        "changes": observed,
        "null_mean": round(null_mean, 1),
        "min_possible": min_possible,
        "signal": round((null_mean - observed) / span, 3) if span > 0 else "",
        "p_value": (1 + sum(n <= observed for n in null)) / (1 + perms),
    }


def plot(rows, path, perms):
    """One dot per gene on a 0 (random) to 1 (follows phylogroups) scale."""
    order = list(ROLE_COLOUR)
    rows = sorted(rows, key=lambda r: (order.index(r["role"]), -r["signal"]))
    fig, ax = plt.subplots(figsize=(8, 0.42 * len(rows) + 1.6))
    y = list(range(len(rows)))[::-1]

    ax.axvline(0, color="#bbbbbb", linewidth=1, zorder=0)
    for yi, r in zip(y, rows):
        colour = ROLE_COLOUR.get(r["role"], MUTED)
        significant = r["p_value"] < 0.05
        ax.plot([0, r["signal"]], [yi, yi], color=colour, linewidth=2,
                solid_capstyle="round", zorder=1)
        ax.scatter(r["signal"], yi, s=90, zorder=3,
                   color=colour if significant else "white",
                   edgecolor=colour, linewidth=2)
        p = (f"p < {1 / (perms + 1):.3g}"
             if r["p_value"] <= 1 / (perms + 1) else f"p = {r['p_value']:.2f}")
        ax.text(max(r["signal"], 0) + 0.03, yi,
                f"{r['signal']:.2f}   ({r['n_tips']} strains, "
                f"{r['unique_seqs']} variants, {p})",
                va="center", fontsize=8.5, color=MUTED)

    ax.set_yticks(y)
    ax.set_yticklabels([r["gene"] for r in rows], fontsize=10,
                       fontstyle="italic", color=TEXT)
    lo = min(0, min(r["signal"] for r in rows)) - 0.05
    ax.set_xlim(lo, 1.6)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xlabel("lineage signal   (0 = phylogroups scattered at random, "
                  "1 = each phylogroup in one clade)", fontsize=9, color=MUTED)
    ax.tick_params(colors=MUTED, length=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#bbbbbb")
    ax.grid(axis="x", color="#eeeeee", linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)

    used = [r for r in order if any(x["role"] == r for x in rows)]
    handles = [Line2D([0], [0], marker="o", color="none", label=r,
                      markerfacecolor=ROLE_COLOUR[r], markeredgecolor=ROLE_COLOUR[r],
                      markersize=8) for r in used]
    handles.append(Line2D([0], [0], marker="o", color="none",
                          label="not significant (p ≥ 0.05)",
                          markerfacecolor="white", markeredgecolor=MUTED,
                          markersize=8))
    ax.legend(handles=handles, frameon=False, fontsize=8.5, loc="upper center",
              bbox_to_anchor=(0.45, -0.08), ncol=2,
              labelcolor=TEXT)
    ax.set_title("Do gene trees follow the strains' phylogroups?",
                 loc="left", fontsize=12, color=TEXT)
    fig.tight_layout()
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("genes", nargs="*")
    ap.add_argument("--perms", type=int, default=999,
                    help="label shuffles per gene (default 999)")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    groups = read_groups()
    genes = args.genes or sorted(p.stem for p in TREES.glob("*.nwk"))
    rng = random.Random(args.seed)

    rows = []
    for gene in genes:
        r = score_gene(gene, groups, args.perms, rng)
        rows.append(r)
        print(f"  {gene:<6} {r['n_tips']:>4} tips  changes {r['changes']:>4}  "
              f"random {r['null_mean']:>6}  signal {r['signal']:>6}  "
              f"p {r['p_value']:.4f}")

    with open(OUT_TSV, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    plot(rows, OUT_PNG, args.perms)
    print(f"wrote {OUT_TSV.relative_to(ROOT)} and {OUT_PNG.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
