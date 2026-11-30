#!/usr/bin/env python3
"""
plot_trees.py - draw gene trees with tips coloured by phylogroup.

Separate from build_trees.py on purpose: that script computes the trees,
this one draws them. Restyling a figure should not mean recomputing an
alignment.

Reads trees/<gene>.nwk and results/phylogroups.tsv, and writes:

  figures/<gene>.png        labelled tree, tips coloured by phylogroup
                            (trees of up to --max-labelled tips)
  figures/<gene>.fan.png    every tip, no labels, for the whole panel

The point of the colour is the comparison. If a gene's variant groups
line up with the colours, the gene is inherited with the genome. If the
colours are scattered through the tree, the gene's history is not the
strain's history, which is what horizontal transfer looks like.

Usage:
  python data_pipeline/plot_trees.py                  # every tree found
  python data_pipeline/plot_trees.py waaC hsdS        # chosen genes
  python data_pipeline/plot_trees.py --fan-only
"""

import argparse
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from Bio import Phylo

ROOT = Path(__file__).resolve().parent.parent
TREES = ROOT / "trees"
GROUPS = ROOT / "results" / "phylogroups.tsv"
OUTDIR = ROOT / "figures"

# Colour-blind safe, and ordered so the common groups get the clearest
# hues. Grey is kept for anything untyped so it recedes.
PALETTE = {
    "A":       "#4477AA",
    "B1":      "#66CCEE",
    "B2":      "#228833",
    "C":       "#CCBB44",
    "D":       "#EE6677",
    "E":       "#AA3377",
    "F":       "#EE8866",
    "G":       "#44BB99",
    "cryptic": "#BBBBBB",
    "Unknown": "#DDDDDD",
}
UNTYPED = "#DDDDDD"


def read_groups():
    """label -> phylogroup."""
    if not GROUPS.exists():
        sys.exit(f"not found: {GROUPS}\n"
                 f"Run data_pipeline/assign_phylogroups.py first.")
    out = {}
    with open(GROUPS) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            i_label, i_group = header.index("label"), header.index("phylogroup")
        except ValueError:
            sys.exit(f"{GROUPS} needs 'label' and 'phylogroup' columns, "
                     f"found: {header}")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) > max(i_label, i_group):
                out[p[i_label]] = p[i_group]
    return out


def colour_of(name, groups):
    return PALETTE.get(groups.get(name, ""), UNTYPED)


def legend_for(used):
    order = [g for g in PALETTE if g in used]
    return [Line2D([0], [0], marker="o", color="none", label=g,
                   markerfacecolor=PALETTE[g], markersize=8)
            for g in order]


def draw_labelled(tree, gene, groups, path):
    """A readable tree: a coloured dot per tip, dark text beside it.

    The colour goes on a marker rather than on the label text. Coloured
    text is hard to read at small sizes and the hue is carried by thin
    strokes; a filled dot carries it in a solid block and leaves the name
    legible.
    """
    tips = tree.get_terminals()
    used = {groups.get(t.name, "Unknown") for t in tips}

    fig, ax = plt.subplots(figsize=(9, max(4, 0.20 * len(tips))))
    Phylo.draw(
        tree, axes=ax, do_show=False,
        branch_labels=lambda c: None,
        label_func=lambda c: c.name if c.is_terminal() else None,
    )

    # Phylo.draw places one Text per tip; put a dot just left of each and
    # pad the label so they do not collide.
    span = ax.get_xlim()[1] - ax.get_xlim()[0]
    for txt in ax.texts:
        name = txt.get_text().strip()
        if name not in groups and name not in {t.name for t in tips}:
            continue
        x, y = txt.get_position()
        ax.plot(x + span * 0.006, y, marker="o", markersize=5.5,
                color=colour_of(name, groups), markeredgewidth=0,
                zorder=5, clip_on=False)
        txt.set_text("   " + name)
        txt.set_color("#222222")
        txt.set_fontsize(8)
    ax.set_title(f"{gene}  ·  {len(tips)} strains, coloured by phylogroup",
                 loc="left", fontsize=12)
    ax.set_xlabel("substitutions per site", fontsize=9)
    ax.set_ylabel("")
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    # outside the axes: a legend inside overlaps the deepest tips
    ax.legend(handles=legend_for(used), frameon=False, fontsize=9,
              loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def polar_coords(tree):
    """Assign each clade an angle and a radius for a fan layout."""
    tips = tree.get_terminals()
    angle = {}
    for i, t in enumerate(tips):
        angle[t] = 2 * math.pi * i / len(tips)
    for clade in tree.find_clades(order="postorder"):
        if clade not in angle:
            kids = [angle[c] for c in clade.clades if c in angle]
            angle[clade] = sum(kids) / len(kids) if kids else 0.0
    radius = {}

    def walk(clade, r):
        radius[clade] = r
        for kid in clade.clades:
            walk(kid, r + (kid.branch_length or 0.0))

    walk(tree.root, 0.0)
    return angle, radius


def draw_fan(tree, gene, groups, path):
    """Every tip, no labels: the pattern, not the individuals."""
    tips = tree.get_terminals()
    angle, radius = polar_coords(tree)
    used = {groups.get(t.name, "Unknown") for t in tips}

    fig = plt.figure(figsize=(7.5, 6.5))
    ax = fig.add_subplot(111, polar=True)

    for clade in tree.find_clades(order="preorder"):
        for kid in clade.clades:
            # radial segment, then an arc joining the children
            ax.plot([angle[kid], angle[kid]], [radius[clade], radius[kid]],
                    color="#999999", linewidth=0.5, zorder=1)
        if len(clade.clades) > 1:
            a = sorted(angle[k] for k in clade.clades)
            arc = [a[0] + (a[-1] - a[0]) * i / 40 for i in range(41)]
            ax.plot(arc, [radius[clade]] * len(arc),
                    color="#999999", linewidth=0.5, zorder=1)

    rmax = max(radius.values()) or 1.0
    ax.scatter([angle[t] for t in tips], [radius[t] for t in tips],
               c=[colour_of(t.name, groups) for t in tips],
               s=14, zorder=3, linewidths=0)

    ax.set_rmax(rmax * 1.08)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["polar"].set_visible(False)
    ax.set_title(f"{gene}  ·  {len(tips)} strains by phylogroup",
                 fontsize=13, pad=10, y=1.02)
    ax.legend(handles=legend_for(used), frameon=False, fontsize=9,
              loc="center left", bbox_to_anchor=(1.0, 0.5))
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("genes", nargs="*")
    ap.add_argument("--fan-only", action="store_true")
    ap.add_argument("--labelled-only", action="store_true")
    ap.add_argument("--max-labelled", type=int, default=120,
                    help="skip the labelled figure for bigger trees, whose "
                         "labels would be unreadable (default 120)")
    args = ap.parse_args()

    groups = read_groups()
    genes = args.genes or sorted(p.stem for p in TREES.glob("*.nwk"))
    if not genes:
        sys.exit(f"no .nwk files in {TREES}. Run build_trees.py first.")
    OUTDIR.mkdir(exist_ok=True)

    for gene in genes:
        nwk = TREES / f"{gene}.nwk"
        if not nwk.exists():
            print(f"  {gene}: no {nwk.relative_to(ROOT)}")
            continue
        tree = Phylo.read(nwk, "newick")
        tree.ladderize()
        tips = tree.get_terminals()
        known = sum(1 for t in tips if t.name in groups)
        if known == 0:
            print(f"  {gene}: no tip matched phylogroups.tsv - check that "
                  f"the label column uses the same names as the tree tips")
        if not args.fan_only and len(tips) <= args.max_labelled:
            draw_labelled(tree, gene, groups, OUTDIR / f"{gene}.png")
        if not args.labelled_only:
            draw_fan(tree, gene, groups, OUTDIR / f"{gene}.fan.png")
        print(f"  {gene}: {len(tips)} tips, {known} typed -> figures/{gene}"
              f"{'.png and .fan.png' if len(tips) <= args.max_labelled else '.fan.png'}")


if __name__ == "__main__":
    main()