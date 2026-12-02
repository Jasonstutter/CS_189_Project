"""Draw each gene tree with the tips coloured by phylogroup."""

import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from Bio import Phylo

ROOT = Path(__file__).resolve().parent.parent
TREE_DIR = ROOT / "trees"
GROUPS = ROOT / "results/phylogroups.tsv"
FIG_DIR = ROOT / "figures"

MAX_LABELLED = 120   # bigger trees would have unreadable labels

# One colour per phylogroup, grey for strains without one
PALETTE = {
    "A":       "tab:blue",
    "B1":      "tab:cyan",
    "B2":      "tab:green",
    "C":       "tab:olive",
    "D":       "tab:red",
    "E":       "tab:purple",
    "F":       "tab:orange",
    "G":       "tab:brown",
    "cryptic": "silver",
    "Unknown": "lightgray",
}


def read_groups():
    """strain label -> phylogroup"""
    with open(GROUPS) as fh:
        return {row["label"]: row["phylogroup"]
                for row in csv.DictReader(fh, delimiter="\t")}


def colour_of(name, groups):
    return PALETTE.get(groups.get(name), PALETTE["Unknown"])


def legend_for(tips, groups):
    """One legend entry per phylogroup found among the tips."""
    used = {groups.get(tip.name, "Unknown") for tip in tips}
    return [Line2D([0], [0], marker="o", color="none", label=group,
                   markerfacecolor=colour, markersize=8)
            for group, colour in PALETTE.items() if group in used]


def draw_labelled(tree, gene, groups, path):
    """A tree with a coloured dot and the strain name at each tip."""
    tips = tree.get_terminals()
    fig, ax = plt.subplots(figsize=(9, max(4, 0.20 * len(tips))))
    Phylo.draw(tree, axes=ax, do_show=False,
               branch_labels=lambda c: None,   # hide FastTree support values
               label_func=lambda c: c.name if c.is_terminal() else None)

    # Phylo.draw writes one text label per tip. Put a dot just left of
    # each label, and pad the label so they do not overlap.
    span = ax.get_xlim()[1] - ax.get_xlim()[0]
    for label in ax.texts:
        name = label.get_text().strip()
        x, y = label.get_position()
        ax.plot(x + span * 0.006, y, marker="o", markersize=5.5,
                color=colour_of(name, groups), markeredgewidth=0,
                zorder=5, clip_on=False)
        label.set_text("   " + name)
        label.set_color("black")
        label.set_fontsize(8)

    ax.set_title(f"{gene}  ·  {len(tips)} strains, coloured by phylogroup",
                 loc="left", fontsize=12)
    ax.set_xlabel("substitutions per site", fontsize=9)
    ax.set_ylabel("")
    ax.set_yticks([])
    for side in ["top", "right", "left"]:
        ax.spines[side].set_visible(False)
    ax.legend(handles=legend_for(tips, groups), frameon=False, fontsize=9,
              loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def draw_fan(tree, gene, groups, path):
    """A circular tree of every tip, without labels."""
    tips = tree.get_terminals()

    # Angle: tips are spread evenly around the circle, and each internal
    # node sits at the average angle of its children.
    angle = {}
    for i, tip in enumerate(tips):
        angle[tip] = 2 * math.pi * i / len(tips)
    for clade in tree.find_clades(order="postorder"):
        if not clade.is_terminal():
            child_angles = [angle[child] for child in clade.clades]
            angle[clade] = sum(child_angles) / len(child_angles)
    # Radius: distance from the root
    radius = tree.depths()

    fig = plt.figure(figsize=(7.5, 6.5))
    ax = fig.add_subplot(111, polar=True)
    for clade in tree.find_clades():
        # a line out from the parent to each child...
        for child in clade.clades:
            ax.plot([angle[child], angle[child]], [radius[clade], radius[child]],
                    color="darkgray", linewidth=0.5, zorder=1)
        # ...and an arc joining the children
        if len(clade.clades) > 1:
            child_angles = sorted(angle[child] for child in clade.clades)
            first, last = child_angles[0], child_angles[-1]
            arc = [first + (last - first) * i / 40 for i in range(41)]
            ax.plot(arc, [radius[clade]] * len(arc),
                    color="darkgray", linewidth=0.5, zorder=1)

    ax.scatter([angle[tip] for tip in tips], [radius[tip] for tip in tips],
               c=[colour_of(tip.name, groups) for tip in tips],
               s=14, zorder=3, linewidths=0)
    ax.set_rmax((max(radius.values()) or 1.0) * 1.08)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["polar"].set_visible(False)
    ax.set_title(f"{gene}  ·  {len(tips)} strains by phylogroup",
                 fontsize=13, pad=10, y=1.02)
    ax.legend(handles=legend_for(tips, groups), frameon=False, fontsize=9,
              loc="center left", bbox_to_anchor=(1.0, 0.5))
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    groups = read_groups()
    FIG_DIR.mkdir(exist_ok=True)
    for tree_path in sorted(TREE_DIR.glob("*.nwk")):
        gene = tree_path.stem
        tree = Phylo.read(tree_path, "newick")
        tree.ladderize()
        n_tips = len(tree.get_terminals())
        if n_tips <= MAX_LABELLED:
            draw_labelled(tree, gene, groups, FIG_DIR / f"{gene}.png")
        draw_fan(tree, gene, groups, FIG_DIR / f"{gene}.fan.png")
        print(f"  {gene}: {n_tips} tips")


if __name__ == "__main__":
    main()
