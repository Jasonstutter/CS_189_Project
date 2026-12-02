"""Score how closely each gene tree follows the strains' phylogroups."""

import csv
import random
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from Bio import Phylo, SeqIO

ROOT = Path(__file__).resolve().parent.parent
TREE_DIR = ROOT / "trees"
GROUPS = ROOT / "results/phylogroups.tsv"
OUT_TSV = ROOT / "results/lineage_signal.tsv"
OUT_PNG = ROOT / "figures/lineage_signal.png"

PHYLOGROUPS = ["A", "B1", "B2", "C", "D", "E", "F", "G"]
MIN_BRANCH = 0.001   # substitutions per site; one change in ~350 aa is ~0.003
PERMS = 999          # label shuffles per gene
SEED = 1

# What each gene does for T4, for grouping the results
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
    "LPS core (receptor, essential)": "tab:blue",
    "OmpC (receptor)": "tab:orange",
    "Restriction (defense)": "tab:green",
    "Abortive infection (defense)": "tab:purple",
}
TEXT = "black"
MUTED = "dimgray"


def read_groups():
    """strain label -> phylogroup"""
    with open(GROUPS) as fh:
        return {row["label"]: row["phylogroup"]
                for row in csv.DictReader(fh, delimiter="\t")}


def count_changes(clades, tip_group):
    """Fewest phylogroup changes on the tree (Fitch parsimony).

    clades: every clade of the tree, children before parents
    tip_group: tip name -> phylogroup

    Working up from the tips, each node keeps the phylogroups found in
    the most children, and every child without one of them costs a change.
    """
    groups_at = {}
    changes = 0
    for clade in clades:
        if clade.is_terminal():
            groups_at[clade] = {tip_group[clade.name]}
            continue
        counts = Counter()
        for child in clade.clades:
            counts.update(groups_at[child])
        most = max(counts.values())
        changes += len(clade.clades) - most
        groups_at[clade] = {group for group, n in counts.items() if n == most}
    return changes


def score_gene(gene, groups, rng):
    tree = Phylo.read(TREE_DIR / f"{gene}.nwk", "newick")
    for tip in tree.get_terminals():
        if groups.get(tip.name) not in PHYLOGROUPS:
            tree.prune(tip.name)
    tree.collapse_all(lambda c: c.branch_length is not None
                      and c.branch_length < MIN_BRANCH)

    clades = list(tree.find_clades(order="postorder"))
    names = [tip.name for tip in tree.get_terminals()]
    labels = [groups[name] for name in names]
    observed = count_changes(clades, dict(zip(names, labels)))

    null = []
    shuffled = labels[:]
    for _ in range(PERMS):
        rng.shuffle(shuffled)
        null.append(count_changes(clades, dict(zip(names, shuffled))))

    null_mean = sum(null) / len(null)
    min_possible = len(set(labels)) - 1
    signal = (null_mean - observed) / (null_mean - min_possible)
    p_value = (1 + sum(n <= observed for n in null)) / (1 + PERMS)

    seqs = {rec.id: str(rec.seq)
            for rec in SeqIO.parse(TREE_DIR / f"{gene}.input.faa", "fasta")}
    return {
        "gene": gene,
        "role": ROLE[gene],
        "n_tips": len(names),
        "n_phylogroups": len(set(labels)),
        "unique_seqs": len({seqs[name] for name in names}),
        "changes": observed,
        "null_mean": round(null_mean, 1),
        "min_possible": min_possible,
        "signal": round(signal, 3),
        "p_value": p_value,
    }


def plot(rows, path):
    """One dot per gene on a 0 (random) to 1 (follows phylogroups) scale."""
    roles = list(ROLE_COLOUR)
    rows = sorted(rows, key=lambda r: (roles.index(r["role"]), -r["signal"]))
    fig, ax = plt.subplots(figsize=(8, 0.42 * len(rows) + 1.6))
    y = list(range(len(rows)))[::-1]

    ax.axvline(0, color="silver", linewidth=1, zorder=0)
    for yi, r in zip(y, rows):
        colour = ROLE_COLOUR[r["role"]]
        significant = r["p_value"] < 0.05
        ax.plot([0, r["signal"]], [yi, yi], color=colour, linewidth=2,
                solid_capstyle="round", zorder=1)
        ax.scatter(r["signal"], yi, s=90, zorder=3,
                   color=colour if significant else "white",
                   edgecolor=colour, linewidth=2)
        smallest_p = 1 / (PERMS + 1)
        if r["p_value"] <= smallest_p:
            p_text = f"p < {smallest_p:.3g}"
        else:
            p_text = f"p = {r['p_value']:.2f}"
        ax.text(max(r["signal"], 0) + 0.03, yi,
                f"{r['signal']:.2f}   ({r['n_tips']} strains, "
                f"{r['unique_seqs']} variants, {p_text})",
                va="center", fontsize=8.5, color=MUTED)

    ax.set_yticks(y)
    ax.set_yticklabels([r["gene"] for r in rows], fontsize=10,
                       fontstyle="italic", color=TEXT)
    ax.set_xlim(min(0, min(r["signal"] for r in rows)) - 0.05, 1.6)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xlabel("lineage signal   (0 = phylogroups scattered at random, "
                  "1 = each phylogroup in one clade)", fontsize=9, color=MUTED)
    ax.tick_params(colors=MUTED, length=0)
    for side in ["top", "right", "left"]:
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("silver")
    ax.grid(axis="x", color="gainsboro", linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)

    handles = []
    for role in roles:
        if any(r["role"] == role for r in rows):
            handles.append(Line2D([0], [0], marker="o", color="none", label=role,
                                  markerfacecolor=ROLE_COLOUR[role],
                                  markeredgecolor=ROLE_COLOUR[role],
                                  markersize=8))
    handles.append(Line2D([0], [0], marker="o", color="none",
                          label="not significant (p ≥ 0.05)",
                          markerfacecolor="white", markeredgecolor=MUTED,
                          markersize=8))
    ax.legend(handles=handles, frameon=False, fontsize=8.5, loc="upper center",
              bbox_to_anchor=(0.45, -0.08), ncol=2, labelcolor=TEXT)
    ax.set_title("Do gene trees follow the strains' phylogroups?",
                 loc="left", fontsize=12, color=TEXT)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    groups = read_groups()
    rng = random.Random(SEED)

    rows = []
    for tree_path in sorted(TREE_DIR.glob("*.nwk")):
        r = score_gene(tree_path.stem, groups, rng)
        rows.append(r)
        print(f"  {r['gene']:<6} {r['n_tips']:>4} tips  changes {r['changes']:>4}"
              f"  random {r['null_mean']:>6}  signal {r['signal']:>6}"
              f"  p {r['p_value']:.4f}")

    with open(OUT_TSV, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    plot(rows, OUT_PNG)
    print(f"wrote {OUT_TSV.relative_to(ROOT)} and {OUT_PNG.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
