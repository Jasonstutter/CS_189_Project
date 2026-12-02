"""Test whether each gene's presence depends on phylogroup, and draw the heatmap."""

import csv
import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
STATUS = ROOT / "results/gene_status.tsv"
GROUPS = ROOT / "results/phylogroups.tsv"
OUT_TSV = ROOT / "results/presence_by_phylogroup.tsv"
OUT_PNG = ROOT / "figures/presence_heatmap.png"

PHYLOGROUPS = ["A", "B1", "C", "E", "B2", "D", "F", "G"]   # ancestry order
GENES = ["waaC", "waaF", "waaG", "hldE", "wbbL",           # LPS core
         "ompC",                                           # receptor
         "hsdR", "hsdM", "hsdS", "mcrB", "mcrC", "gmrSD",  # restriction
         "rnlA", "lit"]                                    # abortive infection
LINE_BELOW = ["wbbL", "ompC", "gmrSD"]   # lines between the gene groups
MIN_COUNT = 10   # test only genes present and absent in at least 10 strains
PERMS = 9999
SEED = 1
TEXT = "black"
MUTED = "dimgray"


def chi_square(present, groups):
    """Chi-square statistic of the present/absent by phylogroup table.

    present: 1.0 or 0.0 per strain
    groups: phylogroup number per strain
    """
    n_strains = np.bincount(groups, minlength=len(PHYLOGROUPS))
    n_yes = np.bincount(groups, weights=present, minlength=len(PHYLOGROUPS))
    observed = np.array([n_yes, n_strains - n_yes])
    expected = observed.sum(axis=1, keepdims=True) * n_strains / len(present)
    return ((observed - expected) ** 2 / expected).sum()


def benjamini_hochberg(pvals):
    """Adjusted p-values (q-values) for testing many genes."""
    p = np.array(pvals)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    # each q-value is the smallest ranked value at or after its rank
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(len(p))
    q[order] = np.minimum(ranked, 1)
    return q


def plot(pct, n_strains, results, path):
    fig, ax = plt.subplots(figsize=(8.6, 0.42 * len(GENES) + 1.8))
    im = ax.imshow(pct, cmap="Blues", vmin=0, vmax=100, aspect="auto")

    # the percentage in each cell
    for i in range(len(GENES)):
        for j in range(len(PHYLOGROUPS)):
            ax.text(j, i, f"{pct[i, j]:.0f}", ha="center", va="center",
                    fontsize=8, color="white" if pct[i, j] > 60 else TEXT)
    # white gaps between cells
    ax.set_xticks(np.arange(-0.5, len(PHYLOGROUPS)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(GENES)), minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(which="minor", length=0)
    for i, gene in enumerate(GENES):
        if gene in LINE_BELOW:
            ax.axhline(i + 0.5, color=TEXT, linewidth=1.2)

    ax.set_xticks(range(len(PHYLOGROUPS)))
    ax.set_xticklabels([f"{g}\nn={n}" for g, n in zip(PHYLOGROUPS, n_strains)],
                       fontsize=9, color=TEXT)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(GENES)))
    ax.set_yticklabels(GENES, fontsize=10, fontstyle="italic", color=TEXT)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    # the test result beside each row
    for i, r in enumerate(results):
        if r["q_value"] == "":
            note, colour = "not tested", MUTED
        else:
            q_text = "q < 0.001" if r["q_value"] < 0.001 else f"q = {r['q_value']:.2f}"
            note = f"V = {r['cramers_v']:.2f}, {q_text}"
            colour = TEXT if r["q_value"] < 0.05 else MUTED
        ax.text(len(PHYLOGROUPS) - 0.3, i, note, va="center", fontsize=8.5,
                color=colour)

    cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.30)
    cbar.set_label("% of strains carrying the K-12 family gene",
                   fontsize=8.5, color=MUTED)
    cbar.outline.set_visible(False)
    cbar.ax.tick_params(labelsize=8, colors=MUTED, length=0)
    ax.set_title("Gene presence by phylogroup", loc="left", fontsize=12,
                 color=TEXT, pad=34)
    fig.text(0.01, 0.01,
             "Lines separate LPS core, OmpC, restriction and abortive "
             "infection genes. V: Cramer's V, q: permutation chi-square "
             "test, BH-corrected.",
             fontsize=7.5, color=MUTED)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    with open(GROUPS) as fh:
        group_of = {row["label"]: row["phylogroup"]
                    for row in csv.DictReader(fh, delimiter="\t")}
    with open(STATUS) as fh:
        rows = [row for row in csv.DictReader(fh, delimiter="\t")
                if group_of.get(row["strain"]) in PHYLOGROUPS]
    groups = np.array([PHYLOGROUPS.index(group_of[row["strain"]]) for row in rows])
    n_strains = np.bincount(groups, minlength=len(PHYLOGROUPS))
    rng = np.random.default_rng(SEED)

    pct = np.zeros((len(GENES), len(PHYLOGROUPS)))
    results = []
    tested = []   # (row number, p-value) of the genes tested
    for i, gene in enumerate(GENES):
        present = np.array([row[gene].startswith("ok") for row in rows], dtype=float)
        any_family = [row[gene].startswith("ok") or row[gene] == "other"
                      for row in rows]
        n_yes = np.bincount(groups, weights=present, minlength=len(PHYLOGROUPS))
        pct[i] = 100 * n_yes / n_strains

        result = {"gene": gene,
                  "n_present": int(present.sum()),
                  "n_present_any_family": sum(any_family)}
        for group, value in zip(PHYLOGROUPS, pct[i]):
            result[f"pct_{group}"] = round(value, 1)

        n_present = present.sum()
        if min(n_present, len(present) - n_present) < MIN_COUNT:
            # a gene in (almost) every strain or (almost) none says little
            result.update(chi2="", cramers_v="", p_value="", q_value="")
        else:
            stat = chi_square(present, groups)
            null = np.array([chi_square(rng.permutation(present), groups)
                             for _ in range(PERMS)])
            p = (1 + (null >= stat).sum()) / (1 + PERMS)
            result.update(chi2=round(stat, 1),
                          cramers_v=round(math.sqrt(stat / len(present)), 3),
                          p_value=p)
            tested.append((i, p))
        results.append(result)

    qvals = benjamini_hochberg([p for _, p in tested])
    for (i, _), q in zip(tested, qvals):
        results[i]["q_value"] = round(float(q), 4)

    for r in results:
        print(f"  {r['gene']:<6} present {r['n_present']:>4}  "
              f"V {r['cramers_v']!s:>6}  q {r['q_value']!s:>7}")

    with open(OUT_TSV, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(results[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    plot(pct, n_strains, results, OUT_PNG)
    print(f"wrote {OUT_TSV.relative_to(ROOT)} and {OUT_PNG.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
