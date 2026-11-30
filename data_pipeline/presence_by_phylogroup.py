#!/usr/bin/env python3
"""
presence_by_phylogroup.py - which phylogroups carry each gene?

The gene trees show how a gene varies among the strains that have it.
This shows who has it at all. Defense systems are gained and lost often,
so they tend to be patchy. If a gene is concentrated in some phylogroups,
that links it to lineage and lifestyle: B2 and D hold many of the strains
that cause infections outside the gut, while A and B1 are mostly
harmless gut and environmental strains.

Reads results/gene_status.tsv and results/phylogroups.tsv, and writes:

  results/presence_by_phylogroup.tsv   percent present per gene and
                                       phylogroup, with the test below
  figures/presence_heatmap.png         the same as a heatmap

"Present" means ok or ok:prod in gene_status.tsv: the same family as the
K-12 reference. present_any_family also counts "other", meaning a
distant relative from another restriction family.

Test, per gene: is presence independent of phylogroup? The chi-square
statistic of the gene by phylogroup table, with a p-value from shuffling
presence across strains (some phylogroups are small, which makes the
usual chi-square approximation unreliable). Cramer's V is the effect
size, from 0 (same frequency in every phylogroup) to 1 (presence fully
determined by phylogroup). q_value corrects for testing many genes
(Benjamini-Hochberg). Strains without a phylogroup (Unknown, cryptic)
are left out.

Usage:
  python data_pipeline/presence_by_phylogroup.py
  python data_pipeline/presence_by_phylogroup.py --perms 9999
"""

import argparse
import csv
import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
STATUS = ROOT / "results" / "gene_status.tsv"
GROUPS = ROOT / "results" / "phylogroups.tsv"
OUT_TSV = ROOT / "results" / "presence_by_phylogroup.tsv"
OUT_PNG = ROOT / "figures" / "presence_heatmap.png"

PHYLOGROUPS = ["A", "B1", "C", "E", "B2", "D", "F", "G"]   # ancestry order
GENE_ORDER = ["waaC", "waaF", "waaG", "hldE", "wbbL",       # LPS core
              "ompC",                                       # receptor
              "hsdR", "hsdM", "hsdS", "mcrB", "mcrC", "gmrSD",   # restriction
              "rnlA", "lit"]                                # abortive infection
GROUP_BREAKS = {"wbbL", "ompC", "gmrSD"}   # draw a line below these rows
TEXT = "#191919"
MUTED = "#666666"
MIN_COUNT = 10   # test only genes present and absent in at least this many


def read_inputs():
    with open(GROUPS) as fh:
        group = {r["label"]: r["phylogroup"]
                 for r in csv.DictReader(fh, delimiter="\t")}
    with open(STATUS) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if group.get(r["strain"]) in PHYLOGROUPS]
    genes = [g for g in GENE_ORDER if g in rows[0]]
    labels = np.array([PHYLOGROUPS.index(group[r["strain"]]) for r in rows])
    present = {g: np.array([r[g].startswith("ok") for r in rows]) for g in genes}
    anyfam = {g: np.array([r[g].startswith("ok") or r[g] == "other"
                           for r in rows]) for g in genes}
    return genes, labels, present, anyfam


def chi_square(x, labels, k):
    """Chi-square statistic for a present/absent by group table."""
    n_group = np.bincount(labels, minlength=k)
    yes = np.bincount(labels, weights=x, minlength=k)
    table = np.stack([yes, n_group - yes])
    expected = table.sum(1, keepdims=True) * n_group / len(x)
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where(expected > 0, (table - expected) ** 2 / expected, 0)
    return terms.sum()


def bh(pvals):
    """Benjamini-Hochberg adjusted p-values (q-values)."""
    p = np.asarray(pvals, float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.minimum(q, 1)
    return out


def plot(genes, pct, n_group, results, path):
    fig, ax = plt.subplots(figsize=(8.6, 0.42 * len(genes) + 1.8))
    im = ax.imshow(pct, cmap="Blues", vmin=0, vmax=100, aspect="auto")

    for i in range(pct.shape[0]):
        for j in range(pct.shape[1]):
            v = pct[i, j]
            ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=8,
                    color="white" if v > 60 else TEXT)
    # surface-coloured gaps between cells
    ax.set_xticks(np.arange(-0.5, pct.shape[1]), minor=True)
    ax.set_yticks(np.arange(-0.5, pct.shape[0]), minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(which="minor", length=0)
    for i, g in enumerate(genes):
        if g in GROUP_BREAKS and i < len(genes) - 1:
            ax.axhline(i + 0.5, color=TEXT, linewidth=1.2)

    ax.set_xticks(range(len(PHYLOGROUPS)))
    ax.set_xticklabels([f"{g}\nn={n}" for g, n in zip(PHYLOGROUPS, n_group)],
                       fontsize=9, color=TEXT)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=10, fontstyle="italic", color=TEXT)
    ax.tick_params(length=0)
    for side in ax.spines.values():
        side.set_visible(False)

    # test result beside each row
    for i, r in enumerate(results):
        if r["q_value"] == "":
            note = "not tested"
        else:
            q = float(r["q_value"])
            qs = "q < 0.001" if q < 0.001 else f"q = {q:.2f}"
            note = f"V = {float(r['cramers_v']):.2f}, {qs}"
        ax.text(len(PHYLOGROUPS) - 0.3, i, note, va="center", fontsize=8.5,
                color=TEXT if note != "not tested" and float(r["q_value"]) < 0.05
                else MUTED)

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
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--perms", type=int, default=9999)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    genes, labels, present, anyfam = read_inputs()
    rng = np.random.default_rng(args.seed)
    k = len(PHYLOGROUPS)
    n_group = np.bincount(labels, minlength=k)

    pct = np.zeros((len(genes), k))
    results, pvals = [], []
    for i, g in enumerate(genes):
        x = present[g].astype(float)
        pct[i] = 100 * np.bincount(labels, weights=x, minlength=k) / n_group
        row = {"gene": g, "n_present": int(x.sum()),
               "n_present_any_family": int(anyfam[g].sum()),
               **{f"pct_{p}": round(v, 1) for p, v in zip(PHYLOGROUPS, pct[i])}}
        # a gene in (almost) every strain or (almost) none says little
        if min(x.sum(), len(x) - x.sum()) < MIN_COUNT:
            row.update(chi2="", cramers_v="", p_value="", q_value="")
        else:
            stat = chi_square(x, labels, k)
            null = np.array([chi_square(rng.permutation(x), labels, k)
                             for _ in range(args.perms)])
            p = (1 + (null >= stat).sum()) / (1 + args.perms)
            row.update(chi2=round(stat, 1),
                       cramers_v=round(math.sqrt(stat / len(x)), 3),
                       p_value=p)
            pvals.append((i, p))
        results.append(row)

    for (i, _), q in zip(pvals, bh([p for _, p in pvals])):
        results[i]["q_value"] = round(float(q), 4)

    for r in results:
        print(f"  {r['gene']:<6} present {r['n_present']:>4}  "
              f"V {r['cramers_v']!s:>6}  q {r['q_value']!s:>7}")

    with open(OUT_TSV, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(results[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(results)
    plot(genes, pct, n_group, results, OUT_PNG)
    print(f"wrote {OUT_TSV.relative_to(ROOT)} and {OUT_PNG.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
