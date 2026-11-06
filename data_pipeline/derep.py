#!/usr/bin/env python3
"""
derep.py - collapse near-identical genomes to one representative.

NCBI's E. coli collection contains many clonal isolates from outbreaks
and surveillance programs. Counting them individually weights
conservation estimates by sequencing effort rather than by biology, and
inflates any apparent correlation between gene content and ancestry,
because clonal pairs share both.

Input:  an ANI edge list from skani (see dereplicate.sh)
Output: panels/representatives.txt, one accession per cluster
        panels/derep_clusters.tsv, the full cluster assignment

Single-linkage clustering: two genomes join the same cluster if their
ANI is at or above the threshold. Single linkage is deliberate - it is
the conservative choice for removing redundancy, since any chain of
near-identical genomes collapses together.

Usage:  python data_pipeline/derep.py data/ani_edges.tsv [threshold]
"""

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EDGES = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data/ani_edges.tsv"
THRESHOLD = float(sys.argv[2]) if len(sys.argv) > 2 else 99.9
ACC_LIST = ROOT / "panels/accessions_large.txt"
STRAIN_MAP = ROOT / "data/strain_map.tsv"
REPS = ROOT / "panels/representatives.txt"
CLUSTERS = ROOT / "panels/derep_clusters.tsv"

ACC_RE = re.compile(r"(GC[AF]_\d+\.\d+)")


class Union:
    def __init__(self):
        self.parent = {}

    def find(self, x):
        self.parent.setdefault(x, x)
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def join(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def accession(path_or_name):
    m = ACC_RE.search(path_or_name)
    return m.group(1) if m else path_or_name


def read_edges(path):
    """yield (acc_a, acc_b, ani) from a skani triangle/dist output."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        # skani columns: Ref_file, Query_file, ANI, Align_fraction_ref, ...
        try:
            i_ref = header.index("Ref_file")
            i_qry = header.index("Query_file")
            i_ani = header.index("ANI")
        except ValueError:
            raise SystemExit(
                f"unexpected header in {path}:\n  {header}\n"
                "expected skani columns Ref_file, Query_file, ANI"
            )
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= max(i_ref, i_qry, i_ani):
                continue
            a, b = accession(f[i_ref]), accession(f[i_qry])
            if a == b:
                continue
            try:
                yield a, b, float(f[i_ani])
            except ValueError:
                continue


def strain_names():
    names = {}
    if STRAIN_MAP.exists():
        with open(STRAIN_MAP) as fh:
            next(fh, None)
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2 and p[1].strip():
                    names[p[0]] = p[1].strip()
    return names


def cluster(edges, all_accs, threshold):
    u = Union()
    for a in all_accs:
        u.find(a)
    for a, b, ani in edges:
        if ani >= threshold:
            u.join(a, b)
    groups = defaultdict(list)
    for a in all_accs:
        groups[u.find(a)].append(a)
    return groups


def main():
    if not EDGES.exists():
        raise SystemExit(f"not found: {EDGES} - run dereplicate.sh first")
    if not ACC_LIST.exists():
        raise SystemExit(f"not found: {ACC_LIST}")

    all_accs = [l.strip() for l in open(ACC_LIST) if l.strip()]
    edges = list(read_edges(EDGES))
    print(f"{len(all_accs)} genomes, {len(edges)} ANI pairs reported\n")

    # how much collapses at each threshold - the choice is a judgement
    # call, so show the curve rather than hiding it
    print(f"{'ANI cutoff':>11}{'clusters':>10}{'removed':>9}")
    for t in (99.99, 99.95, 99.9, 99.5, 99.0, 98.0):
        g = cluster(edges, all_accs, t)
        print(f"{t:>11}{len(g):>10}{len(all_accs) - len(g):>9}")

    names = strain_names()
    groups = cluster(edges, all_accs, THRESHOLD)

    # representative: prefer a genome that has a strain name, then the
    # lowest accession, so the choice is deterministic
    reps = []
    for members in groups.values():
        members = sorted(members)
        named = [m for m in members if names.get(m)]
        reps.append(named[0] if named else members[0])
    reps.sort()

    REPS.write_text("\n".join(reps) + "\n")

    with open(CLUSTERS, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["cluster", "accession", "strain", "representative"])
        for i, (_, members) in enumerate(sorted(groups.items()), 1):
            members = sorted(members)
            rep = next((m for m in members if names.get(m)), members[0])
            for m in members:
                w.writerow([i, m, names.get(m, ""), "yes" if m == rep else "no"])

    sizes = sorted((len(m) for m in groups.values()), reverse=True)
    print(f"\nthreshold {THRESHOLD}% ANI")
    print(f"  clusters:      {len(groups)}")
    print(f"  removed:       {len(all_accs) - len(groups)}")
    print(f"  singletons:    {sum(1 for s in sizes if s == 1)}")
    print(f"  largest 5:     {sizes[:5]}")
    print(f"\nwrote {REPS} ({len(reps)}) and {CLUSTERS}")


if __name__ == "__main__":
    main()