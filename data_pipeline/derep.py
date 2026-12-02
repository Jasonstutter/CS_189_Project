"""Collapse near-identical genomes to one representative per cluster."""

import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EDGES = ROOT / "data/ani_edges.tsv"
ACCESSIONS = ROOT / "panels/accessions_large.txt"
STRAIN_MAP = ROOT / "data/strain_map.tsv"
REPS = ROOT / "panels/representatives.txt"
CLUSTERS = ROOT / "panels/derep_clusters.tsv"

THRESHOLD = 99.9   # percent ANI


def accession(path):
    """Pull the assembly accession (GCF_000005845.2) out of a file path."""
    return re.search(r"GC[AF]_\d+\.\d+", path).group(0)


def read_edges():
    """List of (accession, accession, ANI) pairs from skani."""
    edges = []
    with open(EDGES) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            a = accession(row["Ref_file"])
            b = accession(row["Query_file"])
            if a != b:
                edges.append((a, b, float(row["ANI"])))
    return edges


def strain_names():
    """accession -> strain name, for assemblies that have one"""
    names = {}
    with open(STRAIN_MAP) as fh:
        next(fh)  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[1].strip():
                names[parts[0]] = parts[1].strip()
    return names


def find_root(parent, x):
    """Follow parent links up to the genome that stands for x's cluster."""
    parent.setdefault(x, x)
    while parent[x] != x:
        x = parent[x]
    return x


def cluster(accessions, edges, threshold):
    """Group genomes joined by pairs at or above threshold.

    Returns root accession -> list of the accessions in its cluster.
    """
    parent = {acc: acc for acc in accessions}
    for a, b, ani in edges:
        if ani >= threshold:
            root_a = find_root(parent, a)
            root_b = find_root(parent, b)
            if root_a != root_b:
                parent[root_b] = root_a

    groups = {}
    for acc in accessions:
        groups.setdefault(find_root(parent, acc), []).append(acc)
    return groups


def main():
    accessions = ACCESSIONS.read_text().split()
    edges = read_edges()
    print(f"{len(accessions)} genomes, {len(edges)} ANI pairs\n")

    # The cutoff is a judgement call, so show how much each one removes
    print(f"{'ANI cutoff':>11}{'clusters':>10}{'removed':>9}")
    for cutoff in [99.99, 99.95, 99.9, 99.5, 99.0, 98.0]:
        n_clusters = len(cluster(accessions, edges, cutoff))
        print(f"{cutoff:>11}{n_clusters:>10}{len(accessions) - n_clusters:>9}")

    names = strain_names()
    groups = cluster(accessions, edges, THRESHOLD)

    # Representative: the first genome with a strain name, else the first
    # genome, by accession
    reps = []
    rows = []
    for number, root in enumerate(sorted(groups), start=1):
        members = sorted(groups[root])
        named = [m for m in members if m in names]
        rep = named[0] if named else members[0]
        reps.append(rep)
        for m in members:
            rows.append([number, m, names.get(m, ""), "yes" if m == rep else "no"])

    REPS.write_text("\n".join(sorted(reps)) + "\n")
    with open(CLUSTERS, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["cluster", "accession", "strain", "representative"])
        writer.writerows(rows)

    sizes = sorted((len(m) for m in groups.values()), reverse=True)
    print(f"\nthreshold {THRESHOLD}% ANI: {len(groups)} clusters, "
          f"{len(accessions) - len(groups)} genomes removed, "
          f"largest {sizes[:5]}")
    print(f"wrote {REPS} and {CLUSTERS}")


if __name__ == "__main__":
    main()
