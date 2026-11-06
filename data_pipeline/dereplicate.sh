#!/usr/bin/env bash
# dereplicate.sh - collapse near-identical genomes to one representative.
#
# NCBI's complete-genome set contains large clonal groups from outbreak
# and surveillance sequencing (the largest here is 65 genomes). Counting
# them individually weights every estimate by sequencing effort and
# inflates any apparent gene-phylogeny correlation, since clonal pairs
# share both.
#
# -t 8, not $(nproc): nproc reports the node's 222 cores, but the
# JupyterHub container is capped at 4 GiB and 222 threads was OOM
# killed. 8 threads peaks around 1 GB.
#
# -s 99 screens out pairs below 99% ANI before the full comparison.
# Clustering happens at 99.9%, so nothing relevant is lost, and it cuts
# the runtime from ~28 minutes to a few.

set -euo pipefail

cd "$(dirname "$0")/.."

OUT=data/ecoli
LIST=data/fna_list.txt
EDGES=data/ani_edges.tsv
THRESHOLD=99.9
THREADS=8
SCREEN=99

command -v skani >/dev/null || {
  echo "skani not found: conda env update -f environment.yaml" >&2
  exit 1
}

find "$OUT" -name '*_genomic.fna' | sort > "$LIST"
echo "genomes: $(wc -l < "$LIST")"

if [ -s "$EDGES" ]; then
  echo "using existing $EDGES ($(( $(wc -l < "$EDGES") - 1 )) pairs)"
else
  skani triangle -l "$LIST" -E -s "$SCREEN" -t "$THREADS" -o "$EDGES"
  echo "ANI pairs: $(( $(wc -l < "$EDGES") - 1 ))"
fi

python data_pipeline/derep.py "$EDGES" "$THRESHOLD"