#!/usr/bin/env bash
# All-vs-all ANI with skani, then derep.py picks one genome per cluster.
# -t 8: more threads ran out of memory on JupyterHub.
# -s 99: skip pairs below 99% ANI early (we cluster at 99.9%), much faster.

set -euo pipefail
cd "$(dirname "$0")/.."

if [ ! -s data/ani_edges.tsv ]; then
  find data/ecoli -name '*_genomic.fna' | sort > data/fna_list.txt
  skani triangle -l data/fna_list.txt -E -s 99 -t 8 -o data/ani_edges.tsv
fi

python data_pipeline/derep.py
