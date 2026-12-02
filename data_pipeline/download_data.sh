#!/usr/bin/env bash
# Download the genomes in panels/accessions_large.txt. Rerun to resume.
# RefSeq (GCF) only: GenBank annotation has inconsistent gene names.

set -euo pipefail
cd "$(dirname "$0")/.."

N=1000
CAND=data/ecoli_candidates.tsv
ACC=panels/accessions_large.txt
mkdir -p data/parts data/ecoli

# 1. List every candidate genome (saved, so this only runs once)
if [ ! -s "$CAND" ]; then
  datasets summary genome taxon "Escherichia coli" \
    --assembly-level complete --annotated --assembly-source refseq \
    --as-json-lines \
  | dataformat tsv genome --fields accession,organism-infraspecific-strain \
    > "$CAND"
fi

# 2. Pick N genomes evenly spaced through the list. The list is committed
#    to git so that the sample stays the same as NCBI adds genomes.
#    Delete it on purpose to pick a new sample.
if [ ! -s "$ACC" ]; then
  tail -n +2 "$CAND" | cut -f1 | grep '^GCF_' > data/gcf_all.txt
  awk -v n="$N" '{ a[NR] = $0 }
       END { if (NR < n) n = NR
             for (i = 0; i < n; i++) print a[int(i * NR / n) + 1] }' \
    data/gcf_all.txt > "$ACC"
fi

# 3. Split the list into batches of 100 and download each one.
#    (awk rather than split -d, which older Macs do not have)
awk '{ print > sprintf("data/parts/batch_%03d", int((NR - 1) / 100)) }' "$ACC"
for batch in data/parts/batch_???; do
  if [ -f "$batch.done" ]; then
    echo "skip $batch (done)"
    continue
  fi
  echo "=== $batch"
  datasets download genome accession --inputfile "$batch" \
    --include genome,protein,gff3 --filename "$batch.zip" --no-progressbar
  unzip -oq "$batch.zip" -d data/ecoli
  rm "$batch.zip"
  touch "$batch.done"
done

# 4. Accession -> strain name table, used for the strain labels
head -1 "$CAND" > data/strain_map.tsv
grep -F -f "$ACC" "$CAND" >> data/strain_map.tsv

echo "genomes downloaded: $(find data/ecoli -name protein.faa | wc -l) of $(wc -l < "$ACC")"
