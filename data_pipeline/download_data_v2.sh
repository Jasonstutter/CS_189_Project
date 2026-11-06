#!/usr/bin/env bash
# Download an E. coli panel: complete, annotated, RefSeq-only assemblies,
# N of them, evenly spaced across the listing.
#
# RefSeq (GCF) only: GenBank (GCA) assemblies keep submitter annotation,
# so gene symbols and product strings are inconsistent, which breaks the
# gene=/product= lookups in extract_genes.py. Most GCA records also
# duplicate a GCF record of the same assembly.
#
# Downloads in batches of 100: a single large archive fails partway
# through. Batches already done are skipped on a rerun.
#
# Genome FASTA is included alongside protein and gff3 because ANI-based
# dereplication needs nucleotides. NCBI's collection contains many
# near-identical clonal isolates from outbreaks and surveillance, which
# would weight conservation estimates by sequencing effort rather than
# by biology.

set -euo pipefail

cd "$(dirname "$0")/.."

N=1000
BATCH=100
INCLUDE=genome,protein,gff3
OUT=data/ecoli
CAND=data/ecoli_candidates.tsv
ACC=panels/accessions_large.txt

mkdir -p data data/parts "$OUT"

# 1. candidates (cached)
if [ ! -s "$CAND" ]; then
  datasets summary genome taxon "Escherichia coli" \
    --assembly-level complete --annotated \
    --assembly-source refseq \
    --as-json-lines \
  | dataformat tsv genome --fields accession,organism-infraspecific-strain \
    > "$CAND"
fi

# 2. the accession list. Committed to git, so it is the reproducibility
#    record: NCBI keeps adding assemblies, and resampling later would
#    pick different genomes. Delete the file deliberately to resample.
if [ -s "$ACC" ]; then
  echo "using existing $ACC ($(wc -l < "$ACC") accessions)"
else
  tail -n +2 "$CAND" | cut -f1 | grep '^GCF_' > data/gcf_all.txt
  avail=$(wc -l < data/gcf_all.txt)
  echo "RefSeq complete available: $avail"

  # exactly N, evenly spaced over the whole range
  awk -v n="$N" '{a[NR]=$0}
       END { if (NR < n) n = NR
             for (i = 0; i < n; i++) print a[int(i * NR / n) + 1] }' \
    data/gcf_all.txt > "$ACC"
  echo "selected: $(wc -l < "$ACC")  (about every $(( avail / N ))th)"
fi

# 3. download batch by batch. batch_??? not batch_*, so the .done markers
#    survive and a rerun resumes instead of restarting. If the include
#    list changed since the last run the markers are stale, so drop them.
if [ "$(cat data/parts/.include 2>/dev/null || true)" != "$INCLUDE" ]; then
  echo "include list changed, clearing batch markers"
  rm -f data/parts/batch_*.done
  echo "$INCLUDE" > data/parts/.include
fi

rm -f data/parts/batch_???
# awk rather than split -d: BSD split on older Macs has no -d flag.
awk -v n="$BATCH" '{ f = sprintf("data/parts/batch_%03d", int((NR - 1) / n)); print > f }' "$ACC"

for b in data/parts/batch_???; do
  tag=$(basename "$b")
  zip="data/parts/$tag.zip"
  if [ -f "data/parts/$tag.done" ]; then
    echo "skip $tag (done)"
    continue
  fi
  echo "=== $tag"
  datasets download genome accession \
    --inputfile "$b" \
    --include "$INCLUDE" \
    --filename "$zip" \
    --no-progressbar
  unzip -oq "$zip" -d "$OUT"
  rm -f "$zip"
  touch "data/parts/$tag.done"
done

# 4. accession -> strain map. Every batch zip ships its own
#    assembly_data_report.jsonl and unzip -o overwrites it, so the copy
#    on disk covers only the last batch. The candidates file has all.
head -1 "$CAND" > data/strain_map.tsv
grep -F -f "$ACC" "$CAND" >> data/strain_map.tsv

# 5. sanity
want=$(wc -l < "$ACC")
echo
echo "accessions:  $want"
echo "protein.faa: $(find "$OUT" -name protein.faa | wc -l) / $want"
echo "genomic.gff: $(find "$OUT" -name genomic.gff | wc -l) / $want"
echo "genomic.fna: $(find "$OUT" -name '*_genomic.fna' | wc -l) / $want"
echo "strain_map:  $(( $(wc -l < data/strain_map.tsv) - 1 )) / $want"
echo "dirs:        $(find "$OUT"/ncbi_dataset/data -mindepth 1 -maxdepth 1 -type d | wc -l)"
echo "non-GCF:     $(grep -vc '^GCF_' "$ACC" || true)"
echo "size:        $(du -sh "$OUT" | cut -f1)"