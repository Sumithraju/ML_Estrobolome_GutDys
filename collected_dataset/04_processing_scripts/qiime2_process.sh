#!/usr/bin/env bash
###############################################################################
# qiime2_process.sh
# Turn downloaded 16S FASTQ (from the SRA accessions in 01_real_16S_collected/)
# into a taxa-abundance table for the gutDysbiosis pipeline.
#
# RUN ON YOUR OWN MACHINE with QIIME2 installed (not in the assistant sandbox).
#
# Install QIIME2 (one time), e.g. the amplicon distribution via conda:
#   conda env create -n qiime2 --file https://data.qiime2.org/distro/amplicon/qiime2-amplicon-<VER>-py39-linux-conda.yml
#   conda activate qiime2
# Download a pretrained taxonomy classifier (SILVA 16S), e.g.:
#   https://data.qiime2.org/  ->  "Naive Bayes classifiers" (full-length or V3-V4)
#
# Usage:
#   ./qiime2_process.sh <FASTQ_DIR> <OUT_DIR> <CLASSIFIER.qza> [TRUNC_F] [TRUNC_R]
# Example (paired-end V3-V4, truncate at 250/220):
#   ./qiime2_process.sh fastq/ qiime_out/ silva-138-nb-classifier.qza 250 220
###############################################################################
set -euo pipefail

FASTQ_DIR="${1:?need FASTQ_DIR}"
OUT="${2:?need OUT_DIR}"
CLASSIFIER="${3:?need classifier .qza}"
TRUNC_F="${4:-250}"
TRUNC_R="${5:-220}"
THREADS="${THREADS:-4}"
mkdir -p "$OUT"

echo "== 1. build manifest from paired FASTQ =="
# expects files named  <sample>_1.fastq.gz / <sample>_2.fastq.gz  (SRA fasterq-dump default)
MAN="$OUT/manifest.tsv"
echo -e "sample-id\tforward-absolute-filepath\treverse-absolute-filepath" > "$MAN"
for f in "$FASTQ_DIR"/*_1.fastq.gz; do
  [ -e "$f" ] || { echo "no *_1.fastq.gz in $FASTQ_DIR"; exit 1; }
  s=$(basename "$f" _1.fastq.gz)
  r="$FASTQ_DIR/${s}_2.fastq.gz"
  [ -e "$r" ] || { echo "missing reverse for $s"; continue; }
  echo -e "${s}\t$(readlink -f "$f")\t$(readlink -f "$r")" >> "$MAN"
done
echo "  manifest: $(($(wc -l < "$MAN")-1)) samples"

echo "== 2. import =="
qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-format PairedEndFastqManifestPhred33V2 \
  --input-path "$MAN" \
  --output-path "$OUT/demux.qza"

echo "== 3. DADA2 denoise (ASVs) =="
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs "$OUT/demux.qza" \
  --p-trunc-len-f "$TRUNC_F" --p-trunc-len-r "$TRUNC_R" \
  --p-n-threads "$THREADS" \
  --o-table "$OUT/table.qza" \
  --o-representative-sequences "$OUT/rep-seqs.qza" \
  --o-denoising-stats "$OUT/denoising-stats.qza"

echo "== 4. taxonomy classification =="
qiime feature-classifier classify-sklearn \
  --i-classifier "$CLASSIFIER" \
  --i-reads "$OUT/rep-seqs.qza" \
  --o-classification "$OUT/taxonomy.qza"

echo "== 5. collapse to phylum (L2) and genus (L6) =="
for lvl in 2 6; do
  qiime taxa collapse \
    --i-table "$OUT/table.qza" --i-taxonomy "$OUT/taxonomy.qza" \
    --p-level "$lvl" --o-collapsed-table "$OUT/table-L${lvl}.qza"
  qiime tools export --input-path "$OUT/table-L${lvl}.qza" --output-path "$OUT/exp-L${lvl}"
  biom convert -i "$OUT/exp-L${lvl}/feature-table.biom" \
    -o "$OUT/table-L${lvl}.tsv" --to-tsv
done

echo "== 6. alpha diversity (Shannon) =="
qiime diversity alpha --i-table "$OUT/table.qza" --p-metric shannon \
  --o-alpha-diversity "$OUT/shannon.qza"
qiime tools export --input-path "$OUT/shannon.qza" --output-path "$OUT/exp-shannon"

echo
echo "DONE. Now convert to the pipeline schema:"
echo "  python3 qiime2_to_pipeline.py \\"
echo "     --phylum $OUT/table-L2.tsv --genus $OUT/table-L6.tsv \\"
echo "     --shannon $OUT/exp-shannon/alpha-diversity.tsv \\"
echo "     --metadata <SraRunTable.csv> --study <NAME> --sample-type stool \\"
echo "     --out taxa_table_for_pipeline.csv"
