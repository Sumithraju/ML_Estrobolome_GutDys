#!/usr/bin/env bash
###############################################################################
# run_PRJNA1145097.sh
# End-to-end: SRA accessions -> real 16S taxa table for PRJNA1145097 (50 runs).
# RUN ON YOUR OWN MACHINE (not in any assistant sandbox). Requires:
#   - SRA Toolkit (prefetch, fasterq-dump) on PATH
#   - conda, with the QIIME2 "amplicon" env created (see step 0 below, one-time)
#   - a SILVA 138 Naive Bayes classifier .qza downloaded from https://data.qiime2.org/
#     (place it in this folder, or edit CLASSIFIER path below)
#
# Usage:
#   bash run_PRJNA1145097.sh
###############################################################################
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ACC_DIR="$HERE/../01_real_16S_collected"
FASTQ_DIR="$HERE/../fastq_PRJNA1145097"
OUT_DIR="$HERE/qiime_out_PRJNA1145097"
CLASSIFIER="$HERE/silva-138-nb-classifier.qza"
FINAL_CSV="$HERE/PRJNA1145097_real_taxa.csv"

mkdir -p "$FASTQ_DIR"

echo "== step 0: checking prerequisites =="
command -v prefetch      >/dev/null || { echo "ERROR: prefetch not found. Install SRA Toolkit first."; exit 1; }
command -v fasterq-dump   >/dev/null || { echo "ERROR: fasterq-dump not found. Install SRA Toolkit first."; exit 1; }
command -v qiime          >/dev/null || { echo "ERROR: qiime not found. Run: conda activate qiime2  (create it first, see comment below)."; exit 1; }
[ -f "$CLASSIFIER" ]      || { echo "ERROR: classifier not found at $CLASSIFIER. Download a SILVA 138 Naive Bayes classifier from https://data.qiime2.org/ and place/rename it there."; exit 1; }

# One-time env setup (run manually, NOT part of this script, before first use):
#   conda env create -n qiime2 --file https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.10-py39-linux-conda.yml
#   conda activate qiime2

echo "== step 1: download FASTQ for the 50 runs =="
cd "$ACC_DIR"
prefetch --option-file PRJNA1145097_endo_stool_SRR_Acc_List.txt --output-directory "$FASTQ_DIR/sra"
while read -r srr; do
  [ -n "$srr" ] || continue
  echo "  dumping $srr"
  fasterq-dump --split-files "$FASTQ_DIR/sra/$srr/$srr.sra" --outdir "$FASTQ_DIR"
done < PRJNA1145097_endo_stool_SRR_Acc_List.txt
gzip -f "$FASTQ_DIR"/*.fastq

echo "== step 2: denoise + classify (QIIME2/DADA2) =="
cd "$HERE"
bash "$HERE/qiime2_process.sh" "$FASTQ_DIR" "$OUT_DIR" "$CLASSIFIER" 250 220

echo "== step 3: convert to pipeline schema =="
python3 qiime2_to_pipeline.py \
  --phylum "$OUT_DIR/table-L2.tsv" --genus "$OUT_DIR/table-L6.tsv" \
  --shannon "$OUT_DIR/exp-shannon/alpha-diversity.tsv" \
  --metadata "$ACC_DIR/PRJNA1145097_endo_stool_SraRunTable.csv" \
  --study PRJNA1145097 --sample-type stool --out "$FINAL_CSV"

echo
echo "DONE -> $FINAL_CSV"
echo "NOTE: check the printed diagnosis value_counts above. This SraRunTable has no"
echo "explicit disease/control column, so samples may come out as 'unknown' -- you"
echo "will likely need to manually assign case/control labels from the original"
echo "study's supplementary data before this is usable for classification."
