#!/usr/bin/env bash
###############################################################################
# run_PRJNA424567.sh
# End-to-end: SRA accessions -> real 16S taxa table for PRJNA424567
# (162 runs, Endometriosis vs Control, vaginal + rectal swabs).
#
# Unlike PRJNA1145097, this study's SraRunTable HAS an explicit disease column
# ("Host_disease": endometriosis=97, control=65) -- qiime2_to_pipeline.py's
# automatic column detection picks it up directly, no label-inference hack
# needed here. It's a mix of vaginal (82) and rectal (80) samples though, so
# this script patches sample_type per-row afterward from "host_tissue_sampled"
# (qiime2_to_pipeline.py only accepts one --sample-type value for the whole run).
#
# RUN ON YOUR OWN MACHINE (not in any assistant sandbox). Requires the same
# prerequisites as run_PRJNA1145097.sh: SRA Toolkit, the qiime2-amplicon-2024.10
# conda env, and the SILVA 138 classifier already downloaded.
#
# Heads up: 162 samples is ~3x PRJNA1145097 -- expect a much longer download
# and a much longer DADA2 denoise step (could be well over an hour).
#
# Usage:
#   bash run_PRJNA424567.sh
###############################################################################
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ACC_DIR="$HERE/../01_real_16S_collected"
FASTQ_DIR="$HERE/../fastq_PRJNA424567"
OUT_DIR="$HERE/qiime_out_PRJNA424567"
CLASSIFIER="$HERE/silva-138-nb-classifier.qza"
FINAL_CSV="$HERE/PRJNA424567_real_taxa.csv"
FINAL_CSV_PATCHED="$HERE/PRJNA424567_real_taxa_labeled.csv"
ACC_LIST="PRJNA424567_endo_vaginal_rectal_SRR_Acc_List.txt"
METADATA="PRJNA424567_endo_vaginal_rectal_SraRunTable.csv"

mkdir -p "$FASTQ_DIR"

echo "== step 0: checking prerequisites =="
command -v prefetch      >/dev/null || { echo "ERROR: prefetch not found. Install SRA Toolkit first."; exit 1; }
command -v fasterq-dump   >/dev/null || { echo "ERROR: fasterq-dump not found. Install SRA Toolkit first."; exit 1; }
command -v qiime          >/dev/null || { echo "ERROR: qiime not found. conda activate qiime2-amplicon-2024.10 first."; exit 1; }
[ -f "$CLASSIFIER" ]      || { echo "ERROR: classifier not found at $CLASSIFIER."; exit 1; }
[ -f "$ACC_DIR/$ACC_LIST" ] || { echo "ERROR: accession list not found at $ACC_DIR/$ACC_LIST"; exit 1; }

echo "== step 1: download FASTQ for the 162 runs (this will take a while) =="
cd "$ACC_DIR"
prefetch --option-file "$ACC_LIST" --output-directory "$FASTQ_DIR/sra"
n=0
total=$(wc -l < "$ACC_LIST")
while read -r srr; do
  [ -n "$srr" ] || continue
  n=$((n+1))
  echo "  dumping $srr ($n/$total)"
  fasterq-dump --split-files "$FASTQ_DIR/sra/$srr/$srr.sra" --outdir "$FASTQ_DIR"
done < "$ACC_LIST"
gzip -f "$FASTQ_DIR"/*.fastq

echo "== step 2: denoise + classify (QIIME2/DADA2) -- this is the slow part =="
cd "$HERE"
bash "$HERE/qiime2_process.sh" "$FASTQ_DIR" "$OUT_DIR" "$CLASSIFIER" 250 220

echo "== step 3: convert to pipeline schema (auto-detects Host_disease column) =="
python3 qiime2_to_pipeline.py \
  --phylum "$OUT_DIR/table-L2.tsv" --genus "$OUT_DIR/table-L6.tsv" \
  --shannon "$OUT_DIR/exp-shannon/alpha-diversity.tsv" \
  --metadata "$ACC_DIR/$METADATA" \
  --study PRJNA424567 --sample-type vaginal_rectal --out "$FINAL_CSV"

echo "== step 4: patch per-row sample_type from host_tissue_sampled (vaginal/rectal) =="
python3 - "$FINAL_CSV" "$ACC_DIR/$METADATA" "$FINAL_CSV_PATCHED" <<'PYEOF'
import sys, pandas as pd
taxa_path, meta_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
taxa = pd.read_csv(taxa_path)
meta = pd.read_csv(meta_path).set_index("Run")
taxa["sample_type"] = taxa["sample_id"].map(meta["host_tissue_sampled"]).fillna(taxa["sample_type"])
taxa.to_csv(out_path, index=False)
print(f"[patch] wrote {out_path}  shape={taxa.shape}")
print("diagnosis counts:")
print(taxa["diagnosis"].value_counts())
print("sample_type counts:")
print(taxa["sample_type"].value_counts())
PYEOF

echo
echo "DONE -> $FINAL_CSV_PATCHED"
echo "Unlike PRJNA1145097, diagnosis labels here come from an official 'Host_disease'"
echo "metadata field (endometriosis/control) -- no manual label inference needed."
echo "Next: combine this with PRJNA1145097_real_taxa_labeled.csv (same Control/"
echo "Endometriosis schema) to get a bigger, more statistically stable real-data run."
