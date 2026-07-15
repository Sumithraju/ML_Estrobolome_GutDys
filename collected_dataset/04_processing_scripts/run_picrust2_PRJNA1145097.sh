#!/usr/bin/env bash
###############################################################################
# run_picrust2_PRJNA1145097.sh
# Infers beta_glucuronidase (EC:3.2.1.31, the GUS/estrobolome enzyme) from the
# already-generated PRJNA1145097 QIIME2 output, since 16S sequencing measures
# WHO is there, not WHAT genes they carry -- beta_glucuronidase activity can't
# be read off taxonomy directly. PICRUSt2 predicts functional gene content
# (EC/KO abundances) from 16S ASVs + a reference tree, which is the standard
# way estrobolome papers estimate GUS abundance from 16S-only data.
#
# RUN ON YOUR OWN MACHINE, AFTER run_PRJNA1145097.sh has already completed
# (this script reuses table.qza and rep-seqs.qza from that run). Needs BOTH
# conda envs to exist -- qiime2-amplicon-2024.10 (for the export step) AND a
# separate "picrust2" env (create once with):
#   conda create -n picrust2 -c bioconda -c conda-forge picrust2=2.5.2
#
# This script switches between the two envs itself via `conda run`, so it
# doesn't matter which one (if any) is active when you launch it.
#
# Usage:
#   bash run_picrust2_PRJNA1145097.sh
###############################################################################
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
QIIME_OUT="$HERE/qiime_out_PRJNA1145097"
PICRUST_OUT="$HERE/picrust2_out_PRJNA1145097"
TAXA_CSV="$HERE/PRJNA1145097_real_taxa_labeled.csv"
TAXA_CSV_WITH_GUS="$HERE/PRJNA1145097_real_taxa_labeled_with_GUS.csv"
TARGET_EC="EC:3.2.1.31"   # beta-glucuronidase (GUS)
QIIME_ENV="qiime2-amplicon-2024.10"
PICRUST_ENV="picrust2"

echo "== step 0: checking prerequisites =="
conda run -n "$QIIME_ENV" command -v qiime >/dev/null 2>&1 || {
  echo "ERROR: conda env '$QIIME_ENV' not found or missing qiime. Create it first (see run_PRJNA1145097.sh)."
  exit 1
}
conda run -n "$PICRUST_ENV" command -v picrust2_pipeline.py >/dev/null 2>&1 || {
  echo "ERROR: conda env '$PICRUST_ENV' not found or missing picrust2_pipeline.py."
  echo "Create it with: conda create -n picrust2 -c bioconda -c conda-forge picrust2=2.5.2"
  exit 1
}
[ -f "$QIIME_OUT/table.qza" ]    || { echo "ERROR: $QIIME_OUT/table.qza not found. Run run_PRJNA1145097.sh first."; exit 1; }
[ -f "$QIIME_OUT/rep-seqs.qza" ] || { echo "ERROR: $QIIME_OUT/rep-seqs.qza not found. Run run_PRJNA1145097.sh first."; exit 1; }
[ -f "$TAXA_CSV" ]              || { echo "ERROR: $TAXA_CSV not found. Run run_PRJNA1145097.sh first."; exit 1; }

echo "== step 1: export table.qza -> BIOM (qiime2 env) =="
conda run --no-capture-output -n "$QIIME_ENV" \
  qiime tools export --input-path "$QIIME_OUT/table.qza" --output-path "$QIIME_OUT/exp-table"

echo "== step 2: export rep-seqs.qza -> FASTA (qiime2 env) =="
conda run --no-capture-output -n "$QIIME_ENV" \
  qiime tools export --input-path "$QIIME_OUT/rep-seqs.qza" --output-path "$QIIME_OUT/exp-seqs"

echo "== step 3: run PICRUSt2 (picrust2 env) -- this is slow -- can take 20-60+ minutes =="
rm -rf "$PICRUST_OUT"
conda run --no-capture-output -n "$PICRUST_ENV" \
  picrust2_pipeline.py \
  -s "$QIIME_OUT/exp-seqs/dna-sequences.fasta" \
  -i "$QIIME_OUT/exp-table/feature-table.biom" \
  -o "$PICRUST_OUT" \
  -p 4

echo "== step 4: extract $TARGET_EC (beta-glucuronidase) and merge into the taxa CSV =="
conda run --no-capture-output -n "$PICRUST_ENV" python3 - "$PICRUST_OUT" "$TAXA_CSV" "$TAXA_CSV_WITH_GUS" "$TARGET_EC" <<'PYEOF'
import sys, gzip, pandas as pd

picrust_out, taxa_path, out_path, target_ec = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]

ec_path = f"{picrust_out}/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz"
with gzip.open(ec_path, "rt") as f:
    ec = pd.read_csv(f, sep="\t", index_col=0)

if target_ec not in ec.index:
    print(f"[picrust2] WARNING: {target_ec} not found in predicted EC table -- "
          f"check the exact EC id format PICRUSt2 used (e.g. with/without 'EC:' prefix).")
    print("Available EC ids (sample):", list(ec.index[:10]))
    sys.exit(1)

gus = ec.loc[target_ec]  # one row: sample_id -> predicted abundance
taxa = pd.read_csv(taxa_path)
taxa["beta_glucuronidase"] = taxa["sample_id"].map(gus)
n_filled = taxa["beta_glucuronidase"].notna().sum()
taxa.to_csv(out_path, index=False)
print(f"[picrust2] wrote {out_path}  ({n_filled}/{len(taxa)} samples got a real "
      f"PICRUSt2-predicted {target_ec} value instead of NaN)")
PYEOF

echo
echo "DONE -> $TAXA_CSV_WITH_GUS"
echo "This value is a PREDICTED functional abundance (from 16S + reference genomes),"
echo "not a measured enzyme assay -- state that plainly if you use it. Point"
echo "load_real_data() at this new file (or overwrite PRJNA1145097_real_taxa_labeled.csv)"
echo "and beta_glucuronidase will stop being dropped as all-missing."
