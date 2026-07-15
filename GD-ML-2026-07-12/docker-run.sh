#!/usr/bin/env bash
###############################################################################
# docker-run.sh — convenience wrapper for the GD-ML / MROP Docker image.
# Run this FROM 2026-07-06_MROP_work/ (the parent folder), e.g.:
#   cd ~/Documents/MROP/2026-07-06_MROP_work
#   bash GD-ML-2026-07-12/docker-run.sh build
#   bash GD-ML-2026-07-12/docker-run.sh ml
#   bash GD-ML-2026-07-12/docker-run.sh qiime
###############################################################################
set -euo pipefail

IMAGE="mrop-gd-ml"
CTX_ROOT="$(pwd)"
CONTAINER_ROOT="/workspace/2026-07-06_MROP_work"

cmd="${1:-}"

case "$cmd" in

  build)
    docker build -f GD-ML-2026-07-12/Dockerfile -t "$IMAGE" .
    ;;

  ml)
    # Runs all 3 branches of gd_ml_pipeline.py; mounts results/ so plots and
    # reports land back on your Mac, not just inside the throwaway container.
    mkdir -p GD-ML-2026-07-12/results
    docker run --rm \
      -v "$CTX_ROOT/GD-ML-2026-07-12/results:$CONTAINER_ROOT/GD-ML-2026-07-12/results" \
      "$IMAGE"
    ;;

  qiime)
    # Runs the real-data QIIME2/DADA2 processing for PRJNA1145097. Mounts the
    # big files (FASTQ, QIIME2 intermediates, SILVA classifier) as volumes so
    # they're NOT baked into the image and downloads can resume/persist.
    mkdir -p collected_dataset/fastq_PRJNA1145097
    mkdir -p collected_dataset/04_processing_scripts/qiime_out_PRJNA1145097
    if [ ! -f collected_dataset/04_processing_scripts/silva-138-nb-classifier.qza ]; then
      echo "ERROR: silva-138-nb-classifier.qza not found in collected_dataset/04_processing_scripts/"
      echo "Download it first (see earlier instructions) before running this."
      exit 1
    fi
    docker run --rm -it \
      -v "$CTX_ROOT/collected_dataset/fastq_PRJNA1145097:$CONTAINER_ROOT/collected_dataset/fastq_PRJNA1145097" \
      -v "$CTX_ROOT/collected_dataset/04_processing_scripts/qiime_out_PRJNA1145097:$CONTAINER_ROOT/collected_dataset/04_processing_scripts/qiime_out_PRJNA1145097" \
      -v "$CTX_ROOT/collected_dataset/04_processing_scripts/silva-138-nb-classifier.qza:$CONTAINER_ROOT/collected_dataset/04_processing_scripts/silva-138-nb-classifier.qza" \
      "$IMAGE" \
      conda run --no-capture-output -n qiime2-amplicon-2024.10 \
        bash collected_dataset/04_processing_scripts/run_PRJNA1145097.sh
    ;;

  qiime424567)
    # Same idea as `qiime`, but for the bigger PRJNA424567 study (162 runs,
    # vaginal+rectal, Endo vs Control) -- expect this to take much longer.
    mkdir -p collected_dataset/fastq_PRJNA424567
    mkdir -p collected_dataset/04_processing_scripts/qiime_out_PRJNA424567
    if [ ! -f collected_dataset/04_processing_scripts/silva-138-nb-classifier.qza ]; then
      echo "ERROR: silva-138-nb-classifier.qza not found in collected_dataset/04_processing_scripts/"
      exit 1
    fi
    docker run --rm -it \
      -v "$CTX_ROOT/collected_dataset/fastq_PRJNA424567:$CONTAINER_ROOT/collected_dataset/fastq_PRJNA424567" \
      -v "$CTX_ROOT/collected_dataset/04_processing_scripts/qiime_out_PRJNA424567:$CONTAINER_ROOT/collected_dataset/04_processing_scripts/qiime_out_PRJNA424567" \
      -v "$CTX_ROOT/collected_dataset/04_processing_scripts/silva-138-nb-classifier.qza:$CONTAINER_ROOT/collected_dataset/04_processing_scripts/silva-138-nb-classifier.qza" \
      "$IMAGE" \
      conda run --no-capture-output -n qiime2-amplicon-2024.10 \
        bash collected_dataset/04_processing_scripts/run_PRJNA424567.sh
    ;;

  picrust2)
    # Infers beta_glucuronidase (EC:3.2.1.31) for PRJNA1145097 via PICRUSt2.
    # Must be run AFTER `qiime` has completed (reuses its table.qza/rep-seqs.qza).
    # The script itself switches between the qiime2 and picrust2 conda envs as
    # needed, so it can just be run directly here.
    docker run --rm -it \
      -v "$CTX_ROOT/collected_dataset/04_processing_scripts/qiime_out_PRJNA1145097:$CONTAINER_ROOT/collected_dataset/04_processing_scripts/qiime_out_PRJNA1145097" \
      "$IMAGE" \
      bash collected_dataset/04_processing_scripts/run_picrust2_PRJNA1145097.sh
    ;;

  *)
    echo "Usage: bash docker-run.sh {build|ml|qiime|qiime424567|picrust2}"
    exit 1
    ;;
esac
