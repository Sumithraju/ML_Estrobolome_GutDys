# ==============================================================================
# Dockerfile — GD-ML / MROP project (ML pipeline + real 16S processing)
#
# Contains TWO separate conda environments inside one image, kept apart on
# purpose so their dependencies never clash:
#   - "qiime2-amplicon-2024.10"  (from the official QIIME2 base image) for the
#     SRA download -> DADA2 -> SILVA taxonomy steps
#   - "mlpipeline"               for gd_ml_pipeline.py (numpy/pandas/sklearn/
#     seaborn/matplotlib/joblib)
#
# Build (run from the PARENT folder, 2026-07-06_MROP_work/, not from here,
# so the build can see the sibling collected_dataset/ folder too):
#   cd ~/Documents/MROP/2026-07-06_MROP_work
#   docker build -f GD-ML-2026-07-12/Dockerfile -t mrop-gd-ml .
#
# Big files (FASTQ, .sra cache, QIIME2 intermediates, the ~200MB SILVA
# classifier) are deliberately NOT baked into this image — see .dockerignore.
# Mount them as volumes at `docker run` time instead (see docker-run.sh).
# ==============================================================================

FROM quay.io/qiime2/amplicon:2024.10

LABEL description="GD-ML / MROP: gut-dysbiosis ML pipeline + real 16S (QIIME2/DADA2) processing"

# ---- SRA Toolkit (prefetch, fasterq-dump) -----------------------------------
RUN apt-get update && \
    apt-get install -y --no-install-recommends wget ca-certificates && \
    wget -q -O /tmp/sratoolkit.tar.gz \
      https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/current/sratoolkit.current-ubuntu64.tar.gz && \
    tar -xzf /tmp/sratoolkit.tar.gz -C /opt/ && \
    mv /opt/sratoolkit.*-ubuntu64 /opt/sratoolkit && \
    rm /tmp/sratoolkit.tar.gz && \
    apt-get clean && rm -rf /var/lib/apt/lists/*
ENV PATH="/opt/sratoolkit/bin:${PATH}"

# ---- separate conda env for the ML pipeline (does not touch qiime2's env) --
RUN conda create -y -n mlpipeline -c conda-forge python=3.10 \
      numpy pandas scikit-learn seaborn matplotlib joblib shap && \
    conda clean -afy

# ---- separate conda env for PICRUSt2 (functional prediction from 16S,
#      used to infer beta_glucuronidase / EC:3.2.1.31 since 16S can't measure
#      enzyme activity directly) -- kept apart from both other envs -----------
RUN conda create -y -n picrust2 -c bioconda -c conda-forge picrust2=2.5.2 && \
    conda clean -afy

# ---- project code + small data files (see .dockerignore for what's excluded)
WORKDIR /workspace/2026-07-06_MROP_work

COPY GD-ML-2026-07-12/src        ./GD-ML-2026-07-12/src
COPY GD-ML-2026-07-12/data       ./GD-ML-2026-07-12/data
COPY GD-ML-2026-07-12/README.md  ./GD-ML-2026-07-12/README.md

COPY collected_dataset/01_real_16S_collected     ./collected_dataset/01_real_16S_collected
COPY collected_dataset/02_harmonised_pooled_DEMO ./collected_dataset/02_harmonised_pooled_DEMO
COPY collected_dataset/03_processed_derived      ./collected_dataset/03_processed_derived
COPY collected_dataset/04_processing_scripts     ./collected_dataset/04_processing_scripts
COPY collected_dataset/DATA_DICTIONARY.md ./collected_dataset/DATA_DICTIONARY.md
COPY collected_dataset/README.md          ./collected_dataset/README.md

RUN chmod +x collected_dataset/04_processing_scripts/*.sh

# ---- default: run the ML pipeline (all 3 branches: literature-simulated,
#      pooled combined dataset, and REAL PRJNA1145097 data) -----------------
CMD ["conda", "run", "--no-capture-output", "-n", "mlpipeline", \
     "python3", "GD-ML-2026-07-12/src/gd_ml_pipeline.py"]
