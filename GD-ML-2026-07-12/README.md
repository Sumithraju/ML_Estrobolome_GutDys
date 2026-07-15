# GD-ML (12 Jul 2026) — 5-class Gut-Dysbiosis classifier

Classifies gut-microbiome taxa into **Healthy / Endometriosis / PCOS-Lean /
PCOS-Obese / PCOS-Insulin-Resistant** and reports which taxa drive each group.

Everything lives in one file: `src/gd_ml_pipeline.py` (def `load_data`, `run_eda`,
`engineer_features`, `build_pipeline`, `screen_models`, `tune_best`, `evaluate`,
`main`). Run natively with `python gd_ml_pipeline.py`, or — easier, no manual
installs — see **Run with Docker** below.

## Run with Docker (no manual conda / QIIME2 / SRA-Toolkit install)

Everything needed — the ML pipeline **and** the real-data QIIME2/DADA2/PICRUSt2
processing — is packaged into one Docker image. You don't need to install conda,
QIIME2, or the SRA Toolkit on your own machine at all; Docker Desktop is the only
prerequisite ([download here](https://www.docker.com/products/docker-desktop/) —
install it, open it, and wait for the whale icon in the menu bar to finish starting).

Run these from the **parent** folder (`2026-07-06_MROP_work/`, one level up from
this folder — the build needs to see the sibling `collected_dataset/` folder too):

```bash
cd .. # if you're inside GD-ML-2026-07-12/

# 1) build the image (one-time, ~15-20 min — downloads the QIIME2 base image
#    plus builds the SRA Toolkit and two extra conda envs on top)
bash GD-ML-2026-07-12/docker-run.sh build

# 2) run the ML pipeline: all 3 branches (literature-simulated 5-class,
#    pooled combined dataset 3-class, and the REAL PRJNA1145097 data) —
#    results land back in GD-ML-2026-07-12/results/ on your machine
bash GD-ML-2026-07-12/docker-run.sh ml
```

Two more commands cover the real-data bioinformatics side — each is a genuine
long-running computation (many minutes to hours), not a quick demo:

```bash
# process PRJNA424567 (162 runs, Endometriosis vs Control) from raw FASTQ
# through QIIME2/DADA2 — much bigger than the PRJNA1145097 run already done
bash GD-ML-2026-07-12/docker-run.sh qiime424567

# infer beta_glucuronidase (EC:3.2.1.31, the GUS/estrobolome enzyme) for
# PRJNA1145097 via PICRUSt2, since 16S alone can't measure enzyme activity —
# run this AFTER `qiime` has already produced PRJNA1145097's table.qza
bash GD-ML-2026-07-12/docker-run.sh picrust2
```

Both of those need a SILVA 138 Naive Bayes classifier file first
(`silva-138-nb-classifier.qza`, ~150-200MB — download from
[data.qiime2.org](https://data.qiime2.org/) → "Naive Bayes classifiers") placed in
`../collected_dataset/04_processing_scripts/`. Each `docker-run.sh` command checks
for its own prerequisites up front and tells you exactly what's missing rather than
failing partway through. See `Dockerfile` and `docker-run.sh` for exactly what each
command does under the hood.

## Real NCBI datasets

Three public SRA/NCBI BioProjects are used for real 16S data (see
`../collected_dataset/01_real_16S_collected/`):

- **PRJNA1145097** (Kommagani lab, endometriosis stool study, 50 runs) — fully
  processed: FASTQ → QIIME2/DADA2 → SILVA 138 taxonomy → `PRJNA1145097_real_taxa_labeled.csv`
  (31 Control / 19 Endometriosis). This is the data behind the "REAL DATA" branch
  of `gd_ml_pipeline.py`. Case/control labels came from the study's own H/E
  sample-naming convention (worth a final check against the source publication).
- **PRJNA424567** (Endometriosis vs Control, vaginal + rectal, 162 runs) — has
  an official `Host_disease` metadata field (no label inference needed). Process
  it with `bash GD-ML-2026-07-12/docker-run.sh qiime424567` (see **Run with Docker**).
- **SRP077213** (Lindheim, PCOS vs Control, stool, 88 runs) — accession list
  collected, not yet processed.

## Data honesty
The 5-class (Healthy/Endo/PCOS-Lean/Obese/IR) and pooled 3-class results below are
built from a **literature-parameterised simulation** (per-class taxa means from
2024–2026 reviews, with added noise) — a modelling demo, not real patient data.
The **REAL DATA** branch (PRJNA1145097 above) is the one built from actual
sequenced samples.

## Result (best model)
- **Logistic Regression (One-vs-One)** — test accuracy **0.905**, F1-macro **0.898**,
  balanced acc **0.901**; overfit gap only **0.03** (well-controlled, not over-fit).
- Per-class ROC AUC (OvR): Healthy 0.999, Endometriosis 0.991, PCOS-Lean 0.989,
  PCOS-IR 0.975, PCOS-Obese 0.960 (obese vs IR is the hardest split, as expected).

## Taxonomy involved (which taxa peak in which group)
- **Healthy:** Firmicutes, Lactobacillus, Faecalibacterium, Bifidobacterium,
  Akkermansia, highest diversity.
- **Endometriosis:** Proteobacteria, *Escherichia coli*, Bacteroides,
  β-glucuronidase (estrobolome).
- **PCOS-Lean:** Prevotella (Prevotella-enriched lean phenotype).
- **PCOS-Obese / PCOS-Insulin-Resistant:** Bacteroidetes and *Ruminococcus gnavus*
  up, Prevotella and diversity down (IR most depleted).

## Safeguards
- **No leakage:** only taxa are features; impute/scale/engineer run inside each CV fold.
- **Over/under-fitting:** train-vs-CV gap in the leaderboard, learning curve, depth
  caps + MLP early stopping; model chosen on CV macro-F1.

## Outputs (`results/`)
`eda/` class balance, missingness, correlation, **taxa-group bar graph**;
`models/` confusion matrix, learning curve, **ROC curves**, feature importance,
saved model; `reports/` leaderboard, `taxa_group_comparison.csv`, `run_summary.json`.
