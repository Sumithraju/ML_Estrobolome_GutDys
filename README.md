# Collected Dataset — Gut Estrobolome PCOS & Endometriosis (MROP)

**Prepared for:** research mentor review
**Project objective:** predict PCOS and endometriosis from **gut bacterial taxa** (stool /
vaginal-rectal 16S) and their link to **β-glucuronidase**–driven estrogen recycling
(the estrobolome), and derive treatment targets from bacterial abundance ratios.

**Correct data type for this objective:** 16S rRNA / shotgun metagenomics of stool (or
vaginal/rectal) samples. Human gene-expression, whole-exome (WES), symptom and hormone-only
tables are *not* usable for the microbiome objective and are excluded.

---

## What is in this package

| Folder | Contents | Data status |
|---|---|---|
| `01_real_16S_collected/` | Accession lists + run metadata for 3 real 16S studies | **REAL** — genuine collected sources (FASTQ still to be downloaded & processed) |
| `02_harmonised_pooled_DEMO/` | `pooled_1345_samples_harmonised.csv` (1,320 rows) + `dataset_summary.json` | **SYNTHETIC / DEMO** — harmonised placeholder used to build & test the pipeline |
| `03_processed_derived/` | `microbiome_processed.csv` (720 rows) + `clinical_samples.csv` | **DERIVED** from the demo file (imputed, batch-corrected, ratios, labels) |
| `04_processing_scripts/` | `qiime2_process.sh` + `qiime2_to_pipeline.py` | **the path from accessions → real taxa tables** (QIIME2/DADA2) |
| `catalogue/` | `DATASET_CATALOGUE.csv` / `.md` — full list of all candidate datasets (USE / TEST-ONLY / EXCLUDE) | reference |

> **Please read this honestly:** the modelling file (`pooled_1345_...`) and everything derived
> from it are **synthetic placeholders**, as recorded in `dataset_summary.json`. They exist to
> develop and validate the analysis pipeline. The **real** collected data are the 16S accession
> lists in `01_real_16S_collected/`; their FASTQ must be downloaded and processed (QIIME2/DADA2)
> to produce the real taxa tables. This distinction is stated so the dataset is represented
> accurately in review.

---

## Real collected 16S studies (folder 01)

| Accession | Disease | Sample type | Runs (metadata) | Source |
|---|---|---|---|---|
| **PRJNA1145097** | Endometriosis | Stool | 50 | NCBI SRA |
| **PRJNA424567** | Endometriosis vs Control | Vaginal + rectal | 162 | NCBI SRA |
| **SRP077213** (Lindheim) | PCOS vs Control | Stool | 88 FASTQ (ENA filereport) | ENA/SRA |

Additional verified accessions to collect next (see catalogue): PRJNA722289 (endo), and the
14-study PCOS pool (PRJNA326866, PRJEB22972, PRJNA866344, PRJNA934689, PRJNA779930,
PRJNA899143, PRJNA786067, PRJNA760247, PRJNA737206, PRJNA622999, PRJNA694729, PRJNA634229,
PRJNA341567, PRJNA981428). Curated abundance tables are available from **GMrepo v3**.

---

## How to turn the collected accessions into real taxa tables

```bash
# 1) download FASTQ (SRA Toolkit)
prefetch --option-file 01_real_16S_collected/PRJNA1145097_endo_stool_SRR_Acc_List.txt
fasterq-dump --split-files <SRR_id> --outdir fastq/

# 2) process 16S -> taxa table (QIIME2 / DADA2)  [processing script available on request]

# 3) feed the taxa table into the gutDysbiosis pipeline
```

Alternatively, export curated abundance tables from GMrepo and convert with `gmrepo_adapter.py`.

See `DATA_DICTIONARY.md` for column definitions.
