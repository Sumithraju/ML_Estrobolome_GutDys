# Dataset list — Gut Estrobolome PCOS & Endometriosis project

**Objective:** predict PCOS / endometriosis from **gut bacterial taxa** (stool 16S) and their
link to **β-glucuronidase**. So the *only* correct data type is **16S rRNA / shotgun
metagenomics of stool (or vaginal/rectal) samples**. Human gene-expression, exome (WES),
symptom tables and hormone panels do **not** serve this objective.

---

## ✅ USE — real 16S microbiome (the true project data)

You already hold the accession lists/metadata for the first three; the FASTQ still has to be
downloaded and processed (QIIME2/DADA2) into a taxa table.

| Accession | Disease | Sample | Samples | Have metadata? |
|---|---|---|---|---|
| **PRJNA1145097** | Endometriosis | Stool | 50 | ✅ in this zip |
| **PRJNA424567** | Endo vs Control | Vaginal + rectal | 162 | ✅ in this zip |
| **SRP077213** (Lindheim) | PCOS vs Control | Stool | ~43 | ✅ ENA filereport in this zip |
| **PRJNA722289** | Endometriosis | Fecal + vaginal | ~182 | download |

### PCOS 14-study pool (verified accessions — download + process)
PRJNA326866 · PRJEB22972 · PRJNA866344 · PRJNA934689 · PRJNA779930 · PRJNA899143 ·
PRJNA786067 · PRJNA760247 · PRJNA737206 · PRJNA622999 · PRJNA694729 · PRJNA634229 ·
PRJNA341567 · PRJNA981428

### Curated abundance tables (no bioinformatics needed — fastest)
**GMrepo v3** — filter phenotype PCOS (MeSH D011085) / Endometriosis (D004715), export TSV,
then run through `gmrepo_adapter.py`. https://gmrepo.humangut.info

---

## ⚠️ TEST ONLY — synthetic (placeholders, NOT real biology)

Fine for building/testing the pipeline; **do not** report as findings.

- `pooled_1345_samples_harmonised.csv`  ← the current model trains on this (synthetic)
- `microbiome_abundance_synthetic.csv`, `microbiome_abundance_synthetic_v2.csv`
- `pcos_endo_datasets/**/*_synthetic.csv` (D1–D5)

---

## ❌ EXCLUDE — real but WRONG data type (no bacteria)

| File / dataset | What it is | Why excluded |
|---|---|---|
| `GDS4987` / `GSE48301` | Human endometrial gene-expression microarray | human RNA, no bacteria |
| `structured_endometriosis_data.csv` | 10,000-row symptom table | no taxa |
| `PCOS_infertility.csv` (Kaggle) | PCOS hormone/clinical (β-HCG, AMH) | no taxa (covariates only) |
| `EGAD00001004964` (EGA) | Whole-exome (WES) tissue BAM | human exome, no bacteria |

---

## Quick filter rule

- **KEEP** if it says: *16S rRNA, amplicon, metagenomic, shotgun, faecal/stool/gut microbiome*.
- **SKIP** if it says: *exome, WES, WGS of tissue/blood, SureSelect, microarray, gene expression, variant/mutation, symptom/clinical only*.

See `DATASET_LIST.csv` for the full machine-readable table and `real_16S_metadata/` for the
accession lists you already have.
