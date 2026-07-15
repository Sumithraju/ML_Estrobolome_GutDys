# Data dictionary

## `02_harmonised_pooled_DEMO/pooled_1345_samples_harmonised.csv` (1,320 rows) — SYNTHETIC/DEMO

| Column | Meaning | Units |
|---|---|---|
| sample_id | sample identifier | — |
| study | source study / batch | — |
| diagnosis | Control / PCOS / Endometriosis | — |
| sample_type | stool / fecal / vaginal / vaginal_rectal / clinical / unknown | — |
| country | country of origin (Unknown allowed) | — |
| Firmicutes | phylum relative abundance | % |
| Bacteroidetes | phylum relative abundance | % |
| Proteobacteria | phylum relative abundance | % |
| Bacteroides | genus relative abundance (primary β-glucuronidase producer) | % |
| Lactobacillus | genus relative abundance (protective) | % |
| Faecalibacterium | genus relative abundance (protective, butyrate) | % |
| Bifidobacterium | genus relative abundance (protective) | % |
| beta_glucuronidase | enzyme activity **proxy score** (NOT a measured assay) | proxy |
| shannon_diversity | alpha diversity index | — |

Missing values (~53% of taxa cells): clinical samples have no taxa; vaginal samples lack
Firmicutes/Bacteroidetes. Handled by 2-stage KNN imputation in the pipeline.

## `03_processed_derived/microbiome_processed.csv` (720 rows) — DERIVED

All of the above **taxa are z-scored per study** (batch-corrected), plus:

| Column | Definition |
|---|---|
| FB_ratio | Firmicutes / Bacteroidetes |
| BL_ratio | Bacteroides / Lactobacillus (key dysbiosis ratio) |
| Fae_Bact_ratio | Faecalibacterium / Bacteroides (protective vs harmful) |
| BG_Lacto_ratio | beta_glucuronidase / Lactobacillus (enzyme pressure) |
| dysbiosis_index | (Bacteroides + beta_glucuronidase) / (Lactobacillus + Faecalibacterium) |
| label | 0 = Control, 1 = Endometriosis, 2 = PCOS |

Ratios are computed on the imputed (positive) abundances, before z-scoring, so clinical
thresholds remain interpretable.

## `01_real_16S_collected/*_SraRunTable.csv` — real SRA run metadata

Standard NCBI SRA columns; key fields: Run (SRR id), BioProject, Organism (gut/vaginal
metagenome), Assay Type (AMPLICON = 16S), isolation_source / host_tissue_sampled,
Host_disease (endometriosis / control), Host_age. The `*_SRR_Acc_List.txt` files are the
plain SRR accession lists for bulk FASTQ download.
