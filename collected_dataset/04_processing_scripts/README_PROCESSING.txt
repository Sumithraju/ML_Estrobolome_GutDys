PROCESSING SCRIPTS — accession lists  ->  real taxa table
=========================================================
Run these on YOUR machine (QIIME2 must be installed). They turn the FASTQ you
download from the SRA accessions (folder 01_real_16S_collected/) into a real
bacterial taxa table in the exact schema the gutDysbiosis pipeline expects.

STEP 1  Download FASTQ (SRA Toolkit):
   prefetch --option-file ../01_real_16S_collected/PRJNA1145097_endo_stool_SRR_Acc_List.txt
   fasterq-dump --split-files <SRR_id> --outdir fastq/

STEP 2  Denoise + classify (QIIME2 / DADA2):
   ./qiime2_process.sh fastq/ qiime_out/ silva-138-nb-classifier.qza 250 220

STEP 3  Convert to pipeline schema:
   python3 qiime2_to_pipeline.py \
       --phylum qiime_out/table-L2.tsv --genus qiime_out/table-L6.tsv \
       --shannon qiime_out/exp-shannon/alpha-diversity.tsv \
       --metadata ../01_real_16S_collected/PRJNA1145097_endo_stool_SraRunTable.csv \
       --study PRJNA1145097 --sample-type stool --out PRJNA1145097_taxa.csv

Repeat per study, concatenate the CSVs, then run the gutDysbiosis pipeline.
NOTE: beta_glucuronidase is not measurable from 16S -> left blank (imputed by the
pipeline, or inferred with PICRUSt2). This is the honest limitation to state.
