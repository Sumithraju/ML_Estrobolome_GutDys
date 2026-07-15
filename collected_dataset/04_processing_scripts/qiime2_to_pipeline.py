#!/usr/bin/env python3
"""
qiime2_to_pipeline.py
Convert QIIME2 collapsed taxa tables (phylum L2 + genus L6) into the harmonised
schema used by the gutDysbiosis pipeline:

  sample_id, study, diagnosis, sample_type, country,
  Firmicutes, Bacteroidetes, Proteobacteria, Bacteroides, Lactobacillus,
  Faecalibacterium, Bifidobacterium, beta_glucuronidase, shannon_diversity

Handles NCBI phylum renames and the Lactobacillus genus split. beta_glucuronidase
cannot come from 16S -> left blank (impute later, or infer with PICRUSt2).

Usage:
  python3 qiime2_to_pipeline.py \
     --phylum table-L2.tsv --genus table-L6.tsv \
     --shannon exp-shannon/alpha-diversity.tsv \
     --metadata PRJNA1145097_endo_stool_SraRunTable.csv \
     --study PRJNA1145097 --sample-type stool --out taxa_table.csv
"""
import argparse, re
import pandas as pd, numpy as np

OUT_COLS = ['sample_id','study','diagnosis','sample_type','country',
            'Firmicutes','Bacteroidetes','Proteobacteria','Bacteroides','Lactobacillus',
            'Faecalibacterium','Bifidobacterium','beta_glucuronidase','shannon_diversity']

PHYLA = {'Firmicutes':{'firmicutes','bacillota'},
         'Bacteroidetes':{'bacteroidetes','bacteroidota'},
         'Proteobacteria':{'proteobacteria','pseudomonadota'}}
LACTO = {'lactobacillus','lacticaseibacillus','limosilactobacillus','lactiplantibacillus',
         'levilactobacillus','ligilactobacillus','companilactobacillus','latilactobacillus',
         'loigolactobacillus','lentilactobacillus','secundilactobacillus','fructilactobacillus'}
GENERA = {'Bacteroides':{'bacteroides'},'Lactobacillus':LACTO,
          'Faecalibacterium':{'faecalibacterium'},'Bifidobacterium':{'bifidobacterium'}}

def _norm(s): return re.sub(r'[^a-z0-9]+','',str(s).lower())

def read_qiime_tsv(path):
    """QIIME2 biom->tsv: header line starts with '# Constructed', row1 = '#OTU ID' + samples."""
    df = pd.read_csv(path, sep='\t', skiprows=1)
    df = df.rename(columns={df.columns[0]:'taxon'})
    df = df.set_index('taxon')
    return df   # rows = taxa strings, cols = samples

def last_rank(tax):  # 'd__Bacteria;p__Firmicutes;...;g__Bacteroides' -> lowest named token
    parts = [p.split('__')[-1] for p in str(tax).split(';')]
    parts = [p for p in parts if p and p.lower() not in ('','unassigned','__')]
    return parts[-1] if parts else str(tax)

def sum_matching(df, synonyms):
    syn = {_norm(s) for s in synonyms}
    mask = df.index.to_series().apply(lambda t: _norm(last_rank(t)) in syn)
    if mask.any(): return df[mask].sum(axis=0)
    return pd.Series(0.0, index=df.columns)

def to_relabund(df):
    tot = df.sum(axis=0).replace(0, np.nan)
    return df.divide(tot, axis=1) * 100.0

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--phylum', required=True); ap.add_argument('--genus', required=True)
    ap.add_argument('--shannon'); ap.add_argument('--metadata')
    ap.add_argument('--study', default='study'); ap.add_argument('--sample-type', default='stool')
    ap.add_argument('--country', default='Unknown'); ap.add_argument('--out', default='taxa_table.csv')
    a = ap.parse_args()

    ph = to_relabund(read_qiime_tsv(a.phylum))
    ge = to_relabund(read_qiime_tsv(a.genus))
    samples = list(ph.columns)

    out = pd.DataFrame({'sample_id': samples})
    for tgt, syn in PHYLA.items():   out[tgt] = sum_matching(ph, syn).reindex(samples).values
    for tgt, syn in GENERA.items():  out[tgt] = sum_matching(ge, syn).reindex(samples).values

    # shannon
    if a.shannon:
        sh = pd.read_csv(a.shannon, sep='\t', index_col=0)
        col = sh.columns[-1]
        out['shannon_diversity'] = out['sample_id'].map(sh[col]).values
    else:
        out['shannon_diversity'] = np.nan
    out['beta_glucuronidase'] = np.nan   # not available from 16S

    # metadata: map SRR -> diagnosis / country from an SraRunTable
    diag = pd.Series('unknown', index=samples); ctry = pd.Series(a.country, index=samples)
    if a.metadata:
        md = pd.read_csv(a.metadata)
        rc = next((c for c in md.columns if _norm(c) in ('run','runaccession','runid')), md.columns[0])
        dc = next((c for c in md.columns if re.search('disease|diagnos|host_disease|group',c,re.I)), None)
        cc = next((c for c in md.columns if re.search('country|geo',c,re.I)), None)
        md = md.set_index(rc)
        def lab(v):
            v=str(v).lower()
            if 'endometri' in v: return 'Endometriosis'
            if 'polycystic' in v or 'pcos' in v: return 'PCOS'
            if any(k in v for k in ('control','healthy','normal','health')): return 'Control'
            return 'unknown'
        for s in samples:
            if dc and s in md.index: diag[s] = lab(md.loc[s, dc])
            if cc and s in md.index: ctry[s] = md.loc[s, cc]
    out['diagnosis'] = out['sample_id'].map(diag).values
    out['country']   = out['sample_id'].map(ctry).values
    out['study'] = a.study; out['sample_type'] = a.sample_type

    out = out.reindex(columns=OUT_COLS)
    out.to_csv(a.out, index=False)
    print(f"[qiime2_to_pipeline] wrote {a.out}  shape={out.shape}")
    print(out[['diagnosis']].value_counts())
    print("Next: concatenate with data/raw and re-run the gutDysbiosis pipeline "
          "(beta_glucuronidase is blank -> imputed by Stage 02, or infer via PICRUSt2).")

if __name__ == '__main__':
    main()
