"""Target-specific IL10 cis MR and pQTL colocalisation, complementing trans screen."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from analyze_mr import clump,outcome_join
from mr_statistics import mr,coloc

ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'data/processed/m1';T=ROOT/'results/tables'

def main():
    acc='GCST90274795';p=OUT/(acc+'.parquet')
    row={'accession':acc,'gene':'IL10','status':'source_unavailable','window':'gene_body_plus_minus_500kb','instrument_p':5e-8}
    if p.exists():
        c=json.loads((ROOT/'data/raw/m1/gene_IL10.json').read_text());d=pd.read_parquet(p)
        d=d[d.chrom.eq(int(c['seq_region_name']))&d.pos.between(c['start']-500000,c['end']+500000)]
        x=outcome_join(d);x=x[x.retained].drop_duplicates(['chrom','pos','ea','oa'])
        if len(x)>=50:
            result={'gene':'IL10','dataset':acc,'tissue':'plasma_protein','status':'estimated','qtl_rows':len(d),
                    'qtl_min_p':x.p.min(),'gwas_min_p':x.py.min(),'chrom':c['seq_region_name'],
                    'region_start':c['start']-500000,'region_end':c['end']+500000,'model':'single_causal_variant_ABF',
                    **coloc(x.beta,x.se,x.by,x.sy)}
            for prior in [1e-6,1e-4]:result['PP.H4_p12_'+str(prior)]=coloc(x.beta,x.se,x.by,x.sy,p12=prior)['PP.H4']
            result['interpretation']='support_H4' if result['PP.H4']>=.8 else 'no_strong_shared_variant_support'
            x.to_parquet(OUT/'IL10_pqtl_coloc_joined.parquet',index=False)
        else:result={'gene':'IL10','dataset':acc,'tissue':'plasma_protein','status':'too_few_shared_SNPs','nsnps':len(x)}
        prior=pd.read_csv(T/'M3_coloc_results.tsv',sep='\t');prior=prior[prior.dataset.ne(acc)]
        pd.concat([prior,pd.DataFrame([result])],ignore_index=True).to_csv(T/'M3_coloc_results.tsv',sep='\t',index=False)
        iv=clump(d,'IL10_cis',5e-8);iv=outcome_join(iv);iv=iv[iv.retained]
        row.update(mr(iv.beta,iv.se,iv.by,iv.sy));row['status']='estimated' if len(iv) else 'no_genomewide_significant_cis_IV'
        if len(iv):row.update(OR=float(np.exp(row['beta'])),OR_ci_low=float(np.exp(row['ci_low'])),OR_ci_high=float(np.exp(row['ci_high'])))
    pd.DataFrame([row]).to_csv(T/'M1_IL10_cis_MR.tsv',sep='\t',index=False)
    print(row,flush=True)

if __name__=='__main__':main()
