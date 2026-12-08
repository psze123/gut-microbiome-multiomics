"""Reported-association screen, signed effects from Catalog's direction field.

Single strongest valid instrument per trait is used for prioritization, avoiding
an unverified LD-independence assumption. SE is reconstructed from rounded P.
This screen is not a full-sumstats MR replication or absence-of-association test.
"""
import json
import sys
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import duckdb
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
from mr_statistics import mr
from extract_exposures import CORE

ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'data/processed/m1'

def main():
    use_ld='--ld' in sys.argv
    d=pd.read_csv(OUT/'catalog_associations_selected.tsv',sep='\t',dtype=str)
    d['chrom']=pd.to_numeric(d.CHR_ID,errors='coerce');d['pos']=pd.to_numeric(d.CHR_POS,errors='coerce')
    d['rsid']=d['STRONGEST SNP-RISK ALLELE'].str.extract(r'^(rs\d+)-[ACGT]$')
    d['ea']=d['STRONGEST SNP-RISK ALLELE'].str.extract(r'^rs\d+-([ACGT])$')
    sign=np.where(d['95% CI (TEXT)'].str.contains('decrease',case=False,na=False),-1,
         np.where(d['95% CI (TEXT)'].str.contains('increase',case=False,na=False),1,np.nan))
    d['bx']=pd.to_numeric(d['OR or BETA'],errors='coerce')*sign
    d['px']=pd.to_numeric(d['P-VALUE'],errors='coerce')
    d['sx']=np.abs(d.bx)/norm.isf(d.px/2)
    d['valid_effect']=d[['chrom','pos','ea','bx','px','sx','rsid']].notna().all(axis=1)&d.sx.gt(0)&d.px.gt(0)
    valid=d[d.valid_effect].drop_duplicates(['STUDY ACCESSION','rsid']).copy()
    con=duckdb.connect(str(OUT/'outcome.duckdb'),read_only=True)
    matched=con.execute('SELECT v.*, o.ref, o.alt, o.rsids, o.beta AS by0, o.se AS sy, o.p AS py, o.eaf AS ey FROM valid v JOIN outcome o ON v.chrom=o.chrom AND v.pos=o.pos').df();con.close()
    matched['allele_ok']=(matched.ea==matched.alt)|(matched.ea==matched.ref)
    matched['rsid_ok']=[str(r) in str(ids).split(',') for r,ids in zip(matched.rsid,matched.rsids)]
    matched['palindrome']=[set([a,b]) in [set('AT'),set('CG')] for a,b in zip(matched.ref,matched.alt)]
    matched=matched[matched.allele_ok&matched.rsid_ok&~matched.palindrome].copy()
    matched['by']=matched.by0*np.where(matched.ea==matched.alt,1,-1)
    matched.to_csv(OUT/'catalog_harmonized_snps.tsv',sep='\t',index=False)
    ld=None;ld_index={}
    if use_ld:
        from analyze_mr import prepare_reference
        ref=prepare_reference();base=OUT/'catalog_ld_matrix'
        pd.Series(matched.rsid.unique()).to_csv(str(base)+'.snps',index=False,header=False)
        cmd=[str(ref/'plink.exe'),'--bfile',str(ref/'eur'),'--extract',str(base)+'.snps','--make-bed','--out',str(base),'--memory','1024','--threads','2']
        subprocess.run(cmd,capture_output=True,check=True)
        cmd=[str(ref/'plink.exe'),'--bfile',str(base),'--r2','square','--out',str(base),'--memory','1024','--threads','2']
        subprocess.run(cmd,capture_output=True,check=True)
        ids=pd.read_csv(str(base)+'.bim',sep=r'\s+',header=None)[1].tolist()
        ld=np.loadtxt(str(base)+'.ld');ld_index={v:i for i,v in enumerate(ids)}
    rows=[]
    studies=pd.read_csv(OUT/'catalog_studies_selected.tsv',sep='\t')
    for _,s in studies.iterrows():
        a=s['STUDY ACCESSION']; x=matched[matched['STUDY ACCESSION']==a].sort_values('px')
        if use_ld:
            chosen=[]
            for j,r in x.iterrows():
                if r.rsid not in ld_index:continue
                if any(r.chrom==x.loc[k,'chrom'] and abs(r.pos-x.loc[k,'pos'])<=10000000 and ld[ld_index[r.rsid],ld_index[x.loc[k,'rsid']]]>.001 for k in chosen):continue
                chosen.append(j)
            x=x.loc[chosen]
        else:x=x.head(1)
        r={'accession':a,'cohort':s.cohort,'trait':s['DISEASE/TRAIT'],
           'catalog_records':int((d['STUDY ACCESSION']==a).sum()),'status':'no_usable_reported_instrument',
           'scope':'LD_clumped_reported_association_screen' if use_ld else 'strongest_reported_SNP_Wald_screen','SE_source':'derived_from_rounded_catalog_P'}
        if len(x):
            r.update(mr(x.bx,x.sx,x.by,x.sy,bootstrap=0));r.update(status='estimated',instrument=';'.join(x.rsid))
        rows.append(r)
    result=pd.DataFrame(rows);ok=result.p.notna();result.loc[ok,'FDR']=multipletests(result.loc[ok,'p'],method='fdr_bh')[1]
    result['tier']='screen_only_not_selected'
    result.loc[result.FDR.lt(.05),'tier']='Tier 1_screen_only'
    if 'egger_beta' in result:
        same=(np.sign(result.beta)==np.sign(result.egger_beta))&(np.sign(result.beta)==np.sign(result.median_beta))
        result.loc[result.p.lt(.05)&same&result.egger_intercept_p.gt(.05)&result.FDR.ge(.05),'tier']='Tier 2_screen_only'
    result.to_csv(ROOT/'results/tables/M1_MR_discovery_screen.tsv',sep='\t',index=False)
    hits=result[result.p.lt(.05)&~result.accession.isin(CORE)].sort_values('p')
    # Prioritize top discovery leads from each cohort for full summary-statistic MR.
    additions=[]
    for cohorts in [['DMP','FINRISK'],['CLSA'],['Zhao']]:
        additions+=hits[hits.cohort.isin(cohorts)].head(2).accession.tolist()
    if use_ld:
        additions=list(dict.fromkeys(json.loads((OUT/'screen_additions.json').read_text())+additions))
    (OUT/'screen_additions.json').write_text(json.dumps(additions,indent=2))
    print('screen',result.status.value_counts().to_dict(),'nominal',int(result.p.lt(.05).sum()),'q05',int(result.FDR.lt(.05).sum()),flush=True)
    print(hits.head(12)[['accession','cohort','trait','beta','p','FDR']].to_string(index=False),flush=True)
    print('additions',additions,flush=True)

if __name__=='__main__':main()
