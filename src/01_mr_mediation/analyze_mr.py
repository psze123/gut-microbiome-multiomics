"""LD-clumped two-sample MR, reverse MR and two-step product mediation."""
import hashlib
import json
import re
import subprocess
import tarfile
import zipfile
from pathlib import Path
import duckdb
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from mr_statistics import mr,steiger_score,coloc

ROOT=Path(__file__).resolve().parents[2]; OUT=ROOT/'data/processed/m1';RAW=ROOT/'data/raw/m1'
TABLES=ROOT/'results/tables'; N={'DMP':7738,'FINRISK':5959,'CLSA':8192,'Zhao':14736}
NEFF=4/(1/33117+1/357549)

def prepare_reference():
    ref=OUT/'ld_reference';ref.mkdir(exist_ok=True)
    if not (ref/'plink.exe').exists():
        with zipfile.ZipFile(RAW/'plink_win64.zip') as z:
            (ref/'plink.exe').write_bytes(z.read('plink.exe'))
    if not all((ref/('eur.'+ext)).exists() for ext in ['bed','bim','fam']):
        archive=RAW/'1kg.v3.tgz'
        if not archive.exists():raise RuntimeError('Completed LD reference download required')
        source_hash=hashlib.file_digest(archive.open('rb'),'sha256').hexdigest()
        extracted=[]
        with tarfile.open(archive,'r:gz') as tar:
            for m in tar:
                name=Path(m.name).name.lower()
                if name in ['eur.bed','eur.bim','eur.fam']:
                    src=tar.extractfile(m)
                    with (ref/name).open('wb') as dst:
                        while block:=src.read(8*1024*1024):dst.write(block)
                    extracted.append(name)
        if set(extracted)!= {'eur.bed','eur.bim','eur.fam'}:raise RuntimeError('Incomplete EUR reference')
        (ROOT/'reports/m1/ld_reference.json').write_text(json.dumps({'url':'http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz','sha256':source_hash,'population':'1000_Genomes_phase3_EUR','files':extracted,'r2':.001,'window_kb':10000},indent=2))
        archive.unlink()
    return ref

def clump(d,label,p1=1e-5):
    ref=OUT/'ld_reference';base=OUT/('ld_'+label)
    z=d[d.p.lt(p1)].sort_values('p').drop_duplicates('rsid').copy()
    z=z[z.rsid.astype(str).str.fullmatch(r'rs\d+')]
    input_path=Path(str(base)+'.input.tsv');clumped_path=Path(str(base)+'.clumped')
    input_text=z[['rsid','p']].rename(columns={'rsid':'SNP','p':'P'}).to_csv(sep='\t',index=False,lineterminator='\n')
    if input_path.exists() and clumped_path.exists() and input_path.read_text().split()==input_text.split():
        c=pd.read_csv(clumped_path,sep=r'\s+')
        return z[z.rsid.isin(c.SNP)].copy()
    input_path.write_text(input_text)
    if z.empty:return z
    command=[str(ref/'plink.exe'),'--bfile',str(ref/'eur'),'--clump',str(base)+'.input.tsv',
        '--clump-p1',str(p1),'--clump-p2','1','--clump-r2','0.001','--clump-kb','10000',
        '--memory','1024','--threads','2','--out',str(base)]
    r=subprocess.run(command,capture_output=True,text=True,encoding='utf-8',errors='replace')
    if r.returncode:raise RuntimeError('PLINK failed '+r.stderr[-500:])
    path=Path(str(base)+'.clumped')
    if not path.exists():return z.iloc[:0]
    c=pd.read_csv(path,sep=r'\s+')
    return z[z.rsid.isin(c.SNP)].copy()

def outcome_join(d):
    con=duckdb.connect(str(OUT/'outcome.duckdb'),read_only=True)
    x=con.execute('SELECT d.*, o.ref, o.alt, o.beta AS by0, o.se AS sy, o.p AS py, o.eaf AS ey0 FROM d JOIN outcome o ON d.chrom=o.chrom AND d.pos=o.pos').df();con.close()
    forward=x.ea.eq(x.alt)&x.oa.eq(x.ref);reverse=x.ea.eq(x.ref)&x.oa.eq(x.alt)
    x['allele_match']=forward|reverse;x['by']=x.by0*np.where(forward,1,-1);x['ey']=np.where(forward,x.ey0,1-x.ey0)
    x['freq_match']=np.abs(x.eaf-x.ey)<.2
    x['palindrome']=[set([a,b]) in [set('AT'),set('CG')] for a,b in zip(x.ea,x.oa)]
    x['palindrome_ok']=~x.palindrome|((x.eaf-.5).abs().gt(.08)&(x.ey-.5).abs().gt(.08)&(np.abs(x.eaf-x.ey)<.1))
    x['retained']=x.allele_match&x.freq_match&x.palindrome_ok
    return x

def classify(d):
    d=d.copy();ok=d.p.notna();d['FDR']=np.nan
    d.loc[ok,'FDR']=multipletests(d.loc[ok,'p'],method='fdr_bh')[1]
    d['tier']='not_selected'
    for col in ['egger_beta','median_beta','egger_intercept_p']:
        if col not in d:d[col]=np.nan
    same=(np.sign(d.beta)==np.sign(d.egger_beta))&(np.sign(d.beta)==np.sign(d.median_beta))
    d['three_method_direction_agreement']=same
    d['egger_pleiotropy_flag']=d.egger_intercept_p.lt(.05)
    d.loc[d.p.lt(.05)&same&d.egger_intercept_p.gt(.05),'tier']='Tier 2'
    d.loc[d.FDR.lt(.05),'tier']='Tier 1'
    return d

def mediator_join(x,y):
    z=x.merge(y,on=['chrom','pos'],suffixes=('_x','_m'))
    f=z.ea_x.eq(z.ea_m)&z.oa_x.eq(z.oa_m);r=z.ea_x.eq(z.oa_m)&z.oa_x.eq(z.ea_m)
    z['mediator_beta']=z.beta_m*np.where(f,1,-1)
    em=np.where(f,z.eaf_m,1-z.eaf_m)
    pal=np.array([set([a,b]) in [set('AT'),set('CG')] for a,b in zip(z.ea_x,z.oa_x)])
    good=(f|r)&(abs(z.eaf_x-em)<.2)&(~pal|((abs(z.eaf_x-.5)>.08)&(abs(em-.5)>.08)&(abs(z.eaf_x-em)<.1)))
    return z[good].drop_duplicates('rsid_x')

def main():
    prepare_reference()
    s=pd.read_csv(OUT/'selected_traits.tsv',sep='\t').set_index('STUDY ACCESSION')
    full=[];reverse_rows=[];loos=[];ivsets={};files={};exclusions=[];locus_checks=[]
    y=pd.read_csv(OUT/'outcome_significant_unclumped.tsv',sep='\t')
    y['rsid']=y.rsids.str.split(',').str[0];y=y[y.eaf.between(.01,.99)]
    leads=clump(y,'outcome',5e-8);leads.to_csv(TABLES/'M1_reverse_outcome_instruments.tsv',sep='\t',index=False)
    for acc,info in s.iterrows():
        row={'accession':acc,'cohort':info.cohort,'trait':info['DISEASE/TRAIT'],'status':'source_unavailable','selection':'screen_driven' if acc in json.loads((OUT/'screen_additions.json').read_text()) else 'mechanism_prior'}
        p=OUT/(acc+'.parquet')
        if not p.exists():full.append(row);continue
        d=pd.read_parquet(p);files[acc]=d
        candidates=d[d.is_iv&((d.beta/d.se)**2).gt(10)]
        iv=clump(candidates,acc);ivsets[acc]=iv
        audit=outcome_join(iv);audit['accession']=acc;exclusions.append(audit)
        x=audit[audit.retained].copy()
        x.to_csv(OUT/(acc+'_mr_instruments.tsv'),sep='\t',index=False)
        r=mr(x.beta,x.se,x.by,x.sy)
        row.update(r);row.update(status='estimated' if len(x) else 'no_harmonized_independent_IV',n_source_IV=len(candidates),n_LD_clumped=len(iv))
        if len(x):row.update(OR=float(np.exp(row['beta'])),OR_ci_low=float(np.exp(row['ci_low'])),OR_ci_high=float(np.exp(row['ci_high'])))
        metadata_n=re.search(r'sample_size:\s*(\d+)',(RAW/(acc+'_meta.yaml')).read_text())
        trait_n=int(metadata_n.group(1)) if metadata_n else N[info.cohort]
        nx=float(x['n'].min()) if 'n' in x and x['n'].notna().any() else trait_n
        row['exposure_n_for_steiger']=nx
        if len(x):row.update(steiger_score(x.beta,x.se,nx,x.by,x.sy,NEFF))
        full.append(row)
        # A targeted sensitivity motivated by Chen et al.'s documented pleiotropic loci.
        if info.cohort=='CLSA' and len(x) and row['p']<.05:
            fads=json.loads((RAW/'gene_FADS1.json').read_text())
            omit=(x.chrom.eq(int(fads['seq_region_name']))&x.pos.between(fads['start']-500000,fads['end']+500000))|(x.chrom.eq(6)&x.pos.between(25000000,34000000))
            if omit.any():
                xx=x[~omit];r2=mr(xx.beta,xx.se,xx.by,xx.sy)
                locus_checks.append({'accession':acc,'trait':info['DISEASE/TRAIT'],'omitted_rsids':';'.join(x.loc[omit,'rsid']),
                    'status':'estimated' if len(xx) else 'all_instruments_in_pleiotropic_regions',**r2})
        if len(x)>2:
            for j in x.index:
                xx=x.drop(j);rr=mr(xx.beta,xx.se,xx.by,xx.sy,bootstrap=0)
                loos.append({'accession':acc,'omitted_rsid':x.loc[j,'rsid'],'beta':rr['beta'],'se':rr['se_random'],'p':rr['p']})
        rev=leads.merge(d,on=['chrom','pos'],suffixes=('_y','_x'))
        f=rev.ea.eq(rev.alt)&rev.oa.eq(rev.ref);r=rev.ea.eq(rev.ref)&rev.oa.eq(rev.alt)
        ex=np.where(f,rev.eaf_x,1-rev.eaf_x)
        pal=np.array([set([a,b]) in [set('AT'),set('CG')] for a,b in zip(rev.ref,rev.alt)])
        ok=(f|r)&(abs(ex-rev.eaf_y)<.2)&(~pal|((abs(ex-.5)>.08)&(abs(rev.eaf_y-.5)>.08)&(abs(ex-rev.eaf_y)<.1)))
        rev['aligned_beta']=rev.beta_x*np.where(f,1,-1);rev=rev[ok]
        rr=mr(rev.beta_y,rev.se_y,rev.aligned_beta,rev.se_x)
        reverse_rows.append({'accession':acc,'trait':info['DISEASE/TRAIT'],'status':'estimated' if len(rev) else 'not_estimable',**rr})
        print(acc,'IV',len(x),'beta',row.get('beta'),'p',row.get('p'),flush=True)
    results=classify(pd.DataFrame(full));results.to_csv(TABLES/'M1_MR_full_sensitivity.tsv',sep='\t',index=False)
    pd.concat(exclusions,ignore_index=True).to_csv(TABLES/'M1_harmonization_audit.tsv',sep='\t',index=False)
    pd.DataFrame(loos).to_csv(TABLES/'M1_leave_one_out.tsv',sep='\t',index=False)
    if locus_checks:pd.DataFrame(locus_checks).to_csv(TABLES/'M1_FADS_MHC_sensitivity.tsv',sep='\t',index=False)
    classify(pd.DataFrame(reverse_rows)).to_csv(TABLES/'M1_reverse_MR.tsv',sep='\t',index=False)
    forward=results.set_index('accession');med=[]
    for a,x in ivsets.items():
        if s.loc[a,'cohort'] not in ['DMP','FINRISK']:continue
        for b,y in files.items():
            if s.loc[b,'cohort'] not in ['CLSA','Zhao']:continue
            z=mediator_join(x,y)
            row={'microbe_accession':a,'microbe':s.loc[a,'DISEASE/TRAIT'],'mediator_accession':b,
                 'mediator':s.loc[b,'DISEASE/TRAIT'],'status':'not_estimable','overlap_note':'sample_overlap_not_fully_quantified; stage2_and_total_share_FinnGen'}
            ra=mr(z.beta_x,z.se_x,z.mediator_beta,z.se_m)
            row.update({'step1_'+k:v for k,v in ra.items()})
            rb=forward.loc[b];rt=forward.loc[a]
            if len(z) and pd.notna(rb.get('beta',np.nan)):
                a1,sa=ra['beta'],ra['se_random'];b1,sb=rb.beta,rb.se_random
                indirect=a1*b1;se=np.sqrt(b1*b1*sa*sa+a1*a1*sb*sb)
                row.update(status='estimated',step2_beta=b1,step2_se=sb,step2_p=rb.p,
                           indirect_beta=indirect,indirect_se=se,indirect_p=2*stats.norm.sf(abs(indirect/se)),
                           indirect_ci_low=indirect-1.96*se,indirect_ci_high=indirect+1.96*se,
                           total_beta=rt.get('beta'),total_p=rt.get('p'),
                           covariance_assumption='zero_step1_step2_covariance_approximation',
                           mediated_fraction=np.nan)
                # Do not report unstable ratios when total effect is unestablished.
                if pd.notna(rt.get('p')) and rt.p<.05 and rt.beta!=0:
                    row['mediated_fraction']=indirect/rt.beta
            med.append(row)
    med=pd.DataFrame(med);ok=med.indirect_p.notna();med['indirect_FDR']=np.nan
    med.loc[ok,'indirect_FDR']=multipletests(med.loc[ok,'indirect_p'],method='fdr_bh')[1]
    med['evidence']='exploratory_product_estimate'
    med['step1_FDR']=np.nan
    ok=med.step1_p.notna();med.loc[ok,'step1_FDR']=multipletests(med.loc[ok,'step1_p'],method='fdr_bh')[1]
    med['tier']='not_selected'
    same=(np.sign(med.step1_beta)==np.sign(med.step1_egger_beta))&(np.sign(med.step1_beta)==np.sign(med.step1_median_beta))
    med.loc[med.step1_p.lt(.05)&same&med.step1_egger_intercept_p.gt(.05)&med.indirect_p.lt(.05)&med.mediator_accession.map(forward.tier).isin(['Tier 1','Tier 2']),'tier']='Tier 2'
    med.loc[med.step1_FDR.lt(.05)&med.indirect_FDR.lt(.05)&med.mediator_accession.map(forward.FDR).lt(.05),'tier']='Tier 1'
    med.to_csv(TABLES/'M1_mediation_results.tsv',sep='\t',index=False)
    print('DONE',results.tier.value_counts().to_dict(),'mediation',len(med),flush=True)

if __name__=='__main__':main()
