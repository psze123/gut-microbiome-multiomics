"""Stream compressed harmonised GWAS once; retain IVs and required query sites."""
import concurrent.futures as cf
import gzip
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
import pandas as pd
import numpy as np
from bs4 import BeautifulSoup

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'src/00_setup'))
from init_env_and_probe import fetch
RAW=ROOT/'data/raw/m1'; OUT=ROOT/'data/processed/m1'; OUT.mkdir(exist_ok=True)

# Prespecified mechanism-focused panel, with screen-driven additions saved separately.
CORE=['GCST90027797','GCST90027793','GCST90027791','GCST90027855',
      'GCST90027856','GCST90027757','GCST90027754','GCST90027590',
      'GCST90027647','GCST90027554','GCST90032379',
      'GCST90199650','GCST90199683','GCST90199686','GCST90199759',
      'GCST90199877','GCST90200050','GCST90200002','GCST90200441',
      'GCST90200302','GCST90200066','GCST90200306','GCST90274795']

def studies():
    return pd.read_csv(OUT/'catalog_studies_selected.tsv',sep='\t').set_index('STUDY ACCESSION')

def normalize(d):
    if 'hm_beta' in d:
        mapping={'hm_rsid':'rsid','hm_chrom':'chrom','hm_pos':'pos','hm_other_allele':'oa',
                 'hm_effect_allele':'ea','hm_beta':'beta','hm_effect_allele_frequency':'eaf',
                 'standard_error':'se','p_value':'p'}
    else:
        mapping={'rsid':'rsid','chromosome':'chrom','base_pair_location':'pos',
                 'other_allele':'oa','effect_allele':'ea','beta':'beta',
                 'effect_allele_frequency':'eaf','standard_error':'se','p_value':'p'}
    z=d[list(mapping)].rename(columns=mapping).copy()
    for col in ['chrom','pos','beta','eaf','se','p']:
        z[col]=pd.to_numeric(z[col],errors='coerce')
    if 'n' in d: z['n']=pd.to_numeric(d['n'],errors='coerce')
    return z

def extract(acc, extra_sites=None):
    dest=OUT/(acc+'.parquet'); ck=OUT/(acc+'.checkpoint.json')
    if ck.exists() and dest.exists():
        print(acc,'checkpoint',flush=True);return json.loads(ck.read_text())
    info=studies().loc[acc]
    base=info['SUMMARY STATS LOCATION'].replace('http://','https://').replace('ftp://','https://').rstrip('/')+'/harmonised/'
    directory=fetch(base,'data/raw/m1/'+acc+'_directory.html',limit=1000000)
    if not directory: return {'accession':acc,'status':'directory_unavailable'}
    links=[a['href'] for a in BeautifulSoup(directory.read_text(),'html.parser').find_all('a',href=True) if a['href'].endswith('.h.tsv.gz')]
    if acc+'.h.tsv.gz' in links: links=[acc+'.h.tsv.gz']
    if len(links)!=1: return {'accession':acc,'status':'ambiguous_data_file'}
    url=base+links[0]
    meta=fetch(url+'-meta.yaml','data/raw/m1/'+acc+'_meta.yaml',limit=1000000)
    if meta is None or 'genome_assembly: GRCh38' not in meta.read_text():
        return {'accession':acc,'status':'GRCh38_not_verified'}
    reverse=pd.read_csv(OUT/'outcome_significant_unclumped.tsv',sep='\t')
    sites=set(zip(reverse.chrom.astype(int),reverse.pos.astype(int)))
    if extra_sites: sites.update(extra_sites)
    # pQTL regional slice for IL10; TSS/end verified separately for eQTL windows.
    coord=json.loads((RAW/'gene_IL10.json').read_text())
    il10_window=(int(coord['seq_region_name']),coord['start']-500000,coord['end']+500000)
    kept=[]; scanned=0
    # Bounded local gzip staging preserves progress when the peer drops a long transfer.
    # At most two files coexist; the full uncompressed TSV is never written.
    compressed=ROOT/'.tmp'/f'{acc}.h.tsv.gz.part'
    attempts=[]
    for attempt in range(2):
        transfer=subprocess.run(['curl.exe','-L','--fail','--silent','--show-error','--connect-timeout','30',
            '--max-time','1200','--speed-time','60','--speed-limit','1000','--max-filesize','1000000000',
            '--continue-at','-','--output',str(compressed),'--write-out','%{http_code}',
            '--dump-header',str(ROOT/f'.tmp/{acc}_response_headers.txt'),url],capture_output=True,text=True)
        attempts.append({'attempt':attempt+1,'http_status':transfer.stdout.strip(),'exit_code':transfer.returncode,'error':transfer.stderr[-400:]})
        print(acc,'transfer',attempts[-1],flush=True)
        if transfer.returncode==0:break
    if transfer.returncode:
        return {'accession':acc,'status':'download_incomplete','attempts':attempts}
    source_sha=hashlib.file_digest(compressed.open('rb'),'sha256').hexdigest()
    try:
        with gzip.open(compressed,'rb') as stream:
            for d in pd.read_csv(stream,sep='\t',chunksize=150000,low_memory=False):
                scanned+=len(d); z=normalize(d)
                if scanned%1500000==0: print(acc,'rows_scanned',scanned,flush=True)
                good=z[['chrom','pos','beta','se','p','eaf']].notna().all(axis=1)&z.se.gt(0)&z.p.between(0,1)&z.eaf.between(.01,.99)
                z=z.loc[good]
                iv=z.p.lt(1e-5)
                query=pd.Series(list(zip(z.chrom.astype(int),z.pos.astype(int))),index=z.index).isin(sites)
                region=(z.chrom.eq(il10_window[0])&z.pos.between(*il10_window[1:])) if acc=='GCST90274795' else pd.Series(False,index=z.index)
                k=z.loc[iv|query|region].copy()
                k['is_iv']=iv.loc[k.index];k['is_query']=query.loc[k.index];k['is_coloc']=region.loc[k.index]
                kept.append(k)
        z=pd.concat(kept,ignore_index=True).drop_duplicates(['chrom','pos','ea','oa'])
        z['chrom']=z.chrom.astype(int);z['pos']=z.pos.astype(int)
        z.to_parquet(dest,index=False)
        state={'accession':acc,'trait':info['DISEASE/TRAIT'],'cohort':info.cohort,
               'url':url,'rows_scanned':scanned,'rows_retained':len(z),'iv_rows':int(z.is_iv.sum()),
               'build':'GRCh38','MAF_min':.01,'iv_p_threshold':1e-5,
               'sha256':hashlib.sha256(dest.read_bytes()).hexdigest(),'source_sha256':source_sha,
               'download_attempts':attempts,'status':'complete'}
        ck.write_text(json.dumps(state,indent=2),encoding='utf-8');print(json.dumps(state),flush=True)
        compressed.unlink()
        return state
    except Exception as e:
        state={'accession':acc,'status':'failed','error':str(e),'download_attempts':attempts}
        print(json.dumps(state),flush=True);return state

def main():
    stage=sys.argv[1] if len(sys.argv)>1 else 'microbe'
    s=studies(); panel=CORE.copy()
    extra=OUT/'screen_additions.json'
    if extra.exists(): panel+=json.loads(extra.read_text())
    panel=list(dict.fromkeys(panel))
    s.loc[panel].reset_index().to_csv(OUT/'selected_traits.tsv',sep='\t',index=False)
    microbes=[a for a in panel if s.loc[a,'cohort'] in ['DMP','FINRISK']]
    chosen=microbes if stage=='microbe' else [a for a in panel if a not in microbes]
    sites=set()
    if stage!='microbe':
        for a in microbes:
            if (OUT/(a+'.parquet')).exists():
                d=pd.read_parquet(OUT/(a+'.parquet'));d=d[d.is_iv]
                sites.update(zip(d.chrom,d.pos))
    with cf.ThreadPoolExecutor(max_workers=2) as ex:
        results=list(ex.map(lambda a:extract(a,sites),chosen))
    (ROOT/f'reports/m1/extraction_{stage}.json').write_text(json.dumps(results,indent=2),encoding='utf-8')

if __name__=='__main__': main()
