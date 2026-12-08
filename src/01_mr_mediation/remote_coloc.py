"""Read tabix-indexed eQTL regions with HTTP ranges; never download full QTL files."""
import concurrent.futures as cf
import gzip
import io
import json
import struct
import subprocess
import sys
import zlib
from pathlib import Path
import duckdb
import numpy as np
import pandas as pd
from mr_statistics import coloc

ROOT=Path(__file__).resolve().parents[2]; RAW=ROOT/'data/raw/m1'; OUT=ROOT/'data/processed/m1'
sys.path.insert(0,str(ROOT/'src/00_setup'))
from init_env_and_probe import fetch
GENES=['IL10','APOE','ANGPTL4','CLDN14','FTH1','FTL','SLC3A2']

def index_chunks(path,chrom,start,end):
    data=gzip.decompress(path.read_bytes());stream=io.BytesIO(data)
    if stream.read(4)!=b'TBI\x01': raise ValueError('Not a tabix index')
    nref,fmt,cseq,cbeg,cend,meta,skip,lnm=struct.unpack('<8i',stream.read(32))
    names=stream.read(lnm).rstrip(b'\0').decode().split('\0')
    beg=start-1; end0=end-1
    bins={0}
    for shift,offset in [(26,1),(23,9),(20,73),(17,585),(14,4681)]:
        bins.update(range(offset+(beg>>shift),offset+(end0>>shift)+1))
    chunks=[]
    for name in names:
        nb=struct.unpack('<i',stream.read(4))[0]
        for _ in range(nb):
            b,nc=struct.unpack('<Ii',stream.read(8)); pairs=[struct.unpack('<QQ',stream.read(16)) for _ in range(nc)]
            if name.removeprefix('chr')==str(chrom) and b in bins:chunks.extend(pairs)
        ni=struct.unpack('<i',stream.read(4))[0];stream.seek(ni*8,1)
    chunks=sorted(set(chunks));merged=[]
    for a,b in chunks:
        if merged and a<=merged[-1][1]:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
        else: merged.append((a,b))
    return merged

def range_bytes(url,a,b):
    # One request per merged region. A cap prevents accidental whole-file transfer.
    r=subprocess.run(['curl.exe','-L','-f','-sS','--connect-timeout','30','--max-time','150',
        '--range',f'{a}-{b}','--max-filesize',str(b-a+1),url],capture_output=True)
    if r.returncode:raise RuntimeError(r.stderr.decode(errors='replace')[:300])
    if len(r.stdout)>b-a+1:raise RuntimeError('Server ignored byte range')
    return r.stdout

def bgzf_slice(raw,base=0,vstart=0,vend=None):
    cursor=0;parts=[]
    while cursor+18<=len(raw):
        size=struct.unpack_from('<H',raw,cursor+16)[0]+1
        if cursor+size>len(raw): break
        block=zlib.decompress(raw[cursor:cursor+size],31)
        absolute=base+cursor
        left=max(0,(vstart&65535) if absolute==(vstart>>16) else 0)
        right=(vend&65535) if vend is not None and absolute==(vend>>16) else len(block)
        if vend is not None and absolute>(vend>>16): break
        parts.append(block[left:right]);cursor+=size
    return b''.join(parts)

def regional_eqtl(dataset,gene):
    dest=OUT/f'{dataset}_{gene}_eqtl.parquet'
    if dest.exists():return pd.read_parquet(dest)
    paths=pd.read_csv(RAW/'eqtl_paths.tsv',sep='\t').set_index('dataset_id')
    info=paths.loc[dataset];url=info.ftp_path.replace('ftp://','https://')
    idx=fetch(url+'.tbi',f'data/raw/m1/{dataset}.tbi',limit=20000000)
    if idx is None: raise RuntimeError('tabix index unavailable')
    coord=json.loads((RAW/f'gene_{gene}.json').read_text())
    chrom=coord['seq_region_name'];start=max(1,coord['start']-500000);end=coord['end']+500000
    header_file=RAW/f'{dataset}_header.txt'
    if header_file.exists():header=header_file.read_text()
    else:
        header=bgzf_slice(range_bytes(url,0,65535)).decode().splitlines()[0].lstrip('#')
        header_file.write_text(header)
    parts=[]
    for a,b in index_chunks(idx,chrom,start,end):
        if (b>>16)-(a>>16)>200000000:raise RuntimeError('Single range exceeds 200 MB cap')
        raw=range_bytes(url,a>>16,(b>>16)+65535)
        payload=bgzf_slice(raw,a>>16,a,b)
        if not payload:continue
        d=pd.read_csv(io.BytesIO(payload),sep='\t',names=header.split('\t'),low_memory=False)
        # Index chunks include neighbouring traits and records outside the window.
        use=d['gene_id'].astype(str).str.split('.').str[0].eq(coord['id'])
        use &= pd.to_numeric(d.position,errors='coerce').between(start,end)
        parts.append(d[use])
    d=pd.concat(parts,ignore_index=True) if parts else pd.DataFrame(columns=header.split('\t'))
    d=d.drop_duplicates(['variant','gene_id']);d.to_parquet(dest,index=False)
    print(dataset,gene,'regional rows',len(d),flush=True)
    return d

def run_one(task):
    dataset,gene=task
    try:
        d=regional_eqtl(dataset,gene)
        coord=json.loads((RAW/f'gene_{gene}.json').read_text())
        info=pd.read_csv(RAW/'eqtl_paths.tsv',sep='\t').set_index('dataset_id').loc[dataset]
        row={'gene':gene,'dataset':dataset,'tissue':info.study_label+'_'+info.tissue_label.replace(' ','_'),
             'sample_size':int(info.sample_size),
             'status':'no_testable_cis_records','region_start':coord['start']-500000,'region_end':coord['end']+500000,
             'chrom':coord['seq_region_name'],'qtl_rows':len(d),'window':'gene_body_plus_minus_500kb',
             'gene_id':coord['id'],'model':'single_causal_variant_ABF'}
        if d.empty:return row
        d['chrom']=pd.to_numeric(d.chromosome,errors='coerce');d['pos']=pd.to_numeric(d.position,errors='coerce')
        con=duckdb.connect(str(OUT/'outcome.duckdb'),read_only=True)
        x=con.execute('SELECT d.*, o.beta AS gwas_beta, o.se AS gwas_se, o.p AS gwas_p FROM d JOIN outcome o ON d.chrom=o.chrom AND d.pos=o.pos AND d.ref=o.ref AND d.alt=o.alt').df();con.close()
        x=x.replace([np.inf,-np.inf],np.nan).dropna(subset=['beta','se','gwas_beta','gwas_se'])
        x=x[x.se.gt(0)&x.gwas_se.gt(0)&x.maf.ge(.01)].drop_duplicates(['chrom','pos','ref','alt'])
        x.to_parquet(OUT/f'{dataset}_{gene}_coloc_joined.parquet',index=False)
        if len(x)<50:row.update(status='too_few_shared_SNPs',nsnps=len(x));return row
        row.update(coloc(x.beta,x.se,x.gwas_beta,x.gwas_se))
        for prior in [1e-6,1e-4]:
            row['PP.H4_p12_'+str(prior)]=coloc(x.beta,x.se,x.gwas_beta,x.gwas_se,p12=prior)['PP.H4']
        row.update(status='estimated',qtl_min_p=x.pvalue.min(),gwas_min_p=x.gwas_p.min(),
                   interpretation='support_H4' if row['PP.H4']>=.8 else 'no_strong_shared_variant_support')
        return row
    except Exception as e:
        print('QTL_ERROR',dataset,gene,str(e),flush=True)
        return {'gene':gene,'dataset':dataset,'status':'source_or_query_unavailable','reason':str(e)}

def main():
    tasks=[('QTD000216',g) for g in GENES]+[('QTD000356','IL10'),('QTD000261','CLDN14')]
    # Fetch each shared index before concurrent regional work.
    paths=pd.read_csv(RAW/'eqtl_paths.tsv',sep='\t').set_index('dataset_id')
    for dataset in dict.fromkeys(t[0] for t in tasks):
        fetch(paths.loc[dataset,'ftp_path'].replace('ftp://','https://')+'.tbi',f'data/raw/m1/{dataset}.tbi',limit=20000000)
    with cf.ThreadPoolExecutor(max_workers=2) as ex: rows=list(ex.map(run_one,tasks))
    pd.DataFrame(rows).to_csv(ROOT/'results/tables/M3_coloc_results.tsv',sep='\t',index=False)
    print(pd.DataFrame(rows).to_string(index=False),flush=True)

if __name__=='__main__':main()
