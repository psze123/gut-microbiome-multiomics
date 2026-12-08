"""Batch paired reads -> chimera-filtered exact representatives -> RefSeq taxonomy.

Representatives are NOT denoised ASVs. Species calls are short-16S approximations.
"""
from common import *
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed
import gzip
import re
import subprocess
import pandas as pd
from Bio import SeqIO

EXE = RAW/'tools/vsearch.exe'
TEMP = ROOT/'.tmp/m2_16s'
SAMPLES = OUT/'samples'

def vs(args, logfile):
    # Relative paths avoid non-ASCII Windows filenames in the native executable.
    args=[str(a.relative_to(ROOT)) if isinstance(a,Path) else str(a) for a in args]
    with open(logfile,'a',encoding='utf8') as f:
        p=subprocess.run([str(EXE),'--no_progress','--threads','3',*args],cwd=ROOT,
                         stdout=f,stderr=f)
    if p.returncode:
        raise RuntimeError(f'VSEARCH failed: {logfile}')

def retrieve(row):
    if not isinstance(row.fastq_ftp,str) or len(row.fastq_ftp.split(';'))!=2:
        raise ValueError('No paired ENA FASTQ URLs')
    return [download('https://'+url, RAW/'fastq'/url.split('/')[-1],md5)
            for url,md5 in zip(row.fastq_ftp.split(';'),row.fastq_md5.split(';'))]

def resolve_links(manifest):
    """Query ENA run metadata for missing FASTQ URLs and record unarchived runs."""
    notes={}
    status_path=TABLES/'M2_sample_status.tsv'
    if status_path.exists():
        previous=pd.read_csv(status_path,sep='\t').fillna('')
        notes=dict(zip(previous.loc[previous.status=='unavailable','sample_id'],
                       previous.loc[previous.status=='unavailable','reason']))
    for i,row in manifest.iterrows():
        if isinstance(row.fastq_ftp,str) and row.fastq_ftp.strip():continue
        if row.sample_alias in notes:continue
        reason='ENA returned no paired FASTQ links'
        for attempt in range(2):
            try:
                r=requests.get('https://www.ebi.ac.uk/ena/portal/api/filereport',
                    params={'accession':row.run_accession,'result':'read_run',
                            'fields':'run_accession,fastq_ftp,fastq_md5','format':'json'},timeout=40)
                reason=f'HTTP {r.status_code}'
                r.raise_for_status();records=r.json()
                match=next((x for x in records if x.get('run_accession')==row.run_accession),{})
                urls=match.get('fastq_ftp','');md5=match.get('fastq_md5','')
                if len(urls.split(';'))==2 and len(md5.split(';'))==2:
                    manifest.loc[i,['fastq_ftp','fastq_md5']]=[urls,md5]
                    reason='ENA API recovered paired links';break
                reason=f'HTTP {r.status_code}: no paired FASTQ links'
            except requests.RequestException as exc:reason=str(exc)
        notes[row.sample_alias]=reason
        print(row.run_accession,reason,flush=True)
    return notes

def checkpoint(row):
    dest=SAMPLES/row.sample_alias
    stamp=dest/'complete.json'
    if not stamp.exists(): return False
    meta=json.loads(stamp.read_text())
    return all((dest/n).exists() and digest(dest/n)==h for n,h in meta['sha256'].items())

def process(row):
    if checkpoint(row): return
    sample=row.sample_alias
    paths=[RAW/'fastq'/u.split('/')[-1] for u in row.fastq_ftp.split(';')]
    work=TEMP/sample;work.mkdir(parents=True,exist_ok=True)
    dest=SAMPLES/sample;dest.mkdir(parents=True,exist_ok=True)
    logpath=dest/'vsearch.log'
    merged=work/'merged.fastq';filtered=work/'filtered.fasta'
    vs(['--fastq_mergepairs',paths[0],'--reverse',paths[1],'--fastqout',merged,
        '--fastq_minovlen',20,'--fastq_maxdiffs',10,'--fastq_maxdiffpct',10],logpath)
    vs(['--fastq_filter',merged,'--fastq_maxee',1,'--fastq_maxns',0,
        '--fastq_minlen',350,'--fastq_maxlen',500,'--fastaout',filtered],logpath)
    # Remove terminal primers only when present; the deposited reads may be trimmed.
    from Bio.Data.IUPACData import ambiguous_dna_values
    primer='CCTAYGGGRBGCASCAG'
    forward=re.compile('^'+''.join('['+ambiguous_dna_values[x]+']' for x in primer))
    from Bio.Seq import Seq
    reverse=str(Seq('GGACTACNNGGGTATCTAAT').reverse_complement())
    reverse=re.compile(''.join('['+ambiguous_dna_values[x]+']' for x in reverse)+'$')
    trimmed=work/'trimmed.fasta';n_filtered=0;primer_trimmed=0
    with open(trimmed,'w') as f:
        for record in SeqIO.parse(filtered,'fasta'):
            seq=str(record.seq);new=reverse.sub('',forward.sub('',seq))
            primer_trimmed+=new!=seq;n_filtered+=1
            f.write('>'+record.id+'\n'+new+'\n')
    derep=work/'derep.fasta';nonchim=work/'nonchim.fasta'
    vs(['--derep_fulllength',trimmed,'--output',derep,'--sizeout','--relabel_sha1',
        '--minuniquesize',2],logpath)
    vs(['--uchime_denovo',derep,'--nonchimeras',nonchim,'--sizein','--sizeout',
        '--uchimeout',dest/'chimera_audit.tsv'],logpath)
    hits=work/'hits.tsv'
    vs(['--usearch_global',nonchim,'--db',RAW/'refseq16s.fasta','--id',0.97,
        '--query_cov',0.95,'--strand','both','--maxaccepts',64,'--maxrejects',256,
        '--top_hits_only','--qmask','none','--dbmask','none',
        '--userout',hits,'--userfields','query+target+id+qcov'],logpath)
    tax=pd.read_csv(OUT/'reference_taxonomy.tsv',sep='\t').set_index('reference')
    assignments={}
    if hits.stat().st_size:
        h=pd.read_csv(hits,sep='\t',names=['query','reference','identity','coverage'])
        h=h.join(tax[['genus','species']],on='reference')
        for q,g in h.groupby('query',sort=False):
            genera=sorted(g.genus.unique());species=sorted(g.species.unique())
            assignments[q]=(genera[0] if len(genera)==1 else 'Unclassified',
                species[0] if len(species)==1 and g.identity.max()>=99 else 'Unresolved_species',
                float(g.identity.max()),';'.join(g.reference),len(genera),len(species))
    reps=[]
    for rec in SeqIO.parse(nonchim,'fasta'):
        abundance=int(re.search(r';size=(\d+)',rec.id)[1])
        genus,species,identity,refs,ng,ns=assignments.get(rec.id,('Unclassified','Unresolved_species',None,'',0,0))
        reps.append({'sequence_id':rec.id.split(';')[0],'sequence':str(rec.seq),'count':abundance,
                     'genus':genus,'species_approx':species,'identity_pct':identity,
                     'reference_hits':refs,'n_best_genera':ng,'n_best_species':ns})
    df=pd.DataFrame(reps)
    df.to_parquet(dest/'representatives.parquet',index=False)
    text=logpath.read_text(errors='replace')
    pairs=int(re.findall(r'(\d+)\s+Pairs',text)[-1])
    n_merged=int(re.findall(r'(\d+)\s+Merged',text)[-1])
    n_derep=sum(int(re.search(r';size=(\d+)',r.id)[1]) for r in SeqIO.parse(derep,'fasta'))
    qc={'sample_id':sample,'run_accession':row.run_accession,
        'group':'dRCT' if sample.startswith('RCT') else 'Control','raw_pairs':pairs,
        'merged_pairs':n_merged,'quality_pass_pairs':n_filtered,'primer_trimmed_pairs':primer_trimmed,
        'non_singleton_pairs':n_derep,'nonchimeric_pairs':int(df['count'].sum()),
        'representative_sequences':len(df),'genus_assigned_pairs':int(df.loc[df.genus!='Unclassified','count'].sum()),
        'species_approx_assigned_pairs':int(df.loc[df.species_approx!='Unresolved_species','count'].sum())}
    assert pairs==int(row.read_count) and 0<qc['nonchimeric_pairs']<=n_derep<=n_filtered<=n_merged<=pairs
    assert pd.read_parquet(dest/'representatives.parquet')['count'].sum()==qc['nonchimeric_pairs']
    (dest/'qc.json').write_text(json.dumps(qc,indent=2),encoding='utf8')
    (dest/'complete.json').write_text(json.dumps({'sha256':{n:digest(dest/n) for n in
        ['representatives.parquet','qc.json']},'pipeline_sha256':digest(Path(__file__))}),encoding='utf8')
    # Only discard this sample's downloaded/intermediate files after persisted count checks.
    for p in [*paths,*work.iterdir()]:
        if p.resolve().is_relative_to(ROOT.resolve()) and p.is_file(): p.unlink()
    work.rmdir()
    print('16S DONE',sample,'nonchimeric pairs',qc['nonchimeric_pairs'],flush=True)

def combine(manifest):
    qcs=[];long=[]
    for row in manifest.itertuples():
        if not checkpoint(row):continue
        d=SAMPLES/row.sample_alias
        qcs.append(json.loads((d/'qc.json').read_text()))
        x=pd.read_parquet(d/'representatives.parquet');x['sample_id']=row.sample_alias
        long.append(x)
    pd.DataFrame(qcs).to_csv(TABLES/'M2_16S_sample_QC.tsv',sep='\t',index=False)
    if not long:return
    df=pd.concat(long,ignore_index=True)
    for column,name in [('genus','genus'),('species_approx','species_approx')]:
        counts=df.groupby(['sample_id',column])['count'].sum().unstack(fill_value=0)
        counts.to_parquet(OUT/f'PRJNA1512149_{name}_counts.parquet')
    df.drop(columns='sequence').to_parquet(OUT/'PRJNA1512149_representative_counts_taxonomy.parquet',index=False)

def main():
    if not (RAW/'refseq16s.fasta').exists():
        from prepare import main as prepare
        prepare()
    parser=argparse.ArgumentParser();parser.add_argument('--limit',type=int,default=121)
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--download-workers',type=int,default=4)
    args=parser.parse_args()
    (OUT/'16s_failure.txt').unlink(missing_ok=True)
    (OUT/'16s_complete.json').unlink(missing_ok=True)
    manifest=pd.read_csv(ROOT/'data/raw/clinical_16s_PRJNA1512149/ena_run_manifest.tsv',sep='\t').iloc[:args.limit].copy()
    notes=resolve_links(manifest)
    manifest.to_csv(OUT/'ena_resolved_manifest.tsv',sep='\t',index=False)
    status={r.sample_alias:{'sample_id':r.sample_alias,'run_accession':r.run_accession,
        'group':'dRCT' if r.sample_alias.startswith('RCT') else 'Control',
        'status':'complete' if checkpoint(r) else ('pending' if isinstance(r.fastq_ftp,str) and r.fastq_ftp.strip() else 'unavailable'),
        'reason':notes.get(r.sample_alias,'')} for r in manifest.itertuples()}
    def save_status():
        pd.DataFrame(status.values()).to_csv(TABLES/'M2_sample_status.tsv',sep='\t',index=False)
    save_status()
    pending=[r for r in manifest.itertuples() if status[r.sample_alias]['status']=='pending']
    for start in range(0,len(pending),12):
        batch=pending[start:start+12]
        print('BATCH',start//12+1,'samples',len(batch),flush=True)
        workers=min(args.workers,2) if (OUT/'flux_draining.flag').exists() else args.workers
        print('16S WORKERS',workers,flush=True)
        with ThreadPoolExecutor(args.download_workers) as downloads, ProcessPoolExecutor(workers) as processing:
            jobs={}
            futures={downloads.submit(retrieve,r):r for r in batch}
            for future in as_completed(futures):
                row=futures[future]
                try:
                    future.result()
                    jobs[processing.submit(process_record,row._asdict())]=row
                except Exception as exc:
                    status[row.sample_alias].update(status='download_failed',reason=str(exc))
                    print('SKIP',row.sample_alias,str(exc),flush=True)
            # Plain dictionaries survive spawn; pandas namedtuples do not.
            for future in as_completed(jobs):
                row=jobs[future]
                try:future.result();status[row.sample_alias]['status']='complete'
                except Exception as exc:
                    status[row.sample_alias].update(status='processing_failed',reason=str(exc))
                    print('FAILED',row.sample_alias,str(exc),flush=True)
        save_status()
        # Bounded download attempts are finished; keep the reason, not failed raw files.
        for row in batch:
            if status[row.sample_alias]['status']!='download_failed':continue
            for url in row.fastq_ftp.split(';'):
                target=RAW/'fastq'/url.split('/')[-1]
                assert target.resolve().is_relative_to((RAW/'fastq').resolve())
                for path in [target,target.with_suffix(target.suffix+'.part'),
                             target.with_suffix(target.suffix+'.sha256.json')]:
                    path.unlink(missing_ok=True)
    combine(manifest)
    fastq_dir=(RAW/'fastq').resolve()
    assert fastq_dir.is_relative_to(ROOT.resolve())
    for path in fastq_dir.glob('*.fastq.gz*'):
        assert path.resolve().is_relative_to(fastq_dir)
        path.unlink()
    (OUT/'16s_complete.json').write_text(json.dumps({'available_samples':[
        s for s,r in status.items() if r['status']=='complete']}),encoding='utf8')

def process_record(record):
    from types import SimpleNamespace
    process(SimpleNamespace(**record))

if __name__=='__main__':
    try:main()
    except Exception as exc:
        (OUT/'16s_failure.txt').write_text(str(exc),encoding='utf8')
        raise
