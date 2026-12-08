"""Fixed genus models; bounded workers consume completed 16S checkpoints."""
from common import *
import argparse
from concurrent.futures import ProcessPoolExecutor,wait,FIRST_COMPLETED
import contextlib
import gc
import shutil
import numpy as np
import pandas as pd
from micom.workflows import build,grow
from micom.qiime_formats import load_qiime_manifest,load_qiime_medium
DB=RAW/'agora201_refseq216_genus_1.qza'
FLUX=OUT/'flux_samples'

def solve(sample):
    dest=FLUX/sample;dest.mkdir(parents=True,exist_ok=True)
    stamp=dest/'complete.json'
    if stamp.exists():return sample,None
    try:
        rep=pd.read_parquet(OUT/'samples'/sample/'representatives.parquet')
        c=rep.loc[rep.genus!='Unclassified'].groupby('genus')['count'].sum()
        rel=c/c.sum();available=set(load_qiime_manifest(str(DB)).genus)
        matched=rel[rel.index.isin(available)&(rel>=.001)]
        coverage={'sample_id':sample,'classified_genus_pairs':int(c.sum()),
                  'model_genus_count':len(matched),'modeled_fraction_of_classified':matched.sum(),
                  'unmatched_genera':';'.join(rel.index[~rel.index.isin(available)]),
                  'below_cutoff_fraction':rel[rel<.001].sum()}
        (dest/'coverage.json').write_text(json.dumps(coverage),encoding='utf8')
        work=ROOT/'.tmp/m2_models'/sample;work.mkdir(parents=True,exist_ok=True)
        taxonomy=pd.DataFrame({'id':matched.index,'genus':matched.index,'abundance':matched.values,'sample_id':sample})
        taxonomy.to_csv(dest/'taxonomy.tsv',sep='\t',index=False)
        with open(dest/'solver.log','w',encoding='utf8') as f,contextlib.redirect_stdout(f),contextlib.redirect_stderr(f):
            manifest=build(taxonomy,str(DB),str(work),cutoff=.001,threads=1,solver='hybrid')
            manifest.to_csv(dest/'build_manifest.tsv',sep='\t',index=False)
            medium=load_qiime_medium(str(RAW/'western_diet_gut.qza'))
            result=grow(manifest,str(work),medium,tradeoff=.5,threads=1,strategy='pFBA')
        if result.growth_rates.empty or result.exchanges.empty:raise RuntimeError('No successful MICOM solution')
        assert np.isfinite(result.exchanges.flux).all()
        for name,df in [('growth',result.growth_rates),('exchanges',result.exchanges),('annotations',result.annotations)]:
            df.to_parquet(dest/(name+'.parquet'),index=False)
        names=['growth.parquet','exchanges.parquet','annotations.parquet','taxonomy.tsv','build_manifest.tsv']
        stamp.write_text(json.dumps({'sha256':{n:digest(dest/n) for n in names},'tradeoff':.5,
            'strategy':'pFBA','cutoff':.001,'solver':'hybrid'}),encoding='utf8')
        assert work.resolve().is_relative_to((ROOT/'.tmp/m2_models').resolve())
        shutil.rmtree(work);del result;gc.collect()
        return sample,None
    except Exception as exc:return sample,str(exc)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--watch',action='store_true')
    parser.add_argument('--workers',type=int,default=10);args=parser.parse_args()
    FLUX.mkdir(exist_ok=True)
    cohort=pd.read_csv(ROOT/'data/raw/clinical_16s_PRJNA1512149/ena_run_manifest.tsv',sep='\t').sample_alias.tolist()
    def available_samples():
        return [s for s in cohort if (OUT/'samples'/s/'complete.json').exists()]
    expected=cohort if args.watch else available_samples()
    if not expected:raise RuntimeError('No completed 16S samples')
    completed={p.parent.name for p in FLUX.glob('*/complete.json')} & set(expected)
    submitted=set(completed)
    futures={};failures=[];last_status=0
    # Release native solver memory after each sample.
    with ProcessPoolExecutor(max_workers=args.workers,max_tasks_per_child=1) as pool:
        while len(completed)+len(failures)<len(expected):
            if args.watch and (OUT/'16s_complete.json').exists():expected=available_samples()
            ready={p.parent.name for p in (OUT/'samples').glob('*/complete.json')}
            for sample in expected:
                if sample in ready and sample not in submitted and len(futures)<args.workers:
                    futures[pool.submit(solve,sample)]=sample;submitted.add(sample)
            if futures:
                done,_=wait(futures,timeout=30,return_when=FIRST_COMPLETED)
                for future in done:
                    sample,error=future.result();del futures[future]
                    if error:failures.append({'sample_id':sample,'error':error});print('FAILED',sample,error,flush=True)
                    else:completed.add(sample);print('DONE',sample,len(completed),'of',len(expected),flush=True)
            elif not args.watch or (OUT/'16s_complete.json').exists():break
            else:time.sleep(30)
            if time.time()-last_status>120:
                print('STATUS','16S',len(ready),'MICOM',len(completed),'running',len(futures),flush=True);last_status=time.time()
            if (OUT/'16s_failure.txt').exists():raise RuntimeError('16S batch stopped; see 16s_failure.txt')
            if len(failures)>=2 and len(completed)<=1:break
    coverage=[]
    for sample in completed:
        p=FLUX/sample/'coverage.json'
        if p.exists():coverage.append(json.loads(p.read_text()))
        else:
            old=pd.read_csv(TABLES/'M2_MICOM_model_coverage.tsv',sep='\t')
            coverage.extend(old[old.sample_id==sample].to_dict('records'))
    pd.DataFrame(coverage).to_csv(TABLES/'M2_MICOM_model_coverage.tsv',sep='\t',index=False)
    pd.DataFrame(failures,columns=['sample_id','error']).to_csv(TABLES/'M2_MICOM_failures.tsv',sep='\t',index=False)
    if completed:
        pd.concat([pd.read_csv(FLUX/p/'taxonomy.tsv',sep='\t') for p in sorted(completed)],ignore_index=True).to_csv(
            TABLES/'M2_MICOM_model_taxonomy.tsv',sep='\t',index=False)
    for name in ['growth','exchanges','annotations']:
        if completed:
            x=pd.concat([pd.read_parquet(FLUX/p/(name+'.parquet')) for p in sorted(completed)],ignore_index=True)
            if name=='annotations':x=x.drop_duplicates()
            x.to_parquet(OUT/f'MICOM_{name}.parquet',index=False)
    if failures or set(completed)!=set(expected):raise RuntimeError(f'MICOM incomplete: {len(completed)}/{len(expected)}; failures {len(failures)}')
    from process_16s import combine
    combine(pd.read_csv(ROOT/'data/raw/clinical_16s_PRJNA1512149/ena_run_manifest.tsv',sep='\t'))
    from analyze_report import main as analyze
    analyze()

if __name__=='__main__':main()
