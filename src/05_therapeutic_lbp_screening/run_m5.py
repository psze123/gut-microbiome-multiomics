"""Personalized AGORA2/MICOM virtual supplementation and genus removal simulations across 55 dRCT communities."""
from pathlib import Path
import os
ROOT = Path(__file__).resolve().parents[2]
for key, value in {'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1',
                   'OSQP_ALGEBRA_BACKEND':'builtin',
                   'TMP':str(ROOT/'.tmp'),'TEMP':str(ROOT/'.tmp'),
                   'PIP_CACHE_DIR':str(ROOT/'.cache/pip'),
                   'MPLCONFIGDIR':str(ROOT/'.cache/matplotlib'),'XDG_CACHE_HOME':str(ROOT/'.cache')}.items():
    os.environ[key] = value
import argparse, contextlib, json, zipfile, io, shutil, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
SEED = 20261201
RAW=ROOT/'data/raw/m5'; OUT=ROOT/'data/processed/m5'; TABLE=ROOT/'results/tables'
MODELS=ROOT/'.tmp/m5_reference_models'
METABOLITES='indole ind3ac indlac skatole but ppa ac thm pydam cgly orn h2s'.split()
TARGETS='indole ind3ac indlac but thm'.split()
SPECIES=['Blautia provencensis','Blautia wexlerae','Blautia obeum','Anaerostipes caccae',
         'Eisenbergiella tayi','Clostridium leptum','Clostridium scindens',
         'Peptostreptococcus russellii','Faecalibacterium prausnitzii','Bacteroides ovatus']
EXCLUDED={'Solobacterium','Actinomyces','Rothia','Peptostreptococcus','Eggerthella',
          'Parahaemophilus','Schaalia','Lancefieldella','Thomasclavelia','Eubacterium'}

def manifest(path):
    with zipfile.ZipFile(path) as z:
        name=next(n for n in z.namelist() if n.endswith('/data/manifest.csv'))
        df=pd.read_csv(io.BytesIO(z.read(name)))
        # RefSeq brackets denote taxonomic placement uncertainty, not a different species.
        df['original_species']=df.species
        df['species']=df.species.str.replace('[','',regex=False).str.replace(']','',regex=False)
        df['species']=df.species.replace({'Clostridium spiroforme':'Thomasclavelia spiroformis'})
        return df

def prepare():
    OUT.mkdir(parents=True,exist_ok=True); MODELS.mkdir(parents=True,exist_ok=True)
    RAW.mkdir(parents=True,exist_ok=True)
    genusdb=ROOT/'data/raw/m2/agora201_refseq216_genus_1.qza'
    speciesdb=RAW/'agora201_refseq216_species_1.qza'
    if not speciesdb.exists() or not zipfile.is_zipfile(speciesdb):
        import shutil, subprocess
        if shutil.disk_usage(ROOT).free < 2_000_000_000:
            raise RuntimeError('At least 2 GB of free disk space is required to download AGORA2 species models')
        subprocess.run(['curl.exe','-L','--fail','--retry','1','-C','-','-o',str(speciesdb),
            'https://zenodo.org/api/records/7739096/files/agora201_refseq216_species_1.qza/content'],check=True)
    gd=manifest(genusdb); sd=manifest(speciesdb)
    gd.to_csv(OUT/'genus_manifest.tsv',sep='\t',index=False)
    sd.to_csv(OUT/'species_manifest.tsv',sep='\t',index=False)
    depleted=pd.read_csv(TABLE/'M2_M5_candidate_genera.tsv',sep='\t')
    sp=pd.read_csv(TABLE/'M2_differential_taxa_species_approx.tsv',sep='\t')
    wanted=list(depleted.genus)+list(sp.loc[(sp.pvalue<.05)&(sp.effect_dRCT_minus_Control<0),'taxon'])+SPECIES
    rows=[]
    for rank,db,df in [('genus',genusdb,gd),('species',speciesdb,sd)]:
        with zipfile.ZipFile(db) as z:
            prefix=next(n.rsplit('/',1)[0] for n in z.namelist() if n.endswith('/data/manifest.csv'))
            if rank=='genus':
                required=set(pd.read_csv(TABLE/'M2_MICOM_model_taxonomy.tsv',sep='\t').genus)
            else: required=set(SPECIES)
            for _,r in df.iterrows():
                name=r[rank]
                if name not in set(wanted)|required: continue
                model=json.loads(z.read(prefix+'/'+r['file']))
                if name in required:
                    p=MODELS/(rank+'_'+r['file']);p.write_text(json.dumps(model),encoding='utf8')
                if name not in wanted: continue
                ids={x['id'] for x in model['reactions']}
                genus=name.split()[0]
                safety='exclude_oral_opportunist_or_toxigenic' if genus in EXCLUDED else 'provisional_commensal_requires_strain_screen'
                if genus=='Eisenbergiella': safety='exclude_LBP_clinical_blood_isolates_keep_virtual_comparator'
                if name=='Clostridium scindens': safety='conditional_secondary_bile_acid_risk'
                if name=='Peptostreptococcus russellii': safety='conditional_nonhuman_type_isolate_context_dependent_risk'
                if name in ['Streptococcus sanguinis','Oribacterium sinus']: safety='exclude_oral_opportunist_or_toxigenic'
                rows.append(dict(taxon=name,rank=rank,original_species=r.original_species,model_available=True,model_file=r['file'],safety=safety,
                    **{'EX_'+m+'[e]':('EX_'+m+'[e]') in ids for m in METABOLITES},
                    model_scope='taxon_pangenome_not_strain',source='https://zenodo.org/records/7739096'))
    present={(r['rank'],r['taxon']) for r in rows}
    for name in dict.fromkeys(wanted):
        rank='species' if ' ' in name else 'genus'
        if (rank,name) not in present:
            safety='exclude_oral_opportunist_or_toxigenic_and_no_model' if name.split()[0] in EXCLUDED else 'exclude_no_model'
            rows.append(dict(taxon=name,rank=rank,model_available=False,safety=safety,model_scope='not_available'))
    audit=pd.DataFrame(rows)
    audit['candidate_class']=np.where(audit.taxon.isin(['Faecalibacterium prausnitzii','Bacteroides ovatus']),
        'guild_benchmark_control','M2_cohort_depleted_commensal')
    audit.loc[audit.safety.str.startswith('exclude'),'candidate_class']='M2_cohort_depleted_taxon_excluded'
    audit.loc[audit.taxon.eq('Eisenbergiella tayi'),'candidate_class']='M2_cohort_depleted_commensal'
    audit.loc[audit.taxon.eq('Peptostreptococcus russellii'),'candidate_class']='external_functional_candidate'
    audit['candidate_evidence']=np.where(audit.taxon.isin(['Blautia wexlerae','Blautia obeum']),
        'depleted_genus_functional_representative','M2_taxon_or_safety_screen')
    audit=audit.merge(sp[['taxon','pvalue','FDR_q','effect_dRCT_minus_Control','tier']],on='taxon',how='left')
    for _,r in depleted.iterrows():
        mask=(audit.taxon==r.genus)&(audit['rank']=='genus')
        audit.loc[mask,['pvalue','FDR_q','effect_dRCT_minus_Control','tier']]=[r.taxon_pvalue,r.taxon_FDR_q,r.taxon_effect_CLR,r.taxon_tier]
    audit.to_csv(TABLE/'M5_candidate_audit_and_safety.tsv',sep='\t',index=False)
    available=set(sd.species)
    chosen=[s for s in ['Blautia provencensis','Blautia wexlerae','Anaerostipes caccae','Eisenbergiella tayi','Clostridium leptum'] if s in available]
    if not any(s.startswith('Blautia') for s in chosen) and 'Blautia obeum' in available: chosen.insert(0,'Blautia obeum')
    if len(chosen)<5 and 'Clostridium scindens' in available: chosen.append('Clostridium scindens')
    panel=[]
    for name in chosen:
        evidence='species_approx_depleted' if name in set(sp.loc[(sp.pvalue<.05)&(sp.effect_dRCT_minus_Control<0),'taxon']) else 'depleted_genus_functional_representative'
        panel.append(dict(intervention=name.replace(' ','_'),species=[name],candidate_class='M2_cohort_depleted_commensal',evidence_level=evidence))
    bl=next(s for s in chosen if s.startswith('Blautia'))
    bu=next(s for s in ['Anaerostipes caccae','Eisenbergiella tayi'] if s in chosen)
    panel.append(dict(intervention='Combination',species=[bl,bu],candidate_class='M2_cohort_depleted_commensal',evidence_level='rational_two_species_combination'))
    benchmark=next(s for s in ['Faecalibacterium prausnitzii','Bacteroides ovatus'] if s in available)
    panel.append(dict(intervention=benchmark.replace(' ','_'),species=[benchmark],candidate_class='guild_benchmark_control',evidence_level='functional_benchmark_not_cohort_depletion'))
    (OUT/'panel.json').write_text(json.dumps(panel,indent=2),encoding='utf8')
    pd.DataFrame(panel).to_csv(TABLE/'M5_intervention_panel.tsv',sep='\t',index=False)
    print('PANEL',json.dumps(panel),flush=True)

def solve(job, bounded_retry=False):
    sample,intervention,species,ko=job
    dest=OUT/'samples'/sample/intervention; dest.mkdir(parents=True,exist_ok=True)
    stamp=dest/'complete.json'
    if stamp.exists() and (intervention!='Baseline' or json.loads(stamp.read_text()).get('baseline_source')=='M2_checkpoint'): return sample,intervention,'cached'
    np.random.seed(SEED)
    try:
        # Child exits after one condition; keep native solver banners in its log.
        native_log=os.open(dest/'solver.log',os.O_WRONLY|os.O_CREAT|os.O_TRUNC|os.O_APPEND)
        os.dup2(native_log,1);os.dup2(native_log,2);os.close(native_log)
        from micom import Community
        from micom.qiime_formats import load_qiime_medium
        import osqp
        tax=pd.read_csv(ROOT/'data/processed/m2/flux_samples'/sample/'taxonomy.tsv',sep='\t')
        tax.abundance/=tax.abundance.sum()
        gd=pd.read_csv(OUT/'genus_manifest.tsv',sep='\t').set_index('genus')
        sd=pd.read_csv(OUT/'species_manifest.tsv',sep='\t').set_index('species')
        tax['file']=[str(MODELS/('genus_'+gd.loc[g,'file'])) for g in tax.genus]
        if ko:
            tax=tax[tax.genus!=ko].copy(); tax.abundance/=tax.abundance.sum()
        elif species:
            tax.abundance*=.95
            for s in species:
                tax=pd.concat([tax,pd.DataFrame([dict(id='KI_'+s.replace(' ','_'),genus=s.split()[0],
                    abundance=.05/len(species),file=str(MODELS/('species_'+sd.loc[s,'file'])),sample_id=sample)])],ignore_index=True)
        tax.to_csv(dest/'taxonomy.tsv',sep='\t',index=False)
        start=time.time()
        with open(dest/'solver.log','a',encoding='utf8') as log,contextlib.redirect_stdout(log),contextlib.redirect_stderr(log):
            com=Community(tax,id=sample,solver='hybrid',progress=False)
            com.solver.problem.settings['threads']=1
            # Enable OSQP's standard diagonal scaling for large sparse QPs.
            # optlang treats MICOM's string "auto" as scaling=0, whereas True uses 10.
            com.solver.problem.settings['presolve']=True
            if bounded_retry:
                original_options=com.solver.problem.highs_settings
                def retry_options():
                    opts=original_options();opts.time_limit=180.;opts.presolve='off';opts.run_crossover='on';return opts
                com.solver.problem.highs_settings=retry_options
            print('community_built',len(com.reactions),'reactions',time.time()-start,'seconds',file=log,flush=True)
            medium=load_qiime_medium(str(ROOT/'data/raw/m2/western_diet_gut.qza')).set_index('reaction').flux
            com.medium=medium[medium.index.isin([r.id for r in com.exchanges])]
            pfba_stamp=dest/'pfba_complete.json'
            reuse_pfba=intervention!='Baseline' and pfba_stamp.exists()
            qp_info=[]
            if intervention=='Baseline':
                from types import SimpleNamespace
                growth=pd.read_parquet(ROOT/'data/processed/m2/flux_samples'/sample/'growth.parquet').set_index('taxon')
                oldex=pd.read_parquet(ROOT/'data/processed/m2/flux_samples'/sample/'exchanges.parquet')
                oldex=oldex[oldex.taxon=='medium'].set_index('reaction').flux
                sol=SimpleNamespace(growth_rate=float((growth.abundance*growth.growth_rate).sum()))
            elif reuse_pfba:
                from types import SimpleNamespace
                sol=SimpleNamespace(growth_rate=json.loads(pfba_stamp.read_text())['community_growth'])
                qp_info=json.loads(pfba_stamp.read_text()).get('qp_info',[])
                growth=pd.read_parquet(dest/'growth.parquet').set_index('taxon')
            else:
                native_qp=com.solver.problem.solve_osqp
                def capture_qp():
                    native_qp()
                    q=com.solver.problem.info
                    qp_info.append(dict(status=q.status,iterations=int(q.iter),
                        primal_residual=float(q.prim_res),dual_residual=float(q.dual_res)))
                    print('cooperative_qp',qp_info[-1],file=log,flush=True)
                com.solver.problem.solve_osqp=capture_qp
                sol=com.cooperative_tradeoff(fraction=.5,fluxes=True,pfba=True,rtol=1e-5 if bounded_retry else None)
                print('pfba_solved',time.time()-start,'seconds',file=log,flush=True)
                if sol is None or sol.status!='optimal': raise RuntimeError('pFBA not optimal')
                growth=sol.members.drop(index='medium',errors='ignore').copy()
            growth.index.name='taxon';growth.reset_index().to_parquet(dest/'growth.parquet',index=False)
            tol=float(com.solver.configuration.tolerances.feasibility)
            rows=[]
            if reuse_pfba: rows=pd.read_parquet(dest/'flux.parquet').to_dict('records')
            else:
                for m in METABOLITES:
                    rx='EX_'+m+'_m'; exists=rx in com.reactions
                    value=(float(oldex.get(rx,0.)) if intervention=='Baseline' else float(sol.fluxes.loc['medium',rx])) if exists else np.nan
                    if exists and abs(value)<tol:value=0.
                    rows.append(dict(metabolite=m+'_m',net_flux=value,positive_export=max(0,value) if exists else np.nan,
                                     exchange_present=exists,tolerance=tol))
                pd.DataFrame(rows).to_parquet(dest/'flux.parquet',index=False)
                if intervention!='Baseline':pfba_stamp.write_text(json.dumps({'community_growth':float(sol.growth_rate),'qp_info':qp_info}),encoding='utf8')
            # Same baseline growth constraints for baseline and intervention capacity.
            # Newly introduced taxa retain >=90% of their own ctFBA growth.
            if intervention=='Baseline': base=growth; base_mu=float(sol.growth_rate)
            else:
                base=pd.read_parquet(OUT/'samples'/sample/'Baseline/growth.parquet').set_index('taxon')
                base_mu=json.loads((OUT/'samples'/sample/'Baseline/complete.json').read_text())['community_growth']
            with com:
                # Capacity needs an optimal value, not a vertex/basic solution.
                # HiGHS recommends 'choose': cross over only if IPM needs it.
                com.solver.problem.settings['lp_method']='interior point'
                native_options=com.solver.problem.highs_settings
                def capacity_options():
                    opts=native_options();opts.run_crossover='on' if bounded_retry else 'choose';return opts
                com.solver.problem.highs_settings=capacity_options
                com.variables.community_objective.lb=.9*base_mu
                for t in com.taxa:
                    rate=base.loc[t,'growth_rate'] if t in base.index else growth.loc[t,'growth_rate']
                    com.constraints['objective_'+t].lb=max(0,.9*float(rate))
                bounds=[]
                for m in TARGETS:
                    rx='EX_'+m+'_m'
                    if rx not in com.reactions:
                        bounds.append(dict(metabolite=m+'_m',maximum_export=np.nan,status='exchange_absent'));continue
                    com.objective=com.reactions.get_by_id(rx);com.objective_direction='max'
                    value=com.slim_optimize(error_value=np.nan)
                    status=com.solver.status
                    if status not in ['optimal','infeasible'] and not bounded_retry:
                        raise RuntimeError(f'Capacity {m} did not finish: {status}')
                    bounds.append(dict(metabolite=m+'_m',maximum_export=float(value) if status=='optimal' else np.nan,status=status))
                    if bounded_retry: pd.DataFrame(bounds).to_parquet(dest/'capacity.parquet',index=False)
                    print('capacity',m,status,time.time()-start,'seconds',file=log,flush=True)
                pd.DataFrame(bounds).to_parquet(dest/'capacity.parquet',index=False)
        stamp.write_text(json.dumps(dict(sample=sample,intervention=intervention,community_growth=float(sol.growth_rate),
            tolerance=tol,seconds=time.time()-start,solver='hybrid',tradeoff=.5,seed=SEED,
            baseline_source='M2_checkpoint',
            solver_presolve=True,solver_threads=1,
            capacity_method='interior_point_presolve_off_crossover_on_180s' if bounded_retry else 'interior_point_crossover_choose',
            retry_strategy='pfba_rtol_1e-5_highs_presolve_off_crossover_on' if bounded_retry else 'original',
            attempts=1 if bounded_retry else 0,
            osqp_algebra=osqp.OSQP().algebra,
            qp_info=qp_info,
            growth_rows=len(growth),flux_rows=len(rows))),encoding='utf8')
        (dest/'error.txt').unlink(missing_ok=True)
        return sample,intervention,'ok'
    except Exception:
        (dest/'error.txt').write_text(traceback.format_exc(),encoding='utf8')
        return sample,intervention,traceback.format_exc().splitlines()[-1]

def retry_remaining():
    """One isolated attempt per unfinished condition, including model-build time."""
    import subprocess, sys
    panel={r['intervention']:r['species'] for r in json.loads((OUT/'panel.json').read_text())}
    pending=[p for p in sorted((OUT/'samples').glob('*/*')) if p.is_dir() and not (p/'complete.json').exists()]
    for dest in pending:
        if (dest/'retry.json').exists(): continue
        job=(dest.parent.name,dest.name,panel.get(dest.name,[]),dest.name[3:] if dest.name.startswith('KO_') else None)
        record=dict(sample=job[0],intervention=job[1],attempts=1,timeout_seconds=240,status='started',
                    strategy='pfba_rtol_1e-5_highs_presolve_off_crossover_on',reuse_pfba=(dest/'pfba_complete.json').exists())
        (dest/'retry.json').write_text(json.dumps(record),encoding='utf8')
        start=time.time()
        proc=subprocess.Popen([sys.executable,str(Path(__file__).resolve()),'retry-one','--job',json.dumps(job)])
        try:
            proc.wait(timeout=240)
            record['status']='complete' if (dest/'complete.json').exists() else 'solver_non_optimal'
        except subprocess.TimeoutExpired:
            # Windows venv launches a second Python process; kill the whole tree.
            subprocess.run(['taskkill','/PID',str(proc.pid),'/T','/F'],capture_output=True)
            proc.wait()
            record['status']='timeout'
        record['seconds']=time.time()-start
        if (dest/'error.txt').exists():record['prior_or_current_error']=(dest/'error.txt').read_text(encoding='utf8').splitlines()[-1]
        (dest/'retry.json').write_text(json.dumps(record,indent=2),encoding='utf8')
        if not (dest/'complete.json').exists():
            (dest/'failed.json').write_text(json.dumps(record,indent=2),encoding='utf8')
        print(json.dumps(record),flush=True)

def run(limit=None,baseline_only=False):
    panel=json.loads((OUT/'panel.json').read_text())
    samples=sorted(p.name for p in (ROOT/'data/processed/m2/flux_samples').iterdir() if p.name.startswith('RCT') and (p/'complete.json').exists())
    assert len(samples)==55
    if limit:samples=samples[:limit]
    for phase in [0,1]:
        if phase and baseline_only: break
        jobs=[]
        for s in samples:
            if not phase: jobs.append((s,'Baseline',[],None));continue
            if not (OUT/'samples'/s/'Baseline/complete.json').exists():continue
            jobs.extend((s,r['intervention'],r['species'],None) for r in panel)
            taxa=pd.read_csv(ROOT/'data/processed/m2/flux_samples'/s/'taxonomy.tsv',sep='\t')
            for genus in ['Blautia','Eisenbergiella','Anaerostipes']:
                if genus in set(taxa.genus):jobs.append((s,'KO_'+genus,[],genus))
        pending=[]
        for j in jobs:
            stamp=OUT/'samples'/j[0]/j[1]/'complete.json'
            if not stamp.exists() or (j[1]=='Baseline' and json.loads(stamp.read_text()).get('baseline_source')!='M2_checkpoint'):pending.append(j)
        print('PHASE',phase,'pending',len(pending),flush=True)
        with ProcessPoolExecutor(max_workers=10,max_tasks_per_child=1) as pool:
            for f in as_completed([pool.submit(solve,j) for j in pending]):print(f.result(),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('command',choices=['prepare','run','retry-remaining','retry-one']);ap.add_argument('--job');ap.add_argument('--limit',type=int);ap.add_argument('--baseline-only',action='store_true');a=ap.parse_args()
    if a.command=='prepare':prepare()
    elif a.command=='retry-remaining':retry_remaining()
    elif a.command=='retry-one':solve(json.loads(a.job),bounded_retry=True)
    else:run(a.limit,a.baseline_only)
