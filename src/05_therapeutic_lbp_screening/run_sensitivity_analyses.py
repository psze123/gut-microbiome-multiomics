"""Quantile pathway-knockout and dilution ablations, extended QP convergence reruns, and oral/BMI covariate sensitivity analyses.

Run: python run_sensitivity_analyses.py compute | deliver | validate
"""
from run_m5 import ROOT, OUT, MODELS, TABLE, SEED, TARGETS
import os, sys, json, zipfile, time, subprocess, traceback, shutil
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed, wait, FIRST_COMPLETED
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

ARMS=['Anaerostipes_caccae','Faecalibacterium_prausnitzii','Blautia_wexlerae',
      'Clostridium_leptum','Combination','KO_Blautia']
def read(name): return pd.read_csv(TABLE/(name+'.tsv'),sep='\t')
def save(df,name): df.to_csv(TABLE/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
def dump(obj,path): Path(path).write_text(json.dumps(obj,indent=2),encoding='utf8')

def baseline():
    clr=pd.read_parquet(ROOT/'data/processed/m2/PRJNA1512149_genus_clr.parquet')
    rows=[]
    for p in sorted((OUT/'samples').iterdir()):
        if not (p/'Baseline/complete.json').exists() or not (p/'Anaerostipes_caccae/complete.json').exists(): continue
        tax=pd.read_csv(ROOT/'data/processed/m2/flux_samples'/p.name/'taxonomy.tsv',sep='\t')
        rows.append(dict(sample_id=p.name,baseline_faecalibacterium_relab=tax.loc[tax.genus.eq('Faecalibacterium'),'abundance'].sum()/tax.abundance.sum(),
                         baseline_faecalibacterium_clr=clr.loc[p.name,'Faecalibacterium']))
    return pd.DataFrame(rows).sort_values(['baseline_faecalibacterium_relab','sample_id']).reset_index(drop=True)

def prepare_models():
    MODELS.mkdir(parents=True,exist_ok=True)
    for rank,archive in [('genus',ROOT/'data/raw/m2/agora201_refseq216_genus_1.qza'),('species',ROOT/'data/raw/m5/agora201_refseq216_species_1.qza')]:
        mf=pd.read_csv(OUT/(rank+'_manifest.tsv'),sep='\t')
        needed=set(read('M2_MICOM_model_taxonomy').genus) if rank=='genus' else set(s for x in json.loads((OUT/'panel.json').read_text()) for s in x['species'])|{'Bacteroides ovatus'}
        with zipfile.ZipFile(archive) as z:
            prefix=next(n.rsplit('/',1)[0] for n in z.namelist() if n.endswith('/data/manifest.csv'))
            for r in mf[mf[rank].isin(needed)].to_dict('records'):
                (MODELS/(rank+'_'+r['file'])).write_bytes(z.read(prefix+'/'+r['file']))
    sd=pd.read_csv(OUT/'species_manifest.tsv',sep='\t').set_index('species')
    model=json.loads((MODELS/('species_'+sd.loc['Anaerostipes caccae','file'])).read_text())
    knocked=[]
    # Block every reaction involving free butyrate, including reversible terminal
    # synthesis, transport and exchange. Do not block butyryl-CoA upstream metabolism.
    for r in model['reactions']:
        if any(m in {'but[c]','but[e]','but(c)','but(e)'} for m in r['metabolites']):
            knocked.append(dict(id=r['id'],name=r['name'],metabolites=r['metabolites']))
            r['lower_bound']=r['upper_bound']=0
    assert knocked
    dump(model,MODELS/'A_caccae_but_KO.json')
    dest=OUT/'stage2_ablation';dest.mkdir(exist_ok=True)
    dump(knocked,dest/'knocked_reactions.json')
    ov=json.loads((MODELS/('species_'+sd.loc['Bacteroides ovatus','file'])).read_text())
    assert not any(r['id'] in ['EX_but[e]','EX_but(e)'] for r in ov['reactions'])
    print('KO reactions', [r['id'] for r in knocked],flush=True)

def ko_check():
    """The engineered negative control must still grow in the same diet."""
    from micom import Community
    from micom.qiime_formats import load_qiime_medium
    tax=pd.DataFrame([dict(id='KO',abundance=1.,file=str(MODELS/'A_caccae_but_KO.json'))])
    com=Community(tax,solver='hybrid',progress=False)
    com.solver.problem.settings.update(threads=1,presolve=True)
    medium=load_qiime_medium(str(ROOT/'data/raw/m2/western_diet_gut.qza')).set_index('reaction').flux
    com.medium=medium[medium.index.isin([r.id for r in com.exchanges])]
    mu=com.slim_optimize();assert com.solver.status=='optimal' and mu>1e-4
    com.variables.community_objective.lb=.9*mu
    if 'EX_but_m' in com.reactions:
        com.objective=com.reactions.get_by_id('EX_but_m');com.objective_direction='max';but=com.slim_optimize()
        assert com.solver.status=='optimal' and abs(but)<1e-6
    else:but=0.
    result=dict(community_growth=mu,but_m_max_export=but,medium='Western_diet',status='optimal',knockout='BTCOAACCOAT;BUTt2r;EX_but(e)')
    dump(result,OUT/'stage2_ablation/ko_growth_check.json');print(result,flush=True)

def jobs():
    b=baseline();assert len(b)==55
    chosen=b.iloc[np.rint(np.linspace(0,len(b)-1,5)).astype(int)].copy()
    chosen['faecalibacterium_stratum']=['min','Q25','median','Q75','max']
    result=[]
    for r in chosen.to_dict('records'):
        for arm,doses in [('A_caccae_but_KO',[.05]),('Neutral_non_butyrogenic_sham',[.05]),
                          ('Zero_biomass_dilution_sham',[.025,.05,.1]),('A_caccae_dose_gradient',[.025,.05,.1])]:
            for dose in doses: result.append(dict(**r,stage='ablation',arm=arm,dose=dose,key=f'{arm}_{dose:g}'))
    s=read('M5_solver_status');s=s[s.qp_status.eq('maximum iterations reached')].sort_values(['qp_primal_residual','sample_id','intervention']).reset_index(drop=True)
    picked=[]
    # First cover six core interventions across low/median/high residuals.
    for arm,q in zip(ARMS,[0,.25,.5,.75,1,.5]):
        g=s[s.intervention.eq(arm)];picked.append(g.index[int(round((len(g)-1)*q))])
    for q in np.linspace(0,1,20):
        idx=int(round((len(s)-1)*q))
        if idx not in picked:picked.append(idx)
        if len(picked)==20:break
    # Include global maximum even if already filled by the intervention coverage.
    if len(s)-1 not in picked:picked[-1]=len(s)-1
    for idx in picked:
        r=s.loc[idx];result.append(dict(stage='qp_sens',sample_id=r.sample_id,arm=r.intervention,dose=.05,key=r.intervention,selection_quantile=float(idx/(len(s)-1))))
    return result

def jobdir(j):return OUT/('stage2_'+j['stage'])/j['sample_id']/j['key']

def solve_one(j):
    from micom import Community
    from micom.qiime_formats import load_qiime_medium
    np.random.seed(SEED);dest=jobdir(j);start=time.time()
    previous=json.loads((dest/'result.json').read_text()) if (dest/'result.json').exists() else {}
    resuming=j.get('resume_capacity',False);spent=float(previous.get('seconds',0)) if resuming else 0.
    result=dict(**j,status='started',qp_status='not_obtained',timeout_seconds=1200,max_inflight=4,lp_algorithm='interior_point_LP_presolve_off_crossover_on_OSQP_presolve_true',
                previous_attempt_status=previous.get('status','none'),previous_timeout_seconds=previous.get('timeout_seconds',240 if previous else None))
    if resuming:result={**previous,**j,'status':'started','capacity_resume_from_saved_pfba':True,'pre_resume_seconds':spent}
    dump(result,dest/'result.json')
    try:
        tax=pd.read_csv(ROOT/'data/processed/m2/flux_samples'/j['sample_id']/'taxonomy.tsv',sep='\t')
        tax.abundance/=tax.abundance.sum()
        gd=pd.read_csv(OUT/'genus_manifest.tsv',sep='\t').set_index('genus')
        sd=pd.read_csv(OUT/'species_manifest.tsv',sep='\t').set_index('species')
        tax['file']=[str(MODELS/('genus_'+gd.loc[g,'file'])) for g in tax.genus]
        arm=j['arm'];dose=j['dose'];species=[]
        if j['stage']=='qp_sens':
            panel={r['intervention']:r['species'] for r in json.loads((OUT/'panel.json').read_text())}
            if arm.startswith('KO_'):tax=tax[tax.genus.ne(arm[3:])].copy();tax.abundance/=tax.abundance.sum()
            else:species=panel[arm]
        elif arm=='Neutral_non_butyrogenic_sham':species=['Bacteroides ovatus']
        elif arm!='Zero_biomass_dilution_sham':species=['Anaerostipes caccae']
        sham=arm=='Zero_biomass_dilution_sham'
        if species or sham:tax.abundance*=1-dose
        for sp in species:
            file=MODELS/('A_caccae_but_KO.json' if arm=='A_caccae_but_KO' else 'species_'+sd.loc[sp,'file'])
            tax=pd.concat([tax,pd.DataFrame([dict(id='KI_'+sp.replace(' ','_'),genus=sp.split()[0],abundance=dose/len(species),file=str(file),sample_id=j['sample_id'])])],ignore_index=True)
        tax.to_csv(dest/'taxonomy.tsv',sep='\t',index=False)
        com=Community(tax,id=j['sample_id'],solver='hybrid',progress=False)
        print('community_built_seconds',time.time()-start,flush=True)
        if sham:com.set_abundance(tax.set_index('id').abundance.reindex(com.taxa),normalize=False)
        result['arm_implementation']='endogenous_abundance_scaled_without_renormalization_no_new_reactions' if sham else ('all_free_butyrate_reactions_zeroed;5pct_species_KI' if arm=='A_caccae_but_KO' else 'species_KI_background_scaled' if species else 'genus_removed_remaining_renormalized')
        result['background_scale']=1-dose if species or sham else 1.
        com.solver.problem.settings.update(threads=1,presolve=True,lp_method='interior point')
        initial_highs=com.solver.problem.highs_settings
        def initial_lp_options():
            opt=initial_highs();opt.presolve='off';opt.run_crossover='on';opt.time_limit=180.;return opt
        com.solver.problem.highs_settings=initial_lp_options
        if j['stage']=='qp_sens':
            result['qp_reserved_seconds']=300
            native_options=com.solver.problem.osqp_settings
            def qp_options():
                options=native_options();options.update(max_iter=200000,eps_abs=1e-6,eps_rel=1e-6,polishing=True,time_limit=max(1.,900-(time.time()-start)));return options
            com.solver.problem.osqp_settings=qp_options
        medium=load_qiime_medium(str(ROOT/'data/raw/m2/western_diet_gut.qza')).set_index('reaction').flux
        com.medium=medium[medium.index.isin([r.id for r in com.exchanges])]
        native_qp=com.solver.problem.solve_osqp
        def capture():
            print('qp_started_seconds',time.time()-start,flush=True)
            options=com.solver.problem.osqp_settings()
            result.update(qp_max_iter=options['max_iter'],qp_eps_abs=options['eps_abs'],qp_eps_rel=options['eps_rel'],qp_scaling=options['scaling'])
            native_qp();q=com.solver.problem.info
            result.update(qp_status=q.status,qp_iterations=int(q.iter),qp_primal_residual=float(q.prim_res),qp_dual_residual=float(q.dual_res))
            # MICOM already forwards iteration-limited QPs to pFBA. Forward a
            # time-limited iterate by the same route, retaining its real status.
            # This is enabled only after the QP, never for the initial growth LP.
            if j['stage']=='qp_sens' and q.status=='run time limit reached':
                import micom.solution as solution
                from optlang.interface import TIME_LIMIT
                if TIME_LIMIT not in solution.good:solution.good.append(TIME_LIMIT)
                result['qp_continuation']='time_limited_iterate_forwarded_to_pfba;QP_not_converged'
            dump(result,dest/'result.json')
        com.solver.problem.solve_osqp=capture
        if resuming:
            growth=pd.read_csv(dest/'growth.tsv',sep='\t',index_col=0)
        else:
            sol=com.cooperative_tradeoff(fraction=.5,fluxes=True,pfba=True)
            print('pfba_finished_seconds',time.time()-start,flush=True)
            if sol is None or sol.status!='optimal':raise RuntimeError('pFBA not optimal')
            growth=sol.members.drop(index='medium',errors='ignore')
            growth.to_csv(dest/'growth.tsv',sep='\t')
            result.update(community_growth=float(sol.growth_rate),ki_growth=float(growth.loc[growth.index.str.startswith('KI_'),'growth_rate'].mean()) if species else 0.,pfba_status=sol.status)
            for m in TARGETS:
                rx='EX_'+m+'_m';v=float(sol.fluxes.loc['medium',rx]) if rx in com.reactions else 0.
                result[m+'_m_net_flux']=0. if abs(v)<1e-6 else v
            dump(result,dest/'result.json')
        base=OUT/'samples'/j['sample_id']/'Baseline'
        bg=pd.read_parquet(base/'growth.parquet').set_index('taxon')
        com.variables.community_objective.lb=.9*json.loads((base/'complete.json').read_text())['community_growth']
        for t in com.taxa:
            rate=bg.loc[t,'growth_rate'] if t in bg.index else growth.loc[t,'growth_rate']
            com.constraints['objective_'+t].lb=max(0,.9*float(rate))
        com.solver.problem.settings['lp_method']='interior point'
        native_lp=com.solver.problem.highs_settings
        def lp_options():
            opt=native_lp();opt.presolve='on';opt.run_crossover='choose'
            opt.time_limit=max(1.,j.get('run_budget',1200)-20-(time.time()-start));return opt
        com.solver.problem.highs_settings=lp_options
        result['capacity_lp_algorithm']='interior_point_presolve_on_crossover_choose_remaining_condition_budget'
        for m in (['but']+[m for m in TARGETS if m!='but'] if j['stage']=='qp_sens' else ['but']):
            if resuming and result.get(m+'_m_lp_status') in ['optimal','structural_zero_exchange_absent']:continue
            rx='EX_'+m+'_m'
            if rx not in com.reactions:v=0.;status='structural_zero_exchange_absent'
            else:
                com.objective=com.reactions.get_by_id(rx);com.objective_direction='max'
                v=com.slim_optimize(error_value=np.nan);status=com.solver.status
            result[m+'_m_max_export']=float(v) if status in ['optimal','structural_zero_exchange_absent'] else None
            result[m+'_m_lp_status']=status;dump(result,dest/'result.json')
        targets=TARGETS if j['stage']=='qp_sens' else ['but']
        result['status']='complete' if all(result.get(m+'_m_lp_status') in ['optimal','structural_zero_exchange_absent'] for m in targets) else 'capacity_incomplete'
    except Exception as exc:
        result.update(status='solver_error',error=str(exc),solver_status_at_error=str(com.solver.status) if 'com' in locals() else 'not_built');traceback.print_exc()
    result['seconds']=spent+time.time()-start;dump(result,dest/'result.json')

def bounded_job(j):
    dest=jobdir(j);dest.mkdir(parents=True,exist_ok=True);stamp=dest/'result.json'
    if stamp.exists():
        old=json.loads(stamp.read_text())
        if old.get('status')=='complete' or (not j.get('resume_capacity') and old.get('status') in ['timeout','solver_error','capacity_incomplete'] and old.get('timeout_seconds')==1200 and old.get('max_inflight')==4):return str(dest),'cached'
    if j['stage']=='ablation' and j['arm']=='A_caccae_dose_gradient' and j['dose']==.05:
        # This arm is identical to an already completed original condition.
        original=OUT/'samples'/j['sample_id']/'Anaerostipes_caccae'
        meta=json.loads((original/'complete.json').read_text())
        gr=pd.read_parquet(original/'growth.parquet');fl=pd.read_parquet(original/'flux.parquet').set_index('metabolite');cap=pd.read_parquet(original/'capacity.parquet').set_index('metabolite')
        r=dict(**j,status='complete',result_source='original_5pct_checkpoint',community_growth=meta['community_growth'],
            ki_growth=float(gr.loc[gr.taxon.str.startswith('KI_'),'growth_rate'].mean()),qp_status='not_recorded',seconds=0.,timeout_seconds=1200)
        if meta.get('qp_info'):
            for oldkey,newkey in [('status','qp_status'),('iterations','qp_iterations'),('primal_residual','qp_primal_residual'),('dual_residual','qp_dual_residual')]:r[newkey]=meta['qp_info'][-1][oldkey]
        for m in TARGETS:
            r[m+'_m_net_flux']=float(fl.loc[m+'_m','net_flux']);r[m+'_m_max_export']=float(cap.loc[m+'_m','maximum_export']);r[m+'_m_lp_status']=cap.loc[m+'_m','status']
        dump(r,stamp);return j['sample_id'],j['key'],'original_checkpoint_reused'
    limit=j.get('run_budget',1200)  # Per-condition wall-clock limit (s); LP-only resumes use the remaining time.
    with open(dest/'solver.log','w',encoding='utf8') as log:
        launched=time.time()
        p=subprocess.Popen([sys.executable,str(Path(__file__).resolve()),'one',json.dumps(j)],stdout=log,stderr=log)
        try:p.wait(timeout=limit)
        except subprocess.TimeoutExpired:
            subprocess.run(['taskkill','/PID',str(p.pid),'/T','/F'],capture_output=True);p.wait()
            result=json.loads(stamp.read_text()) if stamp.exists() else dict(j)
            elapsed=time.time()-launched
            result.update(status='timeout',timeout_seconds=1200,run_budget_seconds=limit,
                          seconds=float(result.get('pre_resume_seconds',0))+elapsed);dump(result,stamp)
    return j['sample_id'],j['key'],json.loads(stamp.read_text()).get('status') if stamp.exists() else 'process_failed'

def simulations():
    prepare_models()
    if not (OUT/'stage2_ablation/ko_growth_check.json').exists():ko_check()
    work=jobs()
    with ProcessPoolExecutor(max_workers=10,max_tasks_per_child=1) as pool:
        # Throttle concurrent heavy sparse models to 4 in-flight tasks within the 10-worker pool.
        queued=iter(work)
        active={pool.submit(bounded_job,next(queued)) for _ in range(min(4,len(work)))}
        while active:
            finished,active=wait(active,return_when=FIRST_COMPLETED)
            for f in finished:
                print(f.result(),flush=True)
                job=next(queued,None)
                if job is not None:active.add(pool.submit(bounded_job,job))
    collect_simulations(work)

def resume_capacities():
    """Finish an early-stopped LP using saved pFBA, within the same 1,200 s budget."""
    work=[]
    for j in jobs():
        r=json.loads((jobdir(j)/'result.json').read_text())
        remaining=1190-float(r.get('seconds',1200))
        if r.get('status')=='capacity_incomplete' and r.get('pfba_status')=='optimal' and remaining>=180 and not r.get('capacity_resume_from_saved_pfba'):
            work.append(dict(**j,resume_capacity=True,run_budget=remaining))
    with ProcessPoolExecutor(max_workers=10,max_tasks_per_child=1) as pool:
        for offset in range(0,len(work),4):
            for f in as_completed([pool.submit(bounded_job,j) for j in work[offset:offset+4]]):print(f.result(),flush=True)
    collect_simulations(jobs())

def collect_simulations(work):
    orig=read('M5_individual_intervention_results');st=read('M5_solver_status').set_index(['sample_id','intervention'])
    growth=pd.read_parquet(TABLE/'M5_individual_growth.parquet')
    def value(s,arm,metric,target):
        a=orig[(orig.sample_id==s)&(orig.intervention==arm)&(orig.metric==metric)&(orig.target==target)]
        return float(a.value.iloc[0]) if len(a) else np.nan
    aa=[];qq=[]
    for j in work:
        r=json.loads((jobdir(j)/'result.json').read_text());s=j['sample_id'];r['ki_abundance']=0. if j['arm'].startswith('KO_') else j['dose'];r.setdefault('result_source','stage2_new_solve')
        r.setdefault('lp_algorithm','original_default_initial_LP_interior_point_capacity')
        r.setdefault('arm_implementation','endogenous_abundance_scaled_without_renormalization_no_new_reactions' if j['arm']=='Zero_biomass_dilution_sham' else 'all_free_butyrate_reactions_zeroed;5pct_species_KI' if j['arm']=='A_caccae_but_KO' else 'genus_removed_remaining_renormalized' if j['arm'].startswith('KO_') else 'species_KI_background_scaled')
        r.setdefault('background_scale',1. if j['arm'].startswith('KO_') else 1-j['dose'])
        if j['arm'].startswith('KO_'):
            original_tax=pd.read_csv(ROOT/'data/processed/m2/flux_samples'/s/'taxonomy.tsv',sep='\t')
            r['background_scale']=original_tax.abundance.sum()/original_tax.loc[original_tax.genus.ne(j['arm'][3:]),'abundance'].sum()
        for col in ['community_growth','ki_growth','qp_iterations','qp_primal_residual','qp_dual_residual']:
            r.setdefault(col,np.nan)
        if j['stage']=='qp_sens' and j['arm'].startswith('KO_'):
            r['ki_growth']=np.nan
            r['ki_growth_basis']='not_applicable_no_introduced_taxon'
        else:r['ki_growth_basis']='zero_inert_sham' if j['arm']=='Zero_biomass_dilution_sham' else 'mean_introduced_member_growth'
        for m in TARGETS:
            for suffix,metric in [('net_flux','net_flux'),('max_export','maximum_export')]:
                col=m+'_m_'+suffix;r['baseline_'+col]=value(s,'Baseline',metric,m+'_m')
                r.setdefault(col,np.nan)
                r['delta_'+col]=(r.get(col) if r.get(col) is not None else np.nan)-r['baseline_'+col]
        r['lp_status']=r.get('but_m_lp_status','not_obtained')
        requested=TARGETS if j['stage']=='qp_sens' else ['but']
        if r['status']=='complete' and not all(r.get(m+'_m_lp_status') in ['optimal','structural_zero_exchange_absent','exchange_absent'] for m in requested):r['status']='capacity_incomplete'
        if j['stage']=='ablation':aa.append(r);continue
        old=st.loc[(s,j['arm'])]
        r.setdefault('qp_reserved_seconds',120)
        for col in ['condition_status','pfba_status','capacity_status','qp_status','qp_iterations','qp_primal_residual','qp_dual_residual']:r['original_'+col]=old[col]
        r['original_community_growth']=value(s,j['arm'],'community_growth','community')
        g=growth[(growth.sample_id==s)&(growth.intervention==j['arm'])&growth.taxon.str.startswith('KI_')]
        r['original_ki_growth']=g.growth_rate.mean() if len(g) else np.nan
        for m in TARGETS:
            for suffix,metric in [('net_flux','net_flux'),('max_export','maximum_export')]:
                col=m+'_m_'+suffix;r['original_'+col]=value(s,j['arm'],metric,m+'_m')
                r['original_delta_'+col]=r['original_'+col]-r['baseline_'+col]
        for col in ['qp_iterations','qp_primal_residual','qp_dual_residual','community_growth','ki_growth']+[m+'_m_'+x for m in TARGETS for x in ['net_flux','max_export']]+['delta_but_m_max_export']:
            r['difference_'+col]=(r.get(col) if r.get(col) is not None else np.nan)-r.get('original_'+col,np.nan)
        qq.append(r)
    a=pd.DataFrame(aa)
    sd=pd.read_csv(OUT/'species_manifest.tsv',sep='\t').set_index('species')
    with zipfile.ZipFile(ROOT/'data/raw/m5/agora201_refseq216_species_1.qza') as z:
        prefix=next(n.rsplit('/',1)[0] for n in z.namelist() if n.endswith('/data/manifest.csv'))
        model=json.loads(z.read(prefix+'/'+sd.loc['Anaerostipes caccae','file']))
    exchange_bound=next(r['upper_bound'] for r in model['reactions'] if r['id'] in ['EX_but(e)','EX_but[e]'])
    for idx,r in a.iterrows():
        sham=a[(a.sample_id==r.sample_id)&(a.arm=='Zero_biomass_dilution_sham')&a.ki_abundance.eq(r.ki_abundance)]
        ko=a[(a.sample_id==r.sample_id)&(a.arm=='A_caccae_but_KO')]
        a.loc[idx,'net_gain_over_matching_dilution_sham']=r.but_m_max_export-sham.but_m_max_export.iloc[0] if len(sham) else np.nan
        a.loc[idx,'net_gain_over_but_KO']=r.but_m_max_export-ko.but_m_max_export.iloc[0] if r.ki_abundance==.05 and len(ko) else np.nan
        if r.arm=='A_caccae_dose_gradient':
            a.loc[idx,'species_but_exchange_upper_bound']=exchange_bound
            a.loc[idx,'abundance_scaled_exchange_bound']=r.ki_abundance*exchange_bound
            a.loc[idx,'gain_minus_abundance_scaled_exchange_bound']=a.loc[idx,'net_gain_over_matching_dilution_sham']-r.ki_abundance*exchange_bound
        if r.arm=='Zero_biomass_dilution_sham':
            a.loc[idx,'sham_minus_scaled_baseline_capacity']=r.but_m_max_export-(1-r.ki_abundance)*r.baseline_but_m_max_export
    save(a,'M5_identifiability_ablation_controls')
    q=pd.DataFrame(qq)
    comparisons=[(c,'all') for c in ['community_growth','ki_growth','but_m_net_flux','but_m_max_export','delta_but_m_max_export']]
    comparisons += [(c,'KI_only') for c in ['but_m_max_export','delta_but_m_max_export']]
    for col,scope in comparisons:
        x=q['original_'+col];y=q.get(col,pd.Series(np.nan,index=q.index));ok=x.notna()&y.notna()
        if scope=='KI_only':ok &= ~q.arm.str.startswith('KO_')
        x=x[ok];y=y[ok];prefix=col if scope=='all' else scope+'_'+col
        q[prefix+'_comparison_n']=len(x)
        q[prefix+'_correlation_status']='computed' if len(x)>2 and x.nunique()>1 and y.nunique()>1 else 'constant_or_insufficient_pairs'
        q[prefix+'_spearman_rho']=stats.spearmanr(x,y).statistic if len(x)>2 and x.nunique()>1 and y.nunique()>1 else np.nan
        q[prefix+'_pearson_r']=stats.pearsonr(x,y).statistic if len(x)>2 and x.nunique()>1 and y.nunique()>1 else np.nan
        q[prefix+'_max_abs_difference']=abs(y-x).max()
        q[prefix+'_sign_agreement']=np.mean(np.sign(np.where(abs(x)<1e-6,0,x))==np.sign(np.where(abs(y)<1e-6,0,y))) if len(x) else np.nan
    save(q,'M5_QP_convergence_sensitivity')

def oral():
    root=ROOT/'data/processed/m2'
    genus=pd.read_parquet(root/'PRJNA1512149_genus_counts.parquet').drop(columns=['Unclassified','Unresolved_species'],errors='ignore')
    taxa='Solobacterium Rothia Actinomyces Schaalia Lancefieldella Peptostreptococcus'.split()
    exposure=genus.reindex(columns=taxa,fill_value=0).sum(axis=1)/genus.sum(axis=1)
    case=genus.index.str.startswith('RCT');assert case.sum()==55 and (~case).sum()==59
    summary=dict(oral_dRCT_mean=exposure[case].mean(),oral_Control_mean=exposure[~case].mean(),oral_dRCT_median=exposure[case].median(),oral_Control_median=exposure[~case].median(),oral_welch_p=stats.ttest_ind(exposure[case],exposure[~case],equal_var=False).pvalue,oral_mannwhitney_p=stats.mannwhitneyu(exposure[case],exposure[~case],alternative='two-sided').pvalue)
    rows=[];candidates=set(read('M2_M5_candidate_genera').genus)
    for level in ['genus','species_approx']:
        c=pd.read_parquet(root/f'PRJNA1512149_{level}_counts.parquet').drop(columns=['Unclassified','Unresolved_species'],errors='ignore').loc[genus.index]
        c=c.loc[:,(c.gt(0).mean()>=.1)&(c.sum()>=100)]
        log=np.log(c+.5);clr=log.sub(log.mean(axis=1),axis=0)
        x=pd.DataFrame({'const':1.,'dRCT':case.astype(float),'oral_6_genera_relab':exposure},index=c.index)
        for taxon in clr:
            row=dict(row_type='taxon',level=level,taxon=taxon,n=114,n_dRCT=55,n_Control=59,focus=taxon.split()[0] in candidates or taxon in ['Anaerostipes caccae','Clostridium leptum'],**summary)
            for label,cols in [('unadjusted',['const','dRCT']),('adjusted',list(x))]:
                fit=sm.OLS(clr[taxon],x[cols]).fit(cov_type='HC3');ci=fit.conf_int().loc['dRCT']
                row.update({label+'_beta':fit.params['dRCT'],label+'_SE':fit.bse['dRCT'],label+'_ci95_low':ci.iloc[0],label+'_ci95_high':ci.iloc[1],label+'_pvalue':fit.pvalues['dRCT']})
            row['effect_change_percent']=100*(row['adjusted_beta']-row['unadjusted_beta'])/abs(row['unadjusted_beta']) if abs(row['unadjusted_beta'])>1e-12 else np.nan
            rows.append(row)
    d=pd.DataFrame(rows)
    for label in ['unadjusted','adjusted']:d[label+'_FDR_q']=d.groupby('level')[label+'_pvalue'].transform(lambda p:multipletests(p,method='fdr_bh')[1])
    samples=pd.DataFrame({'row_type':'sample_covariate','sample_id':genus.index,'group':np.where(case,'dRCT','Control'),'oral_6_genera_relab':exposure.to_numpy()})
    save(pd.concat([d,samples],ignore_index=True),'M2_oral_confounding_sensitivity');print('Oral',summary,flush=True)

def interactions():
    b=baseline();b['tertile']=pd.qcut(b.baseline_faecalibacterium_relab.rank(method='first'),3,labels=['Low','Mid','High'])
    p=read('M5_paired_individual_effects');p=p[p.intervention.isin(ARMS)&p.target.eq('but_m')&p.metric.isin(['net_flux','maximum_export'])].merge(b,on='sample_id').dropna(subset=['delta'])
    rows=[]
    for (arm,metric),g in p.groupby(['intervention','metric']):
        for predictor in ['baseline_faecalibacterium_relab','baseline_faecalibacterium_clr','baseline']:
            x=g[predictor];y=g.delta;fit=sm.OLS(y,sm.add_constant(x)).fit(cov_type='HC3');ci=fit.conf_int()
            rows.append(dict(row_type='within_intervention',intervention=arm,metric=metric,predictor=predictor,n=len(g),pearson_r=stats.pearsonr(x,y).statistic,spearman_rho=stats.spearmanr(x,y).statistic,intercept=fit.params['const'],intercept_ci95_low=ci.loc['const',0],intercept_ci95_high=ci.loc['const',1],slope=fit.params[predictor],ci95_low=ci.loc[predictor,0],ci95_high=ci.loc[predictor,1],pvalue=fit.pvalues[predictor],note='mathematical_coupling_delta_shares_subtracted_baseline' if predictor=='baseline' else 'observational_effect_modification'))
        for tertile,h in g.groupby('tertile',observed=True):rows.append(dict(row_type='tertile',intervention=arm,metric=metric,tertile=tertile,n=len(h),mean_delta=h.delta.mean(),median_delta=h.delta.median(),n_pos=int(h.delta.gt(1e-6).sum()),n_neg=int(h.delta.lt(-1e-6).sum()),n_zero=int(h.delta.abs().le(1e-6).sum())))
    singles=ARMS[:4]
    for metric in ['maximum_export','net_flux']:
        g=p[p.metric.eq(metric)&p.intervention.isin(singles)].copy()
        fit=smf.ols("delta ~ C(intervention, Treatment(reference='Anaerostipes_caccae')) * baseline_faecalibacterium_relab",data=g).fit(cov_type='cluster',cov_kwds={'groups':g.sample_id})
        for term in fit.params.index:
            ci=fit.conf_int().loc[term];rows.append(dict(row_type='cluster_interaction',metric=metric,term=term,n=len(g),n_patients=g.sample_id.nunique(),coefficient=fit.params[term],SE=fit.bse[term],ci95_low=ci.iloc[0],ci95_high=ci.iloc[1],pvalue=fit.pvalues[term],reference='Anaerostipes_caccae',note='main_effect_at_zero_baseline_abundance;other_minus_reference'))
    save(pd.DataFrame(rows),'M5_baseline_faecalibacterium_interaction')

def download(url,path):
    import requests
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists() and path.stat().st_size:return
    with requests.get(url,stream=True,timeout=(30,180)) as response:
        response.raise_for_status()
        with path.with_suffix(path.suffix+'.part').open('wb') as f:
            for chunk in response.iter_content(1<<20):f.write(chunk)
    path.with_suffix(path.suffix+'.part').replace(path)

def bmi_fit(gse):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    np.random.seed(SEED);dest=OUT/'stage2_bmi';dest.mkdir(exist_ok=True)
    output=dest/(gse+'.tsv')
    if output.exists():return gse,'cached'
    path=ROOT/f'data/raw/{gse}/{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz'
    download(f'https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc={gse}&format=file&file={path.name}',path)
    counts=pd.read_csv(path,sep='\t',index_col=0).T;counts.columns=counts.columns.astype(str)
    meta=read('M3_'+gse+'_sample_QC').set_index('Unnamed: 0').loc[counts.index]
    for c in ['age','bmi']:meta[c+'_centered']=pd.to_numeric(meta[c])-pd.to_numeric(meta[c]).mean()
    assert not meta[['age_centered','sex','bmi_centered','condition']].isna().any().any()
    keep=counts.ge(10).sum()>=meta.condition.value_counts().min()
    dds=DeseqDataSet(counts=counts.loc[:,keep].astype(int),metadata=meta[['age_centered','sex','bmi_centered','condition']],design='~ age_centered + sex + bmi_centered + condition',n_cpus=1,refit_cooks=True)
    design=np.asarray(dds.obsm['design_matrix']);assert np.linalg.matrix_rank(design)==design.shape[1]
    dds.deseq2();ds=DeseqStats(dds,contrast=['condition','Degenerative','Traumatic'],alpha=.05,n_cpus=1);ds.summary()
    result=ds.results_df;result.index.name='GeneID';result.to_csv(output,sep='\t');return gse,len(result)

def bmi_summary():
    gmt=ROOT/'data/raw/annotation/KEGG_2021_Human.gmt'
    download('https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=KEGG_2021_Human',gmt)
    pathways={line.split('\t')[0]:set(line.split('\t')[2:]) for line in gmt.read_text().splitlines()}
    ext=[read('M3_'+x+'_validation').set_index('Symbol') for x in ['GSE26051_shoulder_15_pairs','GSE298211_shoulder']]
    hubs=read('M3_dRCT_GREG_hubs');core=set('IL10 ANGPTL4 FTH1 FTL GPX4 SLC7A11 SLC3A2 AHR NFE2L2 HDAC1 HDAC2 HDAC3 CDKN1A ADRA2B FOS PTGS2 TGFB1'.split())
    rows=[]
    for gse,tissue in [('GSE180836','tendon'),('GSE180857','bursa')]:
        main=read('M3_'+gse+'_degenerative_vs_traumatic_DEGs').set_index('GeneID');main.index=main.index.astype(str)
        adj=pd.read_csv(OUT/'stage2_bmi'/f'{gse}.tsv',sep='\t',dtype={'GeneID':str}).set_index('GeneID').join(main[['Symbol']])
        summary=dict(row_type='cohort_summary',gse=gse,tissue=tissue)
        meta=read('M3_'+gse+'_sample_QC');deg=meta.loc[meta.condition.eq('Degenerative'),'bmi'];tra=meta.loc[meta.condition.eq('Traumatic'),'bmi']
        summary.update(n_degenerative=len(deg),n_traumatic=len(tra),bmi_mean_degenerative=deg.mean(),bmi_mean_traumatic=tra.mean(),bmi_welch_p=stats.ttest_ind(deg,tra,equal_var=False).pvalue)
        common=main[['log2FoldChange']].join(adj[['log2FoldChange']],rsuffix='_BMI').dropna()
        summary.update(lfc_pearson_r=stats.pearsonr(common.iloc[:,0],common.iloc[:,1]).statistic,lfc_spearman_rho=stats.spearmanr(common.iloc[:,0],common.iloc[:,1]).statistic)
        tier={}
        for label,d in [('main',main),('BMI',adj)]:
            same=[];opp=[];mapped=[];sig_same=[];sig_opp=[]
            for ex in ext:
                e=d[['Symbol','log2FoldChange']].join(ex[['log2_effect','pvalue']],on='Symbol')
                same.append(e.log2FoldChange*e.log2_effect>0);opp.append(e.log2FoldChange*e.log2_effect<0);mapped.append(e.log2_effect.notna())
                sig_same.append(same[-1] & e.pvalue.lt(.05));sig_opp.append(opp[-1] & e.pvalue.lt(.05))
            nominal=d.pvalue.lt(.05)&d.log2FoldChange.abs().gt(.5)
            anysame=same[0]|same[1];both=sig_same[0]|sig_same[1];opposite=sig_opp[0]|sig_opp[1]
            tier[label]=pd.Series(np.select([d.padj.lt(.05),nominal&anysame],['Tier 1','Tier 2'],default='not_selected'),index=d.index)
            # Exclude genes with conflicting significant external directions from the binomial denominator.
            ns=int((nominal&both&~opposite).sum());no=int((nominal&opposite&~both).sum())
            summary.update({label+'_testable_genes':int(d.pvalue.notna().sum()),label+'_FDR_lt_005':int(d.padj.lt(.05).sum()),label+'_nominal_candidates':int(nominal.sum()),label+'_external_mapped':int((nominal&(mapped[0]|mapped[1])).sum()),label+'_external_same':int((nominal&anysame).sum()),label+'_external_same_fraction':float((nominal&anysame).sum()/max(1,(nominal&(mapped[0]|mapped[1])).sum())),label+'_external_nominal_same':ns,label+'_external_nominal_opposite':no,label+'_external_nominal_mixed':int((nominal&both&opposite).sum()),label+'_external_binomial_p':stats.binomtest(ns,ns+no,.5).pvalue if ns+no else np.nan})
            background=set(d.loc[d.pvalue.notna(),'Symbol'].dropna());enrichment=[]
            for direction,sign in [('up',1),('down',-1)]:
                signal=set(d.loc[d.pvalue.lt(.05)&(d.log2FoldChange*sign).gt(.5),'Symbol'].dropna())
                for name,genes in pathways.items():
                    members=genes&background
                    if not 10<=len(members)<=500:continue
                    p=stats.fisher_exact([[len(signal&members),len(signal-members)],[len(members-signal),len(background-signal-members)]],alternative='greater').pvalue
                    enrichment.append(dict(direction=direction,pathway=name,pvalue=p))
            en=pd.DataFrame(enrichment);en['q']=multipletests(en.pvalue,method='fdr_bh')[1]
            fer=en[en.direction.eq('down')&en.pathway.str.lower().eq('ferroptosis')].iloc[0]
            summary.update({label+'_ferroptosis_down_ORA_p':fer.pvalue,label+'_ferroptosis_down_ORA_q':fer.q})
        summary['external_vote_rule']='significant_same_only_vs_significant_opposite_only;mixed_excluded_from_binomial_and_reported'
        rows.append(summary)
        for symbol in sorted(set(hubs.loc[hubs.gse.eq(gse),'Symbol'])|core):
            ids=main.index[main.Symbol.eq(symbol)]
            if not len(ids):
                rows.append(dict(row_type='candidate_gene',gse=gse,tissue=tissue,Symbol=symbol,original_hub=False,
                    main_tier='not_testable',BMI_tier='not_testable',tier_retained=False,tier_change='not_testable',note='not_in_original_filtered_gene_set'))
            for gene in ids:
                r=dict(row_type='candidate_gene',gse=gse,tissue=tissue,GeneID=gene,Symbol=symbol,original_hub=symbol in set(hubs.loc[hubs.gse.eq(gse),'Symbol']))
                for label,d in [('main',main),('BMI',adj)]:
                    for c in ['log2FoldChange','lfcSE','pvalue','padj']:r[label+'_'+c]=d.loc[gene,c] if gene in d.index else np.nan
                    r[label+'_tier']=tier[label].get(gene,'not_testable')
                before=r['main_tier'] in ['Tier 1','Tier 2'];after=r['BMI_tier'] in ['Tier 1','Tier 2']
                r['tier_retained']=before and after
                r['tier_change']='retained' if before and after else 'lost' if before else 'gained' if after else 'not_selected'
                rows.append(r)
    save(pd.DataFrame(rows),'M3_BMI_sensitivity_comparison')
    save(pd.DataFrame([r for r in rows if r['row_type']=='cohort_summary']),'M3_external_concordance_by_tissue')
    print(pd.DataFrame(rows).query("row_type=='cohort_summary'").to_string(index=False),flush=True)

def compute():
    oral();interactions()
    # Run ablation simulations, capacity resumptions, and BMI covariate fits sequentially.
    simulations()
    resume_capacities()
    with ProcessPoolExecutor(max_workers=10,max_tasks_per_child=1) as pool:
        for f in as_completed([pool.submit(bmi_fit,g) for g in ['GSE180836','GSE180857']]):print(f.result(),flush=True)
    bmi_summary()

def deliver():
    import evidence_report as er
    collect_simulations(jobs())
    bmi_summary()
    er.summarize()
    er.deliver(figures_only=True)
    a = read('M5_identifiability_ablation_controls')
    q = read('M5_QP_convergence_sensitivity')
    print(json.dumps({
        'ablation_conditions': len(a),
        'ablation_status': a.status.value_counts().to_dict(),
        'qp_sensitivity_conditions': len(q),
        'qp_sensitivity_status': q.status.value_counts().to_dict(),
    }, indent=2), flush=True)


def validate():
    from PIL import Image
    names = [
        'M5_identifiability_ablation_controls',
        'M5_QP_convergence_sensitivity',
        'M2_oral_confounding_sensitivity',
        'M5_baseline_faecalibacterium_interaction',
        'M3_BMI_sensitivity_comparison',
        'M5_paired_intervention_statistics',
    ]
    sizes = {}
    for name in names:
        d = read(name)
        assert len(d) > 0, name
        assert not np.isinf(d.select_dtypes(include=np.number).to_numpy()).any(), name
        sizes[name] = len(d)
    assert sizes[names[0]] == 40 and sizes[names[1]] == 20
    a = read(names[0])
    q = read(names[1])
    assert a.sample_id.nunique() == 5 and q[['sample_id', 'arm']].drop_duplicates().shape[0] == 20
    assert set(ARMS).issubset(set(q.arm))
    assert read(names[2]).row_type.eq('sample_covariate').sum() == 114
    bm = read(names[4])
    hubs = read('M3_dRCT_GREG_hubs')
    assert set(zip(hubs.gse, hubs.Symbol)).issubset(set(zip(bm.gse, bm.Symbol)))
    core = set('IL10 ANGPTL4 FTH1 FTL GPX4 SLC7A11 SLC3A2 AHR NFE2L2 HDAC1 HDAC2 HDAC3 CDKN1A ADRA2B FOS PTGS2 TGFB1'.split())
    for gse in ['GSE180836', 'GSE180857']:
        assert core.issubset(set(bm.loc[bm.gse.eq(gse), 'Symbol']))
    s = read(names[-1])
    sel = s.tier.isin(['Tier 1', 'Tier 2'])
    assert ((np.sign(s.loc[sel, 'mean_delta']) == np.sign(s.loc[sel, 'median_delta'])) & s.loc[sel, 'mean_delta'].ne(0)).all()
    assert (s.n_pos + s.n_neg + s.n_zero).eq(s.n_paired).all()
    fig = ROOT / 'results/figures/Fig5_InSilico_LBP_KnockIn'
    im = Image.open(fig.with_suffix('.png'))
    im.load()
    assert abs(im.info['dpi'][0] - 300) < 1
    assert fig.with_suffix('.pdf').stat().st_size > 1000
    assert MODELS.resolve().is_relative_to((ROOT / '.tmp').resolve())
    if MODELS.exists():
        shutil.rmtree(MODELS)
    import importlib.metadata as metadata
    print(json.dumps(dict(
        status='PASS',
        table_rows=sizes,
        png_size=im.size,
        ablation_status=a.status.value_counts().to_dict(),
        qp_sensitivity_status=q.status.value_counts().to_dict(),
        versions={p: metadata.version(p) for p in ['pydeseq2', 'micom', 'optlang', 'osqp', 'highspy', 'numpy', 'scipy', 'pandas', 'statsmodels']},
    ), indent=2), flush=True)

if __name__=='__main__':
    command=sys.argv[1]
    if command=='one':solve_one(json.loads(sys.argv[2]))
    elif command=='compute':compute()
    elif command=='simulations':simulations()
    elif command=='resume-capacity':resume_capacities()
    elif command=='bmi':
        with ProcessPoolExecutor(max_workers=10,max_tasks_per_child=1) as pool:
            for f in as_completed([pool.submit(bmi_fit,g) for g in ['GSE180836','GSE180857']]):print(f.result(),flush=True)
        bmi_summary()
    elif command=='ko-check':ko_check()
    elif command=='deliver':deliver()
    elif command=='validate':validate()
    else:raise ValueError(command)
