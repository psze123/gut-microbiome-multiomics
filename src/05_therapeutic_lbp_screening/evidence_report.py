"""RefSeq strain genome biosafety screening, signed transcriptomic reversal tests, paired statistics, and Figure 5 plotting."""
from run_m5 import *
import re, gzip
from urllib.parse import quote
from concurrent.futures import ThreadPoolExecutor
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests
COMPOUNDS={
 'Indole-3-lactic acid':['Indole-3-lactic acid'],
 'Indole-3-acetaldehyde':['2-(1H-indol-3-yl)acetaldehyde'],
 'Indole-3-carboxaldehyde':['Indole-3-carboxaldehyde'],
 'Indole-3-acetic acid':['Indole-3-acetic acid'],
 'Indoleacrylic acid':['3-Indoleacrylic acid'],
 'Indole-3-propionic acid':['3-Indolepropionic acid'],
 'Indole':['Indole'],'Butyrate':['Butyrate'],'Propionate':['Propionate'],
 'Vitamin E / alpha-Tocopherol':['Vitamin E','alpha-Tocopherol'],'Thiamine':['Thiamine']}

def fetch(url,path):
    if path.exists():return path
    for attempt in range(2):
        try:
            r=requests.get(url,timeout=60);r.raise_for_status();path.write_bytes(r.content);return path
        except requests.RequestException as exc:
            if attempt==1: print('SOURCE_UNAVAILABLE',url,str(exc),flush=True)
    return None

def genomes():
    names=sorted({s for r in json.loads((OUT/'panel.json').read_text()) for s in r['species']})
    def one(name):
        rows=[]; url='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/'+quote(name)+'/dataset_report?page_size=100&filters.reference_only=true'
        path=fetch(url,RAW/(name.replace(' ','_')+'_ncbi.json'))
        reports=json.loads(path.read_text()).get('reports',[]) if path else []
        type_names={'Anaerostipes caccae':'Anaerostipes caccae DSM 14662','Clostridium leptum':'[Clostridium] leptum DSM 753'}
        if name in type_names:
            type_url='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/'+quote(type_names[name])+'/dataset_report?page_size=20'
            tp=fetch(type_url,RAW/(name.replace(' ','_')+'_type_ncbi.json'))
            if tp:reports=[r for r in json.loads(tp.read_text()).get('reports',[]) if r['accession'].startswith('GCF_')]
        if not reports: return [dict(species=name,status='no_reference_assembly_returned',source=url)]
        r=reports[0]; acc=r['accession']; asm=r['assembly_info']; strain=r['organism'].get('infraspecific_names',{}).get('strain','')
        prefix=acc+'_'+asm['assembly_name'];digits=acc.split('_')[1].split('.')[0]
        base='https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/'+ '/'.join(digits[i:i+3] for i in range(0,9,3))+'/'+prefix
        feature_url=base+'/'+prefix+'_feature_table.txt.gz'
        ft=fetch(feature_url,RAW/(acc+'_feature_table.txt.gz'))
        cls='guild_benchmark_control' if name in ['Faecalibacterium prausnitzii','Bacteroides ovatus'] else 'M2_cohort_depleted_commensal'
        common=dict(species=name,candidate_class=cls,GCF=acc,strain=strain,assembly_level=asm['assembly_level'],source=feature_url,
            annotation_release=r.get('annotation_info',{}).get('release_date',''),model_scope='species_pangenome_separate_from_representative_genome')
        if not ft:return [dict(**common,status='annotation_unavailable')]
        df=pd.read_csv(ft,sep='\t',compression='gzip',low_memory=False).fillna('')
        df=df[df['# feature']=='CDS'].copy()
        patterns={
          'tnaA':r'\btnaA\b|tryptophanase','ipdC_iad':r'\bipdC\b|indole.?pyruvate decarboxylase|indole.?acetaldehyde dehydrogenase',
          'aat_fldH_ldhA_acdA':r'\b(aat|fldH|ldhA|acdA)\b|aromatic.amino.acid aminotransferase|phenyllactate dehydrogenase',
          'but':r'butyryl.CoA:acetate CoA.transferase|butyrate.acetoacetate CoA.transferase|\bbut\b',
          'buk_ptb':r'\b(buk|ptb)\b|butyrate kinase|phosphate butyryltransferase',
          'bhbd_bcd_etfAB':r'\b(bhbd|hbd|bcd|etfA|etfB)\b|butyryl.CoA dehydrogenase|3.hydroxybutyryl.CoA dehydrogenase|electron transfer flavoprotein subunit',
          'thiC':r'\bthiC\b|phosphomethylpyrimidine synthase',
          'thiE':r'\bthiE\b|^thiamine phosphate synthase',
          'thiF':r'\bthiF\b|ThiS adenylyltransferase',
          'thiG':r'\bthiG\b|thiazole synthase',
          'thiH':r'\bthiH\b|2.iminoacetate synthase',
          'toxin_virulence_annotation':r'enterotoxin|cytotoxin|hemolysin|haemolysin|shiga.toxin|botulin|tetanus|\b(tcdA|tcdB|cdtA|cdtB|bft)\b',
          'AMR_annotation':r'beta.lactamase|tetracycline.resistance|vancomycin.resistance|macrolide.resistance|aminoglycoside.*(acetyltransferase|phosphotransferase)|\b(tetM|tetW|tetO|ermB|vanA|vanB|mcr-1)\b',
          'mobile_element_annotation':r'transposase|integrase|conjugal.transfer|conjugative'}
        texts=df.get('symbol',pd.Series('',index=df.index)).astype(str)+' '+df['name'].astype(str)
        mobile=df[texts.str.contains(patterns['mobile_element_annotation'],case=False,regex=True)]
        for key,pattern in patterns.items():
            hit=df[texts.str.contains(pattern.replace('(', '(?:'),case=False,regex=True)]
            nearby=[]
            if key=='AMR_annotation':
                for _,h in hit.iterrows():
                    distances=(pd.to_numeric(mobile.start)-float(h.start)).abs()
                    matches=mobile[(mobile.genomic_accession==h.genomic_accession)&(distances<=10000)]
                    if len(matches):nearby.append(str(h.locus_tag)+':'+','.join(matches.locus_tag.astype(str)))
            rows.append(dict(**common,feature=key,n_hits=len(hit),locus_tags=';'.join(hit.locus_tag.astype(str)),
                annotation_names=';'.join(hit['name'].astype(str).unique()),status='annotation_hit' if len(hit) else 'not_annotated',
                mobile_within_10kb=';'.join(nearby),
                interpretation='annotation_screen_only_not_sequence_based_clearance'))
        return rows
    with ThreadPoolExecutor(max_workers=4) as ex: rows=[x for group in ex.map(one,names) for x in group]
    pd.DataFrame(rows).to_csv(TABLE/'M5_strain_genome_biosafety.tsv',sep='\t',index=False)
    print('Genome records',len(rows),flush=True)

def es(ranks,n):
    if not len(ranks):return 0.
    x=np.sort(np.asarray(ranks)); k=len(x)
    plus=np.max(np.arange(1,k+1)/k-x/n);minus=np.min(np.arange(k)/k-(x-1)/n)
    return plus if abs(plus)>=abs(minus) else minus

def connectivity(up,down,n):
    a,b=es(up,n),es(down,n)
    if len(up) and len(down):return (a-b)/2 if a*b<0 else 0.
    return a if len(up) else -b

def reversal():
    fetch('https://bio-computing.hrbmu.edu.cn/gutMGene2.0_api/dow/downloadFolder?filepath=allfile/'+quote('Microbial metabolite-Host Gene.csv'),RAW/'gutmgene_metabolite_gene.csv')
    d=pd.read_csv(RAW/'gutmgene_metabolite_gene.csv').fillna('')
    records=[]
    for name,aliases in COMPOUNDS.items():
        subset=d[d.Metabolite.str.strip().str.lower().isin([a.lower() for a in aliases])]
        for _,r in subset.iterrows():
            gene=r.Gene.strip().upper();description=r.Description
            activity=gene in {'AHR','NR1I2','FFAR2','FFAR3','HCAR2','NFE2L2'} or gene.startswith('HDAC')
            expression=bool(re.search(r'expression|mRNA|transcript|gene.{0,20}(up|down).regulat',description,re.I))
            usable=r['human/mouse']=='human' and expression and not activity and r.Alteration in ['activation','inhibition']
            records.append(dict(compound=name,gene=gene,direction=1 if r.Alteration=='activation' else -1,
                usable=usable,organism=r['human/mouse'],PMID=r.PMID,description=description,
                reason='human_expression' if usable else 'activity_or_nonhuman_or_unspecified_expression'))
    # Human HT-29 transcript measurements, Ehrlich et al. 2020 Fig 5 and IL8 experiments.
    for gene,sign in [('CYP1A1',1),('GPX2',1),('SOD2',1),('NQO1',1),('CXCL8',-1)]:
        records.append(dict(compound='Indole-3-lactic acid',gene=gene,direction=sign,usable=True,organism='human',
            PMID='33225894',description='HT-29 expression; https://pmc.ncbi.nlm.nih.gov/articles/PMC7681996/',reason='curated_human_expression'))
    evidence=pd.DataFrame(records);evidence.to_csv(TABLE/'M5_signed_signature_evidence.tsv',sep='\t',index=False)
    cohorts={}
    for gse in ['GSE180836','GSE180857']:
        t=pd.read_csv(TABLE/f'M3_{gse}_degenerative_vs_traumatic_DEGs.tsv',sep='\t').dropna(subset=['Symbol','stat'])
        t=t.sort_values(['baseMean','GeneID'],ascending=[False,True]).drop_duplicates('Symbol')
        cohorts[gse]=t.set_index('Symbol')['stat']
    t=pd.read_csv(TABLE/'M3_GSE26051_shoulder_15_pairs_validation.tsv',sep='\t').dropna(subset=['Symbol','log2_effect','SE'])
    cohorts['GSE26051']=t.set_index('Symbol').eval('log2_effect / SE')
    rows=[];rng=np.random.default_rng(SEED)
    for cohort,values in cohorts.items():
        values=values[np.isfinite(values)].sort_values(ascending=False);ranks=pd.Series(np.arange(1,len(values)+1),index=values.index)
        for name in COMPOUNDS:
            e=evidence[(evidence.compound==name)&evidence.usable]
            signs=e.groupby('gene').direction.agg(lambda x:x.iloc[0] if x.nunique()==1 else 0)
            signs=signs[(signs!=0)&signs.index.isin(ranks.index)]
            up=ranks.loc[signs[signs>0].index].to_numpy();down=ranks.loc[signs[signs<0].index].to_numpy()
            k=len(signs);score=connectivity(up,down,len(values)) if k else np.nan
            p=np.nan
            if k>=3:
                null=np.empty(10000)
                for i in range(10000):
                    perm=rng.choice(len(values),k,replace=False)+1
                    null[i]=connectivity(perm[:len(up)],perm[len(up):],len(values))
                p=(1+np.sum(null<=score))/(10001)
            rows.append(dict(compound=name,cohort=cohort,score=score,pvalue=p,n_up=len(up),n_down=len(down),
                genes=';'.join(signs.index),n_permutations=10000 if k>=3 else 0,seed=SEED,
                status='tested' if k>=3 else 'insufficient_human_expression_signature',signature_source='literature_curated_not_LINCS'))
    result=pd.DataFrame(rows);result['FDR_q']=np.nan
    for cohort,sub in result.groupby('cohort'):
        idx=sub.index[sub.pvalue.notna()];result.loc[idx,'FDR_q']=multipletests(result.loc[idx,'pvalue'],method='fdr_bh')[1]
    main=result[result.cohort=='GSE180836'].set_index('compound').score
    ext=result[result.cohort=='GSE26051'].set_index('compound').score
    result['external_same_reversal']=result.compound.map(main<0)&result.compound.map(ext<0)
    result['tier']=np.select([(result.FDR_q<.05)&(result.score<0),
         (result.pvalue<.05)&(result.score<0)&result.external_same_reversal],['Tier 1','Tier 2'],default='not_selected')
    result.to_csv(TABLE/'M5_postbiotic_transcriptome_reversal.tsv',sep='\t',index=False)
    print(result[result.cohort=='GSE180836'].to_string(index=False),flush=True)

def summarize():
    panel=pd.DataFrame(json.loads((OUT/'panel.json').read_text())).set_index('intervention')
    long=[];growth=[];status=[]
    stamps=sorted((OUT/'samples').glob('*/*/complete.json'))+sorted((OUT/'samples').glob('*/*/failed.json'))
    for stamp in stamps:
        meta=json.loads(stamp.read_text());sample=meta['sample'];intervention=meta['intervention'];dest=stamp.parent
        failed=stamp.name=='failed.json'
        failure_status=meta.get('status','solver_non_optimal')
        pfba_valid=(dest/'pfba_complete.json').exists() or not failed
        if failed:
            pf=json.loads((dest/'pfba_complete.json').read_text()) if pfba_valid else {}
            meta.update(tolerance=1e-6,community_growth=pf.get('community_growth',np.nan),qp_info=pf.get('qp_info',[]))
        cls=panel.loc[intervention,'candidate_class'] if intervention in panel.index else ('knockout_sensitivity' if intervention.startswith('KO_') else 'baseline')
        common=dict(sample_id=sample,intervention=intervention,candidate_class=cls)
        flux=pd.read_parquet(dest/'flux.parquet') if pfba_valid else pd.DataFrame([dict(metabolite=m+'_m',net_flux=np.nan,positive_export=np.nan,exchange_present=True,tolerance=1e-6) for m in METABOLITES])
        for _,r in flux.iterrows():
            for metric in ['net_flux','positive_export']:
                long.append(dict(**common,metric=metric,target=r.metabolite,value=r[metric] if r.exchange_present else 0.,
                    status=('ok' if pfba_valid else failure_status) if r.exchange_present else 'structural_zero_exchange_absent',tolerance=r.tolerance))
        capacity=pd.read_parquet(dest/'capacity.parquet') if (dest/'capacity.parquet').exists() else pd.DataFrame(columns=['metabolite','maximum_export','status'])
        for m in TARGETS:
            if m+'_m' not in set(capacity.metabolite):
                capacity=pd.concat([capacity,pd.DataFrame([dict(metabolite=m+'_m',maximum_export=np.nan,status=failure_status)])],ignore_index=True)
        for _,r in capacity.iterrows():
            absent=r.status=='exchange_absent'
            long.append(dict(**common,metric='maximum_export',target=r.metabolite,value=0. if absent else r.maximum_export,
                status='structural_zero_exchange_absent' if absent else r.status,tolerance=meta['tolerance']))
        grow=pd.read_parquet(dest/'growth.parquet') if pfba_valid else pd.DataFrame(columns=['taxon','growth_rate'])
        for _,r in grow.iterrows():
            growth.append({**r.to_dict(),**common})
            if r.taxon in ['Segatella','Klebsiella','Desulfovibrio','Alistipes']:
                long.append(dict(**common,metric='pathobiont_growth',target=r.taxon,value=r.growth_rate,status='ok',tolerance=meta['tolerance']))
        for target in [t for t in ['Segatella','Klebsiella','Desulfovibrio','Alistipes'] if t not in set(grow.taxon)]:
            long.append(dict(**common,metric='pathobiont_growth',target=target,value=np.nan,status='taxon_not_modeled' if pfba_valid else failure_status,tolerance=meta['tolerance']))
        long.append(dict(**common,metric='community_growth',target='community',value=meta['community_growth'],status='ok' if pfba_valid else failure_status,tolerance=meta['tolerance']))
        q=meta.get('qp_info',[])
        status.append(dict(**common,condition_status=failure_status if failed else 'complete',pfba_status='optimal' if pfba_valid else 'not_obtained',
            capacity_status=';'.join(capacity.metabolite.astype(str)+':'+capacity.status.astype(str)),
            recorded_error=meta.get('prior_or_current_error',''),retry_attempts=meta.get('attempts',0),
            retry_strategy=meta.get('strategy',meta.get('retry_strategy','original')),seconds=meta['seconds'],qp_status=q[-1]['status'] if q else 'not_recorded_or_M2_baseline',
            osqp_algebra=meta.get('osqp_algebra','builtin'),
            qp_iterations=q[-1]['iterations'] if q else np.nan,
            qp_primal_residual=q[-1]['primal_residual'] if q else np.nan,
            qp_dual_residual=q[-1]['dual_residual'] if q else np.nan))
    long=pd.DataFrame(long);growth=pd.DataFrame(growth)
    long.to_csv(TABLE/'M5_individual_intervention_results.tsv',sep='\t',index=False)
    growth.to_parquet(TABLE/'M5_individual_growth.parquet',index=False)
    pd.DataFrame(status).to_csv(TABLE/'M5_solver_status.tsv',sep='\t',index=False)
    baseline=long[long.intervention=='Baseline'][['sample_id','metric','target','value','tolerance','status']].rename(columns={'value':'baseline','tolerance':'baseline_tolerance','status':'baseline_status'})
    pairs=long[long.intervention!='Baseline'].merge(baseline,on=['sample_id','metric','target'],how='left')
    pairs['delta']=pairs.value-pairs.baseline
    pairs.to_csv(TABLE/'M5_paired_individual_effects.tsv',sep='\t',index=False)
    rows=[]
    for key,g in pairs.groupby(['intervention','candidate_class','metric','target']):
        finite=g.dropna(subset=['delta']);d=finite.delta.to_numpy();n=len(d)
        tol=max(g.tolerance.max(),g.baseline_tolerance.max())
        avg=np.mean(d) if n else np.nan;se=stats.sem(d) if n>1 else np.nan
        ci=stats.t.ppf(.975,n-1)*se if n>1 else np.nan
        k=int(stats.binom.ppf(.025,n,.5)) if n else 0
        ordered=np.sort(d)
        medlo,medhi=(ordered[k-1],ordered[n-k]) if k>=1 else (np.nan,np.nan)
        dw=np.where(abs(d)<=tol,0,d);p=t=np.nan
        if n>1 and np.std(d)>0:t=stats.ttest_1samp(d,0).pvalue
        if n>1 and np.any(dw):
            p=stats.wilcoxon(dw,zero_method='wilcox',method='approx').pvalue
        elif n>1:
            p=1.0
            if np.all(d==0):t=1.0
        rows.append(dict(zip(['intervention','candidate_class','metric','target'],key),n_pairs=n,n_paired=n,n_expected=len(g),
            excluded_solver_items=';'.join(f'{r.sample_id} (intervention={r.status}, baseline={r.baseline_status})' for r in g.loc[g.delta.isna() & ~g.status.eq('taxon_not_modeled')].itertuples()),mean_delta=avg,
            n_baseline_structural_zero=int(g.baseline_status.eq('structural_zero_exchange_absent').sum()),
            n_intervention_structural_zero=int(g.status.eq('structural_zero_exchange_absent').sum()),
            median_delta=np.median(d) if n else np.nan,ci95_low=avg-ci,ci95_high=avg+ci,
            n_pos=int((d>tol).sum()),n_neg=int((d<-tol).sum()),n_zero=int((abs(d)<=tol).sum()),
            direction_concordance=max(int((d>tol).sum()),int((d<-tol).sum()))/n if n else np.nan,
            median_ci95_low=medlo,median_ci95_high=medhi,
            baseline_mean=finite.baseline.mean(),intervention_mean=finite.value.mean(),
            wilcoxon_p=p,paired_t_p=t,pvalue=p,status=('all_differences_within_solver_tolerance' if n>1 and not np.any(dw) else 'tested') if np.isfinite(p) else 'insufficient_pairs'))
    summary=pd.DataFrame(rows);summary['FDR_q']=np.nan
    # Each outcome domain is a prespecified family across interventions and targets; KO separate.
    summary['family']=summary.metric+'_'+np.where(summary.intervention.str.startswith('KO_'),'KO','KI')
    for _,g in summary.groupby('family'):
        idx=g.index[g.pvalue.notna()]
        if len(idx):summary.loc[idx,'FDR_q']=multipletests(summary.loc[idx,'pvalue'],method='fdr_bh')[1]
    same=(np.sign(summary.mean_delta)==np.sign(summary.median_delta)) & summary.mean_delta.ne(0) & summary.median_delta.ne(0)
    summary['tier']=np.select([(summary.FDR_q<.05)&same,(summary.pvalue<.05)&same,
        (summary.FDR_q<.05)&~same],['Tier 1','Tier 2','heterogeneous_discordant_sign'],default='not_selected')
    summary.to_csv(TABLE/'M5_paired_intervention_statistics.tsv',sep='\t',index=False)
    ki=growth[growth.taxon.str.startswith('KI_')].copy();ki['engrafted']=ki.growth_rate>1e-4
    eng=[]
    for (intervention,taxon),g in ki.groupby(['intervention','taxon']):
        eng.append(dict(intervention=intervention,taxon=taxon,candidate_class=g.candidate_class.iloc[0],n=len(g),n_expected=55,n_solver_missing=55-len(g),
            n_engrafted=int(g.engrafted.sum()),engraftment_rate=g.engrafted.mean(),mean_growth=g.growth_rate.mean(),
            median_growth=g.growth_rate.median(),q25=g.growth_rate.quantile(.25),q75=g.growth_rate.quantile(.75)))
    pd.DataFrame(eng).to_csv(TABLE/'M5_engraftment_summary.tsv',sep='\t',index=False)
    print('Checkpoints',len(status),'paired summaries',len(summary),flush=True)

def candidate_feature_matrix(ax, audit, genome):
    """Display the saved species/model and representative-genome screen."""
    from matplotlib.patches import FancyBboxPatch, Patch
    from msystems_palette import CHARCOAL, DUSTY_CORAL, SAGE_TEAL, panel_title
    species = ['Anaerostipes caccae', 'Blautia wexlerae', 'Clostridium leptum',
               'Clostridium scindens', 'Eisenbergiella tayi', 'Blautia provencensis',
               'Faecalibacterium prausnitzii']
    labels = [r'$\mathit{A.\ caccae}$', r'$\mathit{B.\ wexlerae}$', r'$\mathit{C.\ leptum}$',
              r'$\mathit{C.\ scindens}$', r'$\mathit{E.\ tayi}$',
              r'$\mathit{B.\ provencensis}$', r'$\mathit{F.\ prausnitzii}$ [benchmark]']
    columns = ['Cohort-\ndepleted', 'AGORA2\nmodel', 'Butyrate\n($\\mathit{but}$/$\\mathit{buk}$)',
               'Thiamine\n($\\mathit{thiCEFGH}$)', 'No AMR\ngene hit', 'No clinical /\nbile risk']
    a = audit[audit['rank'].eq('species')].set_index('taxon')
    hits = genome.pivot(index='species', columns='feature', values='n_hits')
    palette = {'present':SAGE_TEAL, 'absent':'#E8ECEF', 'risk':DUSTY_CORAL,
               'unassessed':'#B5BFC7', 'benchmark':'#B5BFC7', 'genus':'#B5BFC7'}
    for i, name in enumerate(species):
        r = a.loc[name]
        if name == 'Faecalibacterium prausnitzii':
            cohort = 'benchmark'
        elif pd.notna(r.pvalue) and r.pvalue < .05 and r.effect_dRCT_minus_Control < 0:
            cohort = 'present'
        else:
            # B. wexlerae is supported by the depleted genus, not a species test.
            genus = audit[audit['rank'].eq('genus') & audit.taxon.eq(name.split()[0])]
            cohort = 'genus' if len(genus) and genus.pvalue.iloc[0] < .05 and genus.effect_dRCT_minus_Control.iloc[0] < 0 else 'absent'
        values = [cohort, 'present' if bool(r.model_available) else 'absent']
        if name in hits.index:
            h = hits.loc[name]
            values += ['present' if h['but'] > 0 or h['buk_ptb'] > 0 else 'absent',
                       'present' if all(h[g] > 0 for g in ['thiC','thiE','thiF','thiG','thiH']) else 'absent',
                       'present' if h['AMR_annotation'] == 0 else 'risk',
                       'risk' if any(flag in str(r.safety) for flag in ['secondary_bile_acid', 'clinical_blood']) else 'present']
        else:
            values += ['unassessed'] * 4
        for j, state in enumerate(values):
            missing = state == 'unassessed'
            rect = FancyBboxPatch((j - .44, i - .40), .88, .80,
                                  boxstyle='round,pad=0.02,rounding_size=0.10',
                                  facecolor=palette[state], edgecolor='white',
                                  linewidth=.5, hatch='///' if missing else None)
            ax.add_patch(rect)
            if state in ('genus', 'benchmark'):
                ax.text(j, i, 'g' if state == 'genus' else 'b', ha='center', va='center',
                        fontsize=9.6, color=CHARCOAL, weight='bold')
    ax.set(xlim=(-.5,5.5),ylim=(6.5,-.5),xticks=range(6),xticklabels=columns,
           yticks=range(7),yticklabels=labels)
    ax.tick_params(axis='both',length=0,labelsize=9.2)
    ax.tick_params(axis='x',pad=6)
    for spine in ax.spines.values():
        spine.set_visible(False)
    panel_title(ax, 'A', 'Candidate feature and safety screening')
    ax.legend(handles=[Patch(facecolor=palette['present'],label='Present / pass'),
                       Patch(facecolor=palette['absent'],label='Absent'),
                       Patch(facecolor=palette['risk'],label='Risk flag'),
                       Patch(facecolor=palette['unassessed'],label='b: benchmark; g: genus'),
                       Patch(facecolor=palette['unassessed'],edgecolor='white',hatch='///',label='Not assessed')],
              loc='upper center',bbox_to_anchor=(.5,-.24),ncol=3,fontsize=8.9,frameon=False,columnspacing=1.0,handlelength=1.35)


def deliver(figures_only=False):
    """Run only after model jobs finish; tables are the sole source of numerical panels."""
    import sys
    sys.path.insert(0, str(ROOT / 'src/00_setup'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgba
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch, Rectangle
    from msystems_palette import (
        apply_msystems_style, panel_title, MORANDI_STRAINS, MORANDI_LINES, MORANDI_DIV,
        CHARCOAL, SOFT_BOX_BG, SLATE_BLUE, STONE_GRAY, SAGE_TEAL, OCHRE_GOLD, DUSTY_PLUM,
    )

    apply_msystems_style(10.2)
    summ = pd.read_csv(TABLE / 'M5_paired_intervention_statistics.tsv', sep='\t')
    eng = pd.read_csv(TABLE / 'M5_engraftment_summary.tsv', sep='\t')
    rev = pd.read_csv(TABLE / 'M5_postbiotic_transcriptome_reversal.tsv', sep='\t')
    audit = pd.read_csv(TABLE / 'M5_candidate_audit_and_safety.tsv', sep='\t')
    genome = pd.read_csv(TABLE / 'M5_strain_genome_biosafety.tsv', sep='\t')
    panel = (pd.DataFrame(json.loads((OUT / 'panel.json').read_text())) if (OUT / 'panel.json').exists()
             else pd.read_csv(TABLE / 'M5_intervention_panel.tsv', sep='\t'))
    order = list(panel.intervention)
    labels = {}
    plain_labels = {}
    for arm in panel.itertuples():
        genus, _, species = arm.intervention.partition('_')
        if species:
            plain_labels[arm.intervention] = f'{genus[0]}. {species}'
            fmt = rf'$\mathit{{{genus[0]}.\ {species}}}$'
        else:
            plain_labels[arm.intervention] = genus
            fmt = genus
        labels[arm.intervention] = fmt + (' [benchmark]' if arm.candidate_class == 'guild_benchmark_control' else '')
    colors = dict(zip(order, MORANDI_STRAINS))
    met_short = {'indole_m': 'Indole', 'ind3ac_m': 'IAA', 'indlac_m': 'ILA', 'skatole_m': 'Skatole',
                 'but_m': 'Butyrate', 'ppa_m': 'Propionate', 'ac_m': 'Acetate', 'thm_m': 'Thiamine',
                 'pydam_m': 'Pyridoxamine', 'cgly_m': 'Cys-Gly', 'orn_m': 'Ornithine', 'h2s_m': 'H$_2$S'}
    fig = plt.figure(figsize=(13.0, 15.6))
    left, right = .136, .636
    area = .298
    a = fig.add_axes([left, .845, area, .118])
    candidate_feature_matrix(a, audit, genome)

    b = fig.add_axes([right, .845, area, .118])
    panel_title(b, 'B', 'Predicted engraftment (>10$^{-4}$ h$^{-1}$)')
    ylabels = []
    for k, row in enumerate(eng.itertuples()):
        name = labels[row.intervention]
        if row.intervention == 'Combination':
            name = f'Combination: {labels[row.taxon.removeprefix("KI_")]}'
        ylabels.append(name)
        pct = 100 * row.engraftment_rate
        b.barh(k, pct, color=colors[row.intervention], height=.52, zorder=2)
        b.text(102, k, f'{row.n_engrafted}/{row.n}', va='center', fontsize=9.3)
    b.axvline(100, color=STONE_GRAY, ls='--', lw=.8, zorder=1)
    b.set_yticks(range(len(eng)), ylabels)
    b.invert_yaxis()
    b.set(xlim=(0, 117), xticks=[0, 25, 50, 75, 100], xlabel='Patients (%)')
    b.tick_params(axis='y', length=0, labelsize=9.1)

    missing = '#D4DBE0'
    cmap = MORANDI_DIV.with_extremes(bad=missing)

    def heatmap(ax, values, ylabel, xlabel, scale):
        n, m = values.shape
        image = ax.pcolormesh(np.arange(m + 1) - .5, np.arange(n + 1) - .5, values,
                              cmap=cmap, vmin=-1, vmax=1, edgecolors='white', lw=.85)
        ax.set_ylim(n - .5, -.5)
        ax.set_yticks(range(n), ylabel)
        ax.set_xticks(range(m), xlabel, rotation=37, ha='right', rotation_mode='anchor')
        ax.tick_params(length=0, pad=4)
        ax.spines[:].set_visible(False)
        cb = fig.colorbar(image, cax=ax.inset_axes([1.035, .16, .022, .68]), ticks=[-1, 0, 1])
        cb.solids.set_rasterized(False)
        cb.solids.set_edgecolor('face')
        cb.ax.tick_params(length=2, labelsize=8.7)
        cb.set_label(scale, fontsize=9.0, labelpad=2.5)
        cb.outline.set_visible(False)

    panels = [
        ('C', left, .655, 'net_flux', [m + '_m' for m in METABOLITES], 'Default pFBA: paired net-flux change'),
        ('D', right, .655, 'maximum_export', [m + '_m' for m in TARGETS],
         'Growth-constrained LP capacity change (≥90% growth)'),
        ('E', left, .459, 'pathobiont_growth', ['Segatella', 'Klebsiella', 'Desulfovibrio', 'Alistipes'],
         'Endogenous pathobiont growth change (h$^{-1}$)'),
    ]
    symbols = {'Tier 1': '*', 'Tier 2': '+', 'heterogeneous_discordant_sign': '!'}
    for letter, xpos, ypos, metric, targets, title in panels:
        ax = fig.add_axes([xpos, ypos, area, .114])
        sub = summ[(summ.metric == metric) & summ.intervention.isin(order)]
        means = sub.pivot(index='intervention', columns='target', values='mean_delta').reindex(index=order, columns=targets)
        tiers = sub.pivot(index='intervention', columns='target', values='tier').reindex_like(means)
        norm = means / means.abs().max().replace(0, 1)
        heatmap(ax, norm, [labels[k] for k in order], [met_short.get(t, t) for t in targets],
                'Mean Δ / column max |Δ|')
        for i, j in np.ndindex(means.shape):
            symbol = symbols.get(tiers.iat[i, j], '')
            color = 'white' if abs(norm.iat[i, j]) > .58 else CHARCOAL
            if letter == 'D' and targets[j] == 'but_m' and pd.notna(means.iat[i, j]):
                value = f'{means.iat[i, j]:+.2g}'.replace('-', '−')
                ax.text(j, i, value + symbol, ha='center', va='center', size=9.4, weight='bold', color=color)
            elif symbol:
                ax.text(j, i, symbol, ha='center', va='center', size=11.5, weight='bold', color=color)
        if letter == 'D':
            ax.add_patch(Rectangle((targets.index('but_m') - .5, -.5), 1, len(order),
                                   fill=False, ec=CHARCOAL, lw=1.6, clip_on=False))
        if letter == 'E':
            ax.text(targets.index('Segatella'), (len(order) - 1) / 2, 'NA\n(n = 0)', ha='center',
                    va='center', weight='bold', size=9.3, color=CHARCOAL, bbox=dict(fc=missing, ec='none', pad=2))
            for tick in ax.get_xticklabels():
                tick.set_fontstyle('italic')
        panel_title(ax, letter, title)

    fig.text(left, .603, '* q < 0.05    + P < 0.05    ! q < 0.05 with opposite mean and median signs',
             fontsize=8.9, color=CHARCOAL)

    f = fig.add_axes([right, .459, area, .114])
    scored_rev = rev.assign(score=rev.score.where(rev.status.eq('tested')))
    scores = scored_rev.pivot(index='compound', columns='cohort', values='score').loc[list(COMPOUNDS)]
    heatmap(f, scores, scores.index, scores.columns, 'Signed connectivity')
    f.set_xticks(range(len(scores.columns)), scores.columns, rotation=0, ha='center')
    f.tick_params(axis='y', labelsize=9.0)
    for name, tick in zip(scores.index, f.get_yticklabels()):
        if name in ['Indole-3-lactic acid', 'Indole-3-propionic acid', 'Indole']:
            tick.set_color('#315D56')
            tick.set_weight('bold')
    f.legend(handles=[Patch(fc=missing, label='NA (<3 target genes)')], loc='upper center',
             bbox_to_anchor=(.5, -.16), fontsize=8.9, borderaxespad=0)
    panel_title(f, 'F', 'Literature-based connectivity (negative = reversal)')

    paired = pd.read_csv(TABLE / 'M5_paired_individual_effects.tsv', sep='\t')
    taxonomy = pd.read_csv(TABLE / 'M2_MICOM_model_taxonomy.tsv', sep='\t')
    total = taxonomy.groupby('sample_id').abundance.sum()
    faec = taxonomy[taxonomy.genus.eq('Faecalibacterium')].groupby('sample_id').abundance.sum()
    baseline = (100 * faec.reindex(total.index, fill_value=0) / total).rename('baseline_pct')
    paired = paired[paired.metric.eq('maximum_export') & paired.target.eq('but_m')].join(baseline, on='sample_id')
    g = fig.add_axes([left, .243, area, .143])
    for arm in ['Anaerostipes_caccae', 'Blautia_wexlerae', 'Clostridium_leptum']:
        pairs = paired[paired.intervention.eq(arm)].dropna(subset=['baseline_pct', 'delta'])
        x, y = pairs.baseline_pct.to_numpy(), pairs.delta.to_numpy()
        fit = stats.linregress(x, y)
        grid = np.linspace(x.min(), x.max(), 150)
        fitted = fit.intercept + fit.slope * grid
        if arm == 'Anaerostipes_caccae':
            residual = y - (fit.intercept + fit.slope * x)
            error = np.sqrt(np.sum(residual ** 2) / (len(x) - 2))
            half_ci = stats.t.ppf(.975, len(x) - 2) * error * np.sqrt(
                1 / len(x) + (grid - x.mean()) ** 2 / np.sum((x - x.mean()) ** 2))
            g.fill_between(grid, fitted - half_ci, fitted + half_ci, color=OCHRE_GOLD, alpha=.14, lw=0)
            crossing = -fit.intercept / fit.slope
            g.axvline(crossing, ls=':', color=OCHRE_GOLD, lw=1.1)
            g.annotate(f'Fitted mean Δ = 0\n({crossing:.1f}%)', (crossing, .98),
                       xycoords=('data', 'axes fraction'), xytext=(-4, 0), textcoords='offset points',
                       ha='right', va='top', size=8.8, color='#745726')
        g.scatter(x, y, s=16, alpha=.74, color=colors[arm], edgecolors='white', linewidths=.3,
                  label=plain_labels[arm])
        g.plot(grid, fitted, color=colors[arm], lw=1.4)
    g.axhline(0, color=STONE_GRAY, ls='--', lw=.8, zorder=0)
    g.set_xlabel(r'Baseline $\mathit{Faecalibacterium}$ in MICOM (%)')
    g.set_ylabel('Butyrate capacity change (mmol/[gDW·h])')
    g.legend(loc='upper right', prop={'size': 8.8, 'style': 'italic'}, handlelength=1)
    g.text(.985, .69, 'Shading: 95% CI for mean', transform=g.transAxes, ha='right', fontsize=8.6)
    panel_title(g, 'G', r'Baseline $\mathit{Faecalibacterium}$ and butyrate capacity')

    h = fig.add_axes([right, .243, area, .143])
    ab = pd.read_csv(TABLE / 'M5_identifiability_ablation_controls.tsv', sep='\t')
    dose = ab[ab.arm.eq('A_caccae_dose_gradient')]
    outcome = 'net_gain_over_matching_dilution_sham'
    styles = [('max', 'Max', 'o', 'none'), ('Q75', 'Q75', 's', '--'), ('median', 'Median', '^', '-.'),
              ('Q25', 'Q25', 'D', ':'), ('min', 'Min', 'o', '-')]
    for (key, label, marker, ls), color in zip(styles, MORANDI_LINES):
        valid = dose[dose.faecalibacterium_stratum.eq(key)].dropna(subset=[outcome]).sort_values('ki_abundance')
        h.plot(valid.ki_abundance * 100, valid[outcome], color=color, marker=marker, ls=ls,
               lw=1.8 if key == 'min' else 1.45, ms=7 if key == 'max' else 4.6,
               markerfacecolor='none' if key == 'max' else color, markeredgecolor=color,
               markeredgewidth=1.3 if key == 'max' else .5, zorder=5 if key == 'max' else 3,
               label=f'{label} baseline')
    bound = dose.groupby('ki_abundance').abundance_scaled_exchange_bound.first()
    h.plot(bound.index * 100, bound, '--', color=CHARCOAL, lw=1, zorder=4, label='Abundance × exchange upper bound')
    h.axhline(0, color=STONE_GRAY, ls=':', lw=.7, zorder=0)
    h.set(xticks=[2.5, 5, 10], yticks=[0, 25, 50, 75, 100], ylim=(-8, 138),
          xlabel=r'$\mathit{A.\ caccae}$ abundance (%)',
          ylabel='Gain over dilution sham (mmol/[gDW·h])')
    h.legend(loc='upper left', bbox_to_anchor=(.005, 1.01), fontsize=8.3, labelspacing=.17, handlelength=1.85,
             title=f'Matched dose conditions: {dose[outcome].count()}/{len(dose)}', title_fontsize=8.5)
    panel_title(h, 'H', 'Dose ablation: dilution-adjusted gain')

    banner = fig.add_axes([.044, .022, .926, .154])
    banner.axis('off')
    banner.set(xlim=(0, 1), ylim=(0, 1))
    panel_title(banner, 'I', 'Evidence boundaries and separated validation tracks')

    def card(x, y, w, h, title, body, color, origin=False):
        fill = SOFT_BOX_BG if origin else to_rgba(color, .055)
        box = FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=.013',
                             transform=banner.transAxes, fc=fill, ec=to_rgba(color, .5), lw=.7)
        banner.add_patch(box)
        if origin:
            strip = Rectangle((x, y), .006, h, transform=banner.transAxes, fc=color, ec='none')
        else:
            strip = Rectangle((x, y + h * .63), w, h * .37, transform=banner.transAxes,
                              fc=to_rgba(color, .17), ec='none')
        strip.set_clip_path(box)
        banner.add_patch(strip)
        banner.text(x + w / 2, y + h * .81, title, ha='center', va='center', fontsize=9.8, weight='bold')
        banner.text(x + w / 2, y + h * .33, body, ha='center', va='center', fontsize=9.2, linespacing=1.35)

    def arrow(start, end, color, dashed=False, curve=0):
        banner.add_patch(FancyArrowPatch(start, end, transform=banner.transAxes, color=color, lw=1.25,
                         arrowstyle='-|>', mutation_scale=9, linestyle='--' if dashed else '-',
                         connectionstyle=f'arc3,rad={curve}', shrinkA=1.5, shrinkB=1.5))

    card(.002, .30, .204, .40, 'Cohort depletion & ecology',
         '$\\mathit{Blautia}$ / $\\mathit{Anaerostipes}$ depleted\nSpecies model ≠ strain', SLATE_BLUE, origin=True)
    card(.263, .55, .222, .38, 'Track A: Local probe hypothesis',
         'ILA / IAld (plasma ↓); butyrate\n(bursal/tendon exposure untested)', SAGE_TEAL)
    card(.530, .55, .193, .38, 'Receptor / effector axes',
         'AHR → NFE2L2\nHDAC1–3 → chromatin', SAGE_TEAL)
    card(.767, .55, .231, .38, 'Candidate cells (tendon/muscle)',
         'TSPC C7; macrophages\nCD74$^{+}$ / CD55$^{+}$ / MYL9$^{+}$ FAPs', SAGE_TEAL)
    card(.263, .075, .222, .38, 'Track B: Stratified LBP screen',
         'Low baseline $\\mathit{Faecalibacterium}$\n(fitted mean Δ = 0 at 14.1%)', DUSTY_PLUM)
    card(.530, .075, .468, .38, 'Strain-level preclinical evaluation',
         'Representative-genome AMR/hemolysin triage;\nin vivo engraftment & tendon rescue', DUSTY_PLUM)
    arrow((.206, .53), (.263, .74), SAGE_TEAL, dashed=True, curve=-.20)
    arrow((.206, .47), (.263, .265), DUSTY_PLUM, dashed=True, curve=.20)
    arrow((.485, .74), (.530, .74), SAGE_TEAL)
    arrow((.723, .74), (.767, .74), SAGE_TEAL)
    arrow((.485, .265), (.530, .265), DUSTY_PLUM, dashed=True)
    base = ROOT / 'results/figures/Fig5_InSilico_LBP_KnockIn'
    for ext in ['pdf', 'png']:
        fig.savefig(base.with_suffix('.' + ext), dpi=300.05)
    plt.close(fig)
    if figures_only:
        return
    solver_status = pd.read_csv(TABLE / 'M5_solver_status.tsv', sep='\t')
    summary_info = {
        'conditions_total': len(solver_status),
        'conditions_complete': int(solver_status.condition_status.eq('complete').sum()),
        'interventions_summarized': int(summ.intervention.nunique()),
        'figure5': str(base.with_suffix('.pdf').relative_to(ROOT)),
    }
    print(json.dumps(summary_info, indent=2), flush=True)


def validate():
    from PIL import Image
    import importlib.metadata as metadata
    tables = {}
    checks = []
    for name in [
        'M5_candidate_audit_and_safety',
        'M5_intervention_panel',
        'M5_paired_intervention_statistics',
        'M5_engraftment_summary',
        'M5_postbiotic_transcriptome_reversal',
        'M5_strain_genome_biosafety',
    ]:
        d = pd.read_csv(TABLE / (name + '.tsv'), sep='\t')
        tables[name] = len(d)
        checks.append(len(d) > 0)
        for col in ['pvalue', 'FDR_q', 'wilcoxon_p', 'paired_t_p']:
            if col in d:
                checks.append(d[col].dropna().between(0, 1).all())
        checks.append(not np.isinf(d.select_dtypes(include=np.number).to_numpy()).any())
    eng = pd.read_csv(TABLE / 'M5_engraftment_summary.tsv', sep='\t')
    checks.append(eng.n.between(52, 55).all() and (eng.n + eng.n_solver_missing).eq(55).all() and len(eng) == 8)
    solver = pd.read_csv(TABLE / 'M5_solver_status.tsv', sep='\t')
    checks.append(len(solver) == 540 and int(solver.condition_status.ne('complete').sum()) <= 3)
    checks.append(eng.engraftment_rate.between(0, 1).all())
    im = Image.open(ROOT / 'results/figures/Fig5_InSilico_LBP_KnockIn.png')
    im.load()
    dpi = im.info.get('dpi')
    checks.append(dpi is not None and abs(dpi[0] - 300) < 1)
    checks.append((ROOT / 'results/figures/Fig5_InSilico_LBP_KnockIn.pdf').stat().st_size > 1000)
    assert MODELS.resolve().is_relative_to((ROOT / '.tmp').resolve())
    if MODELS.exists():
        shutil.rmtree(MODELS)
    pkgs = ['micom', 'cobra', 'osqp', 'optlang', 'highspy', 'numpy', 'scipy', 'pandas', 'statsmodels', 'matplotlib']
    result = dict(
        status='PASS' if all(checks) else 'FAIL',
        total_conditions=len(solver),
        complete_conditions=int(solver.condition_status.eq('complete').sum()),
        tables=tables,
        png_size=im.size,
        dpi=dpi,
        versions={p: metadata.version(p) for p in pkgs},
    )
    print(json.dumps(result, indent=2), flush=True)
    if result['status'] != 'PASS':
        raise RuntimeError('M5 table or figure validation failed')

if __name__=='__main__':
    import sys
    {'genomes':genomes,'reversal':reversal,'summarize':summarize,'deliver':deliver,'validate':validate}[sys.argv[1]]()
