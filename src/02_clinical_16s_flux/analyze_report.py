"""Clinical 16S diversity, differential abundance, baseline MICOM exchange analysis, and Figure 2 plotting."""
from common import *
import argparse
import importlib.metadata
import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import pdist,squareform
from statsmodels.stats.multitest import multipletests

def save(df,name):
    df.to_csv(TABLES/name,sep='\t',index=False)
    return df

def bh_tiers(df):
    good=df.pvalue.notna()
    df['FDR_q']=np.nan
    if good.any():df.loc[good,'FDR_q']=multipletests(df.loc[good,'pvalue'],method='fdr_bh')[1]
    df['tier']=np.select([df.FDR_q<0.05,df.pvalue<0.05],['Tier 1','Tier 2'],default='not_selected')
    return df

def contrast(x,y,resolution=0.):
    x=np.asarray(x,float);y=np.asarray(y,float)
    a=x.var(ddof=1)/len(x);b=y.var(ddof=1)/len(y);se=np.sqrt(a+b)
    delta=x.mean()-y.mean()
    resolved=np.ptp(np.concatenate([x,y]))>resolution
    out={'n_dRCT':len(x),'n_Control':len(y),'mean_dRCT':x.mean(),'mean_Control':y.mean(),
         'median_dRCT':np.median(x),'median_Control':np.median(y),'effect_dRCT_minus_Control':delta,
         'SE':se,'ci95_low':np.nan,'ci95_high':np.nan,'pvalue':np.nan,'df':np.nan,
         'status':'constant' if se==0 else 'tested' if resolved else 'below_solver_resolution'}
    if se>0 and resolved:
        dof=(a+b)**2/(a*a/(len(x)-1)+b*b/(len(y)-1));stat=delta/se
        bound=stats.t.ppf(.975,dof)*se
        out.update(ci95_low=delta-bound,ci95_high=delta+bound,pvalue=2*stats.t.sf(abs(stat),dof),df=dof)
    return out

def differential_taxa(counts,level):
    counts=counts.drop(columns=['Unclassified','Unresolved_species'],errors='ignore')
    eligible=(counts.gt(0).mean()>=.10)&(counts.sum()>=100)
    retained=counts.loc[:,eligible]
    logc=np.log(retained+.5);clr=logc.sub(logc.mean(axis=1),axis=0)
    case=counts.index.str.startswith('RCT');rel=counts.div(counts.sum(axis=1),axis=0)
    rows=[]
    for taxon in counts:
        base={'taxon':taxon,'level':level,'prevalence':counts[taxon].gt(0).mean(),
              'total_count':int(counts[taxon].sum()),'relative_mean_dRCT':rel.loc[case,taxon].mean(),
              'relative_mean_Control':rel.loc[~case,taxon].mean(),'effect_scale':'natural-log CLR',
              'pvalue':np.nan,'status':'prevalence_or_count_filtered'}
        if eligible[taxon]:base.update(contrast(clr.loc[case,taxon],clr.loc[~case,taxon]))
        rows.append(base)
    result=bh_tiers(pd.DataFrame(rows)).sort_values('pvalue')
    save(result,f'M2_differential_taxa_{level}.tsv')
    if level=='genus':clr.to_parquet(OUT/'PRJNA1512149_genus_clr.parquet')
    return result,clr

def beta_test(distance,case,permutations=9999):
    d2=distance**2;n=len(d2);total=d2.sum()/(2*n)
    def calc(mask):
        groups=[np.flatnonzero(mask),np.flatnonzero(~mask)]
        within=sum(d2[np.ix_(g,g)].sum()/(2*len(g)) for g in groups)
        between=total-within
        pseudo=(between)/(within/(n-2))
        dis=[]
        for g in groups:
            sub=d2[np.ix_(g,g)]
            # Squared distance to centroid; negative values from non-Euclidean distances are clipped.
            dis.append(np.sqrt(np.maximum(0,sub.mean(axis=1)-sub.mean()/2)))
        f=stats.f_oneway(*dis).statistic
        return pseudo,between/total,f
    f,r2,disp=calc(case)
    rng=np.random.default_rng(SEED);exceed=0;disp_exceed=0
    for _ in range(permutations):
        fp,_,dp=calc(rng.permutation(case))
        exceed+=fp>=f;disp_exceed+=dp>=disp
    return {'pseudo_F':f,'R2':r2,'pvalue':(exceed+1)/(permutations+1),
            'dispersion_F':disp,'dispersion_pvalue':(disp_exceed+1)/(permutations+1),
            'permutations':permutations}

def diversity(counts,clr):
    counts=counts.drop(columns='Unclassified',errors='ignore')
    p=counts.div(counts.sum(axis=1),axis=0)
    alpha=pd.DataFrame({'sample_id':counts.index,'Shannon':-(p*np.log(p.where(p>0,1))).sum(axis=1).values,
                        'Simpson':(1-(p*p).sum(axis=1)).values,'Observed_genera':counts.gt(0).sum(axis=1).values})
    case=counts.index.str.startswith('RCT')
    alpha['group']=np.where(case,'dRCT','Control')
    save(alpha,'M2_16S_alpha_individual.tsv')
    rows=[]
    for name in ['Shannon','Simpson','Observed_genera']:
        rows.append({'analysis':'alpha','metric':name,**contrast(alpha.loc[case,name],alpha.loc[~case,name])})
    alpha_stats=bh_tiers(pd.DataFrame(rows))
    betas=[]
    for name,d in [('Aitchison',squareform(pdist(clr))),('Bray_Curtis',squareform(pdist(p,'braycurtis')))]:
        betas.append({'analysis':'PERMANOVA','metric':name,**beta_test(d,case)})
        np.save(OUT/(name+'_distance.npy'),d)
    beta_stats=bh_tiers(pd.DataFrame(betas))
    save(pd.concat([alpha_stats,beta_stats],ignore_index=True),'M2_16S_alpha_beta_summary.tsv')
    # PCA of CLR is an exact Euclidean ordination for Aitchison distance.
    u,s,v=np.linalg.svd(clr-clr.mean(axis=0),full_matrices=False)
    coords=pd.DataFrame({'sample_id':counts.index,'PC1':u[:,0]*s[0],'PC2':u[:,1]*s[1],
                         'group':np.where(case,'dRCT','Control')})
    save(coords,'M2_Aitchison_ordination.tsv')
    (OUT/'ordination_variance.json').write_text(json.dumps((s[:2]**2/(s*s).sum()).tolist()))
    return alpha,alpha_stats,beta_stats,coords

def flux_analysis():
    ex=pd.read_parquet(OUT/'MICOM_exchanges.parquet')
    ann=pd.read_parquet(OUT/'MICOM_annotations.parquet')
    growth=pd.read_parquet(OUT/'MICOM_growth.parquet')
    save(growth,'M2_MICOM_growth_rates.tsv')
    ex.to_parquet(TABLES/'M2_MICOM_individual_fluxes.parquet',index=False)
    # MICOM's exchange table retains signed flux; medium positive is community export.
    medium=ex.loc[ex.taxon=='medium'].copy()
    resolution=float(medium.tolerance.max())
    expected=set(pd.read_csv(TABLES/'M2_16S_sample_QC.tsv',sep='\t').sample_id)
    assert set(medium.sample_id)==expected, 'Every available 16S sample needs a successful individual solution'
    net=medium.pivot_table(index='sample_id',columns='metabolite',values='flux',aggfunc='sum',fill_value=0)
    # grow omits abs(flux)<=tolerance. Full annotations retain modeled zero exchanges.
    presence={}
    for sample in net.index:
        a=pd.read_parquet(OUT/'flux_samples'/sample/'annotations.parquet',columns=['metabolite'])
        presence[sample]=set(a.loc[a.metabolite.str.endswith('_m'),'metabolite'])
    universe=set(net.columns).union(*presence.values())
    net=net.reindex(columns=sorted(universe),fill_value=0.)
    case=net.index.str.startswith('RCT')
    names={}
    if 'metabolite' in ann and 'name' in ann:
        names=ann.drop_duplicates('metabolite').set_index('metabolite')['name'].to_dict()
    dictionary=pd.read_csv(OUT/'AGORA2_exchange_metabolite_dictionary.tsv',sep='\t')
    names.update(dict(zip(dictionary.id.str.replace('[e]','_m',regex=False),dictionary['name'])))
    rows=[]
    for met in net:
        x=net.loc[case,met].to_numpy();y=net.loc[~case,met].to_numpy()
        # Record raw net flux, while primary export test uses nonnegative host-available output.
        export_x=np.maximum(x,0);export_y=np.maximum(y,0)
        r={'metabolite':met,'metabolite_name':names.get(met,met),
           'n_models_with_exchange':sum(met in p for p in presence.values()),
           'n_active_net_flux':int(np.count_nonzero(x)+np.count_nonzero(y)),
           'net_mean_dRCT':x.mean(),'net_mean_Control':y.mean(),
           'net_effect':x.mean()-y.mean(),'units':'mmol/gDW/h','test_target':'positive community export',
           'solver_resolution':resolution,**contrast(export_x,export_y,resolution)}
        net_stats=contrast(x,y,resolution)
        r.update({f'net_{k}':net_stats[k] for k in ['pvalue','ci95_low','ci95_high','SE','status']})
        rows.append(r)
    result=bh_tiers(pd.DataFrame(rows)).sort_values('pvalue')
    good=result.net_pvalue.notna();result['net_FDR_q']=np.nan
    if good.any():result.loc[good,'net_FDR_q']=multipletests(result.loc[good,'net_pvalue'],method='fdr_bh')[1]
    result['net_tier']=np.select([result.net_FDR_q<.05,result.net_pvalue<.05],['Tier 1','Tier 2'],default='not_selected')
    save(result,'M2_MICOM_differential_fluxes.tsv')
    net.to_parquet(OUT/'MICOM_community_net_fluxes.parquet')
    save(net.reset_index(),'M2_MICOM_individual_net_fluxes.tsv')
    taxa=ex.loc[ex.taxon!='medium'].copy()
    taxa['metabolite']=taxa.metabolite.str.replace('[e]','_m',regex=False)
    if 'abundance' not in taxa:
        taxa=taxa.merge(growth[['sample_id','taxon','abundance']],on=['sample_id','taxon'],validate='many_to_one')
    taxa['weighted_net_flux']=taxa.flux*taxa.abundance
    taxa['weighted_export_flux']=np.maximum(taxa.flux,0)*taxa.abundance
    taxa['weighted_import_flux']=np.maximum(-taxa.flux,0)*taxa.abundance
    taxa['group']=np.where(taxa.sample_id.str.startswith('RCT'),'dRCT','Control')
    contribution=taxa.groupby(['taxon','metabolite','group'])[['weighted_net_flux','weighted_export_flux','weighted_import_flux']].sum().reset_index()
    for col in ['weighted_net_flux','weighted_export_flux','weighted_import_flux']:
        contribution[col]=contribution[col]/contribution.group.map({'dRCT':int(case.sum()),'Control':int((~case).sum())})
    contribution['metabolite_name']=contribution.metabolite.map(names)
    save(contribution,'M2_taxon_metabolite_contributions.tsv')
    return result,contribution,net

# Matches refer to exact VMH exchange identities, not broad pathway similarity.
PLASMA_MAP={'indole':'indole_m','indoleacetic acid':'ind3ac_m','indolelactic acid':'indlac_m',
            'indole-3-acetaldehyde':None,'indole-3-carboxaldehyde':None,'indoleacrylic acid':None,
            '3-methylindole':'skatole_m','Vitamin E':None}
FOCUS={'but_m':'Butyrate','ppa_m':'Propionate','ac_m':'Acetate','trp_L_m':'L-Tryptophan',
       'indole_m':'Indole','ind3ac_m':'Indole-3-acetate','indlac_m':'Indolelactate',
       'ind3ppa_m':'Indole-3-propionate','h2s_m':'Hydrogen sulfide','spmd_m':'Spermidine',
       'ptrc_m':'Putrescine','HC02191_m':'Lithocholate','C02528_m':'Chenodeoxycholate',
       'leu_L_m':'L-Leucine','ile_L_m':'L-Isoleucine','val_L_m':'L-Valine',
       'ribflv_m':'Riboflavin','thm_m':'Thiamine','fol_m':'Folate','lac_L_m':'L-Lactate',
       'lac_D_m':'D-Lactate','glc_D_m':'D-Glucose','glc_m':'Glucose'}
FOCUS.update({'skatole_m':'3-Methylindole','cholate_m':'Cholate','tchola_m':'Taurocholate',
              'crn_m':'L-Carnitine','q8_m':'Ubiquinone-8','pnto_R_m':'Pantothenate',
              'nac_m':'Nicotinate','pydx_m':'Pyridoxal','btn_m':'Biotin'})
FOCUS.update({'lys_L_m':'L-Lysine','cys_L_m':'L-Cysteine','met_L_m':'L-Methionine',
              'arg_L_m':'L-Arginine','gln_L_m':'L-Glutamine','gly_m':'Glycine',
              'chol_m':'Choline','etha_m':'Ethanolamine','glyb_m':'Glycine betaine',
              'Lkynr_m':'L-Kynurenine'})
FOCUS.update({'orn_m':'Ornithine','cgly_m':'L-Cysteinylglycine',
              'pydam_m':'Pyridoxamine','ttdca_m':'Myristate (C14:0)'})

def net_pattern(f):
    if f.net_status!='tested':return 'constant_or_below_solver_resolution'
    if f.net_mean_dRCT<0 and f.net_mean_Control<0:
        return 'greater_net_uptake' if f.net_effect<0 else 'lower_net_uptake'
    if f.net_mean_dRCT>=0 and f.net_mean_Control>=0:
        return 'greater_net_export' if f.net_effect>0 else 'lower_net_export'
    return 'export_to_uptake' if f.net_mean_dRCT<0 else 'uptake_to_export'

def host_alignment(hubs):
    """Join single-cell localization metrics with bulk differential expression results."""
    m4=pd.read_csv(TABLES/'M4_target_pathway_subcluster_scores.tsv',sep='\t')
    genes={'AHR':'indole_AHR','NFE2L2':'redox_defense','GPX4':'redox_defense',
           'SLC7A11':'redox_defense','FTH1':'redox_defense','FTL':'redox_defense',
           'SLC3A2':'redox_defense','FFAR2':'SCFA_receptor','FFAR3':'SCFA_receptor',
           'HCAR2':'SCFA_receptor','IL10':'immune_repair','ANGPTL4':'lipid_response',
           'FOS':'response_program','CDKN1A':'senescence_program','APOE':'lipid_response'}
    keep=m4.record_type.eq('localization') & (m4.feature.isin(genes) | m4.feature.str.startswith('HDAC'))
    out=m4.loc[keep].copy()
    out['axis']=out.feature.map(genes).fillna('SCFA_HDAC')
    out['interpretation']='expression localization; no metabolite perturbation or causal validation'
    host=hubs[['Symbol','gse','log2FoldChange','pvalue','padj','Tier','external_opposite_nominal']].rename(
        columns={'Symbol':'feature',**{c:'M3_'+c for c in ['gse','log2FoldChange','pvalue','padj','Tier','external_opposite_nominal']}})
    out=out.merge(host,on='feature',how='left')
    save(out,'M2_M3_M4_host_axis_alignment.tsv')
    return out

def align(tax,flux,contribution):
    plasma=pd.read_csv(TABLES/'M0_plasma_metabolites_reported.tsv',sep='\t')
    hubs=pd.read_csv(TABLES/'M3_dRCT_GREG_hubs.tsv',sep='\t')
    host_alignment(hubs)
    rows=[];fx=flux.set_index('metabolite')
    for p in plasma.to_dict('records'):
        met=PLASMA_MAP.get(p['metabolite'])
        row={'plasma_metabolite':p['metabolite'],'model_metabolite':met,
             'plasma_FC':p['reported_FC_dRCT_vs_control'],'plasma_pvalue':p['reported_pvalue'],
             'plasma_FDR_q':p['reported_FDR_q'],'plasma_source':'author-reported PMC13574957',
             'alignment_status':'not_represented_as_exact_model_exchange' if met is None else 'exchange_not_in_successful_models',
             'tendon_evidence':'no matched individual tendon concentration',
             'host_context':'FTH1/FTL/SLC3A2: exploratory tendon expression; not a direct receptor link'}
        if met in fx.index:
            f=fx.loc[met]
            row.update(flux_effect=f.effect_dRCT_minus_Control,flux_pvalue=f.pvalue,flux_FDR_q=f.FDR_q,
                       flux_tier=f.tier,alignment_status=('constant_or_below_solver_resolution' if f.status!='tested'
                           else 'same_direction' if (p['reported_FC_dRCT_vs_control']-1)*f.effect_dRCT_minus_Control>0 else 'opposite_or_zero'))
            row.update(net_effect=f.net_effect,net_ci95_low=f.net_ci95_low,net_ci95_high=f.net_ci95_high,
                       net_pvalue=f.net_pvalue,net_FDR_q=f.net_FDR_q,net_tier=f.net_tier,
                       net_mean_dRCT=f.net_mean_dRCT,net_mean_Control=f.net_mean_Control,
                       net_exchange_pattern=net_pattern(f),
                       net_direction_vs_plasma_FC=('constant_or_below_solver_resolution' if f.net_status!='tested'
                           else 'same_direction' if (p['reported_FC_dRCT_vs_control']-1)*f.net_effect>0 else 'opposite_or_zero'),
                       n_models_with_exchange=f.n_models_with_exchange,n_active_net_flux=f.n_active_net_flux)
        rows.append(row)
    for met,name in FOCUS.items():
        row={'plasma_metabolite':name,'model_metabolite':met,'plasma_source':'not quantified in available plasma summary',
             'alignment_status':'no_exact_plasma_measurement','tendon_evidence':'not_directly_tested'}
        if met in fx.index:
            f=fx.loc[met];row.update(flux_effect=f.effect_dRCT_minus_Control,flux_pvalue=f.pvalue,
                                   flux_FDR_q=f.FDR_q,flux_tier=f.tier,
                                   net_mean_dRCT=f.net_mean_dRCT,net_mean_Control=f.net_mean_Control)
            row.update(net_effect=f.net_effect,net_ci95_low=f.net_ci95_low,net_ci95_high=f.net_ci95_high,
                       net_pvalue=f.net_pvalue,net_FDR_q=f.net_FDR_q,net_tier=f.net_tier,
                       net_exchange_pattern=net_pattern(f),
                       n_models_with_exchange=f.n_models_with_exchange,n_active_net_flux=f.n_active_net_flux)
        else:row['alignment_status']='exchange_not_in_successful_models'
        if met=='but_m':row['host_context']='IL10/FOS/ANGPTL4 gutMGene associations; tendon rescue not established'
        if met in ['lac_L_m','lac_D_m']:row['tendon_evidence']='PMC13522621: lactate accumulation in glycolytic subtype; hamstring controls'
        if met in ['ribflv_m','thm_m']:row['tendon_evidence']='PMC13522621: vitamin accumulation in MPC-I subtype, not universal depletion'
        rows.append(row)
    alignment=save(pd.DataFrame(rows),'M2_cross_omics_flux_alignment.tsv')
    # Descriptive contributions are mechanistically linked to the same abundance input, not independent tests.
    candidates=[]
    exports=pd.read_parquet(TABLES/'M2_MICOM_individual_fluxes.parquet',
                            columns=['sample_id','taxon','metabolite','flux','tolerance'])
    exports=exports[exports.flux>exports.tolerance].copy()
    exports['metabolite']=exports.metabolite.str.replace('[e]','_m',regex=False)
    decreased=tax.loc[(tax.tier.isin(['Tier 1','Tier 2']))&(tax.effect_dRCT_minus_Control<0)]
    for t in decreased.itertuples():
        c=contribution.loc[(contribution.taxon==t.taxon)&(contribution.group=='Control')]
        c=c.loc[c.weighted_export_flux>1e-6].sort_values('weighted_export_flux',ascending=False)
        protective=c[c.metabolite.isin(['but_m','indole_m','ind3ac_m','indlac_m','ind3ppa_m'])]
        depleted_flux=set(flux.loc[(flux.effect_dRCT_minus_Control<0)&flux.tier.isin(['Tier 1','Tier 2']),'metabolite'])
        decreased_net=set(flux.loc[(flux.net_effect<0)&flux.net_tier.isin(['Tier 1','Tier 2']),'metabolite'])
        plasma_concordant=set(alignment.loc[alignment.alignment_status=='same_direction','model_metabolite'])
        producer=exports.loc[(exports.taxon==t.taxon)&exports.metabolite.isin(protective.metabolite),'sample_id']
        candidates.append({'genus':t.taxon,'taxon_effect_CLR':t.effect_dRCT_minus_Control,
            'taxon_pvalue':t.pvalue,'taxon_FDR_q':t.FDR_q,'taxon_tier':t.tier,
            'predicted_candidate_exports':';'.join(protective.metabolite),
            'candidate_export_sum_control':protective.weighted_export_flux.sum(),
            'community_depletion_support':';'.join(sorted(set(protective.metabolite)&depleted_flux)),
            'community_net_decrease_support':';'.join(sorted(set(protective.metabolite)&decreased_net)),
            'plasma_same_direction_support':';'.join(sorted(set(protective.metabolite)&plasma_concordant)),
            'candidate_exporting_samples_Control':producer[producer.str.startswith('Control')].nunique(),
            'candidate_exporting_samples_dRCT':producer[producer.str.startswith('RCT')].nunique(),
            'status':'M5_exploratory_candidate' if len(protective) else 'depleted_without_selected_export_support',
            'causal_or_therapeutic_confirmation':False})
    candidate=pd.DataFrame(candidates,columns=['genus','taxon_effect_CLR','taxon_pvalue','taxon_FDR_q',
        'taxon_tier','predicted_candidate_exports','candidate_export_sum_control','community_depletion_support',
        'community_net_decrease_support','plasma_same_direction_support',
        'candidate_exporting_samples_Control','candidate_exporting_samples_dRCT',
        'status','causal_or_therapeutic_confirmation'])
    species=pd.read_csv(TABLES/'M2_differential_taxa_species_approx.tsv',sep='\t')
    if len(candidate):
        candidate['representative_species_approx']=candidate.genus.map(lambda genus: ';'.join(
            species.loc[species.taxon.str.startswith(genus+' ') &
                        (species.effect_dRCT_minus_Control<0) &
                        species.tier.isin(['Tier 1','Tier 2']),'taxon'].head(5)))
    if len(candidate):candidate=candidate.sort_values(['candidate_export_sum_control','taxon_pvalue'],ascending=[False,True])
    save(candidate,'M2_M5_candidate_genera.tsv')
    return alignment,candidate

def figure(qc, tax, alpha, beta, coords, flux, alignment):
    import sys
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Ellipse
    from matplotlib.colors import to_rgba

    sys.path.insert(0, str(ROOT / 'src/00_setup'))
    from msystems_palette import (
        apply_msystems_style, panel_title, SLATE_BLUE, DUSTY_CORAL,
        SAGE_TEAL, NEUTRAL_SLATE, CHARCOAL,
    )

    apply_msystems_style(10.0)
    fig = plt.figure(figsize=(11.2, 10.6))
    grid = fig.add_gridspec(3, 2, left=.065, right=.985, top=.957, bottom=.09,
                            wspace=.18, hspace=.46, height_ratios=[1, 1.09, 1])
    groups = {'Control': SLATE_BLUE, 'dRCT': DUSTY_CORAL}
    significance = {'Tier 1': DUSTY_CORAL, 'Tier 2': SLATE_BLUE, 'not_selected': NEUTRAL_SLATE}
    rng = np.random.default_rng(SEED)

    def panel(cell, letter, title, margin=.09):
        box = fig.add_subplot(cell)
        box.set_axis_off()
        panel_title(box, letter, title)
        return box.inset_axes([margin,.025,.985-margin,.95])

    def forest(ax, names, effects, low, high, tiers):
        for j, (effect, lo, hi, tier) in enumerate(zip(effects, low, high, tiers)):
            if j % 2 == 0:
                ax.axhspan(j-.5,j+.5, color='#F6F8FA', lw=0)
            color = significance[tier]
            ax.hlines(j, lo, hi, color=color, lw=1.65)
            ax.plot([lo,hi],[j,j], '|', color=color, ms=5)
            ax.plot(effect,j,'o', color=color, ms=5.5)
        ax.axvline(0,color=NEUTRAL_SLATE,ls='--',lw=.8)
        ax.set_yticks(np.arange(len(names)), names)
        ax.set_ylim(-.5,len(names)-.5)
        ax.tick_params(axis='y',length=0)
        ax.spines['left'].set_visible(False)

    ax = panel(grid[0,0], 'A', 'Sequencing yield')
    stages = ['raw_pairs','quality_pass_pairs','nonchimeric_pairs','genus_assigned_pairs']
    for idx,(group,color) in enumerate(groups.items()):
        values = qc.loc[qc.group.eq(group),stages] / 1000
        x = np.arange(len(stages)) + (idx-.5)*.15
        ax.fill_between(x, values.quantile(.25), values.quantile(.75), color=color, alpha=.16, lw=0)
        for j,col in enumerate(stages):
            ax.scatter(x[j]+rng.uniform(-.045,.045,len(values)), values[col], s=7,
                       color=color,alpha=.30,linewidths=0)
        ax.plot(x,values.median(),'-o',lw=1.8,ms=4.5,color=color,label=group)
    ax.set_xticks(range(4),['Raw','QC','Nonchimeric','Genus'])
    ax.set_ylabel('Read pairs (thousands)')
    ax.legend(loc='upper right',ncol=2,handlelength=1.5,columnspacing=1)
    ax.text(.03,.035,'Median and interquartile range',transform=ax.transAxes,ha='left',fontsize=8)

    ax = panel(grid[0,1], 'B', 'CLR PCA')
    variance = json.loads((OUT/'ordination_variance.json').read_text())
    for group,color in groups.items():
        points = coords.loc[coords.group.eq(group),['PC1','PC2']].to_numpy()
        center = points.mean(axis=0)
        # Bivariate normal 95% data contour in the archived PCA plane.
        eig, vectors = np.linalg.eigh(np.cov(points.T))
        diameters = 2*np.sqrt(stats.chi2.ppf(.95,2)*eig)
        angle = np.degrees(np.arctan2(*vectors[:,1][::-1]))
        ax.add_patch(Ellipse(center,*diameters[::-1],angle=angle,facecolor=to_rgba(color,.10),
                             edgecolor=color,lw=1.2,ls='--'))
        ax.scatter(*points.T,s=17,color=color,alpha=.74,linewidths=0)
        ax.scatter(*center,marker='D',s=52,color=color,edgecolors='white',lw=1,zorder=4)
    ax.margins(x=.05,y=.15)
    b = beta.loc[beta.metric.eq('Aitchison')].iloc[0]
    ax.text(.98,.98,f'PERMANOVA R² = {b.R2:.3f}, P = {b.pvalue:.3g}',transform=ax.transAxes,
            ha='right',va='top',fontsize=8.6,bbox=dict(fc='white',ec='none',pad=2))
    ax.set(xlabel=f'CLR PC1 ({variance[0]:.1%})', ylabel=f'CLR PC2 ({variance[1]:.1%})')

    ax = panel(grid[1,0], 'C', 'Genus contrasts', .30)
    selected = ['Gemmiger','Faecalibacterium','Eubacterium','Bifidobacterium','Roseburia','Segatella',
                'Megamonas','Klebsiella','Desulfovibrio','Alistipes']
    selected += tax.loc[tax.tier.eq('Tier 1'),'taxon'].tolist()
    candidate = pd.read_csv(TABLES/'M2_M5_candidate_genera.tsv', sep='\t')
    selected += candidate.loc[candidate.status.eq('M5_exploratory_candidate'),'genus'].tolist()
    d = tax.loc[tax.taxon.isin(selected) & tax.pvalue.notna()].sort_values('effect_dRCT_minus_Control')
    forest(ax,d.taxon,d.effect_dRCT_minus_Control,d.ci95_low,d.ci95_high,d.tier)
    plt.setp(ax.get_yticklabels(),style='italic')
    ax.set_xlabel('Mean CLR difference (dRCT − control, 95% CI)')

    ax = panel(grid[1,1], 'D', 'Shannon diversity')
    for i,(group,color) in enumerate(groups.items()):
        vals = alpha.loc[alpha.group.eq(group),'Shannon'].to_numpy()
        body = ax.violinplot(vals,positions=[i],widths=.65,showextrema=False,side='low')['bodies'][0]
        body.set(facecolor=color,edgecolor=color,alpha=.40)
        ax.scatter(i+rng.uniform(.04,.22,len(vals)), vals, s=15, color=color,alpha=.69,linewidths=0)
        mean = vals.mean()
        ci = stats.t.ppf(.975,len(vals)-1)*stats.sem(vals)
        ax.errorbar(i, mean, yerr=ci, fmt='_', color=CHARCOAL,ms=13,mew=1.7,capsize=3,lw=1.5,zorder=4)
    ax.set(xticks=[0,1],xticklabels=list(groups), xlim=(-.50,1.45), ylabel='Shannon index (genus)')
    ax.margins(y=.10)
    ax.text(.5,.985,'Crossbar: mean and 95% CI',transform=ax.transAxes,ha='center',va='top',fontsize=8)

    ax = panel(grid[2,0], 'E', 'Predicted net exchange', .30)
    display = ['but_m','ppa_m','ac_m','trp_L_m','indole_m','ind3ac_m','indlac_m','h2s_m']
    d = flux.loc[flux.metabolite.isin(display)&flux.net_pvalue.notna()].sort_values('net_effect')
    scale = d[['net_mean_Control','net_mean_dRCT']].abs().max(axis=1).clip(lower=1e-9)
    forest(ax,d.metabolite.map(FOCUS),d.net_effect/scale,d.net_ci95_low/scale,d.net_ci95_high/scale,d.net_tier)
    ax.set_xlabel('Standardized difference (Δ / max |group mean|)')

    ax = panel(grid[2,1], 'F', 'Published plasma effects', .34)
    plasma = alignment.loc[alignment.plasma_FC.notna()].copy()
    plasma['effect'] = np.log2(plasma.plasma_FC)
    plasma = plasma.sort_values('effect',key=lambda v:v.abs(),ascending=False,kind='stable')
    for j,row in enumerate(plasma.itertuples()):
        color = SLATE_BLUE if row.plasma_metabolite.lower() in {'vitamin e','xanthurenic acid'} else SAGE_TEAL
        ax.hlines(j,row.effect,0,color=color,lw=1.7)
        ax.plot(row.effect,j,'o',color=color,ms=6)
    ax.set_yticks(range(len(plasma)),[s[0].upper()+s[1:] for s in plasma.plasma_metabolite],fontsize=8.3)
    ax.set_ylim(len(plasma)-.5,-.6)
    ax.set_xlim(right=.012)
    ax.axvline(0,color=NEUTRAL_SLATE,lw=.75)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0)
    ax.set_xlabel('Plasma log$_2$ fold change (dRCT / control)')

    def dot(color, label):
        return Line2D([],[],marker='o',ls='',ms=5.5,color=color,label=label)

    fig.legend(handles=[dot(DUSTY_CORAL,'FDR < 0.05'),dot(SLATE_BLUE,'Nominal (P < 0.05)'),dot(NEUTRAL_SLATE,'Nonsignificant')],
               loc='lower center',bbox_to_anchor=(.28,.012),ncol=3,title='Genus and flux contrasts (C, E)',fontsize=8.4,
               title_fontsize=8.4,handlelength=.8,columnspacing=1)
    fig.legend(handles=[dot(SAGE_TEAL,'Indole derivatives'),dot(SLATE_BLUE,'Other metabolites')],
               loc='lower center',bbox_to_anchor=(.77,.012),ncol=2,title='Plasma metabolites (F)',fontsize=8.4,
               title_fontsize=8.4,handlelength=.8,columnspacing=1)
    for ext in ['pdf','png']:
        fig.savefig(ROOT/f'results/figures/Fig2_Clinical_16S_MICOM_Flux.{ext}',dpi=300.05)
    plt.close(fig)


def figure_from_tables():
    filenames = ['M2_16S_sample_QC', 'M2_differential_taxa_genus', 'M2_16S_alpha_individual',
                 'M2_16S_alpha_beta_summary', 'M2_Aitchison_ordination', 'M2_MICOM_differential_fluxes',
                 'M2_cross_omics_flux_alignment']
    figure(*(pd.read_csv(TABLES/f'{name}.tsv',sep='\t') for name in filenames))


def report(qc,tax,species,alpha,beta,flux,candidate,alignment):
    coverage=pd.read_csv(TABLES/'M2_MICOM_model_coverage.tsv',sep='\t')
    q=qc.set_index('sample_id')
    coverage['group']=coverage.sample_id.map(q.group)
    for denominator in ['raw_pairs','nonchimeric_pairs']:
        coverage['modeled_fraction_of_'+denominator]=coverage.modeled_fraction_of_classified*coverage.sample_id.map(q.genus_assigned_pairs/q[denominator])
    save(coverage,'M2_MICOM_model_coverage.tsv')
    focus=flux[flux.metabolite.isin(FOCUS)].copy()
    focus['pathway_label']=focus.metabolite.map(FOCUS)
    save(focus,'M2_MICOM_focus_fluxes.tsv')

def validate(qc,tax,flux):
    from PIL import Image
    import shutil
    status=pd.read_csv(TABLES/'M2_sample_status.tsv',sep='\t')
    assert len(status)==121 and status.sample_id.nunique()==121
    assert set(qc.sample_id)==set(status.loc[status.status=='complete','sample_id'])
    assert qc.sample_id.nunique()==len(qc) and qc.group.value_counts().min()>1
    assert set(qc.group)=={'dRCT','Control'}
    net=pd.read_parquet(OUT/'MICOM_community_net_fluxes.parquet')
    assert set(net.index)==set(qc.sample_id) and np.isfinite(net.to_numpy()).all()
    assert flux.n_models_with_exchange.between(1,len(qc)).all()
    assert flux.n_active_net_flux.between(0,flux.n_models_with_exchange).all()
    assert (qc.raw_pairs>=qc.quality_pass_pairs).all()
    for df in [tax,flux]:
        tested=df.dropna(subset=['pvalue']);assert tested.pvalue.between(0,1).all()
        assert tested.FDR_q.between(0,1).all()
        assert np.isfinite(tested[['effect_dRCT_minus_Control','ci95_low','ci95_high']].to_numpy()).all()
        assert ((df.tier=='Tier 1')==(df.FDR_q<.05)).all()
    tested_net=flux.dropna(subset=['net_pvalue'])
    assert tested_net.net_pvalue.between(0,1).all() and tested_net.net_FDR_q.between(0,1).all()
    assert np.isfinite(tested_net[['net_effect','net_ci95_low','net_ci95_high']].to_numpy()).all()
    for name in ['M2_sample_status.tsv','M2_16S_sample_QC.tsv','M2_16S_genus_counts.tsv',
                 'M2_16S_species_approx_counts.tsv','M2_differential_taxa_genus.tsv',
                 'M2_differential_taxa_species_approx.tsv','M2_MICOM_growth_rates.tsv','M2_MICOM_differential_fluxes.tsv',
                 'M2_cross_omics_flux_alignment.tsv','M2_M3_M4_host_axis_alignment.tsv','M2_M5_candidate_genera.tsv']:
        assert (TABLES/name).stat().st_size>0
    im=Image.open(ROOT/'results/figures/Fig2_Clinical_16S_MICOM_Flux.png')
    assert abs(im.info['dpi'][0]-300)<1
    im.load()
    pdf=(ROOT/'results/figures/Fig2_Clinical_16S_MICOM_Flux.pdf').read_bytes()
    assert pdf.startswith(b'%PDF') and b'%%EOF' in pdf[-100:]
    versions={n:importlib.metadata.version(n) for n in ['numpy','scipy','pandas','statsmodels','micom','cobra','matplotlib','biopython','pyarrow','optlang','osqp','highspy']}
    record={'status':'PASS','samples':len(qc),'excluded_samples':status.loc[status.status!='complete',['sample_id','status','reason']].to_dict('records'),
            'flux_samples':pd.read_parquet(OUT/'MICOM_community_net_fluxes.parquet').shape[0],
            'groups':qc.group.value_counts().to_dict(),'taxa_tiers':tax.tier.value_counts().to_dict(),
            'export_tiers':flux.tier.value_counts().to_dict(),'net_tiers':flux.net_tier.value_counts().to_dict(),
            'seed':SEED,'versions':versions,'png_size':im.size}
    print(json.dumps(record),flush=True)

def main():
    qc=pd.read_csv(TABLES/'M2_16S_sample_QC.tsv',sep='\t')
    status=pd.read_csv(TABLES/'M2_sample_status.tsv',sep='\t')
    assert len(status)==121 and not status.status.eq('pending').any(), 'Finish attempts for the full cohort before inference'
    assert not status.status.eq('processing_failed').any(), 'Resolve processing failures before cohort inference'
    assert set(qc.sample_id)==set(status.loc[status.status=='complete','sample_id'])
    counts=pd.read_parquet(OUT/'PRJNA1512149_genus_counts.parquet')
    species_counts=pd.read_parquet(OUT/'PRJNA1512149_species_approx_counts.parquet')
    save(counts.reset_index(),'M2_16S_genus_counts.tsv')
    save(species_counts.reset_index(),'M2_16S_species_approx_counts.tsv')
    tax,clr=differential_taxa(counts,'genus')
    sp,_=differential_taxa(species_counts,'species_approx')
    alpha,ast,beta,coords=diversity(counts,clr)
    flux,contribution,net=flux_analysis()
    alignment,candidate=align(tax,flux,contribution)
    figure(qc,tax,alpha,beta,coords,flux,alignment)
    report(qc,tax,sp,alpha,beta,flux,candidate,alignment)
    validate(qc,tax,flux)

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--figures-only', action='store_true', help='Render Figure 2 from archived results.')
    if parser.parse_args().figures_only:
        figure_from_tables()
    else:
        main()
