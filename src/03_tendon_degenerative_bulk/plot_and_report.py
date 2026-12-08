"""Render Figure 3 comparing paired tendon and subacromial bursa differential expression and external cohort concordance."""
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch
from matplotlib.colors import TwoSlopeNorm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'src/00_setup'))
from init_env_and_probe import SEED
from msystems_palette import (
    apply_msystems_style, panel_title, SLATE_BLUE, DUSTY_CORAL, SAGE_TEAL,
    MORANDI_DIV, CHARCOAL, NEUTRAL_SLATE,
)

T = ROOT/'results/tables'
F = ROOT/'results/figures'


def volcano(ax, data, candidates, letter, title, names):
    d = data.dropna(subset=['pvalue','log2FoldChange'])
    nominal = d.pvalue.lt(.05) & d.log2FoldChange.abs().gt(.5)
    concordant = d.Tier.eq('Tier 2')
    for which, color, size, alpha in [(~nominal,'#CDD3D7',4,.46),(nominal & ~concordant,'#818C93',7,.74),
                                      (concordant,SAGE_TEAL,9,.88)]:
        ax.scatter(d.log2FoldChange[which],-np.log10(d.pvalue[which]),s=size,color=color,alpha=alpha,
                   linewidths=0,rasterized=True)
    ax.axhline(-np.log10(.05),ls='--',lw=.7,color=NEUTRAL_SLATE)
    for cut in [-.5,.5]:
        ax.axvline(cut,ls=':',lw=.7,color=NEUTRAL_SLATE)
    ax.set(xlim=(-4.95,4.3),ylim=(-.1,5.8),xlabel='log$_2$ fold change (D / T)',ylabel='−log$_{10}$(raw P)')
    panel_title(ax,letter,title)
    ax.text(.985,.975,f'FDR < 0.05: {d.padj.lt(.05).sum()} genes · Concordant nominal: {concordant.sum()}',
            transform=ax.transAxes,ha='right',va='top',fontsize=8.6,bbox=dict(fc='white',ec='none',pad=2))
    selected = candidates.loc[candidates.Symbol.isin(names)]
    for sign in [-1,1]:
        side = selected.loc[np.sign(selected.log2FoldChange).eq(sign)].sort_values('pvalue')
        for i,r in enumerate(side.itertuples()):
            xy = (r.log2FoldChange,-np.log10(r.pvalue))
            anchor = (sign*(2.50 + (.65 if sign < 0 else 0)), 3.8-i*.49)
            ax.scatter(*xy,s=17,facecolor=SAGE_TEAL,edgecolor=CHARCOAL,lw=.6,zorder=3)
            ax.annotate(r.Symbol,xy,xytext=anchor,ha='right' if sign < 0 else 'left',va='center',
                        fontsize=8.7,fontstyle='italic',zorder=4,
                        bbox=dict(facecolor='white',edgecolor='none',pad=.35,alpha=.9),
                        arrowprops=dict(arrowstyle='-',lw=.65,color='#5C6B70',shrinkA=1,shrinkB=2))


def main(figures_only=False):
    apply_msystems_style(10.0)
    hubs = pd.read_csv(T/'M3_dRCT_GREG_hubs.tsv',sep='\t')
    cohorts = {'GSE180836':'Tendon','GSE180857':'Bursa'}
    data = {g:pd.read_csv(T/f'M3_{g}_full_funnel.tsv',sep='\t') for g in cohorts}
    tendon = hubs[hubs.gse.eq('GSE180836')].sort_values('log2FoldChange')
    fig = plt.figure(figsize=(11.6, 11.4))
    grid = fig.add_gridspec(3,2,left=.092,right=.962,bottom=.108,top=.953,
                            height_ratios=[1,1,1.22],hspace=.50,wspace=.30)

    ax = fig.add_subplot(grid[0,0])
    rng = np.random.default_rng(SEED)
    labels = []
    for i,(g,tissue) in enumerate(cohorts.items()):
        meta = pd.read_csv(T/f'M3_{g}_sample_QC.tsv',sep='\t')
        sizes = []
        for j,(group,color) in enumerate([('Traumatic',SLATE_BLUE),('Degenerative',DUSTY_CORAL)]):
            age = meta.loc[meta.condition.eq(group),'age'].to_numpy()
            x = i*2.6+j
            body = ax.violinplot(age,positions=[x],widths=.82,side='low',showextrema=False)['bodies'][0]
            body.set(facecolor=color,edgecolor=color,alpha=.42)
            ax.scatter(x+rng.uniform(.035,.25,len(age)),age,s=20,color=color,edgecolors='white',lw=.3)
            ax.plot(x,age.mean(),marker='_',ms=13,mew=1.7,color=CHARCOAL)
            sizes.append(len(age))
        labels.append(f'{tissue}\n{sizes[0]} T / {sizes[1]} D')
    ax.set(xticks=[.5,3.1],xticklabels=labels,ylabel='Age (years)',xlim=(-.55,4.05))
    ax.margins(y=.21)
    panel_title(ax,'A','Age at sampling')
    ax.legend(handles=[Line2D([],[],linestyle='',marker='o',color=c,ms=5,label=s)
                       for c,s in [(SLATE_BLUE,'Traumatic (T)'),(DUSTY_CORAL,'Degenerative (D)')]],
              loc='lower center',ncol=2,handlelength=1,columnspacing=1.1)

    volcano(fig.add_subplot(grid[0,1]),data['GSE180836'],tendon,'B','Tendon',
            ['IL10','ANGPTL4','PTGS2','CDKN1A','FOS','ADRA2B'])
    bursa = hubs[hubs.gse.eq('GSE180857')]
    volcano(fig.add_subplot(grid[1,0]),data['GSE180857'],bursa,'C','Bursa',
            ['APOE',*bursa.loc[bursa.human_metabolite_gene_evidence,'Symbol']])

    ax = fig.add_subplot(grid[1,1])
    stages = ['Nominal P < 0.05 and |log$_2$FC| > 0.5','External sign concordant (any P)',
              'Human gutMGene or prespecified pathway']
    for j,stage in enumerate(stages):
        ax.text(0,j-.29,stage,va='bottom',fontsize=8.8)
    largest = 0
    for i,((g,tissue),color) in enumerate(zip(cohorts.items(),[SLATE_BLUE,DUSTY_CORAL])):
        d = data[g]
        counts = [(d.pvalue.lt(.05)&d.log2FoldChange.abs().gt(.5)).sum(), d.Tier.eq('Tier 2').sum(), hubs.gse.eq(g).sum()]
        largest = max(largest,max(counts))
        pos = np.arange(3)+(i-.5)*.25
        ax.barh(pos,counts,height=.21,color=color,label=tissue)
        for y,n in zip(pos,counts):
            ax.annotate(f'{n:,}',(n,y),xytext=(4,0),textcoords='offset points',va='center',fontsize=8.8)
    counts = [hubs.loc[hubs.gse.eq(g),'human_metabolite_gene_evidence'].sum() for g in cohorts]
    ax.text(largest*.18, 2.03, f'Metabolite–gene records: {counts[0]} tendon, {counts[1]} bursa', fontsize=8.1)
    ax.set(ylim=(2.43,-.61),yticks=[],xlim=(0,largest*1.12),xlabel='Genes')
    ax.spines['left'].set_visible(False)
    ax.legend(loc='lower right',handlelength=1.25,fontsize=8.4)
    panel_title(ax,'D','Candidate filtering')

    bottom = grid[2,:].subgridspec(1,2,width_ratios=[.62,.38],wspace=.055)
    forest = fig.add_subplot(bottom[0])
    heat = fig.add_subplot(bottom[1],sharey=forest)
    yy = np.arange(len(tendon))
    for y,r in enumerate(tendon.itertuples()):
        forest.axhline(y,color='#E7EBED',lw=.65,zorder=0)
        fig.add_artist(ConnectionPatch((1,y),(0,y),coordsA=forest.get_yaxis_transform(),
                                       coordsB=heat.get_yaxis_transform(),color='#E7EBED',lw=.65))
        color = SAGE_TEAL if r.human_metabolite_gene_evidence else NEUTRAL_SLATE
        forest.hlines(y,r.ci95_low,r.ci95_high,color=color,lw=1.65)
        forest.plot([r.ci95_low,r.ci95_high],[y,y], '|',color=color,ms=5)
        forest.plot(r.log2FoldChange,y,'o',color=color,ms=5.6)
    forest.axvline(0,color='#78848A',lw=.85,ls='--')
    forest.set_yticks(yy,tendon.Symbol, fontstyle='italic')
    forest.tick_params(axis='y',length=0)
    forest.spines['left'].set_visible(False)
    forest.set_xlabel('Age- & sex-adjusted log$_2$FC (D / T, 95% CI)')
    panel_title(forest,'E','Tendon candidate effects')
    forest.legend(handles=[Line2D([],[],linestyle='',marker='o',color=SAGE_TEAL,ms=5,
                                 label='Human gutMGene metabolite–gene record')],loc='upper center',
                  bbox_to_anchor=(.5,-.17),handlelength=.9,fontsize=8.6)

    external = ['GSE26051_shoulder_15_pairs','GSE298211_shoulder']
    values = tendon[[s+'_log2_effect' for s in external]].to_numpy()
    image = heat.pcolormesh(np.arange(3)-.5,np.arange(len(yy)+1)-.5,values,cmap=MORANDI_DIV,
                            norm=TwoSlopeNorm(0,-2,2),edgecolors='white',linewidth=.8)
    for j,s in enumerate(external):
        for y in np.flatnonzero(tendon[s+'_pvalue'].lt(.05)):
            heat.text(j,y,'*',ha='center',va='center',fontsize=13,weight='bold',
                      color='white' if abs(values[y,j])>1.15 else CHARCOAL)
    heat.tick_params(axis='y',labelleft=False,length=0)
    heat.spines[:].set_visible(False)
    heat.set(ylim=(len(yy)-.5,-.5),xticks=[0,1],xticklabels=['GSE26051\n15 pairs','GSE298211\n3 vs 3'])
    heat.tick_params(axis='x',length=0)
    panel_title(heat,'F','External effects')
    cax = heat.inset_axes([.10,-.24,.43,.033])
    fig.colorbar(image,cax=cax,orientation='horizontal',ticks=[-2,0,2]).set_label('External log$_2$ effect',fontsize=8.6)
    heat.text(.62,-.24,'*  Raw P < 0.05',transform=heat.transAxes,va='center',fontsize=8.6)
    for ext in ['pdf','png']:
        fig.savefig(F/f'Fig3_Degenerative_Specific_Targets.{ext}',dpi=300.05)
    plt.close(fig)
    if figures_only:
        return
    print(f'Rendered Figure 3 ({len(tendon)} tendon candidates, {len(bursa)} bursa candidates).')

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--figures-only',action='store_true',help='Render Figure 3 from archived tables.')
    main(figures_only=parser.parse_args().figures_only)
