"""Draw Figure 1 from archived MR, mediation and colocalisation results."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/00_setup"))
from msystems_palette import (
    apply_msystems_style, panel_title, SLATE_BLUE, DUSTY_CORAL, SAGE_TEAL,
    OCHRE_GOLD, DUSTY_PLUM, NEUTRAL_SLATE, CHARCOAL, MORANDI_DIV, COLOC_PALETTE,
)

T = ROOT / "results/tables"
F = ROOT / "results/figures"

def short(t):
    t = str(t)
    if '.s_' in t:
        t = t.rsplit('.s_', 1)[1].rstrip(')').replace('_', ' ')
    elif 'Gut bacterial pathway' in t:
        t = t.split('(')[-1].rstrip(')').replace('..', ': ').replace('.', ' ')
    elif '.g_' in t:
        t = t.rsplit('.g_', 1)[1].rstrip(')').replace('_', ' ')
    t = t.replace(' abundance in stool', '').replace(' levels', '').replace('Interleukin-10', 'IL-10')
    t = t.replace('Faecalibacterium ', 'F. ').replace('Eubacterium ', 'E. ').replace('Bifidobacterium ', 'B. ')
    t = t.replace('superpathway of L tryptophan biosynthesis', 'Trp biosynthesis (superpathway)')
    t = t.replace('L tryptophan biosynthesis', 'Trp biosynthesis').replace('acetyl CoA fermentation to butanoate II', 'Butanoate fermentation II')
    t = t.replace('Latency-associated peptide transforming growth factor beta 1', 'LAP–TGF-β1')
    t = t.replace('Signaling lymphocytic activation molecule', 'SLAM')
    return t


def label(trait):
    name = short(trait)
    if 'Gut bacterial pathway' in trait:
        return name.split(': ')[-1].replace('Trp biosynthesis (superpathway)', 'Trp biosynthesis (superpath)')
    return name.replace('Gamma-tocopherol/beta-tocopherol', 'γ-/β-tocopherol').replace('Alpha-tocopherol', 'α-tocopherol')


def is_latin_taxon(name):
    s = str(name)
    if s.startswith(('Butanoate', 'Trp ', 'CAG-')):
        return False
    return True


def frame(fig, cell, letter, title):
    canvas = fig.add_subplot(cell)
    canvas.set_axis_off()
    panel_title(canvas, letter, title)
    return canvas


def forest(canvas, data, microbial):
    data = data.assign(label=data.trait.map(label)).sort_values(['selection', 'label'], ascending=[False, True])
    count = len(data)
    left = .415 if microbial else .435
    bottom = .145
    height = .82
    ax = canvas.inset_axes([left, bottom, .78-left, height])
    ax.patch.set_visible(False)
    ax.set_ylim(count-.5, -.5)
    ax.set_xlim((-.22, .34) if microbial else (-.14, .13))
    ax.set_xticks([-.2, 0, .2] if microbial else [-.1, 0, .1])
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)
    ax.axvline(0, color=NEUTRAL_SLATE, lw=.8, ls='--')
    ax.set_xlabel('Log odds ratio (95% CI)')
    for x, txt in [(.855, 'IVs'), (.988, 'P')]:
        canvas.text(x, .983, txt, ha='right', va='bottom', weight='bold', fontsize=9.1)
    for i, row in enumerate(data.itertuples()):
        selected = row.tier in ('Tier 1', 'Tier 2')
        color = {'Tier 1': SAGE_TEAL, 'Tier 2': DUSTY_CORAL}.get(row.tier, NEUTRAL_SLATE)
        y = bottom + height * (1 - (i+.5)/count)
        if selected or i % 2 == 0:
            canvas.axhspan(y-height/(2*count), y+height/(2*count), color='#FDF3F1' if selected else '#F6F8FA', lw=0)
        italic = microbial and is_latin_taxon(row.label)
        canvas.text(.006, y, row.label, va='center', fontsize=9.2,
                    style='italic' if italic else 'normal')
        for x, txt in [(.855, str(int(row.nsnp))), (.988, f'{row.p:.2g}')]:
            canvas.text(x, y, txt, va='center', ha='right', fontsize=9.0, weight='bold' if selected else 'normal')
        ax.hlines(i, row.ci_low, row.ci_high, color=color, lw=1.4, zorder=2)
        ax.plot([row.ci_low, row.ci_high], [i,i], '|', color=color, ms=4)
        if row.beta > ax.get_xlim()[1]:
            edge = ax.get_xlim()[1]
            ax.annotate('', (edge, i), (edge-.055, i), arrowprops=dict(arrowstyle='-|>', lw=1.25, color=CHARCOAL))
            ax.annotate(f'β = {row.beta:.2f} (CI {row.ci_high:.2f})', (edge-.010, i),
                        xytext=(0, 3.0), textcoords='offset points', ha='right', fontsize=8.3)
        else:
            ax.plot(row.beta, i, 'o', ms=5.3 if selected else 4, color=color)
    canvas.set(xlim=(0,1), ylim=(0,1))


def main():
    apply_msystems_style(10.3)
    screen, mr, med, coloc = [pd.read_csv(T/name, sep='\t') for name in (
        'M1_MR_discovery_screen.tsv', 'M1_MR_full_sensitivity.tsv',
        'M1_mediation_results.tsv', 'M3_coloc_results.tsv')]
    fig = plt.figure(figsize=(12.2, 8.5))
    rows = fig.add_gridspec(2, 1, left=.040, right=.988, top=.952, bottom=.195,
                            height_ratios=[1.22, .88], hspace=.35)
    top = rows[0].subgridspec(1, 3, width_ratios=[.72, 1.38, 1.50], wspace=.11)
    lower = rows[1].subgridspec(1, 3, width_ratios=[1.05, 1.64, .98], wspace=.16)

    a = frame(fig, top[0], 'A', 'Discovery coverage')
    ax = a.inset_axes([0, .15, .98, .81])
    counts = screen.groupby('cohort').agg(total=('accession','size'), estimated=('p','count'))
    for i, cohort in enumerate(['DMP','FINRISK','CLSA','Zhao']):
        total, estimated = counts.loc[cohort, ['total','estimated']]
        fraction = 100*estimated/total
        ax.barh(i, 100, height=.52, color='#E6ECEF')
        ax.barh(i, fraction, height=.52, color=SLATE_BLUE)
        name = 'SCALLOP/Zhao' if cohort == 'Zhao' else cohort
        ax.text(0, i-.32, name, va='bottom', weight='bold', fontsize=9.1)
        ax.text(100, i-.32, f'{estimated:,}/{total:,} ({fraction:.1f}%)', ha='right', va='bottom', fontsize=9.0)
    ax.set(xlim=(0,100), ylim=(3.55,-.74), yticks=[], xticks=[0,25,50,75,100], xlabel='Cohort catalog (%)')
    ax.spines['left'].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='x', color='#E6ECEF', lw=.6)
    a.legend(handles=[Patch(color=SLATE_BLUE,label='Estimable'), Patch(color='#E6ECEF',label='Cataloged')],
             loc='lower center', bbox_to_anchor=(.5,-.11), ncol=2, handlelength=1.1, columnspacing=1.1, fontsize=9.1)

    micro = mr.cohort.isin(['DMP','FINRISK'])
    forest(frame(fig, top[1], 'B', 'Microbial MR'), mr[micro], True)
    c = frame(fig, top[2], 'C', 'Circulating-mediator MR')
    forest(c, mr[~micro], False)
    c.legend(handles=[Line2D([], [], marker='o', ls='', color=color, label=text, ms=5.2)
                      for color,text in [(SAGE_TEAL,'FDR < 0.05'),(DUSTY_CORAL,'Nominal (P < 0.05)'),(NEUTRAL_SLATE,'Not selected')]],
             loc='lower center', bbox_to_anchor=(.5,-.11), ncol=3, handlelength=.8, columnspacing=.9, fontsize=9.0)

    d = frame(fig, lower[0], 'D', 'Regional colocalization')
    ax = d.inset_axes([.43,.07,.56,.84])
    valid = coloc[coloc.status.eq('estimated')]
    y = np.arange(len(valid))
    left = np.zeros(len(y))
    tissues = {'GTEx_fibroblast':'fibroblast','GTEx_blood':'blood','GTEx_kidney_(cortex)':'kidney cortex','plasma_protein':'plasma protein'}
    for k, color in enumerate(COLOC_PALETTE):
        probs = valid[f'PP.H{k}'].to_numpy()
        ax.barh(y, probs, left=left, height=.52, color=color, label=f'H{k}')
        left += probs
    ax.set_yticks(y, [rf'$\mathit{{{g}}}$ · {tissues[t]}' for g,t in zip(valid.gene,valid.tissue)], fontsize=9.0)
    ax.set(xlim=(0,1), ylim=(len(y)-.5,-.5), xlabel='Posterior probability', xticks=[0,.25,.5,.75,1])
    ax.tick_params(axis='y', length=0)
    ax.text(1.0, 1.03, 'H4 support threshold ≥ 0.80', transform=ax.transAxes, ha='right', fontsize=8.8, color=CHARCOAL)
    peak = valid.loc[valid['PP.H4'].idxmax()]
    d.text(.50,-.26,rf'Max PP.H4 = {peak["PP.H4"]:.3f} ($\mathit{{{peak.gene}}}$)', ha='center', fontsize=9.3)
    ax.legend(loc='upper center', bbox_to_anchor=(.22,-.45), ncol=5, handlelength=.85, handletextpad=.28, columnspacing=.65, fontsize=8.9)

    e = frame(fig, lower[1], 'E', 'Two-step mediation')
    ax = e.inset_axes([.35,.07,.645,.84])
    paths = med[med.status.eq('estimated')].copy()
    paths['signed'] = np.sign(paths.indirect_beta)*(-np.log10(paths.indirect_p))
    matrix = paths.pivot(index='microbe',columns='mediator',values='signed')
    image = ax.pcolormesh(matrix, cmap=MORANDI_DIV, vmin=-1.1, vmax=1.1, edgecolors='white', linewidth=.8)
    med_ylabels = [label(t) for t in matrix.index]
    ax.set_yticks(np.arange(len(matrix))+.5, med_ylabels, fontsize=8.8)
    for tick, txt in zip(ax.get_yticklabels(), med_ylabels):
        tick.set_fontstyle('italic' if is_latin_taxon(txt) else 'normal')
    ax.set_xticks(np.arange(matrix.shape[1])+.5, [label(t).replace('Tetradecadienedioate (C14:2-DC)','C14:2-DC').replace('Dodecenedioate (C12:1-DC)','C12:1-DC') for t in matrix.columns],
                  rotation=62, ha='right', rotation_mode='anchor', fontsize=8.6)
    ax.invert_yaxis()
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    e.text(.995,.955, f'All P ≥ {paths.indirect_p.min():.3f}', ha='right', fontsize=9.1)
    cax = fig.add_axes([.435,.048,.22,.0095])
    bar = fig.colorbar(image, cax=cax, orientation='horizontal', ticks=[-1,0,1])
    bar.ax.tick_params(labelsize=8.8)
    bar.set_label('Signed −log$_{10}$(P), indirect effect', fontsize=9.3, labelpad=1.5)

    f = frame(fig, lower[2], 'F', r'$\mathit{IL10}$ regional association')
    ax = f.inset_axes([.16,.07,.82,.91])
    q = pd.read_parquet(ROOT/'data/processed/m1/QTD000356_IL10_coloc_joined.parquet')
    x, y = -np.log10(q.pvalue), -np.log10(q.gwas_p)
    ax.scatter(x,y,s=9,alpha=.36,color=SLATE_BLUE,linewidths=0,rasterized=True)
    for idx, symbol, color, name in [(x.idxmax(),'o',DUSTY_PLUM,'eQTL lead'),(y.idxmax(),'D',OCHRE_GOLD,'GWAS lead')]:
        ax.scatter(x.loc[idx],y.loc[idx], marker=symbol, s=65, facecolors='none',edgecolors=color,linewidths=1.7,label=name)
    pp = coloc.loc[coloc.dataset.eq('QTD000356') & coloc.gene.eq('IL10'),'PP.H4'].iloc[0]
    ax.set_box_aspect(.91)
    ax.set_ylim(top=y.max()*1.30)
    ax.text(.98,.97,f'{len(q):,} shared SNPs · PP.H4 = {pp:.3f}', transform=ax.transAxes, ha='right',va='top',fontsize=8.9,
            bbox=dict(boxstyle='round,pad=.35', facecolor='#F6F8FA',edgecolor='none'))
    ax.set(xlabel=r'Blood $\mathit{IL10}$ eQTL −log$_{10}$(P)', ylabel='Rotator cuff GWAS −log$_{10}$(P)')
    ax.legend(loc='upper center', bbox_to_anchor=(.5,-.28), ncol=2, handletextpad=.4, columnspacing=.9, fontsize=9.0)
    for ext in ['pdf','png']:
        fig.savefig(F/f'Fig1_MR_Mediation_Coloc.{ext}', dpi=300.05)
    plt.close(fig)


if __name__ == '__main__':
    main()
