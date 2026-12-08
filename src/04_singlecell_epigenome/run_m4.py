"""Human single-cell RNA-seq and single-nucleus Multiome receptor and pathway localization (seed 20261201)."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
import os
from pathlib import Path
import tarfile
import urllib.request

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / 'data/raw/m4'
PROC = ROOT / 'data/processed/m4'
SEED = 20261201
TABLES = ROOT / 'results/tables'
PATHWAYS = {
    'Iron_defense': ['FTH1', 'FTL', 'SLC3A2', 'GPX4', 'SLC7A11', 'NFE2L2'],
    'Ferroptosis_susceptibility': ['ACSL4', 'LPCAT3', 'TFRC', 'NCOA4', 'SAT1', 'ALOX15'],
    'Indole_receptors': ['AHR', 'NR1I2'],
    'SCFA_receptors': ['FFAR2', 'FFAR3', 'HCAR2'],
    'HDACs': [f'HDAC{i}' for i in range(1, 12)],
    'TGFb_repair_fibrosis': ['TGFB1', 'TGFBR1', 'TGFBR2', 'SMAD2', 'SMAD3', 'SERPINE1', 'CCN2', 'COL1A1', 'COL3A1'],
    'Chondrogenic': ['SOX9', 'ACAN', 'COL2A1', 'COMP', 'COL9A1', 'COL11A1'],
    'Inflammatory': ['IL6', 'CXCL8', 'CXCL1', 'CCL2', 'PTGS2', 'TNF', 'IL1B'],
    'Cell_cycle': ['MKI67', 'TOP2A', 'CENPF', 'UBE2C', 'BIRC5'],
    'Senescence_arrest': ['CDKN1A', 'CDKN2A', 'GLB1', 'GDF15', 'IGFBP7'],
}
MARKERS = {
    'Tendon_stromal': ['COL1A1', 'COL1A2', 'DCN', 'LUM', 'COL3A1', 'SCX', 'TNMD', 'MKX'],
    'Macrophage': ['PTPRC', 'LST1', 'TYROBP', 'C1QA', 'CD68', 'FCER1G'],
    'Endothelial': ['PECAM1', 'VWF', 'EMCN', 'KDR', 'CLDN5'],
    'T_cell': ['CD3D', 'CD3E', 'TRAC', 'LCK'],
    'B_cell': ['MS4A1', 'CD79A', 'CD79B', 'CD37'],
    'Pericyte': ['RGS5', 'PDGFRB', 'CSPG4', 'MCAM', 'NOTCH3'],
    'Mast_cell': ['TPSAB1', 'TPSB2', 'KIT', 'CPA3'],
    'Myogenic': ['DES', 'MYOD1', 'MYOG', 'ACTA1', 'PAX7'],
}


def science_imports():
    global np, pd, sp, ad, sc
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    import anndata as ad
    import scanpy as sc
    sc.settings.n_jobs = 4
    np.random.seed(SEED)


def gene_sets():
    sets = dict(PATHWAYS)
    sets['SenMayo'] = (ROOT / 'configs/M4_SenMayo_human.txt').read_text().split()
    hubs = pd.read_csv(TABLES / 'M3_dRCT_GREG_hubs.tsv', sep='\t')
    sets['M3_tendon_hubs'] = hubs.loc[hubs.gse.eq('GSE180836'), 'Symbol'].drop_duplicates().tolist()
    sets['M3_bursa_hubs'] = hubs.loc[hubs.gse.eq('GSE180857'), 'Symbol'].drop_duplicates().tolist()
    return sets


def read_10x(folder, prefix):
    from scipy.io import mmread
    features = pd.read_csv(folder / f'{prefix}features.tsv.gz', sep='\t', header=None)
    barcodes = pd.read_csv(folder / f'{prefix}barcodes.tsv.gz', sep='\t', header=None)[0].astype(str)
    x = mmread(folder / f'{prefix}matrix.mtx.gz', spmatrix=True).T.tocsr().astype('float32')
    a = ad.AnnData(x, obs=pd.DataFrame(index=barcodes.to_numpy()), var=pd.DataFrame({'gene_id': features[0].values}, index=features[1].astype(str).to_numpy()))
    a.var_names_make_unique()
    return a


def read_dense_gzip(path):
    chunks, genes = [], []
    with gzip.open(path, 'rt') as f:
        barcodes = f.readline().strip().split('\t')
        for chunk in pd.read_csv(f, sep='\t', header=None, index_col=0, chunksize=1024):
            genes.extend(chunk.index.astype(str))
            chunks.append(sp.csr_matrix(chunk.to_numpy(dtype='float32')))
    a = ad.AnnData(sp.vstack(chunks).T.tocsr(), obs=pd.DataFrame(index=barcodes), var=pd.DataFrame(index=genes))
    a.var_names_make_unique()
    return a


def demultiplex(a, hash_path):
    from sklearn.cluster import KMeans
    from scipy.optimize import minimize_scalar
    from scipy.stats import nbinom, poisson
    hto = pd.read_csv(hash_path, index_col=0).T
    hto.columns = hto.columns.str.strip()
    raw_barcodes = a.obs_names.str.replace('-1', '', regex=False)
    hto = hto.reindex(raw_barcodes)
    measured = hto.notna().all(axis=1).to_numpy()
    hto = hto.fillna(0)
    counts = hto.to_numpy(dtype=float)
    # HTODemux-style background modeling (Seurat supports kmeans): CLR by tag,
    # K+1 clusters, tag-specific negative cluster, fitted NB 99th percentile.
    # https://satijalab.org/seurat/articles/hashing_vignette
    measured = measured & (counts.sum(axis=1) > 0)
    clr = np.log1p(counts / np.exp(np.log1p(counts[measured]).mean(axis=0)))
    groups = np.full(len(counts), -1, dtype=int)
    groups[measured] = KMeans(hto.shape[1]+1, n_init=100, random_state=SEED).fit_predict(clr[measured])
    positive = np.zeros(hto.shape, dtype=bool)
    cutoffs = {}
    for j in range(hto.shape[1]):
        negative_group = min(np.unique(groups[measured]), key=lambda c: clr[groups == c, j].mean())
        negative = counts[groups == negative_group, j]
        mu = negative.mean()
        if mu == 0:
            cutoff = 0.
        elif negative.var() <= mu:
            cutoff = poisson.ppf(.99, mu)
        else:
            fit = minimize_scalar(lambda z: -nbinom.logpmf(negative, np.exp(z), np.exp(z)/(np.exp(z)+mu)).sum(), bounds=(-10,20), method='bounded')
            if not fit.success:
                raise RuntimeError('HTO negative-binomial background fit failed')
            size = np.exp(fit.x)
            cutoff = nbinom.ppf(.99, size, size/(size+mu))
        cutoffs[hto.columns[j]] = float(cutoff)
        positive[:, j] = counts[:, j] > cutoff
    singleton = positive.sum(axis=1) == 1
    a.obs['donor'] = np.where(singleton, hto.columns[positive.argmax(axis=1)], 'unassigned')
    a.obs['hash_status'] = np.where(singleton, 'singlet', np.where(positive.sum(axis=1) > 1, 'multiplet', 'negative_or_ambiguous'))
    print('HTO', hash_path.name, 'measured', int(measured.sum()), 'of', len(counts), 'cutoffs', cutoffs, 'assignments', a.obs.donor.value_counts().to_dict(), flush=True)
    return a


def load_rna(gse):
    folder = RAW / gse
    if gse == 'GSE150482':
        arrays = []
        for prefix, condition, hashes in [('GSM4551239_Norm_', 'Normal', 'GSM4551241_Norm_hashes.csv.gz'), ('GSM4551240_Dis_', 'Disease', 'GSM4551242_Dis_hashes.csv.gz')]:
            a = demultiplex(read_10x(folder, prefix), folder / hashes)
            a.obs['condition'] = condition
            a.obs['sample'] = prefix.rstrip('_')
            a.obs['source_barcode'] = a.obs_names
            a.obs_names = prefix + a.obs_names
            arrays.append(a)
        a = ad.concat(arrays, join='inner', merge='same')
        a.uns['scope'] = 'mechanically_stretched_cultured_patellar_TPC'
        a.uns['hash_counts_before_qc'] = a.obs.hash_status.value_counts().to_dict()
        a.uns['input_n_cells'] = a.n_obs
        a = qc_counts(a, min_genes=1400, max_mt=50)
        a = a[a.obs.hash_status.eq('singlet')].copy()
        a.uns['expression_scale'] = 'log1p_counts_per_10000'
    elif gse == 'GSE227548':
        ref = RAW / 'references'
        meta = pd.read_csv(ref / 'GSE227548_allcells_metadata_paper.csv.gz', index_col=0)
        fap = pd.read_csv(ref / 'GSE227548_fapsonly_metadata_paper.csv.gz', index_col=0)
        meta = meta[meta.muscle.eq('cuff')].copy()
        arrays = []
        mappings = [('GSM7102545_42_cuff_', '4'), ('GSM7102547_43m_cuff_', '7'), ('GSM7102549_48f_cuff_', '14'), ('GSM7102551_56m_cuff_', '6'), ('GSM7102553_72_cuff_', '2'), ('GSM7102555_79f_cuff_', '9')]
        for prefix, suffix in mappings:
            a = read_10x(folder, prefix)
            a.obs['source_barcode'] = a.obs_names
            a.obs_names = a.obs_names + '_' + suffix
            selected = meta.index.intersection(a.obs_names, sort=False)
            a = a[selected].copy()
            a.obs = meta.loc[selected].copy()
            a.obs['source_barcode'] = a.obs_names.str.rsplit('_', n=1).str[0]
            arrays.append(a)
        a = ad.concat(arrays, join='inner', merge='same')
        assert a.n_obs == len(meta) and a.obs_names.is_unique, 'Author barcode alignment failed'
        # Author-filtered cells and labels retained; cultured/other muscles excluded.
        a.obs['donor'] = a.obs['sample'].str.rsplit('_', n=1).str[-1]
        a.obs['condition'] = a.obs['tear'].astype(str)
        a.obs['celltype'] = a.obs['cells'].astype(str)
        a.obs['subcluster'] = a.obs['celltype'].astype(str)
        common = a.obs_names.intersection(fap.index)
        a.obs.loc[common, 'subcluster'] = 'FAP_' + fap.loc[common, 'cells'].astype(str)
        a.obs['cluster'] = a.obs.subcluster.astype(str)
        a.obsm['X_umap'] = a.obs[['UMAP_1', 'UMAP_2']].to_numpy()
        a.uns['scope'] = 'author_filtered_supraspinatus_six_donors'
        a.uns['input_n_cells'] = a.n_obs
        a.uns['expression_scale'] = 'log1p_counts_per_10000'
        a = qc_counts(a, min_genes=0, max_mt=101)
    else:
        a = read_dense_gzip(folder / 'GSM6594570_Expression.txt.gz')
        a.obs['sample'] = 'GSM6594570'
        a.obs['donor'] = 'unavailable'
        a.obs['condition'] = 'Tendinopathy'
        a.obs['source_barcode'] = a.obs_names
        a.obs['n_genes_by_counts'] = a.X.getnnz(axis=1)
        a.uns['input_n_cells'] = a.n_obs
        a.uns['scope'] = 'Achilles_tendinopathy_author_processed_multiome'
        a.uns['expression_scale'] = 'author_processed_noninteger_RNA'
        assert np.isfinite(a.X.data).all() and a.X.data.min() >= 0
        a.uns['noninteger_fraction_of_nonzero'] = float(np.mean(np.abs(a.X.data - np.rint(a.X.data)) > 1e-6))
        a = a[a.obs.n_genes_by_counts.gt(0)].copy()
    a.obs['dataset'] = gse
    return a


def qc_counts(a, min_genes, max_mt):
    a.obs['n_genes_by_counts'] = a.X.getnnz(axis=1)
    a.obs['total_counts'] = np.asarray(a.X.sum(axis=1)).ravel()
    mt = a.var_names.str.upper().str.startswith('MT-')
    a.obs['pct_counts_mt'] = np.asarray(a.X[:, mt].sum(axis=1)).ravel() / np.maximum(a.obs.total_counts, 1) * 100
    a = a[(a.obs.n_genes_by_counts >= min_genes) & (a.obs.pct_counts_mt < max_mt) & (a.obs.total_counts > 0)].copy()
    a.layers['counts'] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=10000)
    sc.pp.log1p(a)
    return a


def score_modules(a, sets):
    # Fixed expression-bin controls: 25 bins, up to 50 non-set genes per bin.
    means = np.asarray(a.X.mean(axis=0)).ravel()
    eligible = np.flatnonzero(means > 0)
    order = eligible[np.argsort(means[eligible], kind='stable')]
    bins = np.full(a.n_vars, -1, dtype=int)
    bins[order] = np.minimum(np.arange(len(order)) * 25 // max(len(order), 1), 24)
    coverage = {}
    for name, genes in sets.items():
        idx = a.var_names.get_indexer(genes)
        idx = idx[idx >= 0]
        detected = idx[means[idx] > 0]
        coverage[name] = {'requested': list(genes), 'available': a.var_names[idx].tolist(), 'detected': a.var_names[detected].tolist()}
        if not len(idx):
            a.obs['score_' + name] = np.nan
            continue
        rng = np.random.default_rng(SEED)
        controls = []
        for b in np.unique(bins[detected]):
            pool = np.setdiff1d(np.flatnonzero(bins == b), idx)
            controls.extend(rng.choice(pool, min(50, len(pool)), replace=False).tolist())
        control_mean = np.asarray(a.X[:, np.unique(controls)].mean(axis=1)).ravel() if controls else np.zeros(a.n_obs)
        a.obs['score_' + name] = np.asarray(a.X[:, idx].mean(axis=1)).ravel() - control_mean
    a.uns['module_coverage'] = coverage


def cluster_annotate(a):
    gse = a.obs.dataset.iloc[0]
    if gse == 'GSE227548':
        a.obs['annotation_basis'] = 'author_annotations_exact_barcode_match'
        a.obs['marker_evidence'] = a.obs.subcluster.astype(str)
        return a
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor='seurat')
    work = a[:, a.var.highly_variable].copy()
    sc.pp.scale(work, max_value=10)
    sc.pp.pca(work, n_comps=30, random_state=SEED)
    sc.pp.neighbors(work, n_neighbors=15, n_pcs=30, random_state=SEED)
    sc.tl.leiden(work, resolution=.5, random_state=SEED, flavor='igraph', n_iterations=2)
    sc.tl.umap(work, random_state=SEED)
    a.obs['cluster'] = work.obs['leiden'].astype(str)
    a.obsm['X_umap'] = work.obsm['X_umap']
    a.obsm['X_pca'] = work.obsm['X_pca']
    del work
    celltypes, labels, evidence = {}, {}, {}
    for cluster, indices in a.obs.groupby('cluster', observed=True).indices.items():
        x = a.X[indices]
        fractions = np.asarray((x > 0).mean(axis=0)).ravel()
        values = np.asarray(x.mean(axis=0)).ravel()
        marker_scores = {}
        for kind, genes in MARKERS.items():
            idx = a.var_names.get_indexer(genes)
            idx = idx[idx >= 0]
            marker_scores[kind] = float(np.mean(values[idx])) if len(idx) else 0
        if gse == 'GSE150482':
            kind = 'TSPC'
            profiles = {
                'cycling': PATHWAYS['Cell_cycle'],
                'inflammatory': PATHWAYS['Inflammatory'],
                'chondrogenic': PATHWAYS['Chondrogenic'],
                'SLC40A1_repair': ['SLC40A1', 'MAFB', 'TGFB2', 'TGFB3'],
                'tenogenic': ['SCX', 'TNMD', 'MKX', 'THBS4'],
                'senescence_associated': ['CDKN2A', 'CDKN1A', 'GDF15', 'IGFBP7'],
            }
            # Relative program label, with at least two detectable supporting genes.
            relative = {}
            allmean = np.asarray(a.X.mean(axis=0)).ravel()
            for state, genes in profiles.items():
                idx = a.var_names.get_indexer(genes)
                idx = idx[idx >= 0]
                supported = idx[(fractions[idx] >= .1) & (values[idx] > allmean[idx])]
                relative[state] = float(np.mean(values[supported] - allmean[supported])) if len(supported) >= 2 else 0
            state = max(relative, key=relative.get)
            if relative[state] == 0:
                state = 'matrix'
            label = f'TSPC_{state}_C{cluster}'
            relevant = profiles.get(state, MARKERS['Tendon_stromal'])
        else:
            kind = max(marker_scores, key=marker_scores.get)
            # Abundant collagen alone must not override a leukocyte marker panel.
            immune = [g for g in ['LST1', 'TYROBP', 'C1QA', 'CD68', 'FCER1G'] if g in a.var_names and fractions[a.var_names.get_loc(g)] >= .1]
            if 'PTPRC' in a.var_names and fractions[a.var_names.get_loc('PTPRC')] >= .2 and len(immune) >= 2:
                kind = 'Macrophage'
            relevant = MARKERS[kind]
            support = [g for g in relevant if g in a.var_names and fractions[a.var_names.get_loc(g)] >= .1]
            if len(support) < 2:
                kind = 'Unresolved'
            label = f'{kind}_C{cluster}'
            if kind == 'Tendon_stromal' and a.obs.iloc[indices].n_genes_by_counts.median() < 300:
                label = f'Tendon_stromal_low_complexity_C{cluster}'
        celltypes[cluster], labels[cluster] = kind, label
        evidence[cluster] = ';'.join(f'{g}:{fractions[a.var_names.get_loc(g)]:.3f}' for g in relevant if g in a.var_names)
    a.obs['celltype'] = a.obs.cluster.map(celltypes)
    a.obs['subcluster'] = a.obs.cluster.map(labels)
    a.obs['marker_evidence'] = a.obs.cluster.map(evidence)
    a.obs['annotation_basis'] = 'marker_supported_cluster_program_not_functional_validation'
    return a


def analyze(gse):
    science_imports()
    path = PROC / f'{gse}.h5ad'
    if path.exists() and path.stat().st_size:
        print(f'CHECKPOINT {path.name}', flush=True)
        return
    a = load_rna(gse)
    sets = gene_sets()
    score_modules(a, sets)
    a = cluster_annotate(a)
    # Cell-level QC, metadata, scores and raw counts (where available) are retained locally.
    partial = path.with_suffix('.part.h5ad')
    a.write_h5ad(partial, compression='gzip')
    partial.replace(path)
    print(f'ANALYZED {gse}: {a.n_obs} cells, {a.n_vars} genes\n' + a.obs.subcluster.value_counts().to_string(), flush=True)


def summarize():
    science_imports()
    from scipy.stats import ttest_ind, t
    from statsmodels.stats.multitest import multipletests
    sets = gene_sets()
    genes = sorted(set(sum(sets.values(), []) + ['HIF1A', 'RELA', 'SCX', 'TNMD', 'MKX']))
    # The full SenMayo set is a module, not 125 additional target hypotheses.
    genes = sorted(set(sum([v for k, v in sets.items() if k != 'SenMayo'], []) + ['HIF1A', 'RELA', 'SCX', 'TNMD', 'MKX']))
    summaries, scores, contrasts, datasets = [], [], [], {}
    for gse in ['GSE150482', 'GSE227548', 'GSE213803']:
        a = ad.read_h5ad(PROC / f'{gse}.h5ad')
        datasets[gse] = {'n_cells': a.n_obs, 'n_genes': a.n_vars, 'input_n_cells': int(a.uns['input_n_cells']), 'scope': a.uns['scope'], 'expression_scale': a.uns['expression_scale'], 'subclusters': a.obs.subcluster.value_counts().to_dict(), 'donor_cells': a.obs.donor.value_counts().to_dict()}
        if 'hash_status' in a.obs:
            datasets[gse]['retained_hash_status'] = a.obs.hash_status.value_counts().to_dict()
        geneidx = a.var_names.get_indexer(genes)
        target_values = np.zeros((a.n_obs, len(genes)), dtype='float32')
        target_values[:, geneidx >= 0] = a.X[:, geneidx[geneidx >= 0]].toarray()
        target_sums = target_values.sum(axis=0, dtype='float64')
        # Include per-donor and per-sample rows in the cell-type summary table.
        for (sample, donor, condition, cluster, celltype, subcluster), idx in a.obs.groupby(['sample', 'donor', 'condition', 'cluster', 'celltype', 'subcluster'], observed=True).indices.items():
            row = {'dataset': gse, 'sample': sample, 'donor': donor, 'condition': condition, 'cluster': cluster, 'celltype': celltype, 'subcluster': subcluster, 'n_cells': len(idx), 'fraction_of_dataset': len(idx) / a.n_obs, 'median_detected_genes': float(a.obs.iloc[idx].n_genes_by_counts.median()), 'annotation_basis': a.obs.iloc[idx[0]].annotation_basis, 'marker_evidence': a.obs.iloc[idx[0]].marker_evidence}
            for name in sets:
                row['mean_' + name] = float(a.obs.iloc[idx]['score_' + name].mean())
            summaries.append(row)
        for subcluster, idx in a.obs.groupby('subcluster', observed=True).indices.items():
            x = a.X[idx]
            donors = [d for d in a.obs.iloc[idx].donor.unique() if d not in ['unavailable', 'unassigned']]
            base = {'dataset': gse, 'subcluster': subcluster, 'celltype': a.obs.iloc[idx[0]].celltype, 'n_cells': len(idx), 'n_donors': len(donors), 'record_type': 'localization', 'contrast': 'none', 'pvalue': np.nan, 'padj': np.nan, 'test_status': 'descriptive_localization', 'expression_scale': a.uns['expression_scale']}
            for target_pos, (gene, j) in enumerate(zip(genes, geneidx)):
                if j < 0:
                    scores.append({**base, 'feature_type': 'gene', 'feature': gene, 'mean_score': np.nan, 'fraction_detected': np.nan, 'feature_status': 'absent_from_matrix', 'n_genes_present': 0})
                    continue
                v = target_values[idx, target_pos]
                dm = [float(v[a.obs.iloc[idx].donor.to_numpy() == d].mean()) for d in donors]
                rest_n = a.n_obs - len(idx)
                specificity = float(v.mean() - (target_sums[target_pos]-v.sum(dtype='float64'))/rest_n) if rest_n else 0.
                scores.append({**base, 'feature_type': 'gene', 'feature': gene, 'mean_score': float(v.mean()), 'donor_mean_score': float(np.mean(dm)) if dm else np.nan, 'fraction_detected': float(np.mean(v > 0)), 'difference_vs_other_cells': specificity, 'feature_status': 'detected' if np.any(v > 0) else 'measured_zero', 'n_genes_present': 1})
            for name, gs in sets.items():
                v = a.obs.iloc[idx]['score_' + name].to_numpy()
                dm = [float(np.nanmean(v[a.obs.iloc[idx].donor.to_numpy() == d])) for d in donors]
                coverage = a.uns['module_coverage'][name]
                scores.append({**base, 'feature_type': 'pathway', 'feature': name, 'mean_score': float(np.nanmean(v)), 'donor_mean_score': float(np.mean(dm)) if dm else np.nan, 'fraction_detected': np.nan, 'feature_status': 'expression_bin_controlled_module', 'n_genes_present': len(coverage['available']), 'n_genes_requested': len(gs), 'genes_present': ';'.join(coverage['available'])})
            if gse == 'GSE150482':
                donor_obs = a.obs.iloc[idx]
                aggregated, donor_conditions = {}, {}
                for donor in donors:
                    didx = idx[donor_obs.donor.to_numpy() == donor]
                    if len(didx) < 20:
                        continue
                    raw = np.asarray(a.layers['counts'][didx].sum(axis=0)).ravel()
                    pb = np.log2(1 + 1e6 * raw / raw.sum())
                    aggregated[donor] = {g: float(pb[j]) for g, j in zip(genes, geneidx) if j >= 0}
                    aggregated[donor].update({name: float(a.obs.iloc[didx]['score_' + name].mean()) for name in sets})
                    donor_conditions[donor] = a.obs.iloc[didx[0]].condition
                for feature in genes + list(sets):
                    normal = [v[feature] for d, v in aggregated.items() if donor_conditions[d] == 'Normal' and feature in v]
                    disease = [v[feature] for d, v in aggregated.items() if donor_conditions[d] == 'Disease' and feature in v]
                    row = {**base, 'record_type': 'donor_condition_contrast', 'contrast': 'Disease_minus_Normal', 'feature_type': 'pathway' if feature in sets else 'gene', 'feature': feature, 'n_normal_donors': len(normal), 'n_disease_donors': len(disease), 'effect_scale': 'mean_module_score_difference' if feature in sets else 'difference_in_log2_pseudobulk_CPM_plus1', 'test_status': 'insufficient_donors'}
                    if len(normal) >= 3 and len(disease) >= 3:
                        effect = float(np.mean(disease) - np.mean(normal))
                        se2a, se2b = np.var(disease, ddof=1) / len(disease), np.var(normal, ddof=1) / len(normal)
                        if se2a + se2b > 0:
                            df = (se2a + se2b)**2 / (se2a**2 / (len(disease)-1) + se2b**2 / (len(normal)-1))
                            ci = t.ppf(.975, df) * np.sqrt(se2a + se2b)
                            row.update(effect=effect, ci95_low=effect-ci, ci95_high=effect+ci, pvalue=float(ttest_ind(disease, normal, equal_var=False).pvalue), test_status='Welch_donor_pseudobulk_or_module_mean')
                        else:
                            row.update(effect=effect, test_status='zero_donor_variance')
                    contrasts.append(row)
        del a
    con = pd.DataFrame(contrasts)
    valid = con.pvalue.notna()
    # One predeclared family: all selected gene/module x TPC-subcluster condition tests.
    if valid.any():
        con.loc[valid, 'padj'] = multipletests(con.loc[valid, 'pvalue'], method='fdr_bh')[1]
    con['M4_evidence'] = np.where(con.padj.lt(.05), 'Tier_1_within_M4', np.where(con.pvalue.lt(.05), 'nominal_exploratory_not_cross_dataset_Tier2', 'not_significant_or_not_tested'))
    out = pd.concat([pd.DataFrame(scores), con.loc[valid]], ignore_index=True)
    hubs = pd.read_csv(TABLES / 'M3_dRCT_GREG_hubs.tsv', sep='\t')
    out['M3_source_tissue'] = out.feature.map(hubs.groupby('Symbol').gse.agg(lambda x: ';'.join(sorted(set(x)))))
    out['M3_tier'] = out.feature.map(hubs.groupby('Symbol').Tier.agg(lambda x: ';'.join(sorted(set(x)))))
    pd.DataFrame(summaries).to_csv(TABLES / 'M4_singlecell_celltype_summary.tsv', sep='\t', index=False, na_rep='NA')
    out.to_csv(TABLES / 'M4_target_pathway_subcluster_scores.tsv', sep='\t', index=False, na_rep='NA')
    (PROC / 'rna_summary.json').write_text(json.dumps(datasets, indent=2, ensure_ascii=False), encoding='utf8')
    print(f'SUMMARY: {len(summaries)} cell-summary rows; {len(out)} target/pathway rows; {valid.sum()} donor tests', flush=True)


def figures():
    """Draw the three saved embeddings and their aligned localization profiles."""
    import sys

    import h5py
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.patheffects as pe
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch, Rectangle
    import numpy as np
    import pandas as pd

    sys.path.insert(0, str(ROOT / 'src/00_setup'))
    from msystems_palette import (
        apply_msystems_style, panel_title, minimal_umap_axes, CHARCOAL,
        MORANDI_TAB20_HEX, MORANDI_SEQ_OLIVE, MORANDI_BRBG, MORANDI_SEQ_TEAL,
    )

    apply_msystems_style(10.3)
    scores = pd.read_csv(TABLES / 'M4_target_pathway_subcluster_scores.tsv', sep='\t')
    loc = scores.loc[scores.record_type.eq('localization')].copy()
    studies = {'GSE150482': 'T', 'GSE227548': 'F', 'GSE213803': 'M'}
    # These IDs follow the published lexicographic subcluster order within each atlas.
    groups = {study: sorted(loc.loc[loc.dataset.eq(study), 'subcluster'].unique())
              for study in studies}
    rows = pd.MultiIndex.from_tuples(
        [(study, group) for study in studies for group in groups[study]],
        names=['dataset', 'subcluster'])
    tags = [f'{prefix}{i}' for study, prefix in studies.items()
            for i in range(1, len(groups[study]) + 1)]
    labels = [f'{tag}  ' + name.removeprefix('TSPC_').replace('senescence_associated',
              'senescence-associated').replace('Tendon_stromal_low_complexity_', 'stromal-lowQC-')
              .replace('Tendon_stromal_', 'stromal-') for tag, (_, name) in zip(tags, rows)]

    fig = plt.figure(figsize=(12.9, 10.6))
    top = fig.add_gridspec(1, 3, left=.035, right=.985, bottom=.732, top=.948, wspace=.15)
    halo = [pe.withStroke(linewidth=2.2, foreground='white')]
    fallback_npz = TABLES / 'M4_umap_embeddings.npz'
    for i, (study, title) in enumerate(zip(studies, [
            'Patellar TSPCs | stretched culture', 'Supraspinatus',
            'Achilles tendinopathy | paired multiome'])):
        ax = fig.add_subplot(top[i])
        if study == 'GSE150482':
            local_umap = PROC / 'GSE150482_published_umap.npz'
            if local_umap.exists():
                with np.load(local_umap) as umap:
                    img = umap['image']
                    label_names = umap['label_names']
                    label_fx, label_fy = umap['label_fx'], umap['label_fy']
            else:
                with np.load(fallback_npz) as umap:
                    img = umap['GSE150482_image']
                    label_names = umap['GSE150482_label_names']
                    label_fx, label_fy = umap['GSE150482_label_fx'], umap['GSE150482_label_fy']
            height, width = img.shape[:2]
            ax.imshow(img, aspect='auto', extent=(0, width, height, 0))
            centers = list(zip(label_names, label_fx * width, label_fy * height))
            cells = loc.loc[loc.dataset.eq(study)].drop_duplicates('subcluster').n_cells.sum()
        else:
            local_h5ad = PROC / f'{study}.h5ad'
            if local_h5ad.exists():
                with h5py.File(local_h5ad) as h:
                    xy = h['obsm/X_umap'][:]
                    category = h['obs/subcluster']
                    names = category['categories'].asstr()[:][category['codes'][:]]
            else:
                with np.load(fallback_npz) as umap:
                    xy = umap[f'{study}_xy']
                    names = umap[f'{study}_categories'][umap[f'{study}_codes']]
            centers = []
            for j, group in enumerate(groups[study]):
                points = xy[names == group]
                ax.scatter(*points.T, s=2.2 if i == 1 else 5.5, alpha=.85 if i == 1 else .88,
                           color=MORANDI_TAB20_HEX[j], linewidths=0, rasterized=True)
                centers.append((f'{studies[study]}{j + 1}', *np.median(points, axis=0)))
            ax.set_aspect('equal', adjustable='datalim')
            ax.margins(.07)
            cells = len(xy)
        for tag, x, y in centers:
            # Adjacent supraspinatus FAP centroids need a small typographic offset.
            offset = {'F9': (5, -3), 'F12': (-6, 0)}.get(tag, (0, 0))
            ax.annotate(tag, (x, y), xytext=offset, textcoords='offset points', ha='center',
                        va='center', size=8.8, weight='bold', path_effects=halo)
        unit = 'paired nuclei' if i == 2 else 'cells'
        ax.text(.015, .985, f'{cells:,} {unit}', transform=ax.transAxes, va='top',
                fontsize=9.3, color=CHARCOAL, path_effects=halo)
        minimal_umap_axes(ax, frac=.12)
        panel_title(ax, 'ABC'[i], title)

    d = fig.add_axes([.156, .155, .270, .488])
    e = fig.add_axes([.450, .155, .206, .488], sharey=d)
    f = fig.add_axes([.722, .482, .258, .161])
    g = fig.add_axes([.722, .155, .258, .161])
    genes = 'IL10 APOE ANGPTL4 CLDN14 FTH1 FTL GPX4 SLC7A11 AHR NR1I2 FFAR2 FFAR3 HCAR2 TGFB1 NFE2L2 SOX9'.split()
    modules = {'M3_tendon_hubs': 'Tendon hubs', 'Iron_defense': 'Iron defense',
               'Ferroptosis_susceptibility': 'Ferroptosis-prone', 'Indole_receptors': 'Indole receptors',
               'SCFA_receptors': 'SCFA receptors', 'HDACs': 'HDACs',
               'TGFb_repair_fibrosis': 'TGF-β / matrix', 'SenMayo': 'SenMayo',
               'Chondrogenic': 'Chondrogenic'}

    def matrix(feature_type, value, columns):
        return (loc.loc[loc.feature_type.eq(feature_type)]
                .pivot(index=['dataset', 'subcluster'], columns='feature', values=value)
                .loc[rows, list(columns)])

    def mesh(ax, values, cmap, vmin, vmax, line_width):
        n, m = values.shape
        return ax.pcolormesh(np.arange(m + 1) - .5, np.arange(n + 1) - .5, values,
                             cmap=cmap, vmin=vmin, vmax=vmax, edgecolors='white',
                             linewidth=line_width, antialiased=True)

    def colorbar(artist, bounds, ticks, label):
        cb = fig.colorbar(artist, cax=fig.add_axes(bounds), orientation='horizontal', ticks=ticks)
        cb.solids.set_rasterized(False)
        cb.solids.set_edgecolor('face')
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=8.6, length=2, pad=2)
        cb.set_label(label, fontsize=9.1, labelpad=2.5)

    mean = matrix('gene', 'mean_score', genes)
    detection = matrix('gene', 'fraction_detected', genes)
    peak = mean.groupby(level='dataset').transform('max')
    relative = mean.div(peak.where(peak.ne(0), 1))
    y, x = np.indices(mean.shape)
    dot_area = 75
    dots = d.scatter(x, y, s=dot_area * detection.to_numpy().ravel(), c=relative.to_numpy().ravel(),
                     cmap=MORANDI_SEQ_OLIVE, vmin=0, vmax=1, linewidths=0)
    d.grid(color='#EAEEF0', linestyle=':', linewidth=.6)
    d.set_axisbelow(True)
    d.set_xlim(-.5, len(genes) - .5)
    d.set_xticks(range(len(genes)), genes, rotation=63, ha='right', rotation_mode='anchor', style='italic')
    d.set_yticks(range(len(rows)), labels, fontsize=8.8)
    focus = {'T9', 'F4', 'F5', 'F9', 'F14', 'M2', 'M4'}
    for j, (tag, tick) in enumerate(zip(tags, d.get_yticklabels())):
        if tag in focus:
            d.axhspan(j - .5, j + .5, color='#F1F5F3', lw=0, zorder=0)
            tick.set_fontweight('semibold')
    panel_title(d, 'D', 'Target expression and detection')
    colorbar(dots, [.156, .055, .125, .0095], [0, .5, 1], 'Mean / study gene maximum')
    sizes = [d.scatter([], [], s=dot_area * p, color='#617962', linewidths=0)
             for p in [.1, .5, 1]]
    fig.legend(sizes, ['10%', '50%', '100%'], title='Cells detected', loc='upper center',
               bbox_to_anchor=(.360, .072), ncol=3, fontsize=8.8, title_fontsize=9.0,
               columnspacing=.6, handlelength=.9, handletextpad=.3, borderaxespad=0)

    pathway = matrix('pathway', 'mean_score', modules)
    by_study = pathway.groupby(level='dataset')
    z = (pathway - by_study.transform('mean')) / by_study.transform('std', ddof=0)
    program = mesh(e, z.clip(-2, 2), MORANDI_BRBG, -2, 2, .6)
    e.set_xticks(range(len(modules)), modules.values(), rotation=57, ha='right', rotation_mode='anchor')
    e.tick_params(left=False, labelleft=False)
    d.set_ylim(len(rows) - .5, -.5)
    for ax in [d, e]:
        for boundary in np.cumsum([len(groups[s]) for s in studies])[:-1]:
            ax.axhline(boundary - .5, lw=.95, color='#73828A')
    panel_title(e, 'E', 'Relative pathway programs')
    colorbar(program, [.483, .055, .140, .0095], [-2, 0, 2], 'Within-study z-score of module')

    acc = pd.read_csv(TABLES / 'M4_GSE213803_chromatin_accessibility.tsv', sep='\t')
    promoter = acc[acc.region.eq('promoter') & acc.subcluster.isin(groups['GSE213803'])]
    motifs = promoter[promoter.record_type.eq('motif_region') & promoter.gene.eq('AHR')]
    no_hit = dict(facecolor='#EAEEF2', hatch='///', edgecolor='#9BA5AE')
    for ax, records, key, columns, letter, title in [
        (f, promoter[promoter.record_type.eq('gene_region')], 'gene',
         'AHR NFE2L2 HIF1A SOX9 RELA TGFB1 GPX4 SLC7A11 APOE ANGPTL4'.split(),
         'F', 'Promoter-overlapping peak detection'),
        (g, motifs, 'tf', 'AHR HIF1A NFE2L2 RELA SOX9'.split(),
         'G', r'Motifs in $\mathit{AHR}$ promoter-overlapping peaks'),
    ]:
        mat = records.pivot(index='subcluster', columns=key, values='accessible_cell_fraction')
        mat = mat.loc[groups['GSE213803'], columns] * 100
        heat = mesh(ax, mat, MORANDI_SEQ_TEAL, 0, 40, 1)
        ax.set_ylim(len(mat) - .5, -.5)
        ax.set_yticks(range(len(mat)), [f'M{k + 1}' for k in range(len(mat))])
        ax.set_xticks(range(len(columns)), columns, rotation=52, ha='right',
                      rotation_mode='anchor', style='italic')
        if ax is g:
            for row in motifs[motifs.status.eq('no_predicted_motif_hit')].itertuples():
                j, i = columns.index(row.tf), mat.index.get_loc(row.subcluster)
                ax.add_patch(Rectangle((j - .5, i - .5), 1, 1, lw=0, **no_hit))
                ax.add_patch(Rectangle((j - .5, i - .5), 1, 1, fill=False, ec='white', lw=1))
            ax.legend(handles=[Patch(**no_hit, label='No hit')], loc='center right',
                      bbox_to_anchor=(1, -.56), fontsize=8.8)
        colorbar(heat, [.722, .388 if ax is f else .055, .165, .0095], [0, 10, 20, 30, 40],
                 '% of nuclei with ' + ('promoter peak' if ax is f else 'motif-containing peak'))
        panel_title(ax, letter, title)

    for ax in [d, e, f, g]:
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=3)
        ax.tick_params(axis='x', labelsize=9.0)
    path = ROOT / 'results/figures/Fig4_SingleCell_Multiome_Targets'
    for ext in ['pdf', 'png']:
        fig.savefig(path.with_suffix('.' + ext), dpi=300.05)
    plt.close(fig)


def report():
    science_imports()
    frame = pd.read_csv(TABLES / 'M4_target_pathway_subcluster_scores.tsv', sep='\t')
    summary = pd.read_csv(TABLES / 'M4_singlecell_celltype_summary.tsv', sep='\t')
    acc = pd.read_csv(TABLES / 'M4_GSE213803_chromatin_accessibility.tsv', sep='\t')
    info = {
        'total_cells_and_nuclei': int(summary.n_cells.sum()),
        'celltype_summary_rows': len(summary),
        'subcluster_score_rows': len(frame),
        'chromatin_accessibility_rows': len(acc),
    }
    print(json.dumps(info, indent=2), flush=True)


def gate():
    science_imports()
    from PIL import Image
    result = {}
    for name in ['M4_singlecell_celltype_summary', 'M4_target_pathway_subcluster_scores', 'M4_GSE213803_chromatin_accessibility']:
        d = pd.read_csv(TABLES / f'{name}.tsv', sep='\t')
        assert len(d) > 0
        num = d.select_dtypes('number')
        assert not np.isinf(num.to_numpy()).any(), name
        for col in ['pvalue', 'padj', 'FDR', 'fraction_detected', 'accessible_cell_fraction']:
            if col in d:
                assert d[col].dropna().between(0, 1).all(), (name, col)
        if 'record_type' in d and name.endswith('scores'):
            observed = d.record_type.eq('localization') & ~d.feature_status.eq('absent_from_matrix')
            assert d.loc[observed, 'mean_score'].notna().all()
        if name.endswith('accessibility'):
            assert d.loc[d.status.eq('observed'), 'accessible_cell_fraction'].notna().all()
        if 'n_cells' in d:
            assert d.n_cells.gt(0).all()
        result[name] = {'rows': len(d), 'columns': len(d.columns)}
    png = ROOT / 'results/figures/Fig4_SingleCell_Multiome_Targets.png'
    with Image.open(png) as im:
        im.verify()
    with Image.open(png) as im:
        assert abs(im.info['dpi'][0] - 300) < 1
        result['figure'] = {'pixels': im.size, 'dpi': im.info['dpi']}
    pdf = ROOT / 'results/figures/Fig4_SingleCell_Multiome_Targets.pdf'
    assert pdf.read_bytes().startswith(b'%PDF-') and pdf.stat().st_size > 1000
    result['status'] = 'PASS'
    print(json.dumps(result, indent=2), flush=True)


def download(url, path):
    """Resume interrupted transfers, keep finished files; parsers check their contents."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.stat().st_size:
        return path
    part = path.with_name(path.name + '.part')
    for attempt in range(2):
        offset = part.stat().st_size if part.exists() else 0
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'dRCT-multiomics-pipeline/1.0', **({'Range': f'bytes={offset}-'} if offset else {})})
            with urllib.request.urlopen(req, timeout=90) as response:
                with part.open('ab' if offset and response.status == 206 else 'wb') as dest:
                    while chunk := response.read(1024 * 1024):
                        dest.write(chunk)
            part.replace(path)
            print(f'DOWNLOADED {path.name}: {path.stat().st_size / 1e6:.1f} MB', flush=True)
            return path
        except Exception as exc:
            print(f'DOWNLOAD {path.name} attempt {attempt + 1}: {exc}', flush=True)
            if attempt:
                raise


def prepare():
    manifest = json.loads((ROOT / 'configs/datasets_manifest.json').read_text(encoding='utf8'))
    entries = manifest['datasets']['human_tendon_singlecell_epigenomics']
    def fetch(entry):
        gse = entry['gse']
        folder = RAW / gse
        folder.mkdir(parents=True, exist_ok=True)
        soft = download(f'https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/soft/{gse}_family.soft.gz', folder / 'family.soft.gz')
        with gzip.open(soft, 'rt', encoding='utf8') as f:
            lines = f.readlines()
        relevant = [line.rstrip() for line in lines if line.startswith(('^SAMPLE', '!Sample_title', '!Sample_characteristics', '!Sample_supplementary_file', '!Series_supplementary_file', '!Sample_data_processing', '!Sample_source_name', '!Series_pubmed_id'))]
        (folder / 'metadata.txt').write_text('\n'.join(relevant), encoding='utf8')
        print(f'METADATA {gse}\n' + '\n'.join(relevant), flush=True)
        if (folder / 'extracted.ok').exists():
            return
        archive = download(entry['suppl_tar_url'], folder / f'{gse}_RAW.tar')
        with tarfile.open(archive) as tar:
            members = tar.getmembers()
            print(f'ARCHIVE {gse}: ' + str([(m.name, m.size) for m in members]), flush=True)
            tar.extractall(folder, filter='data')
        (folder / 'extracted.ok').write_text(str(len(members)), encoding='utf8')
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(fetch, entries.values()))
    for suffix in ['allcells', 'fapsonly']:
        name = f'GSE227548_{suffix}_metadata_paper.csv.gz'
        download(f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE227nnn/GSE227548/suppl/{name}', RAW / 'references' / name)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=['prepare', 'analyze', 'summarize', 'figures', 'report', 'gate', 'all'])
    parser.add_argument('--dataset', choices=['GSE150482', 'GSE227548', 'GSE213803'])
    args = parser.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    PROC.mkdir(parents=True, exist_ok=True)
    if args.stage == 'prepare':
        prepare()
    elif args.stage == 'analyze':
        analyze(args.dataset)
    elif args.stage == 'summarize':
        summarize()
    elif args.stage == 'figures':
        figures()
    elif args.stage == 'report':
        report()
    elif args.stage == 'gate':
        gate()
    else:
        from concurrent.futures import ProcessPoolExecutor
        from chromatin import run_chromatin
        prepare()
        with ProcessPoolExecutor(max_workers=3) as pool:
            list(pool.map(analyze, ['GSE150482', 'GSE227548', 'GSE213803']))
        summarize()
        run_chromatin()
        figures()
        report()
        gate()
