"""GSE213803 target-locus accessibility and sequence-motif annotation, hg38.

Author-provided ATAC values are processed, noninteger signals, not fragments.
This module deliberately reports descriptive localization, not donor-level tests.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / 'data/raw/m4'
REF = RAW / 'chromatin_references'
PROC = ROOT / 'data/processed/m4'
REFSEQ_URL = 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqCurated.txt.gz'
MOTIFS = {'AHR': 'MA0006.2', 'NFE2L2': 'MA0150.1', 'HIF1A': 'MA0259.2',
          'SOX9': 'MA0077.1', 'RELA': 'MA0107.1'}
CORE = ('IL10 APOE ANGPTL4 CLDN14 FTH1 FTL SLC3A2 GPX4 SLC7A11 NFE2L2 '
        'AHR NR1I2 FFAR2 FFAR3 HCAR2 TGFB1 HIF1A SOX9 RELA ACSL4 PTGS2 '
        'TFRC SLC40A1 NCOA4 TGFBR1 TGFBR2 SMAD2 SMAD3 SMAD7').split()
CORE += [f'HDAC{i}' for i in range(1, 12)]


def get_file(url, destination):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and destination.stat().st_size:
        return destination
    for attempt in range(2):
        try:
            with requests.get(url, timeout=(30, 90), stream=True) as response:
                response.raise_for_status()
                part = destination.with_suffix(destination.suffix + '.part')
                with part.open('wb') as handle:
                    for chunk in response.iter_content(1024 * 1024):
                        handle.write(chunk)
                part.replace(destination)
            return destination
        except Exception as exc:
            print(f'ATAC source {url}: {exc}', flush=True)
            if attempt:
                raise


def reference_regions():
    hubs = pd.read_csv(ROOT / 'results/tables/M3_dRCT_GREG_hubs.tsv', sep='\t')
    targets = sorted(set(hubs.Symbol) | set(CORE))
    alias = {'COX1': 'MT-CO1'}
    refseq = get_file(REFSEQ_URL, REF / 'ncbiRefSeqCurated.hg38.txt.gz')
    choices = {}
    with gzip.open(refseq, 'rt') as handle:
        for line in handle:
            row = line.rstrip().split('\t')
            symbol, chrom, transcript = row[12], row[2], row[1]
            if symbol not in targets and symbol not in alias.values():
                continue
            if not re.fullmatch(r'chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M)', chrom):
                continue
            if not transcript.startswith('NM_'):
                continue
            start, end = int(row[4]), int(row[5])
            candidate = dict(gene=symbol, chrom=chrom, start=start, end=end,
                             strand=row[3], transcript=transcript)
            if symbol not in choices or (end-start, transcript) > (
                    choices[symbol]['end']-choices[symbol]['start'], choices[symbol]['transcript']):
                choices[symbol] = candidate
    regions = []
    for target in targets:
        gene = choices.get(alias.get(target, target))
        if gene is None:
            regions.append(dict(gene=target, status='no_curated_primary_NM_transcript'))
            continue
        gene = dict(gene, gene=target, status='annotated')
        tss = gene['start'] if gene['strand'] == '+' else gene['end'] - 1
        promoter = [max(0, tss-2000), tss+501] if gene['strand'] == '+' else [max(0, tss-500), tss+2001]
        gene['regions'] = {'promoter': [promoter], 'gene_body': [[gene['start'], gene['end']]],
                           'peri_gene_10kb': [[max(0, gene['start']-10000), gene['start']],
                                             [gene['end'], gene['end']+10000]]}
        regions.append(gene)
    return regions


def motif_references():
    profiles = {}
    for tf, matrix_id in MOTIFS.items():
        url = f'https://jaspar.elixir.no/api/v1/matrix/{matrix_id}/?format=json'
        try:
            profile = json.loads(get_file(url, REF / f'{matrix_id}.json').read_text(encoding='utf8'))
            assert profile['matrix_id'] == matrix_id and set(profile['pfm']) == set('ACGT')
            profiles[tf] = dict(profile, source_url=url)
        except Exception as exc:
            profiles[tf] = {'matrix_id': matrix_id, 'source_url': url, 'unavailable': str(exc)}
    return profiles


def scan_motif(sequence, pfm):
    """Maximum relative PWM log-odds score on either strand; Ns never match."""
    counts = np.asarray([pfm[base] for base in 'ACGT'], dtype=float)
    pwm = np.log2((counts + 0.5) / (counts.sum(axis=0) + 2) / 0.25)
    width = pwm.shape[1]
    if len(sequence) < width:
        return 0.0
    encoded = np.full(len(sequence), 4, dtype=np.int8)
    letters = np.frombuffer(sequence.upper().encode('ascii'), dtype=np.uint8)
    for i, base in enumerate(b'ACGT'):
        encoded[letters == base] = i
    extended = np.vstack([pwm, np.full((1, width), -np.inf)])
    windows = np.lib.stride_tricks.sliding_window_view(encoded, width)
    scores = extended[windows, np.arange(width)].sum(axis=1)
    reverse = np.vstack([pwm[[3, 2, 1, 0], ::-1], np.full((1, width), -np.inf)])
    scores_reverse = reverse[windows, np.arange(width)].sum(axis=1)
    minimum, maximum = pwm.min(axis=0).sum(), pwm.max(axis=0).sum()
    best = max(scores.max(), scores_reverse.max())
    return max(0.0, float((best-minimum)/(maximum-minimum))) if np.isfinite(best) else 0.0


def prepare_chromatin():
    PROC.mkdir(parents=True, exist_ok=True)
    cache = PROC / 'atac_target_peaks.npz'
    metadata = PROC / 'atac_target_reference.json'
    if cache.exists() and metadata.exists():
        return cache, json.loads(metadata.read_text(encoding='utf8'))
    regions = reference_regions()
    profiles = motif_references()
    by_chrom = {}
    for gene in regions:
        if gene['status'] == 'annotated':
            by_chrom.setdefault(gene['chrom'], []).append(gene)
    matrix_path = RAW / 'GSE213803/GSM6594571_ATAC.txt.gz'
    selected, values, detected_total = [], [], None
    n_all, fractional = 0, False
    with gzip.open(matrix_path, 'rt') as handle:
        barcodes = handle.readline().strip().split('\t')
        assert len(barcodes) == len(set(barcodes)), 'Duplicate ATAC barcode'
        detected_total = np.zeros(len(barcodes), dtype=np.int64)
        for line in handle:
            label, text = line.rstrip().split('\t', 1)
            chrom, start, end = label.rsplit('-', 2)
            start, end = int(start), int(end)
            vector = np.fromstring(text, sep='\t', dtype=np.float32)
            assert len(vector) == len(barcodes) and np.isfinite(vector).all() and (vector >= 0).all()
            detected_total += vector > 0
            fractional |= bool(np.any(vector != np.floor(vector)))
            n_all += 1
            hits = [g['gene'] for g in by_chrom.get(chrom, [])
                    if end > g['start']-10000 and start < g['end']+10000]
            if hits:
                selected.append(dict(peak=label, chrom=chrom, start=start, end=end, genes=hits))
                values.append(vector)
    signals = np.asarray(values, dtype=np.float32)
    print(f'ATAC {n_all} total peaks; {len(selected)} target-locus peaks; {len(barcodes)} barcodes; fractional={fractional}', flush=True)
    assert len(selected) and fractional, 'Inspect source scale before changing noninteger-signal interpretation'
    windows = []
    for gene in regions:
        peaks = [p for p in selected if gene['gene'] in p['genes']]
        if peaks:
            windows.append(dict(gene=gene['gene'], chrom=gene['chrom'],
                                start=min(p['start'] for p in peaks), end=max(p['end'] for p in peaks)))
    def sequence_window(window):
        url = ('https://api.genome.ucsc.edu/getData/sequence?genome=hg38'
               f"&chrom={window['chrom']}&start={window['start']}&end={window['end']}")
        try:
            result = json.loads(get_file(url, REF / f"sequence_{window['gene']}.json").read_text(encoding='utf8'))
            assert len(result['dna']) == window['end']-window['start'], 'Reference sequence length mismatch'
            return window['gene'], dict(window, dna=result['dna'], source_url=url)
        except Exception as exc:
            return window['gene'], dict(window, unavailable=str(exc), source_url=url)
    with ThreadPoolExecutor(max_workers=4) as pool:
        sequences = dict(pool.map(sequence_window, windows))
    motif_scores = np.full((len(selected), len(MOTIFS)), np.nan, dtype=np.float32)
    for i, peak in enumerate(selected):
        reference = next((sequences[g] for g in peak['genes'] if 'dna' in sequences.get(g, {})), None)
        if reference is None:
            continue
        sequence = reference['dna'][peak['start']-reference['start']:peak['end']-reference['start']]
        assert len(sequence) == peak['end']-peak['start']
        for j, tf in enumerate(MOTIFS):
            if 'pfm' in profiles[tf]:
                motif_scores[i, j] = scan_motif(sequence, profiles[tf]['pfm'])
    info = dict(genome='hg38', source_matrix=str(matrix_path.relative_to(ROOT)),
                source_scale='author_processed_noninteger_ATAC_signal', n_all_peaks=n_all,
                n_selected_peaks=len(selected), n_atac_cells=len(barcodes), fractional_values=fractional,
                regions=regions, peaks=selected,
                motif_profiles={tf: {k: v for k, v in profile.items() if k in ('matrix_id', 'name', 'species', 'source_url', 'unavailable')}
                                for tf, profile in profiles.items()},
                sequence_status={g: {k: v for k, v in reference.items() if k != 'dna'} for g, reference in sequences.items()},
                reference_annotation_url=REFSEQ_URL,
                region_definition='Longest curated NM transcript on primary chromosome; 0-based half-open. Promoter TSS -2000/+500 bp inclusive, strand-aware; gene_body transcript span; peri_gene_10kb outside body on either side.',
                motif_definition='JASPAR pinned PFMs; 0.5 pseudocount/base; uniform background; either strand; relative log-odds >=0.90. Sequence prediction only; no occupancy/enrichment test.',
                missing_targets=[g['gene'] for g in regions if g['status'] != 'annotated'])
    np.savez_compressed(cache, signals=signals, barcodes=np.array(barcodes),
                        detected_total=detected_total, motif_scores=motif_scores)
    metadata.write_text(json.dumps(info, indent=2), encoding='utf8')
    return cache, info


def run_chromatin(rna_path=None):
    import anndata as ad
    from scipy import sparse
    cache, info = prepare_chromatin()
    data = np.load(cache)
    rna = ad.read_h5ad(rna_path or PROC / 'GSE213803.h5ad')
    barcodes = pd.Index(data['barcodes'].astype(str))
    assert rna.obs_names.is_unique and barcodes.is_unique
    common = rna.obs_names.intersection(barcodes, sort=False)
    assert len(common) == rna.n_obs, 'RNA/ATAC barcode alignment incomplete'
    rna = rna[common].copy()
    signals = data['signals'][:, barcodes.get_indexer(common)]
    peaks = info['peaks']
    scores = data['motif_scores']
    expression_cache = {}
    def expression(gene, cells):
        cache_key = (gene, tuple(cells))
        if cache_key in expression_cache:
            return expression_cache[cache_key]
        if gene not in rna.var_names:
            return np.nan, np.nan
        x = rna[cells, gene].X
        x = x.toarray().ravel() if sparse.issparse(x) else np.asarray(x).ravel()
        result = float(x.mean()), float((x > 0).mean())
        expression_cache[cache_key] = result
        return result
    groups = [('ALL', np.arange(rna.n_obs))]
    groups += [(str(group), np.flatnonzero(rna.obs['subcluster'].astype(str).values == str(group)))
               for group in sorted(rna.obs['subcluster'].astype(str).unique())]
    rows = []
    for gene in info['regions']:
        for region_name in ('promoter', 'gene_body', 'peri_gene_10kb'):
            indices = [i for i, p in enumerate(peaks) if gene.get('chrom') == p['chrom']
                       and any(p['end'] > start and p['start'] < end
                               for start, end in gene.get('regions', {}).get(region_name, []))]
            for tf in ['none', *MOTIFS]:
                motif_id = 'not_applicable' if tf == 'none' else MOTIFS[tf]
                valid = indices if tf == 'none' else [i for i in indices if np.isfinite(scores[i, list(MOTIFS).index(tf)])]
                selected = valid if tf == 'none' else [i for i in valid if scores[i, list(MOTIFS).index(tf)] >= 0.90]
                if gene['status'] != 'annotated':
                    status = gene['status']
                elif not indices:
                    status = 'no_peak_in_source_matrix'
                elif tf != 'none' and len(valid) < len(indices):
                    status = 'incomplete_reference_sequence_or_motif'
                elif not selected:
                    status = 'no_predicted_motif_hit'
                else:
                    status = 'observed'
                for group, cells in groups:
                    block = signals[np.ix_(selected, cells)]
                    gene_mean, gene_fraction = expression(gene['gene'], cells)
                    tf_mean, tf_fraction = (np.nan, np.nan) if tf == 'none' else expression(tf, cells)
                    rows.append(dict(dataset='GSE213803', tissue='Achilles_tendon', condition='Tendinopathy',
                                     subcluster=group, celltype='all' if group == 'ALL' else str(rna.obs.iloc[cells[0]]['celltype']),
                                     record_type='gene_region' if tf == 'none' else 'motif_region',
                                     gene=gene['gene'], region=region_name, tf=tf, motif_id=motif_id,
                                     motif_reference_species='not_applicable' if tf == 'none' else ';'.join(
                                         species['name'] for species in info['motif_profiles'][tf].get('species', [])) or 'unavailable',
                                     chrom=gene.get('chrom', 'unavailable'), strand=gene.get('strand', 'unavailable'),
                                     transcript=gene.get('transcript', 'unavailable'), n_cells=len(cells),
                                     region_intervals_0based=';'.join(f'{a}-{b}' for a, b in gene.get('regions', {}).get(region_name, [])) or 'unavailable',
                                     n_region_peaks=len(indices), n_sequence_scanned_peaks=len(valid), n_peaks=len(selected),
                                     accessible_cell_fraction=float((block > 0).any(axis=0).mean()) if len(selected) else np.nan,
                                     mean_processed_signal=float(block.mean()) if len(selected) else np.nan,
                                     mean_detected_peak_fraction=float((block > 0).mean()) if len(selected) else np.nan,
                                     rna_expression_mean=gene_mean, rna_detected_fraction=gene_fraction,
                                     tf_rna_expression_mean=tf_mean, tf_rna_detected_fraction=tf_fraction,
                                     status=status, pvalue=np.nan, FDR=np.nan,
                                     inference='descriptive_no_donor_replication',
                                     signal_scale=info['source_scale']))
    table = pd.DataFrame(rows)
    target = ROOT / 'results/tables/M4_GSE213803_chromatin_accessibility.tsv'
    table.to_csv(target, sep='\t', index=False, na_rep='NA')
    summary = {k: v for k, v in info.items() if k not in ('peaks', 'regions', 'sequence_status')}
    summary.update(n_matched_cells=len(common), n_rna_cells=rna.n_obs,
                   n_subclusters=len(groups)-1, output_rows=len(table),
                   n_reference_sequence_failures=sum('unavailable' in v for v in info['sequence_status'].values()),
                   motif_hit_peak_counts={tf: int((scores[:, j] >= 0.90).sum()) for j, tf in enumerate(MOTIFS)},
                   cell_detected_peak_quantiles=np.quantile(data['detected_total'], [0, .25, .5, .75, 1]).tolist(),
                   interpretation='ATAC nonzero fraction and author-processed signal; no fragment QC, differential accessibility, occupancy or causal postbiotic response claim.')
    (PROC / 'chromatin_summary.json').write_text(json.dumps(summary, indent=2), encoding='utf8')
    print(f'ATAC output {len(table)} rows; {len(common)} matched cells; {len(groups)-1} subclusters', flush=True)
    return table


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=['prepare', 'run'], nargs='?', default='run')
    args = parser.parse_args()
    prepare_chromatin() if args.stage == 'prepare' else run_chromatin()
