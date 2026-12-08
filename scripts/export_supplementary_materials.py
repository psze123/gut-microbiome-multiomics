"""Export consolidated supplemental workbook Supplemental_Tables_S1_S6.xlsx from summary tables."""
from pathlib import Path
import csv
import os
import re
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'results/tables'
DEST = ROOT / 'results/supplementary'
for key, folder in {'TMP': '.tmp', 'TEMP': '.tmp', 'PIP_CACHE_DIR': '.cache/pip',
                    'MPLCONFIGDIR': '.cache/matplotlib'}.items():
    os.environ[key] = str(ROOT / folder)
    (ROOT / folder).mkdir(parents=True, exist_ok=True)

PREFIXES = {
    'M0_': 'cohort_',
    'M1_': 'genetic_',
    'M2_': 'clinical_',
    'M3_': 'transcriptome_',
    'M4_': 'singlecell_',
    'M5_': 'intervention_',
}
TIERS = {
    'Tier 1': 'FDR < 0.05',
    'Tier 2': 'Nominal (P < 0.05)',
    'Tier 1_screen_only': 'FDR < 0.05; discovery screen only',
    'Tier 2_screen_only': 'Nominal (P < 0.05); discovery screen only',
    'heterogeneous_discordant_sign': 'Discordant mean/median sign',
}
DISPLAY_LABELS = {
    'marker_supported_cluster_program_not_functional_validation': 'Marker-supported expression program',
    'annotation_screen_only_not_sequence_based_clearance': 'RefSeq CDS annotation screen',
    'literature_curated_not_LINCS': 'Curated human literature signature',
    'prespecified_mechanistic_hypothesis_not_experiment': 'Prespecified pathway gene set',
    'taxon_pangenome_not_strain': 'AGORA2 species pan-model',
    'functional_benchmark_not_cohort_depletion': 'Butyrogenic guild benchmark',
}
EMPTY_TOKENS = {'', 'NA', 'NaN', 'nan', 'None'}
NUMBER = re.compile(r'^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$')
UNMAPPED_LABEL_RE = re.compile(r'M[0-5]_|Tier [12]|heterogeneous_discordant_sign')

S5D_COLS = [
    'sample_id',
    'faecalibacterium_stratum',
    'baseline_faecalibacterium_relab',
    'baseline_faecalibacterium_clr',
    'arm',
    'dose',
    'background_scale',
    'arm_implementation',
    'status',
    'qp_status',
    'qp_iterations',
    'qp_primal_residual',
    'pfba_status',
    'but_m_lp_status',
    'community_growth',
    'ki_growth',
    'baseline_but_m_net_flux',
    'but_m_net_flux',
    'baseline_but_m_max_export',
    'but_m_max_export',
    'delta_but_m_max_export',
    'net_gain_over_matching_dilution_sham',
    'net_gain_over_but_KO',
    'abundance_scaled_exchange_bound',
]

S5E_COLS = [
    'sample_id',
    'arm',
    'dose',
    'selection_quantile',
    'original_condition_status',
    'original_qp_status',
    'original_qp_iterations',
    'original_qp_primal_residual',
    'original_qp_dual_residual',
    'original_community_growth',
    'original_but_m_net_flux',
    'original_but_m_max_export',
    'original_delta_but_m_max_export',
    'status',
    'qp_status',
    'qp_iterations',
    'qp_primal_residual',
    'qp_dual_residual',
    'community_growth',
    'but_m_net_flux',
    'but_m_max_export',
    'delta_but_m_max_export',
    'difference_but_m_net_flux',
    'difference_but_m_max_export',
    'difference_delta_but_m_max_export',
]


def format_display_label(value):
    if value is None:
        return ''
    s = str(value)
    if s in DISPLAY_LABELS:
        return DISPLAY_LABELS[s]
    if s in TIERS:
        s = TIERS[s]
    else:
        s = s.replace('Tier 1_screen_only', TIERS['Tier 1_screen_only'])
        s = s.replace('Tier 2_screen_only', TIERS['Tier 2_screen_only'])
        s = s.replace('Tier 1', TIERS['Tier 1'])
        s = s.replace('Tier 2', TIERS['Tier 2'])
        s = s.replace('heterogeneous_discordant_sign', TIERS['heterogeneous_discordant_sign'])
    for old, new in PREFIXES.items():
        s = s.replace(old, new)
    return s


def read_tsv(filename, drop_cols=()):
    with (SOURCE / filename).open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        headers = [format_display_label(f) for f in reader.fieldnames if f not in drop_cols]
        rows = [{format_display_label(k): format_display_label(v) for k, v in row.items() if k not in drop_cols} for row in reader]
    return headers, rows


def drop_empty_columns(headers, rows):
    kept = []
    for h in headers:
        if any(row.get(h, '').strip() not in EMPTY_TOKENS for row in rows):
            kept.append(h)
    cleaned_rows = [{h: row.get(h, '') for h in kept} for row in rows]
    return kept, cleaned_rows


def select_columns(headers, rows, wanted):
    missing = [c for c in wanted if c not in headers]
    assert not missing, f'Missing expected columns: {missing}'
    trimmed = [{c: row.get(c, '') for c in wanted} for row in rows]
    return drop_empty_columns(wanted, trimmed)


def build_s1b():
    h_fwd, r_fwd = read_tsv('M1_MR_full_sensitivity.tsv')
    h_cis, r_cis = read_tsv('M1_IL10_cis_MR.tsv')
    headers = ['analysis_module'] + h_fwd
    out = []
    for row in r_fwd:
        rec = {'analysis_module': 'forward_MR'}
        rec.update(row)
        out.append(rec)
    for row in r_cis:
        rec = {h: '' for h in headers}
        rec['analysis_module'] = 'IL10_cis_pQTL_MR'
        rec['cohort'] = 'SCALLOP_cis_pQTL'
        rec['trait'] = f"{row.get('gene', 'IL10')} (cis-pQTL; +/-500 kb)"
        rec['selection'] = f"cis_pQTL_P<{row.get('instrument_p', '5e-08')}"
        for k, v in row.items():
            if k in headers:
                rec[k] = v
        out.append(rec)
    return drop_empty_columns(headers, out)


def build_s2a():
    h_stat, r_stat = read_tsv('M2_sample_status.tsv')
    h_qc, r_qc = read_tsv('M2_16S_sample_QC.tsv')
    qc_by_id = {row['sample_id']: row for row in r_qc}
    extra_cols = [c for c in h_qc if c not in h_stat]
    headers = h_stat + extra_cols
    out = []
    for row in r_stat:
        sid = row['sample_id']
        qrow = qc_by_id.get(sid)
        if qrow is not None:
            assert qrow.get('group') == row.get('group'), f'Group mismatch for {sid}'
            assert qrow.get('run_accession') == row.get('run_accession'), f'Run mismatch for {sid}'
        rec = dict(row)
        for c in extra_cols:
            rec[c] = qrow.get(c, '') if qrow else ''
        out.append(rec)
    return drop_empty_columns(headers, out)


def build_s2c():
    h_gen, r_gen = read_tsv('M2_differential_taxa_genus.tsv')
    h_sp, r_sp = read_tsv('M2_differential_taxa_species_approx.tsv')
    assert h_gen == h_sp, 'Genus and species differential taxa columns differ'
    headers = ['taxonomic_level'] + h_gen
    out = []
    for row in r_gen:
        rec = {'taxonomic_level': 'genus'}
        rec.update(row)
        out.append(rec)
    for row in r_sp:
        rec = {'taxonomic_level': 'species_approx'}
        rec.update(row)
        out.append(rec)
    return drop_empty_columns(headers, out)


def load_single(filename, wanted_cols=None, drop_cols=()):
    headers, rows = read_tsv(filename, drop_cols=drop_cols)
    if wanted_cols is not None:
        return select_columns(headers, rows, wanted_cols)
    return drop_empty_columns(headers, rows)


def excel_value(value):
    if value is None or value == '':
        return None
    if NUMBER.fullmatch(value):
        if re.fullmatch(r'[+-]?\d+', value):
            if len(value.lstrip('+-')) > 15 or (value.startswith('0') and len(value) > 1):
                return value
            return int(value)
        number = float(value)
        if number == float('inf') or number == float('-inf'):
            return value
        return number
    return value


def style_sheet(ws):
    ws.freeze_panes = 'B2'
    ws.auto_filter.ref = ws.dimensions
    for cell in ws[1]:
        cell.font = Font(name='Arial', bold=True, color='FFFFFF', size=10)
        cell.fill = PatternFill('solid', fgColor='285B6C')
        cell.alignment = Alignment(wrap_text=True, vertical='center')
    ws.row_dimensions[1].height = 42
    for col in range(1, ws.max_column + 1):
        values = [str(ws.cell(row, col).value or '') for row in range(1, min(ws.max_row, 100) + 1)]
        ws.column_dimensions[get_column_letter(col)].width = min(46, max(13, max(map(len, values)) + 2))
    for row in ws.iter_rows(min_row=2):
        for cell in row:
            cell.font = Font(name='Arial', size=10)
            cell.alignment = Alignment(vertical='top')
            if isinstance(cell.value, float):
                cell.number_format = '0.##########' if abs(cell.value) >= 0.001 or cell.value == 0 else '0.000E+00'
            if cell.data_type == 'f':
                cell.data_type = 's'


SHEETS = [
    # Table S1: Genetic causal inference (Fig. 1)
    ('Table S1', 'S1A_GWAS_Screen', 'Stage 1 GWAS Catalog screen across 2,376 traits',
     lambda: load_single('M1_MR_discovery_screen.tsv'),
     'GWAS Catalog discovery screen across DMP, FINRISK, CLSA, and SCALLOP cohorts.'),
    ('Table S1', 'S1B_Forward_Cis_MR', 'Forward two-sample MR (31 traits) and IL10 cis-pQTL MR',
     build_s1b,
     'IVW, MR-Egger, weighted median, Cochran Q, Steiger directionality, and IL10 cis-pQTL Wald ratio.'),
    ('Table S1', 'S1C_Reverse_MR', 'Reverse MR (rotator cuff syndrome on 31 traits)',
     lambda: load_single('M1_reverse_MR.tsv'),
     'Bidirectional check using genome-wide significant rotator cuff loci as exposure.'),
    ('Table S1', 'S1D_Mediation', 'Two-step mediation across 234 microbe-metabolite paths',
     lambda: load_single('M1_mediation_results.tsv'),
     'Delta-method indirect effects across 13 microbial features and 18 circulating molecules.'),
    ('Table S1', 'S1E_Colocalization', 'Wakefield ABF regional colocalization (+/-500 kb)',
     lambda: load_single('M3_coloc_results.tsv'),
     'Posterior probabilities (PP.H0-PP.H4) across GTEx/eQTL Catalogue tissues and plasma IL-10 pQTL.'),
    # Table S2: Clinical 16S and baseline metabolic modeling (Fig. 2)
    ('Table S2', 'S2A_16S_Sample_QC', 'PRJNA1512149 sample archive status and 16S read QC',
     build_s2a,
     'Left join of all 121 registered ENA samples with VSEARCH QC metrics for 114 available FASTQ pairs.'),
    ('Table S2', 'S2B_Diversity_Summary', 'Alpha and beta diversity summary (114 samples)',
     lambda: load_single('M2_16S_alpha_beta_summary.tsv'),
     'Welch alpha diversity comparisons and 9,999-permutation PERMANOVA on Aitchison/Bray-Curtis distances.'),
    ('Table S2', 'S2C_Differential_Taxa', 'Genus and nearest-species CLR differential abundance',
     build_s2c,
     'Cataloged genus (408; 141 tested after prevalence/count filter) and nearest-species (769; 223 tested) CLR Welch t-tests and BH FDR.'),
    ('Table S2', 'S2D_Oral_Confounding', 'Oral microbiota translocation covariate regression',
     lambda: load_single('M2_oral_confounding_sensitivity.tsv'),
     'HC3 robust regression comparing unadjusted vs. 6-oral-genus covariate-adjusted CLR effects.'),
    ('Table S2', 'S2E_MICOM_Coverage', 'Baseline MICOM taxonomic coverage across 114 models',
     lambda: load_single('M2_MICOM_model_coverage.tsv'),
     'Mapped AGORA2 genus abundance coverage per sample under Western diet.'),
    ('Table S2', 'S2F_Baseline_Fluxes', 'Baseline MICOM steady-state net exchange fluxes',
     lambda: load_single('M2_MICOM_differential_fluxes.tsv'),
     'All 829 cataloged baseline community exchange reactions (201 with finite net-flux test P values above solver resolution).'),
    # Table S3: Paired cuff transcriptomics (Fig. 3 & Table 1)
    ('Table S3', 'S3A_Transcriptome_Candidates', 'Prioritized cuff candidates (gutMGene & prespecified pathways)',
     lambda: load_single('M3_dRCT_GREG_hubs.tsv', drop_cols=('not_yet_established',)),
     '24 tissue-candidate entries (23 unique genes) across GSE180836 tendon (13) and GSE180857 bursa (11): 21 human gutMGene links plus 3 prespecified pathway genes.'),
    ('Table S3', 'S3B_BMI_Sensitivity', 'Primary vs. BMI-adjusted differential expression',
     lambda: load_single('M3_BMI_sensitivity_comparison.tsv'),
     'Covariate sensitivity comparing age+sex vs. age+sex+BMI PyDESeq2 models in tendon and bursa.'),
    ('Table S3', 'S3C_Pathway_Enrichment', 'KEGG pathway overrepresentation results',
     lambda: load_single('M3_pathway_enrichment.tsv'),
     'One-sided hypergeometric enrichment for up- and downregulated candidates in tendon and bursa.'),
    ('Table S3', 'S3D_External_Concordance', 'External directional concordance summary by tissue',
     lambda: load_single('M3_external_concordance_by_tissue.tsv'),
     'Exact binomial concordance tests in GSE26051 and GSE298211 for primary and BMI models.'),
    # Table S4: Single-cell and multiome atlases (Fig. 4)
    ('Table S4', 'S4A_CellType_Summary', 'Subcluster cell counts across three human atlases',
     lambda: load_single('M4_singlecell_celltype_summary.tsv'),
     'Donor and cell/nucleus distributions across GSE150482, GSE227548, and GSE213803.'),
    ('Table S4', 'S4B_Subcluster_Scores', 'Target gene detection rates and pathway module scores',
     lambda: load_single('M4_target_pathway_subcluster_scores.tsv'),
     'Detection fractions, normalized expression, and expression-bin matched pathway module z-scores.'),
    ('Table S4', 'S4C_Chromatin_Motifs', 'Multiome ATAC promoter accessibility and JASPAR motifs',
     lambda: load_single('M4_GSE213803_chromatin_accessibility.tsv'),
     'Peak-to-gene annotations, accessible nuclei fractions, and JASPAR motif hits in GSE213803.'),
    # Table S5: Personalized virtual interventions and ablations (Fig. 5B-E, G-H & Table 2)
    ('Table S5', 'S5A_Engraftment', 'Predicted engraftment rates across 55 patient models',
     lambda: load_single('M5_engraftment_summary.tsv'),
     'Growth rate distributions and engraftment fractions (>1e-4 h-1) for 7 virtual regimens.'),
    ('Table S5', 'S5B_Paired_Interventions', 'Paired flux, capacity, and pathobiont growth effects',
     lambda: load_single('M5_paired_intervention_statistics.tsv'),
     'Paired Wilcoxon signed-rank and paired t-test statistics across 55 dRCT community models.'),
    ('Table S5', 'S5C_Faecalibact_Interaction', 'Baseline endogenous Faecalibacterium interaction',
     lambda: load_single('M5_baseline_faecalibacterium_interaction.tsv'),
     'HC3 regression, tertile stratification, and patient-clustered cross-species interaction models.'),
    ('Table S5', 'S5D_Quantile_Ablations', 'Quantile dose, knockout, and pure dilution ablations',
     lambda: load_single('M5_identifiability_ablation_controls.tsv', S5D_COLS),
     'Butyrate net flux, LP maximal capacity, and dilution/knockout-adjusted net gains across 5 quantile patients x 8 conditions.'),
    ('Table S5', 'S5E_QP_Convergence', 'Extended QP iteration sensitivity reruns (20 conditions)',
     lambda: load_single('M5_QP_convergence_sensitivity.tsv', S5E_COLS),
     'Comparison of main batch (20,000 iterations) vs. extended reruns (200,000 iterations with polishing), including paired butyrate capacity deltas.'),
    # Table S6: Transcriptomic reversal and strain biosafety (Fig. 5A, F)
    ('Table S6', 'S6A_Transcriptome_Reversal', 'Metabolite gene set connectivity reversal tests',
     lambda: load_single('M5_postbiotic_transcriptome_reversal.tsv'),
     'Signed Kolmogorov-Smirnov scores and 10,000-permutation empirical P/FDR across 3 cuff cohorts.'),
    ('Table S6', 'S6B_Genome_Biosafety', 'NCBI RefSeq enzyme, resistance, and MGE screening',
     lambda: load_single('M5_strain_genome_biosafety.tsv'),
     'Butyrate, indole, thiamine, antimicrobial resistance, hemolysin, and 10 kb MGE annotations for 6 strains.'),
]


def clean_dest():
    DEST.mkdir(parents=True, exist_ok=True)
    for item in list(DEST.iterdir()):
        if item.is_file():
            item.unlink()


def main():
    clean_dest()
    book = Workbook()
    index = book.active
    index.title = 'Readme_Index'
    index.append(['Table Group', 'Worksheet Name', 'Module Description', 'Rows', 'Columns', 'Notes'])

    expected_sheets = ['Readme_Index']
    for group, sheet_name, desc, loader, note in SHEETS:
        assert len(sheet_name) <= 31, f'Sheet name > 31 chars: {sheet_name}'
        headers, rows = loader()
        assert len(rows) > 0, f'Empty sheet: {sheet_name}'
        assert len(headers) <= 50, f'Too many columns ({len(headers)} > 50) in {sheet_name}'
        for h in headers:
            assert any(r.get(h, '').strip() not in EMPTY_TOKENS for r in rows), f'All-empty col {h} in {sheet_name}'

        ws = book.create_sheet(sheet_name)
        ws.append(headers)
        for row in rows:
            ws.append([excel_value(row.get(h, '')) for h in headers])
        style_sheet(ws)
        expected_sheets.append(sheet_name)
        index.append([group, sheet_name, desc, len(rows), len(headers), note])

    index.append(['Conventions', 'Labels', 'Standardized significance and direction labels', None, None,
                  'FDR < 0.05; Nominal (P < 0.05); Discordant mean/median sign.'])
    index.append(['Abbreviations', 'Units & terms', 'Key abbreviations used across worksheets', None, None,
                  'dRCT: degenerative rotator cuff tear; MR: Mendelian randomization; IVW: inverse variance weighted; '
                  'CLR: centered log-ratio; pFBA: parsimonious flux balance analysis; LP/QP: linear/quadratic programming; '
                  'MGE: mobile genetic element; flux/capacity unit: mmol/[gDW*h].'])
    style_sheet(index)

    out_path = DEST / 'Supplemental_Tables_S1_S6.xlsx'
    book.save(out_path)

    # Verify non-empty worksheets and standardized display labels
    wb = load_workbook(out_path, read_only=True, data_only=False)
    assert wb.sheetnames == expected_sheets, f'Sheet mismatch: {wb.sheetnames}'
    for sname in expected_sheets[1:]:
        ws = wb[sname]
        assert ws.max_row > 1, f'Sheet {sname} has <= 1 row'
        assert ws.max_column <= 50, f'Sheet {sname} exceeds 50 columns ({ws.max_column})'
        non_empty_col = [False] * ws.max_column
        for r_idx, row in enumerate(ws.iter_rows(values_only=True)):
            for c_idx, val in enumerate(row):
                if val is not None:
                    s = str(val).strip()
                    if r_idx > 0 and s not in EMPTY_TOKENS:
                        non_empty_col[c_idx] = True
                    assert not UNMAPPED_LABEL_RE.search(s), f'Unmapped shorthand label in {sname} R{r_idx+1}C{c_idx+1}: {s}'
        assert all(non_empty_col), f'Empty column detected in {sname}'
    wb.close()

    remaining = sorted(p.name for p in DEST.iterdir())
    assert remaining == ['Supplemental_Tables_S1_S6.xlsx'], f'Unexpected files in {DEST}: {remaining}'
    print(f'PASS: {out_path.name} ({out_path.stat().st_size:,} bytes, {len(expected_sheets)} sheets)')
    for group, sheet_name, _, _, _ in SHEETS:
        ws = load_workbook(out_path, read_only=True)[sheet_name]
        print(f'  {group:8s} | {sheet_name:30s} | {ws.max_row - 1:5d} rows x {ws.max_column:2d} cols')


if __name__ == '__main__':
    main()
