# Multiomics Integration and Community Metabolic Modeling in Degenerative Rotator Cuff Tears

Analysis code, environment specifications, summary tables, publication figures, and supplemental workbook accompanying:

> **Multiomics integration and community metabolic modeling delineate gut ecological constraints and compartmentalized host targets in degenerative rotator cuff tears**

---

## Overview

This repository provides the reproducible Python 3.12 analytical and visualization pipeline integrating:

1. **Population Genetics (`src/01_mr_mediation/`)**: Bidirectional two-sample Mendelian randomization (IVW, MR-Egger, weighted median, *cis*-pQTL Wald ratio), 234 two-step mediation paths, and Wakefield ABF Bayesian colocalization across FinnGen Release 12 rotator cuff syndrome (`M13_ROTATORCUFF`; 33,117 cases, 357,549 controls), DMP, FINRISK, CLSA, SCALLOP, GTEx v8, and the eQTL Catalogue.
2. **Clinical 16S Amplicon Reanalysis & Baseline Community Modeling (`src/02_clinical_16s_flux/`)**: VSEARCH V3–V4 quality control, NCBI 16S RefSeq alignment, centered log-ratio (CLR) differential abundance, 6-oral-genus translocation covariate HC3 regression, and personalized AGORA2 (v2.01) / MICOM (v0.39.1) cooperative-tradeoff steady-state flux modeling across 114 samples in `PRJNA1512149`.
3. **Paired Shoulder Transcriptomics & External Validation (`src/03_tendon_degenerative_bulk/`)**: PyDESeq2 negative binomial models (age/sex primary and age/sex/BMI sensitivity models), KEGG pathway overrepresentation, directional concordance testing in `GSE26051` and `GSE298211`, and human `gutMGene` v2.0 target intersection across paired rotator cuff tendon (`GSE180836`) and subacromial bursa (`GSE180857`).
4. **Single-Cell & Single-Nucleus Multiome Localization (`src/04_singlecell_epigenome/`)**: Subpopulation receptor expression, expression-binned pathway module scoring (including SenMayo), snATAC promoter accessibility, and JASPAR motif scanning across 27,714 cells/nuclei (`GSE150482`, `GSE227548`, and `GSE213803`).
5. **Personalized Virtual Supplementation, Quantile Ablations & Strain Biosafety (`src/05_therapeutic_lbp_screening/`)**: Virtual 5% species knock-in and endogenous genus removal across 55 patient communities, default pFBA vs. growth-constrained LP maximal efflux optimization, baseline endogenous *Faecalibacterium* interaction modeling, 5-patient quantile pathway-knockout / dilution / dose ablations, 200,000-iteration OSQP sensitivity reruns, permutation-based metabolite signature reversal tests, and NCBI RefSeq strain genome biosafety screening.

---

## Repository Structure

| Path | Description |
| :--- | :--- |
| `configs/` | Public dataset manifest (`datasets_manifest.json`), SenMayo 125-gene human signature (`M4_SenMayo_human.txt`), and locked Python dependencies (`requirements.lock.txt`). |
| `src/00_setup/` | Environment initialization, table/figure verification utilities, and unified publication color palette (`msystems_palette.py`). |
| `src/01_mr_mediation/` | GWAS discovery screening, clumping/harmonization, two-sample MR, *IL10* *cis*-pQTL MR, two-step mediation, colocalization, and `Fig 1` plotting (`plot_phase2.py`). |
| `src/02_clinical_16s_flux/` | ENA `PRJNA1512149` 16S processing, diversity/PERMANOVA, baseline MICOM modeling, and `Fig 2` plotting (`analyze_report.py`). |
| `src/03_tendon_degenerative_bulk/` | Paired tendon/bursa PyDESeq2 modeling, external cohort concordance, and `Fig 3` plotting (`plot_and_report.py`). |
| `src/04_singlecell_epigenome/` | Scanpy HTO demultiplexing, module scoring, snATAC peak/JASPAR motif analysis (`chromatin.py`), and `Fig 4` plotting (`run_m4.py`). |
| `src/05_therapeutic_lbp_screening/` | Virtual supplementation simulations (`run_m5.py`), oral/BMI/ablation/QP sensitivity analyses (`run_sensitivity_analyses.py`), biosafety/reversal tests, and `Fig 5` plotting (`evidence_report.py`). |
| `scripts/` | Pipeline wrappers (`scripts/pipelines/`), native SVG graphical abstract generator (`scripts/manuscript/plot_graphical_abstract.py`, `figure_vector_art.py`), and supplemental Excel exporter (`scripts/export_supplementary_materials.py`). |
| `results/tables/` | Complete quantitative output tables (`.tsv` / `.parquet`) and lightweight 2D UMAP embedding cache (`M4_umap_embeddings.npz`) across all analytical tiers (`M0`–`M5`). |
| `results/figures/` | Finalized vector PDFs, editable native SVG (`Graphical_Abstract.svg`), and high-resolution PNGs (`Fig1`–`Fig5` at 300 DPI; `Graphical_Abstract` at 600 DPI). |
| `results/supplementary/` | Consolidated publication workbook `Supplemental_Tables_S1_S6.xlsx` (26 worksheets: `Readme_Index` plus `S1A`–`S6B`). |
| `LICENSE` / `CITATION.cff` | MIT open-source license (with CC0 attribution for NIH NIAID BioArt SVG assets) and structured citation metadata for GitHub/Zenodo archiving. |

---

## Computational Environment

Final pipeline runs were executed in **Python 3.12.2** (`SEED = 20261201`) with single-threaded linear algebra settings for deterministic solver behavior. Core package versions (`configs/requirements.lock.txt`):

- **Data & Statistics**: `numpy 2.5.5`, `scipy 1.18.1`, `pandas 2.3.3`, `polars 2.2.0`, `duckdb 2.0.1`, `statsmodels 0.15.0`, `pydeseq2 0.7.0`
- **Single-Cell & Multiome**: `scanpy 1.12.6`, `anndata 0.13.4`, `igraph 0.11.9`, `leidenalg 0.10.2`
- **Metabolic Modeling & Solvers**: `cobra 0.32.1`, `micom 0.39.1`, `optlang 1.9.1`, `osqp 1.1.3`, `highspy 1.16.0`
- **Visualization & Export**: `matplotlib 3.11.2`, `Pillow 13.0.0`, `rdkit 2026.9.3`, `resvg-py 0.5.0`, `pymupdf 2.2`, `skia-pathops 0.9.2`, `playwright 1.65.3` (with local Chrome/Chromium and Arial fonts for `Graphical_Abstract`), `openpyxl 3.1.5`
- **External Amplicon Tool**: `VSEARCH 2.30.4`

### Setup (Windows PowerShell)

```powershell
python -m venv .venv
.\.venv\Scripts\pip install -r configs\requirements.lock.txt

$env:OMP_NUM_THREADS = "1"
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:NUMEXPR_NUM_THREADS = "1"
```

---

## Reproducing Figures and Supplemental Tables

All publication figures (`Fig 1`–`Fig 5` and `Graphical Abstract`) and `Supplemental_Tables_S1_S6.xlsx` can be regenerated directly from the archived summary tables in `results/tables/`:

```powershell
$py = ".\.venv\Scripts\python.exe"

# Regenerate all main figures (Fig 1–Fig 5) in one batch from archived summary tables
& $py scripts\replot_publication_figures.py

# Or regenerate individual figures:
# Fig 1: MR, mediation, and Bayesian colocalization
& $py src\01_mr_mediation\plot_phase2.py

# Fig 2: Clinical 16S and baseline MICOM exchange fluxes
& $py -c "import sys; sys.path.insert(0, 'src/02_clinical_16s_flux'); import analyze_report; analyze_report.figure_from_tables()"

# Fig 3: Paired tendon/bursa transcriptomics and external validation
& $py -c "import sys; sys.path.insert(0, 'src/03_tendon_degenerative_bulk'); import plot_and_report; plot_and_report.main(figures_only=True)"

# Fig 4: Single-cell & snRNA/ATAC multiome localization (uses archived M4_umap_embeddings.npz fallback when .h5ad caches are absent)
& $py src\04_singlecell_epigenome\run_m4.py figures

# Fig 5: Personalized virtual supplementation, ablations, reversal, and biosafety
& $py -c "import sys; sys.path.insert(0, 'src/05_therapeutic_lbp_screening'); import evidence_report; evidence_report.deliver(figures_only=True)"

# Graphical Abstract (editable SVG -> vector PDF + 600 DPI PNG; requires Chrome/Chromium + Arial fonts)
& $py scripts\manuscript\plot_graphical_abstract.py

# Supplemental Tables S1–S6 Excel workbook
& $py scripts\export_supplementary_materials.py
```

To rerun full upstream data retrieval and modeling stages from raw public repositories, see the stage entry scripts in `scripts/pipelines/` (`run_m0_m3.ps1`, `run_m1_coloc.ps1`, `run_m2.ps1`, `run_m4.ps1`, `run_m5.ps1`).

