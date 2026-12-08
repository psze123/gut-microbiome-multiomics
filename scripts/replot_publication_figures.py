"""Re-export saved-data figures without running inference or overwriting tables."""
from pathlib import Path
import importlib.util
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
for key, value in {'TMP':'.tmp', 'TEMP':'.tmp', 'PIP_CACHE_DIR':'.cache/pip',
                   'MPLCONFIGDIR':'.cache/matplotlib'}.items():
    os.environ[key] = str(ROOT / value)
    (ROOT / value).mkdir(parents=True, exist_ok=True)
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[key] = '1'

def load(name, relative):
    path = ROOT / relative
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def main():
    import pandas as pd
    print('Fig1', flush=True)
    load('figure1','src/01_mr_mediation/plot_phase2.py').main()
    print('Fig2', flush=True)
    m = load('figure2','src/02_clinical_16s_flux/analyze_report.py')
    t = ROOT / 'results/tables'
    def read(name):
        return pd.read_csv(t / name, sep='\t')
    m.figure(read('M2_16S_sample_QC.tsv'), read('M2_differential_taxa_genus.tsv'),
             read('M2_16S_alpha_individual.tsv'), read('M2_16S_alpha_beta_summary.tsv'),
             read('M2_Aitchison_ordination.tsv'), read('M2_MICOM_differential_fluxes.tsv'),
             read('M2_cross_omics_flux_alignment.tsv'))
    print('Fig3 and Fig S1', flush=True)
    load('figure3','src/03_tendon_degenerative_bulk/plot_and_report.py').main(figures_only=True)
    print('Fig4', flush=True)
    load('figure4','src/04_singlecell_epigenome/run_m4.py').figures()
    print('Fig5', flush=True)
    load('figure5','src/05_therapeutic_lbp_screening/evidence_report.py').deliver(figures_only=True)

if __name__ == '__main__':
    main()
