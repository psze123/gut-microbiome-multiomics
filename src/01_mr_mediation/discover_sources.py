"""Filter public study/association metadata and retrieve primary methodological sources."""
import concurrent.futures as cf
import json
import sys
import zipfile
from pathlib import Path
from urllib.parse import quote
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'src/00_setup'))
from init_env_and_probe import fetch

RANGES = {'DMP': (90027446, 90027857), 'FINRISK': (90032172, 90032644),
          'CLSA': (90199621, 90201020), 'Zhao': (90274758, 90274848)}

def cohort(s):
    n = pd.to_numeric(s.str.extract(r'GCST(\d+)', expand=False), errors='coerce')
    out = pd.Series('', index=s.index)
    for name, (a, b) in RANGES.items():
        out.loc[n.between(a, b)] = name
    return out

def main():
    raw = ROOT / 'data/raw/m1'
    out = ROOT / 'data/processed/m1'
    with zipfile.ZipFile(raw / 'catalog_associations.zip') as z:
        chunks = []
        for d in pd.read_csv(z.open(z.namelist()[0]), sep='\t', dtype=str, chunksize=100000):
            d['cohort'] = cohort(d['STUDY ACCESSION'])
            chunks.append(d.loc[d.cohort.ne('')])
        d = pd.concat(chunks, ignore_index=True)
        d.to_csv(out / 'catalog_associations_selected.tsv', sep='\t', index=False)
        print('ASSOCIATIONS', d.groupby('cohort').agg(rows=('cohort','size'),traits=('STUDY ACCESSION','nunique')).to_string(), flush=True)
        print(d.groupby('cohort').head(2)[['cohort','STUDY ACCESSION','DISEASE/TRAIT','STRONGEST SNP-RISK ALLELE','OR or BETA','95% CI (TEXT)']].to_string(index=False), flush=True)
    if (raw / 'catalog_studies.tsv').exists():
        chunks=[]
        for d in pd.read_csv(raw/'catalog_studies.tsv',sep='\t',dtype=str,chunksize=100000):
            d['cohort']=cohort(d['STUDY ACCESSION'])
            chunks.append(d.loc[d.cohort.ne('')])
        d=pd.concat(chunks,ignore_index=True)
        d.to_csv(out/'catalog_studies_selected.tsv',sep='\t',index=False)
        print('STUDIES', d.groupby('cohort').size().to_dict(),d.columns.tolist(),flush=True)

if __name__ == '__main__':
    main()
