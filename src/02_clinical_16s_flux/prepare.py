from common import *
from concurrent.futures import ThreadPoolExecutor
import gzip
import zipfile
import pandas as pd

def exchange_dictionary():
    """Read actual exchange identities directly from the downloaded model archive."""
    metabolites={}
    with zipfile.ZipFile(RAW/'agora201_refseq216_genus_1.qza') as z:
        for name in z.namelist():
            if '/data/' not in name or not name.endswith('.json'):continue
            model=json.loads(z.read(name))
            external={next(iter(r['metabolites'])) for r in model['reactions']
                      if len(r['metabolites'])==1 and next(iter(r['metabolites'])).endswith('[e]')}
            for m in model['metabolites']:
                if m['id'] in external:
                    metabolites[m['id']]={k:m.get(k,'') for k in ['id','name','formula']}
    pd.DataFrame(metabolites.values()).sort_values('id').to_csv(
        OUT/'AGORA2_exchange_metabolite_dictionary.tsv',sep='\t',index=False)

def main():
    assets = {
        'bacteria.16SrRNA.fna.gz':'https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz',
        'agora201_refseq216_genus_1.qza':'https://zenodo.org/api/records/7739096/files/agora201_refseq216_genus_1.qza/content',
        'western_diet_gut.qza':'https://zenodo.org/api/records/3755182/files/western_diet_gut.qza/content',
        'vsearch-2.30.4-win-x86_64.zip':'https://github.com/torognes/vsearch/releases/download/v2.30.4/vsearch-2.30.4-win-x86_64.zip',
        'SAMN62377618.xml':'https://www.ebi.ac.uk/ena/browser/api/xml/SAMN62377618',
        'PMC6977071.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6977071/fullTextXML',
        'PMC10497413.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10497413/fullTextXML',
        'PMC13522621.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13522621/fullTextXML',
    }
    def one(kv):
        name,url=kv
        try:
            p=download(url, RAW/name)
            print(name,p.stat().st_size,flush=True)
        except Exception as e:
            print(name,repr(e),flush=True)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(one, assets.items()))
    zpath=RAW/'vsearch-2.30.4-win-x86_64.zip'
    if zpath.exists():
        with zipfile.ZipFile(zpath) as z:
            for name in z.namelist():
                if name.endswith('.exe') or name.endswith('.dll'):
                    target=RAW/'tools'/Path(name).name
                    target.parent.mkdir(exist_ok=True)
                    target.write_bytes(z.read(name))
    ref=RAW/'bacteria.16SrRNA.fna.gz'
    if ref.exists():
        from Bio import SeqIO
        rows=[]
        with gzip.open(ref,'rt') as f, open(RAW/'refseq16s.fasta','w') as out:
            for record in SeqIO.parse(f,'fasta'):
                words=record.description.split()
                genus=words[1].strip('[]')
                species=genus+' '+words[2]
                rows.append({'reference':record.id,'genus':genus,'species':species,'description':record.description})
                out.write('>'+record.id+'\n'+str(record.seq).upper()+'\n')
        pd.DataFrame(rows).to_csv(OUT/'reference_taxonomy.tsv',sep='\t',index=False)
    manifest=pd.read_csv(ROOT/'data/raw/clinical_16s_PRJNA1512149/ena_run_manifest.tsv',sep='\t')
    assert len(manifest)==121 and manifest.sample_alias.nunique()==121
    exchange_dictionary()
    # Reads are retrieved only for unfinished samples by process_16s.py.

if __name__=='__main__':
    main()
