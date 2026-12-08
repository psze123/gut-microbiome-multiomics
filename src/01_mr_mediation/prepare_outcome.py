"""Stream FinnGen R12 summary statistics into an indexed DuckDB database."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'00_setup'))
from init_env_and_probe import ROOT, sha256, record
import subprocess,json,gzip
import duckdb

def main():
    url='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_M13_ROTATORCUFF.gz'
    raw=ROOT/'data/raw/m1/finngen_R12_M13_ROTATORCUFF.gz'
    dest=ROOT/'data/processed/m1/outcome.duckdb'
    checkpoint=ROOT/'reports/m1/outcome_checkpoint.json'
    if dest.exists() and checkpoint.exists():
        print('Completed outcome checkpoint',checkpoint.read_text());return
    if not raw.exists():
        part=Path(str(raw)+'.part')
        run=subprocess.run(['curl.exe','--location','--fail','--retry','1','--connect-timeout','30','--max-time','2400','--max-filesize','900000000','--continue-at','-','--output',str(part),'--write-out','%{http_code}',url],capture_output=True,text=True)
        record({'url':url,'status':run.stdout,'exit_code':run.returncode,'error':run.stderr[-500:] if run.returncode else ''})
        if run.returncode:raise RuntimeError('FinnGen download failed; .part retained for resumption')
        part.replace(raw)
    digest=sha256(raw)
    with gzip.open(raw,'rt') as f: print('HEADER',f.readline(),flush=True)
    con=duckdb.connect(str(dest));con.execute("SET memory_limit='2GB'");con.execute('SET threads=2')
    con.execute("SET temp_directory='"+str(ROOT/'.tmp/duckdb').replace('\\','/')+"'")
    con.execute('DROP TABLE IF EXISTS outcome')
    con.execute('''CREATE TABLE outcome AS SELECT CAST("#chrom" AS SMALLINT) chrom, CAST(pos AS INTEGER) pos,
        ref,alt,rsids,CAST(beta AS DOUBLE) beta,CAST(sebeta AS DOUBLE) se,CAST(pval AS DOUBLE) p,
        CAST(af_alt AS DOUBLE) eaf FROM read_csv(?,delim='\t',header=true,compression='gzip',sample_size=100000)
        ORDER BY chrom,pos''',[str(raw)])
    stats=con.execute('SELECT count(*),count(distinct (chrom,pos,ref,alt)),min(p),max(p),min(se) FROM outcome').fetchone()
    assert stats[0]==stats[1] and stats[2]>=0 and stats[3]<=1 and stats[4]>0
    con.execute('CREATE INDEX position_idx ON outcome(chrom,pos)')
    con.execute('CREATE INDEX rsid_idx ON outcome(rsids)')
    sig=con.execute('SELECT * FROM outcome WHERE p < 5e-8 ORDER BY p').df()
    sig.to_csv(ROOT/'data/processed/m1/outcome_significant_unclumped.tsv',sep='\t',index=False)
    con.execute('CHECKPOINT');con.close()
    checkpoint.write_text(json.dumps({'url':url,'source_sha256':digest,'rows':stats[0],'genome_wide_significant_rows':len(sig),'database_bytes':dest.stat().st_size,'build':'GRCh38','effect_allele':'alt','phenotype_limit':'M13_ROTATORCUFF includes rotator cuff syndrome, not isolated degenerative tears'},indent=2))
    # Remove temporary compressed archive after indexing into DuckDB.
    raw.unlink()
    print(checkpoint.read_text(),flush=True)

if __name__=='__main__':main()
