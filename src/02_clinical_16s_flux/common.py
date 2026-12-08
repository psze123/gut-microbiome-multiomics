"""Shared directory paths and resumable download utilities for clinical 16S and MICOM analyses."""
from pathlib import Path
import hashlib
import json
import os
import time
import requests
import subprocess

for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / 'data/raw/m2'
OUT = ROOT / 'data/processed/m2'
TABLES = ROOT / 'results/tables'
SEED = 20261201
for key, sub in {'PIP_CACHE_DIR':'.cache/pip', 'TMP':'.tmp', 'TEMP':'.tmp',
                 'MPLCONFIGDIR':'.cache/matplotlib', 'NUMBA_CACHE_DIR':'.cache/numba'}.items():
    os.environ[key] = str(ROOT / sub)
for p in (RAW, OUT, TABLES, ROOT / '.tmp'):
    p.mkdir(parents=True, exist_ok=True)

def digest(path, kind='sha256'):
    h = hashlib.new(kind)
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''):
            h.update(b)
    return h.hexdigest()

def log(event):
    event['utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    with open(ROOT / '.tmp/M2_events.jsonl', 'a', encoding='utf8') as f:
        f.write(json.dumps(event, ensure_ascii=False) + '\n')

def download(url, dest, md5=None):
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    stamp = dest.with_suffix(dest.suffix + '.sha256.json')
    if dest.exists() and stamp.exists():
        meta = json.loads(stamp.read_text())
        if digest(dest) == meta['sha256'] and (md5 is None or digest(dest, 'md5') == md5):
            return dest
    part = dest.with_suffix(dest.suffix + '.part')
    for attempt in range(2):
        offset = part.stat().st_size if part.exists() else 0
        request_url = url + '?download=1' if attempt and 'ftp.sra.ebi.ac.uk/' in url and '?' not in url else url
        try:
            if 'ftp.sra.ebi.ac.uk/' in url:
                # Fall back to OS TLS via curl when OpenSSL encounters unexpected EOF.
                command=['curl.exe','--silent','--show-error','--fail','--location',
                    '--connect-timeout','30','--max-time','240','--output',str(part),
                    '--write-out','%{http_code}']
                if offset:command+=['--continue-at','-']
                result=subprocess.run([*command,request_url],capture_output=True,text=True)
                if result.returncode:
                    if result.returncode in (33,36):part.unlink(missing_ok=True)
                    raise RuntimeError(f'curl HTTP {result.stdout.strip()}: {result.stderr.strip()}')
            else:
                with requests.get(request_url, headers={'Range':f'bytes={offset}-'} if offset else {},
                              stream=True, timeout=(30,90)) as r:
                    if r.status_code>=400:log({'url':url, 'http_status':r.status_code})
                    r.raise_for_status()
                    with open(part, 'ab' if offset and r.status_code == 206 else 'wb') as f:
                        for b in r.iter_content(1024*1024):
                            f.write(b)
            if md5 and digest(part, 'md5') != md5:
                part.unlink()
                raise ValueError('ENA MD5 mismatch: ' + dest.name)
            part.replace(dest)
            stamp.write_text(json.dumps({'url':url,'sha256':digest(dest),
                                         'md5':digest(dest,'md5'),'bytes':dest.stat().st_size}), encoding='utf8')
            return dest
        except Exception as exc:
            log({'url':url,'error':str(exc),'attempt':attempt+1})
            if attempt:
                raise

