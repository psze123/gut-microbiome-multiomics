"""Checksummed retrieval and metadata parsing for public reference datasets."""
from __future__ import annotations
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import sys
import subprocess
import time
import urllib.request
import urllib.error
import urllib.parse
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parents[2]
SEED = 20261201
for key, val in {"PIP_CACHE_DIR": ".cache/pip", "TMP": ".tmp", "TEMP": ".tmp", "MPLCONFIGDIR": ".cache/matplotlib", "NUMBA_CACHE_DIR": ".cache/numba"}.items():
    os.environ[key] = str(ROOT / val)
    (ROOT / val).mkdir(parents=True, exist_ok=True)
LOG = ROOT / ".tmp/http_requests.jsonl"

def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def record(row):
    row["utc"] = datetime.now(timezone.utc).isoformat()
    with LOG.open("a", encoding="utf-8") as f:
        f.write(json.dumps(row, ensure_ascii=False) + "\n")
    print(json.dumps(row, ensure_ascii=True), flush=True)

def fetch(url, relative, limit=100_000_000):
    """Resume completed files only after verifying stored SHA256; atomic finalization."""
    path = ROOT / relative
    side = Path(str(path) + ".sha256.json")
    if path.exists() and side.exists():
        meta = json.loads(side.read_text(encoding="utf-8"))
        if meta["url"] == url and meta["sha256"] == sha256(path):
            record({"url": url, "path": relative, "status": "verified_cache", "bytes": path.stat().st_size})
            return path
    path.parent.mkdir(parents=True, exist_ok=True)
    part = Path(str(path) + ".part")
    status = None
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "dRCT-multiomics-pipeline/1.0", "Accept-Encoding": "identity"})
        with urllib.request.urlopen(req, timeout=45) as r:
            status = r.status
            length = int(r.headers.get("Content-Length", 0))
            if length > limit:
                raise ValueError(f"Content-Length {length} exceeds cap {limit}")
            total = 0
            with part.open("wb") as f:
                while block := r.read(1024 * 1024):
                    total += len(block)
                    if total > limit or shutil.disk_usage(ROOT).free < 4_000_000_000:
                        raise ValueError("download/disk limit exceeded")
                    f.write(block)
            if length and total != length:
                raise ValueError(f"Incomplete response: {total}/{length}")
            if relative.endswith(".gz"):
                with gzip.open(part, "rb") as f:
                    while f.read(1024 * 1024):
                        pass
            part.replace(path)
            meta = {"url": url, "sha256": sha256(path), "bytes": total, "status": status, "resolved_url": r.url}
            side.write_text(json.dumps(meta, indent=2), encoding="utf-8")
            record(dict(meta, path=relative))
            return path
    except Exception as exc:
        if isinstance(exc, urllib.error.HTTPError):
            status = exc.code
        record({"url": url, "path": relative, "status": status, "error": str(exc)})
        if "CERTIFICATE_VERIFY_FAILED" in str(exc):
            # Fall back to curl with Windows Schannel OS certificate store on OpenSSL verify error.
            run = subprocess.run(["curl.exe", "--silent", "--show-error", "--location", "--fail", "--max-time", "90", "--max-filesize", str(limit), "--output", str(part), "--write-out", "%{http_code}", url], capture_output=True, text=True)
            if run.returncode == 0 and part.exists() and part.stat().st_size <= limit:
                part.replace(path)
                meta = {"url": url, "sha256": sha256(path), "bytes": path.stat().st_size, "status": int(run.stdout), "transport": "curl_Schannel_verified"}
                side.write_text(json.dumps(meta, indent=2), encoding="utf-8")
                record(dict(meta, path=relative))
                return path
            record({"url": url, "status": run.stdout, "error": run.stderr, "transport": "curl_Schannel_verified"})
        if part.exists():
            part.unlink()
        return None

def probe(url):
    try:
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "dRCT-multiomics-pipeline/1.0"})
        with urllib.request.urlopen(req, timeout=25) as r:
            row = {"url": url, "status": r.status, "method": "HEAD", "content_length": r.headers.get("Content-Length"), "resolved_url": r.url}
    except Exception as exc:
        row = {"url": url, "status": getattr(exc, "code", None), "method": "HEAD", "error": str(exc)}
    record(row)
    return row

def write_tsv(rows, path, fields=None):
    path = ROOT / path
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

def parse_geo(path, accession):
    fields, series = {}, {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("!Sample_"):
                cells = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
                fields.setdefault(cells[0][8:], []).append(cells[1:])
            elif line.startswith("!Series_"):
                k, _, v = line.rstrip().partition("\t")
                series.setdefault(k[8:], []).append(v.strip('"'))
    samples = fields["geo_accession"][0]
    rows = []
    for i, gsm in enumerate(samples):
        row = {"gsm": gsm, "gse": accession}
        for k, entries in fields.items():
            for j, vals in enumerate(entries):
                if len(vals) != len(samples):
                    raise ValueError(f"Metadata width mismatch: {accession}/{k}")
                value = vals[i]
                if k == "characteristics_ch1" and ":" in value:
                    name, value = value.split(":", 1)
                    row[name.strip().lower().replace(" ", "_")] = value.strip()
                else:
                    row[k if j == 0 else f"{k}_{j+1}"] = value
        rows.append(row)
    assert len(set(samples)) == len(samples)
    write_tsv(rows, f"data/processed/{accession}_phenotypes.tsv")
    (ROOT / f"data/processed/{accession}_series.json").write_text(json.dumps(series, ensure_ascii=False, indent=2), encoding="utf-8")
    return rows

def main():
    manifest = json.loads((ROOT / "configs/datasets_manifest.json").read_text(encoding="utf-8-sig"))
    datasets = manifest["datasets"]
    urls = []
    def collect(obj):
        if isinstance(obj, dict):
            for v in obj.values(): collect(v)
        elif isinstance(obj, list):
            for v in obj: collect(v)
        elif isinstance(obj, str) and obj.startswith("https://") and "{" not in obj:
            urls.append(obj)
    collect(datasets)
    with ThreadPoolExecutor(max_workers=4) as pool:
        statuses = list(pool.map(probe, sorted(set(urls))))
    write_tsv(statuses, "results/tables/M0_source_probes.tsv")
    ena = datasets["clinical_drct_cohort"]["fecal_16s_sra"]["ena_direct_fastq_manifest_api"]
    p = fetch(ena, "data/raw/clinical_16s_PRJNA1512149/ena_runs.json", 10_000_000)
    summary = {}
    if p:
        rows = json.loads(p.read_text())
        if rows:
            write_tsv(rows, "data/raw/clinical_16s_PRJNA1512149/ena_run_manifest.tsv")
            unique = {r["sample_accession"]: r for r in rows}
            counts = {prefix: sum(r.get("sample_alias", "").lower().startswith(prefix.lower()) for r in unique.values()) for prefix in ["RCT", "Control"]}
            summary["ENA"] = dict(runs=len(rows), samples=len(unique), groups=counts, complete_cohort=counts == {"RCT": 60, "Control": 61} and len(unique) == 121)
        else:
            summary["ENA"] = {"complete_cohort": False, "reason": "Empty API response"}
    for gse in ["GSE180836", "GSE180857", "GSE26051", "GSE199484", "GSE298211"]:
        group = gse[:-3] + "nnn"
        p = fetch(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{group}/{gse}/matrix/{gse}_series_matrix.txt.gz", f"data/raw/{gse}/{gse}_series_matrix.txt.gz")
        if p:
            rows = parse_geo(p, gse)
            summary[gse] = {"n": len(rows), "fields": list(rows[0]), "sample_example": rows[0]}
        if gse in ["GSE180836", "GSE180857"]:
            url = f"https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc={gse}&format=file&file={gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz"
            fetch(url, f"data/raw/{gse}/{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz")
    fetch("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13574957/fullTextXML", "data/raw/literature/PMC13574957.xml", 10_000_000)
    fetch("https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2026.1927912/full", "data/raw/literature/frontiers_1927912.html", 10_000_000)
    fetch("https://bio-computing.hrbmu.edu.cn/gutmgene/download.jsp", "data/raw/gutmgene/download.html", 10_000_000)
    extra = [
        ("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz", "data/raw/annotation/Homo_sapiens.gene_info.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz", "data/raw/GSE26051/GPL570.annot.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE298nnn/GSE298211/suppl/GSE298211_norm_counts.txt.gz", "data/raw/GSE298211/GSE298211_norm_counts.txt.gz"),
        ("https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=KEGG_2021_Human", "data/raw/annotation/KEGG_2021_Human.gmt"),
        ("https://ngdc.cncb.ac.cn/omix/release/OMIX019696", "data/raw/literature/OMIX019696.html"),
    ]
    for filename in ["Gut Microbe-Microbial metabolite.csv", "Gut Microbe-Host Gene.csv", "Microbial metabolite-Host Gene.csv"]:
        extra.append(("https://bio-computing.hrbmu.edu.cn/gutMGene2.0_api/dow/downloadFolder?filepath=allfile/" + urllib.parse.quote(filename), "data/raw/gutmgene/" + filename))
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(lambda pair: fetch(*pair), extra))
    print(json.dumps(summary, ensure_ascii=True, indent=2))
    from finalize_m0 import main as finalize
    finalize()

if __name__ == "__main__":
    main()
