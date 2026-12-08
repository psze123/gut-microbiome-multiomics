$ErrorActionPreference = 'Stop'
$projectRoot = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
Set-Location $projectRoot
$env:PIP_CACHE_DIR = "$projectRoot/.cache/pip"
$env:TMP = "$projectRoot/.tmp"
$env:TEMP = $env:TMP
$env:MPLCONFIGDIR = "$projectRoot/.cache/matplotlib"
$env:NUMBA_CACHE_DIR = "$projectRoot/.cache/numba"
$env:PYTHONUTF8 = '1'
$python = "$projectRoot/.venv/Scripts/python.exe"

# Public GWAS metadata and Catalog archives are retrieved or reused from local cache.
# Existing completed outcome and exposure checkpoints are reused automatically.
& $python src/01_mr_mediation/prepare_outcome.py
if ($LASTEXITCODE -ne 0) { throw 'Outcome preparation failed' }
& $python src/01_mr_mediation/discover_sources.py
if ($LASTEXITCODE -ne 0) { throw 'Catalog metadata preparation failed' }
& $python src/01_mr_mediation/catalog_screen.py
if ($LASTEXITCODE -ne 0) { throw 'Initial reported-association screen failed' }
& $python src/01_mr_mediation/catalog_screen.py --ld
if ($LASTEXITCODE -ne 0) { throw 'EUR LD reference / refined Catalog screen failed' }
& $python src/01_mr_mediation/extract_exposures.py microbe
if ($LASTEXITCODE -ne 0) { throw 'Microbial extraction failed' }
& $python src/01_mr_mediation/extract_exposures.py mediator
if ($LASTEXITCODE -ne 0) { throw 'Mediator extraction failed' }
& $python src/01_mr_mediation/analyze_mr.py
if ($LASTEXITCODE -ne 0) { throw 'MR analysis failed' }
& $python src/01_mr_mediation/remote_coloc.py
if ($LASTEXITCODE -ne 0) { throw 'eQTL colocalisation failed' }
& $python src/01_mr_mediation/il10_cis.py
if ($LASTEXITCODE -ne 0) { throw 'IL10 cis analysis failed' }
& $python src/01_mr_mediation/plot_phase2.py
if ($LASTEXITCODE -ne 0) { throw 'Figure rendering failed' }
& $python src/01_mr_mediation/validate_phase2.py
if ($LASTEXITCODE -ne 0) { throw 'MR and colocalization validation failed' }
& $python src/01_mr_mediation/finalize_phase2.py
if ($LASTEXITCODE -ne 0) { throw 'Source manifest export failed' }
