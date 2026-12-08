param([ValidateSet('all','prepare','analyze','summarize','figures','report','gate')][string]$Stage='all', [string]$Dataset='GSE150482')
$ErrorActionPreference = 'Stop'
$projectRoot = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
Set-Location $projectRoot
$env:PYTHONUTF8 = '1'
$env:PIP_CACHE_DIR = Join-Path $projectRoot '.cache/pip'
$env:TMP = Join-Path $projectRoot '.tmp'
$env:TEMP = $env:TMP
$env:NUMBA_CACHE_DIR = Join-Path $projectRoot '.cache/numba'
$env:MPLCONFIGDIR = Join-Path $projectRoot '.cache/matplotlib'
$env:OMP_NUM_THREADS = '4'
$env:OPENBLAS_NUM_THREADS = '4'
$env:MKL_NUM_THREADS = '4'
$env:NUMBA_NUM_THREADS = '4'
New-Item -ItemType Directory -Force $env:TMP,$env:PIP_CACHE_DIR,$env:NUMBA_CACHE_DIR,$env:MPLCONFIGDIR | Out-Null
$python = Join-Path $projectRoot '.venv/Scripts/python.exe'
if (-not (Test-Path -LiteralPath $python)) {
    & python -m venv .venv
    if ($LASTEXITCODE -ne 0) { throw 'Virtual environment creation failed' }
    & $python -m pip install -r configs/requirements.lock.txt
    if ($LASTEXITCODE -ne 0) { throw 'Dependency installation failed' }
}
& $python src/04_singlecell_epigenome/run_m4.py $Stage --dataset $Dataset
if ($LASTEXITCODE -ne 0) { throw "M4 stage failed: $Stage" }
