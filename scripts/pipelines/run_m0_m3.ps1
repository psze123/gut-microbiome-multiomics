$ErrorActionPreference = 'Stop'
$projectRoot = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
Set-Location -LiteralPath $projectRoot
$env:PIP_CACHE_DIR = Join-Path $projectRoot '.cache/pip'
$env:TMP = Join-Path $projectRoot '.tmp'
$env:TEMP = $env:TMP
$env:MPLCONFIGDIR = Join-Path $projectRoot '.cache/matplotlib'
$env:NUMBA_CACHE_DIR = Join-Path $projectRoot '.cache/numba'
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '2'
New-Item -ItemType Directory -Force $env:PIP_CACHE_DIR,$env:TMP,$env:MPLCONFIGDIR,$env:NUMBA_CACHE_DIR | Out-Null
if (-not (Test-Path '.venv/Scripts/python.exe')) {
    & python -m venv .venv
    if ($LASTEXITCODE -ne 0) { throw 'venv creation failed' }
    & '.venv/Scripts/python.exe' -m pip install -r 'configs/requirements.lock.txt'
    if ($LASTEXITCODE -ne 0) { throw 'dependency installation failed' }
}
foreach ($script in @('src/00_setup/init_env_and_probe.py','src/03_tendon_degenerative_bulk/analyze_bulk.py','src/03_tendon_degenerative_bulk/validate_external.py','src/03_tendon_degenerative_bulk/integrate_targets.py','src/03_tendon_degenerative_bulk/plot_and_report.py')) {
    & '.venv/Scripts/python.exe' $script
    if ($LASTEXITCODE -ne 0) { throw "Failed: $script" }
}
