$ErrorActionPreference = 'Stop'
$projectRoot = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
$env:PIP_CACHE_DIR = Join-Path $projectRoot '.cache/pip'
$env:TMP = Join-Path $projectRoot '.tmp'
$env:TEMP = $env:TMP
$env:MPLCONFIGDIR = Join-Path $projectRoot '.cache/matplotlib'
$env:NUMBA_CACHE_DIR = Join-Path $projectRoot '.cache/numba'
$env:PYTHONUTF8 = '1'
Set-Location -LiteralPath $projectRoot
$pythonM2 = Join-Path $projectRoot '.venv/Scripts/python.exe'
foreach ($stage in @('process_16s.py','run_flux.py')) {
    & $pythonM2 -X utf8 -u (Join-Path $projectRoot "src/02_clinical_16s_flux/$stage")
    if ($LASTEXITCODE -ne 0) { throw "M2 stage failed: $stage" }
}
