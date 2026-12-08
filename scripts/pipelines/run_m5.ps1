param(
    [ValidateSet('all','prepare','run','evidence','sensitivity','figures')]
    [string]$Stage = 'all'
)
$ErrorActionPreference = 'Stop'
$projectRoot = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
Set-Location -LiteralPath $projectRoot

$env:PYTHONUTF8 = '1'
$env:PIP_CACHE_DIR = Join-Path $projectRoot '.cache/pip'
$env:TMP = Join-Path $projectRoot '.tmp'
$env:TEMP = $env:TMP
$env:NUMBA_CACHE_DIR = Join-Path $projectRoot '.cache/numba'
$env:MPLCONFIGDIR = Join-Path $projectRoot '.cache/matplotlib'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:NUMEXPR_NUM_THREADS = '1'

New-Item -ItemType Directory -Force $env:TMP,$env:PIP_CACHE_DIR,$env:NUMBA_CACHE_DIR,$env:MPLCONFIGDIR | Out-Null
$python = Join-Path $projectRoot '.venv/Scripts/python.exe'

function Invoke-PyStep([string]$ScriptRel, [string[]]$StepArgs) {
    & $python -X utf8 -u (Join-Path $projectRoot $ScriptRel) @StepArgs
    if ($LASTEXITCODE -ne 0) { throw "M5 stage failed: $ScriptRel $($StepArgs -join ' ')" }
}

if ($Stage -in @('all','prepare')) {
    Invoke-PyStep 'src/05_therapeutic_lbp_screening/run_m5.py' @('prepare')
}
if ($Stage -in @('all','run')) {
    Invoke-PyStep 'src/05_therapeutic_lbp_screening/run_m5.py' @('run')
}
if ($Stage -in @('all','evidence')) {
    foreach ($sub in @('genomes','reversal','summarize','deliver')) {
        Invoke-PyStep 'src/05_therapeutic_lbp_screening/evidence_report.py' @($sub)
    }
}
if ($Stage -in @('all','sensitivity')) {
    foreach ($sub in @('compute','deliver','validate')) {
        Invoke-PyStep 'src/05_therapeutic_lbp_screening/run_sensitivity_analyses.py' @($sub)
    }
}
if ($Stage -eq 'figures') {
    & $python -X utf8 -c "import sys; sys.path.insert(0, 'src/05_therapeutic_lbp_screening'); import evidence_report; evidence_report.deliver(figures_only=True)"
    if ($LASTEXITCODE -ne 0) { throw 'M5 figures_only export failed' }
}
