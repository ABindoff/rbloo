# Paired check of rbloo's two quadrature engines on the paper's real fits
# (PLAN_conditional_engine.md, Phase 2a).
#
# Copies analysis\ to a scratch folder (analysis_engine_check\, next to it) so
# that no saved paper output is overwritten, then runs there the five scripts
# whose rb_loo() calls reach the scalar non-Gaussian quadrature, with
# RBLOO_ENGINE=both: every such call computes both engines on the same draws,
# keeps the R result, and logs the discrepancy to engine_check.csv. Finally
# writes engine_check_summary.md with the acceptance verdict.
#
# Needs the hcond package installed. About 1.5 to 2 hours (the scripts refit
# their Stan models, including exact-refit golds). Re-running starts afresh.
# Delete analysis_engine_check\ afterwards; it is scratch.
#
# Run:  powershell -ExecutionPolicy Bypass -File analysis\run_engine_check.ps1

$repo    = Split-Path -Parent $PSScriptRoot
$scratch = Join-Path $repo 'analysis_engine_check'

cmd /c "Rscript -e ""if (!requireNamespace('hcond', quietly = TRUE)) quit(status = 1)"""
if ($LASTEXITCODE -ne 0) { Write-Host 'hcond is not installed: install it first (R CMD INSTALL ..\hcond).'; exit 1 }

if (Test-Path $scratch) { Remove-Item -Recurse -Force $scratch }
Copy-Item -Recurse (Join-Path $repo 'analysis') $scratch
Set-Location $scratch
New-Item -ItemType Directory -Force -Path logs | Out-Null
if (Test-Path engine_check.csv) { Remove-Item engine_check.csv }

$env:RBLOO_ENGINE     = 'both'
$env:RBLOO_ENGINE_LOG = Join-Path $scratch 'engine_check.csv'
$log = Join-Path $scratch 'logs\engine_check_status.txt'
function Note($msg) { "[$(Get-Date -Format s)] $msg" | Out-File $log -Append -Encoding utf8; Write-Host $msg }

Note 'engine check started'
foreach ($s in 'ereal_epilepsy.R', 'ereal_epilepsy_olre.R', 'adjudicate.R', 'replicate_glmm.R', 'emm_moment_match.R') {
  Note "running $s"
  cmd /c "Rscript $s > logs\$s.log 2>&1"
  Note "$s finished (exit $LASTEXITCODE)"
}
cmd /c "Rscript summarise_engine_check.R engine_check.csv > logs\summarise.log 2>&1"
Note "summary written to $scratch\engine_check_summary.md (exit $LASTEXITCODE)"
Remove-Item Env:RBLOO_ENGINE, Env:RBLOO_ENGINE_LOG
