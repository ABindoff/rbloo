#!/usr/bin/env bash
# Regenerate every number in the paper. Run from analysis/. Logs go to logs/.
# Independent chains of scripts run concurrently: five Stan chains (4 cores
# each) plus the single-threaded conjugate-Gibbs scripts, about 25 cores in
# all. With fewer cores, run the chains one after another; the results do not
# depend on concurrency, only the reported wall-clock costs do.
set -u
cd "$(dirname "$0")"
mkdir -p logs

run() {                                 # run a script, log it, record status
  local f=$1 t0=$SECONDS
  Rscript "$f" > "logs/${f%.R}.log" 2>&1
  local rc=$?
  echo "$(date '+%F %T')  exit=$rc  $((SECONDS - t0))s  $f" >> logs/status.txt
  return $rc
}

: > logs/status.txt
# conjugate-Gibbs experiments
( run rb_loo.R && run p3_base_leverage.R ) &
run verify_base_leverage.R &
run e_basestress.R &
run s_scaling.R &
run bjlm_changepoint_rb.R &
# Stan experiments
( run ereal_epilepsy_olre.R && run verify_m2_full.R ) &
run adjudicate.R &
run replicate_glmm.R &
run emm_moment_match.R &
( run ereal_epilepsy.R && run validate_mv_gaussian.R && run validate_mv_glmm.R ) &
wait
run make_decision_fig.R
echo "done" >> logs/status.txt
