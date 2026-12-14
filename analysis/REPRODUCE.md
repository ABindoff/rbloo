# Reproducing the paper's numbers

Run every script from `analysis/`. Each one sources `common.R`, which loads the
package from the repository root with `pkgload::load_all()`, so every RB-LOO
and PSIS-LOO number comes from the package engine in `../R`. Set `RBLOO_REPO`
to the package root to run a script from another directory. Each Stan-based
script writes `<stem>_sessionInfo.txt` beside its `.rds`.

Gold standards are exact refits that integrate the held-out random effect on
every refit draw: `gold_brms()` (the package's `.rb_exact_loo_brms()`) for
brms fits and `gold_gibbs()` (closed form) for the Gibbs experiments. Neither
samples the held-out effect from its prior, as `brms::reloo()` does when the
refit has lost the observation's group. The negative-binomial model in
`verify_m2_full.R` has no random effect, so `brms::reloo()` is exact there.

| Paper item | Script | Output | Notes |
|---|---|---|---|
| Table 1, Gaussian row; Figure 1 | `rb_loo.R` | `rb_loo_gateG1.rds`, `.png` | conjugate Gibbs, about 30 s |
| Table 1, logistic row | `replicate_glmm.R` | `replicate_glmm.rds`, `.png` | brms; exact refits on the first 10 replicates |
| Section E-MM | `emm_moment_match.R` | `emm_moment_match.rds`, `.png` | brms; `EMM_REPS` sets replicates (default 6) |
| Section E-real | `ereal_epilepsy.R` | `ereal_epilepsy.rds`, `.png` | brms |
| Section E-real, observation-level model | `ereal_epilepsy_olre.R` | `ereal_epilepsy_olre.rds`, `.png` | brms; exact refits of about 97 folds, about 80 min |
| Section E-decision, fold-wise adjudication | `adjudicate.R` | `adjudicate.rds` | brms; 40 exact refits |
| Section E-decision, verdicts | `verify_m2_full.R` | `e_decision.rds` | needs `ereal_epilepsy_olre.rds` |
| Figure (E-decision) | `make_decision_fig.R` | `e_decision.png` | needs `e_decision.rds`, `adjudicate.rds` |
| Section E-basestress | `e_basestress.R` | `e_basestress.rds`, `.png` | conjugate Gibbs |
| Section E-Sscaling | `s_scaling.R` | `s_scaling.rds`, `.png` | conjugate Gibbs |
| Theorem T2, sigma_u shift (cor 0.987) | `verify_base_leverage.R` | printed | deterministic check, no LOO |
| Theorem T2, base leverage vs residual base k-hat | `p3_base_leverage.R` | printed; `p3_base_leverage.png` | needs `rb_loo_gateG1.rds` |
| Discussion, random-slope validations | `validate_mv_gaussian.R`, `validate_mv_glmm.R` | `validate_mv_*.rds` | brms |
| Section E-M5 (linearisation boundary) | `bjlm_changepoint_rb.R` | printed; `bjlm_changepoint_rb.png` | PIT calibration, no LOO; outside the package's model class |
| Quadrature accuracy, observation-level model (STATUS note in the paper) | `check_aghq_accuracy.R` | `check_aghq_accuracy.rds` | brms, hcond; also measures `quad_check` |
| Quadrature check on E-real (NEWS) | `quad_check_ereal.R` | `quad_check_ereal.rds` | brms, hcond |
| MCSE of elpd_rb on E-real (NEWS) | `mcse_ereal.R` | `mcse_ereal.rds` | brms |
| Quadrature check on random-slope fits (NEWS) | `quad_check_mv.R` | `quad_check_mv.rds` | brms; about 60 min |

Order constraints: `rb_loo.R` before `p3_base_leverage.R`;
`ereal_epilepsy_olre.R` before `verify_m2_full.R`; `verify_m2_full.R` and
`adjudicate.R` before `make_decision_fig.R`.

`e_decision.R` is an earlier pass superseded by `verify_m2_full.R`. It writes
`e_decision_prelim.*` and feeds nothing in the paper. The other scripts in
this directory are exploratory and feed nothing in the paper.
