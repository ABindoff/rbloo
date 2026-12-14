# rbloo 0.3.0

First CRAN release.

* New vignette, `vignette("rbloo")`, on the brms epilepsy data: triage,
  RB-LOO, model comparison, `reloo` and the quadrature check.
* Examples in `?rb_loo` and `?loo_compare.rb_loo`, which run on
  precomputed results shipped in `inst/extdata/epilepsy_rb.rds`.
* `?rb_loo` documents every element of the returned object and gives
  references.
* Requires R >= 4.2.
* New option `rbloo.engine` selects the engine for the scalar
  random-intercept quadrature (Bernoulli, binomial and Poisson models):
  `"r"` (default, unchanged) or `"rust"`, which uses the hcond package. Both
  apply the same adaptive Gauss-Hermite rule, centring and leverage refit
  rule, and agree to rounding (about 1e-13 in tests); the hcond engine is
  about five times faster single-threaded and can use several threads
  (`options(rbloo.threads = k)`). `"both"` computes both on the same draws,
  keeps the R result and records the discrepancy (validation only). The
  environment variable `RBLOO_ENGINE` sets the default when the option is
  unset. hcond is a suggested package; the default needs nothing new.
* `rb_loo()` records the engine used in `meta$engine`.
* `estimates["mcse_elpd_rb"]`: the Monte Carlo standard error of the
  total elpd_rb, in nats, also printed beside elpd_rb. The folds share the
  posterior draws, so their Monte Carlo errors are correlated; the MCSE sums
  each draw's first-order influence over folds before squaring, which keeps
  that covariance, and divides by the relative efficiency of the summed
  influences (Vehtari & Bockting 2026, eq. 2). After `reloo = TRUE` the
  refitted folds' own Monte Carlo variance replaces their share. On E-real
  it is 0.038 nats, against 0.054 if the folds were treated as independent,
  and the spread of elpd_rb over the 4 chains (SD / 2) is also 0.038
  (`analysis/mcse_ereal.R`).
* New argument `quad_check = TRUE`: a quadrature self-check for the scalar
  random intercept on Bernoulli, binomial and Poisson models. A
  Gauss-Hermite rule centred at the mode is exact for a Gaussian
  conditional and its error grows with the conditional's skewness: for a
  single Poisson zero under a random-effect SD of 4 the 15-node rule is off
  by up to 4e-3 nats, an error the Pareto-k diagnostics do not show
  (Vehtari & Bockting 2026). For each group `rb_loo()` now computes the
  standardised skewness of the conditional at its mode, maximised over
  draws, and recomputes the folds of groups above 0.5 with an accurate
  rule: adaptive Gauss-Kronrod integration under the hcond engine, four
  times the nodes under the R engine (with a warning if the fold that
  changed most still differs by more than 1e-3 nats from three times the
  nodes). The result is in `meta$quad_check` and on a new `print()` line.
  `quad_check = FALSE` restores the 0.2.0 results. Not applied to
  `quad = "grid"`.
* The check also covers two or three random effects per group (random
  slopes). The skewness is the largest over directions in the whitened
  random-effect space (for one effect it reduces to the scalar measure).
  The default tensor rules have 9 and 7 nodes per dimension, so their
  error grows faster with skewness than the 15-node scalar rule's: in 300
  simulated groups the largest fold error was 3e-5 nats below skewness
  0.2, 1.5e-4 (p = 2) and 9e-4 (p = 3) at 0.2-0.3, and 2e-3 or more above
  0.3. The cutoff is therefore 0.2, and flagged groups are recomputed with
  three times the nodes per dimension (warning if the fold that changed
  most differs by more than 1e-3 nats from two times).
* On two random-slope Poisson fits (`analysis/quad_check_mv.R`), the
  small-count model of `validate_mv_glmm.R` (largest skewness 1.41) and
  epilepsy with a visit slope (0.33), the check fired on 30 of 30 and 45
  of 59 groups. The largest pointwise error against a 54^2-node reference
  fell from 5.5e-5 to 2.3e-7 nats and from 3.6e-7 to 1.1e-7 nats. It is
  not free: `rb_loo()` took 198 s against 57 s and 758 s against 211 s.
* The cutoff of 0.5 is calibrated against `stats::integrate()` over 120
  simulated Poisson and Bernoulli groups: below it the 15-node error in
  log Z was at most 5e-6 nats, against 1.4e-4 at skewness 0.5-0.8 and
  5.7e-3 at 1.2-2.
* Effect on the paper's real-data fits: none. On E-real (epilepsy, patient
  random intercept) the largest skewness is 0.33 and on the
  observation-level model 0.30, so the check does not fire; elpd_rb stays
  -674.585698 (E-real), and the 15-node rule's largest pointwise error
  against the exact integral is 6.9e-10 and 2.1e-9 nats. The check's cost
  there is negligible. Results are in `analysis/quad_check_ereal.R` and
  `analysis/check_aghq_accuracy.R`.

# rbloo 0.2.0

* Non-Gaussian random effects (Bernoulli, binomial, Poisson; 1 to 3
  dimensions) are now integrated by adaptive Gauss-Hermite quadrature,
  centred and scaled at each posterior draw's conditional mode. The 0.1.0
  fixed grid, laid out in prior standard deviations, under-resolved groups
  whose data dominate the prior: against high-precision integration it was
  off by up to 1.2 nats per fold for Poisson groups with a large
  random-effect SD, and by up to 2 nats with two random effects. The adaptive
  rule stays within 1e-3 nats per fold in the same tests, and is faster,
  because each group needs one rule plus a separate rule only for its
  high-leverage folds.
* New argument `quad`: `"adaptive"` (default) or `"grid"`, the 0.1.0 rule,
  kept for reproducing earlier results. `n_quad` now defaults to `NULL`
  (15, 9 or 7 nodes per dimension for 1, 2 or 3 random effects), and
  `n_quad = 1` gives the Laplace approximation.
* `rb_loo(fit, reloo = TRUE)` on brms fits no longer calls `brms::reloo()`.
  Each flagged fold is refit with `update()`, and the held-out
  observation's random effect is integrated on every refit draw (closed
  form for Gaussian responses, adaptive quadrature otherwise).
  `brms::reloo()` instead samples one draw of that effect from its prior
  whenever the refit has lost the observation's group, which is noisy for
  singleton groups and biased low for extreme responses.
* `rb_loo()` validates `quad` up front, and `n_quad` accepts any integer
  from 1 under `quad = "adaptive"` (at least 8 under `quad = "grid"`, as
  before).
* The `...` argument of `rb_loo()` is now documented, clearing an
  `R CMD check` warning present in 0.1.0.
* Results for non-Gaussian models change. Gaussian models are unaffected
  (their integral is exact and closed-form).

# rbloo 0.1.0

* First public (GitHub) release.
