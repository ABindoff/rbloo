# rbloo (development version)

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
  `quad_check = FALSE` restores the 0.2.0 results. Not yet applied to
  models with more than one random effect, nor to `quad = "grid"`.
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
