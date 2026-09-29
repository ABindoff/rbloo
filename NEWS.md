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

* First CRAN release.
