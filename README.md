# rbloo

**Rao-Blackwellised leave-one-out for hierarchical models** — a closed-form,
a-priori triage-and-cure for hierarchical cross-validation.

For hierarchical models, PSIS-LOO fails on exactly the folds where a
random-effect coordinate is data-driven and its group is small. The
Gelman–Pardoe **pooling factor** (the [fibr](https://github.com/ABindoff/fibr) package)
already measures that, in closed form, *before* any importance weights are
formed. `rbloo` uses it to triage folds, then **Rao-Blackwellises** the LOO —
marginalising the random-effect block analytically (Gaussian) or by adaptive
Gauss–Hermite quadrature (Bernoulli / binomial / Poisson) — so the fiber-driven
failures disappear at **zero refit cost**, matching exact refits.

## Install

```r
# rbloo is not yet on CRAN; install from GitHub:
# install.packages("remotes")
remotes::install_github("ABindoff/rbloo")
```

The paper and the scripts that reproduce every number in it live in
[`analysis/`](analysis/) (the manuscript is in `analysis/paper/`).
`analysis/run_all.sh` regenerates everything, `analysis/REPRODUCE.md` maps each
result to its script and output, and `analysis/renv.lock` records the package
versions used.

## Use

```r
library(brms); library(rbloo)
fit <- brm(count ~ zBase * Trt + zAge + (1 | patient),
           data = epilepsy, family = poisson(),
           save_pars = save_pars(all = TRUE))

rb <- rb_loo(fit)
rb
#> rb_loo  (poisson GLMM; N=236 obs, G=59 groups)
#>   elpd_rb = ...    elpd_full(PSIS) = ...
#>   PSIS-LOO : #(k>0.7) = ...
#>   RB-LOO   : #(k>0.7) = 0   <- fiber failures removed
#>   refit_flag: none (all RB-LOO k <= 0.70) -> no refits needed
```

If any folds remain flagged after RB, `rb_loo(fit, reloo = TRUE)` refits them
exactly, one `update()` refit per flagged fold, and substitutes the exact elpd
into `elpd_rb`. On each refit draw the held-out observation's random effect is
integrated (closed form, or adaptive quadrature) rather than sampled from its
prior as `brms::reloo()` does when the refit has lost the observation's group,
which is noisy for singleton groups. Usually that is a handful of refits instead
of the dozens PSIS-LOO alone would flag.

For non-Gaussian families, `quad = "adaptive"` (the default) integrates the
random effects by adaptive Gauss–Hermite quadrature centred at each draw's
conditional mode; `n_quad` sets the nodes per dimension (default 15, 9 or 7 for
one, two or three random effects; `n_quad = 1` is the Laplace approximation).
`quad = "grid"` restores the fixed prior-scaled grid of rbloo 0.1.0, for
reproducing earlier results.

The rule is exact for a Gaussian conditional, and its error grows with the
conditional's skewness (a few zero counts under a diffuse random effect is the
typical case). For a single random intercept, `rb_loo()` checks this by
default (`quad_check = TRUE`): groups whose conditional is skewed have their
folds recomputed with an accurate rule, and `print()` and `meta$quad_check`
report how much they changed.

Compare models on their RB elpd with `loo_compare(rb1, rb2)` — the familiar
`loo` output, computed on the marginal predictive, with guardrails: it refuses
to compare an RB result against a plain (conditional) PSIS-LOO or against a
fallback, and warns when residual flagged folds could be carrying the
difference.

The returned object carries, per observation:

| field | meaning |
|---|---|
| `pooling_factor` | Gelman–Pardoe pooling factor π_j of the obs's group (a-priori) |
| `structural_leverage` | structural fiber leverage h_i; sums to 1−π_j over a group (a-priori) |
| `pointwise$elpd_rb` | Rao-Blackwellised pointwise elpd (the cure) |
| `diagnostics$pareto_k` | base Pareto-k̂ after RB (should be < 0.7) |
| `diagnostics$pareto_k_full` | full conditional PSIS-LOO k̂ (the incumbent) |
| `refit_flag` | TRUE where the RB Pareto-k̂ still > `base_cut` → refit exactly (`reloo = TRUE`) |

## What it targets

RB-LOO targets the **integrated** (marginal-over-RE) predictive; compare only to
exact refits that use the same target (Merkle, Furr & Rabe-Hesketh 2019). Given a
posterior draw, the integral is **exact** in closed form for Gaussian RE blocks
and computed by adaptive quadrature for the other families, accurate to
1e-3 nats per fold unless the conditional is strongly skewed, the case the
quadrature check above corrects. The remaining approximation is the importance
sampling over the base parameters, which `diagnostics$pareto_k` and `refit_flag`
monitor.

## Supported models

RB-LOO applies to a fit with **one grouping factor**, on the default link, in the
families `gaussian`, `bernoulli`, `binomial`, `poisson`. The random-effect
structure it handles depends on the family:

- **`gaussian`: any random-effect design** — random intercept, random slopes,
  correlated or not (`(1|g)`, `(1+x|g)`, `(0+x|g)`, `(x1+x2|g)`). The conditional
  is exactly Gaussian, so RB-LOO is the closed-form `p × p` matrix downdate and
  is **exact** (validated fold-by-fold against brute-force refits).
- **`bernoulli` / `binomial` / `poisson`: random effects of dimension `p ≤ 3`** —
  intercept and/or slopes, correlated or not. A single intercept uses 1-D
  adaptive quadrature; higher-dimensional or non-intercept REs use a
  `p`-dimensional tensor-product rule over the true conditional (validated
  against brute-force refits on a Poisson random intercept-plus-slope model:
  RB-LOO RMSE 0.017 nats against the exact refit, against 0.52 for PSIS-LOO).

Anything outside this scope is **not** Rao-Blackwellised: `rb_loo()` never
returns an RB number for a model it cannot integrate. Within scope, the
integral is exact (Gaussian) or computed by quadrature whose accuracy is
checked as described above. Outside it, `rb_loo()` emits a **loud warning** naming the reason
and **falls back to plain PSIS-LOO** (`brms::loo()`), returning an `rb_loo` object
unmistakably marked as PSIS-only: the RB-specific fields (`pooling_factor`,
`structural_leverage`, `pointwise$elpd_rb`, `diagnostics$pareto_k`) are all `NA`,
only the PSIS/full fields are populated, and `print()` leads with a
`PSIS-LOO fallback (RB-LOO not applied)` banner plus the Pareto-k count and advice.
The out-of-scope cases that trigger this are:

- multiple / crossed / nested grouping factors (`(1|g1)+(1|g2)`, `(1|g1/g2)`);
- random effects of dimension `p > 3` on a non-Gaussian family (the
  tensor-product rule would be too large);
- unsupported families (e.g. `negbinomial`, `Gamma`, `student`, ordinal,
  zero-inflated / hurdle);
- distributional / heteroscedastic models (where `sigma` or another parameter is
  itself regressed);
- non-default links, and fits that use observation weights.

PSIS-LOO is a valid computation for these models, but it can be unreliable on
influential observations: inspect the Pareto-k̂ diagnostics, and for folds with
k̂ > 0.7 use `reloo()` or `loo_moment_match()`. Malformed arguments and non-fit
objects remain hard errors — those are usage errors, not model-scope limitations.

`brmsfit` is fully supported and tested. The `stanreg` (rstanarm) path shares the
same estimator and the same warn-and-fall-back behaviour, but is not yet validated
end-to-end; it emits a warning to that effect.

### `smoothbp` fits

`smoothbp_fit` objects (hierarchical piecewise regression with smoothed
change-points, including the spike-and-slab `smoothbp_ss_fit` variant) are
supported for a **random intercept on `b0`**, i.e. `b0 = ~ 1 + (1 | group)`.
Conditional on a draw, the change-point mean `f(t; θ)` is just a number, so the
leave-one-out predictive that marginalises `u_j` is the same closed-form Gaussian
downdate used for a Gaussian GLMM: the non-linearity of the mean function enters
only through the fixed-effect predictor, and RB-LOO is **exact** here (checked
fold-by-fold against dense numerical marginalisation, agreement ~1e-14).

Random effects on `b1`, `deltas`, `omega` or `rho` warn and fall back to
PSIS-LOO. For `omega`/`rho` the mean is non-linear in the random effect, so no
closed form exists; for `b1`/`deltas` the effective RE design column is itself a
function of the draw (`τ - ω⁽ˢ⁾`), which the fixed-`Z` engines cannot represent.

### `mcp` fits

`mcpfit` objects (multiple change points, fitted with JAGS) are supported for a
**varying intercept**, e.g. `y ~ 1 + (1 | id)` on a segment, with a Gaussian
family. Note that mcp's own `loo()` defaults to `varying = TRUE`, so it targets
the *conditional* predictive; `rb_loo()` gives the marginal one.

Scope is decided by a numerical test rather than by parameter names: the shift
`fitted(varying = TRUE) - fitted(varying = FALSE)` must be constant within each
draw and group, which is what an additive random intercept implies. A varying
change point fails that test decisively (measured spread ≈ 5.7 against 0), as
would a varying slope or an intercept jump on a later segment, because those
designs depend on the drawn change point. Those cases warn and fall back to
PSIS-LOO, as do ARMA terms, observation weights and a varying `sigma`.

mcp draws varying change points from a *truncated* normal and then re-centres
them (`cp_1_id = cp_1_id_uncentered - mean(...)`), which couples the groups at
O(1/G); see `analysis/probe_mcp_accessors.R`, which verifies the accessor
alignment this extractor depends on.
A fit with no random intercept falls back too — there is nothing to marginalise.

## References

- Gelman & Pardoe (2006), *Technometrics* — the pooling factor.
- Bindoff (2026), *fibr* — structural leverage, the base–fiber bundle.
- Vehtari, Gelman & Gabry (2017), *Stat. Comput.* — PSIS-LOO and k̂.
- Paananen, Piironen, Bürkner & Vehtari (2021) — moment matching (the comparator).
- Merkle, Furr & Rabe-Hesketh (2019), *Psychometrika* — conditional vs marginal LOO.
- Naylor & Smith (1982), *JRSS C* — adaptive Gauss–Hermite quadrature.
- Riha, Jedhoff, Bürkner & Vehtari (2026), arXiv:2609.05713 — marginalisation
  strategies for leave-one-group-out CV, and why the exact-refit gold integrates
  the held-out effect rather than sampling it.
