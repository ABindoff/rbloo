# =====================================================================
# rbloo :: Rao-Blackwellised leave-one-out for hierarchical models
#
# rb_loo(fit) returns, per observation, an a-priori pooling-factor / structural
# leverage triage (Gelman-Pardoe / fibr), the RB-LOO pointwise elpd with its
# base Pareto-k diagnostic, and a refit flag for the residual folds. RB-LOO
# marginalises the random-effect block and importance-samples only the base, so
# the fiber-driven PSIS-LOO failures disappear at zero refit cost. See Bindoff
# (2026, fibr) for the pooling factor / structural leverage, and Vehtari, Gelman
# & Gabry (2017) for PSIS-LOO and the k-hat diagnostic.
#
# Scope, by family, on a single grouping factor:
#   * gaussian  -- ANY random-effect design (intercept and/or slopes, correlated
#                  or not). The conditional is exactly Gaussian, so RB-LOO is the
#                  closed-form p x p matrix downdate (.rb_engine_gaussian_mv):
#                  EXACT, no approximation.
#   * bernoulli / binomial / poisson -- random effects of dimension p <= 3
#                  (intercept and/or slopes, correlated or not). A single
#                  intercept uses 1-D quadrature (.rb_engine); higher-dim or
#                  non-intercept REs a p-dimensional tensor-product rule over
#                  the true conditional (.rb_engine_glmm_mv). By default both
#                  are adaptive Gauss-Hermite rules centred at each draw's
#                  conditional mode (R/quadrature.R), accurate to < 1e-3 nats
#                  per fold at any group size; quad = "grid" restores the
#                  0.1.0 fixed grid. p > 3 warns + falls back to PSIS.
# =====================================================================

#' Rao-Blackwellised LOO
#'
#' Leave-one-out cross-validation for a multilevel model in which, for each
#' posterior draw of the population-level parameters, the held-out
#' observation's random effects are integrated out (exactly for Gaussian
#' models, by adaptive Gauss-Hermite quadrature for Bernoulli, binomial and
#' Poisson models) and only the population-level parameters are
#' importance-weighted by PSIS. The target is the marginal (integrated over
#' the random effect) leave-one-out predictive. Models outside the supported
#' scope warn and fall back to plain PSIS-LOO.
#'
#' @param fit a fitted model (brmsfit; stanreg and smoothbp_fit via the shared
#'   extractors)
#' @param base_cut Pareto-k threshold above which a fold is flagged for refit
#' @param n_quad quadrature nodes per random-effect dimension for
#'   non-Gaussian families. \code{NULL} (the default) takes 15, 9 or 7 nodes
#'   for 1, 2 or 3 random effects under \code{quad = "adaptive"}, and 64, 25
#'   or 11 under \code{quad = "grid"}. With \code{quad = "adaptive"},
#'   \code{n_quad = 1} is the Laplace approximation, which is faster but can
#'   be biased for Bernoulli and Poisson responses.
#' @param quad_range half-width of the fixed quadrature grid, in prior
#'   standard deviations. Used only when \code{quad = "grid"}.
#' @param quad \code{"adaptive"} (default) integrates the random effects by
#'   adaptive Gauss-Hermite quadrature, centred and scaled at each draw's
#'   conditional mode, so accuracy holds when a group's data dominate its
#'   prior. \code{"grid"} uses the fixed prior-scaled grid of rbloo 0.1.0,
#'   which under-resolves large or data-dominated groups; it is kept for
#'   reproducing earlier results.
#' @param reloo logical. If TRUE, folds still flagged after RB-LOO (RB
#'   Pareto-k > \code{base_cut}) are refit exactly, one refit per flagged
#'   fold, with the exact leave-one-out elpd substituted into \code{elpd_rb},
#'   the fold's Pareto-k set to 0 (exact, no importance sampling) and its
#'   refit flag cleared. The refit observation indices are recorded in
#'   \code{meta$reloo_obs}. brms fits are refit with \code{update()}, and
#'   the held-out observation's random effect is integrated exactly on each
#'   refit draw (closed form, or adaptive quadrature), where
#'   \code{brms::reloo()} would sample it from its prior whenever the
#'   refit has lost the observation's group (the integrated brute-force
#'   design recommended by Vehtari and Bockting 2026);
#'   smoothbp fits refit via \code{update.smoothbp_fit()} (needs a smoothbp
#'   version providing it; spike-and-slab fits are not supported). Each fold
#'   costs a full refit, so run \code{rb_loo(fit)} first if you want to see
#'   how many folds are flagged before committing.
#' @param quad_check logical. If TRUE (default), checks the quadrature on a
#'   non-Gaussian family. For each group it
#'   computes the standardised skewness of the random effect's conditional
#'   at its mode (third derivative of the log integrand divided by its
#'   curvature to the power 1.5), maximised over draws. A Gauss-Hermite rule
#'   is exact for a Gaussian conditional, and its error grows with this
#'   skewness, typically for a few zero counts under a diffuse random
#'   effect; the error does not show in the Pareto-k diagnostics. The folds
#'   of groups with skewness above 0.5 are recomputed with an accurate
#'   rule (the hcond engine: adaptive Gauss-Kronrod integration; the R
#'   engine: four times the nodes) and the accurate values are used. The
#'   result is recorded in \code{meta$quad_check}. With the R engine, a
#'   warning is raised if the fold that changed most still differs by more
#'   than 1e-3 nats from a rule with three times the nodes. With two or
#'   three random effects per group (for example a random intercept and
#'   slope) the skewness is the largest over directions in the whitened
#'   random-effect space, the cutoff is 0.2 (the default tensor rules have
#'   9 and 7 nodes per dimension, against 15 for a scalar effect, so their
#'   error grows faster), the folds are recomputed with three times the
#'   nodes per dimension, and the warning compares against two times.
#'   FALSE restores the behaviour of rbloo 0.2.0. Not applied to
#'   \code{quad = "grid"}.
#' @param ... passed to methods; currently unused.
#'
#' @section Options and environment variables:
#' These affect only the scalar random-intercept quadrature for Bernoulli,
#' binomial and Poisson models under \code{quad = "adaptive"}.
#' \describe{
#'   \item{\code{options(rbloo.engine = )}}{the quadrature engine.
#'     \code{"r"} (default) is the R implementation. \code{"rust"} uses the
#'     \pkg{hcond} package, which applies the same adaptive Gauss-Hermite
#'     rule, centring and leverage refit rule, so results agree to rounding;
#'     it is faster and can use several threads. \code{"both"} computes both
#'     engines on the same draws, returns the R result and records the
#'     discrepancy in \code{meta$engine_check} (for validation only). Any
#'     value other than \code{"r"} needs \pkg{hcond} installed.}
#'   \item{\code{options(rbloo.threads = )}}{number of threads used by the
#'     \code{"rust"} engine (default 1).}
#'   \item{\env{RBLOO_ENGINE}}{sets the engine when \code{rbloo.engine} is
#'     unset; same values.}
#'   \item{\env{RBLOO_ENGINE_LOG}}{under engine \code{"both"}, the path of a
#'     CSV file to which each call's engine discrepancy is appended.}
#' }
#' The engine used is recorded in \code{meta$engine}.
#'
#' @return An object of class \code{"rb_loo"}, a list with elements
#'   (N is the number of observations; elpd values are in nats):
#' \describe{
#'   \item{\code{pooling_factor}}{length N: the Gelman-Pardoe pooling
#'     factor of each observation's group, between 0 and 1, computed a priori at
#'     the posterior-mean hyperparameters (1 = fully pooled).}
#'   \item{\code{structural_leverage}}{length N: each observation's share of
#'     its group's own information; within a group these sum to one minus
#'     the pooling factor.}
#'   \item{\code{pointwise}}{data frame with N rows: \code{elpd_rb}, the
#'     RB-LOO pointwise elpd, and \code{elpd_full}, the PSIS-LOO pointwise
#'     elpd of the conditional log-likelihood.}
#'   \item{\code{diagnostics}}{list: \code{pareto_k}, the RB-LOO Pareto-k
#'     (length N), and \code{pareto_k_full}, the PSIS-LOO Pareto-k.}
#'   \item{\code{refit_flag}}{logical, length N: RB-LOO Pareto-k above
#'     \code{base_cut}, the folds that \code{reloo = TRUE} refits.}
#'   \item{\code{estimates}}{named numeric: \code{elpd_rb} and
#'     \code{elpd_full}, the totals, and \code{mcse_elpd_rb}, the Monte
#'     Carlo standard error of \code{elpd_rb}. The MCSE is the error from
#'     the finite set of posterior draws, not the sampling uncertainty of
#'     the elpd across data sets. The folds share the draws, so their Monte
#'     Carlo errors are correlated, and the MCSE keeps that covariance: per
#'     draw, the first-order influences of that draw on every fold's PSIS
#'     estimate are summed before squaring, and the result is divided by the
#'     relative efficiency of the summed influences (Vehtari and Bockting
#'     2026). After \code{reloo = TRUE}, the refitted folds' own Monte Carlo
#'     variance replaces their share.}
#'   \item{\code{loo_rb}, \code{loo_full}}{the \code{"psis_loo"} objects
#'     from \code{loo::loo()} for RB-LOO and PSIS-LOO; \code{loo_compare()}
#'     uses \code{loo_rb}.}
#'   \item{\code{meta}}{list: \code{family}, \code{N}, \code{G} (number
#'     of groups), \code{base_cut}; \code{p_re}, the number of random
#'     effects per group, when there is more than one or it is not an
#'     intercept; \code{engine} and \code{engine_check} (see Options);
#'     \code{quad_check}, the quadrature check (\code{NULL} if it was not
#'     run): \code{cutoff}, \code{method}, \code{max_skewness},
#'     \code{groups_checked}, \code{folds_recomputed},
#'     \code{folds_changed}, \code{max_abs_change},
#'     \code{total_abs_change}, \code{net_change} (nats) and
#'     \code{residual} (estimated remaining error of the worst fold, nats);
#'     \code{mcse}, internal quantities for the MCSE; \code{model}, for
#'     smoothbp and mcp fits; \code{reloo_obs}, the refitted observations;
#'     and \code{fallback}, the reason, when RB-LOO was not applied. A
#'     fallback has \code{NA} in every RB field.}
#' }
#' @references
#' Bindoff, A. D. (2026). The pooling factor predicts cross-validation
#' reliability: a closed-form triage and Rao-Blackwellised cure for
#' hierarchical LOO. \doi{10.48550/arXiv.2607.18836}.
#'
#' Gelman, A. and Pardoe, I. (2006). Bayesian measures of explained
#' variance and pooling in multilevel (hierarchical) models.
#' \emph{Technometrics}, 48, 241--251. \doi{10.1198/004017005000000517}.
#'
#' Naylor, J. C. and Smith, A. F. M. (1982). Applications of a method for
#' the efficient computation of posterior distributions. \emph{Journal of
#' the Royal Statistical Society C}, 31, 214--225. \doi{10.2307/2347995}.
#'
#' Vehtari, A. and Bockting, F. (2026). When can we trust Bayesian
#' cross-validation computation? Diagnostics and new methods.
#' \doi{10.48550/arXiv.2611.41286}.
#'
#' Vehtari, A., Gelman, A. and Gabry, J. (2017). Practical Bayesian model
#' evaluation using leave-one-out cross-validation and WAIC.
#' \emph{Statistics and Computing}, 27, 1413--1432.
#' \doi{10.1007/s11222-016-9696-4}.
#' @examples
#' # Precomputed results for two Poisson models of the brms epilepsy data
#' # (see vignette("rbloo")):
#' rb <- readRDS(system.file("extdata", "epilepsy_rb.rds", package = "rbloo"))
#' rb$rb1
#' rb$rb1$estimates
#' # folds PSIS-LOO flags, and their RB-LOO Pareto-k
#' flag <- rb$rb1$diagnostics$pareto_k_full > 0.7
#' rb$rb1$diagnostics$pareto_k[flag]
#'
#' \donttest{
#' if (requireNamespace("brms", quietly = TRUE)) {
#'   epilepsy <- brms::epilepsy
#'   epilepsy$zBase <- as.numeric(scale(log(epilepsy$Base)))
#'   fit <- brms::brm(count ~ zBase * Trt + (1 | patient), data = epilepsy,
#'                    family = poisson(), chains = 2, iter = 1000,
#'                    refresh = 0, save_pars = brms::save_pars(all = TRUE))
#'   rb_loo(fit)
#' }
#' }
#' @export
rb_loo <- function(fit, base_cut = 0.7, n_quad = NULL, quad_range = 6,
                   reloo = FALSE, quad = "adaptive", quad_check = TRUE, ...)
  UseMethod("rb_loo")

#' @export
rb_loo.default <- function(fit, ...)
  stop("rb_loo: no method for class ", paste(class(fit), collapse="/"),
       ". Supported: brmsfit, stanreg, smoothbp_fit, mcpfit.", call.=FALSE)

# ---------------------------------------------------------------------
# argument validation (shared by all methods). Fails loudly and early,
# before any expensive extraction, with actionable messages.
# ---------------------------------------------------------------------
.rb_validate_args <- function(base_cut, n_quad, quad_range, reloo = FALSE,
                              quad = "adaptive", quad_check = TRUE) {
  if (!is.logical(quad_check) || length(quad_check) != 1L || is.na(quad_check))
    stop("rb_loo: `quad_check` must be TRUE or FALSE.", call.=FALSE)
  if (!is.character(quad) || length(quad) != 1L || !quad %in% c("adaptive", "grid"))
    stop("rb_loo: `quad` must be \"adaptive\" or \"grid\".", call.=FALSE)
  if (!is.logical(reloo) || length(reloo) != 1L || is.na(reloo))
    stop("rb_loo: `reloo` must be TRUE or FALSE.", call.=FALSE)
  if (!is.numeric(base_cut) || length(base_cut) != 1L ||
      !is.finite(base_cut) || base_cut <= 0)
    stop("rb_loo: `base_cut` must be a single positive finite number ",
         "(a Pareto-k refit threshold, typically 0.5-0.7).", call.=FALSE)
  if (base_cut >= 1)
    warning("rb_loo: `base_cut` = ", base_cut, " is unusually high for a ",
            "Pareto-k threshold (typically 0.5-0.7); few/no folds will be flagged.",
            call.=FALSE)
  n_min <- if (quad == "grid") 8 else 1
  if (!is.null(n_quad) &&
      (!is.numeric(n_quad) || length(n_quad) != 1L || !is.finite(n_quad) ||
       n_quad != round(n_quad) || n_quad < n_min))
    stop("rb_loo: `n_quad` must be NULL or a single integer >= ", n_min,
         " (quadrature nodes per random-effect dimension).", call.=FALSE)
  if (!is.numeric(quad_range) || length(quad_range) != 1L ||
      !is.finite(quad_range) || quad_range <= 0)
    stop("rb_loo: `quad_range` must be a single positive finite number ",
         "(RE grid half-width in prior SDs; default 6).", call.=FALSE)
  invisible(TRUE)
}

# Quadrature nodes per RE dimension. NULL takes the default for the method
# and dimension: adaptive 15 / 9 / 7 for p = 1 / 2 / 3 (validated against
# high-precision integration to < 1e-3 nats per fold; see
# tests/testthat/test-quadrature.R); grid 64 / 25 / 11, the 0.1.0 rule.
.rb_n_quad <- function(n_quad, quad, p) {
  if (!is.null(n_quad)) return(as.integer(n_quad))
  if (quad == "adaptive") switch(as.character(p), "1"=15L, "2"=9L, "3"=7L, 5L)
  else switch(as.character(p), "1"=64L, "2"=25L, "3"=11L, 9L)
}

# ---------------------------------------------------------------------
# PSIS-LOO fallback for models OUTSIDE the RB scope. RB-LOO cannot be
# computed, but plain PSIS-LOO is a valid (if potentially unreliable)
# computation for these fits, so instead of erroring we warn loudly and
# return an rb_loo object that is UNMISTAKABLY marked as PSIS-only: the
# RB-specific fields (pooling_factor, structural_leverage, elpd_rb,
# pareto_k) are all NA, only the PSIS/full fields are populated, and
# meta$fallback carries the reason. print.rb_loo surfaces this prominently.
# ---------------------------------------------------------------------
.rb_advice <- paste0(
  "PSIS-LOO can be unreliable on influential observations -- inspect the ",
  "Pareto-k diagnostics, and for folds with k>0.7 use reloo() or ",
  "loo_moment_match() to correct them.")

.rb_psis_fallback <- function(fit, reason, base_cut, loo_fun) {
  # Compute PSIS-LOO first: only warn "returning plain PSIS-LOO" if we actually
  # can. If loo() itself fails (e.g. NAs in the log-likelihood -- missing data,
  # an mi() imputation model, or a multivariate response), report that clearly
  # rather than emitting a misleading warning and then crashing in loo internals.
  lf <- tryCatch(suppressWarnings(loo_fun(fit)),
    error = function(e) stop(
      "rb_loo: RB-LOO does not apply to ", reason,
      ", and plain PSIS-LOO also failed on this fit:\n    ", conditionMessage(e),
      "\n  This usually means the pointwise log-likelihood contains NAs -- ",
      "e.g. missing data / an mi() imputation model, or a multivariate ",
      "response. Compute LOO directly on the relevant univariate sub-model ",
      "with loo()/reloo().", call. = FALSE))
  if (anyNA(lf$pointwise[, "elpd_loo"]))
    warning("rb_loo: the PSIS-LOO fallback has NA pointwise elpd for some ",
            "observations; the fit's log-likelihood is not fully defined.",
            call. = FALSE)
  warning("RB-LOO does not apply to ", reason, "; returning plain PSIS-LOO. ",
          .rb_advice, call.=FALSE)
  ek <- lf$pointwise[, "elpd_loo"]
  kk <- lf$diagnostics$pareto_k
  N  <- length(ek)
  fam <- tryCatch(fit$family$family, error=function(e) NA_character_)
  if (is.null(fam) || length(fam) != 1L) fam <- NA_character_
  structure(list(
    pooling_factor      = NA_real_,
    structural_leverage = NA_real_,
    pointwise           = data.frame(elpd_rb = rep(NA_real_, N), elpd_full = ek),
    diagnostics         = list(pareto_k = rep(NA_real_, N), pareto_k_full = kk),
    refit_flag          = kk > base_cut,
    estimates           = c(elpd_rb = NA_real_, elpd_full = sum(ek),
                            mcse_elpd_rb = NA_real_),
    loo_rb = NA, loo_full = lf,
    meta = list(family = fam, N = N, G = NA, base_cut = base_cut,
                fallback = reason)
  ), class = "rb_loo")
}

# ---------------------------------------------------------------------
# PSIS-LOO on a log-likelihood matrix, shared by all three engines.
#
# r_eff is the relative efficiency of the importance-weight draws, and it
# sets the PSIS tail length, so it moves BOTH the smoothed elpd and the
# Pareto-k. loo::relative_eff() needs the real chain ids to separate
# within-chain autocorrelation from between-chain variation; concatenating
# chains and declaring them one chain misestimates it, and the error grows
# exactly when chains disagree, i.e. the poor-mixing regime where k-hat
# reliability is the thing being measured.
#
# Measured on E-real (epilepsy, Poisson, 4 chains) the two conventions move
# the conditional k-hat by up to 0.058, enough to reclassify folds at the
# 0.7 cut; the RB side is essentially immune (elpd moves 1e-5). See
# analysis/measure_reff_convention.R. chain_id = NULL falls back to treating
# the draws as a single chain, which is correct for a genuinely single-chain
# fit and is the honest default when a backend does not expose the layout.
# ---------------------------------------------------------------------
.rb_loo_of <- function(L, chain_id = NULL, save_psis = FALSE) {
  S <- nrow(L); N <- ncol(L)
  cid <- if (is.null(chain_id) || length(chain_id) != S) rep(1L, S)
         else as.integer(chain_id)
  reff <- tryCatch(loo::relative_eff(exp(L), chain_id = cid),
                   error = function(e) rep(1, N))
  suppressWarnings(loo::loo(L, r_eff = reff, save_psis = save_psis))
}

# ---------------------------------------------------------------------
# Monte Carlo standard error of the total elpd_rb (Vehtari & Bockting 2026,
# eq. 2). Each fold's PSIS estimate is log p^_i, p^_i = SUM_s w~_{i,s} p_{i,s}
# with w~ the normalised smoothed weights and p_{i,s} = exp(L[s, i]). To
# first order its error is SUM_s psi_{i,s}, psi_{i,s} = w~_{i,s}
# (p_{i,s} / p^_i - 1), so the total's error is SUM_s Psi_s with
# Psi_s = SUM_i psi_{i,s}. The folds share the draws, so their errors are
# correlated, and summing the influences over folds before squaring keeps
# that covariance (summing per-fold variances would drop it):
#   MCSE^2 = SUM_s Psi_s^2 / r,
# r the relative efficiency ESS(Psi) / S of the chain-major draws.
# .rb_mcse_parts keeps Psi and the influences of the flagged folds, so that
# an exact refit of those folds (reloo) can remove them and add the refit's
# own Monte Carlo variance.
# ---------------------------------------------------------------------
.rb_mcse_parts <- function(L, lo, chain_id, flagged) {
  w <- stats::weights(lo$psis_object, log = FALSE, normalize = TRUE)   # S x N
  psi <- w * (exp(sweep(L, 2, lo$pointwise[, "elpd_loo"])) - 1)
  psi[!is.finite(psi)] <- 0
  idx <- which(flagged)
  list(Psi = rowSums(psi), psi_flagged = psi[, idx, drop = FALSE],
       flagged = idx, chain_id = chain_id)
}

.rb_mcse <- function(parts, drop = integer(0), extra_var = 0) {
  Psi <- parts$Psi
  k <- match(drop, parts$flagged)
  if (length(k)) Psi <- Psi - rowSums(parts$psi_flagged[, k, drop = FALSE])
  S <- length(Psi)
  nch <- if (is.null(parts$chain_id)) 1L else length(unique(parts$chain_id))
  r <- tryCatch(suppressWarnings(
         posterior::ess_basic(matrix(Psi, S %/% nch, nch))) / S,
       error = function(e) NA_real_)
  if (!is.finite(r) || r <= 0) r <- 1
  sqrt(sum(Psi^2) / r + extra_var)
}

# Build chain ids for draws stacked chain-major (all of chain 1, then chain
# 2, ...), which is what posterior::as_draws_matrix() and every backend's
# log_lik()/posterior_linpred() produce. Returns NULL -- meaning "treat as
# one chain" -- if the layout cannot be established, rather than guessing.
.rb_chain_id <- function(S, n_chains) {
  n <- suppressWarnings(as.integer(n_chains))
  if (length(n) != 1L || is.na(n) || n < 1L || S %% n != 0L) return(NULL)
  if (n == 1L) return(NULL)
  rep(seq_len(n), each = S %/% n)
}

# ---------------------------------------------------------------------
# core engine. All model-specific extraction is done by the S3 methods,
# which hand the engine plain arrays:
#   Lf    : S x N full conditional log-lik matrix   (from log_lik(fit))
#   y     : response (N)
#   gidx  : group index 1..G per obs (N)
#   etaF  : S x N fixed-effect linear predictor, link scale (re.form = NA)
#   sigu  : S draws of the RE standard deviation
#   sigma : S draws of residual SD           (gaussian only)
#   trials: N binomial trials                (binomial only)
#   mubar : N a-priori Fisher weight per obs (see .fisher_weight)
# ---------------------------------------------------------------------
.rb_engine <- function(Lf, y, gidx, etaF, sigu, family, sigma=NULL, trials=NULL,
                       mubar=NULL, base_cut=0.7, n_quad=NULL, quad_range=6,
                       chain_id=NULL, quad="adaptive", quad_check=TRUE) {
  # args are validated up front by the public S3 methods (.rb_validate_args)
  S <- nrow(etaF); N <- ncol(etaF); G <- max(gidx)
  loo_of <- function(L) .rb_loo_of(L, chain_id)
  n_quad <- .rb_n_quad(n_quad, quad, 1L)

  ## ---- RB-LOO: marginalise the RE block given each base draw ----
  Lrb <- matrix(0, S, N)
  engine <- "r"; Lrb_h <- NULL; Lrb_r <- NULL; quad_chk <- NULL
  if (family != "gaussian" && quad == "adaptive") {
    engine <- .rb_engine_choice()
    Lrb <- if (engine == "rust")
      .rb_loo_agq1_hcond(y, gidx, etaF, sigu, family, trials, n_quad)
    else .rb_loo_agq1_r(y, gidx, etaF, sigu, family, trials, n_quad)
    skew <- if (engine == "rust")
      .rb_skew_hcond(y, gidx, etaF, sigu, family, trials) else attr(Lrb, "skew")
    attr(Lrb, "skew") <- NULL
    if (engine == "both") {
      Lrb_h <- .rb_loo_agq1_hcond(y, gidx, etaF, sigu, family, trials, n_quad)
      Lrb_r <- Lrb                       # the engines are compared before the check
    }
    if (quad_check) {
      qc <- .rb_quad_check(Lrb, skew, y, gidx, etaF, sigu, family, trials,
                           n_quad, engine, loo_of)
      Lrb <- qc$L; quad_chk <- qc$info
    }
  }
  grid <- seq(-quad_range, quad_range, length.out = n_quad)   # standardised RE nodes
  lp0  <- -0.5 * grid^2                             # log N(u|0,sigu^2) up to const & Jacobian
  for (i in if (family == "gaussian" || quad == "grid") 1:N else integer(0)) {
    j <- gidx[i]; oth <- which(gidx==j); oth <- oth[oth!=i]
    if (family == "gaussian") {
      s2  <- sigma^2
      Smi <- if (length(oth))
                rowSums(outer(rep(1,S), y[oth]) - etaF[,oth,drop=FALSE]) / s2 else rep(0,S)
      Pmi <- 1/sigu^2 + length(oth)/s2
      Lrb[,i] <- dnorm(y[i], etaF[,i] + Smi/Pmi, sqrt(s2 + 1/Pmi), log=TRUE)
    } else {
      node <- outer(sigu, grid)                    # S x Q  : u = sigu * standardised node
      lp   <- matrix(lp0, S, n_quad, byrow=TRUE)
      for (o in oth) lp <- lp + .llk(y[o], etaF[,o] + node, family, trials[o])
      # self-normalised importance weights over the RE grid, guarded against
      # underflow (all-node -Inf rows -> uniform fallback) so no NaN escapes.
      mx  <- apply(lp, 1, max)
      fin <- is.finite(mx)
      w   <- exp(lp - ifelse(fin, mx, 0))
      rs  <- rowSums(w)
      ok  <- fin & is.finite(rs) & rs > 0
      if (any(ok))  w[ok, ]  <- w[ok, ] / rs[ok]
      if (any(!ok)) w[!ok, ] <- 1 / n_quad         # degenerate draw: fall back to prior
      pred <- rowSums(w * exp(.llk(y[i], etaF[,i] + node, family, trials[i])))
      Lrb[,i] <- log(pmax(pred, 1e-300))
    }
  }

  lf <- loo_of(Lf); lr <- .rb_loo_of(Lrb, chain_id, save_psis = TRUE)
  mc <- .rb_mcse_parts(Lrb, lr, chain_id, lr$diagnostics$pareto_k > base_cut)
  lr$psis_object <- NULL
  k_full <- lf$diagnostics$pareto_k; e_full <- lf$pointwise[,"elpd_loo"]
  k_base <- lr$diagnostics$pareto_k; e_rb   <- lr$pointwise[,"elpd_loo"]
  engine_check <- if (!is.null(Lrb_h))
    .rb_engine_compare(Lrb_r, Lrb_h, loo_of(Lrb_r), loo_of(Lrb_h), family, G)
    else NULL

  ## ---- a-priori pooling factor + structural leverage (fibr) ----
  su_h <- mean(sigu)
  w_i  <- if (family=="gaussian") rep(1/mean(sigma)^2, N) else mubar
  Wj   <- vapply(1:G, function(j) sum(w_i[gidx==j]) + 1/su_h^2, numeric(1))
  h_struct <- w_i / Wj[gidx]
  pi_j     <- (1/su_h^2) / Wj

  structure(list(
    pooling_factor      = pi_j[gidx],
    structural_leverage = h_struct,
    pointwise           = data.frame(elpd_rb=e_rb, elpd_full=e_full),
    diagnostics         = list(pareto_k=k_base, pareto_k_full=k_full),
    refit_flag          = (k_base > base_cut),
    estimates           = c(elpd_rb=sum(e_rb), elpd_full=sum(e_full),
                            mcse_elpd_rb=.rb_mcse(mc)),
    loo_rb=lr, loo_full=lf,
    meta = list(family=family, N=N, G=G, base_cut=base_cut, engine=engine, mcse=mc,
                engine_check=engine_check, quad_check=quad_chk)
  ), class="rb_loo")
}

# ---------------------------------------------------------------------
# Engine for the scalar random-intercept quadrature (non-Gaussian families,
# quad = "adaptive"), chosen by options(rbloo.engine = ...), or by the
# environment variable RBLOO_ENGINE when the option is unset:
#   "r"    (default) the R implementation in R/quadrature.R;
#   "rust" the hcond package: the same Gauss-Hermite rule, centring and
#          leverage refit rule (.rb_lev_cut, maximised over draws), so results
#          agree to rounding (about 1e-13 in tests); faster, and multithreaded
#          with options(rbloo.threads = k);
#   "both" a validation mode: computes both on the same draws, returns the R
#          result, records the discrepancy in meta$engine_check, and appends
#          it to the CSV file named by RBLOO_ENGINE_LOG if that is set.
# ---------------------------------------------------------------------
.rb_engine_choice <- function() {
  e <- getOption("rbloo.engine", Sys.getenv("RBLOO_ENGINE", "r"))
  if (!is.character(e) || length(e) != 1L || !e %in% c("r", "rust", "both"))
    stop("rbloo: option `rbloo.engine` must be \"r\", \"rust\" or \"both\".",
         call. = FALSE)
  if (e != "r" && !requireNamespace("hcond", quietly = TRUE))
    stop("rbloo: option `rbloo.engine = \"", e, "\"` needs the hcond package, ",
         "which is not installed.", call. = FALSE)
  e
}

.rb_loo_agq1_r <- function(y, gidx, etaF, sigu, family, trials, n_quad,
                           groups = unique(gidx)) {
  Lrb <- matrix(0, nrow(etaF), ncol(etaF))
  skew <- rep(NA_real_, max(gidx))
  rule <- .gh_rule(n_quad)
  for (j in groups) {
    idx <- which(gidx == j)
    Lj <- .rb_group_agq1(y[idx], etaF[, idx, drop=FALSE], sigu, family,
                         if (is.null(trials)) NULL else trials[idx], rule)
    skew[j] <- attr(Lj, "skew")
    Lrb[, idx] <- Lj
  }
  attr(Lrb, "skew") <- skew
  Lrb
}

.rb_loo_agq1_hcond <- function(y, gidx, etaF, sigu, family, trials, n_quad) {
  d <- hcond::hcond_data(y, gidx, family, trials = trials)
  L <- hcond::cond_loo(d, etaF, mu = 0, sigma = sigu, n_quad = n_quad,
                       lev_cut = .rb_lev_cut,
                       threads = getOption("rbloo.threads", 1L))
  nc <- attr(L, "nonconverged")
  if (!is.null(nc) && nc > 0L)
    warning("rbloo: hcond reported ", nc, " non-converged conditional-mode ",
            "solves; the affected folds are NaN.", call. = FALSE)
  matrix(as.numeric(L), nrow(L), ncol(L))
}

# Largest standardised skewness of each group's conditional over draws,
# from hcond's conditional-mode solve (the R engine gets it from .agq1).
.rb_skew_hcond <- function(y, gidx, etaF, sigu, family, trials) {
  d <- hcond::hcond_data(y, gidx, family, trials = trials)
  cm <- hcond::cond_mode(d, etaF, mu = 0, sigma = sigu,
                         threads = getOption("rbloo.threads", 1L))
  sk <- apply(abs(cm$t3) * cm$s^3, 2, max)
  out <- rep(NA_real_, max(gidx))
  out[as.integer(names(sk))] <- sk
  out
}

# RB-LOO log predictive for the folds of the given groups by hcond's
# adaptive Gauss-Kronrod integral (relative error about 1e-12). Each group
# is laid out as pseudo-groups, the whole group then each leave-one-out
# subset, so that one cond_log_marginal() call gives log Z_j and every
# log Z_{j\i}. Returns an S x N matrix with only those groups' columns set.
.rb_loo_adaptive_hcond <- function(y, gidx, etaF, sigu, family, trials, groups) {
  L <- matrix(0, nrow(etaF), ncol(etaF))
  for (j in groups) {
    idx <- which(gidx == j); nj <- length(idx)
    sets <- c(list(idx), if (nj > 1L) lapply(seq_len(nj), function(k) idx[-k]))
    cols <- unlist(sets)
    d <- hcond::hcond_data(y[cols], rep(seq_along(sets), lengths(sets)), family,
                           trials = if (is.null(trials)) NULL else trials[cols])
    lz <- hcond::cond_log_marginal(d, etaF[, cols, drop = FALSE], mu = 0,
                                   sigma = sigu, method = "adaptive",
                                   threads = getOption("rbloo.threads", 1L))
    nc <- attr(lz, "nonconverged")
    if (!is.null(nc) && nc > 0L)
      warning("rbloo: hcond reported ", nc, " non-converged conditional-mode ",
              "solves in the quadrature check; the affected folds are NaN.",
              call. = FALSE)
    L[, idx] <- if (nj == 1L) lz[, 1] else lz[, 1] - lz[, -1, drop = FALSE]
  }
  L
}

# ---------------------------------------------------------------------
# Quadrature self-check (scalar random intercept, non-Gaussian families).
#
# A Gauss-Hermite rule centred and scaled at the mode is exact for a
# Gaussian conditional; its error grows with the conditional's skewness,
# e.g. a few zero counts under a diffuse random effect. That error is
# invisible to the PSIS diagnostics (Vehtari & Bockting 2026, Sec. 8). Groups
# whose largest standardised skewness over draws exceeds .rb_skew_cut get
# their folds recomputed with an accurate rule, and the accurate values are
# substituted:
#   hcond engine: adaptive Gauss-Kronrod (hcond method = "adaptive");
#   R engine    : a Gauss-Hermite rule with 4x the nodes. Its residual error
#                 is estimated on the fold that changed most, against an
#                 own-rule 3x-node value, and a warning is raised if it
#                 exceeds .rb_quad_tol nats.
# ---------------------------------------------------------------------
# Cutoff calibrated against integrate() over 120 simulated Poisson and
# Bernoulli groups: below skewness 0.5 the 15-node rule's error in log Z was
# at most 5e-6 nats, rising to 1.4e-4 at 0.5-0.8 and 5.7e-3 at 1.2-2.
.rb_skew_cut <- 0.5
.rb_quad_tol <- 1e-3

.rb_quad_check <- function(Lrb, skew, y, gidx, etaF, sigu, family, trials,
                           n_quad, engine, loo_of) {
  grp <- which(skew > .rb_skew_cut)
  rust <- engine == "rust"
  info <- list(cutoff = .rb_skew_cut,
               method = if (rust) "adaptive Gauss-Kronrod (hcond)"
                        else sprintf("Gauss-Hermite, %d nodes", 4L * n_quad),
               max_skewness = max(skew, na.rm = TRUE),
               groups_checked = length(grp), folds_recomputed = 0L,
               folds_changed = 0L, max_abs_change = 0, total_abs_change = 0,
               net_change = 0, residual = NA_real_)
  if (!length(grp)) return(list(L = Lrb, info = info))
  cols <- which(gidx %in% grp)
  acc <- if (rust) .rb_loo_adaptive_hcond(y, gidx, etaF, sigu, family, trials, grp)
         else .rb_loo_agq1_r(y, gidx, etaF, sigu, family, trials, 4L * n_quad, grp)
  Lnew <- Lrb
  Lnew[, cols] <- acc[, cols]
  # PSIS-LOO works column by column, so these equal the final pointwise elpd
  e_old <- loo_of(Lrb[, cols, drop = FALSE])$pointwise[, "elpd_loo"]
  e_new <- loo_of(Lnew[, cols, drop = FALSE])$pointwise[, "elpd_loo"]
  d <- e_new - e_old
  info$folds_recomputed <- length(cols)
  info$folds_changed <- sum(d != 0)
  info$max_abs_change <- max(abs(d))
  info$total_abs_change <- sum(abs(d))
  info$net_change <- sum(d)
  if (!rust) {
    w <- which.max(abs(d)); i <- cols[w]
    idx <- which(gidx == gidx[i]); oth <- idx[idx != i]
    tr <- function(v) if (is.null(trials)) NULL else trials[v]
    rule3 <- .gh_rule(3L * n_quad)
    l3 <- .agq1(y[idx], etaF[, idx, drop = FALSE], sigu, family, tr(idx), rule3)$logZ -
          .agq1(y[oth], etaF[, oth, drop = FALSE], sigu, family, tr(oth), rule3)$logZ
    e3 <- loo_of(matrix(l3, ncol = 1L))$pointwise[, "elpd_loo"]
    info$residual <- abs(e_new[w] - e3)
    if (is.finite(info$residual) && info$residual > .rb_quad_tol)
      warning(sprintf(paste0(
        "rb_loo: quadrature check: after substituting a %d-node rule, the ",
        "worst fold (obs %d) still differs by %.1e nats from a %d-node rule. ",
        "Increase n_quad, or use the hcond engine (options(rbloo.engine = ",
        "\"rust\")), which integrates these folds adaptively."),
        4L * n_quad, i, info$residual, 3L * n_quad), call. = FALSE)
  }
  list(L = Lnew, info = info)
}

# Discrepancy between the two engines on the same draws (validation mode).
.rb_engine_compare <- function(Lr, Lh, lr, lh, family, G) {
  kr <- lr$diagnostics$pareto_k; kh <- lh$diagnostics$pareto_k
  er <- lr$pointwise[, "elpd_loo"]; eh <- lh$pointwise[, "elpd_loo"]
  cross <- which((kr > 0.7) != (kh > 0.7))
  chk <- data.frame(
    time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), script = .rb_script_name(),
    family = family, N = ncol(Lr), G = G, S = nrow(Lr),
    max_abs_loglik = .rb_max_absdiff(Lr, Lh), max_abs_elpd = .rb_max_absdiff(er, eh),
    abs_elpd_total = abs(sum(er) - sum(eh)), max_abs_khat = .rb_max_absdiff(kr, kh),
    n_khat_gt07_r = sum(kr > 0.7), n_khat_gt07_rust = sum(kh > 0.7),
    n_crossing_07 = length(cross), crossing_obs = paste(cross, collapse = ";"),
    stringsAsFactors = FALSE)
  log <- Sys.getenv("RBLOO_ENGINE_LOG")
  if (nzchar(log))
    utils::write.table(chk, log, sep = ",", row.names = FALSE,
                       col.names = !file.exists(log), append = file.exists(log))
  chk
}

# Largest absolute difference, counting equal values (including equal
# non-finite ones, e.g. k-hat = Inf on both sides) as no difference.
.rb_max_absdiff <- function(a, b) {
  d <- abs(a - b)
  d[(is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)] <- 0
  max(d)
}

.rb_script_name <- function() {
  a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(a)) basename(sub("^--file=", "", a[1])) else "interactive"
}

# =====================================================================
# Exact multivariate Gaussian RB-LOO.
#
# For a group with a p-vector of random effects u_j ~ N(0, Sigma) and RE design
# Z_j (n_j x p), the full conditional given hypers is exactly Gaussian:
#     Lambda_j = Sigma^{-1} + Z_j' Z_j / sigma^2      (p x p posterior precision)
#     V_j      = Lambda_j^{-1},   m_j = V_j Z_j' r_j / sigma^2
# Leaving out observation i downdates by rank one (Sherman-Morrison):
#     Lambda_j^{-i} = Lambda_j - z_i z_i' / sigma^2,  b_j^{-i} = b_j - z_i r_i/sigma^2
# and the leave-i-out predictive is exactly
#     y_i ~ N( eta_i + z_i' m_j^{-i},  sigma^2 + z_i' V_j^{-i} z_i ).
# No quadrature, no linearisation: this is exact for correlated random effects
# (random intercept + slopes). The scalar random-intercept downdate in
# .rb_engine is the p = 1 special case.
#
# Arrays: Z (N x p) RE design; Sig (S x p x p) draws of the RE covariance;
# sigma (S) residual SD; etaF (S x N) fixed predictor; Lf (S x N) conditional
# log-lik for the PSIS comparison. Cost is O(S * G) small p x p solves plus
# O(S * N) rank-1 updates.
# =====================================================================
.rb_engine_gaussian_mv <- function(Lf, y, gidx, etaF, Z, Sig, sigma, base_cut=0.7,
                                   chain_id=NULL) {
  S <- nrow(etaF); N <- ncol(etaF); p <- ncol(Z); G <- max(gidx)
  loo_of <- function(L) .rb_loo_of(L, chain_id)
  grp_idx <- split(seq_len(N), gidx)

  ## ---- RB-LOO: exact matrix downdate per group and draw ----
  Lrb <- matrix(0, S, N)
  for (j in seq_len(G)) {
    idx <- grp_idx[[j]]; if (is.null(idx)) next
    Zj  <- Z[idx, , drop=FALSE]; nj <- length(idx); ZtZ <- crossprod(Zj)
    for (s in seq_len(S)) {
      s2   <- sigma[s]^2
      Vinv <- solve(Sig[s, , ]) + ZtZ / s2          # Lambda_j
      V    <- solve(Vinv)                            # V_j (p x p)
      r    <- y[idx] - etaF[s, idx]                  # residuals (n_j)
      b    <- crossprod(Zj, r) / s2                  # Z_j' r_j / s2  (p)
      for (ii in seq_len(nj)) {
        zi    <- Zj[ii, ]
        Vz    <- as.numeric(V %*% zi)
        denom <- 1 - sum(zi * Vz) / s2               # > 0 always (see notes)
        Vmi   <- V + tcrossprod(Vz) / (s2 * denom)   # V_j^{-i} (Sherman-Morrison)
        mmi   <- as.numeric(Vmi %*% (b - zi * (r[ii] / s2)))
        pm    <- etaF[s, idx[ii]] + sum(zi * mmi)
        pv    <- s2 + sum(zi * (Vmi %*% zi))
        Lrb[s, idx[ii]] <- dnorm(y[idx[ii]], pm, sqrt(pv), log=TRUE)
      }
    }
  }

  lf <- loo_of(Lf); lr <- .rb_loo_of(Lrb, chain_id, save_psis = TRUE)
  mc <- .rb_mcse_parts(Lrb, lr, chain_id, lr$diagnostics$pareto_k > base_cut)
  lr$psis_object <- NULL
  k_full <- lf$diagnostics$pareto_k; e_full <- lf$pointwise[,"elpd_loo"]
  k_base <- lr$diagnostics$pareto_k; e_rb   <- lr$pointwise[,"elpd_loo"]

  ## ---- a-priori generalized leverage + pooling (posterior mean) ----
  # h_i = z_i' V_j z_i / sigma^2  (generalized hat value; reduces to the scalar
  # structural leverage when p = 1). pi_j = tr(Sigma^{-1} V_j)/p in (0,1],
  # the multivariate Gelman-Pardoe pooling factor (1 = fully pooled).
  Sbar <- apply(Sig, c(2, 3), mean); s2b <- mean(sigma)^2
  SbarInv <- solve(Sbar)
  h_struct <- numeric(N); pi_grp <- numeric(G)
  for (j in seq_len(G)) {
    idx <- grp_idx[[j]]; if (is.null(idx)) next
    Zj  <- Z[idx, , drop=FALSE]
    Vb  <- solve(SbarInv + crossprod(Zj) / s2b)
    for (ii in seq_along(idx)) h_struct[idx[ii]] <- sum(Zj[ii,] * (Vb %*% Zj[ii,])) / s2b
    pi_grp[j] <- sum(diag(SbarInv %*% Vb)) / p
  }

  structure(list(
    pooling_factor      = pi_grp[gidx],
    structural_leverage = h_struct,
    pointwise           = data.frame(elpd_rb=e_rb, elpd_full=e_full),
    diagnostics         = list(pareto_k=k_base, pareto_k_full=k_full),
    refit_flag          = (k_base > base_cut),
    estimates           = c(elpd_rb=sum(e_rb), elpd_full=sum(e_full),
                            mcse_elpd_rb=.rb_mcse(mc)),
    loo_rb=lr, loo_full=lf,
    meta = list(family="gaussian", N=N, G=G, base_cut=base_cut, p_re=p, mcse=mc)
  ), class="rb_loo")
}

# =====================================================================
# Multivariate GLMM RB-LOO by low-dimensional quadrature.
#
# For a group with a p-vector of random effects u_j ~ N(0, Sigma), RE design
# Z_j, and a non-Gaussian likelihood, the leave-i-out predictive
#   p(y_i | y_{j\i}, phi) = INT p(y_i | eta_i + z_i' u) p(u | y_{j\i}, phi) du
# has no closed form. We evaluate it by a self-normalised tensor-grid quadrature
# over the RE prior (the multivariate generalisation of the scalar quadrature in
# .rb_engine): standardised nodes z_k on a grid, whitened per draw by u = chol(Sigma) z,
# with the prior N(z|0,I) folded into the weights and the other-group-members'
# likelihood self-normalising the leave-i-out posterior. That fixed grid
# (quad = "grid", the 0.1.0 rule) is accurate only while the conditional is
# broad relative to the prior, so the default (quad = "adaptive") instead uses
# a tensor-product Gauss-Hermite rule at each draw's conditional mode
# (.rb_group_agqp in R/quadrature.R). Cost is O(S * N * K), K = nodes^p, so we
# cap at p <= 3.
# =====================================================================
.rb_engine_glmm_mv <- function(Lf, y, gidx, etaF, Z, Sig, family, trials=NULL,
                               mubar_W=NULL, base_cut=0.7, quad_range=6,
                               chain_id=NULL, quad="adaptive", n_quad=NULL,
                               quad_check=TRUE) {
  S <- nrow(etaF); N <- ncol(etaF); p <- ncol(Z); G <- max(gidx)
  # nodes per dim; grid mode keeps the 0.1.0 counts regardless of n_quad
  m  <- if (quad == "grid") .rb_n_quad(NULL, "grid", p) else .rb_n_quad(n_quad, quad, p)
  loo_of <- function(L) .rb_loo_of(L, chain_id)
  grp_idx <- split(seq_len(N), gidx)
  Lrb <- matrix(0, S, N); quad_chk <- NULL

  if (quad == "adaptive") {
    Lrb <- .rb_loo_agqp_r(y, gidx, etaF, Z, Sig, family, trials, m)
    skew <- attr(Lrb, "skew"); attr(Lrb, "skew") <- NULL
    if (quad_check) {
      qc <- .rb_quad_check_mv(Lrb, skew, y, gidx, etaF, Z, Sig, family, trials,
                              m, loo_of)
      Lrb <- qc$L; quad_chk <- qc$info
    }
  }

  Zgrid <- as.matrix(expand.grid(rep(list(seq(-quad_range, quad_range, length.out=m)), p)))
  K   <- nrow(Zgrid); tZg <- t(Zgrid)                    # p x K
  lp0 <- -0.5 * rowSums(Zgrid^2)                          # K: log N(z|0,I) up to const
  for (j in if (quad == "grid") seq_len(G) else integer(0)) {
    idx <- grp_idx[[j]]; if (is.null(idx)) next
    Zj  <- Z[idx, , drop=FALSE]; nj <- length(idx); yj <- y[idx]
    tr  <- if (!is.null(trials)) trials[idx] else NULL
    for (s in seq_len(S)) {
      U   <- t(chol(Sig[s, , ])) %*% tZg                 # p x K : u = chol(Sigma) z
      lin <- etaF[s, idx] + Zj %*% U                      # nj x K linear predictors
      ll  <- matrix(0, nj, K)
      for (o in seq_len(nj))
        ll[o, ] <- .llk(yj[o], lin[o, ], family, if (!is.null(tr)) tr[o] else NULL)
      csum <- colSums(ll)                                 # all-obs log-lik per node
      for (ii in seq_len(nj)) {
        lw <- lp0 + (csum - ll[ii, ])                     # leave-ii-out log-weight
        mx <- max(lw)
        if (!is.finite(mx)) { Lrb[s, idx[ii]] <- -690.776; next }
        w  <- exp(lw - mx); sw <- sum(w)
        if (!is.finite(sw) || sw <= 0) { Lrb[s, idx[ii]] <- -690.776; next }
        pred <- sum((w / sw) * exp(ll[ii, ]))
        Lrb[s, idx[ii]] <- log(max(pred, 1e-300))
      }
    }
  }

  lf <- loo_of(Lf); lr <- .rb_loo_of(Lrb, chain_id, save_psis = TRUE)
  mc <- .rb_mcse_parts(Lrb, lr, chain_id, lr$diagnostics$pareto_k > base_cut)
  lr$psis_object <- NULL
  k_full <- lf$diagnostics$pareto_k; e_full <- lf$pointwise[,"elpd_loo"]
  k_base <- lr$diagnostics$pareto_k; e_rb   <- lr$pointwise[,"elpd_loo"]

  ## ---- a-priori generalized leverage + pooling (Fisher weights, posterior mean) ----
  Sbar <- apply(Sig, c(2,3), mean); SbarInv <- solve(Sbar)
  h_struct <- numeric(N); pi_grp <- numeric(G)
  for (j in seq_len(G)) {
    idx <- grp_idx[[j]]; if (is.null(idx)) next
    Zj  <- Z[idx, , drop=FALSE]; Wj <- mubar_W[idx]
    Vb  <- solve(SbarInv + crossprod(Zj * sqrt(Wj)))      # (Sigma^-1 + Z'WZ)^-1
    for (ii in seq_along(idx))
      h_struct[idx[ii]] <- Wj[ii] * sum(Zj[ii,] * (Vb %*% Zj[ii,]))
    pi_grp[j] <- sum(diag(SbarInv %*% Vb)) / p
  }

  structure(list(
    pooling_factor      = pi_grp[gidx],
    structural_leverage = h_struct,
    pointwise           = data.frame(elpd_rb=e_rb, elpd_full=e_full),
    diagnostics         = list(pareto_k=k_base, pareto_k_full=k_full),
    refit_flag          = (k_base > base_cut),
    estimates           = c(elpd_rb=sum(e_rb), elpd_full=sum(e_full),
                            mcse_elpd_rb=.rb_mcse(mc)),
    loo_rb=lr, loo_full=lf,
    meta = list(family=family, N=N, G=G, base_cut=base_cut, p_re=p, mcse=mc,
                quad_check=quad_chk)
  ), class="rb_loo")
}

# Adaptive p-dimensional RB-LOO for the given groups, m nodes per dimension.
# Returns an S x N matrix with only those groups' columns set, with attribute
# "skew": each group's largest directional skewness over draws (length G).
.rb_loo_agqp_r <- function(y, gidx, etaF, Z, Sig, family, trials, m,
                           groups = unique(gidx)) {
  S <- nrow(etaF); p <- ncol(Z)
  Lrb <- matrix(0, S, ncol(etaF))
  skew <- rep(NA_real_, max(gidx))
  rule <- .gh_rule_p(m, p)
  for (j in groups) {
    idx <- which(gidx == j)
    Zj <- Z[idx, , drop=FALSE]; tr <- if (!is.null(trials)) trials[idx] else NULL
    sk <- 0
    for (s in seq_len(S)) {
      l <- .rb_group_agqp(y[idx], etaF[s, idx], Zj, matrix(Sig[s, , ], p, p),
                          family, tr, rule)
      sk <- max(sk, attr(l, "skew"))
      Lrb[s, idx] <- l
    }
    skew[j] <- sk
  }
  attr(Lrb, "skew") <- skew
  Lrb
}

# Quadrature self-check for p-dimensional blocks (see .rb_quad_check). The
# tensor rules for p = 2 and 3 have fewer nodes per dimension than the
# scalar rule (9 and 7 against 15), so their error grows faster with
# skewness and the cutoff is lower. Flagged groups are recomputed with
# .rb_quad_mult_mv times the nodes per dimension, and the residual of the
# fold that changed most is estimated against one multiple fewer.
# Calibrated against a 60^2 (p = 2) or 30^3 (p = 3) tensor rule over 300
# simulated Poisson and Bernoulli groups: below skewness 0.2 the default
# rule's largest fold error was 3e-5 nats, against 1.5e-4 (p = 2) and
# 9e-4 (p = 3) at 0.2-0.3 and 2e-3 to 5e-2 above 0.3. With 3x the nodes it
# was at most 3e-4 (p = 2) and 7e-4 (p = 3) up to skewness 1.2, and up to
# 2.6e-3 beyond; the residual estimate (3x against 2x) tracks it, so those
# cases are warned about.
.rb_skew_cut_mv <- 0.2
.rb_quad_mult_mv <- 3L

.rb_quad_check_mv <- function(Lrb, skew, y, gidx, etaF, Z, Sig, family, trials,
                              m, loo_of) {
  p <- ncol(Z)
  cut <- if (p == 1L) .rb_skew_cut else .rb_skew_cut_mv
  M <- .rb_quad_mult_mv
  grp <- which(skew > cut)
  info <- list(cutoff = cut,
               method = sprintf("tensor Gauss-Hermite, %d nodes per dimension", M * m),
               max_skewness = max(skew, na.rm = TRUE),
               groups_checked = length(grp), folds_recomputed = 0L,
               folds_changed = 0L, max_abs_change = 0, total_abs_change = 0,
               net_change = 0, residual = NA_real_)
  if (!length(grp)) return(list(L = Lrb, info = info))
  cols <- which(gidx %in% grp)
  acc <- .rb_loo_agqp_r(y, gidx, etaF, Z, Sig, family, trials, M * m, grp)
  Lnew <- Lrb
  Lnew[, cols] <- acc[, cols]
  e_old <- loo_of(Lrb[, cols, drop = FALSE])$pointwise[, "elpd_loo"]
  e_new <- loo_of(Lnew[, cols, drop = FALSE])$pointwise[, "elpd_loo"]
  d <- e_new - e_old
  info$folds_recomputed <- length(cols)
  info$folds_changed <- sum(d != 0)
  info$max_abs_change <- max(abs(d))
  info$total_abs_change <- sum(abs(d))
  info$net_change <- sum(d)
  # residual: the worst fold by its own (M - 1) x rule at every draw
  w <- which.max(abs(d)); i <- cols[w]
  idx <- which(gidx == gidx[i]); oth <- idx[idx != i]
  tr <- function(v) if (is.null(trials)) NULL else trials[v]
  rule <- .gh_rule_p((M - 1L) * m, p)
  l2 <- vapply(seq_len(nrow(etaF)), function(s) {
    Ss <- matrix(Sig[s, , ], p, p)
    .agqp(y[idx], etaF[s, idx], Z[idx, , drop = FALSE], Ss, family, tr(idx), rule)$logZ -
      .agqp(y[oth], etaF[s, oth], Z[oth, , drop = FALSE], Ss, family, tr(oth), rule)$logZ
  }, numeric(1))
  e2 <- loo_of(matrix(l2, ncol = 1L))$pointwise[, "elpd_loo"]
  info$residual <- abs(e_new[w] - e2)
  if (is.finite(info$residual) && info$residual > .rb_quad_tol)
    warning(sprintf(paste0(
      "rb_loo: quadrature check: after substituting a %d^%d-node rule, the ",
      "worst fold (obs %d) still differs by %.1e nats from a %d^%d-node rule. ",
      "Increase n_quad."),
      M * m, p, i, info$residual, (M - 1L) * m, p), call. = FALSE)
  list(L = Lnew, info = info)
}

# ---------------------------------------------------------------------
# Exact refit of the residual flagged folds (brms fits).
#
# One refit per flagged fold on data[-i, ]; the exact LOO predictive
# p(y_i | y_-i) -- the same estimand elpd_rb approximates -- is averaged over
# the refit posterior with the held-out random effect integrated per draw
# (.rb_exact_loo_brms, R/refit.R), not sampled from its prior as
# brms::reloo() does for a group the refit has lost. The exact values are
# substituted pointwise, pareto_k set to 0 and the fold flags cleared.
# ---------------------------------------------------------------------
.rb_reloo_merge <- function(out, loo_exact, idx, mcse = rep(NA_real_, length(idx))) {
  out$pointwise$elpd_rb[idx]    <- loo_exact$pointwise[idx, "elpd_loo"]
  out$estimates["elpd_rb"]      <- sum(out$pointwise$elpd_rb)
  out$diagnostics$pareto_k[idx] <- loo_exact$diagnostics$pareto_k[idx]
  out$refit_flag[idx]           <- FALSE
  out$loo_rb                    <- loo_exact
  out$meta$reloo_obs            <- idx
  # the refits use their own draws: their folds leave the shared-draw MCSE
  # and add their own variance (independent of the main draws and each other)
  if (!is.null(out$meta$mcse))
    out$estimates["mcse_elpd_rb"] <- .rb_mcse(out$meta$mcse, drop = idx,
                                              extra_var = sum(mcse^2))
  out
}

# substitute exact pointwise elpd into a copy of a loo object: pareto_k = 0
# (no importance sampling) and the estimates recomputed
.rb_loo_substitute <- function(lo, idx, e_exact) {
  lo$pointwise[idx, "elpd_loo"] <- e_exact
  if ("looic" %in% colnames(lo$pointwise))
    lo$pointwise[idx, "looic"] <- -2 * e_exact
  lo$diagnostics$pareto_k[idx] <- 0
  for (cn in intersect(rownames(lo$estimates), c("elpd_loo", "looic"))) {
    pw <- lo$pointwise[, cn]
    lo$estimates[cn, ] <- c(sum(pw), sqrt(length(pw) * stats::var(pw)))
  }
  lo
}

.rb_reloo_brms <- function(out, fit, base_cut) {
  idx <- which(out$refit_flag)
  if (!length(idx)) {
    message("rb_loo: reloo = TRUE, but no folds have RB-LOO k > ", base_cut,
            "; nothing to refit.")
    return(out)
  }
  message("rb_loo: refitting ", length(idx), " flagged fold(s) exactly (one ",
          "Stan refit per fold) ...")
  ex <- .rb_exact_loo_brms(fit, idx)
  .rb_reloo_merge(out, .rb_loo_substitute(out$loo_rb, idx, ex$elpd), idx, ex$mcse)
}

# per-family conditional log-likelihood on a matrix of linear predictors
.llk <- function(yv, eta, family, trials=NULL)
  switch(family,
    bernoulli = if (yv==1) plogis(eta, log.p=TRUE) else plogis(-eta, log.p=TRUE),
    binomial  = dbinom(yv, trials, plogis(eta), log=TRUE),
    poisson   = dpois(yv, exp(eta), log=TRUE),
    stop("unsupported family in .llk: ", family))

#' @export
print.rb_loo <- function(x, ...) {
  m <- x$meta
  # defensive helpers: never error on NA / empty / degenerate fields
  n_gt   <- function(v, t) sum(v > t, na.rm=TRUE)
  safemax <- function(v) { v <- v[is.finite(v)]; if (length(v)) max(v) else NA_real_ }
  fnum   <- function(v) if (length(v) && is.finite(v)) sprintf("%.1f", v) else "NA"
  fk     <- function(v) if (is.finite(v)) sprintf("%.2f", v) else "NA"
  fG     <- function(v) if (is.null(v) || length(v) != 1 || is.na(v)) "NA" else as.character(v)
  kf <- x$diagnostics$pareto_k_full; kb <- x$diagnostics$pareto_k

  ## ---- PSIS-LOO fallback: RB-LOO was NOT applied ----
  if (!is.null(m$fallback)) {
    cat("rb_loo  [PSIS-LOO fallback -- RB-LOO NOT applied]\n")
    cat(sprintf("  reason  : %s\n", m$fallback))
    cat(sprintf("  elpd (PSIS-LOO) = %s    (N=%s obs)\n",
                fnum(x$estimates["elpd_full"]), fG(m$N)))
    cat(sprintf("  PSIS-LOO : #(k>0.7) = %d  (max %s)\n",
                n_gt(kf, 0.7), fk(safemax(kf))))
    cat("  advice  : PSIS-LOO can be unreliable on influential observations;\n")
    cat("            for folds with k>0.7 use reloo() or loo_moment_match().\n")
    return(invisible(x))
  }

  cat(sprintf("rb_loo  (%s; N=%s obs, G=%s groups)\n",
              if (is.null(m$model)) paste(m$family, "GLMM")
              else sprintf("%s, %s", m$model, m$family),
              fG(m$N), fG(m$G)))
  mc <- x$estimates["mcse_elpd_rb"]
  cat(sprintf("  elpd_rb = %s%s    elpd_full(PSIS) = %s\n",
              fnum(x$estimates["elpd_rb"]),
              if (!is.na(mc) && is.finite(mc)) sprintf(" (MCSE %.2f)", mc) else "",
              fnum(x$estimates["elpd_full"])))
  cat(sprintf("  PSIS-LOO : #(k>0.7) = %d  (max %s)\n", n_gt(kf, 0.7), fk(safemax(kf))))
  cat(sprintf("  RB-LOO   : #(k>0.7) = %d  (max %s)   <- fiber failures removed\n",
              n_gt(kb, 0.7), fk(safemax(kb))))
  obs_list <- function(idx) {
    shown <- paste(utils::head(idx, 8L), collapse=", ")
    if (length(idx) > 8L)
      shown <- paste0(shown, ", ... [", length(idx) - 8L, " more]")
    shown
  }
  qc <- m$quad_check
  if (!is.null(qc)) {
    if (qc$groups_checked == 0L)
      cat(sprintf("  quad check: no skewed conditionals (max skewness %.3f <= %.2f)\n",
                  qc$max_skewness, qc$cutoff))
    else
      cat(sprintf(paste0("  quad check: %d group(s) skewed (max %.2f); %d fold(s) ",
                         "recomputed by %s;\n              max |change| %.1e, ",
                         "total %.1e nats\n"),
                  qc$groups_checked, qc$max_skewness, qc$folds_recomputed,
                  qc$method, qc$max_abs_change, qc$total_abs_change))
  }
  if (!is.null(m$reloo_obs))
    cat(sprintf("  reloo    : %d fold(s) refit exactly (obs %s); elpd_rb uses the exact values\n",
                length(m$reloo_obs), obs_list(m$reloo_obs)))
  n_flag <- sum(x$refit_flag, na.rm=TRUE)
  if (n_flag > 0L) {
    cat(sprintf("  refit_flag: %d fold(s) with RB-LOO k > %.2f (obs %s)\n",
                n_flag, m$base_cut, obs_list(which(x$refit_flag))))
    hint <- if (isTRUE(m$can_reloo))
      "-> rb_loo(fit, reloo = TRUE) refits these folds exactly (one refit per fold)."
    else if (identical(m$model, "smoothbp"))
      "-> exact refits need update.smoothbp_fit(); upgrade smoothbp, then rb_loo(fit, reloo = TRUE)."
    else if (identical(m$model, "mcp"))
      "-> no automated refit for mcp; re-run mcp() without each flagged obs."
    else
      "-> refit these folds exactly with reloo() or loo_moment_match()."
    cat("              ", hint, "\n", sep="")
  } else {
    cat(sprintf("  refit_flag: none (all RB-LOO k <= %.2f) -> no refits needed\n",
                m$base_cut))
  }
  invisible(x)
}
