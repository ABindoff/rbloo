# The quadrature self-check (quad_check = TRUE): groups whose conditional is
# skewed get their folds recomputed with an accurate rule.

# Poisson zeros under a diffuse random effect (sigma_u about 4): singleton
# and two-observation groups of zeros, whose conditionals are strongly
# skewed, next to two large groups with about 1200 expected counts each,
# whose are not (for Poisson data the skewness is about 1 / sqrt(total
# expected count)).
sim_skewed <- function(seed = 21, S = 40) {
  set.seed(seed)
  n_j <- c(1, 1, 1, 2, 60, 60); G <- length(n_j)
  gidx <- rep(seq_len(G), n_j); N <- length(gidx)
  x <- stats::rnorm(N)
  a <- c(rep(-3, 4), 2.5, 2.4)
  y <- stats::rpois(N, exp(0.5 + 0.3 * x + a[gidx]))
  y[gidx <= 4] <- 0
  etaF <- outer(stats::rnorm(S, 0.5, 0.05), rep(1, N)) +
          outer(stats::rnorm(S, 0.3, 0.02), x)
  sigu <- 4 * exp(stats::rnorm(S, 0, 0.05))
  list(Lf = matrix(stats::rnorm(S * N, -1, 0.3), S, N), y = y, gidx = gidx,
       etaF = etaF, sigu = sigu, mubar = rep(1, N))
}

# Exact RB-LOO log predictive of fold i by stats::integrate(), every draw.
exact_fold <- function(d, i) {
  idx <- which(d$gidx == d$gidx[i]); oth <- idx[idx != i]
  logZ <- function(set, s) {
    if (!length(set)) return(0)
    f <- function(u) vapply(u, function(v)
      exp(sum(stats::dpois(d$y[set], exp(d$etaF[s, set] + v), log = TRUE))), 0) *
      stats::dnorm(u, 0, d$sigu[s])
    log(stats::integrate(f, -Inf, Inf, rel.tol = 1e-12, abs.tol = 0,
                         subdivisions = 2000L)$value)
  }
  vapply(seq_len(nrow(d$etaF)), function(s) logZ(idx, s) - logZ(oth, s), 0)
}

# The simulated draws are independent, so posterior caps their ESS; that
# warning is muffled, any other is kept.
quiet_ess <- function(expr) withCallingHandlers(expr, warning = function(w)
  if (grepl("ESS has been capped", conditionMessage(w))) invokeRestart("muffleWarning"))

run_qc <- function(d, engine = "r", quad_check = TRUE, family = "poisson") {
  old <- options(rbloo.engine = engine); on.exit(options(old))
  quiet_ess(.rb_engine(d$Lf, d$y, d$gidx, d$etaF, d$sigu, family, trials = d$trials,
                       mubar = d$mubar, quad_check = quad_check))
}

test_that("skewed Poisson-zero groups trigger the check and are corrected", {
  d <- sim_skewed()
  skewed <- which(d$gidx <= 4)
  L_exact <- vapply(skewed, function(i) exact_fold(d, i), numeric(nrow(d$etaF)))
  e_exact <- quiet_ess(.rb_loo_of(L_exact))$pointwise[, "elpd_loo"]

  on <- run_qc(d)
  off <- run_qc(d, quad_check = FALSE)
  qc <- on$meta$quad_check
  expect_equal(qc$groups_checked, 4L)
  expect_equal(qc$folds_recomputed, length(skewed))
  expect_gt(qc$max_skewness, 1)
  expect_lt(qc$residual, 1e-3)
  expect_lt(max(abs(on$pointwise$elpd_rb[skewed] - e_exact)), 1e-4)
  # the 15-node rule alone misses by more than the corrected one
  expect_gt(max(abs(off$pointwise$elpd_rb[skewed] - e_exact)), 5e-4)
  expect_equal(qc$max_abs_change,
               max(abs(on$pointwise$elpd_rb - off$pointwise$elpd_rb)))
  # the large groups are not touched
  big <- which(d$gidx > 4)
  expect_identical(on$pointwise$elpd_rb[big], off$pointwise$elpd_rb[big])
  expect_null(off$meta$quad_check)
  expect_output(print(on), "quad check: 4 group")

  skip_if_not_installed("hcond")
  h <- run_qc(d, engine = "rust")
  expect_identical(h$meta$quad_check$groups_checked, 4L)
  expect_true(is.na(h$meta$quad_check$residual))
  expect_lt(max(abs(h$pointwise$elpd_rb[skewed] - e_exact)), 1e-6)
})

test_that("near-Gaussian conditionals do not trigger the check", {
  set.seed(22)
  S <- 40; n_j <- rep(8, 5); gidx <- rep(seq_along(n_j), n_j); N <- length(gidx)
  trials <- rep(30, N)
  etaF <- matrix(stats::rnorm(S, 0, 0.02), S, N)
  sigu <- 0.3 * exp(stats::rnorm(S, 0, 0.05))
  y <- stats::rbinom(N, trials, stats::plogis(stats::rnorm(length(n_j), 0, 0.3)[gidx]))
  d <- list(Lf = matrix(stats::rnorm(S * N, -1, 0.3), S, N), y = y, gidx = gidx,
            etaF = etaF, sigu = sigu, trials = trials, mubar = rep(1, N))
  on <- run_qc(d, family = "binomial")
  off <- run_qc(d, family = "binomial", quad_check = FALSE)
  expect_equal(on$meta$quad_check$groups_checked, 0L)
  expect_lt(on$meta$quad_check$max_skewness, 0.05)
  expect_identical(on$pointwise, off$pointwise)
  expect_identical(on$diagnostics, off$diagnostics)
  expect_identical(on$loo_rb, off$loo_rb)
  expect_output(print(on), "no skewed conditionals")
})

test_that("R and hcond engines agree after the check", {
  skip_if_not_installed("hcond")
  d <- sim_skewed(seed = 23)
  r <- run_qc(d, engine = "r")
  h <- run_qc(d, engine = "rust")
  expect_equal(r$meta$quad_check$groups_checked, h$meta$quad_check$groups_checked)
  expect_lt(max(abs(r$pointwise$elpd_rb - h$pointwise$elpd_rb)), 1e-4)
})

test_that("the check covers random intercept + slope blocks (p = 2)", {
  set.seed(24)
  S <- 12; n_j <- c(1, 2, 2, 40); G <- length(n_j)
  gidx <- rep(seq_len(G), n_j); N <- length(gidx)
  Z <- cbind(1, stats::rnorm(N))
  y <- stats::rpois(N, exp(2 + 0.2 * Z[, 2])); y[gidx <= 3] <- 0
  etaF <- matrix(stats::rnorm(S, -1, 0.05), S, N)
  Sig <- array(0, c(S, 2, 2))
  for (s in seq_len(S)) Sig[s, , ] <- diag(c(9, 4)) * exp(stats::rnorm(1, 0, 0.05))
  etaF[, gidx == 4] <- etaF[, gidx == 4] + 3
  run_mv <- function(qc) quiet_ess(.rb_engine_glmm_mv(
    matrix(stats::rnorm(S * N, -1, 0.3), S, N), y, gidx, etaF, Z, Sig, "poisson",
    mubar_W = rep(1, N), quad_check = qc))
  on <- run_mv(TRUE); off <- run_mv(FALSE)
  qc <- on$meta$quad_check
  expect_equal(qc$cutoff, .rb_skew_cut_mv)
  expect_equal(qc$groups_checked, 3L)
  expect_lt(qc$residual, 1e-3)
  expect_null(off$meta$quad_check)
  # reference: every fold with 6x the nodes per dimension
  ref <- .rb_loo_agqp_r(y, gidx, etaF, Z, Sig, "poisson", NULL,
                        6L * .rb_n_quad(NULL, "adaptive", 2L))
  e_ref <- quiet_ess(.rb_loo_of(ref))$pointwise[, "elpd_loo"]
  small <- which(gidx <= 3)
  expect_lt(max(abs(on$pointwise$elpd_rb[small] - e_ref[small])), 1e-4)
  expect_gt(max(abs(off$pointwise$elpd_rb[small] - e_ref[small])), 5e-4)
  big <- which(gidx == 4)
  expect_identical(on$pointwise$elpd_rb[big], off$pointwise$elpd_rb[big])
  expect_output(print(on), "quad check: 3 group")
})

test_that("quad_check is validated", {
  expect_error(.rb_validate_args(0.7, NULL, 6, quad_check = NA), "quad_check")
  expect_error(.rb_validate_args(0.7, NULL, 6, quad_check = "yes"), "quad_check")
})
