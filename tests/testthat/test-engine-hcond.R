# The hcond engine (options(rbloo.engine = "rust")) must reproduce the R
# engine: same rule, centring and refit decision, so differences are rounding.

sim_engine_inputs <- function(family, seed) {
  set.seed(seed)
  n_j <- rep(c(1, 2, 5, 40), 3); G <- length(n_j)
  gidx <- rep(seq_len(G), n_j); N <- length(gidx); S <- 120
  x <- stats::rnorm(N); a <- stats::rnorm(G, 0, 1.3)
  trials <- if (family == "binomial") sample(1:12, N, TRUE) else NULL
  eta <- 0.2 + 0.5 * x + a[gidx]
  y <- switch(family,
    bernoulli = stats::rbinom(N, 1, stats::plogis(eta)),
    binomial  = stats::rbinom(N, trials, stats::plogis(eta)),
    poisson   = stats::rpois(N, exp(eta)))
  etaF <- outer(stats::rnorm(S, 0.2, 0.1), rep(1, N)) + outer(stats::rnorm(S, 0.5, 0.05), x)
  sigu <- exp(stats::rnorm(S, log(1.3), 0.15))
  Lf <- matrix(stats::rnorm(S * N, -1, 0.3), S, N)
  list(Lf = Lf, y = y, gidx = gidx, etaF = etaF, sigu = sigu, trials = trials,
       mubar = rep(0.25, N))
}

# quad_check = FALSE: these tests compare the engines' shared Gauss-Hermite
# rule; the check substitutes different accurate rules (test-quad-check.R).
run_engine <- function(engine, d, family, quad_check = FALSE) {
  old <- options(rbloo.engine = engine); on.exit(options(old))
  .rb_engine(d$Lf, d$y, d$gidx, d$etaF, d$sigu, family, trials = d$trials,
             mubar = d$mubar, quad_check = quad_check)
}

test_that("hcond engine reproduces the R engine for every non-Gaussian family", {
  skip_if_not_installed("hcond")
  for (fam in c("bernoulli", "binomial", "poisson")) {
    d <- sim_engine_inputs(fam, seed = 10)
    r <- run_engine("r", d, fam)
    h <- run_engine("rust", d, fam)
    expect_identical(r$meta$engine, "r")
    expect_identical(h$meta$engine, "rust")
    expect_lt(max(abs(r$pointwise$elpd_rb - h$pointwise$elpd_rb)), 1e-10)
    expect_lt(max(abs(r$diagnostics$pareto_k - h$diagnostics$pareto_k)), 1e-8)
    expect_identical(r$refit_flag, h$refit_flag)
    expect_equal(r$pointwise$elpd_full, h$pointwise$elpd_full)
  }
})

test_that("engine = 'both' returns the R result and records the discrepancy", {
  skip_if_not_installed("hcond")
  d <- sim_engine_inputs("poisson", seed = 11)
  log <- tempfile(fileext = ".csv")
  old_env <- Sys.getenv("RBLOO_ENGINE_LOG"); Sys.setenv(RBLOO_ENGINE_LOG = log)
  on.exit(Sys.setenv(RBLOO_ENGINE_LOG = old_env), add = TRUE)
  r <- run_engine("r", d, "poisson")
  b <- run_engine("both", d, "poisson")
  b2 <- run_engine("both", d, "poisson")
  expect_identical(b$pointwise, r$pointwise)
  chk <- b$meta$engine_check
  expect_lt(chk$max_abs_loglik, 1e-10)
  expect_lt(chk$max_abs_elpd, 1e-10)
  expect_equal(chk$n_khat_gt07_r, chk$n_khat_gt07_rust)
  expect_equal(chk$n_crossing_07, 0L)
  logged <- utils::read.csv(log)
  expect_equal(nrow(logged), 2L)
  expect_true(all(c("max_abs_loglik", "n_crossing_07", "script") %in% names(logged)))
})

test_that("the default engine is R and bad option values fail early", {
  d <- sim_engine_inputs("bernoulli", seed = 12)
  old <- options(rbloo.engine = NULL); on.exit(options(old))
  old_env <- Sys.getenv("RBLOO_ENGINE"); Sys.unsetenv("RBLOO_ENGINE")
  on.exit(if (nzchar(old_env)) Sys.setenv(RBLOO_ENGINE = old_env), add = TRUE)
  res <- .rb_engine(d$Lf, d$y, d$gidx, d$etaF, d$sigu, "bernoulli", mubar = d$mubar)
  expect_identical(res$meta$engine, "r")
  expect_null(res$meta$engine_check)
  expect_error(run_engine("julia", d, "bernoulli"), "rbloo.engine")
})

test_that("Gaussian models never touch the quadrature engine", {
  set.seed(13); S <- 50; gidx <- rep(1:4, each = 3); N <- 12
  y <- stats::rnorm(N); etaF <- matrix(0, S, N)
  old <- options(rbloo.engine = "rust"); on.exit(options(old))
  res <- .rb_engine(matrix(-1, S, N), y, gidx, etaF, rep(1, S), "gaussian", sigma = rep(1, S))
  expect_identical(res$meta$engine, "r")
})
