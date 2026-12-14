# Monte Carlo standard error of the total elpd_rb (estimates["mcse_elpd_rb"]).

# A Poisson random-intercept design with independent draws of the base
# parameters. The MCSE describes the spread of elpd_rb over independent
# draw sets from the same distribution, whatever that distribution is, so
# the draws need not be an exact posterior.
mcse_design <- function(seed = 31) {
  set.seed(seed)
  n_j <- c(1, 2, 3, rep(5, 9)); gidx <- rep(seq_along(n_j), n_j)
  N <- length(gidx); x <- stats::rnorm(N)
  y <- stats::rpois(N, exp(0.3 + 0.4 * x + stats::rnorm(length(n_j), 0, 0.7)[gidx]))
  list(y = y, gidx = gidx, x = x, N = N)
}
mcse_draws <- function(des, S) {
  b0 <- stats::rnorm(S, 0.3, 0.25); b1 <- stats::rnorm(S, 0.4, 0.15)
  etaF <- outer(b0, rep(1, des$N)) + outer(b1, des$x)
  sigu <- 0.7 * exp(stats::rnorm(S, 0, 0.3))
  list(etaF = etaF, sigu = sigu,
       Lf = matrix(stats::dpois(rep(des$y, each = S), exp(etaF), log = TRUE), S))
}
quiet_ess <- function(expr) withCallingHandlers(expr, warning = function(w)
  if (grepl("ESS has been capped", conditionMessage(w))) invokeRestart("muffleWarning"))
run_mcse <- function(des, dr)
  quiet_ess(.rb_engine(dr$Lf, des$y, des$gidx, dr$etaF, dr$sigu, "poisson",
                       mubar = rep(1, des$N), quad_check = FALSE))

test_that("MCSE of elpd_rb matches the spread over independent draw sets", {
  skip_on_cran()
  des <- mcse_design()
  set.seed(32)
  reps <- lapply(1:50, function(r) {
    o <- run_mcse(des, mcse_draws(des, 400))
    c(o$estimates["elpd_rb"], o$estimates["mcse_elpd_rb"])
  })
  reps <- do.call(rbind, reps)
  ratio <- mean(reps[, "mcse_elpd_rb"]) / stats::sd(reps[, "elpd_rb"])
  expect_gt(ratio, 0.7)
  expect_lt(ratio, 1.4)
})

test_that("MCSE keeps the covariance between folds", {
  des <- mcse_design()
  set.seed(33)
  dr <- mcse_draws(des, 400)
  o <- run_mcse(des, dr)
  expect_true(is.finite(o$estimates["mcse_elpd_rb"]))
  expect_equal(length(o$meta$mcse$Psi), 400L)
  expect_null(o$loo_rb$psis_object)
  expect_output(print(o), "MCSE")
  # the folds share the draws of the base parameters, which move every fold
  # together, so their errors are positively correlated and the total
  # exceeds the independent-fold value from the same influences
  L <- .rb_loo_agq1_r(des$y, des$gidx, dr$etaF, dr$sigu, "poisson", NULL, 15L)
  attr(L, "skew") <- NULL
  p <- .rb_mcse_parts(L, quiet_ess(.rb_loo_of(L, save_psis = TRUE)), NULL,
                      rep(TRUE, des$N))
  expect_equal(p$Psi, o$meta$mcse$Psi)
  expect_gt(sum(p$Psi^2), 1.3 * sum(p$psi_flagged^2))
})

test_that("reloo replaces the refitted folds' share of the MCSE", {
  des <- mcse_design()
  set.seed(34)
  o <- run_mcse(des, mcse_draws(des, 400))
  mc <- o$meta$mcse
  # pretend two folds were flagged and refitted with a known MCSE
  idx <- c(1L, 2L)
  mc$flagged <- idx
  mc$psi_flagged <- matrix(0, length(mc$Psi), 2L)
  o$meta$mcse <- mc
  ex <- .rb_loo_substitute(o$loo_rb, idx, o$pointwise$elpd_rb[idx])
  m <- .rb_reloo_merge(o, ex, idx, mcse = c(0.3, 0.4))
  expect_equal(unname(m$estimates["mcse_elpd_rb"]),
               sqrt(unname(o$estimates["mcse_elpd_rb"])^2 + 0.3^2 + 0.4^2))
})
