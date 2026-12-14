# =====================================================================
# The quadrature self-check (rb_loo(quad_check = TRUE)) on random-slope
# Poisson GLMMs (p = 2 random effects per group):
#   A. the small-count model of validate_mv_glmm.R (same data, seed, settings);
#   B. epilepsy with a patient random intercept and visit slope.
#
# Reports elpd_rb with and without the check against a reference: every fold
# integrated with a tensor Gauss-Hermite rule of 6x the default nodes per
# dimension (54^2 nodes). Writes quad_check_mv.rds.
# =====================================================================
suppressMessages({library(brms); library(loo); library(posterior)})
options(mc.cores = 4)
source("common.R")   # loads the package under development

fits <- list()
set.seed(21)
J <- 30; nj <- sample(c(2,2,3), J, replace=TRUE); N <- sum(nj); g <- rep(1:J, nj)
x <- rnorm(N)
a <- rnorm(J, 0, 1.0); b <- rnorm(J, 0, 0.8)
y <- rpois(N, exp(-0.3 + a[g] + (0.4 + b[g]) * x))
datA <- data.frame(y=y, x=x, g=factor(g))
fits$A <- brm(y ~ x + (1 + x | g), data=datA, family=poisson(),
              chains=4, iter=1500, refresh=0, seed=21, backend="rstan",
              save_pars=save_pars(all=TRUE), control=list(adapt_delta=0.95))

data(epilepsy, package = "brms")
epilepsy$zBase  <- as.numeric(scale(log(epilepsy$Base)))
epilepsy$zAge   <- as.numeric(scale(log(epilepsy$Age)))
epilepsy$zVisit <- as.numeric(scale(as.numeric(epilepsy$visit)))
fits$B <- brm(count ~ zBase*Trt + zAge + zVisit + (1 + zVisit | patient),
              data=epilepsy, family=poisson(), chains=4, iter=1500, refresh=0,
              seed=7, backend="rstan", save_pars=save_pars(all=TRUE),
              control=list(adapt_delta=0.95))

timed <- function(expr) {
  t0 <- Sys.time(); v <- expr
  list(v = v, s = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
out <- list()
for (nm in names(fits)) {
  fit <- fits[[nm]]
  off <- timed(rb_loo(fit, quad_check = FALSE))
  on  <- timed(rb_loo(fit, quad_check = TRUE))
  # reference: every fold with 6x the nodes per dimension
  sdat <- standata(fit)
  gidx <- as.integer(sdat$J_1); Z <- cbind(sdat$Z_1_1, sdat$Z_1_2)
  etaF <- posterior_linpred(fit, re_formula = NA)
  Sig  <- .rb_re_cov_draws(fit, as_draws_matrix(fit))
  cid  <- rep(seq_len(4), each = nrow(etaF) / 4)
  ref  <- timed(.rb_loo_agqp_r(sdat$Y, gidx, etaF, Z, Sig, "poisson", NULL,
                               6L * .rb_n_quad(NULL, "adaptive", 2L)))
  eref <- .rb_loo_of(ref$v, cid)$pointwise[, "elpd_loo"]
  e_off <- off$v$pointwise$elpd_rb; e_on <- on$v$pointwise$elpd_rb
  qc <- on$v$meta$quad_check
  sk <- attr(ref$v, "skew")
  cat(sprintf("\n=========== model %s: %d obs, %d groups, p = 2 ===========\n",
              nm, length(gidx), max(gidx)))
  cat(sprintf("group skewness (max over draws): median %.2f, 90%% %.2f, max %.2f\n",
              stats::median(sk), stats::quantile(sk, 0.9), max(sk)))
  cat(sprintf("groups over the cutoff %.2f: %d of %d; folds recomputed %d\n",
              qc$cutoff, qc$groups_checked, max(gidx), qc$folds_recomputed))
  cat(sprintf("elpd_rb: check off %.6f | check on %.6f | reference %.6f\n",
              sum(e_off), sum(e_on), sum(eref)))
  cat(sprintf("max |pointwise - reference| (nats): off %.2e | on %.2e\n",
              max(abs(e_off - eref)), max(abs(e_on - eref))))
  cat(sprintf("|total - reference| (nats): off %.2e | on %.2e\n",
              abs(sum(e_off - eref)), abs(sum(e_on - eref))))
  cat(sprintf("check: max |change| %.2e, total %.2e, net %.2e; residual (3x vs 2x) %.2e\n",
              qc$max_abs_change, qc$total_abs_change, qc$net_change, qc$residual))
  cat(sprintf("seconds: off %.1f | on %.1f | reference %.1f\n", off$s, on$s, ref$s))
  out[[nm]] <- list(e_off = e_off, e_on = e_on, eref = eref, skew = sk,
                    quad_check = qc, seconds = c(off = off$s, on = on$s, ref = ref$s))
}
saveRDS(out, "quad_check_mv.rds")
save_session("quad_check_mv")
