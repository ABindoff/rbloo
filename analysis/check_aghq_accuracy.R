# =====================================================================
# Quadrature accuracy on the observation-level epilepsy model (E-real OLRE).
#
# Every observation is its own group, so the RB-LOO log predictive of fold i
# is exactly log Z_i, the group's marginal likelihood. hcond's adaptive
# Gauss-Kronrod integral (relative error about 1e-12) therefore gives the
# exact RB-LOO matrix, against which the paper's 15-node adaptive
# Gauss-Hermite rule (and 41 nodes, the paper's convergence check) is
# measured fold by fold and draw by draw, not only in the total.
# Section 4 measures rb_loo()'s quadrature self-check (quad_check = TRUE,
# rbloo 0.3.0) against the same exact matrix, under both engines.
#
# Same model, data, seed and sampler settings as ereal_epilepsy_olre.R.
# Needs brms and hcond. Writes check_aghq_accuracy.rds and prints a summary.
# =====================================================================
suppressMessages({library(brms); library(loo); library(posterior); library(hcond)})
options(mc.cores = 4)
source("common.R")   # loads the package under development

data(epilepsy, package = "brms")
epilepsy$zBase <- as.numeric(scale(log(epilepsy$Base)))
epilepsy$zAge  <- as.numeric(scale(log(epilepsy$Age)))
epilepsy$obs   <- factor(seq_len(nrow(epilepsy)))

fit <- brm(count ~ zBase*Trt + zAge + (1|obs), data = epilepsy,
           family = poisson(), chains = 4, iter = 2000, refresh = 0, seed = 7,
           backend = "rstan", save_pars = save_pars(all = TRUE),
           control = list(adapt_delta = 0.99, max_treedepth = 12))

rb <- rb_loo(fit, quad_check = FALSE)                # the 15-node rule alone (R engine)
y    <- epilepsy$count
N    <- length(y)
etaF <- posterior_linpred(fit, re_formula = NA)      # S x N fixed-effect predictor
sigu <- as.numeric(as_draws_matrix(fit, variable = "sd_obs__Intercept"))
cid  <- rep(seq_len(4), each = nrow(etaF) / 4)
S    <- nrow(etaF)

# 1. The inputs reproduce rb_loo()'s own RB-LOO (guards the extraction).
L15 <- .rb_loo_agq1_r(y, seq_len(N), etaF, sigu, "poisson", NULL, 15L)
lr15 <- .rb_loo_of(L15, cid)
gap <- max(abs(lr15$pointwise[, "elpd_loo"] - rb$pointwise$elpd_rb))
cat(sprintf("extraction check: max |elpd(15 nodes, rebuilt) - rb_loo()| = %.1e\n", gap))
stopifnot(gap < 1e-8)

# 2. 41 nodes, and the exact (adaptive) integral.
L41 <- .rb_loo_agq1_r(y, seq_len(N), etaF, sigu, "poisson", NULL, 41L)
d   <- hcond_data(y, epilepsy$obs, "poisson")
Lex <- cond_log_marginal(d, etaF, mu = 0, sigma = sigu, method = "adaptive",
                         threads = 4)[, as.character(epilepsy$obs)]
stopifnot(attr(Lex, "nonconverged") %in% c(NULL, 0))
Lex <- matrix(as.numeric(Lex), S, N)
lr41 <- .rb_loo_of(L41, cid); lrex <- .rb_loo_of(Lex, cid)
e15 <- lr15$pointwise[, "elpd_loo"]; e41 <- lr41$pointwise[, "elpd_loo"]
eex <- lrex$pointwise[, "elpd_loo"]

# 3. Where is the 15-node rule worst? Per draw and fold, against the
#    conditional's standardised skewness |t3| s^3 at the mode.
md   <- cond_mode(d, etaF, mu = 0, sigma = sigu, threads = 4)
skew <- matrix(abs(as.numeric(md$t3)) * as.numeric(md$s)^3, S, N)  # same column order as d
skew <- skew[, match(as.character(epilepsy$obs), colnames(md$t3))]
err15 <- abs(L15 - Lex)
bins <- cut(skew, c(0, 0.05, 0.1, 0.2, 0.5, Inf), include.lowest = TRUE)
by_skew <- tapply(err15, bins, function(v) c(n = length(v), max = max(v), q99 = stats::quantile(v, 0.99)))

z <- readRDS("ereal_epilepsy_olre.rds")              # the published run
hi <- z$hi
cat("\n=========== 15-node AGHQ accuracy, epilepsy OLRE ===========\n")
cat(sprintf("draws x folds: %d x %d; sigma_u posterior median %.2f (90%% %.2f-%.2f)\n",
            S, N, stats::median(sigu), stats::quantile(sigu, 0.05), stats::quantile(sigu, 0.95)))
cat(sprintf("log-lik matrix, max |15 - exact| = %.2e   max |41 - exact| = %.2e\n",
            max(err15), max(abs(L41 - Lex))))
cat(sprintf("pointwise elpd,  max |15 - exact| = %.2e   max |41 - exact| = %.2e\n",
            max(abs(e15 - eex)), max(abs(e41 - eex))))
cat(sprintf("total elpd:  15 nodes %.6f   41 nodes %.6f   exact %.6f\n", sum(e15), sum(e41), sum(eex)))
cat(sprintf("RB k-hat > 0.7: 15 nodes %d, exact %d; max |k15 - kex| = %.2e\n",
            sum(lr15$diagnostics$pareto_k > 0.7), sum(lrex$diagnostics$pareto_k > 0.7),
            max(abs(lr15$diagnostics$pareto_k - lrex$diagnostics$pareto_k))))
cat(sprintf("RMSE vs exact refit on the %d high-k folds: 15 nodes %.4f, exact integral %.4f\n",
            length(hi), rmse(e15[hi], z$e_gold[hi]), rmse(eex[hi], z$e_gold[hi])))
cat("\n|15 - exact| per draw and fold, by standardised skewness of the conditional:\n")
print(do.call(rbind, by_skew), digits = 3)

# 4. The quadrature self-check: rb_loo() substitutes an accurate rule for
#    groups whose conditional skewness exceeds the cutoff.
qc_run <- function(engine) {
  old <- options(rbloo.engine = engine); on.exit(options(old))
  rb_loo(fit)
}
rbq_r <- qc_run("r"); rbq_h <- qc_run("rust")
eq_r <- rbq_r$pointwise$elpd_rb; eq_h <- rbq_h$pointwise$elpd_rb
qc <- rbq_r$meta$quad_check
cat("
=========== quadrature self-check (quad_check = TRUE) ===========
")
cat(sprintf("groups over the skewness cutoff %.2f: %d of %d (max skewness %.3f)
",
            qc$cutoff, qc$groups_checked, N, qc$max_skewness))
cat(sprintf("pointwise elpd, max |corrected - exact|: R engine (%s) %.2e, hcond %.2e
",
            qc$method, max(abs(eq_r - eex)), max(abs(eq_h - eex))))
cat(sprintf("total elpd: R engine %.6f   hcond %.6f   exact %.6f
",
            sum(eq_r), sum(eq_h), sum(eex)))
cat(sprintf("R engine: max |change| %.2e, total %.2e nats; residual (4x vs 3x) %.2e
",
            qc$max_abs_change, qc$total_abs_change, qc$residual))

saveRDS(list(e15 = e15, e41 = e41, eex = eex, max_err_loglik = max(err15),
             by_skew = by_skew, sigu = sigu, gap = gap,
             eq_r = eq_r, eq_h = eq_h, quad_check_r = qc,
             quad_check_h = rbq_h$meta$quad_check),
        "check_aghq_accuracy.rds")
save_session("check_aghq_accuracy")
