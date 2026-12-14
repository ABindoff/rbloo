# =====================================================================
# Monte Carlo standard error of elpd_rb (estimates["mcse_elpd_rb"]) on
# E-real: the patient-level epilepsy Poisson GLMM of ereal_epilepsy.R (same
# model, data, seed and sampler settings).
#
# Compares the MCSE with covariance against the independent-fold value
# (square root of the summed per-fold MCSE^2 that loo reports) and against a
# rough empirical check: elpd_rb recomputed on each chain's draws alone,
# whose spread over the 4 chains, divided by sqrt(4), estimates the
# full-run MCSE (4 values, so only to within a factor of about 2).
# Writes mcse_ereal.rds.
# =====================================================================
suppressMessages({library(brms); library(loo); library(posterior)})
options(mc.cores = 4)
source("common.R")   # loads the package under development

data(epilepsy, package = "brms")
epilepsy$zBase <- as.numeric(scale(log(epilepsy$Base)))
epilepsy$zAge  <- as.numeric(scale(log(epilepsy$Age)))

fit <- brm(count ~ zBase*Trt + zAge + (1|patient), data = epilepsy,
           family = poisson(), chains = 4, iter = 1500, refresh = 0, seed = 7,
           backend = "rstan", save_pars = save_pars(all = TRUE),
           control = list(adapt_delta = 0.95))

rb <- rb_loo(fit)
print(rb)

y    <- epilepsy$count
gidx <- as.integer(factor(epilepsy$patient))
etaF <- posterior_linpred(fit, re_formula = NA)
sigu <- as.numeric(as_draws_matrix(fit, variable = "sd_patient__Intercept"))
Lf   <- log_lik(fit)
S    <- nrow(etaF); cid <- rep(seq_len(4), each = S / 4)
per_chain <- vapply(1:4, function(k) {
  s <- cid == k
  o <- .rb_engine(Lf[s, ], y, gidx, etaF[s, ], sigu[s], "poisson",
                  mubar = rep(1, length(y)))
  unname(o$estimates["elpd_rb"])
}, numeric(1))

indep <- sqrt(sum(rb$loo_rb$pointwise[, "mcse_elpd_loo"]^2))
cat("\n=========== MCSE of elpd_rb on E-real (epilepsy, patient RE) ===========\n")
cat(sprintf("draws %d (4 chains), folds %d\n", S, length(y)))
cat(sprintf("elpd_rb %.3f nats; MCSE with covariance %.3f nats; independent folds %.3f nats\n",
            rb$estimates["elpd_rb"], rb$estimates["mcse_elpd_rb"], indep))
cat(sprintf("per-chain elpd_rb: %s; SD / sqrt(4) = %.3f nats\n",
            paste(sprintf("%.3f", per_chain), collapse = ", "),
            stats::sd(per_chain) / 2))
saveRDS(list(elpd_rb = rb$estimates["elpd_rb"], mcse = rb$estimates["mcse_elpd_rb"],
             mcse_indep = indep, per_chain = per_chain), "mcse_ereal.rds")
save_session("mcse_ereal")
