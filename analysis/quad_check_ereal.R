# =====================================================================
# The quadrature self-check (rb_loo(quad_check = TRUE), rbloo 0.3.0) on
# E-real: the patient-level epilepsy Poisson GLMM of ereal_epilepsy.R (same
# model, data, seed and sampler settings).
#
# Reports elpd_rb with and without the check, under the R engine (4x-node
# substitution) and the hcond engine (adaptive Gauss-Kronrod), against the
# exact RB-LOO: every fold integrated by hcond's adaptive rule (relative
# error about 1e-12). Needs brms and hcond. Writes quad_check_ereal.rds.
# =====================================================================
suppressMessages({library(brms); library(loo); library(posterior); library(hcond)})
options(mc.cores = 4)
source("common.R")   # loads the package under development

data(epilepsy, package = "brms")
epilepsy$zBase <- as.numeric(scale(log(epilepsy$Base)))
epilepsy$zAge  <- as.numeric(scale(log(epilepsy$Age)))

fit <- brm(count ~ zBase*Trt + zAge + (1|patient), data = epilepsy,
           family = poisson(), chains = 4, iter = 1500, refresh = 0, seed = 7,
           backend = "rstan", save_pars = save_pars(all = TRUE),
           control = list(adapt_delta = 0.95))

run <- function(engine, quad_check) {
  old <- options(rbloo.engine = engine); on.exit(options(old))
  t0 <- Sys.time()
  rb <- rb_loo(fit, quad_check = quad_check)
  rb$meta$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  rb
}
off   <- run("r", FALSE)
on_r  <- run("r", TRUE)
on_h  <- run("rust", TRUE)
print(on_r)

# exact RB-LOO: every group integrated adaptively
y    <- epilepsy$count
gidx <- as.integer(factor(epilepsy$patient))
etaF <- posterior_linpred(fit, re_formula = NA)
sigu <- as.numeric(as_draws_matrix(fit, variable = "sd_patient__Intercept"))
cid  <- rep(seq_len(4), each = nrow(etaF) / 4)
Lex  <- .rb_loo_adaptive_hcond(y, gidx, etaF, sigu, "poisson", NULL, unique(gidx))
eex  <- .rb_loo_of(Lex, cid)$pointwise[, "elpd_loo"]

e <- list(off = off$pointwise$elpd_rb, on_r = on_r$pointwise$elpd_rb,
          on_h = on_h$pointwise$elpd_rb)
qc <- on_r$meta$quad_check
cat("\n=========== quadrature check on E-real (epilepsy, patient RE) ===========\n")
cat(sprintf("draws x folds: %d x %d, %d groups; sigma_u median %.2f (90%% %.2f-%.2f)\n",
            nrow(etaF), length(y), max(gidx), stats::median(sigu),
            stats::quantile(sigu, 0.05), stats::quantile(sigu, 0.95)))
cat(sprintf("groups over the skewness cutoff %.2f: %d of %d (max skewness %.3f)\n",
            qc$cutoff, qc$groups_checked, max(gidx), qc$max_skewness))
cat(sprintf("elpd_rb: check off %.6f | R engine, check on %.6f | hcond, check on %.6f | exact %.6f\n",
            sum(e$off), sum(e$on_r), sum(e$on_h), sum(eex)))
cat(sprintf("max |pointwise - exact| (nats): off %.2e | R on %.2e | hcond on %.2e\n",
            max(abs(e$off - eex)), max(abs(e$on_r - eex)), max(abs(e$on_h - eex))))
cat(sprintf("R engine check: max |change| %.2e, total %.2e, net %.2e; residual (4x vs 3x) %.2e\n",
            qc$max_abs_change, qc$total_abs_change, qc$net_change, qc$residual))
cat(sprintf("seconds: off %.1f | R on %.1f | hcond on %.1f\n",
            off$meta$seconds, on_r$meta$seconds, on_h$meta$seconds))

saveRDS(list(e = e, eex = eex, quad_check_r = qc, quad_check_h = on_h$meta$quad_check,
             seconds = c(off = off$meta$seconds, on_r = on_r$meta$seconds,
                         on_h = on_h$meta$seconds), sigu = sigu),
        "quad_check_ereal.rds")
save_session("quad_check_ereal")
