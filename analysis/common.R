# =====================================================================
# common.R -- shared by the experiment scripts in analysis/.
#
# Every reported RB-LOO and PSIS-LOO number goes through the package engine
# (.rb_engine and friends in ../R), so the paper's numbers are the package's
# numbers. The package under development is loaded with pkgload, which also
# exposes the internal engines to the Gibbs-based scripts below.
#
# Run the scripts from analysis/ (or the repo root), or set RBLOO_REPO to
# the package root to run them from elsewhere.
# =====================================================================
.repo <- Sys.getenv("RBLOO_REPO",
                    if (file.exists("../DESCRIPTION")) ".." else ".")
.repo <- normalizePath(.repo)
suppressMessages(pkgload::load_all(.repo, quiet = TRUE, export_all = TRUE))

sp   <- function(a, b) suppressWarnings(stats::cor(a, b, method = "spearman"))
auc  <- function(score, lab) {
  if (sum(lab) == 0 || sum(lab) == length(lab)) return(NA)
  r <- rank(score)
  (sum(r[lab == 1]) - sum(lab == 1) * (sum(lab == 1) + 1) / 2) /
    (sum(lab == 1) * sum(lab == 0))
}
rmse <- function(a, b) sqrt(mean((a - b)^2, na.rm = TRUE))
mc   <- function(x) { x <- x[is.finite(x)]; c(mean(x), stats::sd(x) / sqrt(length(x))) }

# Record the toolchain next to an experiment's saved results.
save_session <- function(stem)
  writeLines(utils::capture.output(utils::sessionInfo()),
             paste0(stem, "_sessionInfo.txt"))

# ---------------------------------------------------------------------
# Conjugate Gibbs sampler, Gaussian random-intercept LMM with sigma known:
#   y_ij ~ N(mu + a_j, sigma^2),  a_j ~ N(0, sigma_u^2),
#   mu ~ N(0, Vmu),  sigma_u^2 ~ Inv-Gamma(a0, b0).
# One chain; `thin` = 2 keeps every second draw. keep = FALSE drops
# observations (for brute-force leave-one-out refits).
# ---------------------------------------------------------------------
gibbs_lmm <- function(y, grp, J, sigma, S = 3000, warm = 1000, Vmu = 100,
                      a0 = 2, b0 = 2, keep = rep(TRUE, length(y)), thin = 2) {
  yy <- y[keep]; gg <- grp[keep]; nj <- tabulate(gg, J)
  ybar <- tapply(yy, factor(gg, 1:J), sum); ybar[is.na(ybar)] <- 0
  mu <- 0; su2 <- 1; a <- numeric(J); s2 <- sigma^2
  KM <- numeric(S); KS <- numeric(S); KA <- matrix(0, S, J); tot <- S + warm
  for (t in 1:tot) {
    prec <- nj / s2 + 1 / su2; va <- 1 / prec
    a <- rnorm(J, va * ((ybar - nj * mu) / s2), sqrt(va))
    vmu <- 1 / (sum(nj) / s2 + 1 / Vmu); mu <- rnorm(1, vmu * sum(yy - a[gg]) / s2, sqrt(vmu))
    su2 <- 1 / rgamma(1, a0 + J / 2, b0 + 0.5 * sum(a^2))
    if (t > warm) { i <- t - warm; KM[i] <- mu; KS[i] <- sqrt(su2); KA[i, ] <- a }
  }
  th <- seq(1, S, by = thin)
  list(mu = KM[th], su = KS[th], a = KA[th, , drop = FALSE], J = J)
}

# ---------------------------------------------------------------------
# PSIS-LOO and RB-LOO on Gibbs draws, through the package's Gaussian engine
# (closed-form rank-1 downdate; single chain, so chain_id = NULL). Adds the
# base leverage L_base of Theorem T2 (the horizontal term), which is a
# theory quantity and not part of the package.
# ---------------------------------------------------------------------
rb_gibbs <- function(y, grp, sigma, draws, base_cut = 0.7) {
  J <- draws$J; N <- length(y); nj <- tabulate(grp, J); s2 <- sigma^2
  mu_s <- draws$mu; su_s <- draws$su; A_s <- draws$a; S <- length(mu_s)
  Lf <- vapply(1:N, function(i) dnorm(y[i], mu_s + A_s[, grp[i]], sigma, log = TRUE),
               numeric(S))
  eng <- .rb_engine(Lf = Lf, y = y, gidx = grp, etaF = matrix(mu_s, S, N),
                    sigu = su_s, family = "gaussian", sigma = rep(sigma, S),
                    base_cut = base_cut)

  ## base leverage at the posterior mean, base = (mu, tau = log sigma_u)
  mu_h <- mean(mu_s); su_h <- mean(su_s); a_h <- colMeans(A_s); pu <- 1 / su_h^2
  G_FF <- nj / s2 + pu
  G_BB <- matrix(c(N / s2 + 1 / 100, 0, 0, 2 * pu * sum(a_h^2) + 1), 2, 2)
  G_BF <- rbind(nj / s2, -2 * a_h * pu)
  M <- tryCatch(solve(G_BB - G_BF %*% (t(G_BF) / G_FF)),
                error = function(e) matrix(NA, 2, 2))
  r_h <- y - mu_h - a_h[grp]
  L_base <- numeric(N)
  for (i in 1:N) {
    j <- grp[i]; gF <- numeric(J); gF[j] <- r_h[i] / s2
    gt <- c(r_h[i] / s2, 0) - as.numeric(G_BF %*% (gF / G_FF))
    L_base[i] <- as.numeric(t(gt) %*% M %*% gt)
  }

  data.frame(obs = 1:N, grp = grp, n_j = nj[grp], pi_j = eng$pooling_factor,
             h_struct = eng$structural_leverage, L_base = L_base,
             k_full = eng$diagnostics$pareto_k_full, k_base = eng$diagnostics$pareto_k,
             elpd_full = eng$pointwise$elpd_full, elpd_rb = eng$pointwise$elpd_rb,
             refit_flag = eng$refit_flag)
}

# ---------------------------------------------------------------------
# Exact leave-one-out gold for the Gibbs experiments: refit without i, then
# integrate a_j in closed form on each refit draw,
#   p(y_i | y_{j\i}, mu, sigma_u) = N(y_i | mu + S_{-i}/P_{-i}, sigma^2 + 1/P_{-i}),
# instead of averaging N(y_i | mu + a_j, sigma^2) over sampled a_j (which, for
# a singleton, are prior draws). Same Gibbs call, so the RNG stream is unchanged.
# ---------------------------------------------------------------------
gold_gibbs <- function(y, grp, J, sigma, i, ...) {
  keep <- rep(TRUE, length(y)); keep[i] <- FALSE
  d <- gibbs_lmm(y, grp, J, sigma, keep = keep, ...)
  s2 <- sigma^2; oth <- setdiff(which(grp == grp[i]), i)
  Smi <- if (length(oth)) rowSums(outer(rep(1, length(d$mu)), y[oth]) - d$mu) / s2 else 0
  Pmi <- 1 / d$su^2 + length(oth) / s2
  l <- dnorm(y[i], d$mu + Smi / Pmi, sqrt(s2 + 1 / Pmi), log = TRUE)
  mx <- max(l); mx + log(mean(exp(l - mx)))
}

# Exact leave-one-out gold for brms fits (package, R/refit.R): one refit per
# fold, the held-out random effect integrated on each refit draw.
gold_brms <- function(fit, idx, seed = NULL)
  .rb_exact_loo_brms(fit, idx, seed = seed, verbose = FALSE)$elpd
