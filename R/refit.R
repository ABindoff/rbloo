# =====================================================================
# Exact leave-one-out refits for brms fits, with the held-out group's random
# effect integrated rather than sampled.
#
# brms::reloo() refits on data[-i, ] and then calls log_lik() with
# allow_new_levels = TRUE, sample_new_levels = "gaussian". When observation i
# was the only member of its group, the refit has no such level, so every
# posterior draw gets ONE draw of the new random effect from its prior and
#   log p(y_i | y_-i) ~= log mean_s p(y_i | eta_i^(s) + u^(s)),
#                       u^(s) ~ N(0, Sigma^(s)).
# That is naive Monte Carlo over the random effect: noisy and biased low
# (Jensen) when y_i sits in the tail of the prior predictive, e.g. extreme
# counts in an observation-level model (Riha et al. 2026, "brute + MC").
#
# Here, for each refit draw phi^(s) = (beta, Sigma, sigma), the inner
# predictive is computed exactly instead:
#   log p(y_i | y_{j\i}, phi^(s)) = log Z_j(phi^(s)) - log Z_{j\i}(phi^(s)),
# in closed form for Gaussian responses and by adaptive Gauss-Hermite
# quadrature (R/quadrature.R, each Z on its own rule) otherwise, and
#   elpd_i = log mean_s exp(log p(y_i | y_{j\i}, phi^(s))).
# This conditions on the other members of i's group whether or not the
# group survives the refit, so singleton and non-singleton folds are handled
# identically. The only remaining error is the refit's MCMC error.
# =====================================================================

# more nodes than the RB-LOO defaults: this is the reference computation
.rb_gold_nodes <- function(p) switch(as.character(p), "1" = 31L, "2" = 15L, "3" = 11L, 7L)

# per-draw log p(y_i | y_{j\i}, phi) from a refit that excluded observation i.
#   fit   : the original brmsfit (for the data and the grouping variable)
#   refit : the fit on fit$data[-i, ]
#   i     : row of fit$data held out
.rb_brms_fold_lpd <- function(fit, refit, i) {
  gv   <- fit$ranef$group[[1]]
  dat  <- fit$data
  if (!gv %in% names(dat))
    stop("rb_loo: cannot locate grouping variable '", gv, "' in the fit's data ",
         "(an interaction or expression grouping term?).", call. = FALSE)
  rows <- which(dat[[gv]] == dat[[gv]][i])
  pos  <- match(i, rows)
  nd   <- dat[rows, , drop = FALSE]

  sd_nd <- brms::standata(refit, newdata = nd, allow_new_levels = TRUE)
  y     <- as.numeric(sd_nd$Y)
  tr    <- if (!is.null(sd_nd$trials)) as.numeric(sd_nd$trials) else NULL
  p     <- as.integer(sd_nd$M_1)
  Z     <- do.call(cbind, lapply(seq_len(p), function(k) sd_nd[[paste0("Z_1_", k)]]))
  etaF  <- brms::posterior_linpred(refit, newdata = nd, re_formula = NA)  # S x n_j
  dm    <- posterior::as_draws_matrix(refit)
  Sig   <- .rb_re_cov_draws(refit, dm)                                    # S x p x p
  S     <- nrow(etaF); nj <- length(rows)
  fam   <- fit$family$family

  if (fam == "gaussian") {
    sig <- as.numeric(dm[, "sigma"])
    out <- numeric(S)
    for (s in seq_len(S)) {
      m <- etaF[s, ]
      C <- Z %*% matrix(Sig[s, , ], p, p) %*% t(Z) + diag(sig[s]^2, nj)
      if (nj == 1L) {
        out[s] <- stats::dnorm(y[pos], m[pos], sqrt(C[1, 1]), log = TRUE)
      } else {
        w  <- solve(C[-pos, -pos, drop = FALSE], C[-pos, pos])
        mu <- m[pos] + sum(w * (y[-pos] - m[-pos]))
        v  <- C[pos, pos] - sum(w * C[-pos, pos])
        out[s] <- stats::dnorm(y[pos], mu, sqrt(v), log = TRUE)
      }
    }
    return(out)
  }

  if (p == 1L && all(Z == 1)) {                   # scalar random intercept
    rule <- .gh_rule(.rb_gold_nodes(1L))
    sigu <- sqrt(Sig[, 1, 1])
    full <- .agq1(y, etaF, sigu, fam, tr, rule)$logZ
    rest <- .agq1(y[-pos], etaF[, -pos, drop = FALSE], sigu, fam,
                  if (is.null(tr)) NULL else tr[-pos], rule)$logZ
    return(full - rest)
  }

  rule <- .gh_rule_p(.rb_gold_nodes(p), p)
  out <- numeric(S)
  for (s in seq_len(S)) {
    Ss <- matrix(Sig[s, , ], p, p)
    full <- .agqp(y, etaF[s, ], Z, Ss, fam, tr, rule)$logZ
    rest <- .agqp(y[-pos], etaF[s, -pos], Z[-pos, , drop = FALSE], Ss, fam,
                  if (is.null(tr)) NULL else tr[-pos], rule)$logZ
    out[s] <- full - rest
  }
  out
}

# Exact LOO elpd for observations idx of a brmsfit inside rb_loo's scope:
# one refit per fold (stats::update, no recompilation), the held-out random
# effect integrated per draw. Returns a data frame with the elpd and an
# approximate Monte Carlo standard error (independent draws assumed).
# `seed` (optional) makes refit k use seed + idx[k].
.rb_exact_loo_brms <- function(fit, idx, seed = NULL, verbose = TRUE) {
  res <- data.frame(obs = idx, elpd = NA_real_, mcse = NA_real_)
  for (m in seq_along(idx)) {
    i <- idx[m]
    if (verbose)
      message("  refit ", m, "/", length(idx), " (leaving out observation ", i, ")")
    up <- list(fit, newdata = fit$data[-i, , drop = FALSE], refresh = 0)
    if (!is.null(seed)) up$seed <- seed + i
    refit <- suppressWarnings(suppressMessages(do.call(stats::update, up)))
    l  <- .rb_brms_fold_lpd(fit, refit, i)
    mx <- max(l); w <- exp(l - mx)
    res$elpd[m] <- mx + log(mean(w))
    res$mcse[m] <- stats::sd(w) / (sqrt(length(w)) * mean(w))
  }
  res
}
