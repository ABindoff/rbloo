# =====================================================================
# Adaptive Gauss-Hermite quadrature (AGHQ) for the random-effect block.
#
# Each RB-LOO fold needs, per base draw phi = (beta, Sigma),
#   log p(y_i | y_{j\i}, phi) = log Z_j - log Z_{j\i},
#   Z_A = INT prod_{o in A} p(y_o | eta_o + z_o'u) N(u | 0, Sigma) du,
# the marginal likelihood of a set A of group-j observations. A fixed grid in
# prior-SD units under-resolves Z_A once the group's data dominate its prior
# (the conditional of u is then far narrower than the grid spacing), so each
# Z_A is instead integrated by a Gauss-Hermite rule centred at the mode of its
# own integrand and scaled by the curvature there (Naylor & Smith 1982;
# Bilodeau, Stringer & Tang 2022). One node (n_quad = 1) is the Laplace
# approximation.
#
# Every Z_A is concave-log in u (Bernoulli, binomial and Poisson log-links are
# log-concave, the prior is Gaussian), so a damped Newton ascent from any start
# reaches the unique mode.
#
# Cost. Fitting a fresh rule to every Z_{j\i} would cost O(n_j) per fold and
# O(n_j^2) per group. Instead, each fold first reuses the whole-group rule,
#   Z_{j\i} ~= SUM_k w_k exp(lq_j(u_k) - l_i(u_k)),
# which is accurate when observation i barely moves the conditional, i.e. when
# its leverage h_i = W_i z_i' H_j^{-1} z_i is small (H_j the negative Hessian
# of log q_j at the mode, W_i the Fisher weight). Folds with h_i above
# .rb_lev_cut get their own rule. Leverages within a group sum to at most p,
# so at most p / .rb_lev_cut folds per group are refined and the total cost
# stays linear in n_j.
# =====================================================================

.rb_lev_cut <- 0.05

# Gauss-Hermite rule for the standard normal weight, by Golub-Welsch.
# Returns nodes z and log weights lw such that
#   INT f(z) dz ~= SUM_k exp(lw_k) f(z_k)
# (the N(0,1) weight has been divided back out, so lw absorbs exp(z^2/2)).
.gh_rule <- function(k) {
  if (k == 1L) return(list(z = 0, lw = 0.5 * log(2 * pi)))
  J <- matrix(0, k, k)
  off <- sqrt(seq_len(k - 1L))
  J[cbind(1:(k - 1L), 2:k)] <- off
  J[cbind(2:k, 1:(k - 1L))] <- off
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  z <- e$values[o]
  w <- e$vectors[1, o]^2
  list(z = z, lw = log(w) + 0.5 * z^2 + 0.5 * log(2 * pi))
}

# Tensor-product rule in p dimensions: K = k^p nodes (K x p) and log weights.
.gh_rule_p <- function(k, p) {
  r <- .gh_rule(k)
  Zg <- as.matrix(expand.grid(rep(list(r$z), p)))
  LW <- as.matrix(expand.grid(rep(list(r$lw), p)))
  list(Z = Zg, lw = rowSums(LW))
}

# first derivative and Fisher weight (minus the second derivative) of the
# log-likelihood with respect to the linear predictor, elementwise in eta.
.ll_d <- function(yv, eta, family, trials = NULL) {
  switch(family,
    bernoulli = { pr <- stats::plogis(eta); list(d1 = yv - pr, w = pr * (1 - pr)) },
    binomial  = { pr <- stats::plogis(eta)
                  list(d1 = yv - trials * pr, w = trials * pr * (1 - pr)) },
    poisson   = { mu <- exp(eta); list(d1 = yv - mu, w = mu) },
    stop("unsupported family in .ll_d: ", family))
}

# third derivative of the log-likelihood with respect to the linear
# predictor, elementwise in eta. With the curvature, it gives the
# standardised skewness of the conditional at its mode, |t3| / h^1.5, which
# measures how far the conditional is from the Gaussian shape that a
# Gauss-Hermite rule integrates exactly.
.ll_d3 <- function(yv, eta, family, trials = NULL) {
  switch(family,
    bernoulli = { pr <- stats::plogis(eta); -pr * (1 - pr) * (1 - 2 * pr) },
    binomial  = { pr <- stats::plogis(eta); -trials * pr * (1 - pr) * (1 - 2 * pr) },
    poisson   = -exp(eta),
    stop("unsupported family in .ll_d3: ", family))
}

.lse_rows <- function(A) {                     # row-wise log-sum-exp of a matrix
  mx <- apply(A, 1, max)
  mx[!is.finite(mx)] <- 0
  mx + log(rowSums(exp(A - mx)))
}

# ---------------------------------------------------------------------
# Scalar random intercept, vectorised over the S base draws.
#   yv (m), E (S x m) fixed predictor of the m included observations,
#   sigu (S), u0 (S) Newton start. Returns the mode, the conditional SD at
#   the mode, the standardised skewness of the conditional at the mode,
#   log Z (S) and, if keep = TRUE, the nodes and log integrand.
# m = 0 is the empty set: the prior integrates to one, log Z = 0.
# ---------------------------------------------------------------------
.agq1 <- function(yv, E, sigu, family, trials, rule, u0 = NULL, keep = FALSE) {
  S <- length(sigu); m <- length(yv)
  if (m == 0L) return(list(logZ = rep(0, S)))
  tr <- if (is.null(trials)) vector("list", m) else as.list(trials)
  s2 <- sigu^2
  obj <- function(u) {
    f <- -0.5 * u^2 / s2
    for (o in seq_len(m)) f <- f + .llk(yv[o], E[, o] + u, family, tr[[o]])
    f
  }
  grad_hess <- function(u) {
    g <- -u / s2; h <- 1 / s2
    for (o in seq_len(m)) {
      d <- .ll_d(yv[o], E[, o] + u, family, tr[[o]])
      g <- g + d$d1; h <- h + d$w
    }
    list(g = g, h = h)
  }
  u <- if (is.null(u0)) rep(0, S) else u0
  f <- obj(u)
  for (it in 1:100) {
    gh <- grad_hess(u)
    step <- gh$g / gh$h
    t <- rep(1, S); acc <- rep(FALSE, S)
    for (hv in 1:40) {                           # damped Newton, per draw
      un <- u + t * step; fn <- obj(un)
      ok <- !acc & is.finite(fn) & fn >= f - 1e-12
      u[ok] <- un[ok]; f[ok] <- fn[ok]; acc <- acc | ok
      if (all(acc)) break
      t[!acc] <- t[!acc] / 2
    }
    if (max(abs(t * step)) < 1e-10) break
  }
  h <- grad_hess(u)$h
  sd <- 1 / sqrt(h)
  t3 <- 0
  for (o in seq_len(m)) t3 <- t3 + .ll_d3(yv[o], E[, o] + u, family, tr[[o]])
  U <- u + outer(sd, rule$z)                     # S x K nodes
  lq <- stats::dnorm(U, 0, sigu, log = TRUE)
  for (o in seq_len(m)) lq <- lq + .llk(yv[o], E[, o] + U, family, tr[[o]])
  logZ <- log(sd) + .lse_rows(sweep(lq, 2, rule$lw, "+"))
  out <- list(logZ = logZ, mode = u, sd = sd, skew = abs(t3) * sd^3)
  if (keep) { out$U <- U; out$lq <- lq }
  out
}

# ---------------------------------------------------------------------
# p-dimensional random-effect block for one base draw.
#   yv (m), eta (m) fixed predictor, Zd (m x p) RE design, Sig (p x p),
#   u0 (p) Newton start. Returns mode, the inverse negative Hessian V at the
#   mode, log Z, if keep = TRUE the per-observation log-lik at the nodes
#   (m x K) and the log prior at the nodes (K), and if skew = TRUE the
#   directional skewness of the conditional at the mode (.dir_skew).
# ---------------------------------------------------------------------
.agqp <- function(yv, eta, Zd, Sig, family, trials, rule, u0 = NULL,
                  keep = FALSE, skew = FALSE) {
  p <- ncol(Zd); m <- length(yv)
  if (m == 0L) return(list(logZ = 0))
  Si <- solve(Sig)
  ldS <- as.numeric(determinant(Sig, logarithm = TRUE)$modulus)
  obj <- function(u) {
    lin <- eta + as.numeric(Zd %*% u)
    sum(.llk_vec(yv, lin, family, trials)) - 0.5 * sum(u * (Si %*% u))
  }
  u <- if (is.null(u0)) rep(0, p) else u0
  f <- obj(u)
  for (it in 1:100) {
    lin <- eta + as.numeric(Zd %*% u)
    d <- .ll_d(yv, lin, family, trials)
    g <- as.numeric(crossprod(Zd, d$d1)) - as.numeric(Si %*% u)
    H <- crossprod(Zd * sqrt(d$w)) + Si
    step <- as.numeric(solve(H, g))
    t <- 1
    repeat {
      un <- u + t * step; fn <- obj(un)
      if (is.finite(fn) && fn >= f - 1e-12) { u <- un; f <- fn; break }
      t <- t / 2
      if (t < 1e-12) break
    }
    if (max(abs(t * step)) < 1e-10) break
  }
  lin <- eta + as.numeric(Zd %*% u)
  d <- .ll_d(yv, lin, family, trials)
  H <- crossprod(Zd * sqrt(d$w)) + Si
  V <- solve(H)
  L <- t(chol(V))
  U <- u + L %*% t(rule$Z)                       # p x K nodes
  ll <- .llk_mat(yv, eta + Zd %*% U, family, trials)   # m x K
  lprior <- -0.5 * colSums(U * (Si %*% U)) - 0.5 * (p * log(2 * pi) + ldS)
  lq <- colSums(ll) + lprior
  logdetL <- sum(log(diag(L)))
  a <- rule$lw + lq; mx <- max(a)
  logZ <- logdetL + mx + log(sum(exp(a - mx)))
  out <- list(logZ = logZ, mode = u, V = V, w = d$w)
  if (skew) out$skew <- .dir_skew(.ll_d3(yv, lin, family, trials), Zd %*% L)
  if (keep) { out$ll <- ll; out$lprior <- lprior; out$logdetL <- logdetL }
  out
}

# Directional skewness of a p-dimensional conditional at its mode. With
# V = L L' the inverse negative Hessian and w the whitened coordinate
# (u = mode + L w), the third derivative of the log conditional along a unit
# direction d is SUM_o t3_o (a_o' d)^3, a_o = L' z_o (rows of A = Z L), t3_o
# the third derivative of observation o's log-likelihood in eta. Returns its
# largest absolute value over a fixed set of unit directions (a half circle
# or a Fibonacci hemisphere, enough since the cubic form is odd in d); for
# p = 1 this is |t3| sd^3, the scalar measure of .agq1.
.dir_skew <- function(t3, A) {
  max(abs(colSums(t3 * (A %*% .skew_dirs(ncol(A)))^3)))
}

.skew_dir_cache <- new.env(parent = emptyenv())
.skew_dirs <- function(p, n = 400L) {
  key <- as.character(p)
  if (!is.null(.skew_dir_cache[[key]])) return(.skew_dir_cache[[key]])
  D <- if (p == 1L) matrix(1, 1, 1)
  else if (p == 2L) { th <- pi * seq_len(n) / n; rbind(cos(th), sin(th)) }
  else if (p == 3L) {
    i <- seq_len(n) - 0.5; ph <- acos(i / n); th <- pi * (1 + sqrt(5)) * i
    rbind(cos(th) * sin(ph), sin(th) * sin(ph), cos(ph))
  } else stop("internal: .skew_dirs supports p <= 3")
  .skew_dir_cache[[key]] <- D
  D
}

# .llk over a vector of responses with matching linear predictors
.llk_vec <- function(yv, lin, family, trials = NULL)
  switch(family,
    bernoulli = ifelse(yv == 1, stats::plogis(lin, log.p = TRUE),
                                stats::plogis(-lin, log.p = TRUE)),
    binomial  = stats::dbinom(yv, trials, stats::plogis(lin), log = TRUE),
    poisson   = stats::dpois(yv, exp(lin), log = TRUE),
    stop("unsupported family in .llk_vec: ", family))

# .llk over an m x K matrix of linear predictors, row o for response o
.llk_mat <- function(yv, LIN, family, trials = NULL) {
  m <- nrow(LIN)
  out <- matrix(0, m, ncol(LIN))
  for (o in seq_len(m))
    out[o, ] <- .llk(yv[o], LIN[o, ], family,
                     if (is.null(trials)) NULL else trials[o])
  out
}

# ---------------------------------------------------------------------
# RB-LOO log predictive for every fold of one group, scalar intercept,
# all S draws. Returns an S x n_j matrix, with attribute "skew": the
# largest standardised skewness of the group's conditional over draws.
# ---------------------------------------------------------------------
.rb_group_agq1 <- function(yj, Ej, sigu, family, trj, rule) {
  nj <- length(yj); S <- length(sigu)
  full <- .agq1(yj, Ej, sigu, family, trj, rule, keep = TRUE)
  out <- matrix(0, S, nj)
  attr(out, "skew") <- max(full$skew)
  if (nj == 1L) { out[, 1] <- full$logZ; return(out) }   # Z_{j\i} = prior = 1
  base <- sweep(full$lq, 2, rule$lw, "+")
  for (ii in seq_len(nj)) {
    tri <- if (is.null(trj)) NULL else trj[ii]
    wi <- .ll_d(yj[ii], Ej[, ii] + full$mode, family, tri)$w
    lev <- wi * full$sd^2
    if (max(lev) > .rb_lev_cut) {
      oth <- seq_len(nj)[-ii]
      lzm <- .agq1(yj[oth], Ej[, oth, drop = FALSE], sigu, family,
                   if (is.null(trj)) NULL else trj[oth], rule,
                   u0 = full$mode)$logZ
    } else {
      li <- .llk(yj[ii], Ej[, ii] + full$U, family, tri)
      lzm <- log(full$sd) + .lse_rows(base - li)
    }
    out[, ii] <- full$logZ - lzm
  }
  out
}

# Same, p-dimensional block, one draw. Returns a vector of length n_j, with
# attribute "skew": the directional skewness of the group's conditional.
.rb_group_agqp <- function(yj, etaj, Zj, Sig, family, trj, rule) {
  nj <- length(yj)
  full <- .agqp(yj, etaj, Zj, Sig, family, trj, rule, keep = TRUE, skew = TRUE)
  if (nj == 1L) return(structure(full$logZ, skew = full$skew))
  lq <- colSums(full$ll) + full$lprior
  base <- rule$lw + lq
  out <- numeric(nj)
  for (ii in seq_len(nj)) {
    zi <- Zj[ii, ]
    lev <- full$w[ii] * sum(zi * (full$V %*% zi))
    if (lev > .rb_lev_cut) {
      oth <- seq_len(nj)[-ii]
      lzm <- .agqp(yj[oth], etaj[oth], Zj[oth, , drop = FALSE], Sig, family,
                   if (is.null(trj)) NULL else trj[oth], rule,
                   u0 = full$mode)$logZ
    } else {
      a <- base - full$ll[ii, ]; mx <- max(a)
      lzm <- full$logdetL + mx + log(sum(exp(a - mx)))
    }
    out[ii] <- full$logZ - lzm
  }
  attr(out, "skew") <- full$skew
  out
}
