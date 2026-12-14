# Fit-free tests of the adaptive Gauss-Hermite quadrature (R/quadrature.R).
# The reference in each case is stats::integrate() on the log-scaled integrand,
# which shares no code with the quadrature.

ref_logZ1 <- function(y, eta, sigu, fam) {
  if (!length(y)) return(0)
  g <- function(a) vapply(a, function(aa)
    sum(.llk_vec(y, eta + aa, fam)) + stats::dnorm(aa, 0, sigu, log = TRUE), 0)
  md <- stats::optimize(function(a) -g(a), c(-30, 30))$minimum
  c0 <- g(md); h <- 1e-4
  w <- 12 / sqrt(max(-(g(md + h) - 2 * c0 + g(md - h)) / h^2, 1e-8))
  log(stats::integrate(function(a) exp(g(a) - c0), md - w, md + w,
                       rel.tol = 1e-12, subdivisions = 5000)$value) + c0
}

test_that("Gauss-Hermite rule integrates Gaussian moments exactly", {
  r <- .gh_rule(7)
  # INT z^k phi(z) dz for k = 0, 2, 4, 6 is 1, 1, 3, 15 (exact for k <= 13)
  phi <- stats::dnorm(r$z, log = TRUE)
  for (k in c(0, 2, 4, 6))
    expect_equal(sum(exp(r$lw + phi) * r$z^k), c(1, 1, 3, 15)[k / 2 + 1],
                 tolerance = 1e-10)
  expect_equal(.gh_rule(1)$lw, 0.5 * log(2 * pi))        # Laplace
  expect_equal(nrow(.gh_rule_p(5, 3)$Z), 125L)
})

test_that("1-D adaptive RB-LOO matches numerical integration at any group size", {
  set.seed(3); rule <- .gh_rule(15)
  for (fam in c("bernoulli", "poisson")) for (n in c(1, 4, 60, 400)) {
    sigu <- 2; a <- stats::rnorm(1, 0, sigu); eta <- rep(0.3, n)
    y <- if (fam == "bernoulli") stats::rbinom(n, 1, stats::plogis(eta + a))
         else stats::rpois(n, exp(eta + a))
    got <- .rb_group_agq1(y, matrix(eta, 1, n), sigu, fam, NULL, rule)[1, ]
    for (i in unique(c(1, n))) {
      ref <- ref_logZ1(y, eta, sigu, fam) - ref_logZ1(y[-i], eta[-i], sigu, fam)
      expect_lt(abs(got[i] - ref), 1e-3)
    }
  }
})

test_that("p-dimensional rule at p = 1 agrees with the vectorised 1-D rule", {
  set.seed(8); n <- 12; sigu <- 1.3; eta <- stats::rnorm(n, 0, 0.3)
  y <- stats::rpois(n, exp(eta + 0.8))
  a <- .rb_group_agq1(y, matrix(eta, 1, n), sigu, "poisson", NULL, .gh_rule(15))
  b <- .rb_group_agqp(y, eta, matrix(1, n, 1), matrix(sigu^2), "poisson", NULL,
                      .gh_rule_p(15, 1))
  expect_equal(a[1, ], as.numeric(b), tolerance = 1e-8)
  # the directional skewness reduces to the scalar measure
  expect_equal(attr(a, "skew"), attr(b, "skew"), tolerance = 1e-8)
})

test_that("2-D adaptive rule matches nested numerical integration", {
  set.seed(4)
  lZ2 <- function(y, eta, Zd, Sig) {
    Si <- solve(Sig); ld <- log(det(Sig))
    g <- function(u) sum(.llk_vec(y, eta + as.numeric(Zd %*% u), "poisson")) -
      0.5 * sum(u * (Si %*% u)) - log(2 * pi) - 0.5 * ld
    o <- stats::optim(c(0, 0), function(u) -g(u), method = "BFGS", hessian = TRUE)
    md <- o$par; c0 <- -o$value; W <- 10 * sqrt(diag(solve(o$hessian)))
    inner <- function(u1) vapply(u1, function(a) stats::integrate(
      function(b) vapply(b, function(bb) exp(g(c(a, bb)) - c0), 0),
      md[2] - W[2], md[2] + W[2], rel.tol = 1e-10)$value, 0)
    log(stats::integrate(inner, md[1] - W[1], md[1] + W[1], rel.tol = 1e-10)$value) + c0
  }
  n <- 10; x <- stats::rnorm(n); Zd <- cbind(1, x)
  Sig <- matrix(c(1.5, 0.4, 0.4, 0.8), 2); eta <- rep(0.5, n)
  y <- stats::rpois(n, exp(eta + Zd %*% c(1, -0.5)))
  got <- .rb_group_agqp(y, eta, Zd, Sig, "poisson", NULL, .gh_rule_p(9, 2))
  ref <- lZ2(y, eta, Zd, Sig) - lZ2(y[-1], eta[-1], Zd[-1, , drop = FALSE], Sig)
  expect_lt(abs(got[1] - ref), 1e-3)
})

test_that("quad = 'grid' reproduces the 0.1.0 fixed-grid engine", {
  set.seed(1); S <- 30; y <- c(3, 0, 5, 2); gidx <- c(1L, 1L, 2L, 2L)
  etaF <- matrix(stats::rnorm(S * 4, 0, 0.3), S, 4); sigu <- abs(stats::rnorm(S, 1, 0.1))
  Lf <- matrix(-1, S, 4)
  res <- .rb_engine(Lf, y, gidx, etaF, sigu, "poisson", mubar = y + 0.5, quad = "grid")
  # the 0.1.0 rule, written out: prior grid, self-normalised over the others
  z <- seq(-6, 6, length.out = 64); L <- matrix(0, S, 4)
  for (i in 1:4) {
    o <- setdiff(which(gidx == gidx[i]), i); node <- outer(sigu, z)
    lp <- matrix(-0.5 * z^2, S, 64, byrow = TRUE) +
          stats::dpois(y[o], exp(etaF[, o] + node), log = TRUE)
    w <- exp(lp - apply(lp, 1, max)); w <- w / rowSums(w)
    L[, i] <- log(rowSums(w * stats::dpois(y[i], exp(etaF[, i] + node))))
  }
  expect_equal(res$pointwise$elpd_rb, loo::loo(L, r_eff = rep(1, 4))$pointwise[, "elpd_loo"],
               tolerance = 1e-10)
})
