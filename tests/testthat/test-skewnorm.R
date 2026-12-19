# Tests for the skew normal distribution

test_that("skewnorm passes standard distribution checks (xi=0, omega=1, alpha=0)", {
  check_continuous_dist(
    dfun  = dskewnorm,
    pfun  = pskewnorm,
    qfun  = qskewnorm,
    xs    = c(-2, -1, 0, 1, 2),
    xi = 0, omega = 1, alpha = 0
  )
})

test_that("skewnorm passes standard distribution checks (xi=1, omega=2, alpha=3)", {
  check_continuous_dist(
    dfun  = dskewnorm,
    pfun  = pskewnorm,
    qfun  = qskewnorm,
    xs    = c(0.7, 1.6, 2.3, 3.3, 4.9),
    xi = 1, omega = 2, alpha = 3
  )
})

test_that("skewnorm AD gradient has no NaN", {
  check_ad_gradient(dskewnorm,  rskewnorm,  xi = 0, omega = 1, alpha = 2)
})

test_that("pskewnorm under AD matches sn::psn in value and gradient", {
  skip_if_not_installed("sn")
  q   <- c(-3, -1, 0, 0.5, 2, 6)
  par <- c(xi = 0.3, omega = 1.5, alpha = 3)

  F <- RTMB::MakeTape(function(p) pskewnorm(q, xi = p[1], omega = p[2], alpha = p[3]), par)
  expect_equal(F(par), sn::psn(q, 0.3, 1.5, 3), tolerance = 1e-10)

  # tape stays correct at other parameters, including a different skew direction
  expect_equal(F(c(-2, 0.7, -1)), sn::psn(q, -2, 0.7, -1), tolerance = 1e-10)

  h <- 1e-5
  J_fd <- sapply(1:3, function(j) {
    e <- replace(numeric(3), j, h)
    (sn::psn(q, par[1] + e[1], par[2] + e[2], par[3] + e[3]) -
       sn::psn(q, par[1] - e[1], par[2] - e[2], par[3] - e[3])) / (2 * h)
  })
  expect_equal(F$jacobian(par), J_fd, tolerance = 1e-7, ignore_attr = TRUE)

  # derivative with respect to q is the density
  G <- RTMB::MakeTape(function(x) pskewnorm(x, xi = 0.3, omega = 1.5, alpha = 3), q)
  expect_equal(diag(G$jacobian(q)), dskewnorm(q, 0.3, 1.5, 3), tolerance = 1e-10)
})

test_that("pskewnorm under AD handles tails, log.p and recycling", {
  skip_if_not_installed("sn")
  par <- c(xi = 0.3, omega = 1.5, alpha = 3)

  F <- RTMB::MakeTape(function(p)
    pskewnorm(c(-4, 1, 8), xi = p[1], omega = p[2], alpha = p[3],
              lower.tail = FALSE, log.p = TRUE), par)
  expect_equal(F(par), log1p(-sn::psn(c(-4, 1, 8), 0.3, 1.5, 3)), tolerance = 1e-8)

  q <- c(-1, 0, 1, 2)
  G <- RTMB::MakeTape(function(p)
    pskewnorm(q, xi = p[1:2], omega = 1.2, alpha = p[3:6]), c(0, 1, -2, 0, 1, 5))
  expect_equal(G(c(0, 1, -2, 0, 1, 5)), sn::psn(q, c(0, 1, 0, 1), 1.2, c(-2, 0, 1, 5)),
               tolerance = 1e-10)

  H <- RTMB::MakeTape(function(p) pskewnorm(c(-Inf, Inf), xi = p[1], omega = p[2], alpha = p[3]), par)
  expect_equal(H(par), c(0, 1))
})

test_that("pskewnorm under AD is accurate for a narrow density far from zero", {
  skip_if_not_installed("sn")
  xi <- 100; omega <- 0.002; alpha <- 4
  q <- xi + omega * c(-5, 0, 0.5, 1.5, 5)
  z <- (q - xi) / omega
  F <- RTMB::MakeTape(function(p) pskewnorm(q, p[1], p[2], p[3]), c(xi, omega, alpha))
  J <- F$jacobian(c(xi, omega, alpha))
  expect_equal(F(c(xi, omega, alpha)), sn::psn(z, 0, 1, alpha), tolerance = 1e-8)
  # finite differences in xi and omega are inaccurate at this scale, but in a location-scale
  # family dF/dxi = -f(q) and dF/domega = -z f(q), and dF/dalpha is that of the standard case
  expect_equal(J[, 1], -dskewnorm(q, xi, omega, alpha), tolerance = 1e-8)
  expect_equal(J[, 2], -z * dskewnorm(q, xi, omega, alpha), tolerance = 1e-8)
  h <- 1e-5
  expect_equal(J[, 3], (sn::psn(z, 0, 1, alpha + h) - sn::psn(z, 0, 1, alpha - h)) / (2 * h),
               tolerance = 1e-6)
})

test_that("skewnorm supports OSA residuals", {
  set.seed(1)
  check_osa_cdf(dskewnorm, pskewnorm, rskewnorm(30, 1, 2, 3), xi = 1, omega = 2, alpha = 3)
})

test_that("pskewnorm under AD has correct second derivatives", {
  check_ad_cdf_hessian(pskewnorm, c(-1, 0.2, 0.5, 2, 4), xi = 0.3, omega = 1.5, alpha = 3)
})

test_that("dskewnorm is accurate far in the tail, where it used to be floored", {
  skip_if_not_installed("sn")
  x <- c(-40, -100, -300)
  for (alpha in c(1, 3)) {
    expect_equal(dskewnorm(x, 0, 1, alpha, log = TRUE), sn::dsn(x, 0, 1, alpha, log = TRUE),
                 tolerance = 1e-12)
  }
  # for alpha = 1 the distribution function is Phi(x)^2
  F <- RTMB::MakeTape(function(a) pskewnorm(-40, 0, 1, a, log.p = TRUE), 1)
  expect_equal(F(1), 2 * stats::pnorm(-40, log.p = TRUE), tolerance = 1e-10)
  # the gradient in the tail is finite and correct, rather than 0 as with the floor
  f <- function(p) sum(dskewnorm(c(-40, -8, 0.5), p[1], p[2], p[3], log = TRUE))
  par <- c(0.3, 1.5, 3)
  J <- RTMB::MakeTape(f, par)$jacobian(par)
  h <- 1e-6
  J_fd <- sapply(1:3, function(j) { e <- replace(numeric(3), j, h); (f(par + e) - f(par - e)) / (2 * h) })
  expect_equal(as.vector(J), J_fd, tolerance = 1e-6)
  H <- RTMB::MakeTape(f, par)$jacfun()$jacfun()$jacobian(par)
  expect_true(all(is.finite(H)))
})

test_that("rskewnorm recycles vector parameters and matches pskewnorm", {
  skip_if_not_installed("sn")
  set.seed(1)
  s <- rep(1:2, 5000)
  x <- rskewnorm(length(s), c(-3, 3)[s], c(1, 2)[s], c(-2, 4)[s])
  expect_length(x, 10000)
  expect_gt(ks.test(x[s == 1], function(q) sn::psn(q, -3, 1, -2))$p.value, 1e-3)
  expect_gt(ks.test(x[s == 2], function(q) sn::psn(q, 3, 2, 4))$p.value, 1e-3)
  expect_length(rskewnorm(3, alpha = 1:2), 3)
})

test_that("pskewnorm is accurate in both tails", {
  skip_if_not_installed("sn")
  # sn::psn was inaccurate in the light tail, e.g. 7e-22 instead of 9e-31 at z = -5, alpha = 2
  tail_int <- function(a, b, alpha) {
    integrate(function(x) sn::dsn(x, 0, 1, alpha), a, b, rel.tol = 1e-13)$value
  }
  expect_equal(pskewnorm(-5, 0, 1, 2), tail_int(-Inf, -5, 2), tolerance = 1e-8)
  expect_equal(pskewnorm(6, 0, 1, 2, lower.tail = FALSE), tail_int(6, Inf, 2), tolerance = 1e-8)
  expect_equal(pskewnorm(4, 0, 1, -2, lower.tail = FALSE, log.p = TRUE), log(tail_int(4, Inf, -2)),
               tolerance = 1e-8)
  # log.p where the probability underflows: lower tail of the normal-like side is
  # log(2) + log(Phi(z)) to leading order
  expect_equal(pskewnorm(-1000, 0, 1, -2, log.p = TRUE), log(2) + pnorm(-1000, log.p = TRUE),
               tolerance = 1e-6)
})

test_that("pskewnorm agrees with sn::psn, also for alpha = +-Inf", {
  skip_if_not_installed("sn")
  g <- expand.grid(z = c(-8, -2, -0.3, -1e-8, 0, 1e-8, 0.5, 3, 9), alpha = c(-Inf, -50, -3, -0.1, 0, 0.1, 3, 50, Inf))
  expect_equal(pskewnorm(g$z, 0, 1, g$alpha), sn::psn(g$z, 0, 1, g$alpha), tolerance = 1e-12)
  expect_equal(pskewnorm(g$z, 0, 1, g$alpha, lower.tail = FALSE), 1 - sn::psn(g$z, 0, 1, g$alpha),
               tolerance = 1e-12)
})

test_that("qskewnorm inverts pskewnorm in both tails, where sn::qsn failed", {
  skip_if_not_installed("sn")
  p <- 10^-c(300, 100, 20, 5, 1, 0.3)
  for (alpha in c(-50, -0.5, 0, 5)) {
    expect_equal(pskewnorm(qskewnorm(p, 1, 2, alpha), 1, 2, alpha), p, tolerance = 1e-10)
    expect_equal(pskewnorm(qskewnorm(p, 1, 2, alpha, lower.tail = FALSE), 1, 2, alpha, lower.tail = FALSE),
                 p, tolerance = 1e-10)
  }
  # sn::qsn gave -1.99e13 here
  expect_equal(pskewnorm(qskewnorm(1e-20, 0, 1, 5), 0, 1, 5), 1e-20, tolerance = 1e-10)
  # alpha = Inf is the half normal
  expect_equal(qskewnorm(c(0.1, 0.5, 0.9), 0, 1, Inf), qnorm((1 + c(0.1, 0.5, 0.9)) / 2), tolerance = 1e-12)
})

test_that("qskewnorm under AD has exact first and second derivatives", {
  p <- c(1e-20, 0.3, 0.5, 0.99)
  a <- 3
  F <- RTMB::MakeTape(function(x) qskewnorm(x, 0, 1, a), p)
  q <- F(p)
  f <- dskewnorm(q, 0, 1, a)
  expect_equal(diag(F$jacobian(p)), 1 / f, tolerance = 1e-10)
  # d2q/dp2 = -f'(q) / f(q)^3 with f'(q) = f(q) (-q + a phi(a q) / Phi(a q))
  fp <- f * (-q + a * exp(dnorm(a * q, log = TRUE) - pnorm(a * q, log.p = TRUE)))
  H <- sapply(seq_along(p), function(i)
    RTMB::MakeTape(function(x) qskewnorm(x, 0, 1, a), p[i])$jacfun()$jacobian(p[i]))
  expect_equal(H, -fp / f^3, tolerance = 1e-10)
  # in alpha: dq/dalpha = -(dF/dalpha) / f, with dF/dalpha = -exp(-q^2 (1 + a^2) / 2) / (pi (1 + a^2))
  G <- RTMB::MakeTape(function(x) qskewnorm(p, 0, 1, x), a)
  expect_equal(G$jacobian(a)[, 1], exp(-q^2 * (1 + a^2) / 2) / (pi * (1 + a^2)) / f, tolerance = 1e-10)
})
