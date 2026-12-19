# Tests for the skew t distribution

test_that("skewt passes standard distribution checks (mu=0, sigma=1, skew=0, df=5)", {
  check_continuous_dist(
    dfun  = dskewt,
    pfun  = pskewt,
    qfun  = qskewt,
    xs    = c(-2, -1, 0, 1, 2),
    mu = 0, sigma = 1, skew = 0, df = 5
  )
})

test_that("skewt passes standard distribution checks (mu=0, sigma=1, skew=2, df=5)", {
  check_continuous_dist(
    dfun  = dskewt,
    pfun  = pskewt,
    qfun  = qskewt,
    xs    = c(-0.4, 0.2, 0.7, 1.3, 2.6),
    mu = 0, sigma = 1, skew = 2, df = 5
  )
})

test_that("skewt AD gradient has no NaN", {
  check_ad_gradient(dskewt,     rskewt,     mu = 0, sigma = 1, skew = 2, df = 5)
})

test_that("pskewt under AD matches pskewt outside AD", {
  q <- c(-3, -0.4, 0.2, 0.7, 1.3, 2.6, 15)
  F <- check_ad_cdf(pskewt, dskewt, q, mu = 0.2, sigma = 1.3, skew = 2, df = 5)
  # tape stays correct at other parameters, including a different skew direction
  expect_equal(F(c(1, 0.5, -3, 2.5)), pskewt(q, 1, 0.5, -3, 2.5), tolerance = 1e-12)
  check_ad_cdf(pskewt, dskewt, c(-40, 0, 60), mu = 0, sigma = 1, skew = -1, .fixed = list(df = 2),
               .args = list(lower.tail = FALSE, log.p = TRUE))
})

test_that("pskewt under AD has the right derivative in df", {
  q <- c(-3, 0, 0.2, 2.6)
  ref <- function(df) sapply(q, function(x) stats::integrate(function(y) dskewt(y, 0, 1.3, 2, df),
    -Inf, x, rel.tol = 1e-13, abs.tol = 0)$value)
  F <- RTMB::MakeTape(function(p) pskewt(q, 0, 1.3, 2, p), 3.5)
  h <- 1e-4
  expect_equal(as.vector(F$jacobian(3.5)), (ref(3.5 + h) - ref(3.5 - h)) / (2 * h), tolerance = 1e-6)
})

test_that("skewt supports OSA residuals", {
  set.seed(1)
  check_osa_cdf(dskewt, pskewt, rskewt(30, 1, 2, 3, 5), mu = 1, sigma = 2, skew = 3, df = 5)
})

test_that("the skew derivative of dskewt and pskewt is not zero at skew = 0", {
  # this used to be exactly zero, so that skew could not move away from a start at zero
  x <- c(-1, 0.5, 2)
  h <- 1e-5
  for (f in list(dskewt, pskewt)) {
    g <- function(a) f(x, 0, 1, a, 5)
    F <- RTMB::MakeTape(g, 0)
    expect_equal(as.vector(F$jacobian(0)), (g(h) - g(-h)) / (2 * h), tolerance = 1e-6)
  }
})

test_that("pskewt under AD has correct second derivatives", {
  check_ad_cdf_hessian(pskewt, c(-1, 0.2, 0.5, 2, 4), mu = 0.3, sigma = 1.5, skew = 2,
                       .fixed = list(df = 5))
})

test_that("rskewt recycles vector parameters and matches pskewt", {
  skip_if_not_installed("sn")
  # sn::rst is not vectorised over its parameters, which rskewt used to call
  set.seed(1)
  s <- rep(1:2, 5000)
  x <- rskewt(length(s), c(-3, 3)[s], c(1, 2)[s], c(-2, 4)[s], c(4, Inf)[s])
  expect_length(x, 10000)
  expect_gt(ks.test(x[s == 1], function(q) sn::pst(q, -3, 1, -2, 4))$p.value, 1e-3)
  expect_gt(ks.test(x[s == 2], function(q) sn::psn(q, 3, 2, 4))$p.value, 1e-3)
  expect_length(rskewt(0), 0)
})

test_that("pskewt and qskewt recycle vector skew and df", {
  skip_if_not_installed("sn")
  mu <- c(-1, 0, 2, 0); sigma <- c(1, 2, 0.5, 1); skew <- c(-2, 3, 0, 3); df <- c(4, 7.5, Inf, 7.5)
  q <- c(-1.5, 0.3, 2.2, 4)
  ref <- mapply(function(q, m, o, a, v) sn::pst(q, m, o, a, v), q, mu, sigma, skew, df)
  expect_equal(pskewt(q, mu, sigma, skew, df), ref, tolerance = 1e-12)
  # sn::qst is only accurate to about 5e-7 in p, hence the round trip
  p <- c(0.1, 0.5, 0.8, 0.99)
  expect_equal(pskewt(qskewt(p, mu, sigma, skew, df), mu, sigma, skew, df), p, tolerance = 1e-13)
  expect_equal(qskewt(p[3], 2, 0.5, 0, Inf), qskewnorm(p[3], 2, 0.5, 0), tolerance = 1e-14)
  expect_equal(pskewt2(qskewt2(p, 1, 2, skew, c(4, 7.5, 30, 7.5)), 1, 2, skew, c(4, 7.5, 30, 7.5)),
               p, tolerance = 1e-7)
})

test_that("pskewt is accurate in both tails", {
  skip_if_not_installed("sn")
  # 1 - p cancels in the upper tail, and sn's far tail approximation (|z| > 30) for
  # non-integer df was off by 0.8% here
  tail_int <- function(q, a, nu) {
    integrate(function(u) sn::dst(q / u, 0, 1, a, nu) * abs(q) / u^2, 0, 1, rel.tol = 1e-13)$value
  }
  expect_equal(pskewt(40, 0, 1, 2, 5.5, lower.tail = FALSE), tail_int(40, 2, 5.5), tolerance = 1e-8)
  expect_equal(pskewt(12, 0, 1, 0, 5, lower.tail = FALSE), tail_int(12, 0, 5), tolerance = 1e-8)
  expect_equal(pskewt(-20, 0, 1, 2, 4, log.p = TRUE), log(tail_int(-20, 2, 4)), tolerance = 1e-8)
  expect_equal(pskewt(c(-20, 1, 40), 1, 2, 2, 5.5, lower.tail = FALSE),
               1 - pskewt(c(-20, 1, 40), 1, 2, 2, 5.5), tolerance = 1e-8)
})

# reference tail beyond z on its side, by integrating the density in u = z / x
st_tail_ref <- function(z, a, nu) {
  stats::integrate(function(u) dskewt(z / u, 0, 1, a, nu) * abs(z) / u^2, 0, 1,
                   rel.tol = 1e-13, abs.tol = 0)$value
}

test_that("pskewt keeps its relative accuracy far out in both tails", {
  for (nu in c(0.7, 3.5, 40)) {
    for (a in c(-20, -0.5, 3)) {
      for (z in c(-30, -2, 0.3, 6, 50)) {
        lt <- pskewt(z, 0, 1, a, nu, lower.tail = z < 0, log.p = TRUE)
        expect_equal(lt, log(st_tail_ref(z, a, nu)), tolerance = 1e-10)
      }
    }
  }
  # z = 0, infinite z, skew = +-Inf and df = Inf
  expect_equal(pskewt(0, 0, 1, 3, 4), 0.5 - atan(3) / pi, tolerance = 1e-14)
  expect_equal(pskewt(c(-Inf, Inf), 0, 1, 3, 4), c(0, 1))
  expect_equal(pskewt(c(-Inf, Inf), 0, 1, 3, 4, log.p = TRUE), c(-Inf, 0))
  expect_equal(pskewt(c(-1, 1), 0, 1, Inf, 3), c(0, 2 * stats::pt(1, 3) - 1), tolerance = 1e-14)
  expect_equal(pskewt(c(-1, 1), 0, 1, -Inf, 3), c(2 * stats::pt(-1, 3), 1), tolerance = 1e-14)
  expect_equal(pskewt(c(-30, 0.4), 0, 1, 2, Inf, log.p = TRUE), pskewnorm(c(-30, 0.4), 0, 1, 2, log.p = TRUE),
               tolerance = 1e-14)
})

test_that("pskewt(log.p = TRUE) stays accurate where T_nu(z) underflows", {
  z <- -1000
  nu <- 200
  logP <- stats::pt(z, nu, log.p = TRUE) # about -850
  # skew 0 is the t distribution itself
  expect_equal(pskewt(z, 0, 1, 0, nu, log.p = TRUE), logP, tolerance = 1e-13)
  # heavy far tail: 2 T_nu(z) minus a light tail that is smaller by a factor of about 5^-100
  expect_equal(pskewt(z, 0, 1, -2, nu, log.p = TRUE), log(2) + logP, tolerance = 1e-13)
  # near regime: T_nu(z) + 1 / pi int_c^0 S(z^2 (1 + x^2)) / (1 + x^2) dx, S scaled by S(z^2)
  c <- -1e-4
  lS <- function(x) -nu / 2 * log1p(z^2 * (1 + x^2) / nu)
  I <- integrate(function(x) exp(lS(x) - lS(0)) / (1 + x^2), c, 0, rel.tol = 1e-13)$value
  expect_equal(pskewt(z, 0, 1, c, nu, log.p = TRUE), logP + log1p(exp(lS(0) - logP) * I / pi),
               tolerance = 1e-12)
  # and under AD
  F <- RTMB::MakeTape(function(s) pskewt(z, 0, 1, s, nu, log.p = TRUE), -2)
  expect_equal(F(-2), log(2) + logP, tolerance = 1e-13)
})

test_that("qskewt inverts pskewt in both tails", {
  p <- 10^-c(300, 100, 20, 5, 1, 0.3)
  for (pr in list(c(3, 4), c(-5, 2.5), c(1, 30), c(50, 200))) {
    a <- pr[1]; nu <- pr[2]
    expect_equal(pskewt(qskewt(p, 0, 1, a, nu), 0, 1, a, nu), p, tolerance = 1e-10)
    expect_equal(pskewt(qskewt(p, 0, 1, a, nu, lower.tail = FALSE), 0, 1, a, nu, lower.tail = FALSE),
                 p, tolerance = 1e-10)
  }
  expect_equal(qskewt(log(1e-20), 1, 2, 3, 4, log.p = TRUE), qskewt(1e-20, 1, 2, 3, 4), tolerance = 1e-12)
  # the 1e-8 quantile, which the sn version got wrong by a factor of 3 in p
  expect_equal(pskewt(qskewt(1e-8, 0, 1, 3, 4.5), 0, 1, 3, 4.5), 1e-8, tolerance = 1e-12)
})

test_that("qskewt has the right AD derivatives", {
  p <- c(1e-10, 0.02, 0.4, 0.97); a <- 3; nu <- 4
  F <- RTMB::MakeTape(function(x) qskewt(p, 0, 1, x[1], x[2]), c(a, nu))
  J <- F$jacobian(c(a, nu))
  q <- F(c(a, nu))
  f <- dskewt(q, 0, 1, a, nu)
  # dq/dskew = -dF/dskew / f, with dF/dskew = -S(q^2 (1 + a^2)) / (pi (1 + a^2))
  expect_equal(J[, 1], (1 + q^2 * (1 + a^2) / nu)^(-nu / 2) / (pi * (1 + a^2)) / f, tolerance = 1e-12)
  # dq/ddf = -dF/ddf / f
  h <- 1e-4
  dF <- (pskewt(q, 0, 1, a, nu + h) - pskewt(q, 0, 1, a, nu - h)) / (2 * h)
  expect_equal(J[, 2], -dF / f, tolerance = 1e-6)
  # dq/dp = 1 / f and d2q/dp2 = -f' / f^3
  G <- RTMB::MakeTape(function(x) qskewt(x, 0, 1, a, nu), 0.3)
  q <- G(0.3); f <- dskewt(q, 0, 1, a, nu)
  fprime <- RTMB::MakeTape(function(x) dskewt(x, 0, 1, a, nu), q)$jacobian(q)[1, 1]
  expect_equal(G$jacobian(0.3)[1, 1], 1 / f, tolerance = 1e-12)
  expect_equal(G$jacfun()$jacobian(0.3)[1, 1], -fprime / f^3, tolerance = 1e-10)
})
