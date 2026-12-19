# Tests for the location-scale t distribution

test_that("t2 passes standard distribution checks (mu=0, sigma=1, df=5)", {
  check_continuous_dist(
    dfun  = dt2,
    pfun  = pt2,
    qfun  = qt2,
    xs    = c(-2, -1, 0, 1, 2),
    mu = 0, sigma = 1, df = 5
  )
})

test_that("t2 passes standard distribution checks (mu=2, sigma=3, df=10)", {
  check_continuous_dist(
    dfun  = dt2,
    pfun  = pt2,
    qfun  = qt2,
    xs    = c(-4, 0, 2, 5, 8),
    mu = 2, sigma = 3, df = 10
  )
})

test_that("t2 AD gradient has no NaN", {
  check_ad_gradient(dt2,        rt2,        mu = 0, sigma = 1, df = 5)
})

test_that("pt.ad matches stats::pt, including derivatives at and around q = 0", {
  q <- c(-3, -1e-3, -2e-4, 0, 2e-4, 1e-3, 0.4, 5)
  h <- 1e-5
  for (df in c(0.5, 1, 5, 50)) {
    F <- RTMB::MakeTape(function(x) pt.ad(x, df), q)
    expect_equal(F(q), stats::pt(q, df), tolerance = 1e-12)
    # dF/dq is the density, also at q = 0, where it used to be 0
    expect_equal(diag(F$jacobian(q)), stats::dt(q, df), tolerance = 1e-9)
    G <- RTMB::MakeTape(function(d) pt.ad(q, d), df)
    expect_equal(as.vector(G$jacobian(df)), (stats::pt(q, df + h) - stats::pt(q, df - h)) / (2 * h),
                 tolerance = 1e-6)
  }
  # higher derivatives at 0, which the Laplace approximation needs: F'' = 0, F''' = -(df + 1) / df * f(0)
  H1 <- RTMB::MakeTape(function(x) pt.ad(x, 5), 0)$jacfun()
  H2 <- H1$jacfun()
  H3 <- H2$jacfun()
  expect_equal(c(H1(0), H2(0), H3(0)), c(stats::dt(0, 5), 0, -6 / 5 * stats::dt(0, 5)), tolerance = 1e-10)
})

test_that("pt2 has the right gradient at q = mu", {
  check_ad_cdf(pt2, dt2, c(-1, 2, 2 + 1e-4, 5), mu = 2, sigma = 3, df = 10)
})

test_that("the upper tail of pt.ad and pt2 is accurate far out", {
  q <- c(-2, 0.5, 5, 30, 1e3)
  for (df in c(1, 4, 30)) {
    F <- RTMB::MakeTape(function(x) pt.ad(x, df, lower.tail = FALSE), q)
    expect_equal(F(q), stats::pt(q, df, lower.tail = FALSE), tolerance = 1e-12)
    expect_equal(diag(F$jacobian(q)), -stats::dt(q, df), tolerance = 1e-9)
    # also through the internal generic, and through pt2
    G <- RTMB::MakeTape(function(x) RTMBdist:::pt(x, df, lower.tail = FALSE, log.p = TRUE), q)
    expect_equal(G(q), stats::pt(q, df, lower.tail = FALSE, log.p = TRUE), tolerance = 1e-12)
    expect_equal(pt2(3 * q + 1, 1, 3, df, lower.tail = FALSE), stats::pt(q, df, lower.tail = FALSE), tolerance = 1e-12)
  }
})

test_that("pt.ad(log.p = TRUE) is accurate where the probability underflows", {
  q <- -c(20, 1e3, 1e10, 1e100)
  for (df in c(0.7, 4, 30, 1e3, 1e5)) {
    ref <- stats::pt(q, df, log.p = TRUE)
    F <- RTMB::MakeTape(function(x) pt.ad(x, df, log.p = TRUE), q)
    expect_equal(F(q), ref, tolerance = 1e-13)
    # d/dq log T(q) = f(q) / T(q)
    expect_equal(diag(F$jacobian(q)), exp(stats::dt(q, df, log = TRUE) - ref), tolerance = 1e-10)
    # the upper tail by symmetry
    G <- RTMB::MakeTape(function(x) pt.ad(x, df, lower.tail = FALSE, log.p = TRUE), -q)
    expect_equal(G(-q), ref, tolerance = 1e-13)
    # derivative in df, against central differences of stats::pt
    H <- RTMB::MakeTape(function(d) pt.ad(q, d, log.p = TRUE), df)
    h <- 1e-5 * df
    fd <- (stats::pt(q, df + h, log.p = TRUE) - stats::pt(q, df - h, log.p = TRUE)) / (2 * h)
    expect_equal(as.vector(H$jacobian(df)), fd, tolerance = 1e-7)
  }
})

test_that("qt.ad matches stats::qt, with derivatives in p and df", {
  p <- c(1e-12, 1e-4, 0.03, 0.5, 0.8, 1 - 1e-9)
  for (df in c(0.7, 1, 4, 30, 1e4)) {
    F <- RTMB::MakeTape(function(th) qt.ad(th[-1], th[1]), c(df, p))
    expect_equal(F(c(df, p)), stats::qt(p, df), tolerance = 1e-10)
    J <- F$jacobian(c(df, p))
    expect_equal(diag(J[, -1]), 1 / stats::dt(stats::qt(p, df), df), tolerance = 1e-8) # dq/dp = 1 / f(q)
    h <- 1e-4 * df
    expect_equal(J[, 1], (stats::qt(p, df + h) - stats::qt(p, df - h)) / (2 * h), tolerance = 1e-5)
    # the tape is recorded once, so it must also be right at other parameter values
    expect_equal(F(c(2 * df, rev(p))), stats::qt(rev(p), 2 * df), tolerance = 1e-10)
  }
  # upper tail and log scale, far out
  G <- RTMB::MakeTape(function(d) qt.ad(c(1e-20, 1e-5), d, lower.tail = FALSE), 3)
  expect_equal(G(3), stats::qt(c(1e-20, 1e-5), 3, lower.tail = FALSE), tolerance = 1e-10)
  H <- RTMB::MakeTape(function(d) qt.ad(-c(400, 2, 0.1, 600), d, log.p = TRUE), 3)
  expect_equal(H(3)[1:3], stats::qt(-c(400, 2, 0.1), 3, log.p = TRUE), tolerance = 1e-10)
  # at log p = -600, stats::qt is off by about 1e-8, so check against stats::pt instead
  expect_equal(stats::pt(H(3)[4], 3, log.p = TRUE), -600, tolerance = 1e-13)
  # second derivative in df, which the Laplace approximation needs
  D2 <- RTMB::MakeTape(function(d) qt.ad(0.9, d), 4)$jacfun()$jacfun()
  expect_equal(as.vector(D2(4)), (stats::qt(0.9, 4.001) - 2 * stats::qt(0.9, 4) + stats::qt(0.9, 3.999)) / 1e-6, tolerance = 1e-4)
  # plain numbers go to stats::qt, and qt2 works under AD
  expect_identical(qt.ad(c(0.1, 0.7), 3), stats::qt(c(0.1, 0.7), 3))
  Q <- RTMB::MakeTape(function(s) qt2(c(0.2, 0.99), 1, s, 5), 2)
  expect_equal(Q(2), 1 + 2 * stats::qt(c(0.2, 0.99), 5), tolerance = 1e-10)
})

test_that("qt() inside RTMBdist dispatches to stats::qt for numbers and to qt.ad under AD", {
  qt_int <- RTMBdist:::qt
  expect_identical(qt_int(c(0.1, 0.7), 3, lower.tail = FALSE), stats::qt(c(0.1, 0.7), 3, lower.tail = FALSE))
  # AD in p, in df, or in both
  F <- RTMB::MakeTape(function(p) qt_int(p, 3), c(0.1, 0.7))
  expect_equal(F(c(0.2, 0.9)), stats::qt(c(0.2, 0.9), 3), tolerance = 1e-10)
  G <- RTMB::MakeTape(function(d) qt_int(c(0.1, 0.7), d, log.p = FALSE), 3)
  expect_equal(G(6), stats::qt(c(0.1, 0.7), 6), tolerance = 1e-10)
  H <- RTMB::MakeTape(function(th) qt_int(log(th[1]), th[2], lower.tail = FALSE, log.p = TRUE), c(0.01, 4))
  expect_equal(H(c(0.01, 4)), stats::qt(log(0.01), 4, lower.tail = FALSE, log.p = TRUE), tolerance = 1e-10)
  expect_error(RTMB::MakeTape(function(d) qt_int(0.3, d, ncp = 1), 3), "non-centrality")
})

test_that("numeric qt() is accurate in the upper tail, also for df < 1", {
  # stats::qt loses accuracy in the upper tail for small df (qt(1 - eps, 0.5) is 2^100),
  # while its lower tail is accurate, so the upper tail is checked against it by symmetry
  eps <- .Machine$double.eps
  ref <- -stats::qt(eps, 0.5)
  expect_equal(RTMBdist:::qt(1 - eps, 0.5), ref, tolerance = 1e-12)
  expect_equal(RTMBdist:::qt(eps, 0.5, lower.tail = FALSE), ref, tolerance = 1e-12)
  expect_equal(RTMBdist:::qt(log1p(-eps), 0.5, log.p = TRUE), ref, tolerance = 1e-12)
  expect_equal(qt.ad(1 - eps, 0.5), ref, tolerance = 1e-12)
  # ordinary values, the edges and recycling are unchanged
  p <- c(0, 0.1, 0.5, 0.9, 1)
  expect_equal(RTMBdist:::qt(p, 3), stats::qt(p, 3))
  expect_equal(RTMBdist:::qt(0.9, c(1, 2, 3)), stats::qt(0.9, c(1, 2, 3)))
  expect_equal(RTMBdist:::qt(log(p), 3, log.p = TRUE), stats::qt(p, 3))
  expect_equal(RTMBdist:::qt(0.9, 3, ncp = 1), stats::qt(0.9, 3, ncp = 1))
})
