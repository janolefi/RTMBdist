# Tests for pbvnorm() and the distribution function of the Gaussian copula

test_that("pbvnorm agrees with mvtnorm in both regimes and at the switch", {
  skip_if_not_installed("mvtnorm")
  q <- c(-8, -3, -0.7, 0, 0.4, 2.5, 8)
  g <- expand.grid(x = q, y = q)
  for (r in c(-0.9999, -0.99, -0.93, -0.925, -0.92, -0.5, 0, 0.3, 0.8, 0.92, 0.925, 0.95, 0.999)) {
    ref <- mapply(function(x, y) mvtnorm::pmvnorm(upper = c(x, y), corr = matrix(c(1, r, r, 1), 2))[1], g$x, g$y)
    expect_lt(max(abs(pbvnorm(g$x, g$y, r) - ref)), 1e-14)
  }
})

test_that("pbvnorm has the known special values and handles infinite arguments", {
  r <- c(-0.97, -0.5, 0, 0.6, 0.97)
  expect_equal(pbvnorm(0, 0, r), 1 / 4 + asin(r) / (2 * pi), tolerance = 1e-15) # Sheppard's formula
  for (rho in r) {
    expect_equal(pbvnorm(c(Inf, 0.3, -Inf, Inf), c(0.3, Inf, 1, Inf), rho), c(pnorm(0.3), pnorm(0.3), 0, 1))
  }
  expect_equal(pbvnorm(c(-1, 1), 0.5, c(0.2, -0.95)), c(pbvnorm(-1, 0.5, 0.2), pbvnorm(1, 0.5, -0.95))) # recycling
  expect_error(pbvnorm(0, 0, 1), "rho")
})

test_that("pbvnorm has correct AD derivatives, also at ties and when rho crosses the switch", {
  # analytic: dC/dx = phi(x) Phi((y - rho x) / s), dC/drho = bivariate density
  x <- c(-2, -0.5, 0.3, 1.7, 1.7, -1.2); y <- c(0.4, -0.5, 0.3, -1, 1.7, 1.2) # ties x = y and x = -y
  for (r in c(-0.97, -0.925, -0.3, 0.6, 0.925, 0.93, 0.999)) {
    F <- RTMB::MakeTape(function(p) pbvnorm(p[1:6], p[7:12], p[13]), c(x, y, r))
    J <- F$jacobian(c(x, y, r))
    s <- sqrt(1 - r * r)
    dens <- exp(-(x * x - 2 * r * x * y + y * y) / (2 * s * s)) / (2 * pi * s)
    expect_equal(diag(J[, 1:6]), dnorm(x) * pnorm((y - r * x) / s), tolerance = 1e-10)
    expect_equal(diag(J[, 7:12]), dnorm(y) * pnorm((x - r * y) / s), tolerance = 1e-10)
    expect_equal(J[, 13], dens, tolerance = 1e-10)
    # the tape stays right when rho moves into the other regime
    expect_equal(F(c(x, y, sign(r) * 0.95 - r / 2)), pbvnorm(x, y, sign(r) * 0.95 - r / 2), tolerance = 1e-14)
  }
  # second derivative in rho, which the Laplace approximation needs: d/drho of the density
  H <- RTMB::MakeTape(function(r) pbvnorm(0.3, -0.8, r), 0.5)$jacfun()$jacfun()
  dens <- function(r) exp(-(0.09 + 1.6 * 0.3 * r + 0.64) / (2 * (1 - r * r))) / (2 * pi * sqrt(1 - r * r))
  for (r in c(0.5, 0.95)) expect_equal(as.vector(H(r)), (dens(r + 1e-6) - dens(r - 1e-6)) / 2e-6, tolerance = 1e-6)
})

test_that("pbvnorm derivatives stay finite at the clipped copula arguments", {
  z <- qnorm(.Machine$double.eps)
  x <- c(z, -z, z, -z, 0, 1); y <- c(z, -z, -z, z, 0, 1)
  for (r in c(-0.99999, -0.925, 0, 0.925, 0.99999)) {
    F <- RTMB::MakeTape(function(p) pbvnorm(p[1:6], p[7:12], p[13]), c(x, y, r))
    expect_true(all(is.finite(F$jacobian(c(x, y, r)))))
  }
})

test_that("pbvnorm(sparse = FALSE) has the same values, gradients and Hessians as the taped version", {
  # per point, also where |rho| > 0.925, near +-1 and at infinite or clamped arguments
  pts <- rbind(c(0.5, -1, 0.3), c(-0.3, 0.4, 0.93), c(0.8, -0.8, -0.97), c(1, 1.0001, 0.999),
               c(Inf, 0.5, 0.4), c(50, -0.2, 0.96), c(-6, -6, 0.98))
  for (i in seq_len(nrow(pts))) {
    v <- pts[i, ]
    Ft <- RTMB::MakeTape(function(p) pbvnorm(p[1], p[2], p[3]), v)
    Fa <- RTMB::MakeTape(function(p) pbvnorm(p[1], p[2], p[3], sparse = FALSE), v)
    expect_equal(Fa(v), Ft(v), tolerance = 1e-15)
    expect_equal(Fa$jacobian(v), Ft$jacobian(v), tolerance = 1e-12)
    expect_equal(Fa$jacfun()$jacobian(v), Ft$jacfun()$jacobian(v), tolerance = 1e-10)
  }
  # many values with recycled rho: Hessian in shifts of x, y and rho (several values at once is
  # where atomic Hessians have gone wrong on macOS, kaskr/adcomp#427)
  set.seed(2); x <- rnorm(50); y <- rnorm(50)
  f <- function(sparse) function(p) sum(log(pbvnorm(x + p[1], y + p[2], p[3], sparse)))
  Ht <- RTMB::MakeTape(f(TRUE), c(0, 0, 0.5))$jacfun()$jacobian(c(0.1, -0.1, 0.6))
  Ha <- RTMB::MakeTape(f(FALSE), c(0, 0, 0.5))$jacfun()$jacobian(c(0.1, -0.1, 0.6))
  expect_equal(Ha, Ht, tolerance = 1e-8)
  expect_equal(cgaussian(0.6, sparse = FALSE)$C(0.3, 0.8), cgaussian(0.6)$C(0.3, 0.8))
})

test_that("the Gaussian copula has a distribution function and works with two discrete margins", {
  u <- c(0.05, 0.2, 0.5, 0.77, 0.95); v <- c(0.3, 0.9, 0.5, 0.1, 0.6)
  expect_equal(cgaussian(0.6)$C(u, v), pbvnorm(qnorm(u), qnorm(v), 0.6))
  for (r in c(0, 90, 180, 270)) for (rho in c(-0.4, 0.6, 0.95)) check_pieces(cgaussian(rho, r), u, v)
  g <- expand.grid(y1 = 0:40, y2 = 0:50)
  for (rho in c(-0.5, 0.7, 0.97)) {
    p <- dcopula_custom(dpois(g$y1, 3), dpois(g$y2, 5), ppois(g$y1, 3), ppois(g$y2, 5), cgaussian(rho), discrete = TRUE)
    expect_equal(sum(p), 1, tolerance = 1e-10)
    expect_equal(as.vector(tapply(p, g$y1, sum)), dpois(0:40, 3), tolerance = 1e-8)
  }
  expect_output(print(cgaussian(0.5)), "any combination of continuous and discrete")
})

# bivariate t ---------------------------------------------------------------------------------

test_that("pbvt agrees with mvtnorm for integer df", {
  skip_if_not_installed("mvtnorm")
  q <- c(-6, -1.3, 0, 0.7, 4)
  g <- expand.grid(x = q, y = q)
  for (df in c(1, 3, 30)) for (r in c(-0.95, -0.3, 0.5, 0.99)) {
    ref <- mapply(function(x, y) mvtnorm::pmvt(upper = c(x, y), corr = matrix(c(1, r, r, 1), 2), df = df,
                                                algorithm = mvtnorm::TVPACK(1e-15))[1], g$x, g$y)
    expect_lt(max(abs(pbvt(g$x, g$y, r, df) - ref)), 1e-10)
  }
})

test_that("pbvt has the right margins and special values, also for non-integer df", {
  for (df in c(0.7, 2.5, 12.3)) for (r in c(-0.9, 0.4, 0.97)) {
    expect_equal(pbvt(c(-2, 0.3, 5), Inf, r, df), stats::pt(c(-2, 0.3, 5), df), tolerance = 1e-10)
    expect_equal(pbvt(0, 0, r, df), 1 / 4 + asin(r) / (2 * pi), tolerance = 1e-10) # as for every elliptical law
  }
  expect_equal(pbvt(c(-1, 0.4), c(0.5, 2), 0.6, 1e6), pbvnorm(c(-1, 0.4), c(0.5, 2), 0.6), tolerance = 1e-6)
  expect_error(pbvt(0, 0, 0.5, -1), "df")
})

test_that("pbvt has correct AD derivatives in all arguments", {
  x <- c(0.5, -2, 1.3); y <- c(-1, -2, 3); r <- 0.3; df <- 2.5
  F <- RTMB::MakeTape(function(p) pbvt(p[1:3], p[4:6], p[7], p[8]), c(x, y, r, df))
  J <- F$jacobian(c(x, y, r, df))
  # dT2/dx = t_df(x) T_{df+1}((y - rho x) / sqrt((df + x^2)(1 - rho^2) / (df + 1)))
  expect_equal(diag(J[, 1:3]), stats::dt(x, df) * stats::pt((y - r * x) / sqrt((df + x * x) * (1 - r * r) / (df + 1)), df + 1), tolerance = 1e-8)
  # dT2/drho = E[phi2(x S, y S; rho)] = (1 + Q / df)^(-df / 2) / (2 pi sqrt(1 - rho^2)), Q the quadratic form
  Q <- (x * x - 2 * r * x * y + y * y) / (1 - r * r)
  expect_equal(J[, 7], (1 + Q / df)^(-df / 2) / (2 * pi * sqrt(1 - r * r)), tolerance = 1e-8)
  h <- 1e-5
  expect_equal(J[, 8], (pbvt(x, y, r, df + h) - pbvt(x, y, r, df - h)) / (2 * h), tolerance = 1e-6)
  # the tape gives the right values at other parameters
  expect_equal(F(c(y, x, -0.8, 7)), pbvt(y, x, -0.8, 7), tolerance = 1e-10)
})

test_that("the t copula has a distribution function and works with two discrete margins", {
  u <- c(0.05, 0.2, 0.5, 0.77, 0.95); v <- c(0.3, 0.9, 0.5, 0.1, 0.6)
  for (r in c(0, 90, 180, 270)) check_pieces(cstudent(0.6, 2.5, r), u, v)
  check_pieces(cstudent(-0.8, 0.8), u, v)
  g <- expand.grid(y1 = 0:25, y2 = 0:30)
  p <- dcopula_custom(dpois(g$y1, 3), dpois(g$y2, 5), ppois(g$y1, 3), ppois(g$y2, 5), cstudent(0.7, 3), discrete = TRUE)
  expect_equal(sum(p), 1, tolerance = 1e-8)
  expect_equal(as.vector(tapply(p, g$y1, sum)), dpois(0:25, 3), tolerance = 1e-7)
})

test_that("pbvt works for small df, with finite derivatives", {
  for (df in c(0.02, 0.05, 0.15, 0.3)) {
    for (r in c(-0.7, 0.4)) {
      expect_equal(pbvt(c(-2, 0.3, 5), Inf, r, df), stats::pt(c(-2, 0.3, 5), df), tolerance = 1e-10)
      expect_equal(pbvt(0, 0, r, df), 1 / 4 + asin(r) / (2 * pi), tolerance = 1e-10)
    }
    # derivatives in all four arguments are finite, and d/dx is the known closed form
    F <- RTMB::MakeTape(function(p) pbvt(p[1], p[2], p[3], p[4]), c(-0.5, 1, 0.4, df))
    J <- F$jacobian(c(-0.5, 1, 0.4, df))
    expect_true(all(is.finite(J)))
    dx <- stats::dt(-0.5, df) * stats::pt((1 + 0.4 * 0.5) / sqrt((df + 0.25) * (1 - 0.16) / (df + 1)), df + 1)
    expect_equal(J[1], dx, tolerance = 1e-5) # 5e-6 at df = 0.02, below 1e-9 from df = 0.05 on
  }
})

test_that("pbvt has finite derivatives at infinite x or y", {
  # with y = Inf, pbvt is the t distribution function of x, so its derivative in df is that of pt
  F <- RTMB::MakeTape(function(p) pbvt(p[1], Inf, p[2], p[3]), c(0.5, 0.3, 4))
  G <- RTMB::MakeTape(function(p) pt.ad(p[1], p[2]), c(0.5, 4))
  J <- F$jacobian(c(0.5, 0.3, 4))
  expect_true(all(is.finite(J)))
  expect_equal(J[c(1, 3)], as.vector(G$jacobian(c(0.5, 4))), tolerance = 1e-8)
  expect_equal(J[2], 0, tolerance = 1e-10)
})

test_that("pbvt has finite derivatives far in the tails of small df", {
  # points where the derivatives of RTMB's integrate() used to be NaN, although the values were right
  pts <- rbind(c(-594.3, -6574.4, -0.108, 1.946), c(-1.34e57, 3.47e70, -0.782, 0.0871),
               c(-7.53e21, -2.04e12, -0.469, 0.328), c(-2.47e32, 1.51e5, 0.543, 0.183))
  for (i in seq_len(nrow(pts))) {
    F <- RTMB::MakeTape(function(p) pbvt(p[1], p[2], p[3], p[4]), pts[i, ])
    expect_true(all(is.finite(F$jacobian(pts[i, ]))))
  }
})
