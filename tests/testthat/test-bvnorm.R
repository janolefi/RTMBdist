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

test_that("the Gaussian copula has a distribution function and works with two discrete margins", {
  u <- c(0.05, 0.2, 0.5, 0.77, 0.95); v <- c(0.3, 0.9, 0.5, 0.1, 0.6)
  expect_equal(cgaussian(0.6)$C(u, v), pbvnorm(qnorm(u), qnorm(v), 0.6))
  for (r in c(0, 90, 180, 270)) for (rho in c(-0.4, 0.6, 0.95)) check_pieces(cgaussian(rho, r), u, v)
  g <- expand.grid(y1 = 0:40, y2 = 0:50)
  for (rho in c(-0.5, 0.7, 0.97)) {
    p <- dcopula(dpois(g$y1, 3), dpois(g$y2, 5), ppois(g$y1, 3), ppois(g$y2, 5), cgaussian(rho), discrete = TRUE)
    expect_equal(sum(p), 1, tolerance = 1e-10)
    expect_equal(as.vector(tapply(p, g$y1, sum)), dpois(0:40, 3), tolerance = 1e-8)
  }
  expect_output(print(cgaussian(0.5)), "any combination of continuous and discrete")
})
