# Tests for the quantile functions found by root finding (root_quantile)

test_that("the taped solver for many values gives the loop's results", {
  p <- c(1e-300, 1e-5, 0.3, 0.5, 0.9, 1 - 1e-12)
  pp <- rep(p, 6) # 36 values, so the taped solver is used
  expect_equal(qexgauss(pp, 1, 2, 0.3)[1:6], qexgauss(p, 1, 2, 0.3), tolerance = 1e-10)
  expect_equal(qbhatt(pp, 1, 0.5, 3)[1:6], qbhatt(p, 1, 0.5, 3), tolerance = 1e-10)
  expect_equal(qfoldnorm(pp, 1, 2)[1:6], qfoldnorm(p, 1, 2), tolerance = 1e-10)
})

test_that("root quantiles are accurate in both tails", {
  p <- c(1e-300, 1e-20, 1e-5)
  expect_equal(pexgauss(qexgauss(p, 1, 2, 0.3), 1, 2, 0.3), p, tolerance = 1e-10)
  expect_equal(pexgauss(qexgauss(p, 1, 2, 0.3, lower.tail = FALSE), 1, 2, 0.3, lower.tail = FALSE),
               p, tolerance = 1e-10)
  expect_equal(pfoldnorm(qfoldnorm(1e-12, 1, 2, lower.tail = FALSE), 1, 2, lower.tail = FALSE),
               1e-12, tolerance = 1e-10)
  expect_equal(qexgauss(log(0.2), 1, 2, 0.3, log.p = TRUE), qexgauss(0.2, 1, 2, 0.3))
})

test_that("root quantiles give the ends of the support for p = 0 and 1, NaN outside", {
  expect_equal(qexgauss(c(0, 1, 1.5, NA), 1, 2, 0.3), c(-Inf, Inf, NaN, NaN))
  expect_equal(qfoldnorm(c(0, 1, -0.5), 1, 2), c(0, Inf, NaN))
})

test_that("root quantiles have correct first and second derivatives", {
  # AD derivatives of q(p, a, b, c) against central differences of the numbers
  check <- function(qfun, th) {
    F <- RTMB::MakeTape(function(th) do.call(qfun, as.list(th)), th)
    f <- function(th) do.call(qfun, as.list(th))
    h <- 1e-5
    fd <- sapply(seq_along(th), function(j) {
      e <- replace(numeric(length(th)), j, h)
      (f(th + e) - f(th - e)) / (2 * h)
    })
    expect_equal(F$jacobian(th)[1, ], fd, tolerance = 1e-7)
    J <- F$jacfun()
    fd2 <- sapply(seq_along(th), function(j) {
      e <- replace(numeric(length(th)), j, h)
      (J(th + e) - J(th - e)) / (2 * h)
    })
    expect_equal(J$jacobian(th), fd2, tolerance = 1e-6)
  }
  check(qexgauss, c(0.3, 1, 0.5, 2))
  check(qbhatt, c(0.8, 1, 0.5, 3))
  check(qfoldnorm, c(0.7, 1, 2))
})
