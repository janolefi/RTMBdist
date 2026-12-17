# Tests for the Bhattacharjee distribution

test_that("bhatt passes standard distribution checks", {
  xs <- c(-3, 0, 1, 2.5, 4)
  check_continuous_dist(dbhatt, pbhatt, qbhatt, xs = xs, mu = 1, sigma = 2, a = 0.1)
  check_continuous_dist(dbhatt, pbhatt, qbhatt, xs = xs, mu = 1, sigma = 0.5, a = 1)
  check_continuous_dist(dbhatt, pbhatt, qbhatt, xs = xs, mu = 1, sigma = 0.5, a = 8)
})

test_that("dbhatt and pbhatt match extraDistr", {
  # reference values from extraDistr::dbhatt / pbhatt, baked in
  x <- c(-2, 0, 1, 2.6, 4)
  d <- c(0.0191409313773444, 0.230856791710398, 0.248931316509957, 0.179036320401408, 0.0191409313773444)
  p <- c(0.00602369460358246, 0.256023355170841, 0.5, 0.869087073860203, 0.993976305396417)
  expect_equal(dbhatt(x, 1, 0.7, 2), d, tolerance = 1e-12)
  expect_equal(pbhatt(x, 1, 0.7, 2), p, tolerance = 1e-12)
})

test_that("bhatt has the normal and the uniform distribution as limits", {
  x <- c(-2, 0, 0.3, 4)
  expect_equal(dbhatt(x, 0, 1, 1e-5), dnorm(x), tolerance = 1e-8)
  expect_equal(pbhatt(x, 0, 1, 1e-5), pnorm(x), tolerance = 1e-8)
  expect_equal(dbhatt(c(-1, 0.5), 0, 1e-6, 2), c(0.25, 0.25))
})

test_that("both tails are accurate far out", {
  x <- c(20, 500)
  expect_true(all(is.finite(dbhatt(x, log = TRUE))))
  expect_equal(dbhatt(x, log = TRUE), dbhatt(-x, log = TRUE))
  expect_equal(pbhatt(15, lower.tail = FALSE), pbhatt(-15))
  expect_equal(pbhatt(c(-Inf, Inf), 1, 2, 3), c(0, 1))
  expect_equal(pbhatt(qbhatt(1e-20)), 1e-20, tolerance = 1e-8)
  # rounding never takes the distribution function out of [0, 1]
  for (a in c(1e-4, 1, 30)) {
    p <- pbhatt(seq(-75, 75, 0.01), a = a)
    expect_true(all(p >= 0 & p <= 1))
  }
})

test_that("qbhatt handles the end points and the upper tail", {
  expect_equal(qbhatt(c(0, 0.5, 1), 2), c(-Inf, 2, Inf))
  expect_equal(qbhatt(0.1, 1, 2, 3, lower.tail = FALSE), qbhatt(0.9, 1, 2, 3))
  expect_equal(qbhatt(log(0.1), 1, 2, 3, log.p = TRUE), qbhatt(0.1, 1, 2, 3))
})

test_that("bhatt AD derivatives are correct", {
  check_ad_gradient(dbhatt, rbhatt, mu = 1, sigma = 0.7, a = 2)
  xs <- c(-3, 0, 1, 2.5, 5) # includes x = mu, where the two halves of the density meet
  check_ad_cdf(pbhatt, dbhatt, xs, mu = 1.1, sigma = 0.7, a = 2)
  check_ad_cdf(pbhatt, dbhatt, xs, mu = 1.1, sigma = 0.7, a = 2, .args = list(lower.tail = FALSE))
  check_ad_cdf_hessian(pbhatt, xs, mu = 1.1, sigma = 0.7, a = 2)
  check_ad_cdf_hessian(dbhatt, xs, mu = 1, sigma = 0.7, a = 2)
  # gradient of the log density, also far in the tails
  check_ad_cdf(dbhatt, NULL, c(-30, xs, 30), mu = 1, sigma = 0.7, a = 2,
               .args = list(log = TRUE))
})

test_that("bhatt supports OSA residuals", {
  set.seed(1)
  check_osa_cdf(dbhatt, pbhatt, rbhatt(20, 1, 0.7, 2), mu = 1, sigma = 0.7, a = 2)
})

test_that("rbhatt draws from the bhatt", {
  set.seed(1)
  x <- rbhatt(20000, 1, 0.7, 2)
  expect_gt(ks.test(x, pbhatt, 1, 0.7, 2)$p.value, 0.01)
  expect_length(rbhatt(4, mu = 1:4), 4)
})

test_that("bhatt recycles and rejects non-positive parameters", {
  expect_equal(dbhatt(1, 0, 1, c(1, 2)), c(dbhatt(1, 0, 1, 1), dbhatt(1, 0, 1, 2)))
  expect_equal(qbhatt(0.3, 0, 1, c(1, 2)), c(qbhatt(0.3, 0, 1, 1), qbhatt(0.3, 0, 1, 2)))
  expect_error(dbhatt(1, 0, 0, 1), "sigma")
  expect_error(pbhatt(1, 0, 1, 0), "a must")
  expect_error(rbhatt(1, 0, -1, 1), "sigma")
})
