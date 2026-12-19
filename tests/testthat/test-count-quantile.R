# Quantile functions of the count families and their shared helpers

test_that("count_quantile() equals qpois()", {
  cdf <- function(k) ppois(k, 7)
  u <- c(0, 0.01, 0.5, 0.999, 1, NA)
  expect_equal(RTMBdist:::count_quantile(u, cdf), qpois(u, 7))
  expect_equal(RTMBdist:::count_quantile(0, function(k) pskellam(k, 1, 6), lower_end = -Inf), -Inf)
})

test_that("count_quantile() handles negative support and the upper end", {
  u <- c(1e-15, 0.5, 1 - 1e-15)
  k <- RTMBdist:::count_quantile(u, function(k) pskellam(k, 1, 6), lower_end = -Inf)
  expect_true(all(pskellam(k, 1, 6) >= u))
  expect_true(all(pskellam(k - 1, 1, 6) < u))
  expect_equal(RTMBdist:::count_quantile(1, function(k) pbinom(k, 5, 0.3), upper_end = 5), 5)
})

test_that("count_quantile() keeps per-element parameters aligned", {
  lam <- c(1, 50)
  expect_equal(RTMBdist:::count_quantile(c(0.5, 0.5), function(k) ppois(k, lam)), qpois(0.5, lam))
})

test_that("count_q_input() transforms tails and rejects bad input", {
  expect_equal(RTMBdist:::count_q_input(log(0.2), FALSE, TRUE, "qx"), 0.8)
  expect_error(RTMBdist:::count_q_input(1.5, TRUE, FALSE, "qx"), "p must be in")
  expect_error(MakeTape(function(x) RTMBdist:::count_q_input(x, TRUE, FALSE, "qx"), 0.5),
               "not available for AD values")
})

test_that("closed forms equal the search", {
  u <- c(1e-300, 0.1, 0.5, 0.95, 1 - 1e-12)
  qbase <- function(p) stats::qpois(p, 3)
  F0 <- dpois(0, 3)
  expect_equal(RTMBdist:::zt_quantile(u, F0, qbase),
               RTMBdist:::count_quantile(u, function(k) pztpois(k, 3), lower_end = 1))
  expect_equal(RTMBdist:::zi_quantile(u, 0.3, F0, qbase),
               RTMBdist:::count_quantile(u, function(k) pzipois(k, 3, 0.3)))
  expect_equal(RTMBdist:::hurdle_quantile(u, 0.3, F0, qbase),
               RTMBdist:::count_quantile(u, function(k) phpois(k, 3, 0.3)))
  expect_no_warning(z1 <- RTMBdist:::zi_quantile(u, 1, F0, qbase))
  expect_no_warning(z2 <- RTMBdist:::hurdle_quantile(u, 1, F0, qbase))
  expect_equal(c(z1, z2), rep(0, 10))
})

test_that("search families have quantile functions", {
  check_count_q(qbetabinom, pbetabinom, list(size = 10, shape1 = 2, shape2 = 5), 0)
  check_count_q(qbetabinom, pbetabinom, list(size = 30, shape1 = 0.5, shape2 = 0.5), 0)
  check_count_q(qbnbinom, pbnbinom, list(size = 3, shape1 = 4, shape2 = 2), 0)
  # sigma = 0.2: for sigma = 0.5 the summed cdf stalls before 1 - 1e-12, which the search refuses
  check_count_q(qbnbinom2, pbnbinom2, list(mu = 4, sigma = 0.2, nu = 1), 0)
  check_count_q(qpig, ppig, list(mu = 3, sigma = 2), 0)
  check_count_q(qpig, ppig, list(mu = 4, sigma = 0.5), 0)
  check_count_q(qsichel, psichel, list(mu = 3, sigma = 1, nu = -0.5), 0)
  check_count_q(qsichel, psichel, list(mu = 5, sigma = 0.5, nu = 1), 0)
  check_count_q(qskellam, pskellam, list(mu1 = 1, mu2 = 6), -Inf)
  check_count_q(qskellam, pskellam, list(mu1 = 4, mu2 = 4), -Inf)
  check_count_q(qwaring, pwaring, list(mu = 5, sigma = 0.5), 0)
  check_count_q(qwaring, pwaring, list(mu = 2, sigma = 0.25), 0)
  check_count_q(qyules, pyules, list(shape = 2), 1)
  check_count_q(qyules, pyules, list(shape = 4), 1)
  expect_equal(qbetabinom(1, 10, 2, 5), 10)
  expect_equal(qpig(1, 3, 1), Inf)
})

test_that("summed-cdf families terminate near p = 1", {
  time <- system.time({
    k <- c(qpig(1 - 1e-12, 3, 1), qsichel(1 - 1e-12, 3, 1, -0.5), qbnbinom2(1 - 1e-12, 4, 0.2, 1))
  })[["elapsed"]]
  expect_true(all(is.finite(k)))
  expect_lt(time, 15)
})

test_that("count quantile functions refuse AD values", {
  expect_error(MakeTape(function(x) qpig(x, 3, 1), 0.5), "qpig\\(\\) is not available for AD values")
})

test_that("zero-truncated families have quantile functions", {
  check_count_q(qztpois, pztpois, list(lambda = 3), 1)
  check_count_q(qztpois, pztpois, list(lambda = 0.05), 1)
  check_count_q(qztbinom, pztbinom, list(size = 10, prob = 0.3), 1)
  check_count_q(qztgeom, pztgeom, list(prob = 0.2), 1)
  check_count_q(qztnbinom, pztnbinom, list(size = 2, prob = 0.3), 1)
  check_count_q(qztnbinom2, pztnbinom2, list(mu = 4, size = 0.5), 1)
  check_count_q(qztbetabinom, pztbetabinom, list(size = 10, shape1 = 2, shape2 = 5), 1)
})

test_that("zero-truncated quantiles are 1 at tiny p", {
  expect_equal(qztpois(1e-300, 3), 1)
  expect_equal(qztnbinom2(1e-300, 4, 0.5), 1)
})

test_that("zero-inflated families have quantile functions", {
  check_count_q(qzipois, pzipois, list(lambda = 3, zeroprob = 0.3), 0)
  check_count_q(qzipois, pzipois, list(lambda = 0.5, zeroprob = 0.05), 0)
  check_count_q(qzibinom, pzibinom, list(size = 10, prob = 0.3, zeroprob = 0.3), 0)
  check_count_q(qzigeom, pzigeom, list(prob = 0.2, zeroprob = 0.3), 0)
  check_count_q(qzinbinom, pzinbinom, list(size = 2, prob = 0.3, zeroprob = 0.3), 0)
  check_count_q(qzinbinom2, pzinbinom2, list(mu = 4, size = 0.5, zeroprob = 0.3), 0)
  check_count_q(qzibetabinom, pzibetabinom, list(size = 10, shape1 = 2, shape2 = 5, zeroprob = 0.3), 0)
})

test_that("zero-inflated quantiles at zeroprob 0 and 1", {
  u <- c(0.01, 0.3, 0.7, 0.999)
  expect_equal(qzipois(u, 3, 0), qpois(u, 3))
  expect_no_warning(z <- c(qzipois(u, 3, 1), qzinbinom2(u, 4, 0.5, 1)))
  expect_equal(z, rep(0, 8))
})

test_that("hurdle families have quantile functions", {
  # zeroprob = 0.25 rather than 0.3: p = 0.3 in the checker would sit exactly on the jump at zero,
  # where 1 - (1 - 0.3) rounds above 0.3
  check_count_q(qhpois, phpois, list(lambda = 3, zeroprob = 0.25), 0)
  check_count_q(qhpois, phpois, list(lambda = 0.5, zeroprob = 0.8), 0)
  check_count_q(qhbinom, phbinom, list(size = 10, prob = 0.3, zeroprob = 0.25), 0)
  check_count_q(qhgeom, phgeom, list(prob = 0.2, zeroprob = 0.25), 0)
  check_count_q(qhnbinom, phnbinom, list(size = 2, prob = 0.3, zeroprob = 0.25), 0)
  check_count_q(qhnbinom2, phnbinom2, list(mu = 4, size = 0.5, zeroprob = 0.25), 0)
  check_count_q(qhbetabinom, phbetabinom, list(size = 10, shape1 = 2, shape2 = 5, zeroprob = 0.25), 0)
})

test_that("hurdle quantiles at zeroprob 0 and 1", {
  u <- c(0.01, 0.3, 0.7, 0.999)
  expect_equal(qhpois(u, 3, 0), qztpois(u, 3))
  expect_no_warning(z <- c(qhpois(u, 3, 1), qhnbinom2(u, 4, 0.5, 1)))
  expect_equal(z, rep(0, 8))
})

test_that("closed forms round-trip with their family's distribution function", {
  k <- 0:20
  expect_equal(qhpois(phpois(k, 7, 0.6), 7, 0.6), k)
  expect_equal(qzipois(pzipois(k, 7, 0.6), 7, 0.6), k)
  expect_equal(qztpois(pztpois(1:20, 7), 7), 1:20)
  expect_equal(qhbetabinom(phbetabinom(0:9, 9, 1.5, 2.5, 0.2), 9, 1.5, 2.5, 0.2), 0:9)
  expect_equal(qztgeom(pztgeom(1:20, 0.3), 0.3), 1:20)
  expect_equal(qhgeom(phgeom(k, 0.3, 0.4), 0.3, 0.4), k)
  # random rates and zero probabilities
  set.seed(1)
  for (i in 1:30) {
    lam <- runif(1, 0.1, 20); pi0 <- runif(1)
    # only atoms whose cdf is below 1: where it rounds to 1, p = 1 gives Inf by convention
    kh <- k[phpois(k, lam, pi0) < 1]; kz <- k[pzipois(k, lam, pi0) < 1]
    expect_equal(qhpois(phpois(kh, lam, pi0), lam, pi0), kh)
    expect_equal(qzipois(pzipois(kz, lam, pi0), lam, pi0), kz)
  }
})

test_that("zero-inflated and hurdle quantiles check their parameters", {
  expect_error(qzipois(0.5, 3, 1.5), "zeroprob")
  expect_error(qhpois(0.5, 3, -0.2), "zeroprob")
  expect_error(qztpois(0.5, -1), "lambda")
})

test_that("the search does not return a quantile where its cdf has only stalled", {
  # the summed cdf of bnbinom2 stops growing before 1 - 1e-12 for these parameters
  expect_error(qbnbinom2(1 - 1e-12, 4, 2, 1), "accuracy")
})

test_that("qyules() starts at one", {
  expect_equal(qyules(0, 2), 1)
})

test_that("summed-cdf and Skellam quantiles are fast for many values", {
  set.seed(3)
  n <- 1e4
  u <- runif(n)
  # parameters per element: the search cannot share one evaluation of the cdf
  expect_lt(system.time(qpig(u, runif(n, 1, 10), 1))[["elapsed"]], 3)
  expect_lt(system.time(qskellam(u, 1, 6))[["elapsed"]], 2)
})
