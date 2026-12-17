# Tests for the ordered beta distribution
# Point masses at 0 and 1; continuous part on (0, 1)

test_that("ordbeta passes inflated distribution checks", {
  xs <- c(0.1, 0.3, 0.5, 0.7, 0.9)
  check_inflated_dist(dordbeta, pordbeta, xs, point_masses = c(0, 1),
                      mu = 0.4, phi = 5, cut0 = -2, cut1 = 1.5)
  check_inflated_dist(dordbeta, pordbeta, xs, point_masses = c(0, 1),
                      mu = 0.7, phi = 8, cut0 = -0.5, cut1 = 0.5)
})

test_that("ordbeta matches the ordered logit formulation", {
  mu <- c(0.2, 0.5, 0.9); phi <- 4; cut0 <- -1; cut1 <- 2
  eta <- qlogis(mu)
  expect_equal(dordbeta(0, mu, phi, cut0, cut1), 1 - plogis(eta - cut0))
  expect_equal(dordbeta(1, mu, phi, cut0, cut1), plogis(eta - cut1))
  expect_equal(dordbeta(0.3, mu, phi, cut0, cut1),
               (plogis(eta - cut0) - plogis(eta - cut1)) * dbeta(0.3, mu * phi, (1 - mu) * phi))
})

test_that("rordbeta draws zeros and ones with the right probabilities", {
  set.seed(1)
  x <- rordbeta(1e5, mu = 0.6, phi = 5, cut0 = -0.5, cut1 = 1)
  expect_equal(mean(x == 0), dordbeta(0, 0.6, 5, -0.5, 1), tolerance = 0.02)
  expect_equal(mean(x == 1), dordbeta(1, 0.6, 5, -0.5, 1), tolerance = 0.02)
  expect_equal(mean(x <= 0.5), pordbeta(0.5, 0.6, 5, -0.5, 1), tolerance = 0.02)
})

test_that("ordbeta requires ordered cutpoints", {
  expect_error(dordbeta(0.5, 0.5, 2, cut0 = 1, cut1 = -1), "cut0")
})

test_that("ordbeta AD gradient, CDF and OSA residuals are correct", {
  check_ad_gradient(dordbeta, rordbeta, mu = 0.4, phi = 5, cut0 = -1, cut1 = 1)
  q <- c(0.1, 0.4, 0.8)
  check_ad_cdf(pordbeta, dordbeta, q, mu = 0.4, phi = 5.3, cut0 = -1, cut1 = 1)
  check_osa_cdf(dordbeta, pordbeta, q, mu = 0.4, phi = 5.3, cut0 = -1, cut1 = 1)
})
