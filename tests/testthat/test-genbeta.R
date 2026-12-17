# Tests for the generalised beta distribution of the first kind

test_that("genbeta passes standard distribution checks", {
  xs <- c(0.05, 0.3, 0.6, 0.95)
  check_continuous_dist(dgenbeta, pgenbeta, qgenbeta, xs = xs, lower = 0, upper = 1,
                        mu = 0.4, sigma = 0.3, nu = 2, tau = 1.5)
  check_continuous_dist(dgenbeta, pgenbeta, qgenbeta, xs = xs, lower = 0, upper = 1,
                        mu = 0.7, sigma = 0.4, nu = 0.3, tau = 0.8)
})

test_that("genbeta matches gamlss.dist", {
  # reference values from gamlss.dist::dGB1 / pGB1 / qGB1, baked in: gamlss.dist is
  # scheduled for archival
  x <- c(0.02, 0.3, 0.5, 0.8, 0.99)
  mu <- c(0.5, 0.2, 0.7, 0.4, 0.9)
  sigma <- c(0.4, 0.6, 0.2, 0.3, 0.5)
  nu <- c(1, 0.5, 3, 2, 0.4)
  tau <- c(0.7, 2, 1, 1.5, 4)
  logd <- c(-0.932931146682539, 0.219664040092466, -9.43730845337033, 0.882291786735713, 2.51094330167961)
  cdf <- c(0.00441584803285846, 0.606529662103252, 1.78301950197594e-06, 0.846193985417447, 0.584264992451346)
  quant <- c(0.0471902202924052, 0.10488737887729, 0.877921053174349, 0.781952522191735, 0.999999960313007) # at p = x
  expect_equal(dgenbeta(x, mu, sigma, nu, tau, log = TRUE), logd, tolerance = 1e-12)
  expect_equal(pgenbeta(x, mu, sigma, nu, tau), cdf, tolerance = 1e-12)
  expect_equal(qgenbeta(x, mu, sigma, nu, tau), quant, tolerance = 1e-10)
})

test_that("genbeta contains the beta and Kumaraswamy distributions", {
  x <- c(0.1, 0.5, 0.9)
  # beta2 has the precision phi = 1 / sigma^2 - 1
  expect_equal(dgenbeta(x, 0.3, 0.5), dbeta2(x, 0.3, 3))
  expect_equal(pgenbeta(x, 0.3, 0.5), pbeta2(x, 0.3, 3))
  # shape1 = 1 and nu = 1: mu = 1 / phi, and shape2 = phi - 1
  expect_equal(dgenbeta(x, 1 / 3, 0.5, 1, 2.5), dkumar(x, 2.5, 2))
  expect_equal(pgenbeta(x, 1 / 3, 0.5, 1, 2.5), pkumar(x, 2.5, 2))
})

test_that("genbeta handles the boundaries and is zero outside", {
  expect_equal(dgenbeta(c(-1, 0, 1, 2), 0.4, 0.3, 2, 1.5), rep(0, 4))
  expect_equal(pgenbeta(c(-1, 0, 1, 2), 0.4, 0.3, 2, 1.5), c(0, 0, 1, 1))
  expect_equal(pgenbeta(c(0, 1), 0.4, 0.3, 2, 1.5, lower.tail = FALSE), c(1, 0))
  expect_equal(qgenbeta(c(0, 1), 0.4, 0.3, 2, 1.5), c(0, 1))
})

test_that("both tails are accurate far out", {
  # closed forms of the Kumaraswamy distribution
  expect_equal(pgenbeta(1e-8, 1 / 3, 0.5, 1, 2.5), -expm1(2 * log1p(-1e-20)))
  expect_equal(pgenbeta(1 - 1e-9, 1 / 3, 0.5, 1, 2.5, lower.tail = FALSE),
               (-expm1(2.5 * log(1 - 1e-9)))^2)
})

test_that("genbeta AD derivatives are correct", {
  check_ad_gradient(dgenbeta, rgenbeta, mu = 0.4, sigma = 0.3, nu = 2, tau = 1.5)
  xs <- c(0.05, 0.3, 0.6, 0.95)
  check_ad_cdf(dgenbeta, NULL, xs, mu = 0.4, sigma = 0.3, nu = 2, tau = 1.5,
               .args = list(log = TRUE))
  check_ad_cdf_hessian(dgenbeta, xs, mu = 0.4, sigma = 0.3, nu = 2, tau = 1.5)
  check_ad_cdf(pgenbeta, dgenbeta, xs, mu = 0.4, sigma = 0.3, nu = 2, tau = 1.5)
  check_ad_cdf(pgenbeta, dgenbeta, xs, mu = 0.4, sigma = 0.3, nu = 2, tau = 1.5,
               .args = list(lower.tail = FALSE))
  check_ad_cdf_hessian(pgenbeta, xs, mu = 0.4, sigma = 0.3, nu = 2, tau = 1.5)
  # qgenbeta is differentiable as well
  check_ad_cdf(qgenbeta, NULL, c(0.1, 0.5, 0.9), mu = 0.4, sigma = 0.3, nu = 2, tau = 1.5,
               .dq = FALSE)
})

test_that("genbeta supports OSA residuals", {
  set.seed(1)
  check_osa_cdf(dgenbeta, pgenbeta, rgenbeta(20, 0.4, 0.3, 2, 1.5),
                mu = 0.4, sigma = 0.3, nu = 2, tau = 1.5)
})

test_that("rgenbeta draws from the genbeta", {
  set.seed(1)
  x <- rgenbeta(20000, 0.4, 0.3, 2, 1.5)
  expect_gt(ks.test(x, pgenbeta, 0.4, 0.3, 2, 1.5)$p.value, 0.01)
  expect_length(rgenbeta(4, mu = 1:4 / 5, 0.3), 4)
})

test_that("genbeta recycles and rejects invalid parameters", {
  expect_equal(dgenbeta(0.2, 0.4, 0.3, c(1, 2)),
               c(dgenbeta(0.2, 0.4, 0.3, 1), dgenbeta(0.2, 0.4, 0.3, 2)))
  expect_error(dgenbeta(0.2, 1, 0.3), "mu")
  expect_error(pgenbeta(0.2, 0.4, 1), "sigma")
  expect_error(qgenbeta(0.2, 0.4, 0.3, 0), "nu")
  expect_error(rgenbeta(1, 0.4, 0.3, 1, -1), "tau")
})
