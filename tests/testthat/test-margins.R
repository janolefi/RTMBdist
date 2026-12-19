# Margins for dcopula(), its old explicit form dcopula_custom(), and simulation

# two continuous margins at three observations
x <- c(-1, 0.3, 2); y <- c(0.5, -0.2, 1)
d1 <- dnorm(x, log = TRUE); d2 <- dnorm(y, log = TRUE)
p1 <- pnorm(x); p2 <- pnorm(y)

test_that("dcopula_custom() is the old dcopula()", {
  expect_equal(dcopula_custom(d1, d2, p1, p2, cclayton(2), log = TRUE),
               d1 + d2 + cclayton(2)$logc(p1, p2))
})

test_that("old-style dcopula() calls pass on and warn once", {
  state <- RTMBdist:::.rtmbdist_state # an environment, so the change reaches the package
  state$dcopula_warned <- FALSE
  expect_warning(a <- dcopula(d1, d2, p1, p2, cclayton(2), log = TRUE), "deprecated")
  expect_equal(a, dcopula_custom(d1, d2, p1, p2, cclayton(2), log = TRUE))
  expect_no_warning(dcopula(d1, d2, p1, p2, cclayton(2), log = TRUE))
})

test_that("old-style calls with named arguments pass on", {
  a <- suppressWarnings(dcopula(d1 = d1, d2 = d2, p1 = p1, p2 = p2, copula = cclayton(2),
                                log = TRUE, discrete = c(FALSE, FALSE)))
  expect_equal(a, dcopula_custom(d1, d2, p1, p2, cclayton(2), log = TRUE))
})

test_that("marg() finds the family's functions", {
  m <- marg("pois", lambda = 4)
  expect_s3_class(m, "margin")
  expect_true(m$discrete)
  expect_false(marg("norm", mean = 1)$discrete)
  expect_true(marg("norm", mean = 1, discrete = TRUE)$discrete)
  expect_equal(RTMBdist:::marg_d(m, 0:3, log = TRUE), dpois(0:3, 4, log = TRUE))
  expect_equal(RTMBdist:::marg_p(m, 0:3), ppois(0:3, 4))
  expect_true(is.function(m$q))
  expect_null(marg("vm", mu = 0, kappa = 1)$q)
})

test_that("marg() takes positional parameters", {
  expect_equal(RTMBdist:::marg_d(marg("norm", 2, 0.5), 1, TRUE), dnorm(1, 2, 0.5, log = TRUE))
})

test_that("marg() catches unknown families and misspelt arguments", {
  expect_error(marg("poiss", lambda = 1), "dpoiss")
  expect_error(marg("pois", lamda = 1), "lamda")
})

test_that("marg() finds a user's own family", {
  make <- function() {
    dmyexp <- function(x, rate, log = FALSE) dexp(x, rate, log = log)
    pmyexp <- function(q, rate) pexp(q, rate)
    marg("myexp", rate = 2)
  }
  m <- make()
  expect_null(m$q)
  expect_equal(RTMBdist:::marg_p(m, 1), pexp(1, 2))
})

test_that("marg() prints its family and parameters", {
  expect_output(print(marg("pois", lambda = 4)), "pois margin \\(discrete\\), lambda = 4")
  expect_output(print(marg("norm", 2, 0.5)), "norm margin \\(continuous\\), 2, 0.5")
})

test_that("dcopula() with margins equals dcopula_custom() for all margin types", {
  yc <- c(-1, 0.3, 2); yd <- c(0, 2, 7)
  mc <- marg("norm", mean = 0.5, sd = 1.2); md <- marg("pois", lambda = 3)
  dc <- function(log) dnorm(yc, 0.5, 1.2, log = log); pc <- pnorm(yc, 0.5, 1.2)
  dd <- function(log) dpois(yd, 3, log = log); pd <- ppois(yd, 3)
  cop <- cgaussian(0.5)
  expect_equal(dcopula(yc, yc[3:1], mc, mc, cop, log = TRUE),
               dcopula_custom(dc(TRUE), dc(TRUE)[3:1], pc, pc[3:1], cop, log = TRUE))
  expect_equal(dcopula(yc, yd, mc, md, cclayton(2), log = TRUE),
               dcopula_custom(dc(TRUE), dd(TRUE), pc, pd, cclayton(2), log = TRUE, discrete = c(FALSE, TRUE)))
  expect_equal(dcopula(yd, yc, md, mc, cop, log = TRUE),
               dcopula_custom(dd(TRUE), dc(TRUE), pd, pc, cop, log = TRUE, discrete = c(TRUE, FALSE)))
  expect_equal(dcopula(yd, yd[3:1], md, md, cop, log = TRUE),
               dcopula_custom(dd(TRUE), dd(TRUE)[3:1], pd, pd[3:1], cop, log = TRUE, discrete = TRUE))
  expect_equal(dcopula(yc, yd, mc, md, cop),
               dcopula_custom(dc(FALSE), dd(FALSE), pc, pd, cop, discrete = c(FALSE, TRUE)))
})

test_that("dcopula() with margins has the same gradient", {
  dat <- list(y1 = c(-1, 0.3, 2, 1.1), y2 = c(0, 2, 7, 3))
  nll_marg <- function(p) {
    getAll(p, dat)
    -sum(dcopula(y1, y2, marg("norm", mean = mu), marg("pois", lambda = exp(ll)),
                 cgaussian(tanh(a)), log = TRUE))
  }
  nll_custom <- function(p) {
    getAll(p, dat)
    lam <- exp(ll)
    -sum(dcopula_custom(dnorm(y1, mu, log = TRUE), dpois(y2, lam, log = TRUE),
                        pnorm(y1, mu), ppois(y2, lam), cgaussian(tanh(a)),
                        log = TRUE, discrete = c(FALSE, TRUE)))
  }
  par <- list(mu = 0.3, ll = log(2.5), a = 0.4)
  obj1 <- MakeADFun(nll_marg, par, silent = TRUE)
  obj2 <- MakeADFun(nll_custom, par, silent = TRUE)
  expect_equal(obj1$fn(), obj2$fn(), tolerance = 1e-12)
  expect_equal(obj1$gr(), obj2$gr(), tolerance = 1e-12)
})

test_that("dcopula() stops for one-step-ahead residuals", {
  y <- structure(1, class = "osa")
  expect_error(dcopula(y, 1, marg("norm"), marg("norm"), cgaussian(0.5), log = TRUE),
               "One-step-ahead")
})

test_that("h_inverse() inverts h1 and h2", {
  a <- c(0.05, 0.5, 0.93); w <- c(0.2, 0.6, 0.99)
  cops <- list(cgaussian(0.7), cclayton(3, rotation = 90), cgumbel(2), cstudent(0.5, 4))
  for (cop in cops) {
    v <- RTMBdist:::h_inverse(cop$h1, a, w)
    expect_equal(cop$h1(a, v), w, tolerance = 1e-10)
    u <- RTMBdist:::h_inverse(function(a, b) cop$h2(b, a), a, w)
    expect_equal(cop$h2(u, a), w, tolerance = 1e-10)
  }
})

test_that("marg_q() searches discrete quantiles when q is missing", {
  u <- c(0.01, 0.5, 0.999)
  m <- marg("pois", lambda = 7); m$q <- NULL
  expect_equal(RTMBdist:::marg_q(m, u), qpois(u, 7))
  m <- marg("nbinom", size = 2, mu = 30); m$q <- NULL
  expect_equal(RTMBdist:::marg_q(m, u), qnbinom(u, size = 2, mu = 30))
  # Skellam has no quantile function and negative support
  m <- marg("skellam", mu1 = 1, mu2 = 6)
  u <- c(0.02, 0.5, 1 - 1e-15)
  k <- RTMBdist:::marg_q(m, u)
  expect_true(all(pskellam(k, 1, 6) >= u))
  expect_true(all(pskellam(k - 1, 1, 6) < u))
})

test_that("marg_q() stops for a continuous margin without q", {
  expect_error(RTMBdist:::marg_q(marg("vm", mu = 0, kappa = 1), 0.5), "qvm")
})

# An RTMB model of two observations joined by a copula, for simulation tests.
# obs says which observations are marked with OBS() and so simulated.
sim_model <- function(dat, m1, m2, cop, obs = c(TRUE, TRUE)) {
  nll <- function(p) {
    getAll(p, dat)
    if (obs[1]) y1 <- OBS(y1)
    if (obs[2]) y2 <- OBS(y2)
    -sum(dcopula(y1, y2, m1(p), m2(p), cop(p), log = TRUE)) + dummy * dummy # a parameter for MakeADFun()
  }
  MakeADFun(nll, list(dummy = 0), silent = TRUE)
}
n <- 5000
expect_close <- function(a, b, tol) expect_lt(abs(a - b), tol) # absolute tolerance
tau_gauss <- 2 / pi * asin(0.6) # Kendall's tau of the Gaussian copula with rho = 0.6

test_that("obj$simulate() draws both margins jointly", {
  set.seed(1)
  dat <- list(y1 = rnorm(n), y2 = rexp(n))
  obj <- sim_model(dat, function(p) marg("norm", mean = 2), function(p) marg("exp", rate = 0.5),
                   function(p) cgaussian(0.6))
  s <- obj$simulate()
  expect_close(mean(s$y1), 2, 0.1)
  expect_close(mean(s$y2), 2, 0.15)
  expect_close(cor(s$y1, s$y2, method = "kendall"), tau_gauss, 0.03)
})

test_that("obj$simulate() works with a discrete margin", {
  set.seed(2)
  dat <- list(y1 = rnorm(n), y2 = rpois(n, 4))
  obj <- sim_model(dat, function(p) marg("norm", mean = 2), function(p) marg("pois", lambda = 4),
                   function(p) cgaussian(0.6))
  s <- obj$simulate()
  expect_true(all(s$y2 >= 0 & s$y2 == round(s$y2)))
  expect_close(mean(s$y2), 4, 0.15)
  expect_gt(cor(s$y1, s$y2, method = "spearman"), 0.4)
})

test_that("simulation follows the rotation", {
  set.seed(3)
  dat <- list(y1 = rnorm(n), y2 = rnorm(n))
  obj <- sim_model(dat, function(p) marg("norm"), function(p) marg("norm"),
                   function(p) cclayton(3, rotation = 90))
  s <- obj$simulate()
  expect_close(cor(s$y1, s$y2, method = "kendall"), -3 / (3 + 2), 0.03)
})

test_that("one margin can be simulated given the other", {
  set.seed(4)
  z <- rnorm(n)
  dat <- list(y1 = z, y2 = rnorm(n))
  norm <- function(p) marg("norm"); cop <- function(p) cgaussian(0.6)
  # y1 observed, y2 simulated
  s <- sim_model(dat, norm, norm, cop, obs = c(FALSE, TRUE))$simulate()
  expect_null(s$y1) # observed, so not simulated
  expect_close(cor(dat$y1, s$y2, method = "kendall"), tau_gauss, 0.03)
  # y2 observed, y1 simulated
  dat <- list(y1 = rnorm(n), y2 = z)
  s <- sim_model(dat, norm, norm, cop, obs = c(TRUE, FALSE))$simulate()
  expect_null(s$y2)
  expect_close(cor(s$y1, dat$y2, method = "kendall"), tau_gauss, 0.03)
  # a Poisson count observed, y2 simulated
  dat <- list(y1 = qpois(pnorm(z), 4), y2 = rnorm(n))
  s <- sim_model(dat, function(p) marg("pois", lambda = 4), norm, cop, obs = c(FALSE, TRUE))$simulate()
  expect_gt(cor(dat$y1, s$y2, method = "kendall"), 0.3)
})

test_that("simulation recycles parameters of length n", {
  set.seed(5)
  mu <- rep(c(0, 10), each = n / 2)
  dat <- list(y1 = rnorm(n), y2 = rpois(n, mu + 1))
  obj <- sim_model(dat, function(p) marg("norm", mean = mu), function(p) marg("pois", lambda = mu + 1),
                   function(p) cgaussian(0.6))
  s <- obj$simulate()
  expect_close(mean(s$y1[1:(n / 2)]), 0, 0.1)
  expect_close(mean(s$y1[-(1:(n / 2))]), 10, 0.1)
  expect_close(mean(s$y2[-(1:(n / 2))]), 11, 0.3)
})

test_that("simulation stops without h-functions or with log = FALSE", {
  dat <- list(y1 = rnorm(10), y2 = rnorm(10))
  norm <- function(p) marg("norm")
  obj <- sim_model(dat, norm, norm, function(p) function(u, v) 0 * u)
  expect_error(obj$simulate(), "h-function")
  y <- RTMB:::simref(3)
  expect_error(dcopula(y, y, marg("norm"), marg("norm"), cgaussian(0.5), log = FALSE),
               "'simref' is for \\*log\\* density evaluation only")
})

test_that("old-style calls mixing named and positional arguments pass on", {
  expected <- dcopula_custom(d1, d2, p1, p2, cclayton(2), log = TRUE)
  expect_equal(suppressWarnings(dcopula(d1, d2, p1 = p1, p2 = p2, copula = cclayton(2), log = TRUE)), expected)
  expect_equal(suppressWarnings(dcopula(d1 = d1, d2 = d2, p1, p2, copula = cclayton(2), log = TRUE)), expected)
  expect_equal(suppressWarnings(dcopula(d1 = d1, d2 = d2, p1 = p1, p2 = p2, cclayton(2), log = TRUE)), expected)
})

test_that("dcopula() with margins stops on unused arguments", {
  expect_error(dcopula(x, y, marg("norm"), marg("norm"), cclayton(2), log = TRUE, discrete = TRUE),
               "discrete")
  expect_error(dcopula(x, y, marg("norm"), marg("norm"), cclayton(2), lg = TRUE), "lg")
})

test_that("geom.ad is a discrete margin", {
  expect_true(marg("geom.ad", prob = 0.3)$discrete)
})

test_that("marg_q() terminates where a summed distribution function stays below u", {
  eps <- .Machine$double.eps
  m <- marg("pig", mu = 3, sigma = 1)
  k <- RTMBdist:::marg_q(m, c(0.5, 1 - 1e-12, 1 - eps))
  expect_true(all(is.finite(k)))
  expect_true(all(k < 1e7))
  expect_equal(k[1], RTMBdist:::marg_q(m, 0.5))
})
