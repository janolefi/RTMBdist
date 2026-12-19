# Tests for the bivariate copula densities
# The densities are checked against mixed finite differences of the copula
# CDFs, d^2 C / du dv, and for uniform margins.

fd_density <- function(C, u, v, h = 1e-4) {
  (C(u + h, v + h) - C(u + h, v - h) - C(u - h, v + h) + C(u - h, v - h)) / (4 * h^2)
}

margins <- function(logc, at = c(0.05, 0.3, 0.5, 0.77, 0.95)) {
  c(sapply(at, function(v)
      integrate(function(u) exp(logc(u, rep(v, length(u)))), 0, 1, rel.tol = 1e-10)$value),
    sapply(at, function(u)
      integrate(function(v) exp(logc(rep(u, length(v)), v)), 0, 1, rel.tol = 1e-10)$value))
}

u <- c(0.1, 0.3, 0.5, 0.62, 0.9); v <- c(0.2, 0.8, 0.5, 0.35, 0.95)

test_that("cgumbel is the density of Cgumbel", {
  for (theta in c(1.2, 2, 5)) {
    expect_equal(exp(cgumbel(theta)$logc(u, v)), fd_density(cgumbel(theta)$C, u, v), tolerance = 1e-5)
    expect_equal(margins(cgumbel(theta)$logc), rep(1, 10), tolerance = 1e-6)
  }
  # theta = 1 is independence
  expect_equal(cgumbel(1)$logc(u, v), rep(0, 5))
})

test_that("cfrank is the density of Cfrank, for either sign of theta", {
  for (theta in c(-6, -1, 0.5, 3, 10)) {
    expect_equal(exp(cfrank(theta)$logc(u, v)), fd_density(cfrank(theta)$C, u, v), tolerance = 1e-5)
    expect_equal(margins(cfrank(theta)$logc), rep(1, 10), tolerance = 1e-6)
  }
})

test_that("cfrank stays accurate for strong dependence", {
  # closed form at u = v, where the density is theta (1 - e^-theta) e^(-2 theta u) / den^2
  theta <- 30; w <- c(0.2, 0.5, 0.9)
  den <- 2 * exp(-theta * w) - exp(-2 * theta * w) - exp(-theta)
  expect_equal(cfrank(theta)$logc(w, w),
               log(theta * (1 - exp(-theta))) - 2 * theta * w - 2 * log(den), tolerance = 1e-12)
})

test_that("cgaussian and cclayton are the densities of their CDFs and have uniform margins", {
  expect_equal(exp(cclayton(2)$logc(u, v)), fd_density(cclayton(2)$C, u, v), tolerance = 1e-5)
  expect_equal(margins(cclayton(2)$logc), rep(1, 10), tolerance = 1e-6)
  expect_equal(margins(cgaussian(0.6)$logc), rep(1, 10), tolerance = 1e-6)
  expect_equal(margins(cgaussian(-0.4)$logc), rep(1, 10), tolerance = 1e-6)
})

test_that("copula densities have AD gradients without NaN", {
  # log densities, distribution functions and h-functions of all families
  pieces <- function(cop) sum(cop$logc(u, v)) + sum(cop$h1(u, v)) + sum(cop$h2(u, v)) +
    if (is.null(cop$C)) 0 else sum(cop$C(u, v))
  F <- RTMB::MakeTape(function(p) pieces(cgumbel(p[1])) + pieces(cfrank(p[2])) +
                        pieces(cclayton(p[3])) + pieces(cgaussian(p[4])),
                      c(2, -3, 1.5, 0.3))
  expect_false(any(is.nan(F$jacobian(c(2, -3, 1.5, 0.3)))))
})

test_that("cclayton pieces agree with each other for every rotation", {
  for (theta in c(0.5, 2, 8)) for (r in c(0, 90, 180, 270)) {
    cop <- cclayton(theta, rotation = r)
    check_pieces(cop, u, v)
    expect_equal(margins(cop$logc), rep(1, 10), tolerance = 1e-6)
  }
  # the 90-degree rotation is v - C(1 - u, v)
  expect_equal(cclayton(2, 90)$C(u, v), v - cclayton(2)$C(1 - u, v))
  expect_lt(cclayton(2, 90)$C(0.5, 0.5), 0.25) # negative dependence
})

test_that("cclayton is accurate for strong and weak dependence", {
  eps <- .Machine$double.eps
  expect_equal(cclayton(30)$C(eps, 0.5), eps, tolerance = 1e-10)
  expect_true(all(is.finite(cclayton(30)$logc(c(eps, eps), c(0.5, eps)))))
  expect_equal(cclayton(1e-8)$C(u, v), u * v, tolerance = 1e-7)
  expect_equal(cclayton(1e-8)$h1(u, v), v, tolerance = 1e-7)
})

test_that("print shows family, parameters, rotation and supported margins", {
  expect_output(print(cclayton(2, rotation = 90)), "Clayton copula, theta = 2, rotated by 90 degrees")
  expect_output(print(cclayton(2)), "Margins: any combination of continuous and discrete")
})

test_that("rotation must be 0, 90, 180 or 270", {
  expect_error(cclayton(2, rotation = 45), "rotation must be")
})

test_that("dcopula accepts copula objects and bare log-density functions", {
  d1 <- dnorm(u, log = TRUE); d2 <- dexp(v, log = TRUE)
  expect_equal(dcopula_custom(d1, d2, u, v, cclayton(2), log = TRUE), d1 + d2 + cclayton(2)$logc(u, v))
  expect_equal(dcopula_custom(d1, d2, u, v, function(a, b) cclayton(2)$logc(a, b), log = TRUE),
               dcopula_custom(d1, d2, u, v, cclayton(2), log = TRUE))
})

test_that("Gumbel, Frank and Gaussian pieces agree with each other", {
  for (r in c(0, 90, 180, 270)) {
    for (theta in c(1.2, 2, 5)) check_pieces(cgumbel(theta, r), u, v)
    for (theta in c(-6, 0.5, 10)) check_pieces(cfrank(theta, r), u, v)
  }
  for (rho in c(-0.4, 0.6)) {
    cop <- cgaussian(rho)
    e <- 1e-5
    expect_equal(exp(cop$logc(u, v)), (cop$h1(u, v + e) - cop$h1(u, v - e)) / (2 * e), tolerance = 1e-6)
    expect_equal(cop$h2(u, v), cop$h1(v, u))
  }
  no_C <- new_bicopula("test", list(), logc = function(u, v) 0 * u, h1 = function(u, v) v, h2 = function(u, v) u)
  expect_output(print(no_C), "Margins: continuous, or one discrete")
})

test_that("cgumbel stays finite for strong dependence", {
  cop <- cgumbel(50)
  expect_true(all(is.finite(c(cop$logc(1e-10, 2e-10), cop$C(1e-10, 0.5), cop$h1(1e-10, 0.5)))))
})

test_that("dcopula sums and integrates to one in every case and returns both margins", {
  cop <- cfrank(4)
  # continuous x ~ N(0, 1), discrete y ~ Poisson(3)
  f <- function(x, y) dcopula_custom(dnorm(x), dpois(y, 3), pnorm(x), ppois(y, 3), cop, discrete = c(FALSE, TRUE))
  for (y in c(0, 2, 7))
    expect_equal(integrate(function(x) f(x, rep(y, length(x))), -Inf, Inf)$value, dpois(y, 3), tolerance = 1e-6)
  for (x in c(-1, 0.4)) expect_equal(sum(f(rep(x, 60), 0:59)), dnorm(x), tolerance = 1e-8)
  # both discrete
  g <- expand.grid(y1 = 0:60, y2 = 0:200) # the negative binomial has a long tail
  p <- dcopula_custom(dpois(g$y1, 6), dnbinom(g$y2, mu = 8, size = 1.5), ppois(g$y1, 6),
               pnbinom(g$y2, mu = 8, size = 1.5), cop, discrete = TRUE)
  expect_equal(sum(p), 1, tolerance = 1e-8)
  expect_equal(as.numeric(tapply(p, g$y1, sum))[1:20], dpois(0:19, 6), tolerance = 1e-8)
})

test_that("dcopula computes the mixed and discrete formulas", {
  cop <- cclayton(2); x <- c(-1, 0.3, 2); y <- c(0, 3, 9)
  d1 <- dnorm(x); p1 <- pnorm(x); d2 <- dpois(y, 3); p2 <- ppois(y, 3)
  expect_equal(dcopula_custom(d1, d2, p1, p2, cop, discrete = c(FALSE, TRUE)),
               d1 * (cop$h1(p1, p2) - cop$h1(p1, pmax(p2 - d2, .Machine$double.eps))))
  q1 <- ppois(y, 2); e1 <- dpois(y, 2)
  four <- cop$C(q1, p2) - cop$C(q1 - e1, p2) - cop$C(q1, p2 - d2) + cop$C(q1 - e1, p2 - d2)
  expect_equal(dcopula_custom(e1, d2, q1, p2, cop, discrete = TRUE)[2:3], four[2:3])
})

test_that("log = TRUE is the log of log = FALSE, and discrete is recycled", {
  x <- c(0.2, 1.5); y <- c(1, 4); cop <- cgumbel(1.7)
  for (disc in list(FALSE, c(FALSE, TRUE), c(TRUE, FALSE), TRUE)) {
    disc2 <- rep_len(disc, 2)
    # discrete margins are Poisson, continuous ones exponential and normal
    d1 <- if (disc2[1]) dpois(y, 2) else dexp(x); p1 <- if (disc2[1]) ppois(y, 2) else pexp(x)
    d2 <- if (disc2[2]) dpois(y, 3) else dnorm(x); p2 <- if (disc2[2]) ppois(y, 3) else pnorm(x)
    expect_equal(dcopula_custom(log(d1), log(d2), p1, p2, cop, discrete = disc, log = TRUE),
                 log(dcopula_custom(d1, d2, p1, p2, cop, discrete = disc)))
  }
  expect_equal(dcopula_custom(dpois(y, 2), dpois(y, 3), ppois(y, 2), ppois(y, 3), cop, discrete = TRUE),
               dcopula_custom(dpois(y, 2), dpois(y, 3), ppois(y, 2), ppois(y, 3), cop, discrete = c(TRUE, TRUE)))
})

test_that("with the discrete margin first, dcopula uses h2", {
  x <- c(-1, 0.3); y <- c(0, 5)
  a <- dcopula_custom(dnorm(x), dpois(y, 3), pnorm(x), ppois(y, 3), cclayton(2, 90), discrete = c(FALSE, TRUE))
  b <- dcopula_custom(dpois(y, 3), dnorm(x), ppois(y, 3), pnorm(x), cclayton(2, 270), discrete = c(TRUE, FALSE))
  expect_equal(a, b)
})

test_that("tail cells keep a gradient, so a fit from a far start reaches the optimum", {
  # data around 20, start at mean 1: every cell is far in the tail at the start
  set.seed(1); n <- 300; w <- runif(n); uu <- runif(n); th <- 5; a <- exp(-th * uu)
  vv <- -log(1 + w * (exp(-th) - 1) / (a - w * (a - 1))) / th # Frank copula by conditional inversion
  y1 <- qpois(uu, 20); y2 <- qpois(vv, 20)
  nll <- function(par) {
    m1 <- exp(par$l1); m2 <- exp(par$l2)
    -sum(dcopula_custom(dpois(y1, m1, log = TRUE), dpois(y2, m2, log = TRUE), ppois(y1, m1), ppois(y2, m2),
                 cfrank(par$th), discrete = TRUE, log = TRUE))
  }
  obj <- RTMB::MakeADFun(nll, list(l1 = 0, l2 = 0, th = 1), silent = TRUE)
  opt <- nlminb(obj$par, obj$fn, obj$gr)
  expect_equal(unname(exp(opt$par[1:2])), c(20.30, 20.07), tolerance = 1e-3)
  expect_equal(opt$objective, 1640.94, tolerance = 1e-5)
  # a count of 0 and a count far in the upper tail stay finite
  expect_true(all(is.finite(dcopula_custom(dnorm(c(0, 0), log = TRUE), dpois(c(0, 80), 2, log = TRUE), pnorm(c(0, 0)),
                                    ppois(c(0, 80), 2), cclayton(2), discrete = c(FALSE, TRUE), log = TRUE))))
})

test_that("missing pieces give clear errors", {
  no_C <- new_bicopula("test", list(), logc = function(u, v) 0 * u, h1 = function(u, v) v, h2 = function(u, v) u)
  expect_error(dcopula_custom(0.1, 0.2, 0.3, 0.4, no_C, discrete = TRUE), "distribution function")
  expect_error(dcopula_custom(0.1, 0.2, 0.3, 0.4, function(u, v) 0 * u, discrete = c(FALSE, TRUE)), "h-function")
})

test_that("ddcopula is deprecated and equals dcopula with discrete margins", {
  y <- c(0, 3, 6); dx <- dpois(y, 2); dy <- dpois(y, 4); px <- ppois(y, 2); py <- ppois(y, 4)
  expect_warning(ddcopula(dx, dy, px, py, cclayton(2), log = TRUE), "deprecated")
  expect_equal(suppressWarnings(ddcopula(dx, dy, px, py, Cclayton(2), log = TRUE)),
               dcopula_custom(log(dx), log(dy), px, py, cclayton(2), discrete = TRUE, log = TRUE))
})

test_that("multivariate copulas are objects that dmvcopula accepts", {
  R <- matrix(c(1, 0.5, 0.2, 0.5, 1, 0.3, 0.2, 0.3, 1), 3)
  x <- c(0.1, -0.4, 1.2, 0.3, 0.8, -1)
  D <- matrix(dnorm(x), 2); P <- matrix(pnorm(x), 2)
  expect_equal(dmvcopula(D, P, cmvgauss(R)), dmvcopula(D, P, cmvgauss(R)$logc))
  expect_equal(dmvcopula(D, P, cgmrf(solve(R))), dmvcopula(D, P, cmvgauss(R)))
  expect_output(print(cmvgauss(R)), "multivariate Gaussian copula, dimension 3")
})

test_that("cfrank is accurate for strong dependence and near independence", {
  g <- expand.grid(y1 = 0:60, y2 = 0:60)
  for (theta in c(30, 50)) {
    p <- dcopula_custom(dpois(g$y1, 6), dpois(g$y2, 8), ppois(g$y1, 6), ppois(g$y2, 8), cfrank(theta), discrete = TRUE)
    expect_equal(sum(p), 1, tolerance = 1e-12)
  }
  expect_equal(cfrank(1e-8)$C(1e-10, 0.5), 5e-11, tolerance = 1e-6)
  y <- c(6, 7, 2)
  F <- RTMB::MakeTape(function(th) sum(dcopula_custom(dpois(y, 6, log = TRUE), dpois(y, 8, log = TRUE), ppois(y, 6),
                                               ppois(y, 8), cfrank(th), discrete = TRUE, log = TRUE)), 40)
  expect_true(all(is.finite(c(F(40), F$jacobian(40)))))
})

test_that("a positional log argument still means log", {
  d1 <- dnorm(u, log = TRUE); d2 <- dexp(v, log = TRUE)
  expect_equal(dcopula_custom(d1, d2, u, v, cclayton(2), TRUE), dcopula_custom(d1, d2, u, v, cclayton(2), log = TRUE))
})

test_that("the deprecated ddcopula keeps finite gradients when a p.m.f. underflows", {
  y1 <- c(2, 200); y2 <- c(3, 4) # dpois(200, 2) is subnormal
  F <- RTMB::MakeTape(function(p) {
    lam <- exp(p[1])
    sum(suppressWarnings(ddcopula(dpois(y1, lam), dpois(y2, 3), ppois(y1, lam), ppois(y2, 3),
                                  cclayton(exp(p[2])), log = TRUE)))
  }, c(log(2), 0))
  expect_true(all(is.finite(F$jacobian(c(log(2), 0)))))
})

test_that("dmvcopula explains that a bivariate copula belongs in dcopula", {
  P <- matrix(c(0.2, 0.5, 0.7), 1); D <- matrix(0, 1, 3)
  expect_error(dmvcopula(D, P, cclayton(2)), "use dcopula\\(\\)")
})

test_that("dcopula refuses a discrete argument longer than 2", {
  d1 <- dnorm(u, log = TRUE); d2 <- dexp(v, log = TRUE)
  expect_error(dcopula_custom(d1, d2, u, v, cclayton(2), log = TRUE, discrete = c(TRUE, FALSE, TRUE)),
               "length 1 or 2")
})

test_that("plot draws the copula density on normal or uniform margins", {
  pdf(NULL); on.exit(dev.off())
  # with standard normal margins, the Gaussian copula is the bivariate normal density
  g <- plot(cgaussian(0.5), n = 11)
  xy <- expand.grid(x = g$x, y = g$y)
  dens <- exp(-(xy$x^2 - xy$x * xy$y + xy$y^2) / (2 * 0.75)) / (2 * pi * sqrt(0.75))
  expect_equal(g$x, seq(-3, 3, length.out = 11))
  expect_equal(as.vector(g$z), dens, tolerance = 1e-12)
  # on the unit square, the copula density itself
  cop <- cclayton(2, rotation = 90)
  g <- plot(cop, margins = "unif", n = 9)
  uv <- expand.grid(u = g$x, v = g$y)
  expect_equal(as.vector(g$z), exp(cop$logc(uv$u, uv$v)))
  # data points and arguments for contour() are accepted
  set.seed(1)
  expect_silent(plot(cstudent(0.3, 4), data = cbind(runif(20), runif(20)), main = "t", nlevels = 5))
  expect_silent(plot(cop, margins = "unif", data = cbind(runif(20), runif(20))))
})

test_that("plot asks for numeric parameters", {
  F <- RTMB::MakeTape(function(theta) { expect_error(plot(cclayton(theta)), "estimates"); theta }, 2)
})
