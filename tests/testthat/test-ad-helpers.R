# Tests for the elementwise AD helpers in aaa_utils.R

# value and first three derivatives of the scalar function f at x
derivs <- function(f, x) {
  F0 <- RTMB::MakeTape(f, 1)
  F1 <- F0$jacfun()
  F2 <- F1$jacfun()
  c(F0(x), F1(x), F2(x), F2$jacfun()(x))
}

# number of nonzeros in the random effects Hessian, when each of the n observations has
# its own independent effect u[i], so that it should be diagonal
hessian_nonzeros <- function(loglik, n) {
  nll <- function(par) {
    -sum(RTMB::dnorm(par$u, 0, 1, log = TRUE)) - sum(loglik(par$u))
  }
  obj <- RTMB::MakeADFun(nll, list(u = rep(0.1, n)), random = "u", silent = TRUE)
  length(obj$env$spHess(random = TRUE)@x)
}

test_that("helpers keep the Hessian of independent random effects sparse", {
  n <- 10
  x <- seq(0.5, 2, length.out = n)
  y <- rep(0:4, 2)

  expect_equal(hessian_nonzeros(function(u) lambertW(exp(u)), n), n)
  expect_equal(hessian_nonzeros(function(u) iszero(u) * u, n), n)
  expect_equal(hessian_nonzeros(function(u) dbell2(y, exp(u), log = TRUE), n), n)
  expect_equal(hessian_nonzeros(function(u) dbccg(x, 1, 0.5, u, log = TRUE), n), n)
  expect_equal(hessian_nonzeros(function(u) dbct(x, 1, 0.5, u, 5, log = TRUE), n), n)
  expect_equal(hessian_nonzeros(function(u) dbcpe(x, 1, 0.5, u, 2, log = TRUE), n), n)
})

test_that("pmin.ad and pmax.ad agree with pmin and pmax", {
  x <- c(-Inf, -2, 0, 0.5, 1, 3, Inf)
  for (y in list(0.5, rev(x))) {
    expect_equal(pmin.ad(x, y), pmin(x, y))
    expect_equal(pmax.ad(x, y), pmax(x, y))
    # taped at other values, so that both branches are switched when evaluating
    Fmin <- RTMB::MakeTape(function(x) pmin.ad(x, y), rep(0.2, 7))
    Fmax <- RTMB::MakeTape(function(x) pmax.ad(x, y), rep(0.2, 7))
    expect_equal(Fmin(x), pmin(x, y))
    expect_equal(Fmax(x), pmax(x, y))
  }
  # derivative is that of the selected argument, also with the AD variable second
  Fmin <- RTMB::MakeTape(function(y) pmin.ad(c(1, 2, 3), y), 1)
  expect_equal(as.vector(Fmin$jacfun()(2.5)), c(0, 0, 1))
})

test_that("as.finite replaces only infinite values", {
  big <- .Machine$double.xmax
  Fin <- RTMB::MakeTape(function(x) as.finite(x), rep(1, 4))
  expect_equal(Fin(c(-Inf, -1, 2, Inf)), c(-big, -1, 2, big))
})

test_that("pmin.ad and pmax.ad tape in one go rather than element by element", {
  skip_on_cran()
  x <- runif(1e5)
  time <- system.time(RTMB::MakeTape(function(p) sum(as.finite(p * x)), 1))[["elapsed"]]
  expect_lt(time, 1) # an R loop over the elements takes about 2.5 seconds
})

test_that("iszero is an indicator with zero derivative", {
  x <- c(-1, 0, 1e-300, 2)
  Z <- RTMB::MakeTape(function(x) iszero(x), rep(1, 4))
  expect_equal(iszero(x), c(0, 1, 0, 0))
  expect_equal(Z(x), c(0, 1, 0, 0))
  expect_equal(as.vector(Z$jacfun()(x)), rep(0, 16))
})

test_that("taped lambertW has the right value and derivatives", {
  xs <- c(-exp(-1) + 1e-6, -0.36, -0.3, -0.1, -1e-5, 0, 1e-10, 0.1, 1, 5, 500, 1e10, 1e100)
  for (x in xs) {
    w <- lambertW(x)
    e <- exp(w)
    # derivatives of W, by differentiating W' = 1 / (exp(W) (1 + W)) repeatedly
    exact <- c(w,
               1 / (e * (1 + w)),
               -(w + 2) / (e^2 * (1 + w)^3),
               (2 * w^2 + 8 * w + 9) / (e^3 * (1 + w)^5))
    expect_equal(derivs(lambertW, x) / exact, ifelse(exact == 0, NaN, 1),
                 tolerance = 1e-8, label = paste("lambertW at x =", x))
  }
})
