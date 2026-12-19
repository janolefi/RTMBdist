# Tests for the truncated t distribution

test_that("trunct passes standard distribution checks (df=5, min=-2, max=2)", {
  check_continuous_dist(
    dfun  = dtrunct,
    pfun  = ptrunct,
    qfun  = qtrunct,
    xs    = c(-1.5, -0.5, 0, 0.5, 1.5),
    lower = -2, upper = 2,
    df = 5, min = -2, max = 2
  )
})

test_that("trunct passes standard distribution checks (df=10, min=0, max=Inf)", {
  check_continuous_dist(
    dfun  = dtrunct,
    pfun  = ptrunct,
    qfun  = qtrunct,
    xs    = c(0.3, 1.0, 2.0, 3.0, 5.0),
    lower = 0, upper = Inf,
    df = 10, min = 0
  )
})

test_that("trunct AD gradient has no NaN", {
  check_ad_gradient(dtrunct,    rtrunct,    df = 5, min = -3, max = 3)
})

test_that("trunct AD gradient is finite when a bound is infinite", {
  set.seed(1)
  x <- rtrunct(50, df = 5, min = -1, max = Inf)

  grad <- function(min, max) {
    F <- RTMB::MakeTape(function(par) {
      -sum(dtrunct(x, df = exp(par[1]), min = min, max = max, log = TRUE))
    }, log(5))
    as.vector(F$jacobian(log(5)))
  }

  expect_false(any(is.nan(grad(-1, Inf))))
  expect_false(any(is.nan(grad(-Inf, Inf))))
  expect_equal(grad(-1, Inf), grad(-1, 1e8))
})

test_that("trunct functions accept vector parameters", {
  df <- c(1, 3, 10); lo <- c(-1, 0, 0.5); hi <- c(1, 2, 3)
  x <- c(0.2, 1, 1.5)
  expect_equal(dtrunct(x, df, lo, hi), sapply(1:3, function(i) dtrunct(x[i], df[i], lo[i], hi[i])))
  expect_equal(ptrunct(x, df, lo, hi), sapply(1:3, function(i) ptrunct(x[i], df[i], lo[i], hi[i])))
  expect_equal(qtrunct(0.3, df, lo, hi), sapply(1:3, function(i) qtrunct(0.3, df[i], lo[i], hi[i])))
  expect_length(rtrunct(3, df, lo, hi), 3)
  expect_error(dtrunct(0, c(1, -1)), "positive")
})
