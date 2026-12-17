# Tests for the Dirichlet-multinomial distribution
# x is a matrix of non-negative integer count vectors; rows must sum to size

test_that("dirmult log=TRUE is consistent with log(density) (size=20, alpha=c(2,3,5))", {
  x <- rbind(c(4,  6, 10),
             c(2, 10,  8),
             c(8,  8,  4))
  expect_equal(
    ddirmult(x, size = 20, alpha = c(2, 3, 5), log = TRUE),
    log(ddirmult(x, size = 20, alpha = c(2, 3, 5))),
    tolerance = 1e-10
  )
})

test_that("dirmult log=TRUE is consistent with log(density) (size=10, alpha=c(1,1,1,1))", {
  x <- rbind(c(1, 2, 3, 4),
             c(3, 3, 2, 2),
             c(5, 2, 2, 1))
  expect_equal(
    ddirmult(x, size = 10, alpha = c(1, 1, 1, 1), log = TRUE),
    log(ddirmult(x, size = 10, alpha = c(1, 1, 1, 1))),
    tolerance = 1e-10
  )
})

test_that("dirmult AD gradient has no NaN", {
  set.seed(42)
  alpha_true <- c(2, 3, 5)
  size <- 20
  x <- rdirmult(100, size, alpha_true)
  nll <- function(par) {
    -sum(ddirmult(x, size = size, alpha = par, log = TRUE))
  }
  F <- tryCatch(
    RTMB::MakeTape(nll, alpha_true),
    error = function(e) { fail(paste("MakeTape failed:", conditionMessage(e))); NULL }
  )
  if (!is.null(F)) {
    grad <- F$jacobian(alpha_true)
    expect_false(any(is.nan(grad)), label = "no NaN in AD gradient")
  }
})

test_that("dirmult OSA residuals match the exact conditional distributions", {
  size <- 6
  alpha <- c(2, 3.5, 1.3)
  x <- rbind(c(1, 2, 3), c(0, 6, 0), c(6, 0, 0), c(0, 0, 6)) # incl. counts used up early
  obj <- RTMB::MakeADFun(function(par) {
    x <- RTMB::OBS(x)
    -sum(ddirmult(x, size, exp(par$logalpha), log = TRUE))
  }, list(logalpha = log(alpha)), silent = TRUE)

  # joint probabilities of all possible count vectors
  g <- as.matrix(expand.grid(0:size, 0:size, 0:size))
  g <- g[rowSums(g) == size, ]
  p <- ddirmult(g, size, alpha)

  ind <- matrix(seq_along(x), nrow(x))
  for (ord in list(1:3, c(3, 1, 2))) { # order of the categories
    res <- RTMB::oneStepPredict(obj, method = "cdf", discrete = TRUE,
                                subset = as.vector(t(ind[, ord])), trace = FALSE)
    Fx <- px <- NULL
    for (i in seq_len(nrow(x))) {
      given <- rep(TRUE, nrow(g)) # count vectors that agree with the previous categories
      for (k in ord) {
        Fx <- c(Fx, sum(p[given & g[, k] <= x[i, k]]) / sum(p[given]))
        px <- c(px, sum(p[given & g[, k] == x[i, k]]) / sum(p[given]))
        given <- given & g[, k] == x[i, k]
      }
    }
    expect_equal(res$Fx, Fx, tolerance = 1e-8)
    expect_equal(res$px, px, tolerance = 1e-8)
  }

  expect_error(
    RTMB::oneStepPredict(obj, method = "oneStepGeneric", discrete = TRUE,
                         discreteSupport = 0:size, trace = FALSE),
    "method = \"cdf\""
  )
})

test_that("dirmult OSA residuals are finite with random effects and row-specific size and alpha", {
  set.seed(1)
  size <- rep(c(5, 30), 5)
  x <- rdirmult(10, size, c(0.4, 1, 2)) # small alpha: many zeros
  obj <- RTMB::MakeADFun(function(par) {
    x <- RTMB::OBS(x)
    alpha <- cbind(exp(par$u), 1, 2)
    -sum(dnorm(par$u, par$mu, 1, log = TRUE)) - sum(ddirmult(x, size, alpha, log = TRUE))
  }, list(mu = 0, u = numeric(10)), random = "u", silent = TRUE)
  obj$fn()
  ind <- matrix(seq_along(x), nrow(x))
  res <- RTMB::oneStepPredict(obj, method = "cdf", discrete = TRUE,
                              subset = as.vector(t(ind)), trace = FALSE)
  expect_true(all(is.finite(res$residual)))
})
