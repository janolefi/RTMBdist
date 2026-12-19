# Tests for the Joe, BB1, BB6, BB7, BB8, Tawn and independence copulas

uu <- c(0.05, 0.2, 0.5, 0.77, 0.95)
vv <- c(0.3, 0.9, 0.5, 0.1, 0.6)

# textbook distribution functions (Joe 2014), written naively as references
C_joe <- function(u, v, th) 1 - ((1 - u)^th + (1 - v)^th - (1 - u)^th * (1 - v)^th)^(1 / th)
C_bb1 <- function(u, v, th, de) (1 + ((u^-th - 1)^de + (v^-th - 1)^de)^(1 / de))^(-1 / th)
C_bb6 <- function(u, v, th, de) {
  1 - (1 - exp(-((-log(1 - (1 - u)^th))^de + (-log(1 - (1 - v)^th))^de)^(1 / de)))^(1 / th)
}
C_bb7 <- function(u, v, th, de) {
  1 - (1 - ((1 - (1 - u)^th)^-de + (1 - (1 - v)^th)^-de - 1)^(-1 / de))^(1 / th)
}
C_bb8 <- function(u, v, th, de) {
  (1 - (1 - (1 - (1 - de * u)^th) * (1 - (1 - de * v)^th) / (1 - (1 - de)^th))^(1 / th)) / de
}
C_tawn <- function(u, v, th, p1, p2) {
  u^(1 - p1) * v^(1 - p2) * exp(-((-p1 * log(u))^th + (-p2 * log(v))^th)^(1 / th))
}

# each family at two parameter settings: the constructor (with a rotation) and its reference C
families <- list(
  joe   = list(f = function(r = 0) cjoe(2.5, r),          C = function(u, v) C_joe(u, v, 2.5)),
  joe2  = list(f = function(r = 0) cjoe(1.2, r),          C = function(u, v) C_joe(u, v, 1.2)),
  bb1   = list(f = function(r = 0) cbb1(0.8, 1.7, r),     C = function(u, v) C_bb1(u, v, 0.8, 1.7)),
  bb1b  = list(f = function(r = 0) cbb1(2, 1.2, r),       C = function(u, v) C_bb1(u, v, 2, 1.2)),
  bb6   = list(f = function(r = 0) cbb6(1.6, 1.4, r),     C = function(u, v) C_bb6(u, v, 1.6, 1.4)),
  bb6b  = list(f = function(r = 0) cbb6(1.1, 2.5, r),     C = function(u, v) C_bb6(u, v, 1.1, 2.5)),
  bb7   = list(f = function(r = 0) cbb7(1.8, 0.9, r),     C = function(u, v) C_bb7(u, v, 1.8, 0.9)),
  bb7b  = list(f = function(r = 0) cbb7(1.2, 2, r),       C = function(u, v) C_bb7(u, v, 1.2, 2)),
  bb8   = list(f = function(r = 0) cbb8(3, 0.7, r),       C = function(u, v) C_bb8(u, v, 3, 0.7)),
  bb8b  = list(f = function(r = 0) cbb8(1.5, 0.95, r),    C = function(u, v) C_bb8(u, v, 1.5, 0.95)),
  tawn  = list(f = function(r = 0) ctawn(2, 0.4, 0.9, r), C = function(u, v) C_tawn(u, v, 2, 0.4, 0.9)),
  tawn2 = list(f = function(r = 0) ctawn(4, 0.8, 0.3, r), C = function(u, v) C_tawn(u, v, 4, 0.8, 0.3))
)

test_that("the distribution functions agree with the textbook formulas", {
  for (fam in families) expect_equal(fam$f()$C(uu, vv), fam$C(uu, vv), tolerance = 1e-12)
})

test_that("h-functions and densities agree with derivatives of C in every rotation", {
  for (fam in families) for (r in c(0, 90, 180, 270)) check_pieces(fam$f(r), uu, vv)
})

test_that("two discrete margins give probabilities that sum to one with the right margins", {
  g <- expand.grid(y1 = 0:40, y2 = 0:50)
  for (fam in families) for (r in c(0, 90)) {
    p <- dcopula_custom(dpois(g$y1, 3), dpois(g$y2, 5), ppois(g$y1, 3), ppois(g$y2, 5), fam$f(r), discrete = TRUE)
    expect_equal(sum(p), 1, tolerance = 1e-10)
    expect_equal(as.vector(tapply(p, g$y1, sum)), dpois(0:40, 3), tolerance = 1e-8)
  }
})

test_that("one discrete margin gives conditional probabilities that sum to one", {
  y <- 0:60
  for (fam in families) for (r in c(0, 270)) {
    for (x in c(-1.5, 0.2, 1.9)) {
      dx <- rep(dnorm(x), length(y)); px <- rep(pnorm(x), length(y))
      # continuous first, then discrete first: summing over the count leaves the density of x
      s1 <- sum(dcopula_custom(dx, dpois(y, 4), px, ppois(y, 4), fam$f(r), discrete = c(FALSE, TRUE)))
      s2 <- sum(dcopula_custom(dpois(y, 4), dx, ppois(y, 4), px, fam$f(r), discrete = c(TRUE, FALSE)))
      expect_equal(c(s1, s2) / dnorm(x), c(1, 1), tolerance = 1e-8)
    }
  }
})

test_that("special cases reduce to the known families", {
  same <- function(a, b) {
    expect_equal(a$C(uu, vv), b$C(uu, vv), tolerance = 1e-12)
    expect_equal(a$logc(uu, vv), b$logc(uu, vv), tolerance = 1e-10)
  }
  same(cbb1(1.3, 1), cclayton(1.3)) # delta = 1: Clayton
  same(cbb6(1, 1.7), cgumbel(1.7))  # theta = 1: Gumbel
  same(cbb6(2.2, 1), cjoe(2.2))     # delta = 1: Joe
  same(cbb7(1, 1.5), cclayton(1.5)) # theta = 1: Clayton
  same(cbb8(2.2, 1), cjoe(2.2))     # delta = 1: Joe
  same(ctawn(1.7), cgumbel(1.7))    # psi1 = psi2 = 1: Gumbel
  same(cjoe(1), cindep())           # theta = 1: independence
  same(cbb8(1, 0.6), cindep())      # theta = 1: independence
})

test_that("the independence copula multiplies the margins in every case", {
  y1 <- 0:4; y2 <- c(2, 0, 5, 1, 3)
  d1 <- dpois(y1, 2); d2 <- dpois(y2, 3); p1 <- ppois(y1, 2); p2 <- ppois(y2, 3)
  for (disc in list(FALSE, c(TRUE, FALSE), c(FALSE, TRUE), TRUE)) {
    expect_equal(dcopula_custom(d1, d2, p1, p2, cindep(), discrete = disc), d1 * d2)
  }
  expect_equal(cindep()$h1(uu, vv), vv)
  expect_equal(cindep()$h2(uu, vv), uu)
})

test_that("near independence is exact", {
  for (cop in list(cjoe(1 + 1e-9), cbb1(1e-9, 1), cbb7(1, 1e-9), cbb8(1 + 1e-9, 0.5), ctawn(1 + 1e-9, 0.5, 0.5))) {
    expect_equal(cop$C(uu, vv), uu * vv, tolerance = 1e-7)
    expect_equal(cop$h1(uu, vv), vv, tolerance = 1e-7)
    expect_equal(cop$logc(uu, vv), rep(0, 5), tolerance = 1e-7)
  }
})

test_that("the pieces stay finite and in range for strong dependence", {
  e <- .Machine$double.eps
  u <- c(e, 1e-10, 0.5, 1 - 1e-10, 1 - e, e)
  v <- c(e, 0.3, 1 - e, 1 - 1e-10, 1 - e, 1 - e)
  cops <- list(function(r) cjoe(30, r), function(r) cbb1(7, 7, r), function(r) cbb6(6, 8, r),
               function(r) cbb7(6, 75, r), function(r) cbb8(8, 0.99, r), function(r) ctawn(30, 0.9, 0.6, r))
  for (f in cops) for (r in c(0, 90, 180, 270)) {
    cop <- f(r)
    expect_true(all(is.finite(cop$logc(u, v))))
    # in [0, 1] up to rounding, e.g. from v - C(1 - u, v) in a rotation
    for (p in list(cop$C(u, v), cop$h1(u, v), cop$h2(u, v))) {
      expect_true(all(is.finite(p) & p >= -1e-12 & p <= 1 + 1e-12))
    }
  }
  # a strongly dependent table of two counts still sums to one
  g <- expand.grid(y1 = 0:40, y2 = 0:50)
  for (cop in list(cjoe(30), cbb1(7, 7), cbb7(6, 75))) {
    p <- dcopula_custom(dpois(g$y1, 3), dpois(g$y2, 5), ppois(g$y1, 3), ppois(g$y2, 5), cop, discrete = TRUE)
    expect_equal(sum(p), 1, tolerance = 1e-10)
  }
})

test_that("AD gradients with respect to the copula parameters are correct", {
  # each family as a function of its parameter vector
  makers <- list(
    function(p) cjoe(p[1]), function(p) cbb1(p[1], p[2]), function(p) cbb6(p[1], p[2]),
    function(p) cbb7(p[1], p[2]), function(p) cbb8(p[1], p[2]), function(p) ctawn(p[1], p[2], p[3])
  )
  starts <- list(2.5, c(0.8, 1.7), c(1.6, 1.4), c(1.8, 0.9), c(3, 0.7), c(2, 0.4, 0.9))
  for (k in seq_along(makers)) {
    total <- function(p) {
      cop <- makers[[k]](p)
      sum(cop$logc(uu, vv) + cop$C(uu, vv) + cop$h1(uu, vv) + cop$h2(uu, vv))
    }
    p0 <- starts[[k]]
    F <- RTMB::MakeTape(total, p0)
    fd <- sapply(seq_along(p0), function(j) {
      e <- replace(0 * p0, j, 1e-6)
      (total(p0 + e) - total(p0 - e)) / 2e-6
    })
    expect_equal(as.vector(F$jacobian(p0)), fd, tolerance = 1e-6)
  }
})

test_that("gradients are finite at 0 and 1, which the distribution functions of counts reach", {
  u <- c(0, 0, 0.5, 1, 1, 0.3); v <- c(0, 0.5, 0, 1, 0.5, 1)
  makers <- list(
    function(p) cjoe(p[1]), function(p) cbb1(p[1], p[2]), function(p) cbb6(p[1], p[2]),
    function(p) cbb7(p[1], p[2]), function(p) cbb8(p[1], p[2])
  )
  starts <- list(2.5, c(0.8, 1.7), c(1.6, 1.4), c(1.8, 0.9), c(3, 0.7))
  for (k in seq_along(makers)) {
    total <- function(p) {
      cop <- makers[[k]](p)
      sum(cop$logc(u, v) + cop$C(u, v) + cop$h1(u, v) + cop$h2(u, v))
    }
    expect_true(all(is.finite(RTMB::MakeTape(total, starts[[k]])$jacobian(starts[[k]]))))
  }
})

test_that("the new copulas print their parameters", {
  expect_output(print(cbb1(0.8, 1.7, 90)), "BB1 copula, theta = 0.8, delta = 1.7, rotated by 90 degrees")
  expect_output(print(ctawn(2, 0.4, 0.9)), "Tawn copula, theta = 2, psi1 = 0.4, psi2 = 0.9")
  expect_output(print(cjoe(2)), "Joe copula, theta = 2\nMargins: any combination of continuous and discrete")
  expect_output(print(cindep()), "independence copula\nMargins: any combination")
})

test_that("the log-scale helpers have the right derivative at their switch points", {
  # at a tie, pmin.ad / pmax.ad pass the derivative to their first argument
  d <- function(f, x) as.vector(RTMB::MakeTape(f, x)$jacobian(x))
  expect_equal(d(RTMBdist:::log1mexp, log(2)), 1 / (exp(log(2)) - 1))
  expect_equal(d(RTMBdist:::log1mexp_exp, -40), 1, tolerance = 1e-12)
  expect_equal(d(RTMBdist:::log_neglog1mexp, 40), -1, tolerance = 1e-12)
})

test_that("gradients with respect to a margin are correct, also at u = 0.5 and u = v", {
  x <- c(0, 1.3); y <- c(0.4, -0.2) # mu = 0 puts x[1] at u = 0.5
  cops <- list(cjoe(2), cbb1(0.8, 1.7), cbb6(1.6, 1.4), cbb7(1.8, 0.9), cbb8(3, 0.7), ctawn(2, 0.4, 0.9),
               cbb1(1, 1.5), cbb6(1, 1.4), cbb7(1, 0.9), cclayton(2), cfrank(3))
  for (cop in cops) {
    f <- function(mu) sum(dcopula_custom(dnorm(x, mu, log = TRUE), dnorm(y, log = TRUE), pnorm(x, mu), pnorm(y), cop, log = TRUE))
    expect_equal(as.vector(RTMB::MakeTape(f, 0)$jacobian(0)), (f(1e-6) - f(-1e-6)) / 2e-6, tolerance = 1e-6)
  }
  # u = v exactly: each margin gets its own partial derivative
  for (cop in list(cclayton(2), cjoe(2), cbb1(0.8, 1.7))) {
    g <- function(p) cop$logc(p[1], p[2])
    fd <- c((g(c(0.3 + 1e-6, 0.3)) - g(c(0.3 - 1e-6, 0.3))), (g(c(0.3, 0.3 + 1e-6)) - g(c(0.3, 0.3 - 1e-6)))) / 2e-6
    expect_equal(as.vector(RTMB::MakeTape(g, c(0.3, 0.3))$jacobian(c(0.3, 0.3))), fd, tolerance = 1e-6)
  }
})

test_that("BB7 and Tawn stay finite for strong upper tail dependence", {
  e <- .Machine$double.eps
  u <- c(1 - e, 1 - 1e-12, 0.5, 1 - e, 0.99); v <- c(1 - e, 1 - 1e-12, 1 - e, e, e)
  for (cop in list(cbb7(20, 75), cbb7(30, 1), ctawn(20), ctawn(30, 1, 0.6), ctawn(30, 0.7, 1))) {
    for (r in c(0, 90)) {
      rc <- rotate_bicopula(cop, r)
      expect_true(all(is.finite(c(rc$logc(u, v), rc$C(u, v), rc$h1(u, v), rc$h2(u, v)))))
      F <- RTMB::MakeTape(function(p) sum(rc$logc(p[1:5], p[6:10])), c(u, v))
      expect_true(all(is.finite(F$jacobian(c(u, v)))))
    }
  }
  expect_equal(ctawn(30)$logc(u, v), cgumbel(30)$logc(u, v), tolerance = 1e-10)
})

test_that("BB8 is accurate for small delta", {
  # accurate references: 1 - (1 - delta t)^theta and eta = 1 - (1 - delta)^theta via expm1 / log1p
  A <- function(t, th, de) -expm1(th * log1p(-de * t))
  ref <- function(u, v, th, de) {
    eta <- A(1, th, de)
    X <- A(u, th, de) * A(v, th, de) / eta
    list(C = -expm1(log1p(-X) / th) / de,
         # c = theta delta / eta (1 - delta u)^(theta - 1) (1 - delta v)^(theta - 1) (1 - X)^(1/theta - 2) (1 - X / theta)
         logc = log(th * de / eta) + (th - 1) * (log1p(-de * u) + log1p(-de * v)) +
           (1 / th - 2) * log1p(-X) + log1p(-X / th))
  }
  for (p in list(c(3, 1e-8), c(8, 1e-4), c(1.5, 1e-3))) {
    r <- ref(uu, vv, p[1], p[2])
    expect_equal(cbb8(p[1], p[2])$C(uu, vv), r$C, tolerance = 1e-12)
    expect_lt(max(abs(cbb8(p[1], p[2])$logc(uu, vv) - r$logc)), 1e-12) # log c is near 0: absolute error
  }
})

# t copula -----------------------------------------------------------------------------------

# reference log density: bivariate t log density minus the two univariate t log densities
logc_t_ref <- function(u, v, rho, df) {
  x <- stats::qt(u, df); y <- stats::qt(v, df)
  R <- matrix(c(1, rho, rho, 1), 2)
  mvtnorm::dmvt(cbind(x, y), sigma = R, df = df, log = TRUE) - stats::dt(x, df, log = TRUE) - stats::dt(y, df, log = TRUE)
}
t_settings <- list(c(0.5, 4), c(-0.7, 1.5), c(0.3, 30), c(0.9, 0.6))

test_that("the t copula density agrees with mvtnorm", {
  skip_if_not_installed("mvtnorm")
  for (s in t_settings) expect_equal(cstudent(s[1], s[2])$logc(uu, vv), logc_t_ref(uu, vv, s[1], s[2]), tolerance = 1e-10)
})

test_that("the t copula h-functions integrate its density, in every rotation", {
  for (s in t_settings) {
    cop <- cstudent(s[1], s[2])
    for (i in seq_along(uu)) {
      int <- integrate(function(w) exp(cop$logc(rep(uu[i], length(w)), w)), 0, vv[i], rel.tol = 1e-10)$value
      expect_equal(cop$h1(uu[i], vv[i]), int, tolerance = 1e-7)
    }
    expect_equal(cop$h2(uu, vv), cop$h1(vv, uu))
    # h1 is the derivative of C in u, so the density is the derivative of h1 in v
    e <- 1e-5
    for (r in c(0, 90, 180, 270)) {
      rc <- cstudent(s[1], s[2], r)
      expect_equal(exp(rc$logc(uu, vv)), (rc$h1(uu, vv + e) - rc$h1(uu, vv - e)) / (2 * e), tolerance = 1e-6)
      expect_equal(exp(rc$logc(uu, vv)), (rc$h2(uu + e, vv) - rc$h2(uu - e, vv)) / (2 * e), tolerance = 1e-6)
    }
  }
})

test_that("the t copula approaches the Gaussian copula for large df, and has the stated tail dependence", {
  expect_equal(cstudent(0.6, 1e5)$logc(uu, vv), cgaussian(0.6)$logc(uu, vv), tolerance = 1e-4)
  expect_equal(cstudent(0.6, 1e5)$h1(uu, vv), cgaussian(0.6)$h1(uu, vv), tolerance = 1e-4)
  # lambda = 2 t_{df+1}(-sqrt((df + 1)(1 - rho) / (1 + rho))), the limit of 2 h1(t, t) as t -> 0
  rho <- 0.5; df <- 1.5
  lambda <- 2 * stats::pt(-sqrt((df + 1) * (1 - rho) / (1 + rho)), df + 1)
  expect_equal(2 * cstudent(rho, df)$h1(1e-14, 1e-14), lambda, tolerance = 1e-6)
})

test_that("the t copula works with one discrete margin", {
  y <- 0:60
  cop <- cstudent(0.6, 3)
  for (x in c(-1.5, 0.2, 1.9)) {
    dx <- rep(dnorm(x), length(y)); px <- rep(pnorm(x), length(y))
    p <- dcopula_custom(dx, dpois(y, 4), px, ppois(y, 4), cop, discrete = c(FALSE, TRUE))
    expect_equal(sum(p), dnorm(x), tolerance = 1e-10)
  }
})

test_that("the t copula has correct AD gradients in rho, df and the margins, also at the edges", {
  e <- .Machine$double.eps
  u <- c(e, 0.3, 0.5, 1 - e, 0.5); v <- c(0.2, 1 - e, 0.5, e, 0.5 + 1e-9)
  f <- function(p) sum(cstudent(p[1], p[2])$logc(uu, vv)) + sum(cstudent(p[1], p[2])$h1(uu, vv))
  F <- RTMB::MakeTape(f, c(0.4, 3))
  h <- 1e-6
  fd <- c(f(c(0.4 + h, 3)) - f(c(0.4 - h, 3)), f(c(0.4, 3 + h)) - f(c(0.4, 3 - h))) / (2 * h)
  expect_equal(as.vector(F$jacobian(c(0.4, 3))), fd, tolerance = 1e-6)
  for (s in list(c(0.95, 0.5), c(-0.95, 2), c(0.3, 50))) {
    G <- RTMB::MakeTape(function(p) sum(cstudent(p[1], p[2])$logc(p[3:7], p[8:12])) +
                                   sum(cstudent(p[1], p[2])$h1(p[3:7], p[8:12])), c(s, u, v))
    expect_true(all(is.finite(G$jacobian(c(s, u, v)))))
  }
})

test_that("the t copula prints its parameters", {
  expect_output(print(cstudent(0.5, 4)), "t copula, rho = 0.5, df = 4")
  expect_output(print(cstudent(0.5, 4)), "any combination of continuous and discrete")
})

test_that("the t copula's normalising constant is accurate for large df", {
  # log of Gamma((df + 2) / 2) Gamma(df / 2) / Gamma((df + 1) / 2)^2, about 1 / (2 df) for large df
  lconst <- RTMBdist:::t_copula_lconst
  direct <- function(df) lgamma((df + 2) / 2) + lgamma(df / 2) - 2 * lgamma((df + 1) / 2)
  for (df in c(0.3, 3, 29, 31, 100)) expect_equal(lconst(df), direct(df), tolerance = 1e-10)
  # for large df, against the expansion of Gamma(a + 1/2) / Gamma(a), accurate to 1e-10 from a = 200 on
  series <- function(df) { a <- df / 2; -2 * log1p(-1 / (8 * a) + 1 / (128 * a^2) + 5 / (1024 * a^3) - 21 / (32768 * a^4)) }
  F <- RTMB::MakeTape(function(df) lconst(df), 10)
  for (df in c(400, 1e4, 1e6, 1e8, 1e10)) {
    expect_equal(lconst(df), series(df), tolerance = 1e-10)
    expect_equal(F(df), series(df), tolerance = 1e-10)
  }
})
