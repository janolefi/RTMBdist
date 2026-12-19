#' Student t distribution with location and scale
#'
#' Density, distribution function, quantile function, and random generation for
#' the t distribution with location and scale parameters.
#'
#' @details
#' This implementation of \code{dt2} allows for automatic differentiation with \code{RTMB}.
#'
#' \deqn{f(x;\,\mu,\sigma,\nu) = \frac{1}{\sigma}\,f_t\!\left(\frac{x-\mu}{\sigma};\,\nu\right),}
#' where \eqn{f_t(\cdot;\nu)} is the Student-\eqn{t} PDF with \eqn{\nu} degrees of freedom.
#'
#' @param x,q vector of quantiles
#' @param p vector of probabilities
#' @param n number of random values to return.
#' @param mu location parameter
#' @param sigma scale parameter, must be positive.
#' @param df degrees of freedom, must be positive.
#' @param lower.tail logical; if \code{TRUE} (default), probabilities are \eqn{P[X \le x]}, otherwise \eqn{P[X > x]}.
#' @param log,log.p logical; if \code{TRUE}, probabilities/ densities \eqn{p} are returned as \eqn{\log(p)}.
#'
#' @return
#' \code{dt2} gives the density, \code{pt2} gives the distribution function, \code{qt2} gives the quantile function, and \code{rt2} generates random deviates.
#'
#' \code{pt.ad} is an AD-compatible replacement for \code{stats::pt}. It is used
#' internally and is reached automatically whenever an argument is an AD variable,
#' so \code{stats::pt} is left untouched for ordinary use.
#'
#' \code{qt.ad} is an AD-compatible replacement for \code{stats::qt}, which \code{qt2} uses.
#' Like \code{pt.ad}, it is reached automatically inside RTMBdist whenever an argument is an AD
#' variable, and \code{stats::qt} is left untouched. Under AD, each quantile is the root of \code{pt.ad(q, df) - p}, found by RTMB's
#' differentiable \code{uniroot()} (so first and second derivatives in \code{p} and \code{df}
#' are exact) and vectorised by RTMB's \code{Vectorize()}, which tapes the root once and replays
#' it for every element. Quantiles are accurate to about \eqn{10^{-12}} relative, for \eqn{\nu}
#' up to about \eqn{10^6} and \eqn{p} down to about \eqn{10^{-100}}; further out the accuracy
#' drops (to about \eqn{10^{-9}} at \eqn{p = 10^{-300}} or \eqn{\nu = 10^8}). Quantiles beyond
#' \eqn{|q| = 10^{130}}, which only occur for \eqn{\nu < 0.12} far in the tails, are returned as
#' \eqn{\pm 9.7 \cdot 10^{129}}. Without AD, \code{stats::qt} is called, with the upper tail
#' computed from the lower one by symmetry, as \code{stats::qt} itself is inaccurate in the
#' upper tail for \eqn{\nu < 1}.
#'
#' @examples
#' x <- rt2(1, 1, 2, 5)
#' d <- dt2(x, 1, 2, 5)
#' p <- pt2(x, 1, 2, 5)
#' q <- qt2(p, 1, 2, 5)
#' @name t2
NULL
#' @rdname t2
#' @export
#' @importFrom RTMB dt
dt2 = function(x, mu, sigma, df, log = FALSE){

  if(!ad_context()) {
    args <- as.list(environment())
    simulation_check(args) # informative error message if likelihood in wrong order
    # ensure sigma > 0
    if (any(sigma <= 0)) stop("sigma must be strictly positive.")
    # ensure df > 0
    if (any(df <= 0)) stop("df must be strictly positive.")
  }

  # potentially escape to RNG or CDF
  if(inherits(x, "simref")) {
    return(dGenericSim("dt2", x=x, mu=mu, sigma=sigma, df=df, log=log))
  }
  if(inherits(x, "osa")) {
    return(dGenericOSA("dt2", x=x, mu=mu, sigma=sigma, df=df, log=log))
  }

  z <- (x - mu) / sigma
  logdens <- RTMB::dt(z, df, log = TRUE) - log(sigma)

  if(log) return(logdens)
  return(exp(logdens))
}
#' @rdname t2
#' @export
#' @importFrom stats pt
pt2 <- function(q, mu, sigma, df, lower.tail = TRUE, log.p = FALSE){
  z <- (q - mu) / sigma
  pt.ad(z, df, lower.tail = lower.tail, log.p = log.p)
}
#' @rdname t2
#' @export
#' @importFrom stats rt
rt2 <- function(n, mu, sigma, df) {
  z <- stats::rt(n, df)
  return(mu + sigma * z)
}
#' @rdname t2
#' @export
#' @importFrom stats qt
qt2 <- function(p, mu, sigma, df, lower.tail = TRUE, log.p = FALSE){
  mu + sigma * qt.ad(p, df, lower.tail = lower.tail, log.p = log.p)
}

#' @rdname t2
#' @export
qt.ad <- function(p, df, lower.tail = TRUE, log.p = FALSE) {
  # AD-compatible version of stats::qt: the quantile is the root of pt.ad(q, df) - p.
  # Like pt.ad(), it is reached through the internal S4 generic in R/ad-dispatch.R.
  if (!ad_context()) return(qt_num(p, df, lower.tail = lower.tail, log.p = log.p))

  # RTMB's uniroot() can be differentiated (also twice) with respect to p and df. It finds one
  # root at a time, and RTMB's Vectorize() tapes it once and replays the tape for every element,
  # so nothing in one_root() may branch on values: switches use greater(), which is taped.
  one_root <- function(p, df) {
    # Above the median the quantile is found from the upper tail probability 1 - p, which is
    # exact there, by symmetry: q(p) = -q(1 - p). At p = 1/2 the lower half is used.
    if (log.p) {
      up <- greater(p, log(0.5))
      lpp <- up * log(-expm1(p)) + (1 - up) * p # log of the tail probability, at most log(1/2)
      f <- function(z) log(pt.ad(sinh(z), df)) - lpp
    } else {
      up <- greater(p, 0.5)
      pp <- up * (1 - p) + (1 - up) * p         # tail probability, at most 1/2
      f <- function(z) pt.ad(sinh(z), df) - pp
    }
    # the root is found for z = asinh(q), so a fixed interval covers |q| up to 1e130, and the
    # quantile is found to a relative accuracy of about 1e-13, also far in the tails
    z <- RTMB::uniroot(f, c(-300, 300), tol = 1e-13)$root
    (1 - 2 * up) * sinh(z)
  }
  q <- RTMB::Vectorize(one_root)(p, df)
  if (lower.tail) q else -q # the upper tail quantile of p is the lower tail quantile of p, negated
}

# stats::qt for numbers, made accurate in the upper tail: for df < 1, stats::qt(1 - eps, 0.5)
# is 2^100 instead of 2.1e30, while its lower tail is accurate. So above the median the quantile
# is found from the tail probability 1 - p, which is exact there, by symmetry: q(p) = -q(1 - p)
qt_num <- function(p, df, lower.tail = TRUE, log.p = FALSE) {
  if (log.p) {
    up <- p > log(0.5)
    tail <- ifelse(up, log(-expm1(p)), p) # log of the tail probability, at most log(1/2)
  } else {
    up <- p > 0.5
    tail <- ifelse(up, 1 - p, p)          # tail probability, at most 1/2
  }
  q <- (1 - 2 * up) * stats::qt(tail, df, log.p = log.p)
  if (lower.tail) q else -q # the upper tail quantile of p is the lower tail quantile of p, negated
}

#' @rdname t2
#' @export
#' @importFrom RTMB pbeta
pt.ad <- function(q, df, lower.tail = TRUE, log.p = FALSE) {
  # AD-compatible version of stats::pt, built from the incomplete beta function.
  # It is reached through the internal S4 generic in R/ad-dispatch.R whenever an
  # argument is an advector; plain numeric input goes to stats::pt instead.

  # the t distribution is symmetric, so P(T > q) = P(T < -q): computing the upper tail this
  # way keeps it accurate far out, where 1 - P(T < q) would round to 0
  if (!lower.tail) q <- -q

  # At q = 0, x = df / (df + q^2) has slope 0 while pbeta(x, df / 2, 0.5) has infinite
  # slope at x = 1, so AD returns a derivative of 0 instead of dt(0, df). Close to 0, the
  # odd Taylor series of the distribution function is used instead, whose truncation error
  # is below 1e-15 for |q| < delta, and whose derivatives at 0 are exact up to high order.
  # (A representation without branches, pbeta(x, df / 2, df / 2) with
  # x = 1/2 + q / (2 sqrt(df + q^2)), would need the derivative of pbeta in its second
  # shape, which RTMB currently gets wrong.)
  delta <- 1e-3
  near <- smaller(abs(q), delta) # 1 if |q| < delta, re-evaluated with the tape

  # away from 0: the incomplete beta representation. Where it is not used, q is shifted
  # away from 0, so that its derivative stays finite (0 * NaN would still be NaN).
  qf <- q + near * 2 * delta
  x <- df / (df + qf^2)
  val <- RTMB::pbeta(x, df / 2, 0.5) / 2
  pos <- 0.5 * (sign(qf) + 1) # 1 if qf > 0
  far <- pos * (1 - val) + (1 - pos) * val

  # close to 0: F(q) = 1/2 + f(0) (q - (df + 1) / (6 df) q^3 + (df + 1)(df + 3) / (40 df^2) q^5)
  qn <- q * near
  logf0 <- lgamma((df + 1) / 2) - lgamma(df / 2) - 0.5 * log(df * pi)
  series <- 0.5 + exp(logf0) *
    (qn - (df + 1) / (6 * df) * qn^3 + (df + 1) * (df + 3) / (40 * df^2) * qn^5)

  p <- near * series + (1 - near) * far
  if (log.p) {
    # Deep in the lower tail p underflows (below 1e-308), so log(p) would be -Inf. Below
    # 1e-100, log p comes from pt_logtail() instead, which is computed in logs throughout.
    tail <- smaller(p, 1e-100)              # 1 deep in the lower tail
    a <- tail * (-q) + (1 - tail) * 1e100   # a harmless value where the fraction is not used
    p <- (1 - tail) * log(p + tail) + tail * pt_logtail(a, df)
  }
  p
}

# log T_nu(-a) for large a > 0. With x = nu / (nu + a^2), T_nu(-a) = I_x(nu / 2, 1 / 2) / 2,
# and the incomplete beta function is I_x(p, q) = x^p (1 - x)^q / (p B(p, q)) / f, with the
# continued fraction f = 1 + d1 / (1 + d2 / (1 + ...)) (Numerical Recipes, betacf), evaluated
# here bottom-up with 10 terms. Where I_x is below 1e-100 this is accurate to about 1e-14
# for all df (6 to 8 terms already suffice). r = nu / a^2 is used so that a^2 cannot overflow.
pt_logtail <- function(a, nu) {
  p <- nu / 2
  q <- 0.5
  r <- nu / a / a
  x <- r / (1 + r)
  f <- 1
  for (n in 10:1) {
    m <- n %/% 2
    if (n %% 2 == 1) {
      d <- -(p + m) * (p + q + m) * x / ((p + 2 * m) * (p + 2 * m + 1))
    } else {
      d <- m * (q - m) * x / ((p + 2 * m - 1) * (p + 2 * m))
    }
    f <- 1 + d / f
  }
  # log x = log(r) - log1p(r) and log(1 - x) = -log1p(r)
  -log(2) + p * (log(nu) - 2 * log(a) - log1p(r)) - q * log1p(r) - log(p) -
    (lgamma(p) + lgamma(q) - lgamma(p + q)) - log(f)
}
