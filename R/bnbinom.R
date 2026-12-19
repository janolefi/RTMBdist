#' Beta-negative binomial distribution
#'
#' Probability mass function, distribution function and random generation for the
#' beta-negative binomial distribution.
#'
#' @details
#' \code{dbnbinom} allows for automatic differentiation with \code{RTMB}.
#'
#' The beta-negative binomial arises by giving the success probability of a
#' negative binomial a beta prior, in the same way that the
#' \link[=betabinom]{beta-binomial} does for the binomial:
#' \deqn{P(X = k;\, r, a, b) = \frac{\Gamma(k + r)}{k!\, \Gamma(r)} \frac{B(a + r,\, b + k)}{B(a,\, b)}, \quad k = 0, 1, 2, \ldots}
#'
#' The extra beta layer gives a much heavier tail than the negative binomial:
#' the mean \eqn{rb / (a - 1)} exists only for \eqn{a > 1} and the variance
#' \deqn{\frac{r b (r + a - 1)(b + a - 1)}{(a - 2)(a - 1)^2}}
#' only for \eqn{a > 2}. As \eqn{a \to \infty} with \eqn{b/(a+b)} held fixed the
#' distribution collapses to the negative binomial.
#'
#' Note that the three parameters are only weakly identified: the likelihood has
#' a long ridge along which \code{size} and \code{shape2} trade off against each
#' other, so fitting all three at once needs either a lot of data or a
#' restriction. The \link[=bnbinom2]{mean parameterisation} is usually the more
#' stable one to estimate in.
#'
#' The distribution function has no closed form and is computed by summing the
#' probability mass function over \eqn{0, \ldots, q}, so its cost grows with the
#' largest \code{q}. It is AD-compatible in the parameters, while \code{q} must be
#' numeric data. This is also what one-step-ahead (OSA) residuals via
#' \code{RTMB::\link[RTMB]{oneStepPredict}} need, so these are supported, e.g. with
#' \code{method = "cdf"} and \code{discrete = TRUE}.
#'
#' @references
#' Johnson, N. L., Kemp, A. W. and Kotz, S. (2005) Univariate Discrete
#' Distributions, 3rd edition, Wiley, doi:10.1002/0471715816.
#'
#' @seealso [bnbinom2], [betabinom], [nbinom2]
#'
#' @param x vector of non-negative counts.
#' @param q vector of quantiles.
#' @param p vector of probabilities.
#' @param lower.tail logical; if \code{TRUE} (default), probabilities are \eqn{P[X \le q]}, otherwise \eqn{P[X > q]}.
#' @param log.p logical; if \code{TRUE}, probabilities are returned on the log scale.
#' @param n number of random values to return (for \code{rbnbinom}).
#' @param size positive number of successes (need not be an integer).
#' @param shape1 positive shape parameter 1 of the beta prior.
#' @param shape2 positive shape parameter 2 of the beta prior.
#' @param log logical; if \code{TRUE}, probabilities are returned on the log scale.
#'
#' @return
#' \code{dbnbinom} gives the probability mass function, \code{pbnbinom} gives the distribution function, and \code{rbnbinom} generates random deviates.
#' \code{qbnbinom} gives the quantile function, for numbers only (not for automatic differentiation).
#'
#' @examples
#' set.seed(123)
#' x <- rbnbinom(5, size = 3, shape1 = 4, shape2 = 2)
#' d <- dbnbinom(x, size = 3, shape1 = 4, shape2 = 2)
#' p <- pbnbinom(x, size = 3, shape1 = 4, shape2 = 2)
#' q <- qbnbinom(p, size = 3, shape1 = 4, shape2 = 2)
#' @name bnbinom
NULL

#' @rdname bnbinom
#' @export
#' @import RTMB
dbnbinom <- function(x, size, shape1, shape2, log = FALSE) {

  if (!ad_context()) {
    args <- as.list(environment())
    simulation_check(args) # informative error message if likelihood in wrong order
    if (any(size <= 0)) stop("size must be positive.")
    if (any(shape1 <= 0) || any(shape2 <= 0)) stop("shape1 and shape2 must be positive.")
  }

  # potentially escape to RNG or CDF
  if (inherits(x, "simref")) {
    return(dGenericSim("dbnbinom", x = x, size = size, shape1 = shape1, shape2 = shape2, log = log))
  }
  if (inherits(x, "osa")) {
    return(dGenericOSA("dbnbinom", x = x, size = size, shape1 = shape1, shape2 = shape2, log = log))
  }

  # clamped below zero so that lgamma stays away from its poles; the density
  # itself is set to zero there by the indicator
  xc <- pmax.ad(x, 0)

  logdens <- lgamma(xc + size) - lgamma(xc + 1) - lgamma(size) +
    lbeta(shape1 + size, shape2 + xc) - lbeta(shape1, shape2) +
    log(1 - smaller(x, 0)) # zero below the support

  if (log) return(logdens)
  return(exp(logdens))
}

#' @rdname bnbinom
#' @export
pbnbinom <- function(q, size, shape1, shape2, lower.tail = TRUE, log.p = FALSE) {

  if (!ad_context()) {
    if (any(size <= 0)) stop("size must be positive.")
    if (any(shape1 <= 0) || any(shape2 <= 0)) stop("shape1 and shape2 must be positive.")
  }

  discrete_cdf(dbnbinom, q, list(size = size, shape1 = shape1, shape2 = shape2),
               lower.tail = lower.tail, log.p = log.p)
}

#' @rdname bnbinom
#' @export
qbnbinom <- function(p, size, shape1, shape2, lower.tail = TRUE, log.p = FALSE) {
  p <- count_q_input(p, lower.tail, log.p, "qbnbinom", size, shape1, shape2)
  # one value per element of the longest input
  n <- max(lengths(list(p, size, shape1, shape2)))
  p <- rep_len(p, n); size <- rep_len(size, n); shape1 <- rep_len(shape1, n); shape2 <- rep_len(shape2, n)
  count_walk(p, dbnbinom, pbnbinom, list(size = size, shape1 = shape1, shape2 = shape2))
}

#' @rdname bnbinom
#' @export
rbnbinom <- function(n, size, shape1, shape2) {

  if (any(size <= 0)) stop("size must be positive.")
  if (any(shape1 <= 0) || any(shape2 <= 0)) stop("shape1 and shape2 must be positive.")

  n <- ceiling(n)

  # draw the success probability from its beta prior, then the count given it
  prob <- stats::rbeta(n, shape1, shape2)

  stats::rnbinom(n, size = size, prob = prob)
}
