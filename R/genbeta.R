#' Generalised beta distribution of the first kind
#'
#' Density, distribution function, quantile function, and random generation for
#' the generalised beta distribution of the first kind (GB1) on the unit interval.
#'
#' @details
#' This implementation allows for automatic differentiation with \code{RTMB}.
#'
#' The parameterisation is that of the \code{GB1} family of the \code{gamlss.dist}
#' package. With \eqn{\alpha = \mu(1/\sigma^2 - 1)} and
#' \eqn{\beta = (1 - \mu)(1/\sigma^2 - 1)}, the density is
#' \deqn{f(x) = \frac{\tau \nu^\beta x^{\tau\alpha - 1} (1 - x^\tau)^{\beta - 1}}{B(\alpha, \beta) \left(\nu + (1 - \nu) x^\tau\right)^{\alpha + \beta}}, \quad 0 < x < 1.}
#' It is the distribution of \eqn{X} for which
#' \deqn{Z = \frac{X^\tau}{\nu + (1 - \nu) X^\tau}}
#' is beta distributed with mean \eqn{\mu} and standard deviation
#' \eqn{\sigma\sqrt{\mu(1 - \mu)}}. In other words, \eqn{\nu} multiplies the odds of
#' \eqn{Z} and \eqn{\tau} is a power transformation. For \eqn{\nu = \tau = 1}, this is the
#' beta distribution, and \eqn{\mu} is the mean of \eqn{X} only in that case.
#' The four parameters can largely compensate for each other, so estimating all of them
#' takes a lot of data; fixing \code{nu} or \code{tau} at one helps.
#'
#' The generalised beta distribution of the second kind, \code{\link{dgenbeta2}}, is a
#' different distribution on the positive real line.
#'
#' The distribution function is differentiable, so one-step-ahead (OSA) residuals via
#' \code{RTMB::\link[RTMB]{oneStepPredict}} with \code{method = "cdf"} are supported.
#'
#' @references
#' McDonald, J. B. and Xu, Y. J. (1995) A generalization of the beta distribution with
#' applications. Journal of Econometrics, 66, 133-152.
#'
#' Rigby, R. A., Stasinopoulos, D. M., Heller, G. Z., and De Bastiani, F. (2019) Distributions for modeling location, scale, and shape: Using GAMLSS in R, Chapman and Hall/CRC,
#' doi:10.1201/9780429298547. An older version can be found in https://www.gamlss.com/.
#'
#' @seealso [beta2], [kumar], [genbeta2]
#'
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of random values to return.
#' @param mu location parameter, must be in \eqn{(0, 1)}.
#' @param sigma scale parameter, must be in \eqn{(0, 1)}.
#' @param nu shape parameter, must be positive.
#' @param tau shape parameter, must be positive.
#' @param log,log.p logical; if \code{TRUE}, probabilities/ densities \eqn{p} are returned as \eqn{\log(p)}.
#' @param lower.tail logical; if \code{TRUE} (default), probabilities are \eqn{P[X \le x]}, otherwise \eqn{P[X > x]}.
#'
#' @return
#' \code{dgenbeta} gives the density, \code{pgenbeta} gives the distribution function,
#' \code{qgenbeta} gives the quantile function, and \code{rgenbeta} generates random deviates.
#'
#' @examples
#' set.seed(1)
#' x <- rgenbeta(5, mu = 0.4, sigma = 0.3, nu = 2, tau = 1.5)
#' d <- dgenbeta(x, 0.4, 0.3, 2, 1.5)
#' p <- pgenbeta(x, 0.4, 0.3, 2, 1.5)
#' q <- qgenbeta(p, 0.4, 0.3, 2, 1.5)
#' @name genbeta
NULL

#' @rdname genbeta
#' @export
dgenbeta <- function(x, mu, sigma, nu = 1, tau = 1, log = FALSE) {

  if (!ad_context()) {
    args <- as.list(environment())
    simulation_check(args) # informative error message if likelihood in wrong order
    check_genbeta(mu, sigma, nu, tau)
  }

  # potentially escape to RNG or CDF
  if (inherits(x, "simref")) {
    return(dGenericSim("dgenbeta", x = x, mu = mu, sigma = sigma, nu = nu, tau = tau, log = log))
  }
  if (inherits(x, "osa")) {
    return(dGenericOSA("dgenbeta", x = x, mu = mu, sigma = sigma, nu = nu, tau = tau, log = log))
  }

  shape1 <- mu * (1 / (sigma * sigma) - 1)
  shape2 <- (1 - mu) * (1 / (sigma * sigma) - 1)

  # x is kept strictly inside (0, 1), where the logs are finite, and the density is
  # set to zero outside by the indicator
  xc <- pmin.ad(pmax.ad(x, .Machine$double.xmin), 1 - .Machine$double.neg.eps)
  inside <- greater(x, 0) * smaller(x, 1)

  lx <- tau * log(xc)      # log(x^tau)
  l1mx <- log(-expm1(lx))  # log(1 - x^tau)

  # the last term is log(nu + (1 - nu) * x^tau), written as a sum of positive numbers
  logdens <- log(tau) + shape2 * log(nu) + shape1 * lx - log(xc) +
    (shape2 - 1) * l1mx - lbeta(shape1, shape2) -
    (shape1 + shape2) * logspace_add(log(nu) + l1mx, lx) +
    log(inside)

  if (log) return(logdens)
  return(exp(logdens))
}

#' @rdname genbeta
#' @export
pgenbeta <- function(q, mu, sigma, nu = 1, tau = 1, lower.tail = TRUE, log.p = FALSE) {

  if (!ad_context()) check_genbeta(mu, sigma, nu, tau)

  shape1 <- mu * (1 / (sigma * sigma) - 1)
  shape2 <- (1 - mu) * (1 / (sigma * sigma) - 1)

  lx <- tau * log(pmin.ad(pmax.ad(q, 0), 1))
  logit_z <- lx - log(-expm1(lx)) - log(nu) # logit of the beta variable Z

  # the upper tail as P(1 - Z < 1 - z) rather than 1 - p, which keeps it accurate
  if (lower.tail) {
    p <- beta_ad(pbeta, plogis(logit_z), shape1, shape2)
  } else {
    p <- beta_ad(pbeta, plogis(-logit_z), shape2, shape1)
  }

  if (log.p) p <- log(p)
  p
}

#' @rdname genbeta
#' @export
qgenbeta <- function(p, mu, sigma, nu = 1, tau = 1, lower.tail = TRUE, log.p = FALSE) {

  if (!ad_context()) check_genbeta(mu, sigma, nu, tau)

  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p

  if (!ad_context()) {
    if (any(p < 0 | p > 1)) stop("p must be in [0, 1]")
  }

  shape1 <- mu * (1 / (sigma * sigma) - 1)
  shape2 <- (1 - mu) * (1 / (sigma * sigma) - 1)

  genbeta_from_beta(beta_ad(qbeta, p, shape1, shape2), nu, tau)
}

#' @rdname genbeta
#' @export
#' @importFrom stats rbeta
rgenbeta <- function(n, mu, sigma, nu = 1, tau = 1) {

  check_genbeta(mu, sigma, nu, tau)

  shape1 <- mu * (1 / (sigma * sigma) - 1)
  shape2 <- (1 - mu) * (1 / (sigma * sigma) - 1)

  genbeta_from_beta(rbeta(n, shape1, shape2), nu, tau)
}

# transforms the beta variable Z to X: logit(X^tau) = logit(Z) + log(nu)
genbeta_from_beta <- function(z, nu, tau) {
  plogis(qlogis(z) + log(nu))^(1 / tau)
}

check_genbeta <- function(mu, sigma, nu, tau) {
  if (any(mu <= 0 | mu >= 1)) stop("mu must be in (0, 1).")
  if (any(sigma <= 0 | sigma >= 1)) stop("sigma must be in (0, 1).")
  if (any(nu <= 0)) stop("nu must be positive.")
  if (any(tau <= 0)) stop("tau must be positive.")
}
