#' Reparameterised beta-negative binomial distribution
#'
#' Probability mass function, distribution function and random generation for the
#' beta-negative binomial distribution reparameterised in terms of its mean.
#'
#' @details
#' \code{dbnbinom2} allows for automatic differentiation with \code{RTMB}.
#' The parameterisation follows the \code{BNB} family of the \code{gamlss.dist}
#' package, in which \eqn{\mu} is exactly the mean.
#'
#' Writing \eqn{r}, \eqn{a} and \eqn{b} for the arguments \code{size},
#' \code{shape1} and \code{shape2} of \code{\link{dbnbinom}}, the
#' reparameterisation is
#' \deqn{a = \frac{1}{\sigma} + 1, \qquad b = \frac{\mu\nu}{\sigma}, \qquad r = \frac{1}{\nu}.}
#'
#' This gives \eqn{E(X) = \mu} for every admissible \eqn{\sigma} and \eqn{\nu},
#' where the original parameterisation needs \eqn{a > 1} for a mean to exist at
#' all. The variance is
#' \deqn{\mathrm{Var}(X) = \frac{\mu (\sigma + \nu)(\mu\nu + 1)}{\nu (1 - \sigma)},}
#' which is finite for \eqn{\sigma < 1} and increases without bound as
#' \eqn{\sigma \to 1}. Both \eqn{\sigma} and \eqn{\nu} add dispersion beyond the
#' \link[=nbinom2]{negative binomial}, which is recovered as \eqn{\sigma \to 0}.
#'
#' Because the mean is pinned to a single parameter, this parameterisation is
#' the more stable of the two to estimate in; see \code{\link{bnbinom}} for the
#' identifiability problem it avoids.
#'
#' The distribution function has no closed form and is computed by summing the
#' probability mass function over \eqn{0, \ldots, q}, so its cost grows with the
#' largest \code{q}. It is AD-compatible in the parameters, while \code{q} must be
#' numeric data. This is also what one-step-ahead (OSA) residuals via
#' \code{RTMB::\link[RTMB]{oneStepPredict}} need, so these are supported, e.g. with
#' \code{method = "cdf"} and \code{discrete = TRUE}.
#'
#' @references
#' Rigby, R. A., Stasinopoulos, D. M., Heller, G. Z., and De Bastiani, F. (2019) Distributions for modeling location, scale, and shape: Using GAMLSS in R, Chapman and Hall/CRC,
#' doi:10.1201/9780429298547. An older version can be found in https://www.gamlss.com/.
#'
#' @seealso [bnbinom], [nbinom2], [betabinom]
#'
#' @param x vector of non-negative counts.
#' @param q vector of quantiles.
#' @param p vector of probabilities.
#' @param lower.tail logical; if \code{TRUE} (default), probabilities are \eqn{P[X \le q]}, otherwise \eqn{P[X > q]}.
#' @param log.p logical; if \code{TRUE}, probabilities are returned on the log scale.
#' @param n number of random values to return (for \code{rbnbinom2}).
#' @param mu mean parameter, must be positive.
#' @param sigma dispersion parameter, must be positive. The variance is finite only for \code{sigma < 1}.
#' @param nu dispersion parameter, must be positive.
#' @param log logical; if \code{TRUE}, probabilities are returned on the log scale.
#'
#' @return
#' \code{dbnbinom2} gives the probability mass function, \code{pbnbinom2} gives the distribution function, and \code{rbnbinom2} generates random deviates.
#' \code{qbnbinom2} gives the quantile function, for numbers only (not for automatic differentiation).
#'
#' @examples
#' set.seed(123)
#' x <- rbnbinom2(5, mu = 4, sigma = 0.4, nu = 0.5)
#' d <- dbnbinom2(x, mu = 4, sigma = 0.4, nu = 0.5)
#' p <- pbnbinom2(x, mu = 4, sigma = 0.4, nu = 0.5)
#' q <- qbnbinom2(p, mu = 4, sigma = 0.4, nu = 0.5)
#' @name bnbinom2
NULL

#' @rdname bnbinom2
#' @export
dbnbinom2 <- function(x, mu, sigma, nu, log = FALSE) {

  if (!ad_context()) {
    args <- as.list(environment())
    simulation_check(args) # informative error message if likelihood in wrong order
    if (any(mu <= 0)) stop("mu must be positive.")
    if (any(sigma <= 0)) stop("sigma must be positive.")
    if (any(nu <= 0)) stop("nu must be positive.")
  }

  # potentially escape to RNG or CDF
  if (inherits(x, "simref")) {
    return(dGenericSim("dbnbinom2", x = x, mu = mu, sigma = sigma, nu = nu, log = log))
  }
  if (inherits(x, "osa")) {
    return(dGenericOSA("dbnbinom2", x = x, mu = mu, sigma = sigma, nu = nu, log = log))
  }

  dbnbinom(x, size = 1 / nu, shape1 = 1 / sigma + 1, shape2 = mu * nu / sigma, log = log)
}

#' @rdname bnbinom2
#' @export
pbnbinom2 <- function(q, mu, sigma, nu, lower.tail = TRUE, log.p = FALSE) {

  if (!ad_context()) {
    if (any(mu <= 0)) stop("mu must be positive.")
    if (any(sigma <= 0)) stop("sigma must be positive.")
    if (any(nu <= 0)) stop("nu must be positive.")
  }

  pbnbinom(q, size = 1 / nu, shape1 = 1 / sigma + 1, shape2 = mu * nu / sigma,
           lower.tail = lower.tail, log.p = log.p)
}

#' @rdname bnbinom2
#' @export
qbnbinom2 <- function(p, mu, sigma, nu, lower.tail = TRUE, log.p = FALSE) {
  p <- count_q_input(p, lower.tail, log.p, "qbnbinom2", mu, sigma, nu)
  # one value per element of the longest input
  n <- max(lengths(list(p, mu, sigma, nu)))
  p <- rep_len(p, n); mu <- rep_len(mu, n); sigma <- rep_len(sigma, n); nu <- rep_len(nu, n)
  count_walk(p, dbnbinom2, pbnbinom2, list(mu = mu, sigma = sigma, nu = nu))
}

#' @rdname bnbinom2
#' @export
rbnbinom2 <- function(n, mu, sigma, nu) {

  if (any(mu <= 0)) stop("mu must be positive.")
  if (any(sigma <= 0)) stop("sigma must be positive.")
  if (any(nu <= 0)) stop("nu must be positive.")

  rbnbinom(n, size = 1 / nu, shape1 = 1 / sigma + 1, shape2 = mu * nu / sigma)
}
