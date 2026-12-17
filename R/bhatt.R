#' Bhattacharjee distribution
#'
#' Density, distribution function, quantile function, and random generation for
#' the Bhattacharjee distribution, the sum of a uniform and a normal random variable.
#'
#' @details
#' \code{dbhatt} and \code{pbhatt} allow for automatic differentiation with \code{RTMB}.
#' \code{qbhatt} inverts \code{pbhatt} numerically, as there is no closed-form quantile
#' function.
#'
#' If \eqn{U \sim \text{Unif}(\mu - a, \mu + a)} and \eqn{E \sim N(0, \sigma^2)} are
#' independent, then \eqn{X = U + E} follows the Bhattacharjee distribution, with density
#' \deqn{f(x) = \frac{\Phi(u) - \Phi(l)}{2a}, \qquad u = \frac{x - \mu + a}{\sigma}, \quad l = \frac{x - \mu - a}{\sigma},}
#' and distribution function
#' \deqn{F(x) = \frac{\sigma}{2a}\left(G(u) - G(l)\right), \qquad G(t) = t\,\Phi(t) + \phi(t).}
#' It is symmetric about its mean \eqn{\mu}, with variance \eqn{\sigma^2 + a^2/3} and
#' lighter tails than the normal distribution. It approaches the normal distribution
#' for \eqn{a \to 0} and the uniform distribution for \eqn{\sigma \to 0}. When \eqn{a}
#' is small relative to \eqn{\sigma}, it is almost normal and \eqn{a} is hard to estimate.
#'
#' @references
#' Bhattacharjee, G. P., Pandit, S. N. N. and Mohan, R. (1963) Dimensional chains
#' involving rectangular and normal error-distributions. Technometrics, 5, 404-406.
#'
#' @seealso [exgauss], [powerexp]
#'
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of random values to return.
#' @param mu location parameter, the mean.
#' @param sigma standard deviation of the normal part, must be positive.
#' @param a half-width of the uniform part, must be positive.
#' @param log,log.p logical; if \code{TRUE}, probabilities/ densities \eqn{p} are returned as \eqn{\log(p)}.
#' @param lower.tail logical; if \code{TRUE} (default), probabilities are \eqn{P[X \le x]}, otherwise \eqn{P[X > x]}.
#'
#' @return
#' \code{dbhatt} gives the density, \code{pbhatt} gives the distribution function,
#' \code{qbhatt} gives the quantile function, and \code{rbhatt} generates random deviates.
#'
#' @examples
#' set.seed(1)
#' x <- rbhatt(5, mu = 1, sigma = 0.5, a = 2)
#' d <- dbhatt(x, 1, 0.5, 2)
#' p <- pbhatt(x, 1, 0.5, 2)
#' q <- qbhatt(p, 1, 0.5, 2)
#' @name bhatt
NULL

#' @rdname bhatt
#' @export
#' @importFrom RTMB logspace_sub
dbhatt <- function(x, mu = 0, sigma = 1, a = 1, log = FALSE) {

  if (!ad_context()) {
    args <- as.list(environment())
    simulation_check(args) # informative error message if likelihood in wrong order
    check_bhatt(sigma, a)
  }

  # potentially escape to RNG or CDF
  if (inherits(x, "simref")) {
    return(dGenericSim("dbhatt", x = x, mu = mu, sigma = sigma, a = a, log = log))
  }
  if (inherits(x, "osa")) {
    return(dGenericOSA("dbhatt", x = x, mu = mu, sigma = sigma, a = a, log = log))
  }

  # the density is symmetric, so it is evaluated in the lower tail at z = -|x - mu|,
  # where the difference of the two normal cdfs stays accurate on the log scale
  z <- (x - mu) * (1 - 2 * greater(x, mu))

  logdens <- logspace_sub(pnorm((z + a) / sigma, log.p = TRUE),
                          pnorm((z - a) / sigma, log.p = TRUE)) - log(2 * a)

  if (log) return(logdens)
  return(exp(logdens))
}

#' @rdname bhatt
#' @export
pbhatt <- function(q, mu = 0, sigma = 1, a = 1, lower.tail = TRUE, log.p = FALSE) {

  if (!ad_context()) check_bhatt(sigma, a)

  # probability beyond q on its own side of mu, computed in the lower tail as above.
  # It is zero 40 sigma outside of mu -/+ a, which also takes care of infinite q
  upper <- greater(q, mu)
  z <- pmax.ad((q - mu) * (1 - 2 * upper), -(a + 40 * sigma))

  G <- function(t) t * pnorm(t) + dnorm(t) # integral of pnorm
  tail <- sigma / (2 * a) * (G((z + a) / sigma) - G((z - a) / sigma))
  tail <- pmax.ad(tail, 0) # rounding can make it about -1e-317

  # the wanted tail is either that probability or its complement
  flip <- if (lower.tail) upper else 1 - upper
  p <- flip + (1 - 2 * flip) * tail

  if (log.p) p <- log(p)
  p
}

#' @rdname bhatt
#' @export
qbhatt <- function(p, mu = 0, sigma = 1, a = 1, lower.tail = TRUE, log.p = FALSE) {

  check_bhatt(sigma, a)

  if (log.p) p <- exp(p)
  if (any(p < 0 | p > 1)) stop("p must be in [0, 1]")

  # standardised quantile: the cdf is 0 and 1 at the ends of the search interval
  q_std <- function(p, a) {
    if (p == 0) return(-Inf)
    if (p == 1) return(Inf)
    stats::uniroot(function(z) pbhatt(z, a = a) - p, c(-1, 1) * (a + 40), tol = 1e-12)$root
  }
  z <- mapply(q_std, p, a / sigma)

  if (!lower.tail) z <- -z # by symmetry
  mu + sigma * z
}

#' @rdname bhatt
#' @export
#' @importFrom stats rnorm runif
rbhatt <- function(n, mu = 0, sigma = 1, a = 1) {

  check_bhatt(sigma, a)

  mu + a * runif(n, -1, 1) + sigma * rnorm(n)
}

check_bhatt <- function(sigma, a) {
  if (any(sigma <= 0)) stop("sigma must be positive.")
  if (any(a <= 0)) stop("a must be positive.")
}
