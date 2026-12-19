#' Folded normal distribution
#'
#' Density, distribution function, quantile function, and random generation for
#' the folded normal distribution.
#'
#' @details
#' This implementation of \code{dfoldnorm}, \code{pfoldnorm} and \code{qfoldnorm} allows for automatic differentiation with \code{RTMB}.
#' \code{qfoldnorm} inverts \code{pfoldnorm} numerically, as there is no closed-form quantile function.
#'
#' \deqn{f(x;\,\mu,\sigma) = \frac{1}{\sigma\sqrt{2\pi}}\left[\exp\!\left(-\frac{(x-\mu)^2}{2\sigma^2}\right) + \exp\!\left(-\frac{(x+\mu)^2}{2\sigma^2}\right)\right], \quad x \geq 0.}
#'
#' With \eqn{\mu = 0} this is the half-normal distribution, the limiting case
#' of the \link[=halft]{half-t} as its degrees of freedom grow.
#'
#' @seealso [halft], [halfcauchy]
#'
#' @param x,q vector of quantiles
#' @param p vector of probabilities
#' @param n number of random values to return
#' @param mu location parameter
#' @param sigma scale parameter, must be positive.
#' @param log,log.p logical; if \code{TRUE}, probabilities/ densities \eqn{p} are returned as \eqn{\log(p)}.
#' @param lower.tail logical; if \code{TRUE}, probabilities are \eqn{P[X \le x]}, otherwise, \eqn{P[X > x]}.
#'
#' @return
#' \code{dfoldnorm} gives the density, \code{pfoldnorm} gives the distribution function, \code{qfoldnorm} gives the quantile function, and \code{rfoldnorm} generates random deviates.
#'
#' @examples
#' x <- rfoldnorm(1, 1, 2)
#' d <- dfoldnorm(x, 1, 2)
#' p <- pfoldnorm(x, 1, 2)
#' q <- qfoldnorm(p, 1, 2)
#' @name foldnorm
NULL

#' @rdname foldnorm
#' @export
#' @importFrom RTMB dnorm logspace_add
dfoldnorm <- function(x, mu = 0, sigma = 1, log = FALSE) {

  if(!ad_context()) {
    args <- as.list(environment())
    simulation_check(args) # informative error message if likelihood in wrong order
    # ensure sigma > 0
    if (any(sigma <= 0)) stop("sigma must be positive")
  }

  # potentially escape to RNG or CDF
  if(inherits(x, "simref")) {
    return(dGenericSim("dfoldnorm", x=x, mu=mu, sigma=sigma, log=log))
  }
  if(inherits(x, "osa")) {
    return(dGenericOSA("dfoldnorm", x=x, mu=mu, sigma=sigma, log=log))
  }

  const <- - log(sqrt(2 * pi) * sigma)
  x_m_mu <- x - mu; x_p_mu <- x + mu
  part1 <- - (x_m_mu * x_m_mu) / (2 * (sigma * sigma))
  part2 <- - (x_p_mu * x_p_mu) / (2 * (sigma * sigma))

  logdens <- logspace_add(const + part1, const + part2)

  nonneg <- x >= 0

  if(log){
    logdens[!nonneg] <- -Inf
    return(logdens)
  } else{
    dens <- exp(logdens)
    dens[!nonneg] <- 0
    return(dens)
  }
}
#' @rdname foldnorm
#' @export
pfoldnorm <- function(q, mu = 0, sigma = 1, lower.tail = TRUE, log.p = FALSE) {
  # ensure sigma > 0
  # if (sigma <= 0) stop("sigma must be positive")

  # zero below the support, with an indicator instead of p[q < 0] <- 0, so that p can also
  # be taped in q (comparisons of AD variables are not allowed)
  neg <- smaller(q, 0)
  if (lower.tail) {
    denom <- sqrt(2) * sigma
    p <- 0.5 * (erf((q + mu) / denom) + erf((q - mu) / denom)) * (1 - neg)
  } else {
    # the upper tail directly, which stays accurate far in the tail (unlike 1 - p)
    p <- (RTMB::pnorm((mu - q) / sigma) + RTMB::pnorm(-(q + mu) / sigma)) * (1 - neg) + neg
  }

  if (log.p) p <- log(p)

  return(p)
}
#' @rdname foldnorm
#' @export
qfoldnorm <- function(p, mu = 0, sigma = 1, lower.tail = TRUE, log.p = FALSE) {
  if (!ad_context()) {
    if (any(sigma <= 0)) stop("sigma must be positive.")
  }
  # X / sigma is folded normal with location mu / sigma and scale 1
  cdf <- function(z, m, unused, lower.tail) pfoldnorm(z, m, 1, lower.tail = lower.tail)
  root_quantile(p, cdf, scale = sigma, shape1 = mu / sigma, support = "positive",
                lower.tail = lower.tail, log.p = log.p)
}
#' @rdname foldnorm
#' @export
#' @importFrom stats rnorm
rfoldnorm <- function(n, mu = 0, sigma = 1) {
  x <- rnorm(n, mu, sigma)
  abs(x)
}
