#' Reparameterised zero-truncated negative binomial distribution
#'
#' Probability mass function, distribution function, quantile function, and random generation for
#' the zero-truncated negative binomial distribution reparameterised in terms of mean and size.
#'
#' @details
#' This implementation allows for automatic differentiation with \code{RTMB}.
#'
#' By definition, this distribution only has support on the positive integers (1, 2, ...).
#' Any zero-truncated distribution is defined as
#' \deqn{P(X=x | X>0) = P(X=x) / (1 - P(X=0)),}
#' where \eqn{P(X=x)} is the probability mass function of the corresponding untruncated distribution.
#'
#' @param x,q integer vector of counts
#' @param p vector of probabilities.
#' @param n number of random values to return.
#' @param mu mean parameter, must be positive
#' @param size size/dispersion parameter, must be positive
#' @param log,log.p logical; return log-density if TRUE
#' @param lower.tail logical; if \code{TRUE}, probabilities are \eqn{P[X \le x]}, otherwise, \eqn{P[X > x]}.
#'
#' @return
#' \code{dztnbinom2} gives the probability mass function, \code{pztnbinom2} gives the distribution function, and \code{rztnbinom2} generates random deviates.
#' \code{qztnbinom2} gives the quantile function, for numbers only (not for automatic differentiation).
#'
#' @examples
#' set.seed(123)
#' x <- rztnbinom2(1, mu = 2, size = 1)
#' d <- dztnbinom2(x, mu = 2, size = 1)
#' p <- pztnbinom2(x, mu = 2, size = 1)
#' q <- qztnbinom2(p, mu = 2, size = 1)
#' @name ztnbinom2
NULL

#' @rdname ztnbinom2
#' @export
dztnbinom2 <- function(x, mu, size, log = FALSE) {
  if(!ad_context()) {
    args <- as.list(environment())
    simulation_check(args)
    if (any(mu <= 0)) stop("mu must be > 0")
    if (any(size <= 0)) stop("size must be > 0")
  }

  prob <- size / (size + mu)

  dztnbinom(x, size = size, prob = prob, log = log)
}

#' @rdname ztnbinom2
#' @export
pztnbinom2 <- function(q, mu, size, lower.tail = TRUE, log.p = FALSE) {
  if(!ad_context()) {
    q <- floor(q)
    if (any(mu <= 0)) stop("mu must be > 0")
    if (any(size <= 0)) stop("size must be > 0")
  }

  prob <- size / (size + mu)

  pztnbinom(q, size = size, prob = prob,
            lower.tail = lower.tail, log.p = log.p)
}

#' @rdname ztnbinom2
#' @export
qztnbinom2 <- function(p, mu, size, lower.tail = TRUE, log.p = FALSE) {
  p <- count_q_input(p, lower.tail, log.p, "qztnbinom2", mu, size)
  # one value per element of the longest input
  n <- max(lengths(list(p, mu, size)))
  p <- rep_len(p, n); mu <- rep_len(mu, n); size <- rep_len(size, n)
  pfam <- function(k) pztnbinom2(k, mu, size) # the family's cdf
  pfam(0) # checks the parameters before the base functions warn
  qbase <- function(pb) stats::qnbinom(pb, size = size, mu = mu) # quantile of the base distribution
  F0 <- stats::dnbinom(0, size = size, mu = mu) # its probability of zero
  zt_quantile(p, F0, qbase, pfam)
}

#' @rdname ztnbinom2
#' @export
#' @importFrom stats runif qnbinom
rztnbinom2 <- function(n, mu, size) {
  if(!ad_context()) {
    if (any(mu <= 0)) stop("mu must be > 0")
    if (any(size <= 0)) stop("size must be > 0")
  }

  prob <- size / (size + mu)

  rztnbinom(n, size = size, prob = prob)
}
