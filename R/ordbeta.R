#' Ordered beta distribution
#'
#' Density, distribution function, and random generation for
#' the ordered beta distribution of Kubinec (2023).
#'
#' @details
#' This implementation allows for automatic differentiation with \code{RTMB}.
#'
#' The ordered beta distribution is a model for proportions on the closed interval \eqn{[0,1]}.
#' It is a zero- and one-inflated beta distribution (see \code{\link{zoibeta2}}) in which the probabilities of
#' exact zeros and ones are not free parameters, but follow from \eqn{\mu} by an ordered logit model with cutpoints
#' \eqn{c_0 < c_1} (\code{cut0} and \code{cut1}):
#' \deqn{p_0 = \mathrm{logit}^{-1}(c_0 - \mathrm{logit}(\mu)), \qquad p_1 = \mathrm{logit}^{-1}(\mathrm{logit}(\mu) - c_1),}
#' \deqn{f(x;\,\mu,\phi,c_0,c_1) = p_0\,\mathbf{1}[x=0] + (1-p_0-p_1)\,f_{\mathrm{Beta}}(x;\,\mu\phi,(1-\mu)\phi)\,\mathbf{1}[x\in(0,1)] + p_1\,\mathbf{1}[x=1].}
#' A covariate effect on \eqn{\mu} therefore acts on the zeros, the ones and the proportions in between at the same time.
#'
#' \eqn{\mu} is the mean of the beta part only. The mean of the distribution is \eqn{p_1 + (1-p_0-p_1)\mu}.
#'
#' For estimation, you can ensure the order of the cutpoints by estimating an unconstrained \code{log_diff} and setting \code{cut1 = cut0 + exp(log_diff)}.
#'
#' @references
#' Kubinec, R. (2023). Ordered Beta Regression: A Parsimonious, Well-Fitting Model for Continuous Data with
#' Lower and Upper Bounds. \emph{Political Analysis}, 31(4), 519-536. \doi{10.1017/pan.2022.20}
#'
#' @seealso \code{\link{zoibeta2}}
#'
#' @param x,q vector of quantiles
#' @param n number of random values to return.
#' @param mu mean of the beta part, must be in the interval from 0 to 1.
#' @param phi concentration parameter of the beta part, must be positive.
#' @param cut0,cut1 lower and upper cutpoint on the logit scale, with \code{cut0 < cut1}.
#' @param log,log.p logical; if \code{TRUE}, probabilities/ densities \eqn{p} are returned as \eqn{\log(p)}.
#' @param lower.tail logical; if \code{TRUE}, probabilities are \eqn{P[X \le x]}, otherwise, \eqn{P[X > x]}.
#'
#' @return
#' \code{dordbeta} gives the density, \code{pordbeta} gives the distribution function, and \code{rordbeta} generates random deviates.
#'
#' @examples
#' set.seed(123)
#' x <- rordbeta(5, mu = 0.6, phi = 2, cut0 = -1, cut1 = 1)
#' d <- dordbeta(x, mu = 0.6, phi = 2, cut0 = -1, cut1 = 1)
#' p <- pordbeta(x, mu = 0.6, phi = 2, cut0 = -1, cut1 = 1)
#' @name ordbeta
NULL

# Probabilities of exact zeros and ones implied by mu and the cutpoints
ordbeta_probs <- function(mu, cut0, cut1) {
  eta <- qlogis(mu)
  list(zero = plogis(cut0 - eta), one = plogis(eta - cut1))
}

#' @rdname ordbeta
#' @export
#' @import RTMB
dordbeta <- function(x, mu, phi, cut0, cut1, log = FALSE) {

  if(!ad_context()) {
    args <- as.list(environment())
    simulation_check(args) # informative error message if likelihood in wrong order
    if (any(mu <= 0 | mu >= 1)) stop("mu must be in the interval (0, 1).")
    if (any(phi <= 0)) stop("phi must be strictly positive.")
    if (any(cut0 >= cut1)) stop("cut0 must be smaller than cut1.")
  }

  # potentially escape to RNG or CDF
  if(inherits(x, "simref")) {
    return(dGenericSim("dordbeta", x=x, mu=mu, phi=phi, cut0=cut0, cut1=cut1, log=log))
  }
  if(inherits(x, "osa")) {
    return(dGenericOSA("dordbeta", x=x, mu=mu, phi=phi, cut0=cut0, cut1=cut1, log=log))
  }

  prob <- ordbeta_probs(mu, cut0, cut1)
  dzoibeta2(x, mu = mu, phi = phi, zeroprob = prob$zero, oneprob = prob$one, log = log)
}

#' @rdname ordbeta
#' @export
pordbeta <- function(q, mu, phi, cut0, cut1, lower.tail = TRUE, log.p = FALSE) {

  if(!ad_context()) {
    if (any(mu <= 0 | mu >= 1)) stop("mu must be in the interval (0, 1).")
    if (any(phi <= 0)) stop("phi must be strictly positive.")
    if (any(cut0 >= cut1)) stop("cut0 must be smaller than cut1.")
  }

  prob <- ordbeta_probs(mu, cut0, cut1)
  pzoibeta2(q, mu = mu, phi = phi, zeroprob = prob$zero, oneprob = prob$one,
            lower.tail = lower.tail, log.p = log.p)
}

#' @rdname ordbeta
#' @export
rordbeta <- function(n, mu, phi, cut0, cut1) {

  if (any(mu <= 0 | mu >= 1)) stop("mu must be in the interval (0, 1).")
  if (any(phi <= 0)) stop("phi must be strictly positive.")
  if (any(cut0 >= cut1)) stop("cut0 must be smaller than cut1.")

  prob <- ordbeta_probs(mu, cut0, cut1)
  rzoibeta2(n, mu = mu, phi = phi, zeroprob = prob$zero, oneprob = prob$one)
}
