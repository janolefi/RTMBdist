# Log of the tail probability of the standard skew normal beyond z, on the side of z: the lower
# tail for z <= 0 and the upper tail for z > 0. With a = |z|, and c = alpha for the lower tail or
# c = -alpha for the upper tail (Owen 1956),
#   tail = 1 / pi int_c^Inf exp(-a^2 (1 + x^2) / 2) / (1 + x^2) dx,
# a light tail for c > 0 and a heavy one for c < 0. With x = sinh(s) the integrand becomes
# exp(-a^2 cosh(s)^2 / 2) / cosh(s), which is integrated by Gauss-Legendre quadrature in one of two
# ways, so that all digits of the tail are kept:
# - near (a |c| < 1): tail = P - exp(-a^2 / 2) / pi int_0^c, with P = Phi(-a), and the integral is
#   atan(c) plus that of (exp(-a^2 sinh(s)^2 / 2) - 1) / cosh(s) from 0 to asinh(c)
# - far: the light tail is exp(-a^2 (1 + c^2) / 2) / pi times the integral of
#   exp(-a^2 (sinh(s)^2 - c^2) / 2) / cosh(s) from asinh(|c|) to where its exponent reaches 36;
#   the heavy tail is 2 P minus the light one
# Written with RTMB functions and without branching on values, so that it can be taped.
skewnorm_logtail <- function(z, alpha) {
  z <- clamp(z, -1e5, 1e5)             # infinite z
  alpha <- clamp(alpha, -1e100, 1e100) # infinite alpha
  up <- greater(z, 0)                  # 1 for the upper tail
  a <- (2 * up - 1) * z                # |z|
  c <- (1 - 2 * up) * alpha
  light <- 1 - smaller(c, 0)           # 1 for a light tail (c >= 0)
  b <- (2 * light - 1) * c             # |c|
  near <- smaller(a * b, 1)
  far <- 1 - near
  aa <- a * a
  logP <- RTMB::pnorm(-a, log.p = TRUE)

  # integration limits in s, and the shift m of sinh(s) in the exponent
  lo <- far * asinh(b)
  hi <- near * asinh(c) + far * asinh(sqrt(b * b + 72 / (aa + near)))
  m <- far * b
  Q <- 0
  for (i in seq_along(gauss_legendre_20$x)) {
    d <- (hi - lo) * (1 + gauss_legendre_20$x[i]) / 2 # node minus lo
    sh <- near * sinh(lo + d) + far * 2 * cosh(lo + d / 2) * sinh(d / 2) # sinh(s) - m, accurately
    Q <- Q + gauss_legendre_20$w[i] / 2 * (exp(-aa * sh * (sh + 2 * m) / 2) - near) / cosh(lo + d)
  }
  Q <- (hi - lo) * Q

  # tail = P (1 - W) near, exp(lfac) W for a light tail far, P (2 - W) for a heavy tail far
  lfac <- -aa * (1 + b * b) / 2
  lf <- far * light
  W <- (near * exp(-aa / 2 - logP) * (atan(c) + Q) + far * exp((1 - light) * (lfac - logP)) * Q) / pi
  # pmax.ad() as rounding can make 1 - W slightly negative where the tail is 0 (alpha = +-Inf)
  (1 - lf) * logP + lf * lfac + log(pmax.ad(near + 2 * far * (1 - light) + (2 * lf - 1) * W, 0))
}

# n standard skew normal draws, vectorised over alpha, via the representation
# delta * |U0| + sqrt(1 - delta^2) * U1 with U0, U1 iid N(0, 1)
rsn_std <- function(n, alpha) {
  alpha <- rep_len(alpha, n)
  delta <- alpha / sqrt(1 + alpha^2)
  delta * abs(stats::rnorm(n)) + sqrt(1 - delta^2) * stats::rnorm(n)
}

#' Skew normal distribution
#'
#' Density, distribution function, quantile function, and random generation for
#' the skew normal distribution.
#'
#' @details
#' This implementation of \code{dskewnorm}, \code{pskewnorm} and \code{qskewnorm} allows for automatic differentiation with \code{RTMB}.
#' \code{pskewnorm} writes the distribution function with Owen's T function, which is computed by
#' Gauss-Legendre quadrature such that both tails keep their relative accuracy far out, and
#' \code{qskewnorm} inverts \code{pskewnorm} numerically.
#' See \code{sn::\link[sn]{dsn}} for more details.
#'
#' \deqn{f(x;\,\xi,\omega,\alpha) = \frac{2}{\omega}\,\phi\!\left(\frac{x-\xi}{\omega}\right)\Phi\!\left(\alpha\frac{x-\xi}{\omega}\right),}
#' where \eqn{\phi} and \eqn{\Phi} are the standard normal PDF and CDF.
#'
#' @seealso [skewnorm2], [skewt], [skewt2]
#'
#' @param x,q vector of quantiles
#' @param p vector of probabilities
#' @param n number of random values to return
#' @param xi location parameter
#' @param omega scale parameter, must be positive.
#' @param alpha skewness parameter, +/- \code{Inf} is allowed.
#' @param lower.tail logical; if \code{TRUE} (default), probabilities are \eqn{P[X \le x]}, otherwise \eqn{P[X > x]}.
#' @param log,log.p logical; if \code{TRUE}, probabilities/ densities \eqn{p} are returned as \eqn{\log(p)}.
#'
#' @return
#' \code{dskewnorm} gives the density, \code{pskewnorm} gives the distribution function, \code{qskewnorm} gives the quantile function, and \code{rskewnorm} generates random deviates.
#'
#' @examples
#' # alpha is skew parameter
#' x <- rskewnorm(1, alpha = 1)
#' d <- dskewnorm(x, alpha = 1)
#' p <- pskewnorm(x, alpha = 1)
#' q <- qskewnorm(p, alpha = 1)
#' @name skewnorm
NULL

#' @rdname skewnorm
#' @export
#' @importFrom RTMB dnorm
#' @importFrom RTMB pnorm
dskewnorm <- function(x, xi = 0, omega = 1, alpha = 0, log = FALSE) {

  if(!ad_context()) {
    args <- as.list(environment())
    simulation_check(args) # informative error message if likelihood in wrong order
    # ensure omega > 0
    if (any(omega <= 0)) stop("omega must be strictly positive.")
  }

  # potentially escape to RNG or CDF
  if(inherits(x, "simref")) {
    return(dGenericSim("dskewnorm", x=x, xi=xi, omega=omega, alpha=alpha, log=log))
  }
  if(inherits(x, "osa")) {
    return(dGenericOSA("dskewnorm", x=x, xi=xi, omega=omega, alpha=alpha, log=log))
  }

  z = (x - xi) / omega # standardised observation

  log_normal_density <- RTMB::dnorm(z, log = TRUE)
  log_skew_component <- log(2) - log(omega) + RTMB::pnorm(alpha * z, log.p = TRUE)

  log_density = log_normal_density + log_skew_component

  if(log) {
    return(log_density)
  } else{
    return(exp(log_density))
  }
}

#' @rdname skewnorm
#' @export
pskewnorm <- function(q, xi = 0, omega = 1, alpha = 0, lower.tail = TRUE, log.p = FALSE) {

  if(!ad_context()) {
    # ensure omega > 0
    if (any(omega <= 0)) stop("omega must be strictly positive.")
  }

  z <- (q - xi) / omega
  lt <- skewnorm_logtail(z, alpha) # log of the tail beyond z, on the side of z
  # 1 if the wanted tail is the one beyond z, otherwise it is 1 - tail
  up <- greater(z, 0)
  same <- if (lower.tail) 1 - up else up

  if (!log.p) return(same * exp(lt) + (1 - same) * (1 - exp(lt)))
  # as.finite.neg() so that a log of 0 on the unused side gives no NaN (0 * -Inf)
  out <- same * as.finite.neg(lt) + (1 - same) * as.finite.neg(log1p(-exp(lt)))
  if (!inherits(out, "advector")) out[out == -.Machine$double.xmax] <- -Inf
  out
}

#' @rdname skewnorm
#' @export
qskewnorm <- function(p, xi = 0, omega = 1, alpha = 0, lower.tail = TRUE, log.p = FALSE) {

  if(!ad_context()) {
    # ensure omega > 0
    if (any(omega <= 0)) stop("omega must be strictly positive.")
  }

  # there is no closed form, so pskewnorm is inverted numerically:
  # (X - xi) / omega is skew normal with location 0, scale 1 and skewness alpha
  cdf <- function(z, alpha, unused, lower.tail) pskewnorm(z, 0, 1, alpha, lower.tail = lower.tail)
  root_quantile(p, cdf, location = xi, scale = omega, shape1 = alpha,
                lower.tail = lower.tail, log.p = log.p)
}

#' @rdname skewnorm
#' @export
rskewnorm <- function(n, xi = 0, omega = 1, alpha = 0) {
  if (any(omega <= 0)) stop("omega must be strictly positive.")

  if (length(n) > 1L) n <- length(n)
  rep_len(xi, n) + rep_len(omega, n) * rsn_std(n, alpha)
}
