#' Skewed students t distribution
#'
#' Density, distribution function, quantile function, and random generation for
#' the skew t distribution (type 2).
#'
#' @details
#' This corresponds to the skew t type 2 distribution in GAMLSS (\code{ST2}), see pp. 411-412 of Rigby et al. (2019) and the version implemented in the \code{sn} package.
#' This implementation of \code{dskewt}, \code{pskewt} and \code{qskewt} allows for automatic differentiation with \code{RTMB}.
#' \code{pskewt} writes the distribution function as a one-dimensional integral (the skew t analogue of Owen's T function), which is computed by Gauss-Legendre quadrature such that both tails keep their relative accuracy far out, and \code{qskewt} inverts \code{pskewt} numerically.
#' See \code{sn::\link[sn]{dst}} for more details.
#'
#' \deqn{f(x;\,\mu,\sigma,\lambda,\nu) = \frac{2}{\sigma}\, f_t\!\left(\frac{x-\mu}{\sigma};\,\nu\right) F_t\!\left(\lambda\sqrt{\frac{\nu+1}{\nu + z^2}}\cdot z;\,\nu+1\right),}
#' where \eqn{z=(x-\mu)/\sigma}, \eqn{f_t(\cdot;\nu)} is the Student-\eqn{t} PDF, and \eqn{F_t(\cdot;\nu+1)} is its CDF.
#'
#' @seealso [skewt2], [skewnorm], [skewnorm2]
#'
#' @param x,q vector of quantiles
#' @param p vector of probabilities
#' @param n number of random values to return.
#' @param mu location parameter
#' @param sigma scale parameter, must be positive.
#' @param skew skewness parameter, can be positive or negative.
#' @param df degrees of freedom, must be positive.
#' @param lower.tail logical; if \code{TRUE}, probabilities are \eqn{P[X \le x]}, otherwise, \eqn{P[X > x]}.
#' @param log,log.p logical; if \code{TRUE}, probabilities/ densities \eqn{p} are returned as \eqn{\log(p)}.
#' @param tol,method ignored; kept so that code written for earlier versions, which used \code{sn::pst} and \code{sn::qst}, still runs.
#'
#' @return
#' \code{dskewt} gives the density, \code{pskewt} gives the distribution function, \code{qskewt} gives the quantile function, and \code{rskewt} generates random deviates.
#'
#' @examples
#' x <- rskewt(1, 1, 2, 5, 2)
#' d <- dskewt(x, 1, 2, 5, 2)
#' p <- pskewt(x, 1, 2, 5, 2)
#' q <- qskewt(p, 1, 2, 5, 2)
#' @name skewt
NULL
#' @rdname skewt
#' @export
#' @importFrom RTMB dt
dskewt <- function(x, mu = 0, sigma = 1, skew = 0, df = 1e2, log = FALSE) {

  if (!ad_context()) {
    args <- as.list(environment())
    simulation_check(args) # informative error message if likelihood in wrong order
    # ensure sigma, df > 0
    if (any(sigma <= 0)) stop("sigma must be strictly positive.")
    if (any(df <= 0)) stop("df must be strictly positive.")
  }

  # potentially escape to RNG or CDF
  if(inherits(x, "simref")) {
    return(dGenericSim("dskewt", x=x, mu=mu, sigma=sigma, skew=skew, df=df, log=log))
  }
  if(inherits(x, "osa")) {
    return(dGenericOSA("dskewt", x=x, mu=mu, sigma=sigma, skew=skew, df=df, log=log))
  }

  z <- (x - mu) / sigma
  lambda <- (df + 1) / (df + z * z)
  omega <- skew * sqrt(lambda) * z

  pdf <- RTMB::dt(z, df, log = TRUE)
  cdf <- log(1e-300 + pt(omega, df + 1))

  logdens <- log(2) - log(sigma) + pdf + cdf

  if(log) return(logdens)
  return(exp(logdens))
}

# Log of the tail of the standard skew t beyond z, on the side of z. With a = |z| and
# c = alpha (lower tail) or -alpha (upper tail), the tail is
#   1 / pi int_c^Inf S(a^2 (1 + x^2)) / (1 + x^2) dx,
# where S(r^2) = (1 + r^2 / nu)^(-nu / 2) is the radial survival function of the bivariate t
# (exp(-r^2 / 2) for the skew normal, see skewnorm_logtail()). With x = sinh(s):
# - near (a |c| < 1): tail = P - 1 / pi int_0^c, with P = T_nu(-a). That integral is S(a^2)
#   times atan(c) plus that of (S(a^2 cosh(s)^2) / S(a^2) - 1) / cosh(s), s from 0 to asinh(c).
# - far: light tail (c > 0) = S(a^2 cosh(s0)^2) / pi times the integral of
#   S(a^2 cosh(s)^2) / S(a^2 cosh(s0)^2) / cosh(s) from s0 = asinh(c) to Inf, which is taken
#   in u with s - s0 = -log(1 - u) / k, so that the integrand falls smoothly to 0 at u = 1.
#   The heavy tail (c < 0) is 2 P minus the light tail.
# Written with RTMB functions and without branching on values, so that it can be taped.
skewt_logtail <- function(z, alpha, nu) {
  nu <- pmin.ad(nu, 1e10)              # large df; pskewt() uses the skew normal for df = Inf
  inf <- greater(abs(z), 1e300)        # 1 for z = +-Inf, whose tail is 0
  z <- clamp(z, -1e100, 1e100)
  alpha <- clamp(alpha, -1e15, 1e15)   # infinite alpha
  up <- greater(z, 0)                  # 1 for the upper tail
  a <- (2 * up - 1) * z                # |z|
  c <- (1 - 2 * up) * alpha
  light <- 1 - smaller(c, 0)           # 1 for a light tail (c >= 0)
  b <- (2 * light - 1) * c             # |c|
  near <- smaller(a * b, 1)
  far <- 1 - near
  aa <- a * a
  logP <- pt.ad(-a, nu, log.p = TRUE)  # -Inf where the t tail underflows (below 1e-308)
  under <- smaller(logP, -700)
  logP <- pmax.ad(logP, -700)          # keeps the terms below finite, such tails are set to -Inf at the end

  # far: rate k of the map, the average decay rate of the integrand until it has fallen by e^-5
  bf <- far * b + near                 # 1 when near, keeps the far quantities finite
  af <- a + near
  s0 <- asinh(bf)
  de <- pmin.ad(asinh(sqrt(bf * bf + (nu / (af * af) + 1 + bf * bf) * expm1(pmin.ad(10 / nu, 200)))) - s0, 5)
  sh <- 2 * cosh(s0 + de / 2) * sinh(de / 2) # sinh(s0 + de) - bf, accurately
  k <- (nu / 2 * log1p((af * sh) * (af * (sh + 2 * bf)) / (nu + af * af * (1 + bf * bf))) +
          log(cosh(s0 + de) / cosh(s0))) / (5 * de)

  # quadrature over s from 0 to asinh(c) (near) or from s0 to Inf (far)
  A <- nu + aa * (1 + far * b * b)     # nu + a^2 cosh(lo)^2
  hi <- asinh(near * c)
  lo <- far * s0
  Q <- 0
  for (i in seq_along(gauss_legendre_28$x)) {
    u <- (1 + gauss_legendre_28$x[i]) / 2 # node on (0, 1)
    d <- near * hi * u - far * log1p(-u) / k # node minus lo
    jac <- near * hi + far / (k * (1 - u))
    sh <- near * sinh(d) + far * 2 * cosh(lo + d / 2) * sinh(d / 2) # sinh(s) - sinh(lo), accurately
    S <- exp(-nu / 2 * log1p((a * sh) * (a * (sh + 2 * far * b)) / A)) # S(a^2 cosh(s)^2) / S(a^2 cosh(lo)^2)
    Q <- Q + gauss_legendre_28$w[i] / 2 * jac * (S - near) / cosh(lo + d)
  }

  # combine as for the skew normal: near P (1 - W), light far directly, heavy far P (2 - W)
  lS0 <- -nu / 2 * log1p(aa * (1 + far * b * b) / nu) # log S(a^2 cosh(lo)^2)
  lf <- far * light
  W <- (near * exp(lS0 - logP) * (atan(near * c) + Q) + far * exp((1 - light) * (lS0 - logP)) * Q) / pi
  # pmax.ad() as rounding can make 1 - W slightly negative where the tail is 0 (alpha = +-Inf)
  out <- (1 - lf) * logP + lf * lS0 + log(pmax.ad(near + 2 * far * (1 - light) + (2 * lf - 1) * W, 0))
  # -Inf where P underflows (the light far tail does not need P) and for infinite z
  out + log(1 - (1 - lf) * under) + log(1 - inf)
}

gauss_legendre_28 <- gauss_legendre(28)

#' @rdname skewt
#' @export
#' @usage
#' pskewt(q, mu = 0, sigma = 1, skew = 0, df = 100,
#'        method = 0, lower.tail = TRUE, log.p = FALSE)
pskewt <- function(q, mu = 0, sigma = 1, skew = 0, df = 1e2, method = 0,
                   lower.tail = TRUE, log.p = FALSE) {
  z <- (q - mu) / sigma
  lt <- skewt_logtail(z, skew, df)
  # df = Inf is the skew normal (only for a fixed df, an infinite df cannot be taped)
  if (!inherits(df, "advector") && any(is.infinite(df))) {
    i <- which(rep_len(is.infinite(df), length(lt)))
    lt[i] <- skewnorm_logtail(rep_len(z, length(lt))[i], rep_len(skew, length(lt))[i])
  }
  up <- greater(z, 0)
  same <- if (lower.tail) 1 - up else up # 1 where the wanted tail is the tail of z
  if (!log.p) return(same * exp(lt) + (1 - same) * (1 - exp(lt)))
  out <- same * as.finite.neg(lt) + (1 - same) * as.finite.neg(log1p(-exp(lt)))
  if (!inherits(out, "advector")) out[out == -.Machine$double.xmax] <- -Inf
  out
}

#' @rdname skewt
#' @export
#' @usage
#' qskewt(p, mu = 0, sigma = 1, skew = 0, df = 100,
#'        tol = 1e-8, method = 0, lower.tail = TRUE, log.p = FALSE)
qskewt <- function(p, mu = 0, sigma = 1, skew = 0, df = 1e2, tol = 1e-8, method = 0,
                   lower.tail = TRUE, log.p = FALSE) {
  if (!ad_context()) {
    # ensure sigma, df > 0
    if (any(sigma <= 0)) stop("sigma must be strictly positive.")
    if (any(df <= 0)) stop("df must be strictly positive.")
  }
  cdf <- function(z, skew, df, lower.tail) pskewt(z, 0, 1, skew, df, lower.tail = lower.tail)
  q <- root_quantile(p, cdf, location = mu, scale = sigma, shape1 = skew, shape2 = df,
                     lower.tail = lower.tail, log.p = log.p)
  # df = Inf is the skew normal (only for a fixed df, an infinite df cannot be taped)
  if (!inherits(df, "advector") && any(is.infinite(df))) {
    n <- length(q)
    i <- which(rep_len(is.infinite(df), n))
    q[i] <- qskewnorm(rep_len(p, n)[i], rep_len(mu, n)[i], rep_len(sigma, n)[i], rep_len(skew, n)[i],
                      lower.tail = lower.tail, log.p = log.p)
  }
  q
}

#' @rdname skewt
#' @export
rskewt <- function(n, mu = 0, sigma = 1, skew = 0, df = 1e2) {
  # ensure sigma, df > 0
  if (any(sigma <= 0)) stop("sigma must be strictly positive.")
  if (any(df <= 0)) stop("df must be strictly positive.")

  if (length(n) > 1L) n <- length(n)
  df <- rep_len(df, n)

  # skew normal draw divided by sqrt(chisq(df) / df), which is 1 for df = Inf
  v <- rep(1, n)
  fin <- is.finite(df)
  v[fin] <- stats::rchisq(sum(fin), df[fin]) / df[fin]

  rep_len(mu, n) + rep_len(sigma, n) * rsn_std(n, skew) / sqrt(v)
}
