#' Bivariate normal distribution function
#'
#' Distribution function of the standard bivariate normal distribution with correlation
#' \code{rho}, \eqn{\Phi_2(x, y; \rho) = P(X \le x, Y \le y)}, which allows for automatic
#' differentiation with \code{RTMB} with respect to all three arguments.
#'
#' The function follows Genz (2004), who refined the method of Drezner and Wesolowsky (1990),
#' and is accurate to about \eqn{10^{-15}} (absolute) for all arguments. It uses one of two
#' formulas, depending on the size of \eqn{|\rho|}.
#'
#' For \eqn{|\rho| < 0.925}, the derivative of \eqn{\Phi_2} with respect to \eqn{\rho} is the
#' bivariate normal density (Plackett's identity). Integrating it from \eqn{\rho = 0}, where
#' \eqn{\Phi_2 = \Phi(x)\Phi(y)}, and substituting \eqn{\rho = \sin \theta} gives
#' \deqn{
#' \Phi_2(x, y; \rho) = \Phi(x)\Phi(y) + \frac{1}{2\pi} \int_0^{\arcsin \rho}
#' \exp(-\frac{x^2 - 2xy\sin \theta + y^2}{2\cos^2\theta}) d\theta .
#' }
#' The integrand is smooth, so 20-point Gauss-Legendre quadrature is accurate to machine precision.
#'
#' For \eqn{|\rho| \ge 0.925}, the integrand above becomes a narrow peak when \eqn{x \approx y},
#' which fixed quadrature nodes miss. Instead, the integral runs from \eqn{\rho = 1}, where
#' \eqn{P(X > h, Y > k) = \Phi(-\max(h, k))}, with \eqn{h = -x}, \eqn{k = -y}. Substituting
#' \eqn{t = \sqrt{1 - r^2}} for the correlation \eqn{r} gives
#' \deqn{
#' P(X > h, Y > k) = \Phi(-\max(h, k)) - \frac{1}{2\pi} \int_0^{\sqrt{1-\rho^2}}
#' \exp(-\frac{(h-k)^2}{2t^2})
#' \frac{\exp(-\frac{hk}{2} - \frac{hk\, t^2}{2(1+\sqrt{1-t^2})^2})}{\sqrt{1-t^2}} \, dt .
#' }
#' The first factor is peaked, the second is smooth. Following Genz, the second factor is
#' replaced by its Taylor expansion \eqn{e^{-hk/2}(1 + c\, t^2 (1 + d\, t^2))} with
#' \eqn{c = (4 - hk)/8} and \eqn{d = (12 - hk)/16}; times the peaked factor, this can be
#' integrated in closed form, which gives terms in \eqn{\Phi(-|h - k| / \sqrt{1-\rho^2})}. The
#' remaining difference is smooth and is integrated by 20-point Gauss-Legendre quadrature.
#' For \eqn{\rho < 0}, the same formula is used for \eqn{(X, -Y)}, which has correlation
#' \eqn{-\rho}, since \eqn{P(X > h, Y > k) = P(X > h) - P(X > h, -Y > -k)}.
#'
#' Under automatic differentiation, both formulas are evaluated and the result is chosen
#' by a switch that is recorded on the tape, so that \code{rho} can be estimated and cross
#' \eqn{|\rho| = 0.925} during the optimisation. The result for \eqn{|\rho| \ge 0.925} has kinks
#' in \eqn{\max(h, k)} and \eqn{|h - k|} that cancel; both are taken on the same side at
#' \eqn{h = k}, so the derivatives are correct there, too.
#'
#' @param x,y vectors of quantiles (recycled to a common length).
#' @param rho correlation, \eqn{-1 < \rho < 1}, a scalar or a vector.
#'
#' @return \eqn{P(X \le x, Y \le y)} for a standard bivariate normal \eqn{(X, Y)} with
#'   correlation \code{rho}. For means \eqn{\mu_1, \mu_2} and standard deviations
#'   \eqn{\sigma_1, \sigma_2}, standardise first:
#'   \code{pbvnorm((x - mu1) / sigma1, (y - mu2) / sigma2, rho)}.
#'
#' @seealso [cgaussian()], whose distribution function it is.
#'
#' @references
#' Genz, A. (2004) Numerical computation of rectangular bivariate and trivariate normal and t
#' probabilities. Statistics and Computing, 14, 251-260, doi:10.1023/B:STCO.0000035304.20635.31.
#'
#' Drezner, Z. and Wesolowsky, G. O. (1990) On the computation of the bivariate normal integral.
#' Journal of Statistical Computation and Simulation, 35, 101-107, doi:10.1080/00949659008811236.
#'
#' @export
#'
#' @examples
#' pbvnorm(0.5, -1, 0.3)
#' pbvnorm(0, 0, 0.5) # 1/4 + asin(0.5) / (2 pi) = 1/3
#'
#' # derivative with respect to the correlation: the bivariate normal density
#' F <- RTMB::MakeTape(function(rho) pbvnorm(0.5, -1, rho), 0.3)
#' F$jacobian(0.3)
pbvnorm <- function(x, y, rho = 0) {
  if (!ad_context() && any(abs(rho) >= 1)) stop("rho must be strictly between -1 and 1.")

  # The two formulas, following Genz (2004):
  #
  # 1. For |rho| < 0.925, with theta from 0 to asin(rho):
  #      Phi2(x, y; rho) = Phi(x) Phi(y)
  #                        + 1 / (2 pi) int_0^asin(rho) exp(-(x^2 - 2 x y sin(theta) + y^2) / (2 cos(theta)^2)) dtheta
  #    by Gauss-Legendre quadrature with 20 nodes.
  #
  # 2. For |rho| >= 0.925, with h = -x, k = -y (for rho < 0: k = y and the result is flipped, see below),
  #    a = sqrt(1 - rho^2), b = |h - k|, c = (4 - h k) / 8, d = (12 - h k) / 16:
  #      P(X > h, Y > k) = Phi(-max(h, k)) - 1 / (2 pi) int_0^a exp(-b^2 / (2 t^2)) g(t) dt,
  #      g(t) = exp(-h k / 2 - h k t^2 / (2 (1 + sqrt(1 - t^2))^2)) / sqrt(1 - t^2).
  #    The integral is split into exp(-b^2 / (2 t^2)) e^(-hk/2) (1 + c t^2 (1 + d t^2)), the Taylor
  #    expansion of g, which has a closed form ("exact part"), plus the smooth rest, by Gauss-Legendre.
  #    For rho < 0, P(X > h, Y > k) = P(X > h) - P(X > h, -Y > -k), and (X, -Y) has correlation -rho.
  #
  # Both are computed and blended with a switch recorded on the tape, so rho may cross 0.925.

  # Phi(+-40) is 0 or 1 in double precision, so this changes nothing but handles infinite arguments
  x <- pmax.ad(pmin.ad(x, 40), -40)
  y <- pmax.ad(pmin.ad(y, 40), -40)
  gx <- gauss_legendre_20$x # nodes on (-1, 1)
  gw <- gauss_legendre_20$w # weights
  xy <- x * y

  # formula 1: quadrature over theta in (0, asin(rho))
  A <- asin(rho)
  hs <- (x * x + y * y) / 2
  low <- 0
  for (i in seq_along(gx)) {
    s <- sin(A * (1 + gx[i]) / 2)                        # node mapped from (-1, 1) to (0, A)
    low <- low + gw[i] * exp((s * xy - hs) / (1 - s * s)) # exponent is at most 0
  }
  low <- pnorm(x) * pnorm(y) + A / (4 * pi) * low

  # formula 2: upper probability P(X > h, Y > k) with h = -x and k = -y, or k = y for rho < 0
  h <- -x
  pos <- greater(rho, 0)                                 # 1 if rho > 0
  k <- (2 * pos - 1) * (-y)
  hk <- h * k
  # max(h, k) and b = |h - k| are kinked at h = k, but their kinks cancel in the result. At a tie,
  # pmax.ad / pmin.ad pass the derivative to their first argument, so both are taken on the side h > k
  M <- pmax.ad(h, k)
  b <- M - pmin.ad(k, h)
  bs <- b * b
  as <- (1 - rho) * (1 + rho)
  a <- sqrt(as)
  c <- (4 - hk) / 8
  d <- (12 - hk) / 16
  # exact part: the peaked factor times the Taylor expansion of g, integrated in closed form
  high <- a * exp(-(bs / as + hk) / 2) * (1 - c * (bs - as) * (1 - d * bs / 5) / 3 + c * d * as * as / 5)
  # this term is negligible for hk < -100, where exp(-hk / 2) alone would overflow
  big <- greater(hk, -100)
  high <- high - big * exp(-pmax.ad(hk, -100) / 2) * sqrt(2 * pi) * pnorm(-b / a) * b *
    (1 - c * bs * (1 - d * bs / 5) / 3)
  # smooth rest by quadrature over t in (0, a); the exponents are added before exp(), so the
  # sum, which is at most 0, cannot overflow
  for (i in seq_along(gx)) {
    t <- a * (gx[i] + 1) / 2                             # node mapped from (-1, 1) to (0, a)
    ts <- t * t
    rs <- sqrt(1 - ts)
    asr <- -(bs / ts + hk) / 2
    high <- high + a / 2 * gw[i] *
      (exp(asr - hk * ts / (2 * (1 + rs) * (1 + rs))) / rs - exp(asr) * (1 + c * ts * (1 + d * ts)))
  }
  high <- -high / (2 * pi)
  # from the integral to the probability; for rho < 0, P(X > h) - P(X > h, -Y > -y)
  upper_pos <- high + pnorm(-M)
  upper_neg <- pnorm(-h) - upper_pos
  highp <- pos * upper_pos + (1 - pos) * upper_neg

  lo <- smaller(abs(rho), 0.925)                         # 1 if |rho| < 0.925
  lo * low + (1 - lo) * highp
}

# Gauss-Legendre nodes and weights on (-1, 1) by the Golub-Welsch method: the nodes are the
# eigenvalues of a tridiagonal matrix, the weights come from the first row of its eigenvectors
gauss_legendre <- function(n) {
  i <- seq_len(n - 1)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- i / sqrt(4 * i * i - 1)
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = 2 * e$vectors[1, ]^2)
}
gauss_legendre_20 <- gauss_legendre(20)
