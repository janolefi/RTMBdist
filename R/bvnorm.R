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
#' With \code{sparse = FALSE}, the whole call is a single (atomic) operation on the AD tape: the values
#' come from the same algorithm, evaluated on plain numbers, and the derivatives from the closed
#' forms \eqn{\partial \Phi_2 / \partial x = \phi(x) \Phi((y - \rho x) / \sqrt{1 - \rho^2})},
#' the same with \eqn{x} and \eqn{y} swapped, and \eqn{\partial \Phi_2 / \partial \rho}, the
#' bivariate normal density. For 50,000 values, this makes a gradient about 5 times and a Hessian
#' about 50 times faster and needs much less memory. Two drawbacks:
#' \itemize{
#'   \item Every result depends on every argument as far as RTMB can tell, so the Hessian with
#'   respect to random effects that enter \code{x}, \code{y} or \code{rho} becomes dense. Do not
#'   use it with random effects in these arguments (Laplace approximation).
#'   \item The derivatives are those of the exact \eqn{\Phi_2}, while the value is its
#'   approximation (accurate to about \eqn{10^{-15}}), so optimisers can report false
#'   convergence at the optimum, e.g. code 8 of \code{nlminb}.
#' }
#'
#' @param x,y vectors of quantiles (recycled to a common length).
#' @param rho correlation, \eqn{-1 < \rho < 1}, a scalar or a vector.
#' @param sparse logical; if \code{TRUE} (the default), Genz's algorithm is taped in full, so each
#'   result depends only on its own arguments and Hessians stay sparse, as random effects need. If
#'   \code{FALSE}, a single atomic operation with derivatives in closed form, much faster for fits
#'   without random effects in \code{x}, \code{y} or \code{rho} (see Details). Ignored outside AD.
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
pbvnorm <- function(x, y, rho = 0, sparse = TRUE) {
  if (!ad_context() && any(abs(rho) >= 1)) stop("rho must be strictly between -1 and 1.")
  if (!sparse && ad_context()) return(pbvnorm_atomic(x, y, rho))
  pbvnorm_genz(x, y, rho)
}

# Atomic version: one tape operation for all values. Its value is pbvnorm_genz() on plain numbers,
# its derivatives are in closed form. z = c(x, y, rho), each of length n.
pbvnorm_atom <- RTMB::ADjoint(
  function(z) {
    n <- length(z) / 3
    pbvnorm_genz(z[1:n], z[n + 1:n], z[2 * n + 1:n])
  },
  # reverse mode: dp times the partial derivatives, with s = sqrt(1 - rho^2); also used with
  # advectors for higher derivatives, so only functions RTMB can differentiate
  function(z, p, dp) {
    n <- length(z) / 3
    x <- z[1:n]; y <- z[n + 1:n]; r <- z[2 * n + 1:n]
    s <- sqrt((1 - r) * (1 + r))
    e <- (x - r * y) / s # x^2 - 2 rho x y + y^2 = s^2 (e^2 + y^2)
    c(dp * exp(-x * x / 2) / sqrt(2 * pi) * pnorm((y - r * x) / s), # d/dx = phi(x) Phi((y - rho x) / s)
      dp * exp(-y * y / 2) / sqrt(2 * pi) * pnorm(e),               # d/dy = phi(y) Phi((x - rho y) / s)
      dp * exp(-(e * e + y * y) / 2) / (2 * pi * s))                # d/drho = bivariate normal density
  },
  name = "pbvnorm")

pbvnorm_atomic <- function(x, y, rho) {
  n <- max(length(x), length(y), length(rho))
  # clamped on the tape, as in pbvnorm_genz(), so that infinite arguments get derivative 0
  x <- rep(AD(clamp(x, -40, 40)), length.out = n)
  y <- rep(AD(clamp(y, -40, 40)), length.out = n)
  pbvnorm_atom(c(x, y, rep(AD(rho), length.out = n)))
}

# Genz's algorithm, taped in full when called with AD variables
pbvnorm_genz <- function(x, y, rho) {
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
  x <- clamp(x, -40, 40)
  y <- clamp(y, -40, 40)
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

#' Bivariate t distribution function
#'
#' Distribution function of the standard bivariate t distribution with correlation \code{rho}
#' and \code{df} degrees of freedom, \eqn{T_2(x, y; \rho, \nu) = P(X \le x, Y \le y)}, which
#' allows for automatic differentiation with \code{RTMB} with respect to all four arguments,
#' also for non-integer degrees of freedom.
#'
#' A bivariate t vector is a bivariate normal vector divided by an independent scale
#' \eqn{S = \sqrt{W / \nu}} with \eqn{W \sim \chi^2_\nu}. Conditioning on \eqn{S} gives
#' \deqn{
#' T_2(x, y; \rho, \nu) = \int_0^\infty \Phi_2(x s, y s; \rho)\, f_S(s)\, ds, \qquad
#' f_S(s) = \frac{2 (\nu/2)^{\nu/2}}{\Gamma(\nu/2)}\, s^{\nu - 1} e^{-\nu s^2 / 2},
#' }
#' where \eqn{\Phi_2} is the bivariate normal distribution function, computed by
#' \code{\link{pbvnorm}}. The integral is split at \eqn{s = 1}, the mode of \eqn{f_S}, and each
#' half is taken over \eqn{t = k \log s}, with the density
#' \deqn{
#' \log f(t) = \log 2 - \log k + B(\nu/2) - \tfrac{\nu}{2}\left(e^{z} - 1 - z\right),
#' \qquad z = 2t/k,
#' }
#' where \eqn{B(a) = a \log a - a - \log\Gamma(a)} is computed by Stirling's series for
#' \eqn{a > 15}, where the direct formula would lose digits to cancellation. The scale \eqn{k}
#' makes \eqn{f(t)} well behaved for every \eqn{\nu}: \eqn{k = \min(\nu, \sqrt{\nu})} for
#' \eqn{s < 1}, where \eqn{f_S} decays only like \eqn{s^{\nu - 1}}, slowly for small \eqn{\nu},
#' and \eqn{k = \max(1, \sqrt{\nu})} for \eqn{s > 1}; for large \eqn{\nu}, \eqn{f_S} is a narrow
#' peak of width about \eqn{1/\sqrt{2\nu}}, and \eqn{f(t)} is about as wide as a standard normal
#' density. The ranges \eqn{-50 < t < 0} and \eqn{0 < t < 8 + \log(1 + 1/\nu)/2} hold all the
#' mass but \eqn{10^{-17}}.
#'
#' Both integrals are computed by RTMB's \code{integrate()}, which integrates adaptively and can
#' be differentiated, and RTMB's \code{Vectorize()} tapes them once and replays them for every
#' element. The result agrees with the exact algorithm of Genz (2004) for integer degrees of
#' freedom (as in \code{mvtnorm}) to about \eqn{10^{-11}}, and approaches \code{pbvnorm} as
#' \eqn{\nu \to \infty}. Each value needs two adaptive integrals, so \code{pbvt} is much slower
#' than \code{pbvnorm}: a gradient costs about 1.5 ms per value.
#'
#' Two limitations come from RTMB's \code{integrate()} (RTMB 3.0):
#' \itemize{
#'   \item Second derivatives are only correct for a single value. For two or more values
#'   (\code{x} of length 2 or more, with any argument an AD variable) they are wrong or crash R,
#'   so \code{pbvt} cannot be used with a Laplace approximation (random effects) or with the
#'   Hessian \code{obj$he()} of \code{RTMB::MakeADFun}. Fits and \code{sdreport()}, which needs
#'   only first derivatives, work.
#'   \item At a small share of arguments (about 1 in 150 for random quantiles and \eqn{\nu}
#'   between 0.01 and \eqn{10^6}, mostly for \eqn{\nu < 1} or values near 0 or 1), first
#'   derivatives are NaN although the value is right.
#' }
#'
#' @param x,y vectors of quantiles (recycled to a common length).
#' @param rho correlation, \eqn{-1 < \rho < 1}.
#' @param df degrees of freedom, \eqn{\nu > 0}.
#'
#' @return \eqn{P(X \le x, Y \le y)} for a standard bivariate t vector \eqn{(X, Y)} with
#'   correlation \code{rho} and \code{df} degrees of freedom.
#'
#' @seealso [pbvnorm()], [cstudent()], whose distribution function it is.
#'
#' @references
#' Genz, A. (2004) Numerical computation of rectangular bivariate and trivariate normal and t
#' probabilities. Statistics and Computing, 14, 251-260, doi:10.1023/B:STCO.0000035304.20635.31.
#'
#' @export
#'
#' @examples
#' pbvt(0.5, -1, 0.3, df = 4)
#' pbvt(0, 0, 0.5, df = 2.5) # 1/4 + asin(0.5) / (2 pi) = 1/3, as for the normal
#'
#' # derivative with respect to the degrees of freedom
#' F <- RTMB::MakeTape(function(df) pbvt(0.5, -1, 0.3, df), 4)
#' F$jacobian(4)
pbvt <- function(x, y, rho = 0, df) {
  if (!ad_context()) {
    if (any(abs(rho) >= 1)) stop("rho must be strictly between -1 and 1.")
    if (any(df <= 0)) stop("df must be positive.")
  }
  # one value: integrate the bivariate normal distribution function over the log scale log(s),
  # split at log(s) = 0, the mode of its density. Each half uses the variable t = k log(s), with a
  # scale k chosen so that the density of t is well behaved for every df:
  #   left (s < 1): the density decays like exp(df log(s)), slowly for small df, so k = min(df, sqrt(df))
  #     makes it decay at least like exp(t), and like a standard normal for large df;
  #   right (s > 1): the density decays like exp(-df s^2 / 2), so k = max(1, sqrt(df)) keeps that
  #     region from being squeezed into a narrow cliff for small df.
  one_value <- function(x, y, rho, df) {
    integrand <- function(t, k) {
      # log(s) is clamped to +-300, so that s and 40 / s stay finite
      s <- exp(clamp(t / k, -300, 300))
      # x and y are clamped to +-40 / s before scaling (pbvnorm() clamps to +-40 anyway), so an
      # infinite x or y never multiplies the derivative of s
      xs <- clamp(x, -40 / s, 40 / s) * s
      ys <- clamp(y, -40 / s, 40 / s) * s
      # sparse = TRUE: the atomic version would be called on a few values at a time here, which is slower
      pbvnorm(xs, ys, rho, sparse = TRUE) * exp(log_density_scale(t, df, k))
    }
    k_left <- pmin.ad(df, sqrt(df))
    k_right <- pmax.ad(1, sqrt(df))
    # Finite ranges hold all the mass to below 1e-17 (RTMB's mapping of an infinite range divides by
    # (1 - u)^2 and can then give NaN derivatives): on the left, the density of t decays at least like
    # exp(t), so t > -50 suffices; on the right, the log density -a (e^z - 1 - z), a = df / 2,
    # z = 2 t / k, is below -40 from t = 6.3 on for df >= 1 and from t = log(80 / df) / 2 for df < 1.
    # The mode t = 0 is an end of both ranges, where the integration nodes cluster.
    t_right <- 8 + log1p(1 / df) / 2
    # Too tight a tolerance makes the derivative of integrate() NaN in many places even where its
    # value is fine; these tolerances give an accuracy of about 1e-11 and finite derivatives almost
    # everywhere. stop.on.error = FALSE returns the best value instead of stopping a fit.
    I <- function(f, a, b) RTMB::integrate(f, a, b, rel.tol = 1e-10, abs.tol = 1e-14, stop.on.error = FALSE)$value
    I(function(t) integrand(t, k_left), -50, 0) + I(function(t) integrand(t, k_right), 0, t_right)
  }
  # RTMB's Vectorize() tapes one_value() once and replays it for every element; integrate() already
  # tapes the integrand itself, so pbvnorm() needs no tape of its own
  RTMB::Vectorize(one_value)(x, y, rho, df)
}

# Log density of t = k log(S), S = sqrt(W / df), W ~ chi^2_df, written without cancellation:
#   log f(t) = log 2 - log(k) + B(a) - a (expm1(z) - z),  a = df / 2,  z = 2 t / k,
# where B(a) = a log a - a - lgamma(a) = log(a) / 2 - log(2 pi) / 2 - stirlerr(a)
log_density_scale <- function(t, df, k) {
  a <- df / 2
  z <- 2 * t / k
  big <- greater(a, 15) # 1 if a > 15, where a log a - a - lgamma(a) would cancel
  B <- big * (log(a) / 2 - log(2 * pi) / 2 - stirlerr_ad(a)) + (1 - big) * (a * log(a) - a - lgamma(a))
  log(2) - log(k) + B - a * (expm1(z) - z)
}

# Stirling series of lgamma(a) - (a - 1/2) log(a) + a - log(2 pi) / 2, accurate to 1e-16 for a > 15
stirlerr_ad <- function(a) {
  ia <- 1 / a
  ia2 <- ia * ia
  ia / 12 * (1 - ia2 / 30 * (1 - ia2 * 2 / 7 * (1 - ia2 * 3 / 4 * (1 - ia2 * 77 / 99))))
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
