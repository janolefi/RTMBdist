# Archimedean copulas C(u, v) = psi(phi(u) + phi(v)) with generator phi. Density and h-functions are
# written out in closed form on the log scale, which tapes far fewer operations than composing them
# from phi, its derivatives and its inverse

# log(1 - e^-a) for a > 0: logspace_sub() is one tape operation and accurate for small and large a
log1mexp <- function(a) RTMB::logspace_sub(numeric(length(a)), -a)

# log(1 - exp(-e^l)), i.e. log1mexp(e^l); for l < -40 it equals l to double precision, which
# keeps it finite where e^l underflows. The bracket is exactly zero for l >= -40. At a tie,
# pmin.ad / pmax.ad pass the derivative to their first argument, so l comes first in only one of
# the two calls (otherwise the derivative is doubled at l = -40)
log1mexp_exp <- function(l) log1mexp(exp(pmax.ad(l, -40))) + (pmin.ad(-40, l) + 40)

# log(-log(1 - e^-a)) for a > 0; above a = 40, -log(1 - e^-a) equals e^-a to double precision,
# which keeps the result finite where e^-a underflows
log_neglog1mexp <- function(a) log(-log1mexp(pmin.ad(a, 40))) + 40 - pmax.ad(40, a) # a first once, see log1mexp_exp()

# log(x + y - x y) from a = log x <= 0 and b = log y <= 0: e^m + e^n (1 - e^m) with m = max, n = min
log_union <- function(a, b) {
  m <- pmax.ad(a, b)
  n <- pmin.ad(b, a) # at a tie, the derivative goes to the first argument: a to m, b to n
  m + log1p(exp(n - m) * (-expm1(m)))
}

# log(1 - P), given also a form lS of it that is accurate near P = 1: log1p(-P) where P <= 0.5,
# which keeps small P, and lS otherwise; both brackets are exact without branching on AD values
log_compl <- function(P, lS) log1p(-pmin.ad(P, 0.5)) + (pmin.ad(log(0.5), lS) - log(0.5))

# An Archimedean copula object: they are exchangeable, so h2 is h1 with u and v swapped
new_archimedean <- function(family, parameters, logc, C, h1, rotation) {
  # u and v are kept just inside (0, 1): the closed forms give NaN gradients at 0 and 1, which the
  # distribution function of a count reaches (e.g. F(-1) = 0 at a zero count)
  inside <- function(f) {
    force(f)
    function(u, v) f(clamp(u, 1e-300, 1 - 2^-53), clamp(v, 1e-300, 1 - 2^-53))
  }
  h1 <- inside(h1)
  cop <- new_bicopula(family, parameters, logc = inside(logc), C = inside(C), h1 = h1,
                      h2 = function(u, v) h1(v, u))
  rotate_bicopula(cop, rotation)
}

#' Joe copula constructor
#'
#' Constructs the Joe copula, an Archimedean copula with upper tail dependence, for use with
#' \code{\link{dcopula}}.
#'
#' The Joe copula has distribution function
#' \deqn{C(u, v) = 1 - \left(\bar u^\theta + \bar v^\theta - \bar u^\theta \bar v^\theta\right)^{1/\theta},
#' \quad \theta \ge 1,}
#' with \eqn{\bar u = 1 - u} and \eqn{\bar v = 1 - v}, and generator
#' \eqn{\varphi(t) = -\log\{1 - (1 - t)^\theta\}}. Its upper tail dependence coefficient is
#' \eqn{2 - 2^{1/\theta}}, and it has no lower tail dependence. \eqn{\theta = 1} gives
#' independence. Rotations by 90 or 270 degrees give negative dependence, a rotation by 180
#' degrees lower tail dependence.
#'
#' The density and h-functions follow from the generator as for every Archimedean copula
#' \eqn{C(u, v) = \psi(\varphi(u) + \varphi(v))} with \eqn{\psi = \varphi^{-1}}:
#' \deqn{h_1(v \mid u) = \frac{\varphi'(u)}{\varphi'(C(u, v))}, \qquad
#' c(u, v) = -\frac{\varphi''(C)\,\varphi'(u)\,\varphi'(v)}{\varphi'(C)^3},}
#' and \eqn{h_2(u \mid v)} is \eqn{h_1} with \eqn{u} and \eqn{v} swapped. All of them are
#' computed on the log scale, which keeps them accurate for strong dependence.
#'
#' @param theta Dependence parameter (\eqn{\theta \ge 1}).
#' @param rotation Rotation of the copula in degrees: 0, 90, 180 or 270, see \code{\link{dcopula}}.
#'
#' @return A copula object of class \code{bicopula}: a list with the log density \code{logc},
#'   the distribution function \code{C} and the h-functions \code{h1} and \code{h2}, each a
#'   function of \code{(u, v)}.
#'
#' @seealso [cbb6()], [cbb7()] and [cbb8()], which extend the Joe copula; [dcopula()]
#'
#' @references
#' Joe, H. (1993) Parametric families of multivariate distributions with given margins.
#' Journal of Multivariate Analysis, 46, 262-282, doi:10.1006/jmva.1993.1061.
#'
#' Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC, Boca Raton,
#' doi:10.1201/b17116.
#'
#' @export
#'
#' @examples
#' cop <- cjoe(2)
#' cop
#' cop$C(0.9, 0.95)
#'
#' # a count and a continuous margin
#' x <- c(0.3, 1.2, 2.5); y <- c(1, 4, 6)
#' dcopula_custom(dexp(x, log = TRUE), dpois(y, 3, log = TRUE), pexp(x), ppois(y, 3),
#'         copula = cjoe(2), discrete = c(FALSE, TRUE), log = TRUE)
cjoe <- function(theta, rotation = 0) {
  # with x = (1 - u)^theta, y = (1 - v)^theta and S = x + y - x y: C = 1 - S^(1 / theta)
  la <- function(u) theta * log1p(-u) # log x
  logc <- function(u, v) { # c = S^(1 / theta - 2) ((1 - u) (1 - v))^(theta - 1) (theta - 1 + S)
    lS <- log_union(la(u), la(v))
    (1 / theta - 2) * lS + (theta - 1) * (log1p(-u) + log1p(-v)) + log(theta - 1 + exp(lS))
  }
  C <- function(u, v) {
    a <- la(u); b <- la(v)
    -expm1(log_compl(expm1(a) * expm1(b), log_union(a, b)) / theta) # S = 1 - (1 - x) (1 - y)
  }
  h1 <- function(u, v) { # S^(1 / theta - 1) (1 - u)^(theta - 1) (1 - y)
    lS <- log_union(la(u), la(v))
    exp((1 / theta - 1) * lS + (theta - 1) * log1p(-u)) * (-expm1(la(v)))
  }
  new_archimedean("Joe", list(theta = theta), logc, C, h1, rotation)
}

#' BB1 copula constructor
#'
#' Constructs the BB1 (Clayton-Gumbel) copula, a two-parameter Archimedean copula with lower
#' and upper tail dependence, for use with \code{\link{dcopula}}.
#'
#' The BB1 copula has distribution function
#' \deqn{C(u, v) = \left[1 + \left\{(u^{-\theta} - 1)^\delta + (v^{-\theta} - 1)^\delta
#' \right\}^{1/\delta}\right]^{-1/\theta}, \quad \theta > 0, \ \delta \ge 1,}
#' and generator \eqn{\varphi(t) = (t^{-\theta} - 1)^\delta}. Its lower and upper tail dependence
#' coefficients are \eqn{2^{-1/(\theta\delta)}} and \eqn{2 - 2^{1/\delta}}, and Kendall's tau is
#' \eqn{1 - 2 / \{\delta(\theta + 2)\}}. \eqn{\delta = 1} gives the Clayton copula, and
#' \eqn{\theta \to 0} the Gumbel copula with parameter \eqn{\delta}.
#'
#' The density and h-functions follow from the generator, see \code{\link{cjoe}}, and are
#' computed on the log scale.
#'
#' @param theta Dependence parameter of the lower tail (\eqn{\theta > 0}).
#' @param delta Dependence parameter of the upper tail (\eqn{\delta \ge 1}).
#' @param rotation Rotation of the copula in degrees: 0, 90, 180 or 270, see \code{\link{dcopula}}.
#'
#' @return A copula object of class \code{bicopula}: a list with the log density \code{logc},
#'   the distribution function \code{C} and the h-functions \code{h1} and \code{h2}, each a
#'   function of \code{(u, v)}.
#'
#' @seealso [cclayton()], [cgumbel()], [dcopula()]
#'
#' @references
#' Joe, H. and Hu, T. (1996) Multivariate distributions from mixtures of max-infinitely
#' divisible distributions. Journal of Multivariate Analysis, 57, 240-265,
#' doi:10.1006/jmva.1996.0032.
#'
#' Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC, Boca Raton,
#' doi:10.1201/b17116.
#'
#' @export
#'
#' @examples
#' cop <- cbb1(0.5, 1.5)
#' cop
#'
#' # two counts
#' y1 <- c(0, 2, 5); y2 <- c(1, 3, 4)
#' dcopula_custom(dpois(y1, 2, log = TRUE), dpois(y2, 3, log = TRUE), ppois(y1, 2), ppois(y2, 3),
#'         copula = cbb1(0.5, 1.5), discrete = TRUE, log = TRUE)
cbb1 <- function(theta, delta, rotation = 0) {
  # with x = u^-theta - 1, y = v^-theta - 1, S = x^delta + y^delta and T = S^(1 / delta):
  # C = (1 + T)^(-1 / theta)
  lx <- function(u) -theta * log(u) + log1mexp(-theta * log(u)) # log x
  lsum <- function(u, v) logspace_add(delta * lx(u), delta * lx(v)) # log S
  # c = (1 + T)^(-1 / theta - 2) S^(1 / delta - 2) (theta (delta - 1) + (theta delta + 1) T)
  #     (x y)^(delta - 1) (u v)^(-theta - 1)
  logc <- function(u, v) {
    lS <- lsum(u, v); lT <- lS / delta
    -(1 / theta + 2) * logspace_add(0 * lT, lT) + (1 / delta - 2) * lS + (delta - 1) * (lx(u) + lx(v)) -
      (theta + 1) * (log(u) + log(v)) + lT + log(theta * delta + 1 + theta * (delta - 1) * exp(-lT))
  }
  C <- function(u, v) {
    lT <- lsum(u, v) / delta
    exp(-logspace_add(0 * lT, lT) / theta)
  }
  h1 <- function(u, v) { # (1 + T)^(-1 / theta - 1) S^(1 / delta - 1) x^(delta - 1) u^(-theta - 1)
    lS <- lsum(u, v); lT <- lS / delta
    exp(-(1 / theta + 1) * logspace_add(0 * lT, lT) + (1 / delta - 1) * lS + (delta - 1) * lx(u) -
          (theta + 1) * log(u))
  }
  new_archimedean("BB1", list(theta = theta, delta = delta), logc, C, h1, rotation)
}

#' BB6 copula constructor
#'
#' Constructs the BB6 (Joe-Gumbel) copula, a two-parameter Archimedean copula with upper tail
#' dependence, for use with \code{\link{dcopula}}.
#'
#' The BB6 copula has distribution function
#' \deqn{C(u, v) = 1 - \left(1 - \exp\left[-\left\{(-\log(1 - \bar u^\theta))^\delta +
#' (-\log(1 - \bar v^\theta))^\delta\right\}^{1/\delta}\right]\right)^{1/\theta},
#' \quad \theta \ge 1, \ \delta \ge 1,}
#' with \eqn{\bar u = 1 - u}, \eqn{\bar v = 1 - v}, and generator
#' \eqn{\varphi(t) = [-\log\{1 - (1 - t)^\theta\}]^\delta}. Its upper tail dependence
#' coefficient is \eqn{2 - 2^{1/(\theta\delta)}}. \eqn{\theta = 1} gives the Gumbel copula with
#' parameter \eqn{\delta}, and \eqn{\delta = 1} the Joe copula with parameter \eqn{\theta}.
#'
#' The density and h-functions follow from the generator, see \code{\link{cjoe}}, and are
#' computed on the log scale.
#'
#' @param theta Dependence parameter (\eqn{\theta \ge 1}).
#' @param delta Dependence parameter (\eqn{\delta \ge 1}).
#' @param rotation Rotation of the copula in degrees: 0, 90, 180 or 270, see \code{\link{dcopula}}.
#'
#' @return A copula object of class \code{bicopula}: a list with the log density \code{logc},
#'   the distribution function \code{C} and the h-functions \code{h1} and \code{h2}, each a
#'   function of \code{(u, v)}.
#'
#' @seealso [cjoe()], [cgumbel()], [dcopula()]
#'
#' @references
#' Joe, H. and Hu, T. (1996) Multivariate distributions from mixtures of max-infinitely
#' divisible distributions. Journal of Multivariate Analysis, 57, 240-265,
#' doi:10.1006/jmva.1996.0032.
#'
#' Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC, Boca Raton,
#' doi:10.1201/b17116.
#'
#' @export
#'
#' @examples
#' cop <- cbb6(1.5, 1.2)
#' cop$C(0.9, 0.95)
cbb6 <- function(theta, delta, rotation = 0) {
  # with m = -log(1 - (1 - u)^theta), n likewise for v and M = (m^delta + n^delta)^(1 / delta):
  # C = 1 - (1 - e^-M)^(1 / theta)
  lm <- function(u) log_neglog1mexp(-theta * log1p(-u)) # log m
  lbig <- function(u, v) logspace_add(delta * lm(u), delta * lm(v)) / delta # log M
  # c = (1 - e^-M)^(1 / theta - 1) e^-M (m n)^(delta - 1) M^(1 - 2 delta) e^(m + n) ((1 - u) (1 - v))^(theta - 1)
  #     (theta (delta - 1) + theta M + (theta - 1) M / (e^M - 1))
  logc <- function(u, v) {
    l_m <- lm(u); l_n <- lm(v); lM <- lbig(u, v); M <- exp(lM)
    lw <- log1mexp_exp(lM) # log(1 - e^-M), finite also where M underflows
    (1 / theta - 1) * lw - M + (delta - 1) * (l_m + l_n) - (2 * delta - 1) * lM + exp(l_m) + exp(l_n) +
      (theta - 1) * (log1p(-u) + log1p(-v)) +
      log(theta * (delta - 1) + theta * M + (theta - 1) * exp(lM - M - lw))
  }
  C <- function(u, v) -expm1(log1mexp_exp(lbig(u, v)) / theta)
  # h1 = (1 - e^-M)^(1 / theta - 1) e^(m - M) (m / M)^(delta - 1) (1 - u)^(theta - 1)
  h1 <- function(u, v) {
    l_m <- lm(u); lM <- lbig(u, v)
    exp((1 / theta - 1) * log1mexp_exp(lM) - exp(lM) + exp(l_m) + (delta - 1) * (l_m - lM) +
          (theta - 1) * log1p(-u))
  }
  new_archimedean("BB6", list(theta = theta, delta = delta), logc, C, h1, rotation)
}

#' BB7 copula constructor
#'
#' Constructs the BB7 (Joe-Clayton) copula, a two-parameter Archimedean copula with lower and
#' upper tail dependence, for use with \code{\link{dcopula}}.
#'
#' The BB7 copula has distribution function
#' \deqn{C(u, v) = 1 - \left(1 - \left[(1 - \bar u^\theta)^{-\delta} +
#' (1 - \bar v^\theta)^{-\delta} - 1\right]^{-1/\delta}\right)^{1/\theta},
#' \quad \theta \ge 1, \ \delta > 0,}
#' with \eqn{\bar u = 1 - u}, \eqn{\bar v = 1 - v}, and generator
#' \eqn{\varphi(t) = \{1 - (1 - t)^\theta\}^{-\delta} - 1}. Its lower and upper tail dependence
#' coefficients are \eqn{2^{-1/\delta}} and \eqn{2 - 2^{1/\theta}}. \eqn{\theta = 1} gives the
#' Clayton copula with parameter \eqn{\delta}, and \eqn{\delta \to 0} the Joe copula with
#' parameter \eqn{\theta}.
#'
#' The density and h-functions follow from the generator, see \code{\link{cjoe}}, and are
#' computed on the log scale.
#'
#' @param theta Dependence parameter of the upper tail (\eqn{\theta \ge 1}).
#' @param delta Dependence parameter of the lower tail (\eqn{\delta > 0}).
#' @param rotation Rotation of the copula in degrees: 0, 90, 180 or 270, see \code{\link{dcopula}}.
#'
#' @return A copula object of class \code{bicopula}: a list with the log density \code{logc},
#'   the distribution function \code{C} and the h-functions \code{h1} and \code{h2}, each a
#'   function of \code{(u, v)}.
#'
#' @seealso [cjoe()], [cclayton()], [dcopula()]
#'
#' @references
#' Joe, H. and Hu, T. (1996) Multivariate distributions from mixtures of max-infinitely
#' divisible distributions. Journal of Multivariate Analysis, 57, 240-265,
#' doi:10.1006/jmva.1996.0032.
#'
#' Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC, Boca Raton,
#' doi:10.1201/b17116.
#'
#' @export
#'
#' @examples
#' cop <- cbb7(1.5, 0.8)
#' cop$C(c(0.05, 0.95), c(0.1, 0.9))
cbb7 <- function(theta, delta, rotation = 0) {
  # with p = 1 - (1 - u)^theta, x = p^-delta - 1, y likewise for v and S = x + y:
  # C = 1 - q^(1 / theta) with q = 1 - (1 + S)^(-1 / delta)
  lp <- function(u) log1mexp(-theta * log1p(-u)) # log p
  lx <- function(u) {
    # x = e^z - 1 with z = -delta log p, so log x = z + log(1 - e^-z); the second term is computed
    # from log z, which stays finite where (1 - u)^theta underflows (theta above about 20, u near 1)
    lz <- log(delta) + log_neglog1mexp(-theta * log1p(-u))
    -delta * lp(u) + log1mexp_exp(lz)
  }
  parts <- function(u, v) { # L = log(1 + S) and lq = log q
    lS <- logspace_add(lx(u), lx(v))
    L <- logspace_add(0 * lS, lS)
    # log L, equal to log S for log S < -40, where S may underflow (lS first once, see log1mexp_exp())
    lL <- log(logspace_add(0 * lS, pmax.ad(lS, -40))) + (pmin.ad(-40, lS) + 40)
    list(L = L, lq = log1mexp_exp(lL - log(delta)))
  }
  # c = q^(1 / theta - 2) (1 + S)^(-1 / delta - 2) (p_u p_v)^(-delta - 1) ((1 - u) (1 - v))^(theta - 1)
  #     (theta (delta + 1) q + (theta - 1) (1 + S)^(-1 / delta))
  logc <- function(u, v) {
    a <- parts(u, v)
    (1 / theta - 2) * a$lq - (1 / delta + 2) * a$L - (delta + 1) * (lp(u) + lp(v)) +
      (theta - 1) * (log1p(-u) + log1p(-v)) +
      log(theta * (delta + 1) * exp(a$lq) + (theta - 1) * exp(-a$L / delta))
  }
  C <- function(u, v) -expm1(parts(u, v)$lq / theta)
  h1 <- function(u, v) { # q^(1 / theta - 1) (1 + S)^(-1 / delta - 1) p_u^(-delta - 1) (1 - u)^(theta - 1)
    a <- parts(u, v)
    exp((1 / theta - 1) * a$lq - (1 / delta + 1) * a$L - (delta + 1) * lp(u) + (theta - 1) * log1p(-u))
  }
  new_archimedean("BB7", list(theta = theta, delta = delta), logc, C, h1, rotation)
}

#' BB8 copula constructor
#'
#' Constructs the BB8 (Joe-Frank) copula, a two-parameter Archimedean copula, for use with
#' \code{\link{dcopula}}.
#'
#' The BB8 copula has distribution function
#' \deqn{C(u, v) = \frac{1}{\delta}\left(1 - \left[1 - \frac{\{1 - (1 - \delta u)^\theta\}
#' \{1 - (1 - \delta v)^\theta\}}{1 - (1 - \delta)^\theta}\right]^{1/\theta}\right),
#' \quad \theta \ge 1, \ 0 < \delta \le 1,}
#' and generator \eqn{\varphi(t) = -\log[\{1 - (1 - \delta t)^\theta\} / \{1 - (1 - \delta)^\theta\}]}.
#' It has upper tail dependence only for \eqn{\delta = 1}, which gives the Joe copula with
#' parameter \eqn{\theta}; use \code{\link{cjoe}} for that case, as derivatives at
#' \eqn{\delta = 1} are not finite (when \eqn{\delta} is estimated, keep it below 1, e.g. with
#' \code{plogis()}). \eqn{\theta = 1} gives
#' independence.
#'
#' The density and h-functions follow from the generator, see \code{\link{cjoe}}, and are
#' computed on the log scale.
#'
#' @param theta Dependence parameter (\eqn{\theta \ge 1}).
#' @param delta Dependence parameter (\eqn{0 < \delta \le 1}).
#' @param rotation Rotation of the copula in degrees: 0, 90, 180 or 270, see \code{\link{dcopula}}.
#'
#' @return A copula object of class \code{bicopula}: a list with the log density \code{logc},
#'   the distribution function \code{C} and the h-functions \code{h1} and \code{h2}, each a
#'   function of \code{(u, v)}.
#'
#' @seealso [cjoe()], [cfrank()], [dcopula()]
#'
#' @references
#' Joe, H. (1997) Multivariate Models and Dependence Concepts. Chapman and Hall/CRC, London,
#' doi:10.1201/b13150.
#'
#' Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC, Boca Raton,
#' doi:10.1201/b17116.
#'
#' @export
#'
#' @examples
#' cop <- cbb8(3, 0.7)
#' cop$C(0.5, 0.5)
cbb8 <- function(theta, delta, rotation = 0) {
  # with q = 1 - delta u, g = 1 - q^theta, eta = 1 - (1 - delta)^theta and Z = 1 - g_u g_v / eta:
  # C = (1 - Z^(1 / theta)) / delta
  lq <- function(u) log1p(-delta * u)
  lg <- function(u) log1mexp(-theta * lq(u))
  leta <- function() log1mexp(-theta * log1p(-delta))
  # eta Z = (q_u^theta - (1 - delta)^theta) + q_v^theta g_u, a sum of two non-negative terms, and the
  # first is q_u^theta (1 - e^(-theta d)) with d = log(q_u / (1 - delta)), so nothing cancels near u = 1
  lZ <- function(u, v) {
    d <- log1p(delta * (1 - u) / (1 - delta))
    logspace_add(theta * lq(u) + log1mexp(theta * d), theta * lq(v) + lg(u)) - leta()
  }
  # c = (delta / eta) (q_u q_v)^(theta - 1) Z^(1 / theta - 2) (theta - 1 + Z)
  logc <- function(u, v) {
    l_Z <- lZ(u, v)
    log(delta) - leta() + (theta - 1) * (lq(u) + lq(v)) + (1 / theta - 2) * l_Z + log(theta - 1 + exp(l_Z))
  }
  C <- function(u, v) -expm1(log_compl(exp(lg(u) + lg(v) - leta()), lZ(u, v)) / theta) / delta
  h1 <- function(u, v) { # Z^(1 / theta - 1) g_v q_u^(theta - 1) / eta
    exp((1 / theta - 1) * lZ(u, v) + lg(v) + (theta - 1) * lq(u) - leta())
  }
  new_archimedean("BB8", list(theta = theta, delta = delta), logc, C, h1, rotation)
}
