# Archimedean copulas C(u, v) = psi(phi(u) + phi(v)), built from their generator phi

# log(1 - e^-a) for a > 0 (Maechler 2012): log(-expm1(-a)) is accurate for a <= log 2 and
# log1p(-exp(-a)) above; pmin/pmax pick the accurate one without branching on AD values.
# The bracket is exactly zero for a > log 2, so the tiny log1p() term is not lost to rounding.
# At a tie, pmin.ad / pmax.ad pass the derivative to their first argument, so a comes first in
# only one of the two calls (otherwise the derivative is doubled at a = log 2, e.g. at u = 0.5)
log1mexp <- function(a) {
  log1p(-exp(-pmax.ad(a, log(2)))) + (log(-expm1(-pmin.ad(log(2), a))) - log(0.5))
}

# log(1 - exp(-e^l)), i.e. log1mexp(e^l); for l < -40 it equals l to double precision, which
# keeps it finite where e^l underflows. The bracket is exactly zero for l >= -40
log1mexp_exp <- function(l) log1mexp(exp(pmax.ad(l, -40))) + (pmin.ad(-40, l) + 40) # l first once, see log1mexp()

# log(-log(1 - e^-a)) for a > 0; above a = 40, -log(1 - e^-a) equals e^-a to double precision,
# which keeps the result finite where e^-a underflows
log_neglog1mexp <- function(a) log(-log1mexp(pmin.ad(a, 40))) + 40 - pmax.ad(40, a) # a first once, see log1mexp()

# An Archimedean copula object from four functions on the log scale: lphi(lt) = log phi(t),
# ldphi(lt) = log(-phi'(t)) and ld2phi(lt) = log phi''(t), each of lt = log t, and
# lpsi(ls) = log psi(s) of ls = log s, where psi is the inverse of phi
new_archimedean <- function(family, parameters, lphi, ldphi, ld2phi, lpsi) {
  lC <- function(u, v) lpsi(logspace_add(lphi(log(u)), lphi(log(v)))) # log C
  # phi(C) = phi(u) + phi(v), differentiated in u: h1 = phi'(u) / phi'(C)
  h1 <- function(u, v) exp(ldphi(log(u)) - ldphi(lC(u, v)))
  new_bicopula(family, parameters,
    logc = function(u, v) {
      l <- lC(u, v)
      ld2phi(l) + ldphi(log(u)) + ldphi(log(v)) - 3 * ldphi(l) # c = -phi''(C) phi'(u) phi'(v) / phi'(C)^3
    },
    C = function(u, v) exp(lC(u, v)),
    h1 = h1,
    h2 = function(u, v) h1(v, u)) # Archimedean copulas are exchangeable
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
  # with w = (1 - t)^theta, the generator is phi(t) = -log(1 - w)
  lw <- function(lt) theta * log1mexp(-lt) # log w, from log(1 - t) = log1mexp(-log t)
  cop <- new_archimedean("Joe", list(theta = theta),
    lphi = function(lt) log_neglog1mexp(-lw(lt)),
    # -phi'(t) = theta (1 - t)^(theta - 1) / (1 - w)
    ldphi = function(lt) log(theta) + (theta - 1) * log1mexp(-lt) - log1mexp(-lw(lt)),
    # phi''(t) = theta (1 - t)^(theta - 2) (theta - 1 + w) / (1 - w)^2
    ld2phi = function(lt) {
      log(theta) + (theta - 2) * log1mexp(-lt) + log(theta - 1 + exp(lw(lt))) - 2 * log1mexp(-lw(lt))
    },
    # psi(s) = 1 - (1 - e^-s)^(1 / theta)
    lpsi = function(ls) log1mexp(-log1mexp_exp(ls) / theta))
  rotate_bicopula(cop, rotation)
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
  # with z = -theta log t, the generator is phi(t) = (t^-theta - 1)^delta = (e^z - 1)^delta
  lx <- function(lt) -theta * lt + log1mexp(-theta * lt) # log(e^z - 1) = z + log(1 - e^-z)
  cop <- new_archimedean("BB1", list(theta = theta, delta = delta),
    lphi = function(lt) delta * lx(lt),
    # -phi'(t) = delta theta (t^-theta - 1)^(delta - 1) t^(-theta - 1)
    ldphi = function(lt) log(delta * theta) + (delta - 1) * lx(lt) - (theta + 1) * lt,
    # phi''(t) = delta theta t^(-theta - 2) (t^-theta - 1)^(delta - 2) B with
    # B = (delta - 1) theta t^-theta + (theta + 1)(t^-theta - 1) = e^z ((delta - 1) theta + (theta + 1)(1 - e^-z)),
    # a sum of two non-negative terms
    ld2phi = function(lt) {
      z <- -theta * lt
      log(delta * theta) - (theta + 2) * lt + (delta - 2) * lx(lt) +
        z + log((delta - 1) * theta - (theta + 1) * expm1(-z))
    },
    # psi(s) = (1 + s^(1 / delta))^(-1 / theta)
    lpsi = function(ls) -logspace_add(0 * ls, ls / delta) / theta)
  rotate_bicopula(cop, rotation)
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
  # with w = (1 - t)^theta and m = -log(1 - w), the generator is phi(t) = m^delta
  lub <- function(lt) log1mexp(-lt)              # log(1 - t)
  lw <- function(lt) theta * lub(lt)             # log w
  lm <- function(lt) log_neglog1mexp(-lw(lt))    # log m
  cop <- new_archimedean("BB6", list(theta = theta, delta = delta),
    lphi = function(lt) delta * lm(lt),
    # -phi'(t) = delta m^(delta - 1) theta (1 - t)^(theta - 1) / (1 - w)
    ldphi = function(lt) {
      log(delta * theta) + (delta - 1) * lm(lt) + (theta - 1) * lub(lt) - log1mexp(-lw(lt))
    },
    # phi''(t) = delta theta m^(delta - 2) (1 - t)^(theta - 2) / (1 - w)^2 B with
    # B = (delta - 1) theta w + m (theta - 1 + w) = w ((delta - 1) theta + (m / w)(theta - 1 + w))
    ld2phi = function(lt) {
      l_w <- lw(lt); l_m <- lm(lt)
      log(delta * theta) + (delta - 2) * l_m + (theta - 2) * lub(lt) - 2 * log1mexp(-l_w) +
        l_w + log((delta - 1) * theta + exp(l_m - l_w) * (theta - 1 + exp(l_w)))
    },
    # psi(s) = 1 - (1 - exp(-s^(1 / delta)))^(1 / theta), the Joe inverse generator at s^(1 / delta)
    lpsi = function(ls) log1mexp(-log1mexp_exp(ls / delta) / theta))
  rotate_bicopula(cop, rotation)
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
  # with w = (1 - t)^theta, the generator is phi(t) = (1 - w)^-delta - 1
  lub <- function(lt) log1mexp(-lt)            # log(1 - t)
  lw <- function(lt) theta * lub(lt)           # log w
  l1w <- function(lt) log1mexp(-lw(lt))        # log(1 - w)
  cop <- new_archimedean("BB7", list(theta = theta, delta = delta),
    lphi = function(lt) {
      # phi = e^y - 1 with y = -delta log(1 - w), so log phi = y + log(1 - e^-y); the second term is
      # computed from log y, which stays finite where w underflows (theta above about 20, t near 1)
      ly <- log(delta) + log_neglog1mexp(-lw(lt))
      -delta * l1w(lt) + log1mexp_exp(ly)
    },
    # -phi'(t) = delta theta (1 - t)^(theta - 1) (1 - w)^(-delta - 1)
    ldphi = function(lt) log(delta * theta) + (theta - 1) * lub(lt) - (delta + 1) * l1w(lt),
    # phi''(t) = delta theta (1 - t)^(theta - 2) (1 - w)^(-delta - 2) (theta - 1 + (delta theta + 1) w)
    ld2phi = function(lt) {
      log(delta * theta) + (theta - 2) * lub(lt) - (delta + 2) * l1w(lt) +
        log(theta - 1 + (delta * theta + 1) * exp(lw(lt)))
    },
    # psi(s) = 1 - (1 - (1 + s)^(-1 / delta))^(1 / theta)
    lpsi = function(ls) {
      # log(log(1 + s)), equal to log s for log s < -40, where s may underflow (l first once, see log1mexp())
      ll1p <- log(logspace_add(0 * ls, pmax.ad(ls, -40))) + (pmin.ad(-40, ls) + 40)
      lw_s <- log1mexp_exp(ll1p - log(delta)) # log(1 - (1 + s)^(-1 / delta))
      log1mexp(-lw_s / theta)
    })
  rotate_bicopula(cop, rotation)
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
  # with w = (1 - delta t)^theta and eta = 1 - (1 - delta)^theta, the generator is
  # phi(t) = log(eta) - log(1 - w)
  l_w1 <- theta * log1p(-delta)                           # log (1 - delta)^theta = log(1 - eta)
  lq <- function(lt) log1mexp(-(log(delta) + lt))         # log(1 - delta t)
  l1w <- function(lt) log1mexp(-theta * lq(lt))           # log(1 - w)
  cop <- new_archimedean("BB8", list(theta = theta, delta = delta),
    # phi = log(1 + r) with r = (w - (1 - delta)^theta) / (1 - w); the difference in r is
    # w (1 - exp(-theta d)) with d = log((1 - delta t) / (1 - delta)) = log(1 + delta (1 - t) / (1 - delta)),
    # which avoids the cancellation of log(eta) - log(1 - w) for t near 1
    lphi = function(lt) {
      d <- log1p(delta * exp(log1mexp(-lt)) / (1 - delta))
      lr <- theta * lq(lt) + log1mexp(theta * d) - l1w(lt) # log r
      log(logspace_add(0 * lr, lr))
    },
    # -phi'(t) = delta theta (1 - delta t)^(theta - 1) / (1 - w)
    ldphi = function(lt) log(delta * theta) + (theta - 1) * lq(lt) - l1w(lt),
    # phi''(t) = delta^2 theta (1 - delta t)^(theta - 2) (theta - 1 + w) / (1 - w)^2
    ld2phi = function(lt) {
      2 * log(delta) + log(theta) + (theta - 2) * lq(lt) +
        log(theta - 1 + exp(theta * lq(lt))) - 2 * l1w(lt)
    },
    # psi(s) = (1 - (1 - eta e^-s)^(1 / theta)) / delta, with 1 - eta e^-s = 1 - e^-(s - log eta);
    # log eta = log1mexp(-log (1 - delta)^theta) is accurate both for eta near 0 (small delta)
    # and for eta near 1 (delta near 1), where eta itself could not be stored accurately
    lpsi = function(ls) {
      l_q <- log1mexp(exp(ls) - log1mexp(-l_w1)) / theta # log(1 - eta e^-s)^(1 / theta)
      log1mexp(-l_q) - log(delta)
    })
  rotate_bicopula(cop, rotation)
}
