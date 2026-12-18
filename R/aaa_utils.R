# getting OSA residual and simulation functions from RTMB (not exported)
dGenericOSA <- get("dGenericOSA", envir = asNamespace("RTMB"), inherits = FALSE)
dGenericSim <- get("dGenericSim", envir = asNamespace("RTMB"), inherits = FALSE)

# getting ad_context from RTMB (not exported)
ad_context <- get("ad_context", envir = asNamespace("RTMB"), inherits = FALSE)

# getting the values of advectors at tape time from RTMB (not exported)
getValues <- get("getValues", envir = asNamespace("RTMB"), inherits = FALSE)
value_of <- function(x) if (inherits(x, "advector")) getValues(x) else x

#' AD-compatible error function and complementary error function
#'
#' @param x vector of evaluation points
#'
#' @returns \code{erf(x)} returns the error function and \code{erfc(x)} returns the complementary error function.
#'
#' @examples
#' erf(1)
#' erfc(1)
#' @name erf
NULL
#' @rdname erf
#' @export
#' @importFrom RTMB pnorm
erf <- function(x) {
  2 * RTMB::pnorm(x * sqrt(2)) - 1 # + eps
}
#' @rdname erf
#' @export
erfc <- function(x) {
  1 - erf(x) # + eps
}

#' Lambert W function (principal branch)
#'
#' Solves \eqn{W(x) e^{W(x)} = x} for the principal branch \eqn{W_0}.
#'
#' @param x vector of evaluation points, \eqn{x \ge -1/e}.
#'
#' @details
#' This implementation allows for automatic differentiation with \code{RTMB}.
#'
#' The value is obtained by Halley iteration, which converges to machine
#' precision in a handful of steps over the whole domain. For AD, a fixed
#' number of steps is taped, through which derivatives of every order are
#' available; in particular the third-order derivatives that the gradient of a
#' Laplace approximation requires. Each element is taped separately, so sparsity
#' of the Hessian is preserved.
#'
#' The principal branch is defined for \eqn{x \ge -1/e}, with
#' \eqn{W_0(-1/e) = -1} and \eqn{W_0(x) \ge -1} throughout. Values below
#' \eqn{-1/e} return \code{NaN}, with a warning outside of AD. The derivative is
#' infinite at the branch point \eqn{x = -1/e}, and the result is \code{NaN}
#' there during AD.
#'
#' @returns The principal branch of the Lambert W function evaluated at \code{x}.
#' @export
#'
#' @examples
#' lambertW(exp(1)) # 1
#' lambertW(0) # 0
#' x <- c(0.5, 1, 10, 1000)
#' lambertW(x) * exp(lambertW(x)) - x # ~ 0
lambertW <- function(x) {
  if (inherits(x, "advector")) return(lambertW.ad(x))
  lambertW.num(x)
}

# Double-precision principal branch, by Halley iteration. Vectorised, and free
# of NaN warnings: each initial-guess branch is only ever evaluated on the
# subset of x it is valid for.
lambertW.num <- function(x) {
  x <- as.numeric(x)
  if (any(x < -exp(-1), na.rm = TRUE))
    warning("lambertW: x < -1/e is outside the principal branch")

  y <- rep(NaN, length(x))
  ok <- !is.na(x) & x >= -exp(-1)
  xo <- x[ok]

  # Initial guess, by regime. Each branch is only ever evaluated on the subset
  # it is valid for, so no NaNs are produced along the way.
  yo <- xo / (1 + xo)
  near <- xo < -0.3 # branch point: series in p = sqrt(2 (e x + 1))
  p <- sqrt(2 * pmax(exp(1) * xo[near] + 1, 0))
  yo[near] <- -1 + p - p^2 / 3 + 11 * p^3 / 72
  hi <- xo > 1 # asymptotic W(x) ~ log(x) - log(log(x))
  yo[hi] <- log(xo[hi]) - log(log1p(xo[hi]))

  # Halley. Converges in ~3 steps; 12 leaves a wide margin near the branch
  # point, where convergence is slowest and the denominator vanishes.
  for (i in 1:12) {
    e <- exp(yo)
    f <- yo * e - xo
    step <- f / (e * (yo + 1) - (yo + 2) * f / (2 * yo + 2))
    step[!is.finite(step)] <- 0
    yo <- pmax(yo - step, -1) # the principal branch never goes below -1
  }
  y[ok] <- yo
  y
}

# AD version for a single x: Halley iteration on the tape, with a fixed number of steps.
# Four steps give machine precision for the value and the first three derivatives. This is
# not an ADjoint() of the whole vector, because there every output depends on every input,
# which makes sparse Hessians dense.
lambertW_body <- function(x) {
  # Initial guess: the series at the branch point for x < 0, and a global approximation
  # otherwise. Each is evaluated at 0 where it is not used.
  neg <- smaller(x, 0)
  xneg <- neg * x
  xpos <- (1 - neg) * x
  p <- sqrt(2 * (exp(1) * xneg + 1)) # NaN for x < -1/e
  L <- log1p(xpos)
  y <- neg * (-1 + p - p^2 / 3 + 11 * p^3 / 72) +
    (1 - neg) * L * (1 - log1p(L) / (2 + L))

  for (i in 1:4) {
    e <- exp(y)
    f <- y * e - x
    y <- y - f / (e * (y + 1) - (y + 2) * f / (2 * y + 2))
  }
  y
}
lambertW.ad <- RTMB::Vectorize(lambertW_body)

#' Smooth approximation to the absolute value function
#'
#' @param x vector of evaluation points
#' @param epsilon smoothing constant
#'
#' @details
#' We approximate the absolute value here as
#' \deqn{\vert x \vert \approx \sqrt{x^2 + \epsilon}}
#'
#' @returns Smooth absolute value of \code{x}.
#' @export
#'
#' @examples
#' abs(0)
#' abs_smooth(0, 1e-4)
abs_smooth <- function(x, epsilon = 1e-6) {
  sqrt(x^2 + epsilon)
}

## AD pmin/pmax helpers that work for both ad and numeric.
# RTMB's Vectorize() tapes min() once and maps it over the elements in C++, which is much
# faster to tape than an R loop over the elements.
min_vec <- RTMB::Vectorize(function(x, y) min(x, y))
max_vec <- RTMB::Vectorize(function(x, y) max(x, y))

pmin.ad <- function(x, y) {
  if (inherits(x, "advector") || inherits(y, "advector")) return(min_vec(x, y))
  pmin(x, y)
}
pmax.ad <- function(x, y) {
  if (inherits(x, "advector") || inherits(y, "advector")) return(max_vec(x, y))
  pmax(x, y)
}

# x limited to [lower, upper], also for AD variables (at a tie the derivative is passed to x)
clamp <- function(x, lower, upper) pmin.ad(pmax.ad(x, lower), upper)

## AD-indicator constructors
# 1 if x == 0, 0 otherwise
iszero <- function(x) {
  if(inherits(x, c("advector", "osa", "simref"))) {
    return(iszero.ad(x))
  } else {
    return(as.numeric(x == 0))
  }
}

# Written with sign() rather than as an ADjoint() of the whole vector, because in an
# ADjoint() every output depends on every input, which makes sparse Hessians dense.
# During taping sign(0) is 1, so this is 1 only if both x >= 0 and -x >= 0.
iszero.ad <- function(x) ispos(x) * ispos(-x)
# 1 if x != 0, 0 otherwise
isnonzero <- function(x) {
  1 - iszero(x)
}
# 1 if x => 0, 0 otherwise
ispos <- function(x) {
  s <- sign(x)
  0.5 * (s + abs(s))
}
# 1 if x < 0, 0 otherwise
isneg <- function(x) {
  s <- sign(x)
  - 0.5 * (s - abs(s))
}
# 1 if x > 0, 0 otherwise
ispos_strict <- function(x) {
  ispos(x) * isnonzero(x)
}
# 1 if x < val, 0 otherwise
smaller <- function(x, val) {
  s <- sign(x - val)
  0.5 * (abs(s) - s)
}
# 1 if x > val, 0 otherwise
greater <- function(x, val) {
  s <- sign(val - x)
  0.5 * (abs(s) - s)
}
# turns +/-Inf into largest finite value
as.finite <- function(x) {
  x <- pmin.ad(x, .Machine$double.xmax)
  x <- pmax.ad(x, -.Machine$double.xmax)
  return(x)
}
as.finite.neg <- function(x) {
  pmax.ad(x, -.Machine$double.xmax)
}


## Logarithm of zero-inflated density/ pmf
# x == 0: p0
# x > 0: (1-p0) * pdf(x)
log_zi <- function(x, logdens, zeroprob) {
  logdens <- as.finite(logdens) # turn +/- Inf into finite
  logdens <- RTMB::logspace_add(
    log(iszero(x)) + log(zeroprob),
    log(isnonzero(x)) + log1p(-zeroprob) + logdens
  )
}
# hurdle (zero-altered): the zeros are a free parameter and the positives follow
# the zero-truncated base distribution. p0 is P(X = 0) under the base distribution.
# x == 0: zeroprob
# x > 0: (1 - zeroprob) * pmf(x) / (1 - p0)
log_hurdle <- function(x, logdens, p0, zeroprob) {
  RTMB::logspace_add(
    log(iszero(x)) + log(zeroprob),
    log(ispos_strict(x)) + log1p(-zeroprob) + logdens - log1p(-p0)
  )
}
# x == 0: p0 + pmf(0)
# x > 0: (1-p0) * pmf(x)
log_zi_discrete <- function(x, logdens, zeroprob) {
  RTMB::logspace_add(
    log(iszero(x)) + log(zeroprob),
    log1p(-zeroprob) + logdens
    )
}
# log Beta function
lbeta.ad <- function(a, b) {
  # lgamma(a) + lgamma(b) - lgamma(a + b)
  lbeta(a,b)
}

# Log multivariate gamma, AD-friendly
lmultigamma <- function(a, p) {
  # Only check bounds if not in AD context
  if (!ad_context()) {
    if (a <= (p - 1) / 2) stop("a must be greater than (p - 1) / 2")
  }
  sum(lgamma(a + (1 - 1:p)/2))
}

# Inverse Box-Cox transformation shared by the BCCG, BCT and BCPE quantile
# functions: maps z on the standardised scale back to the response scale.
# At nu = 0 the first branch evaluates to 1^Inf = 1, so ifelse() stays finite.
inv_boxcox <- function(mu, sigma, nu, z) {
  ifelse(nu != 0, mu * (nu * sigma * z + 1)^(1 / nu), mu * exp(sigma * z))
}

# log(1 + u) / u, the ratio the generalised extreme value, generalised Pareto
# and related families need in order to write -log(1 + xi z) / xi as a single
# expression that stays finite at xi = 0 (where it equals 1).
#
# Writing it as a branch on iszero(xi) would give a zero derivative with respect
# to xi at xi = 0, which is exactly the value people start an optimiser at. Here
# the small-u branch is a Taylor series, so the derivative at u = 0 is the true
# one. Neither branch is ever singular: away from zero, usafe is u; near zero,
# usafe is u + 1, so the division is by a number close to 1 rather than close to
# 0. Multiplying that finite value by the zero weight gives 0 rather than NaN.
log1p_over_x <- function(u) {
  small <- smaller(abs(u), 1e-2) # zero derivative, so it only selects a branch
  usafe <- u + small

  series <- 1 - u * (1/2 - u * (1/3 - u * (1/4 - u * (1/5 -
              u * (1/6 - u * (1/7 - u / 8))))))

  (1 - small) * (log1p(usafe) / usafe) + small * series
}

reggamma <- function(s, x) {
  if (ad_context()) {
    # RTMB's pgamma errors when lower.tail is passed inside an AD context, so
    # the upper tail is formed by complement there; outside AD the direct
    # upper-tail evaluation is kept because it is accurate far into the tail
    return(1 - pgamma_ad(x, s))
  }

  pgamma(x, shape = s, scale = 1, lower.tail = FALSE)
}

# CDF evaluated at a truncation bound, for the truncated families. The bound may
# be infinite, and then the value of the CDF is the constant 0 or 1 -- but the
# chain rule does not know that: differentiating F((b - mu) / sigma) at
# b = Inf multiplies a density that is zero by a derivative that is infinite,
# so the value comes out right while the gradient comes out NaN. Infinite
# bounds are therefore replaced by their limit, which carries no derivative at
# all. `cdf` is the CDF as a function of the bound alone, with the parameters
# already closed over.
cdf_at_bound <- function(bound, cdf) {
  if (inherits(bound, "advector")) return(cdf(bound))

  b <- as.numeric(bound)
  finite <- is.finite(b)
  if (all(finite)) return(cdf(bound))

  limit <- as.numeric(b > 0) # 1 at +Inf, 0 at -Inf
  if (!any(finite)) return(limit)

  # mixed bounds: the infinite entries are evaluated at a dummy value and then
  # weighted out, so that no infinity ever enters the tape
  keep <- as.numeric(finite)
  b[!finite] <- 0

  keep * cdf(b) + (1 - keep) * limit
}

# Generate helpful error message if user wrote likeliood in wrong order to simulate
simulation_check <- function(args, exclude = c("x", "log")) {
  args <- args[setdiff(names(args), exclude)]
  if (any(vapply(args, function(a) inherits(a, "simref"), logical(1)))) {
    stop(
      "Automatic simulation requires the likelihood to follow the model hierarchy: random effects first, then data given those random effects."
    )
  }
}

# Angle a wrapped onto [-pi, pi). floor() is re-evaluated with the tape, unlike %%
wrap_angle <- function(a) a - 2 * pi * floor((a + pi) / (2 * pi))

# Distribution function of a circular distribution that is symmetric about mu, given
# F0(u), the probability of an angle in [mu - pi, mu + u) for u in [-pi, pi). As in
# pwrpcauchy, the circle is cut at mu - pi, or at `from` if that is given.
pcircular <- function(F0, q, mu, from, lower.tail, log.p) {
  if (is.null(from)) {
    if (!lower.tail) q <- 2 * mu - q # by symmetry, P(X > q) = P(X < 2 mu - q)
    p <- F0(wrap_angle(q - mu))
  } else {
    p <- F0(wrap_angle(q - mu)) - F0(wrap_angle(from - mu))
    p <- p - floor(p) # (F(q) - F(from)) mod 1
    if (!lower.tail) p <- 1 - p
  }
  if (log.p) p <- log(p)
  p
}
