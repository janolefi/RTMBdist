# package state: remembers whether the deprecation warning of dcopula() was given this session
.rtmbdist_state <- new.env()
.rtmbdist_state$dcopula_warned <- FALSE

#' Joint density under a bivariate copula
#'
#' Computes the joint density, probability mass function or mixed density of two observations
#' whose margins are joined by a copula. Each margin can be continuous or discrete, e.g. a step
#' length and a count, or two counts. The margins are given as margin objects made by
#' \code{\link{marg}}, so each is stated once, by its distribution and parameters.
#'
#' @param y1,y2 The observations of the first and second margin.
#' @param margin1,margin2 Margin objects from \code{\link{marg}}, e.g.
#'   \code{marg("pois", lambda = 4)}. Whether a margin is discrete is part of the margin object.
#' @param copula A copula object from one of the constructors listed below, e.g.
#'   \code{cclayton(2)}.
#' @param log Logical; if \code{TRUE}, the log joint density is returned.
#' @param ... Only for the deprecated call with densities and distribution functions, see below.
#'
#' @returns Joint density, probability or mixed density (or their logarithm), one value per
#'   observation.
#'
#' @details
#' With marginal densities or probability mass functions \eqn{f_1}, \eqn{f_2}, the joint
#' density is \eqn{f(y_1, y_2) = f_1(y_1) \, f_2(y_2) \, \bar c(y_1, y_2)}, where \eqn{\bar c} is
#' the copula density averaged over the cell of the observation: the copula density itself for
#' two continuous margins, and a difference of h-functions or of distribution functions when a
#' margin is discrete. \code{dcopula()} evaluates the margins and passes them on to
#' \code{\link{dcopula_custom}}, whose help page gives all four cases and their formulas.
#' For margins that \code{\link{marg}} cannot describe, such as mixtures, use
#' \code{\link{dcopula_custom}} directly.
#'
#' Calling \code{dcopula(d1, d2, p1, p2, copula, log, discrete)} with densities and
#' distribution functions, as in earlier versions of RTMBdist, is deprecated: it still works,
#' passes the call on to \code{\link{dcopula_custom}} and warns once per session. Such a model cannot be
#' simulated: observations marked with \code{OBS()} would be drawn independently by the
#' marginal d-functions.
#'
#' @section Simulation:
#' In an RTMB model, observations marked with \code{OBS()} are simulated by the model object's
#' \code{simulate()}, e.g. for a parametric bootstrap or to check a model. \code{dcopula()} draws
#' both observations jointly, or one given the other if only one is marked, so the simulated
#' data have the copula's dependence. It uses conditional inversion: draw \eqn{u} and \eqn{w}
#' uniformly, solve \eqn{h_1(v \mid u) = w} for \eqn{v}, and set \eqn{y_1 = F_1^{-1}(u)},
#' \eqn{y_2 = F_2^{-1}(v)} (Joe 2014, Czado 2019). If \eqn{y_1} is observed, \eqn{u = F_1(y_1)}
#' for a continuous margin and a uniform draw between \eqn{F_1(y_1^-)} and \eqn{F_1(y_1)} for a
#' count. The h-function is inverted numerically, so every copula with h-functions can be
#' simulated, rotated or not. A continuous margin needs a quantile function
#' (\code{q<family>}); a discrete margin without one is inverted by a search over its
#' distribution function.
#'
#' @section Copula objects:
#' A copula object (class \code{bicopula}) is a list with the copula's pieces, each a function
#' of \code{(u, v)}: the log density \code{logc}, the distribution function \code{C} and the
#' h-functions \code{h1} and \code{h2}. All pieces take their arguments in the order
#' \code{(u, v)}, so \code{h1(u, v)} returns \eqn{h_1(v \mid u)} and \code{h2(u, v)} returns
#' \eqn{h_2(u \mid v)}. A piece that is not available is \code{NULL}, and
#' \code{dcopula()} stops if a case needs it. Printing a copula object shows its parameters
#' and which margins it can combine. Available constructors:
#' \itemize{
#'   \item \code{\link{cgaussian}(rho)}: Gaussian copula
#'   \item \code{\link{cstudent}(rho, df)}: t copula (slow with two discrete margins)
#'   \item \code{\link{cclayton}(theta)}: Clayton copula
#'   \item \code{\link{cgumbel}(theta)}: Gumbel copula
#'   \item \code{\link{cfrank}(theta)}: Frank copula
#'   \item \code{\link{cjoe}(theta)}: Joe copula
#'   \item \code{\link{cbb1}(theta, delta)}, \code{\link{cbb6}(theta, delta)},
#'   \code{\link{cbb7}(theta, delta)}, \code{\link{cbb8}(theta, delta)}: two-parameter
#'   Archimedean copulas, combining the Clayton, Gumbel, Joe and Frank copulas
#'   \item \code{\link{ctawn}(theta, psi1, psi2)}: asymmetric Tawn copula, not exchangeable
#'   \item \code{\link{cindep}()}: independence copula (no rotation)
#' }
#' For a circular and a linear margin, such as turning angles and step lengths, with the
#' circular margin first:
#' \itemize{
#'   \item \code{\link{cjw}(g, ...)}: Johnson-Wehrly copula with a circular binding density such
#'   as \code{\link{dvm}} or \code{\link{dwrpcauchy}} (continuous margins only)
#'   \item \code{\link{cfold}(copula)}: folds one of the copulas above into one that is
#'   symmetric in the sign of the angle
#' }
#'
#' @section Rotations:
#' Every constructor has an argument \code{rotation}, which rotates the copula counter-clockwise
#' by 0, 90, 180 or 270 degrees. Rotations by 90 and 270 degrees turn positive into negative
#' dependence, which the Clayton and Gumbel copulas cannot model otherwise; a rotation by 180
#' degrees gives the survival copula, which moves the stronger tail dependence to the other
#' tail. Following the convention of Czado (2019), for a base copula \eqn{C} the rotated
#' copulas are
#' \itemize{
#'   \item 90 degrees: \eqn{C_{90}(u, v) = v - C(1 - u, v)}
#'   \item 180 degrees: \eqn{C_{180}(u, v) = u + v - 1 + C(1 - u, 1 - v)}
#'   \item 270 degrees: \eqn{C_{270}(u, v) = u - C(u, 1 - v)}
#' }
#' with densities and h-functions
#' \itemize{
#'   \item 90 degrees: \eqn{c_{90}(u, v) = c(1 - u, v)},
#'   \eqn{h_{1,90}(v \mid u) = h_1(v \mid 1 - u)}, \eqn{h_{2,90}(u \mid v) = 1 - h_2(1 - u \mid v)}
#'   \item 180 degrees: \eqn{c_{180}(u, v) = c(1 - u, 1 - v)},
#'   \eqn{h_{1,180}(v \mid u) = 1 - h_1(1 - v \mid 1 - u)},
#'   \eqn{h_{2,180}(u \mid v) = 1 - h_2(1 - u \mid 1 - v)}
#'   \item 270 degrees: \eqn{c_{270}(u, v) = c(u, 1 - v)},
#'   \eqn{h_{1,270}(v \mid u) = 1 - h_1(1 - v \mid u)}, \eqn{h_{2,270}(u \mid v) = h_2(u \mid 1 - v)}
#' }
#'
#' @seealso [marg()] for the margins, [dcopula_custom()] for margins of your own,
#'   [dmvcopula()] for more than two margins.
#'
#' @references
#' Nelsen, R. B. (2006) An Introduction to Copulas. 2nd edition. Springer, New York,
#' doi:10.1007/0-387-28678-0.
#'
#' Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC, Boca Raton,
#' doi:10.1201/b17116.
#'
#' Czado, C. (2019) Analyzing Dependent Data with Vine Copulas. Lecture Notes in Statistics.
#' Springer, Cham, doi:10.1007/978-3-030-13785-4.
#'
#' @export
#'
#' @examples
#' # a normal margin and a Poisson count with a Clayton copula
#' y1 <- c(0.5, 1); y2 <- c(0, 3)
#' dcopula(y1, y2, marg("norm", mean = 1), marg("pois", lambda = 2), cclayton(2), log = TRUE)
#'
#' # two counts with negative dependence: a rotated Gumbel copula
#' dcopula(c(1, 4), c(0, 3), marg("pois", lambda = 3), marg("nbinom2", mu = 2, size = 1),
#'         cgumbel(1.5, rotation = 90), log = TRUE)
#'
#' # fitting and simulating an RTMB model with a normal margin and a count
#' set.seed(1)
#' dat <- list(y1 = rnorm(200, 2), y2 = rpois(200, 3))
#' nll <- function(par) {
#'   getAll(par, dat)
#'   y1 <- OBS(y1); y2 <- OBS(y2) # marked as observations, so they can be simulated
#'   -sum(dcopula(y1, y2, marg("norm", mean = mu), marg("pois", lambda = exp(loglam)),
#'                cgaussian(tanh(a)), log = TRUE))
#' }
#' obj <- MakeADFun(nll, list(mu = 0, loglam = 0, a = 0), silent = TRUE)
#' opt <- nlminb(obj$par, obj$fn, obj$gr)
#' sim <- obj$simulate(opt$par) # new y1 and y2, drawn jointly
#' head(cbind(sim$y1, sim$y2))
dcopula <- function(y1, y2, margin1, margin2, copula = cgaussian(0), log = FALSE, ...) {
  # old-style call: densities and distribution functions instead of margin objects.
  # The call is passed on as written, since dcopula_custom() has the old arguments.
  if (missing(margin1) || !inherits(margin1, "margin")) {
    if (!.rtmbdist_state$dcopula_warned) {
      warning("Calling dcopula() with densities and distribution functions is deprecated; ",
              "use dcopula_custom() for custom margins, or margin objects with dcopula().",
              call. = FALSE)
      .rtmbdist_state$dcopula_warned <- TRUE
    }
    call <- sys.call()
    call[[1]] <- dcopula_custom
    return(eval(call, parent.frame()))
  }

  # with margin objects, nothing else is expected, e.g. discrete belongs in marg()
  unused <- names(list(...))
  if (length(list(...)) > 0) {
    stop("Unused argument(s) in dcopula(): ", paste(unused, collapse = ", "),
         ". With margin objects, set discrete in marg().")
  }

  if (inherits(y1, "osa") || inherits(y2, "osa")) {
    stop("One-step-ahead residuals are not available for copula models yet.")
  }

  # in RTMB's simulate(), observations marked with OBS() are drawn instead
  sim1 <- inherits(y1, "simref"); sim2 <- inherits(y2, "simref")
  if (sim1 || sim2) return(dcopula_sim(y1, y2, margin1, margin2, copula, log, sim1, sim2))

  # evaluate the margins and join them: one code path for the likelihood
  dcopula_custom(marg_d(margin1, y1, log), marg_d(margin2, y2, log),
                 marg_p(margin1, y1), marg_p(margin2, y2),
                 copula = copula, log = log, discrete = c(margin1$discrete, margin2$discrete))
}

# count families, whose margins are discrete; any other family is taken as continuous
discrete_families <- c(
  "pois", "binom", "nbinom", "geom", "geom.ad", "hyper", # stats, RTMB and the AD geometric
  "bell", "bell2", "betabinom", "bnbinom", "bnbinom2", "combinom", "genpois", "nbinom2", "pig",
  "sichel", "skellam", "waring", "yules",
  "hbetabinom", "hbinom", "hgeom", "hnbinom", "hnbinom2", "hpois", # hurdle
  "zibetabinom", "zibinom", "zigeom", "zinbinom", "zinbinom2", "zipois", # zero-inflated
  "ztbetabinom", "ztbinom", "ztgeom", "ztnbinom", "ztnbinom2", "ztpois") # zero-truncated

#' Margin of a copula model
#'
#' Describes one margin of a copula model by the name of its distribution and its parameters,
#' for use with \code{\link{dcopula}}.
#'
#' The functions \code{d<family>}, \code{p<family>} and \code{q<family>} are looked up where
#' \code{marg()} is called, so the families of RTMB, RTMBdist and \pkg{stats} can be used,
#' and also your own, if you define e.g. \code{dmyfam(x, ..., log = FALSE)} and
#' \code{pmyfam(q, ...)}. The density (or probability mass function) and the distribution
#' function are needed for the likelihood. The quantile function is only needed to simulate
#' from a model with a continuous margin; for a discrete margin without one, quantiles are
#' found from the distribution function.
#'
#' @param family Name of the distribution without its prefix, e.g. \code{"pois"} for
#'   \code{dpois()}, \code{ppois()} and \code{qpois()}, or \code{"gamma2"}.
#' @param ... Parameters of the distribution, as for its density, e.g. \code{lambda = 4};
#'   they may be AD values and may have one value per observation.
#' @param discrete Logical: is the margin discrete? By default, \code{TRUE} for the count
#'   distributions of RTMB, RTMBdist and \pkg{stats} (e.g. \code{"pois"}, \code{"nbinom2"},
#'   \code{"zipois"}) and \code{FALSE} otherwise.
#'
#' @returns A margin object of class \code{margin}: a list with the \code{family}, the
#'   functions \code{d}, \code{p} and \code{q} (\code{NULL} if there is no quantile function),
#'   the \code{parameters} and \code{discrete}.
#'
#' @seealso [dcopula()]
#' @export
#'
#' @examples
#' marg("pois", lambda = 4)
#' marg("norm", mean = 1, sd = 2)
#' marg("gamma2", mean = 2, sd = 1)
marg <- function(family, ..., discrete = NULL) {
  env <- parent.frame() # the caller's functions, including the user's own families
  find <- function(prefix) get0(paste0(prefix, family), envir = env, mode = "function")
  d <- find("d"); p <- find("p"); q <- find("q")
  if (is.null(d)) stop("marg(): no function d", family, "() found.")
  if (is.null(p)) stop("marg(): no function p", family, "() found.")

  # named parameters must be arguments of the density, to catch typos early
  parameters <- list(...)
  arguments <- names(formals(d))
  if (!("..." %in% arguments)) {
    for (name in setdiff(names(parameters), "")) {
      if (!(name %in% arguments)) stop("d", family, "() has no argument '", name, "'.")
    }
  }

  if (is.null(discrete)) discrete <- family %in% discrete_families
  structure(list(family = family, d = d, p = p, q = q, parameters = parameters,
                 discrete = discrete),
            class = "margin")
}

#' @export
print.margin <- function(x, ...) {
  # one number per parameter, if it is one; otherwise how many or that it is an AD value
  show <- function(par) {
    if (inherits(par, "advector")) return("<AD>")
    if (length(par) == 1) return(format(par, digits = 4))
    paste0("<", length(par), " values>")
  }
  pars <- vapply(x$parameters, show, character(1))
  nm <- names(pars)
  if (is.null(nm)) nm <- rep("", length(pars)) # all parameters given by position
  labels <- ifelse(nm == "", pars, paste(nm, "=", pars))
  cat(x$family, " margin (", if (x$discrete) "discrete" else "continuous", ")",
      if (length(pars) > 0) paste0(", ", paste(labels, collapse = ", ")), "\n", sep = "")
  invisible(x)
}

# log density (or p.m.f.) of margin m at y, on the log scale if log = TRUE
marg_d <- function(m, y, log) do.call(m$d, c(list(y), m$parameters, list(log = log)))

# distribution function of margin m at y
marg_p <- function(m, y) do.call(m$p, c(list(y), m$parameters))

# Inverse of an h-function in its second argument: b with h(a, b) = w, where a is the
# conditioning variable. Bisection works for every copula and rotation, since h is
# non-decreasing in b. Only used in simulation, where all values are plain numbers.
h_inverse <- function(h, a, w) {
  eps <- .Machine$double.eps
  lower <- rep(eps, length(w)); upper <- rep(1 - eps, length(w))
  for (i in 1:60) { # 60 halvings reach the spacing of doubles
    mid <- (lower + upper) / 2
    below <- h(a, mid) < w
    lower <- ifelse(below, mid, lower)
    upper <- ifelse(below, upper, mid)
  }
  (lower + upper) / 2
}

# Quantile function of margin m at u, for simulation
marg_q <- function(m, u) {
  if (!is.null(m$q)) return(do.call(m$q, c(list(u), m$parameters)))
  if (!m$discrete) stop("Simulation needs q", m$family, "(), which does not exist.")

  # discrete margin without q: the smallest integer k with F(k) >= u.
  # F is evaluated at all observations at once, so parameters with one value per
  # observation stay aligned.
  F <- function(k) marg_p(m, k)
  upper <- rep(0, length(u)); lower <- rep(-1, length(u))
  Fupper <- F(upper)
  repeat { # double the bracket upwards until F(upper) >= u ...
    low <- Fupper < u
    if (!any(low)) break
    if (any(upper[low] > 1e7)) stop("The quantile search of the ", m$family, " margin exceeded 1e7.")
    upper[low] <- 2 * upper[low] + 1
    Fnew <- F(upper)
    # rounding can keep F below a u close to 1: then u is lowered to the largest attainable F
    stuck <- low & Fnew <= Fupper
    u[stuck] <- Fnew[stuck]
    Fupper <- Fnew
  }
  for (i in 1:60) { # ... and downwards until F(lower) < u (support may be negative)
    high <- F(lower) >= u
    if (!any(high)) break
    lower[high] <- 2 * lower[high] - 1
  }
  while (any(upper - lower > 1)) { # integer bisection
    mid <- floor((lower + upper) / 2)
    up <- F(mid) >= u
    upper <- ifelse(up, mid, upper)
    lower <- ifelse(up, lower, mid)
  }
  upper
}

# Simulation by conditional inversion: draw u (or take it from an observed y1),
# then v = h1^{-1}(w | u) with w uniform, and map u, v through the margins' quantile functions.
# If only y1 is simulated, the roles are swapped, with h2. Returns 0 for each observation,
# like RTMB's own simulation of a single margin.
dcopula_sim <- function(y1, y2, m1, m2, copula, log, sim1, sim2) {
  if (!log) stop("'simref' is for *log* density evaluation only")
  copula <- as_bicopula(copula)
  if (is.null(copula$h1) || is.null(copula$h2)) {
    stop("The ", copula$family, " copula has no h-function, so it cannot be simulated.")
  }
  eps <- .Machine$double.eps
  n <- length(if (sim1) y1 else y2)
  w <- stats::runif(n)

  # u-value of an observed margin: F(y), or for a count a uniform draw within its cell (F(y-), F(y)]
  observed_u <- function(m, y) {
    p <- marg_p(m, y)
    if (m$discrete) p <- stats::runif(n, p - exp(marg_d(m, y, log = TRUE)), p)
    clamp(p, eps, 1 - eps)
  }

  if (sim1 && sim2) {
    u <- stats::runif(n)
    v <- h_inverse(copula$h1, u, w)
  } else if (sim2) {
    u <- observed_u(m1, y1)
    v <- h_inverse(copula$h1, u, w)
  } else {
    v <- observed_u(m2, y2)
    u <- h_inverse(function(a, b) copula$h2(b, a), v, w) # h2(u, v) = w, solved for u
  }

  if (sim1) y1[] <- marg_q(m1, u)
  if (sim2) y2[] <- marg_q(m2, v)
  rep(0, n)
}
