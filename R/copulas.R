#' Joint density under a bivariate copula
#'
#' Computes the joint density, probability mass function or mixed density of two margins
#' joined by a copula. Each margin can be continuous or discrete, e.g. a step length and a
#' count, or two counts.
#'
#' @param d1,d2 Marginal densities (continuous margins) or probability mass functions
#'   (discrete margins) at the observations. If \code{log = TRUE}, supply them on the log scale,
#'   for either type of margin.
#' @param p1,p2 Marginal distribution functions \eqn{F_1(x)}, \eqn{F_2(y)} at the observations,
#'   not on the log scale.
#' @param copula A copula object from one of the constructors listed under Details, e.g.
#'   \code{cclayton(2)}. Alternatively, a function of \code{(u, v)} returning the log copula
#'   density; such a function can only be used with two continuous margins.
#' @param log Logical; if \code{TRUE}, \code{d1} and \code{d2} are on the log scale and the
#'   log joint density is returned.
#' @param discrete Logical of length 1 or 2: which margins are discrete. A single value
#'   applies to both margins, so \code{discrete = TRUE} means two discrete margins and
#'   \code{discrete = c(FALSE, TRUE)} a continuous first and a discrete second margin.
#'
#' @returns Joint density, probability or mixed density (or their logarithm), one value per
#'   observation.
#'
#' @details
#' Write \eqn{u = F_1(x)} and \eqn{v = F_2(y)} for the marginal distribution functions at the
#' observations, and \eqn{u^- = F_1(x^-)}, \eqn{v^- = F_2(y^-)} for their left limits:
#' for a count, \eqn{F(y^-) = F(y - 1) = F(y) - f(y)}; for a continuous margin,
#' \eqn{F(y^-) = F(y)}. With the copula's distribution function \eqn{C(u, v)}, its density
#' \eqn{c(u, v)} and its h-functions
#' \deqn{h_1(v \mid u) = \frac{\partial C(u, v)}{\partial u} = P(V \le v \mid U = u), \qquad
#' h_2(u \mid v) = \frac{\partial C(u, v)}{\partial v} = P(U \le u \mid V = v),}
#' the joint density is in every case
#' \deqn{f(x, y) = f_1(x) \, f_2(y) \, \bar c(x, y),}
#' where \eqn{f_1}, \eqn{f_2} are the marginal densities or probability mass functions and
#' \eqn{\bar c} is the copula density averaged over the cell of the observation:
#' \itemize{
#'   \item both continuous: \eqn{\bar c = c(u, v)}, the copula density itself;
#'   \item first continuous, second discrete:
#'   \deqn{\bar c = \frac{h_1(v \mid u) - h_1(v^- \mid u)}{v - v^-},}
#'   so that \eqn{f(x, y) = f_1(x) P(Y = y \mid X = x)};
#'   \item first discrete, second continuous:
#'   \deqn{\bar c = \frac{h_2(u \mid v) - h_2(u^- \mid v)}{u - u^-};}
#'   \item both discrete:
#'   \deqn{\bar c = \frac{C(u, v) - C(u^-, v) - C(u, v^-) + C(u^-, v^-)}{(u - u^-)(v - v^-)},}
#'   so that \eqn{f(x, y) = P(X = x, Y = y)}.
#' }
#' In the discrete cases, \eqn{v - v^- = f_2(y)} and \eqn{u - u^- = f_1(x)}, so \code{d1}
#' and \code{d2} also give the lower ends of the cells.
#' See Nelsen (2006) and Joe (2014) for copulas in general, Genest and \enc{Nešlehová}{Neslehova}
#' (2007) for discrete margins, Song et al. (2009) and \enc{Stöber}{Stoeber} et al. (2015) for
#' mixed margins, and Aas et al. (2009) for h-functions.
#'
#' For numerical stability, all arguments of the copula are kept within
#' \eqn{[\epsilon, 1 - \epsilon]} with \eqn{\epsilon} the machine precision. Far in the tails,
#' rounding can make the difference of h-functions or distribution functions zero; \eqn{\bar c}
#' is therefore bounded below by \eqn{\epsilon}. Bounding \eqn{\bar c} rather than the
#' probability keeps the gradient through the margins, so an optimiser started far from the
#' optimum does not stall.
#'
#' The marginal densities and distribution functions must be differentiable for automatic
#' differentiation (AD) to work.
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
#' @seealso [dmvcopula()] for more than two margins.
#'
#' @references
#' Nelsen, R. B. (2006) An Introduction to Copulas. 2nd edition. Springer, New York,
#' doi:10.1007/0-387-28678-0.
#'
#' Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC, Boca Raton,
#' doi:10.1201/b17116.
#'
#' Genest, C. and \enc{Nešlehová}{Neslehova}, J. (2007) A primer on copulas for count data.
#' ASTIN Bulletin, 37, 475-515, doi:10.2143/AST.37.2.2024077.
#'
#' Song, P. X.-K., Li, M. and Yuan, Y. (2009) Joint regression analysis of correlated data
#' using Gaussian copulas. Biometrics, 65, 60-68, doi:10.1111/j.1541-0420.2008.01058.x.
#'
#' \enc{Stöber}{Stoeber}, J., Hong, H. G., Czado, C. and Ghosh, P. (2015) Comorbidity of chronic
#' diseases in the elderly: Patterns identified by a copula design for mixed responses.
#' Computational Statistics and Data Analysis, 88, 28-39, doi:10.1016/j.csda.2015.02.001.
#'
#' Aas, K., Czado, C., Frigessi, A. and Bakken, H. (2009) Pair-copula constructions of
#' multiple dependence. Insurance: Mathematics and Economics, 44, 182-198,
#' doi:10.1016/j.insmatheco.2007.02.001.
#'
#' Czado, C. (2019) Analyzing Dependent Data with Vine Copulas. Lecture Notes in Statistics.
#' Springer, Cham, doi:10.1007/978-3-030-13785-4.
#'
#' @export
#'
#' @examples
#' # Normal + exponential margins with a Gaussian copula
#' x <- c(0.5, 1); y <- c(1, 2)
#' d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE)
#' p1 <- pnorm(x, 1); p2 <- pexp(y, 2)
#' dcopula(d1, d2, p1, p2, copula = cgaussian(0.5), log = TRUE)
#'
#' # Normal margin + Poisson count with a Clayton copula
#' y <- c(0, 3)
#' d2 <- dpois(y, 2, log = TRUE); p2 <- ppois(y, 2)
#' dcopula(d1, d2, p1, p2, copula = cclayton(2), discrete = c(FALSE, TRUE), log = TRUE)
#'
#' # the same with the count first
#' dcopula(d2, d1, p2, p1, copula = cclayton(2), discrete = c(TRUE, FALSE), log = TRUE)
#'
#' # two Poisson counts with a Frank copula
#' y1 <- c(1, 4); y2 <- c(0, 3)
#' d1 <- dpois(y1, 3, log = TRUE); d2 <- dpois(y2, 2, log = TRUE)
#' p1 <- ppois(y1, 3); p2 <- ppois(y2, 2)
#' dcopula(d1, d2, p1, p2, copula = cfrank(4), discrete = TRUE, log = TRUE)
#'
#' # negative dependence with a rotated Gumbel copula
#' cop <- cgumbel(1.5, rotation = 90)
#' cop
#' dcopula(d1, d2, p1, p2, copula = cop, discrete = TRUE, log = TRUE)
dcopula <- function(d1, d2, p1, p2, copula = cgaussian(0), log = FALSE, discrete = FALSE) {
  if (!(length(discrete) %in% 1:2)) stop("discrete must have length 1 or 2.")
  discrete <- rep_len(discrete, 2) # one value applies to both margins
  copula <- as_bicopula(copula)    # a bare function is taken as the log copula density

  # stop early if the copula lacks the piece this combination of margins needs
  if (!any(discrete) && is.null(copula$logc)) {
    stop("The ", copula$family, " copula has no density, so it cannot be used with two continuous margins.")
  }
  if (xor(discrete[1], discrete[2]) && (is.null(copula$h1) || is.null(copula$h2))) {
    stop("The ", copula$family, " copula has no h-function, so it cannot be used with one discrete margin.")
  }
  if (all(discrete) && is.null(copula$C)) {
    stop("The ", copula$family, " copula has no distribution function C, so it cannot be used with two discrete margins.")
  }

  # keep the copula arguments inside the unit interval
  eps <- .Machine$double.eps
  clip <- function(p) pmin.ad(pmax.ad(p, eps), 1 - eps)
  u <- clip(p1)
  v <- clip(p2)

  if (!any(discrete)) {
    logcbar <- copula$logc(u, v) # both continuous: the copula density itself
  } else {
    # raw p.m.f.s give the lower end of each discrete cell, F(x-) = F(x) - f(x);
    # below, 1e-300 avoids 0 / 0 when a p.m.f. underflows to zero
    f1 <- if (log) exp(d1) else d1
    f2 <- if (log) exp(d2) else d2
    if (all(discrete)) {
      # copula mass of the rectangle (u-, u] x (v-, v], per unit area
      um <- clip(p1 - f1)
      vm <- clip(p2 - f2)
      C <- copula$C
      cbar <- (C(u, v) - C(um, v) - C(u, vm) + C(um, vm)) / (f1 * f2 + 1e-300)
    } else if (discrete[2]) {
      # P(v- < V <= v | U = u), per unit height of the band
      cbar <- (copula$h1(u, v) - copula$h1(u, clip(p2 - f2))) / (f2 + 1e-300)
    } else {
      # P(u- < U <= u | V = v), per unit width of the band
      cbar <- (copula$h2(u, v) - copula$h2(clip(p1 - f1), v)) / (f1 + 1e-300)
    }
    # bounding cbar, not the probability, keeps the gradient through the margins in the far tails
    logcbar <- log(pmax.ad(cbar, eps))
  }

  if (log) d1 + d2 + logcbar else d1 * d2 * exp(logcbar)
}

#' Joint probability under a discrete bivariate copula (deprecated)
#'
#' Deprecated: use \code{\link{dcopula}} with \code{discrete = TRUE}, which can also combine a
#' discrete with a continuous margin.
#'
#' Unlike \code{\link{dcopula}}, \code{ddcopula()} takes the raw probability mass functions
#' \code{d1}, \code{d2} also when \code{log = TRUE}.
#'
#' @param d1,d2 Marginal probability mass functions at the observations, \strong{not} on the
#'   log scale, also when \code{log = TRUE}.
#' @param p1,p2 Marginal distribution functions at the observations.
#' @param Copula A copula object such as \code{cclayton(2)}, or a function of \code{(u, v)}
#'   returning the copula distribution function.
#' @param log Logical; if \code{TRUE}, return the log joint probability.
#'
#' @return Joint probability (or log-probability).
#'
#' @seealso [dcopula()]
#'
#' @references
#' Genest, C. and \enc{Nešlehová}{Neslehova}, J. (2007) A primer on copulas for count data.
#' ASTIN Bulletin, 37, 475-515, doi:10.2143/AST.37.2.2024077.
#'
#' @export
#'
#' @examples
#' x <- c(3, 5); y <- c(2, 4)
#' d1 <- dpois(x, 4); d2 <- dpois(y, 3)
#' p1 <- ppois(x, 4); p2 <- ppois(y, 3)
#' # instead of ddcopula(d1, d2, p1, p2, Cclayton(2)), use
#' dcopula(d1, d2, p1, p2, cclayton(2), discrete = TRUE)
ddcopula <- function(d1, d2, p1, p2, Copula, log = FALSE) {
  .Deprecated(msg = "'ddcopula()' is deprecated. Use dcopula(..., discrete = TRUE), which takes log p.m.f.s when log = TRUE.")
  # a bare function is taken as the copula distribution function
  if (!inherits(Copula, "bicopula")) Copula <- new_bicopula("user-defined", list(), C = Copula)
  # ddcopula() always took raw p.m.f.s, dcopula() takes log p.m.f.s when log = TRUE
  if (log) {
    # p.m.f.s below 1e-300 are raised to it, so log() has no infinite derivative at a subnormal value
    dcopula(log(pmax.ad(d1, 1e-300)), log(pmax.ad(d2, 1e-300)), p1, p2, Copula, discrete = TRUE, log = TRUE)
  } else {
    dcopula(d1, d2, p1, p2, Copula, discrete = TRUE)
  }
}

#' Independence copula
#'
#' Constructs the independence copula \eqn{C(u, v) = u v} as a copula object for
#' \code{\link{dcopula}}, e.g. as a baseline or for a state without dependence in a hidden Markov
#' model. Its density is \eqn{c(u, v) = 1} and its h-functions are \eqn{h_1(v \mid u) = v} and
#' \eqn{h_2(u \mid v) = u}, so \code{dcopula()} returns the product of the margins.
#'
#' @return A copula object of class \code{bicopula}: a list with the log density \code{logc},
#'   the distribution function \code{C} and the h-functions \code{h1} and \code{h2}, each a
#'   function of \code{(u, v)}.
#'
#' @seealso [dcopula()]
#'
#' @export
#'
#' @examples
#' cindep()
#' dcopula(dnorm(0.3), dexp(1), pnorm(0.3), pexp(1), cindep())
cindep <- function() {
  new_bicopula("independence", list(),
    logc = function(u, v) 0 * (u + v), # c = 1
    C = function(u, v) u * v,
    h1 = function(u, v) v + 0 * u,     # P(V <= v | U = u) = v
    h2 = function(u, v) u + 0 * v)
}

#' Gaussian copula
#'
#' Constructs the bivariate Gaussian copula as a copula object for \code{\link{dcopula}}.
#'
#' With \eqn{z_1 = \Phi^{-1}(u)} and \eqn{z_2 = \Phi^{-1}(v)}, the Gaussian copula has density
#' \deqn{
#' c(u,v) = \frac{1}{\sqrt{1-\rho^2}}
#' \exp\left\{-\frac{1}{2(1-\rho^2)} (z_1^2 - 2 \rho z_1 z_2 + z_2^2) + \frac{1}{2}(z_1^2 + z_2^2) \right\},
#' \quad -1 < \rho < 1,
#' }
#' and h-functions
#' \deqn{h_1(v \mid u) = \frac{\partial C}{\partial u} = \Phi\left(\frac{z_2 - \rho z_1}{\sqrt{1 - \rho^2}}\right),}
#' with \eqn{h_2(u \mid v)} the same with \eqn{u} and \eqn{v} swapped.
#' Its distribution function is the bivariate normal distribution function,
#' \eqn{C(u, v) = \Phi_2(z_1, z_2; \rho)}, computed by \code{\link{pbvnorm}}, so the Gaussian
#' copula can combine any continuous and discrete margins.
#' Negative dependence needs no rotation (use \eqn{\rho < 0}), but \code{rotation} is accepted
#' as for the other families.
#'
#' @param rho Correlation parameter (\eqn{-1 < \rho < 1}).
#' @param rotation Rotation of the copula in degrees: 0, 90, 180 or 270, see \code{\link{dcopula}}.
#'
#' @return A copula object of class \code{bicopula}: a list with the log density \code{logc},
#' the distribution function \code{C} and the h-functions \code{h1} and \code{h2}, each a
#' function of \code{(u, v)}.
#'
#' @seealso [pbvnorm()], [cstudent()], [cclayton()], [cgumbel()], [cfrank()], [dcopula()]
#'
#' @importFrom RTMB qnorm
#'
#' @references
#' Song, P. X.-K. (2000) Multivariate dispersion models generated from Gaussian copula.
#' Scandinavian Journal of Statistics, 27, 305-320, doi:10.1111/1467-9469.00191.
#'
#' Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC, Boca Raton,
#' doi:10.1201/b17116.
#'
#' @export
#'
#' @examples
#' x <- c(0.5, 1); y <- c(1, 2)
#' d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE)
#' p1 <- pnorm(x, 1); p2 <- pexp(y, 2)
#' dcopula(d1, d2, p1, p2, copula = cgaussian(0.5), log = TRUE)
#'
#' # a count as the second margin
#' y <- c(0, 3)
#' d2 <- dpois(y, 2, log = TRUE); p2 <- ppois(y, 2)
#' dcopula(d1, d2, p1, p2, copula = cgaussian(0.5), discrete = c(FALSE, TRUE), log = TRUE)
#'
#' # two counts
#' x <- c(1, 4)
#' d1 <- dpois(x, 3, log = TRUE); p1 <- ppois(x, 3)
#' dcopula(d1, d2, p1, p2, copula = cgaussian(0.5), discrete = TRUE, log = TRUE)
cgaussian <- function(rho = 0, rotation = 0) {
  s <- sqrt(1 - rho * rho) # conditional standard deviation of z2 given z1
  h1 <- function(u, v) pnorm((qnorm(v) - rho * qnorm(u)) / s) # z2 given z1 is N(rho z1, 1 - rho^2)
  cop <- new_bicopula("Gaussian", list(rho = rho),
    logc = function(u, v) {
      z1 <- qnorm(u)
      z2 <- qnorm(v)
      # bivariate normal log density minus the two standard normal log densities
      -0.5 * log1p(-rho * rho) -
        0.5 / (1 - rho * rho) * (z1 * z1 - 2 * rho * z1 * z2 + z2 * z2) + 0.5 * (z1 * z1 + z2 * z2)
    },
    C = function(u, v) pbvnorm(qnorm(u), qnorm(v), rho), # the bivariate normal distribution function
    h1 = h1,
    h2 = function(u, v) h1(v, u)) # the copula is exchangeable, so h2 is h1 with u and v swapped
  rotate_bicopula(cop, rotation)
}

#' Student t copula
#'
#' Constructs the bivariate t copula as a copula object for \code{\link{dcopula}}.
#'
#' With \eqn{x = t_\nu^{-1}(u)} and \eqn{y = t_\nu^{-1}(v)}, where \eqn{t_\nu} is the distribution
#' function of the t distribution with \eqn{\nu} degrees of freedom, the t copula has density
#' \deqn{
#' c(u,v) = \frac{\Gamma\left(\frac{\nu+2}{2}\right) \Gamma\left(\frac{\nu}{2}\right)}
#' {\Gamma\left(\frac{\nu+1}{2}\right)^2 \sqrt{1-\rho^2}}
#' \left(1 + \frac{x^2 - 2 \rho x y + y^2}{\nu (1-\rho^2)}\right)^{-\frac{\nu+2}{2}}
#' \left(1 + \frac{x^2}{\nu}\right)^{\frac{\nu+1}{2}} \left(1 + \frac{y^2}{\nu}\right)^{\frac{\nu+1}{2}},
#' \quad -1 < \rho < 1, \; \nu > 0,
#' }
#' the bivariate t density divided by its two margins, and h-functions
#' \deqn{h_1(v \mid u) = \frac{\partial C}{\partial u} =
#' t_{\nu+1}\left(\frac{y - \rho x}{\sqrt{(\nu + x^2)(1 - \rho^2) / (\nu + 1)}}\right),}
#' with \eqn{h_2(u \mid v)} the same with \eqn{u} and \eqn{v} swapped.
#'
#' Unlike the Gaussian copula, it has symmetric tail dependence,
#' \eqn{\lambda_L = \lambda_U = 2\, t_{\nu+1}\left(-\sqrt{(\nu+1)(1-\rho)/(1+\rho)}\right)},
#' which is larger for smaller \eqn{\nu}; Kendall's tau is \eqn{2 \arcsin(\rho) / \pi}, as for the
#' Gaussian copula, which is the limit for \eqn{\nu \to \infty}. Both \eqn{\rho} and \eqn{\nu}
#' can be estimated: the quantiles \eqn{x} and \eqn{y} are computed by \code{\link{qt.ad}}, which
#' has exact derivatives in \eqn{\nu}.
#'
#' Its distribution function is the bivariate t distribution function,
#' \eqn{C(u, v) = T_2(x, y; \rho, \nu)}, computed by \code{\link{pbvt}}, so the t copula can
#' combine any continuous and discrete margins. With two discrete margins, each observation
#' needs four values of \eqn{T_2}, each from adaptive integrals, so fits are much slower than
#' with one discrete margin (a gradient costs about 6 ms per observation). Because of a
#' limitation of RTMB (see \code{\link{pbvt}}), two discrete margins also cannot be combined with
#' random effects or with \code{obj$he()}, as their second derivatives are wrong; fits and
#' \code{sdreport()} work.
#'
#' For very large \eqn{\nu} the t copula is indistinguishable from the Gaussian copula, and the
#' likelihood becomes numerically flat in \eqn{\nu}: up to about \eqn{\nu = 10^7} it is computed
#' accurately, beyond that the quantiles lose accuracy. If an estimate of \eqn{\nu} drifts
#' upwards, bounding it (for example \code{df = 1e6 * plogis(par)}) or switching to
#' \code{\link{cgaussian}} helps.
#' Negative dependence needs no rotation (use \eqn{\rho < 0}), but \code{rotation} is accepted
#' as for the other families.
#'
#' @param rho Correlation parameter (\eqn{-1 < \rho < 1}).
#' @param df Degrees of freedom (\eqn{\nu > 0}).
#' @param rotation Rotation of the copula in degrees: 0, 90, 180 or 270, see \code{\link{dcopula}}.
#'
#' @return A copula object of class \code{bicopula}: a list with the log density \code{logc},
#' the distribution function \code{C} and the h-functions \code{h1} and \code{h2}, each a
#' function of \code{(u, v)}.
#'
#' @seealso [pbvt()], [cgaussian()], [dcopula()]
#'
#' @references
#' Demarta, S. and McNeil, A. J. (2005) The t copula and related copulas.
#' International Statistical Review, 73, 111-129, doi:10.1111/j.1751-5823.2005.tb00254.x.
#'
#' Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC, Boca Raton,
#' doi:10.1201/b17116.
#'
#' @export
#'
#' @examples
#' x <- c(0.5, 1); y <- c(1, 2)
#' d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE)
#' p1 <- pnorm(x, 1); p2 <- pexp(y, 2)
#' dcopula(d1, d2, p1, p2, copula = cstudent(0.5, df = 4), log = TRUE)
#'
#' # a count as the second margin
#' y <- c(0, 3)
#' d2 <- dpois(y, 2, log = TRUE); p2 <- ppois(y, 2)
#' dcopula(d1, d2, p1, p2, copula = cstudent(0.5, df = 4), discrete = c(FALSE, TRUE), log = TRUE)
cstudent <- function(rho = 0, df, rotation = 0) {
  r2 <- 1 - rho * rho
  # y given x is t with df + 1 degrees of freedom, location rho x and scale^2 (df + x^2) r2 / (df + 1)
  h1 <- function(u, v) {
    x <- qt(u, df)
    y <- qt(v, df)
    pt((y - rho * x) / sqrt((df + x * x) * r2 / (df + 1)), df + 1)
  }
  # log of the normalising constant, Gamma((df + 2) / 2) Gamma(df / 2) / Gamma((df + 1) / 2)^2
  lconst <- t_copula_lconst(df)
  cop <- new_bicopula("t", list(rho = rho, df = df),
    logc = function(u, v) {
      x <- qt(u, df)
      y <- qt(v, df)
      # bivariate t log density minus the two univariate t log densities
      lconst - 0.5 * log(r2) -
        (df + 2) / 2 * log1p((x * x - 2 * rho * x * y + y * y) / (df * r2)) +
        (df + 1) / 2 * (log1p(x * x / df) + log1p(y * y / df))
    },
    C = function(u, v) pbvt(qt(u, df), qt(v, df), rho, df), # the bivariate t distribution function
    h1 = h1,
    h2 = function(u, v) h1(v, u)) # the copula is exchangeable, so h2 is h1 with u and v swapped
  rotate_bicopula(cop, rotation)
}

# log of Gamma((df + 2) / 2) Gamma(df / 2) / Gamma((df + 1) / 2)^2, the normalising constant of the
# t copula density. It is about 1 / (2 df) for large df, where the direct formula loses its digits to
# cancellation (a fifth of them at df = 1e7, all from 1e8 on). With a = df / 2, x = 1 / df and
# Stirling's series it is 1 - log(1 + x) / x - 2 (stirlerr(a + 1/2) - stirlerr(a)), without cancellation.
t_copula_lconst <- function(df) {
  a <- df / 2
  x <- 1 / df
  # 1 - log(1 + x) / x = x / 2 - x^2 / 3 + x^3 / 4 - ..., to 1e-14 relative for x < 1/30
  g <- x * (1/2 - x * (1/3 - x * (1/4 - x * (1/5 - x * (1/6 - x * (1/7 - x * (1/8 - x * (1/9 - x / 10))))))))
  big <- greater(a, 15) # 1 if df > 30, where the series are accurate
  big * (g - 2 * (stirlerr_ad(a + 0.5) - stirlerr_ad(a))) +
    (1 - big) * (lgamma(a + 1) + lgamma(a) - 2 * lgamma(a + 0.5))
}

#' Clayton copula
#'
#' Constructs the bivariate Clayton copula as a copula object for \code{\link{dcopula}},
#' which can combine any continuous and discrete margins with it.
#'
#' The Clayton copula has distribution function
#' \deqn{C(u,v) = \left(u^{-\theta} + v^{-\theta} - 1\right)^{-1/\theta}, \quad \theta > 0,}
#' density
#' \deqn{c(u,v) = (1+\theta) (uv)^{-(1+\theta)}
#' \left( u^{-\theta} + v^{-\theta} - 1 \right)^{-(2\theta+1)/\theta}}
#' and h-functions
#' \deqn{h_1(v \mid u) = \frac{\partial C}{\partial u} = u^{-(1+\theta)}
#' \left( u^{-\theta} + v^{-\theta} - 1 \right)^{-(1+\theta)/\theta},}
#' with \eqn{h_2(u \mid v)} the same with \eqn{u} and \eqn{v} swapped.
#' Its dependence is positive and strongest in the lower tail; a rotation by 90 or 270 degrees
#' gives negative dependence, a rotation by 180 degrees dependence in the upper tail
#' (see \code{\link{dcopula}}). All pieces are evaluated on the log scale, so they neither
#' overflow for strong dependence nor lose accuracy near independence (\eqn{\theta \to 0}).
#'
#' \code{Cclayton()} is deprecated: use \code{cclayton(theta)$C}, or \code{\link{dcopula}}
#' with \code{discrete = TRUE} for two discrete margins.
#'
#' @seealso [cgaussian()], [cgumbel()], [cfrank()], [dcopula()]
#'
#' @param theta Positive dependence parameter (\eqn{\theta > 0}).
#' @param rotation Rotation of the copula in degrees: 0, 90, 180 or 270, see \code{\link{dcopula}}.
#'
#' @return \code{cclayton()} returns a copula object of class \code{bicopula}: a list with the
#' log density \code{logc}, the distribution function \code{C} and the h-functions \code{h1}
#' and \code{h2}, each a function of \code{(u, v)}. \code{Cclayton()} returns the distribution
#' function.
#'
#' @references
#' Clayton, D. G. (1978) A model for association in bivariate life tables and its application
#' in epidemiological studies of familial tendency in chronic disease incidence. Biometrika,
#' 65, 141-151, doi:10.1093/biomet/65.1.141.
#'
#' Nelsen, R. B. (2006) An Introduction to Copulas. 2nd edition. Springer, New York,
#' doi:10.1007/0-387-28678-0.
#'
#' @export
#'
#' @examples
#' cop <- cclayton(2)
#' cop
#'
#' x <- c(0.5, 1); y <- c(0.2, 0.8)
#' d1 <- dnorm(x, 1, log = TRUE); d2 <- dbeta(y, 2, 1, log = TRUE)
#' p1 <- pnorm(x, 1); p2 <- pbeta(y, 2, 1)
#' dcopula(d1, d2, p1, p2, copula = cop, log = TRUE)
#'
#' # negative dependence
#' dcopula(d1, d2, p1, p2, copula = cclayton(2, rotation = 90), log = TRUE)
#'
#' # the pieces
#' cop$C(0.5, 0.4)
#' cop$h1(0.5, 0.4)
#' @name cclayton
NULL
#' @rdname cclayton
#' @export
cclayton <- function(theta, rotation = 0) {
  # L = log(u^-theta + v^-theta - 1), written as m + log(1 + e^(n - m) (1 - e^-n))
  # with a = -theta log u, b = -theta log v, m = max(a, b), n = min(a, b): no overflow, exact as theta -> 0
  L <- function(u, v) {
    a <- -theta * log(u)
    b <- -theta * log(v)
    m <- pmax.ad(a, b)
    n <- pmin.ad(b, a) # at a tie, the derivative goes to the first argument: a to m, b to n
    m + log1p(exp(n - m) * (-expm1(-n)))
  }
  h1 <- function(u, v) exp((1 + 1 / theta) * (-theta * log(u) - L(u, v))) # u^-(1+theta) C^(1+theta)
  cop <- new_bicopula("Clayton", list(theta = theta),
    logc = function(u, v) log1p(theta) - (theta + 1) * (log(u) + log(v)) - (2 + 1 / theta) * L(u, v),
    C    = function(u, v) exp(-L(u, v) / theta),
    h1   = h1,
    h2   = function(u, v) h1(v, u)) # the copula is exchangeable, so h2 is h1 with u and v swapped
  rotate_bicopula(cop, rotation)
}

#' @rdname cclayton
#' @export
Cclayton <- function(theta) {
  .Deprecated(msg = "'Cclayton()' is deprecated. Use cclayton(theta)$C, or dcopula(..., discrete = TRUE).")
  cclayton(theta)$C
}

#' Gumbel copula
#'
#' Constructs the bivariate Gumbel copula as a copula object for \code{\link{dcopula}},
#' which can combine any continuous and discrete margins with it.
#'
#' With \eqn{\tilde u = -\log u}, \eqn{\tilde v = -\log v},
#' \eqn{S = \tilde u^\theta + \tilde v^\theta} and \eqn{A = S^{1/\theta}}, the Gumbel copula has
#' distribution function
#' \deqn{C(u,v) = e^{-A}, \quad \theta \geq 1,}
#' density
#' \deqn{c(u,v) = \frac{e^{-A}}{uv} \, (\tilde u \tilde v)^{\theta - 1} S^{1/\theta - 2} (A + \theta - 1)}
#' and h-functions
#' \deqn{h_1(v \mid u) = \frac{\partial C}{\partial u} = \frac{e^{-A}}{u} \, \tilde u^{\theta - 1} S^{1/\theta - 1},}
#' with \eqn{h_2(u \mid v)} the same with \eqn{u} and \eqn{v} swapped.
#' \eqn{\theta = 1} is independence. Its dependence is positive and strongest in the upper tail;
#' a rotation by 90 or 270 degrees gives negative dependence, a rotation by 180 degrees
#' dependence in the lower tail (see \code{\link{dcopula}}). \eqn{\log S} is computed with
#' \code{logspace_add()}, so the pieces stay finite for strong dependence.
#'
#' \code{Cgumbel()} is deprecated: use \code{cgumbel(theta)$C}, or \code{\link{dcopula}}
#' with \code{discrete = TRUE} for two discrete margins.
#'
#' @seealso [cgaussian()], [cclayton()], [cfrank()], [dcopula()]
#'
#' @param theta Dependence parameter (\eqn{\theta \geq 1}).
#' @param rotation Rotation of the copula in degrees: 0, 90, 180 or 270, see \code{\link{dcopula}}.
#'
#' @return \code{cgumbel()} returns a copula object of class \code{bicopula}: a list with the
#' log density \code{logc}, the distribution function \code{C} and the h-functions \code{h1}
#' and \code{h2}, each a function of \code{(u, v)}. \code{Cgumbel()} returns the distribution
#' function.
#'
#' @references
#' Gumbel, E. J. (1960) Bivariate exponential distributions. Journal of the American
#' Statistical Association, 55, 698-707, doi:10.1080/01621459.1960.10483368.
#'
#' Hougaard, P. (1986) A class of multivariate failure time distributions. Biometrika, 73,
#' 671-678, doi:10.1093/biomet/73.3.671.
#'
#' Nelsen, R. B. (2006) An Introduction to Copulas. 2nd edition. Springer, New York,
#' doi:10.1007/0-387-28678-0.
#'
#' @export
#'
#' @examples
#' x <- c(0.5, 1); y <- c(0.2, 0.4)
#' d1 <- dnorm(x, 1, log = TRUE); d2 <- dbeta(y, 2, 1, log = TRUE)
#' p1 <- pnorm(x, 1); p2 <- pbeta(y, 2, 1)
#' dcopula(d1, d2, p1, p2, copula = cgumbel(1.5), log = TRUE)
#'
#' # two counts
#' y1 <- c(0, 4); y2 <- c(2, 5)
#' d1 <- dpois(y1, 3, log = TRUE); d2 <- dpois(y2, 3, log = TRUE)
#' p1 <- ppois(y1, 3); p2 <- ppois(y2, 3)
#' dcopula(d1, d2, p1, p2, copula = cgumbel(1.5), discrete = TRUE, log = TRUE)
#' @name cgumbel
NULL

#' @rdname cgumbel
#' @export
cgumbel <- function(theta, rotation = 0) {
  # log S = log(lu^theta + lv^theta) with lu = -log u, lv = -log v, without overflow
  logS <- function(lu, lv) logspace_add(theta * log(lu), theta * log(lv))
  h1 <- function(u, v) {
    lu <- -log(u); lS <- logS(lu, -log(v))
    exp(-exp(lS / theta) - log(u) + (theta - 1) * log(lu) + (1 / theta - 1) * lS)
  }
  cop <- new_bicopula("Gumbel", list(theta = theta),
    logc = function(u, v) {
      lu <- -log(u); lv <- -log(v)
      lS <- logS(lu, lv)
      A <- exp(lS / theta) # A = S^(1/theta), and C = exp(-A)
      -A - log(u) - log(v) + (theta - 1) * (log(lu) + log(lv)) +
        (-2 + 1 / theta) * lS + log(A + theta - 1)
    },
    C = function(u, v) exp(-exp(logS(-log(u), -log(v)) / theta)),
    h1 = h1,
    h2 = function(u, v) h1(v, u)) # the copula is exchangeable, so h2 is h1 with u and v swapped
  rotate_bicopula(cop, rotation)
}

#' @rdname cgumbel
#' @export
Cgumbel <- function(theta) {
  .Deprecated(msg = "'Cgumbel()' is deprecated. Use cgumbel(theta)$C, or dcopula(..., discrete = TRUE).")
  cgumbel(theta)$C
}

#' Tawn copula
#'
#' Constructs the asymmetric Tawn (asymmetric logistic) copula, an extreme-value copula with
#' upper tail dependence, as a copula object for \code{\link{dcopula}}.
#'
#' With \eqn{x = -\log u} and \eqn{y = -\log v}, the Tawn copula has distribution function
#' \deqn{C(u, v) = u^{1 - \psi_1} v^{1 - \psi_2}
#' \exp\left[-\left\{(\psi_1 x)^\theta + (\psi_2 y)^\theta\right\}^{1/\theta}\right],
#' \quad \theta \ge 1, \ 0 < \psi_1, \psi_2 \le 1.}
#' Writing \eqn{A = \{(\psi_1 x)^\theta + (\psi_2 y)^\theta\}^{1/\theta}},
#' \eqn{L_x = 1 - \psi_1 + \psi_1 (\psi_1 x / A)^{\theta - 1}} and
#' \eqn{L_y = 1 - \psi_2 + \psi_2 (\psi_2 y / A)^{\theta - 1}}, its h-functions and density are
#' \deqn{h_1(v \mid u) = \frac{C(u, v)}{u} L_x, \qquad h_2(u \mid v) = \frac{C(u, v)}{v} L_y,}
#' \deqn{c(u, v) = \frac{C(u, v)}{u v}\left\{L_x L_y + (\theta - 1) \psi_1 \psi_2
#' \frac{(\psi_1 x / A)^{\theta - 1} (\psi_2 y / A)^{\theta - 1}}{A}\right\}.}
#' Unless \eqn{\psi_1 = \psi_2}, the copula is not exchangeable: \eqn{C(u, v) \ne C(v, u)}.
#' \eqn{\psi_1 = \psi_2 = 1} gives the Gumbel copula, and \eqn{\theta = 1} independence. Its upper
#' tail dependence coefficient is
#' \eqn{\psi_1 + \psi_2 - (\psi_1^\theta + \psi_2^\theta)^{1/\theta}}.
#' The parameterisation is that of the \code{"tawn"} family of rvinecopulib, with parameters
#' \code{(psi1, psi2, theta)}. VineCopula's Tawn type 1 (family 104) is
#' \code{ctawn(par, psi1 = par2, psi2 = 1)}, its Tawn type 2 (family 204)
#' \code{ctawn(par, psi1 = 1, psi2 = par2)}, and their survival versions (114, 214) are the same
#' with \code{rotation = 180}.
#' The pieces are computed on the log scale, as for \code{\link{cgumbel}}.
#'
#' @param theta Dependence parameter (\eqn{\theta \ge 1}).
#' @param psi1,psi2 Asymmetry parameters of the first and second margin
#'   (\eqn{0 < \psi_1, \psi_2 \le 1}).
#' @param rotation Rotation of the copula in degrees: 0, 90, 180 or 270, see \code{\link{dcopula}}.
#'
#' @return A copula object of class \code{bicopula}: a list with the log density \code{logc},
#'   the distribution function \code{C} and the h-functions \code{h1} and \code{h2}, each a
#'   function of \code{(u, v)}.
#'
#' @seealso [cgumbel()], [dcopula()]
#'
#' @references
#' Tawn, J. A. (1988) Bivariate extreme value theory: models and estimation. Biometrika, 75,
#' 397-415, doi:10.1093/biomet/75.3.397.
#'
#' Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC, Boca Raton,
#' doi:10.1201/b17116.
#'
#' @export
#'
#' @examples
#' cop <- ctawn(2, psi1 = 0.4, psi2 = 0.9)
#' cop
#' cop$C(0.3, 0.7) - cop$C(0.7, 0.3) # not exchangeable
#'
#' x <- c(0.5, 1.5, 2); y <- c(1, 2, 4)
#' dcopula(dexp(x, log = TRUE), dgamma(y, 2, log = TRUE), pexp(x), pgamma(y, 2),
#'         copula = ctawn(2, 0.4, 0.9), log = TRUE)
ctawn <- function(theta, psi1 = 1, psi2 = 1, rotation = 0) {
  # with x = -log u, y = -log v and A = ((psi1 x)^theta + (psi2 y)^theta)^(1 / theta):
  # log C = -(1 - psi1) x - (1 - psi2) y - A
  parts <- function(u, v) {
    x <- -log(u); y <- -log(v)
    la <- log(psi1 * x); lb <- log(psi2 * y)
    lA <- logspace_add(theta * la, theta * lb) / theta # log A, without overflow
    lra <- (theta - 1) * (la - lA)                     # log (psi1 x / A)^(theta - 1), at most 0
    lrb <- (theta - 1) * (lb - lA)                     # log (psi2 y / A)^(theta - 1), at most 0
    # Lx = -d log C / dx = 1 - psi1 + psi1 (psi1 x / A)^(theta - 1), and Ly likewise, on the log
    # scale, which stays finite for psi = 1 where the power underflows
    lLx <- logspace_add(log1p(-psi1), log(psi1) + lra)
    lLy <- logspace_add(log1p(-psi2), log(psi2) + lrb)
    list(lC = -(1 - psi1) * x - (1 - psi2) * y - exp(lA),
         lLx = lLx, lLy = lLy,
         # D / (Lx Ly) with D = -d Lx / dy = (theta - 1) psi1 psi2 (psi1 x / A)^(theta - 1) (psi2 y / A)^(theta - 1) / A
         DL = (theta - 1) * psi1 * psi2 * exp(lra + lrb - lA - lLx - lLy))
  }
  cop <- new_bicopula("Tawn", list(theta = theta, psi1 = psi1, psi2 = psi2),
    logc = function(u, v) {
      p <- parts(u, v)
      p$lC - log(u) - log(v) + p$lLx + p$lLy + log1p(p$DL) # c = C / (u v) Lx Ly (1 + D / (Lx Ly))
    },
    C = function(u, v) exp(parts(u, v)$lC),
    h1 = function(u, v) {
      p <- parts(u, v)
      exp(p$lC - log(u) + p$lLx) # dC/du = C Lx / u
    },
    h2 = function(u, v) {
      p <- parts(u, v)
      exp(p$lC - log(v) + p$lLy) # dC/dv = C Ly / v
    })
  rotate_bicopula(cop, rotation)
}

#' Frank copula
#'
#' Constructs the bivariate Frank copula as a copula object for \code{\link{dcopula}},
#' which can combine any continuous and discrete margins with it.
#'
#' The Frank copula has distribution function
#' \deqn{C(u,v) = -\frac{1}{\theta} \log\left(1 + \frac{(e^{-\theta u} - 1)(e^{-\theta v} - 1)}{e^{-\theta} - 1}\right),
#' \quad \theta \neq 0,}
#' density
#' \deqn{
#' c(u,v) = \frac{\theta (1-e^{-\theta}) e^{-\theta(u+v)}}
#' {\left[(1 - e^{-\theta}) - (1 - e^{-\theta u})(1 - e^{-\theta v}) \right]^2}
#' }
#' and h-functions
#' \deqn{h_1(v \mid u) = \frac{\partial C}{\partial u} = \frac{e^{-\theta u} (1 - e^{-\theta v})}
#' {(1 - e^{-\theta}) - (1 - e^{-\theta u})(1 - e^{-\theta v})},}
#' with \eqn{h_2(u \mid v)} the same with \eqn{u} and \eqn{v} swapped.
#' Positive \eqn{\theta} gives positive, negative \eqn{\theta} negative dependence, so no rotation
#' is needed, but \code{rotation} is accepted as for the other families.
#'
#' \code{Cfrank()} is deprecated: use \code{cfrank(theta)$C}, or \code{\link{dcopula}}
#' with \code{discrete = TRUE} for two discrete margins.
#'
#' @seealso [cgaussian()], [cclayton()], [cgumbel()], [dcopula()]
#'
#' @param theta Dependence parameter (\eqn{\theta \neq 0}).
#' @param rotation Rotation of the copula in degrees: 0, 90, 180 or 270, see \code{\link{dcopula}}.
#'
#' @return \code{cfrank()} returns a copula object of class \code{bicopula}: a list with the
#' log density \code{logc}, the distribution function \code{C} and the h-functions \code{h1}
#' and \code{h2}, each a function of \code{(u, v)}. \code{Cfrank()} returns the distribution
#' function.
#'
#' @references
#' Frank, M. J. (1979) On the simultaneous associativity of F(x, y) and x + y - F(x, y).
#' Aequationes Mathematicae, 19, 194-226, doi:10.1007/BF02189866.
#'
#' Genest, C. (1987) Frank's family of bivariate distributions. Biometrika, 74, 549-555,
#' doi:10.1093/biomet/74.3.549.
#'
#' Nelsen, R. B. (2006) An Introduction to Copulas. 2nd edition. Springer, New York,
#' doi:10.1007/0-387-28678-0.
#'
#' @export
#'
#' @examples
#' x <- c(0.5, 1); y <- c(1, 2)
#' d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE)
#' p1 <- pnorm(x, 1); p2 <- pexp(y, 2)
#' dcopula(d1, d2, p1, p2, copula = cfrank(2), log = TRUE)
#' @name cfrank
NULL

#' @rdname cfrank
#' @export
cfrank <- function(theta, rotation = 0) {
  T <- -expm1(-theta) # 1 - e^-theta
  # den = (1 - e^-theta) - (1 - e^(-theta u)) (1 - e^(-theta v)), written as a sum of two terms
  # of the same sign, so it cancels neither for strong dependence nor for theta near 0
  den <- function(u, v) exp(-theta * u) * -expm1(-theta * (1 - u)) - exp(-theta * v) * expm1(-theta * u)
  h1 <- function(u, v) exp(-theta * u) * -expm1(-theta * v) / den(u, v)
  cop <- new_bicopula("Frank", list(theta = theta),
    logc = function(u, v) {
      d <- den(u, v)
      log(theta * T) - theta * (u + v) - log(d * d)
    },
    C = function(u, v) {
      # C = -log(1 + x) / theta with x = -(e^(-theta u) - 1)(e^(-theta v) - 1) / T, and 1 + x = den / T
      x <- -expm1(-theta * u) * expm1(-theta * v) / T
      d <- den(u, v) / T
      # log1p(x) is accurate unless x is near -1 (strong dependence), where log(den / T) is;
      # one of the two brackets is always zero, so this picks the accurate one without branching
      # (at a tie, pmin.ad / pmax.ad pass the derivative to their first argument, so d comes second)
      -(log1p(pmax.ad(x, -0.5)) + (log(pmin.ad(0.5, d)) - log(0.5))) / theta
    },
    h1 = h1,
    h2 = function(u, v) h1(v, u)) # the copula is exchangeable, so h2 is h1 with u and v swapped
  rotate_bicopula(cop, rotation)
}

#' @rdname cfrank
#' @export
Cfrank <- function(theta) {
  .Deprecated(msg = "'Cfrank()' is deprecated. Use cfrank(theta)$C, or dcopula(..., discrete = TRUE).")
  cfrank(theta)$C
}


#' Joint density under a multivariate copula
#'
#' Computes the joint density (or log-density) of a distribution
#' constructed from any number of arbitrary margins combined with a specified copula.
#'
#' @param D Matrix of marginal density values of with rows corresponding to observations and columns corresponding to dimensions.
#' If \code{log = TRUE}, supply the log-densities.
#' If \code{log = FALSE}, supply the raw densities
#' @param P Matrix of marginal CDF values of the same dimension as \code{D}. Need not be supplied on log scale.
#' @param copula A multivariate copula object from one of the constructors listed under
#'   Details, or a function of a matrix argument \code{U} returning the log copula density
#'   \eqn{\log c(u_1, \dots, u_d)}, with one column of \code{U} per margin.
#' @param log Logical; if \code{TRUE}, return the log joint density. In this case,
#'   \code{D} must be on the log scale.
#'
#' @returns Joint density (or log-density) under the chosen copula.
#'
#' @details
#' The joint density is
#' \deqn{f(x_1, \dots, x_d) = c(F_1(x_1), \dots, F_d(x_d)) \, f_1(x_1) \dots f_d(x_d),}
#' where \eqn{F_i} are the marginal CDFs, \eqn{f_i} are the marginal densities,
#' and \eqn{c} is the copula density.
#'
#' The marginal densities \code{d_1, \dots, d_d} and CDFs \code{p_1, \dots, p_d}
#' must be differentiable for automatic differentiation (AD) to work.
#'
#' Available multivariate copula constructors are:
#' - \code{\link{cmvgauss}} (Multivariate Gaussian copula)
#' - \code{\link{cgmrf}} (Multivariate Gaussian copula parameterised by precision (inverse correlation) matrix)
#'
#' @seealso [dcopula()], [ddcopula()]
#'
#' @references
#' Song, P. X.-K. (2000) Multivariate dispersion models generated from Gaussian copula.
#' Scandinavian Journal of Statistics, 27, 305-320, doi:10.1111/1467-9469.00191.
#'
#' @export
#'
#' @examples
#' x <- c(0.5, 1); y <- c(1, 2); z <- c(0.2, 0.8)
#' d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE); d3 <- dbeta(z, 2, 1, log = TRUE)
#' p1 <- pnorm(x, 1); p2 <- pexp(y, 2); p3 <- pbeta(z, 2, 1)
#' R <- matrix(c(1,0.5,0.3,0.5,1,0.4,0.3,0.4,1), nrow = 3)
#'
#' ### Multivariate Gaussian copula
#' ## Based on correlation matrix
#' dmvcopula(cbind(d1, d2, d3), cbind(p1, p2, p3), copula = cmvgauss(R), log = TRUE)
#'
#' ## Based on precision matrix
#' Q <- solve(R)
#' dmvcopula(cbind(d1, d2, d3), cbind(p1, p2, p3), copula = cgmrf(Q), log = TRUE)
#'
#' ## Parameterisation inside a model
#' # using RTMB::unstructured to get a valid correlation matrix
#' library(RTMB)
#' d <- 5 # dimension
#' cor_func <- unstructured(d)
#' npar <- length(cor_func$parms())
#' R <- cor_func$corr(rep(0.1, npar))
dmvcopula <- function(D, P, copula = cmvgauss(diag(ncol(D))), log = FALSE) {
  if (inherits(copula, "bicopula")) {
    stop("dmvcopula() needs a multivariate copula such as cmvgauss(); for a bivariate copula, use dcopula().")
  }

  # ensure numeric stability of uniforms
  eps <- .Machine$double.eps
  P <- apply(P, 2, function(p) pmin.ad(pmax.ad(p, eps), 1 - eps))

  # evaluate log copula density; a bare function is taken as the log copula density
  logc <- if (is.function(copula)) copula else copula$logc
  log_c <- logc(P)

  # combine with marginal densities
  if (log) {
    log_c + rowSums(D)
  } else {
    exp(log_c) * apply(D, 1, prod)
  }
}


#' Multivariate Gaussian copula constructor
#'
#' Constructs the multivariate Gaussian copula as a copula object,
#' intended to be used with \code{\link{dmvcopula}}.
#'
#' @seealso [cgmrf()]
#'
#' @param R Positive definite correlation matrix (unit diagonal)
#'
#' @return A copula object of class \code{mvcopula} for \code{\link{dmvcopula}}: a list with the
#'   log copula density \code{logc}, a function of a matrix \code{U} with one column per margin.
#'
#' @references
#' Song, P. X.-K. (2000) Multivariate dispersion models generated from Gaussian copula.
#' Scandinavian Journal of Statistics, 27, 305-320, doi:10.1111/1467-9469.00191.
#'
#' @export
#'
#' @examples
#' x <- c(0.5, 1); y <- c(1, 2); z <- c(0.2, 0.8)
#' d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE); d3 <- dbeta(z, 2, 1, log = TRUE)
#' p1 <- pnorm(x, 1); p2 <- pexp(y, 2); p3 <- pbeta(z, 2, 1)
#' R <- matrix(c(1,0.5,0.3,0.5,1,0.4,0.3,0.4,1), nrow = 3)
#'
#' ## Based on correlation matrix
#' dmvcopula(cbind(d1, d2, d3), cbind(p1, p2, p3), copula = cmvgauss(R), log = TRUE)
#'
#' ## Based on precision matrix
#' Q <- solve(R)
#' dmvcopula(cbind(d1, d2, d3), cbind(p1, p2, p3), copula = cgmrf(Q), log = TRUE)
#'
#' ## Parameterisation inside a model
#' # using RTMB::unstructured to get a valid correlation matrix
#' library(RTMB)
#' d <- 5 # dimension
#' cor_func <- unstructured(d)
#' npar <- length(cor_func$parms())
#' R <- cor_func$corr(rep(0.1, npar))
cmvgauss <- function(R) {
  if (!is.matrix(R) || nrow(R) != ncol(R)) {
    stop("R must be a square matrix.")
  }

  if (!ad_context()) {
    if (!isTRUE(all.equal(R, t(R), tolerance = 1e-8))) {
      stop("R must be symmetric.")
    }
    if (inherits(try(chol(R), silent = TRUE), "try-error")) {
      stop("R must be positive definite.")
    }
    if (!isTRUE(all.equal(diag(R), rep(1, nrow(R)), tolerance = 1e-8))) {
      stop("R must have unit diagonal (correlation matrix).")
    }
  }

  d <- nrow(R)
  invR <- solve(R)
  logdetR <- determinant(R, logarithm = TRUE)$modulus
  P <- invR - diag(d)

  new_mvcopula("multivariate Gaussian", d, logc = function(U) {
    if (ncol(U) != d) stop("Input dimension does not match correlation matrix R.")

    Z <- apply(U, 2, qnorm)
    quadform <- rowSums((Z %*% P) * Z)
    -0.5 * logdetR - 0.5 * quadform
  })
}


#' Multivariate Gaussian copula constructor parameterised by inverse correlation matrix
#'
#' Constructs the multivariate Gaussian copula as a copula object,
#' parameterised by the inverse correlation matrix.
#'
#' \strong{Caution:} Parameterising the inverse correlation directly is difficult, as inverting it needs to yield a positive definite matrix with \strong{unit diagonal}.
#' Hence we still advise parameterising the correaltion matrix \code{R} and computing its inverse.
#' This function is useful when you need access to the precision (i.e. inverse correlation) in your likelihood function.
#'
#' @seealso [cmvgauss()]
#'
#' @param Q Inverse of a positive definite correlation matrix with unit diagonal. Can either be sparse or dense matrix.
#'
#' @return A copula object of class \code{mvcopula} for \code{\link{dmvcopula}}: a list with the
#'   log copula density \code{logc}, a function of a matrix \code{U} with one column per margin.
#'
#' @references
#' Song, P. X.-K. (2000) Multivariate dispersion models generated from Gaussian copula.
#' Scandinavian Journal of Statistics, 27, 305-320, doi:10.1111/1467-9469.00191.
#'
#' Rue, H. and Held, L. (2005) Gaussian Markov Random Fields: Theory and Applications.
#' Chapman and Hall/CRC, Boca Raton, doi:10.1201/9780203492024.
#'
#' @export
#' @import RTMB
#'
#' @examples
#' x <- c(0.5, 1); y <- c(1, 2); z <- c(0.2, 0.8)
#' d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE); d3 <- dbeta(z, 2, 1, log = TRUE)
#' p1 <- pnorm(x, 1); p2 <- pexp(y, 2); p3 <- pbeta(z, 2, 1)
#' R <- matrix(c(1,0.5,0.3,0.5,1,0.4,0.3,0.4,1), nrow = 3)
#'
#' ## Based on correlation matrix
#' dmvcopula(cbind(d1, d2, d3), cbind(p1, p2, p3), copula = cmvgauss(R), log = TRUE)
#'
#' ## Based on precision matrix
#' Q <- solve(R)
#' dmvcopula(cbind(d1, d2, d3), cbind(p1, p2, p3), copula = cgmrf(Q), log = TRUE)
#'
#' ## Parameterisation inside a model
#' # using RTMB::unstructured to get a valid correlation matrix
#' library(RTMB)
#' d <- 5 # dimension
#' cor_func <- unstructured(d)
#' npar <- length(cor_func$parms())
#' R <- cor_func$corr(rep(0.1, npar))
cgmrf <- function(Q) {
  if (nrow(Q) != ncol(Q)) {
    stop("Q must be a square matrix.")
  }

  d <- nrow(Q)

  ## if Q is dense, convert to sparse matrix
  if (is.matrix(Q)) {
    # Precompute log|Q| and the "precision minus I" matrix
    L <- chol(Q)
    logdetQ <- 2 * sum(log(diag(L)))
    Prec <- Q - AD(diag(d))

    f <- function(U) {
      if (ncol(U) != d) stop("Input dimension does not match correlation matrix R.")
      Z <- apply(U, 2, qnorm)

      quadform <- rowSums((Z %*% Prec) * Z)
      0.5 * logdetQ - 0.5 * quadform
    }

  } else {
    f <- function(U) {
      if (ncol(U) != d) stop("Input dimension does not match correlation matrix R.")
      Z <- apply(U, 2, qnorm)

      logdens <- RTMB::dgmrf(Z, Q = Q, log = TRUE)
      logdens <- logdens + 0.5 * rowSums(Z^2)
      logdens <- logdens + 0.5 * d * log(2 * pi)
      return(logdens)
    }
  }
  new_mvcopula("multivariate Gaussian", d, logc = f)
}
