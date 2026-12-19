# Bivariate copula objects: the pieces of a copula as functions of (u, v), NULL where not available
new_bicopula <- function(family, parameters, logc = NULL, C = NULL, h1 = NULL, h2 = NULL) {
  structure(
    list(logc = logc,             # log copula density, log c(u, v)
         C = C,                   # copula distribution function C(u, v)
         h1 = h1,                 # P(V <= v | U = u) = dC/du
         h2 = h2,                 # P(U <= u | V = v) = dC/dv
         family = family,         # e.g. "Clayton", for printing
         parameters = parameters, # named list, for printing
         rotation = 0),           # set by rotate_bicopula(), for printing
    class = "bicopula")
}

# Rotates all pieces of a copula by 90, 180 or 270 degrees (counter-clockwise)
rotate_bicopula <- function(copula, rotation) {
  if (length(rotation) != 1 || !(rotation %in% c(0, 90, 180, 270))) {
    stop("rotation must be 0, 90, 180 or 270.")
  }
  if (rotation == 0) return(copula)

  logc <- copula$logc; C <- copula$C; h1 <- copula$h1; h2 <- copula$h2
  # a rotated piece exists only if its base piece does
  rot <- function(piece, f) if (is.null(piece)) NULL else f

  if (rotation == 90) { # (1 - U, V) follows the base copula
    out <- new_bicopula(copula$family, copula$parameters,
      logc = rot(logc, function(u, v) logc(1 - u, v)),
      C    = rot(C,    function(u, v) v - C(1 - u, v)),
      h1   = rot(h1,   function(u, v) h1(1 - u, v)),
      h2   = rot(h2,   function(u, v) 1 - h2(1 - u, v)))
  } else if (rotation == 180) { # (1 - U, 1 - V) follows the base copula: the survival copula
    out <- new_bicopula(copula$family, copula$parameters,
      logc = rot(logc, function(u, v) logc(1 - u, 1 - v)),
      C    = rot(C,    function(u, v) u + v - 1 + C(1 - u, 1 - v)),
      h1   = rot(h1,   function(u, v) 1 - h1(1 - u, 1 - v)),
      h2   = rot(h2,   function(u, v) 1 - h2(1 - u, 1 - v)))
  } else { # 270: (U, 1 - V) follows the base copula
    out <- new_bicopula(copula$family, copula$parameters,
      logc = rot(logc, function(u, v) logc(u, 1 - v)),
      C    = rot(C,    function(u, v) u - C(u, 1 - v)),
      h1   = rot(h1,   function(u, v) 1 - h1(u, 1 - v)),
      h2   = rot(h2,   function(u, v) h2(u, 1 - v)))
  }
  out$rotation <- rotation
  out
}

# Accepts a copula object, or a bare function(u, v) returning the log copula density
as_bicopula <- function(copula) {
  if (inherits(copula, "bicopula")) return(copula)
  if (is.function(copula)) return(new_bicopula("user-defined", list(), logc = copula))
  stop("copula must be a copula object such as cclayton(2), or a function returning the log copula density.")
}

# One line naming the copula, e.g. "Clayton copula, theta = 2, rotated by 90 degrees"
bicopula_label <- function(x) {
  # parameters as "name = value"; AD values cannot be shown, vectors only by their length
  pars <- character(0)
  nms <- names(x$parameters)
  for (k in seq_along(x$parameters)) {
    p <- x$parameters[[k]]
    if (inherits(p, "advector")) value <- "<AD>"
    else if (is.character(p)) value <- p
    else if (length(p) > 1) value <- paste(length(p), "values")
    else value <- format(signif(p, 4))
    # unnamed parameters, e.g. positional arguments of cjw(), print as their value
    pars <- c(pars, if (is.null(nms) || nms[k] == "") value else paste(nms[k], "=", value))
  }
  label <- paste(c(paste(x$family, "copula"), pars), collapse = ", ")
  if (x$rotation != 0) label <- paste0(label, ", rotated by ", x$rotation, " degrees")
  label
}

#' @export
#' @noRd
print.bicopula <- function(x, ...) {
  # the available pieces decide which margin types dcopula() can combine
  if (!is.null(x$C) && !is.null(x$h1) && !is.null(x$h2)) {
    margins <- "any combination of continuous and discrete"
  } else if (!is.null(x$h1) && !is.null(x$h2)) {
    margins <- "continuous, or one discrete"
  } else {
    margins <- "continuous only"
  }
  cat(bicopula_label(x), "\nMargins: ", margins, "\n", sep = "")
  invisible(x)
}

#' Plot a bivariate copula
#'
#' Draws contours of the density of a bivariate copula object, such as \code{cclayton(2)},
#' optionally with data.
#'
#' With \code{margins = "norm"} (the default), the contours are those of the joint density with
#' standard normal margins,
#' \deqn{f(x, y) = c\big(\Phi(x), \Phi(y)\big)\, \varphi(x)\, \varphi(y), \qquad -3 \le x, y \le 3,}
#' the usual way to show a copula: the Gaussian copula gives ellipses, and the shape of the tails
#' is easy to see. With \code{margins = "unif"}, they are the contours of the copula density
#' \eqn{c(u, v)} itself, on \eqn{0.01 \le u, v \le 0.99}. There the density can be huge in the
#' corners, so the contour levels span only the lower 90\% of its values on the grid, unless
#' \code{zlim} or \code{levels} is given.
#'
#' @param x a copula object of class \code{bicopula}, with numbers as parameters (for a fitted
#'   copula, build it again with the estimates).
#' @param margins \code{"norm"} for standard normal margins, \code{"unif"} for the unit square.
#' @param data optional two-column matrix of pseudo-observations \eqn{(u, v)} in \eqn{(0, 1)},
#'   for example \code{cbind(pnorm(x, mu1, sigma1), pnorm(y, mu2, sigma2))} from a fitted model,
#'   drawn as points on the same scale.
#' @param n number of grid points in each direction.
#' @param ... further arguments for \code{\link[graphics]{contour}}, such as \code{nlevels},
#'   \code{col}, \code{main} or \code{add = TRUE}.
#'
#' @return The grid and the density values, invisibly: a list with \code{x}, \code{y} and the
#'   matrix \code{z}, as for \code{contour()}.
#'
#' @seealso [dcopula()] for the copula constructors.
#'
#' @export
#' @importFrom graphics contour points
#'
#' @examples
#' plot(cclayton(2))
#' plot(cstudent(0.5, df = 3), margins = "unif")
#'
#' # with data, here simulated from the Gaussian copula
#' z1 <- rnorm(200); z2 <- 0.6 * z1 + 0.8 * rnorm(200)
#' plot(cgaussian(0.6), data = cbind(pnorm(z1), pnorm(z2)))
plot.bicopula <- function(x, margins = c("norm", "unif"), data = NULL, n = 100, ...) {
  margins <- match.arg(margins)
  if (any(vapply(x$parameters, function(p) inherits(p, "advector"), logical(1)))) {
    stop("The copula has AD parameters: build it again with the estimates to plot it.")
  }
  # grid on the plotting scale, and u, v = pnorm(grid) or the grid itself
  if (margins == "norm") grid <- seq(-3, 3, length.out = n) else grid <- seq(0.01, 0.99, length.out = n)
  to_u <- if (margins == "norm") stats::pnorm else identity
  xy <- expand.grid(x = grid, y = grid) # x varies fastest, as contour() expects of z
  logf <- x$logc(to_u(xy$x), to_u(xy$y))
  if (margins == "norm") logf <- logf + stats::dnorm(xy$x, log = TRUE) + stats::dnorm(xy$y, log = TRUE)
  z <- matrix(exp(logf), n, n)

  # title and axis labels, unless given in ...
  args <- list(...)
  if (is.null(args$main)) args$main <- bicopula_label(x)
  if (is.null(args$xlab)) args$xlab <- if (margins == "norm") "qnorm(u)" else "u"
  if (is.null(args$ylab)) args$ylab <- if (margins == "norm") "qnorm(v)" else "v"
  # on the unit square the density can be huge in the corners, which would put all levels there,
  # so the levels span only the lower 90% of the density values
  if (margins == "unif" && is.null(args$zlim)) args$zlim <- c(0, stats::quantile(z, 0.9))
  do.call(graphics::contour, c(list(x = grid, y = grid, z = z), args))
  if (!is.null(data)) {
    data <- as.matrix(data)
    if (margins == "norm") data <- stats::qnorm(data)
    graphics::points(data[, 1], data[, 2], pch = 16, cex = 0.5, col = "grey60")
    # the contours again, on top of the points, so that lines and labels stay readable
    args$add <- TRUE
    do.call(graphics::contour, c(list(x = grid, y = grid, z = z), args))
  }
  invisible(list(x = grid, y = grid, z = z))
}

# Multivariate copula objects: the log copula density as a function of a matrix U with one column per margin
new_mvcopula <- function(family, dim, logc) {
  structure(list(logc = logc,     # log copula density, log c(U)
                 family = family, # e.g. "multivariate Gaussian", for printing
                 dim = dim),      # number of margins
            class = "mvcopula")
}

#' @export
#' @noRd
print.mvcopula <- function(x, ...) {
  cat(x$family, " copula, dimension ", x$dim, "\n", sep = "")
  invisible(x)
}
