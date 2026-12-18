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

#' @export
#' @noRd
print.bicopula <- function(x, ...) {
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
  first <- paste(c(paste(x$family, "copula"), pars), collapse = ", ")
  if (x$rotation != 0) first <- paste0(first, ", rotated by ", x$rotation, " degrees")

  # the available pieces decide which margin types dcopula() can combine
  if (!is.null(x$C) && !is.null(x$h1) && !is.null(x$h2)) {
    margins <- "any combination of continuous and discrete"
  } else if (!is.null(x$h1) && !is.null(x$h2)) {
    margins <- "continuous, or one discrete"
  } else {
    margins <- "continuous only"
  }
  cat(first, "\nMargins: ", margins, "\n", sep = "")
  invisible(x)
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
