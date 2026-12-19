# Quantile function of a continuous distribution by root finding, for distributions whose
# quantile function has no closed form. Works with numbers and with AD (RTMB's uniroot() can be
# differentiated, also twice, with respect to p and the parameters).
#
# cdf(z, shape1, shape2, lower.tail) is the cdf of the standardised variable
# z = (q - location) / scale. It must be written with RTMB functions and must not branch on
# values, because it is taped once and the tape is replayed for every element.
root_quantile <- function(p, cdf, location = 0, scale = 1, shape1 = 0, shape2 = 0,
                          support = "real", lower.tail = TRUE, log.p = FALSE) {

  # lower and upper tail probabilities of the wanted quantile
  if (log.p) {
    pl <- exp(p)
    pu <- -expm1(p)
  } else {
    pl <- p
    pu <- 1 - p
  }
  if (!lower.tail) {
    tmp <- pl; pl <- pu; pu <- tmp
  }

  # the root is found for t with z = sinh(t) or z = exp(t), so that one fixed interval
  # covers the whole support, and z is found to a relative accuracy of about 1e-13
  if (support == "real") {
    to_z <- sinh
    interval <- c(-700, 700) # |z| up to 5e303, for heavy tails such as the t with small df
    z_low <- -Inf            # quantile for p = 0
  } else {
    to_z <- exp
    interval <- c(-700, 700) # z from 1e-304 to 1e304
    z_low <- 0
  }

  # standardised quantile for one element
  one_root <- function(pl, pu, shape1, shape2) {
    # above the median the upper tail is solved, which is exact there (no switch with if,
    # because the function is taped)
    up <- greater(pl, 0.5)
    f <- function(t) {
      z <- to_z(t)
      (1 - up) * (cdf(z, shape1, shape2, lower.tail = TRUE) - pl) +
        up * (pu - cdf(z, shape1, shape2, lower.tail = FALSE))
    }
    to_z(RTMB::uniroot(f, interval, tol = 1e-13)$root)
  }
  solve <- RTMB::Vectorize(one_root)

  # all inputs of the same length
  n <- max(length(pl), length(shape1), length(shape2))
  pl <- rep_len(pl, n)
  pu <- rep_len(pu, n)
  shape1 <- rep_len(shape1, n)
  shape2 <- rep_len(shape2, n)

  # p = 0, p = 1 and p outside [0, 1] have no root, so the median is found instead and
  # replaced at the end (only checked for numbers)
  is_num <- !inherits(pl, "advector")
  if (is_num) {
    pl0 <- pl
    pu0 <- pu
    no_root <- is.na(pl) | !(pl > 0 & pu > 0)
    pl[no_root] <- 0.5
    pu[no_root] <- 0.5
  }

  if (ad_context() || n < 30) {
    # in AD, Vectorize() tapes one_root once and replays it for every element;
    # for a few numbers it is a plain loop over stats::uniroot()
    z <- solve(pl, pu, shape1, shape2)
  } else {
    # many numbers: tape the vectorised solver and evaluate the tape once, which is about
    # 20 times faster than the loop (taping costs about 1.5 ms)
    i <- seq_len(n)
    x <- c(pl, pu, shape1, shape2)
    F <- RTMB::MakeTape(function(x) solve(x[i], x[n + i], x[2 * n + i], x[3 * n + i]), x)
    z <- F(x)
  }

  # the ends of the support for p = 0 or 1, and NaN for p outside [0, 1] or NA
  if (is_num) {
    z[no_root] <- NaN
    z[pl0 == 0] <- z_low
    z[pu0 == 0] <- Inf
  }

  location + scale * z
}
