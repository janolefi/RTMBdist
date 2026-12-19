# Shared pieces of the quantile functions of the count families: input handling, an integer
# search (by bisection of the cdf, or by summing the mass function upwards), and closed forms for zero-truncated, zero-inflated
# and hurdle families built on a base distribution. All work with plain numbers only, since a
# count's quantile is a step function without a useful derivative.

# p as lower-tail probabilities; stops for AD values and for p outside [0, 1]
count_q_input <- function(p, lower.tail, log.p, name, ...) {
  args <- c(list(p), list(...))
  if (any(vapply(args, function(a) inherits(a, "advector"), logical(1)))) {
    stop(name, "() is not available for AD values.")
  }
  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p
  if (any(!is.na(p) & (p < 0 | p > 1))) stop("p must be in [0,1]")
  p
}

# Smallest integer k with cdf(k) >= p. cdf is a function of a vector k with one value per
# element of p, so that parameters with one value per element stay aligned. p = 0 and p = 1
# give the ends of the support directly.
count_quantile <- function(p, cdf, lower_end = 0, upper_end = Inf) {
  n <- length(p)
  out <- rep(NA_real_, n)
  out[which(p == 0)] <- rep_len(lower_end, n)[which(p == 0)]
  out[which(p == 1)] <- rep_len(upper_end, n)[which(p == 1)]
  todo <- !is.na(p) & p > 0 & p < 1
  if (!any(todo)) return(out)

  # the cdf is evaluated at all elements, so the others get a placeholder probability
  u <- ifelse(todo, p, 0.5)
  upper <- rep(0, n); lower <- rep(-1, n)
  Fupper <- cdf(upper)
  repeat { # double the bracket upwards until cdf(upper) >= u ...
    low <- Fupper < u
    if (!any(low)) break
    if (any(upper[low] > 1e7)) stop("The quantile search exceeded 1e7.")
    upper[low] <- 2 * upper[low] + 1
    Fnew <- cdf(upper)
    # rounding can keep the cdf below a u close to 1: then u is lowered to the largest attainable value
    stuck <- low & Fnew <= Fupper
    # but a gap larger than rounding means the summed cdf has only stalled, not ended
    if (any(u[stuck] - Fnew[stuck] > 1e-13)) {
      stop("The quantile search exceeded the accuracy of the distribution function.")
    }
    u[stuck] <- Fnew[stuck]
    Fupper <- Fnew
  }
  for (i in 1:60) { # ... and downwards until cdf(lower) < u (the support may be negative)
    high <- cdf(lower) >= u
    if (!any(high)) break
    lower[high] <- 2 * lower[high] - 1
  }
  while (any(upper - lower > 1)) { # integer bisection
    mid <- floor((lower + upper) / 2)
    up <- cdf(mid) >= u
    upper <- ifelse(up, mid, upper)
    lower <- ifelse(up, lower, mid)
  }
  out[todo] <- upper[todo]
  out
}

# Smallest integer k with cdf(k) >= p, found by summing the probability mass function upwards,
# for families whose cdf is itself such a sum or is expensive: each term is computed once,
# instead of the cdf being re-evaluated at every step of a bisection. dfun and pfun are the
# family's d and p functions, pars a named list of their parameters with one value per element
# of p. The walk starts at the lower end of the support or, where there is none, at start
# (below the bulk of the distribution, with one evaluation of pfun there).
count_walk <- function(p, dfun, pfun, pars, lower_end = 0, upper_end = Inf, start = lower_end - 1) {
  n <- length(p)
  upper_end <- rep_len(upper_end, n)
  out <- rep(NA_real_, n)
  out[which(p == 0)] <- lower_end
  out[which(p == 1)] <- upper_end[which(p == 1)]
  todo <- which(!is.na(p) & p > 0 & p < 1)
  if (!length(todo)) return(out)
  # d and p functions at k for the elements i
  d_at <- function(k, i) do.call(dfun, c(list(k), lapply(pars, function(x) x[i])))
  p_at <- function(k, i) do.call(pfun, c(list(k), lapply(pars, function(x) x[i])))

  u <- p[todo]
  k <- rep_len(start, n)[todo] # current position, where the cdf is S
  if (is.finite(lower_end)) {
    S <- rep(0, length(todo))
  } else {
    # pfun once per distinct start and parameter set, as it may be expensive
    key <- do.call(paste, c(list(k), lapply(pars, function(x) x[todo])))
    first <- which(!duplicated(key))
    S <- p_at(k[first], todo[first])[match(key, key[first])]
  }
  gap <- 1
  while (any(high <- S >= u)) { # a start not below the quantile steps down by doubling gaps
    if (gap > 1e7) stop("The quantile search exceeded 1e7.")
    k[high] <- k[high] - gap
    S[high] <- p_at(k[high], todo[high])
    gap <- 2 * gap
  }
  klast <- k # where the summed cdf last grew
  near <- rep(FALSE, n) # results close to a jump of the cdf, checked against pfun below

  B <- 16 # the mass function is evaluated in blocks of B values, doubling each round
  while (length(todo)) {
    if (any(k > 1e7)) stop("The quantile search exceeded 1e7.")
    kk <- outer(k, 1:B, "+") # the next B values, one row per element
    up <- upper_end[todo]
    d <- matrix(d_at(pmin(kk, up), rep(todo, B)), ncol = B) * (kk <= up) # no mass beyond the end
    # the cdf at those values, summed in order from S as in the family's p function
    cum <- matrix(apply(cbind(S, d), 1, cumsum), ncol = B + 1, byrow = TRUE)[, -1, drop = FALSE]
    grew <- cum > cbind(S, cum[, -B, drop = FALSE])
    klast <- ifelse(rowSums(grew) > 0, k + max.col(grew * 1, ties.method = "last"), klast)

    hit <- cum >= u
    found <- rowSums(hit) > 0
    j <- max.col(hit * 1, ties.method = "first") # first value with cdf >= u, where found
    Fk <- cum[cbind(seq_along(j), j)]
    Fprev <- ifelse(j > 1, cum[cbind(seq_along(j), pmax(j - 1, 1))], S)
    # a block that adds nothing means the summed cdf has stalled below u: within rounding
    # of u, take where it last grew, otherwise the cdf is not accurate enough
    stalled <- !found & cum[, B] <= S
    if (any(u[stalled] - S[stalled] > 1e-13)) {
      stop("The quantile search exceeded the accuracy of the distribution function.")
    }
    done <- found | stalled
    out[todo[done]] <- ifelse(found, k + j, klast)[done]
    near[todo[done]] <- (stalled | Fk - u <= 1e-9 * u | u - Fprev <= 1e-9 * u)[done]

    # the others go on from the end of this block
    keep <- !done
    k <- k[keep] + B; S <- cum[keep, B]; klast <- klast[keep]; u <- u[keep]; todo <- todo[keep]
    B <- max(16, min(2 * B, 1e7 %/% max(1, length(todo)))) # at most 1e7 values per block
  }
  # close to a jump, the summed cdf and pfun can differ by rounding: one step against pfun
  i <- which(near)
  if (length(i)) out[i] <- count_q_polish(out[i], p[i], function(kk) p_at(kk, i), lower_end)
  out
}

# The closed forms below can be one off at the jumps of the cdf, as rescaling p rounds.
# One step against the family's own cdf pfam makes k the smallest with pfam(k) >= p; calling
# pfam also checks the parameters.
count_q_polish <- function(k, p, pfam, lower_end) {
  up <- pfam(k) < p # too small
  k <- ifelse(is.finite(k) & !is.na(up) & up, k + 1, k)
  down <- k > lower_end & pfam(k - 1) >= p # not the smallest
  ifelse(is.finite(k) & !is.na(down) & down, k - 1, k)
}

# Zero-truncated: F_zt(k) = (F(k) - F(0)) / (1 - F(0)), so q_zt(p) = q(F(0) + p (1 - F(0))).
# F0 is the base probability of zero, qbase the base quantile function, pfam the family's
# cdf (NULL for no polishing); the max guards rounding.
zt_quantile <- function(p, F0, qbase, pfam = NULL) {
  k <- pmax(1, qbase(F0 + p * (1 - F0)))
  if (is.null(pfam)) k else count_q_polish(k, p, pfam, 1)
}

# Zero-inflated with extra zero probability zeroprob: zero up to P(0), the base quantile above
zi_quantile <- function(p, zeroprob, F0, qbase, pfam = NULL) {
  zero <- p <= zeroprob + (1 - zeroprob) * F0
  # rescaled p for the base; 0 where the result is zero anyway (also avoids 0 / 0 for zeroprob = 1)
  pbase <- ifelse(zero, 0, pmin((p - zeroprob) / (1 - zeroprob), 1))
  k <- ifelse(zero, 0, qbase(pbase))
  if (is.null(pfam)) k else count_q_polish(k, p, pfam, 0)
}

# Hurdle with P(0) = zeroprob: zero up to zeroprob, the zero-truncated quantile above
hurdle_quantile <- function(p, zeroprob, F0, qbase, pfam = NULL) {
  zero <- p <= zeroprob
  pzt <- ifelse(zero, 0, pmin((p - zeroprob) / (1 - zeroprob), 1))
  k <- ifelse(zero, 0, zt_quantile(pzt, F0, qbase))
  if (is.null(pfam)) k else count_q_polish(k, p, pfam, 0)
}
