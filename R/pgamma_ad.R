# Regularised lower incomplete gamma function P(shape, x) = pgamma(x, shape), for use in
# distribution functions. Outside AD this is stats::pgamma(). In AD context, RTMB's pgamma()
# is avoided for small x, where its second and third derivatives in x are not finite
# (x < 1, and NaN in the second derivative at x = 1 exactly; RTMB 2.0). These are needed by
# sdreport() and the Laplace approximation. For x < 2 the series
# P(a, x) = x^a e^(-x) sum_j x^j / ((a + 1) ... (a + j)) / Gamma(a + 1) is used instead; its
# terms are positive, and 24 of them give a relative truncation error below 1e-16 for any
# shape. For x <= 0 the result is 0.
# This is taped directly rather than as one $atomic() per element, which made OSA residuals
# almost three times slower.
pgamma_ad <- function(x, shape) {
  if (!ad_context()) return(stats::pgamma(x, shape = shape))

  a <- shape
  x0 <- 2
  pos <- 1 - smaller(x, 1e-300) # 1 if x > 0
  near <- pos * smaller(x, x0)
  far <- pos - near

  # Each branch is evaluated at a harmless point where it is not used, so that no infinite
  # or NaN derivative can reach the result (0 * NaN would still be NaN): the series at x = 1,
  # which is fine for it, and RTMB's pgamma() beyond x0. as.finite() keeps 0 * x finite for
  # x = +-Inf.
  xfin <- as.finite(x)
  xn <- near * xfin + (1 - near)
  term <- 1
  M <- 1
  for (j in 1:24) {
    term <- term * xn / (a + j)
    M <- M + term
  }
  series <- exp(a * log(xn) - xn - lgamma(a + 1)) * M

  xf <- far * xfin + (1 - far) * 2 * x0
  near * series + far * RTMB::pgamma(xf, shape = a, scale = 1)
}
