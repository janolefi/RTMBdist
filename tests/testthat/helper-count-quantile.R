# Checks a count quantile function qfun against its distribution function pfun.
# pars: named list of parameters, each of length 1. lower_end: quantile at p = 0.
check_count_q <- function(qfun, pfun, pars, lower_end) {
  call_q <- function(p, ...) do.call(qfun, c(list(p), pars, list(...)))
  call_p <- function(k) do.call(pfun, c(list(k), pars))
  ps <- c(1e-12, 0.01, 0.3, 0.5, 0.9, 0.999, 1 - 1e-12)

  expect_equal(call_q(0), lower_end)
  # smallest k with F(k) >= p
  k <- call_q(ps)
  expect_true(all(call_p(k) >= ps))
  expect_true(all(call_p(k - 1) < ps))

  # tails and log scale
  mid <- c(0.01, 0.3, 0.5, 0.9)
  expect_equal(call_q(1 - mid, lower.tail = FALSE), call_q(mid))
  expect_equal(call_q(log(mid), log.p = TRUE), call_q(mid))

  # NA, and p outside [0, 1]
  expect_true(is.na(call_q(c(0.2, NA))[2]))
  expect_error(call_q(1.5), "p must be in")

  # one parameter of length 2 (the first, doubled and changed slightly), p of length 1
  pars2 <- pars
  first <- names(pars)[1]
  pars2[[first]] <- c(pars[[first]], pars[[first]] * 1.5)
  if (first == "size") pars2$size <- c(pars$size, pars$size + 3) # integer sizes
  both <- do.call(qfun, c(list(0.7), pars2))
  expect_length(both, 2)
  pars_b <- pars; pars_b[[first]] <- pars2[[first]][2]
  expect_equal(both, c(call_q(0.7), do.call(qfun, c(list(0.7), pars_b))))
}
