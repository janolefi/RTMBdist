# Tests for the Gumbel distribution

test_that("gumbel passes standard distribution checks (location=0, scale=1)", {
  check_continuous_dist(
    dfun  = dgumbel,
    pfun  = pgumbel,
    qfun  = qgumbel,
    xs    = c(-1, 0, 1, 2, 4),
    location = 0, scale = 1
  )
})

test_that("gumbel passes standard distribution checks (location=2, scale=3)", {
  check_continuous_dist(
    dfun  = dgumbel,
    pfun  = pgumbel,
    qfun  = qgumbel,
    xs    = c(-2, 0, 2, 5, 8),
    location = 2, scale = 3
  )
})

test_that("gumbel AD gradient has no NaN", {
  check_ad_gradient(dgumbel, rgumbel, location = 5, scale = 2)
})

test_that("gumbel functions accept vector scale", {
  sc <- c(1, 2, 3)
  expect_equal(pgumbel(qgumbel(0.3, 0, sc), 0, sc), rep(0.3, 3))
  expect_equal(dgumbel(1, 0, sc), exp(-1 / sc - exp(-1 / sc)) / sc)
  expect_length(rgumbel(3, 0, sc), 3)
  expect_error(qgumbel(0.3, 0, c(1, -1)), "positive")
})
