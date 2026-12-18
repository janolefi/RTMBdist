# Finite-difference checks of a copula object's pieces:
# h1 = dC/du, h2 = dC/dv and c = dh1/dv
check_pieces <- function(cop, u, v, e = 1e-5, tol = 1e-6) {
  expect_equal(cop$h1(u, v), (cop$C(u + e, v) - cop$C(u - e, v)) / (2 * e), tolerance = tol)
  expect_equal(cop$h2(u, v), (cop$C(u, v + e) - cop$C(u, v - e)) / (2 * e), tolerance = tol)
  expect_equal(exp(cop$logc(u, v)), (cop$h1(u, v + e) - cop$h1(u, v - e)) / (2 * e), tolerance = tol)
}
