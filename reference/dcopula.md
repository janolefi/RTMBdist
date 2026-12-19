# Joint density under a bivariate copula

Computes the joint density, probability mass function or mixed density
of two observations whose margins are joined by a copula. Each margin
can be continuous or discrete, e.g. a step length and a count, or two
counts. The margins are given as margin objects made by
[`marg`](https://janolefi.github.io/RTMBdist/reference/marg.md), so each
is stated once, by its distribution and parameters.

## Usage

``` r
dcopula(y1, y2, margin1, margin2, copula = cgaussian(0), log = FALSE, ...)
```

## Arguments

- y1, y2:

  The observations of the first and second margin.

- margin1, margin2:

  Margin objects from
  [`marg`](https://janolefi.github.io/RTMBdist/reference/marg.md), e.g.
  `marg("pois", lambda = 4)`. Whether a margin is discrete is part of
  the margin object.

- copula:

  A copula object from one of the constructors listed below, e.g.
  `cclayton(2)`.

- log:

  Logical; if `TRUE`, the log joint density is returned.

- ...:

  Only for the deprecated call with densities and distribution
  functions, see below.

## Value

Joint density, probability or mixed density (or their logarithm), one
value per observation.

## Details

With marginal densities or probability mass functions \\f_1\\, \\f_2\\,
the joint density is \\f(y_1, y_2) = f_1(y_1) \\ f_2(y_2) \\ \bar c(y_1,
y_2)\\, where \\\bar c\\ is the copula density averaged over the cell of
the observation: the copula density itself for two continuous margins,
and a difference of h-functions or of distribution functions when a
margin is discrete. `dcopula()` evaluates the margins and passes them on
to
[`dcopula_custom`](https://janolefi.github.io/RTMBdist/reference/dcopula_custom.md),
whose help page gives all four cases and their formulas. For margins
that [`marg`](https://janolefi.github.io/RTMBdist/reference/marg.md)
cannot describe, such as mixtures, use
[`dcopula_custom`](https://janolefi.github.io/RTMBdist/reference/dcopula_custom.md)
directly.

Calling `dcopula(d1, d2, p1, p2, copula, log, discrete)` with densities
and distribution functions, as in earlier versions of RTMBdist, is
deprecated: it still works, passes the call on to
[`dcopula_custom`](https://janolefi.github.io/RTMBdist/reference/dcopula_custom.md)
and warns once per session. Such a model cannot be simulated:
observations marked with
[`OBS()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html) would be
drawn independently by the marginal d-functions.

## Simulation

In an RTMB model, observations marked with
[`OBS()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html) are simulated
by the model object's
[`simulate()`](https://rdrr.io/r/stats/simulate.html), e.g. for a
parametric bootstrap or to check a model. `dcopula()` draws both
observations jointly, or one given the other if only one is marked, so
the simulated data have the copula's dependence. It uses conditional
inversion: draw \\u\\ and \\w\\ uniformly, solve \\h_1(v \mid u) = w\\
for \\v\\, and set \\y_1 = F_1^{-1}(u)\\, \\y_2 = F_2^{-1}(v)\\ (Joe
2014, Czado 2019). If \\y_1\\ is observed, \\u = F_1(y_1)\\ for a
continuous margin and a uniform draw between \\F_1(y_1^-)\\ and
\\F_1(y_1)\\ for a count. The h-function is inverted numerically, so
every copula with h-functions can be simulated, rotated or not. A
continuous margin needs a quantile function (`q<family>`); a discrete
margin without one is inverted by a search over its distribution
function.

## Copula objects

A copula object (class `bicopula`) is a list with the copula's pieces,
each a function of `(u, v)`: the log density `logc`, the distribution
function `C` and the h-functions `h1` and `h2`. All pieces take their
arguments in the order `(u, v)`, so `h1(u, v)` returns \\h_1(v \mid u)\\
and `h2(u, v)` returns \\h_2(u \mid v)\\. A piece that is not available
is `NULL`, and `dcopula()` stops if a case needs it. Printing a copula
object shows its parameters and which margins it can combine. Available
constructors:

- [`cgaussian`](https://janolefi.github.io/RTMBdist/reference/cgaussian.md)`(rho)`:
  Gaussian copula

- [`cstudent`](https://janolefi.github.io/RTMBdist/reference/cstudent.md)`(rho, df)`:
  t copula (slow with two discrete margins)

- [`cclayton`](https://janolefi.github.io/RTMBdist/reference/cclayton.md)`(theta)`:
  Clayton copula

- [`cgumbel`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md)`(theta)`:
  Gumbel copula

- [`cfrank`](https://janolefi.github.io/RTMBdist/reference/cfrank.md)`(theta)`:
  Frank copula

- [`cjoe`](https://janolefi.github.io/RTMBdist/reference/cjoe.md)`(theta)`:
  Joe copula

- [`cbb1`](https://janolefi.github.io/RTMBdist/reference/cbb1.md)`(theta, delta)`,
  [`cbb6`](https://janolefi.github.io/RTMBdist/reference/cbb6.md)`(theta, delta)`,
  [`cbb7`](https://janolefi.github.io/RTMBdist/reference/cbb7.md)`(theta, delta)`,
  [`cbb8`](https://janolefi.github.io/RTMBdist/reference/cbb8.md)`(theta, delta)`:
  two-parameter Archimedean copulas, combining the Clayton, Gumbel, Joe
  and Frank copulas

- [`ctawn`](https://janolefi.github.io/RTMBdist/reference/ctawn.md)`(theta, psi1, psi2)`:
  asymmetric Tawn copula, not exchangeable

- [`cindep()`](https://janolefi.github.io/RTMBdist/reference/cindep.md):
  independence copula (no rotation)

For a circular and a linear margin, such as turning angles and step
lengths, with the circular margin first:

- [`cjw`](https://janolefi.github.io/RTMBdist/reference/cjw.md)`(g, ...)`:
  Johnson-Wehrly copula with a circular binding density such as
  [`dvm`](https://janolefi.github.io/RTMBdist/reference/vm.md) or
  [`dwrpcauchy`](https://janolefi.github.io/RTMBdist/reference/wrpcauchy.md)
  (continuous margins only)

- [`cfold`](https://janolefi.github.io/RTMBdist/reference/cfold.md)`(copula)`:
  folds one of the copulas above into one that is symmetric in the sign
  of the angle

## Rotations

Every constructor has an argument `rotation`, which rotates the copula
counter-clockwise by 0, 90, 180 or 270 degrees. Rotations by 90 and 270
degrees turn positive into negative dependence, which the Clayton and
Gumbel copulas cannot model otherwise; a rotation by 180 degrees gives
the survival copula, which moves the stronger tail dependence to the
other tail. Following the convention of Czado (2019), for a base copula
\\C\\ the rotated copulas are

- 90 degrees: \\C\_{90}(u, v) = v - C(1 - u, v)\\

- 180 degrees: \\C\_{180}(u, v) = u + v - 1 + C(1 - u, 1 - v)\\

- 270 degrees: \\C\_{270}(u, v) = u - C(u, 1 - v)\\

with densities and h-functions

- 90 degrees: \\c\_{90}(u, v) = c(1 - u, v)\\, \\h\_{1,90}(v \mid u) =
  h_1(v \mid 1 - u)\\, \\h\_{2,90}(u \mid v) = 1 - h_2(1 - u \mid v)\\

- 180 degrees: \\c\_{180}(u, v) = c(1 - u, 1 - v)\\, \\h\_{1,180}(v
  \mid u) = 1 - h_1(1 - v \mid 1 - u)\\, \\h\_{2,180}(u \mid v) = 1 -
  h_2(1 - u \mid 1 - v)\\

- 270 degrees: \\c\_{270}(u, v) = c(u, 1 - v)\\, \\h\_{1,270}(v \mid u)
  = 1 - h_1(1 - v \mid u)\\, \\h\_{2,270}(u \mid v) = h_2(u \mid 1 -
  v)\\

## References

Nelsen, R. B. (2006) An Introduction to Copulas. 2nd edition. Springer,
New York, doi:10.1007/0-387-28678-0.

Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC,
Boca Raton, doi:10.1201/b17116.

Czado, C. (2019) Analyzing Dependent Data with Vine Copulas. Lecture
Notes in Statistics. Springer, Cham, doi:10.1007/978-3-030-13785-4.

## See also

[`marg()`](https://janolefi.github.io/RTMBdist/reference/marg.md) for
the margins,
[`dcopula_custom()`](https://janolefi.github.io/RTMBdist/reference/dcopula_custom.md)
for margins of your own,
[`dmvcopula()`](https://janolefi.github.io/RTMBdist/reference/dmvcopula.md)
for more than two margins.

## Examples

``` r
# a normal margin and a Poisson count with a Clayton copula
y1 <- c(0.5, 1); y2 <- c(0, 3)
dcopula(y1, y2, marg("norm", mean = 1), marg("pois", lambda = 2), cclayton(2), log = TRUE)
#> [1] -3.756937 -2.525456

# two counts with negative dependence: a rotated Gumbel copula
dcopula(c(1, 4), c(0, 3), marg("pois", lambda = 3), marg("nbinom2", mu = 2, size = 1),
        cgumbel(1.5, rotation = 90), log = TRUE)
#> [1] -3.977642 -4.426406

# fitting and simulating an RTMB model with a normal margin and a count
set.seed(1)
dat <- list(y1 = rnorm(200, 2), y2 = rpois(200, 3))
nll <- function(par) {
  getAll(par, dat)
  y1 <- OBS(y1); y2 <- OBS(y2) # marked as observations, so they can be simulated
  -sum(dcopula(y1, y2, marg("norm", mean = mu), marg("pois", lambda = exp(loglam)),
               cgaussian(tanh(a)), log = TRUE))
}
obj <- MakeADFun(nll, list(mu = 0, loglam = 0, a = 0), silent = TRUE)
opt <- nlminb(obj$par, obj$fn, obj$gr)
sim <- obj$simulate(opt$par) # new y1 and y2, drawn jointly
head(cbind(sim$y1, sim$y2))
#>           [,1] [,2]
#> [1,] 3.1104224    5
#> [2,] 0.2167592    6
#> [3,] 3.9316362    1
#> [4,] 2.6951622    4
#> [5,] 1.4329842    7
#> [6,] 2.4956031    7
```
