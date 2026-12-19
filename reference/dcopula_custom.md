# Joint density under a bivariate copula, from custom margins

Computes the joint density, probability mass function or mixed density
of two margins joined by a copula, from the margins' densities and
distribution functions at the observations. Each margin can be
continuous or discrete, e.g. a step length and a count, or two counts.

## Usage

``` r
dcopula_custom(
  d1,
  d2,
  p1,
  p2,
  copula = cgaussian(0),
  log = FALSE,
  discrete = FALSE
)
```

## Arguments

- d1, d2:

  Marginal densities (continuous margins) or probability mass functions
  (discrete margins) at the observations. If `log = TRUE`, supply them
  on the log scale, for either type of margin.

- p1, p2:

  Marginal distribution functions \\F_1(x)\\, \\F_2(y)\\ at the
  observations, not on the log scale.

- copula:

  A copula object from one of the constructors listed on the help page
  of
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md),
  e.g. `cclayton(2)`. Alternatively, a function of `(u, v)` returning
  the log copula density; such a function can only be used with two
  continuous margins.

- log:

  Logical; if `TRUE`, `d1` and `d2` are on the log scale and the log
  joint density is returned.

- discrete:

  Logical of length 1 or 2: which margins are discrete. A single value
  applies to both margins, so `discrete = TRUE` means two discrete
  margins and `discrete = c(FALSE, TRUE)` a continuous first and a
  discrete second margin.

## Value

Joint density, probability or mixed density (or their logarithm), one
value per observation.

## Details

This is the explicit form of
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
for margins of your own, e.g. mixtures. As it only sees the margins'
values, it cannot simulate in RTMB's
[`simulate()`](https://rdrr.io/r/stats/simulate.html);
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
with margin objects can. Do not mark the observations with
[`OBS()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html) here: the
marginal d-functions would then draw each margin on its own,
independently of the copula.

Write \\u = F_1(x)\\ and \\v = F_2(y)\\ for the marginal distribution
functions at the observations, and \\u^- = F_1(x^-)\\, \\v^- =
F_2(y^-)\\ for their left limits: for a count, \\F(y^-) = F(y - 1) =
F(y) - f(y)\\; for a continuous margin, \\F(y^-) = F(y)\\. With the
copula's distribution function \\C(u, v)\\, its density \\c(u, v)\\ and
its h-functions \$\$h_1(v \mid u) = \frac{\partial C(u, v)}{\partial u}
= P(V \le v \mid U = u), \qquad h_2(u \mid v) = \frac{\partial C(u,
v)}{\partial v} = P(U \le u \mid V = v),\$\$ the joint density is in
every case \$\$f(x, y) = f_1(x) \\ f_2(y) \\ \bar c(x, y),\$\$ where
\\f_1\\, \\f_2\\ are the marginal densities or probability mass
functions and \\\bar c\\ is the copula density averaged over the cell of
the observation:

- both continuous: \\\bar c = c(u, v)\\, the copula density itself;

- first continuous, second discrete: \$\$\bar c = \frac{h_1(v \mid u) -
  h_1(v^- \mid u)}{v - v^-},\$\$ so that \\f(x, y) = f_1(x) P(Y = y \mid
  X = x)\\;

- first discrete, second continuous: \$\$\bar c = \frac{h_2(u \mid v) -
  h_2(u^- \mid v)}{u - u^-};\$\$

- both discrete: \$\$\bar c = \frac{C(u, v) - C(u^-, v) - C(u, v^-) +
  C(u^-, v^-)}{(u - u^-)(v - v^-)},\$\$ so that \\f(x, y) = P(X = x, Y =
  y)\\.

In the discrete cases, \\v - v^- = f_2(y)\\ and \\u - u^- = f_1(x)\\, so
`d1` and `d2` also give the lower ends of the cells. See Nelsen (2006)
and Joe (2014) for copulas in general, Genest and Nešlehová (2007) for
discrete margins, Song et al. (2009) and Stöber et al. (2015) for mixed
margins, and Aas et al. (2009) for h-functions.

For numerical stability, all arguments of the copula are kept within
\\\[\epsilon, 1 - \epsilon\]\\ with \\\epsilon\\ the machine precision.
Far in the tails, rounding can make the difference of h-functions or
distribution functions zero; \\\bar c\\ is therefore bounded below by
\\\epsilon\\. Bounding \\\bar c\\ rather than the probability keeps the
gradient through the margins, so an optimiser started far from the
optimum does not stall.

The marginal densities and distribution functions must be differentiable
for automatic differentiation (AD) to work.

## References

Nelsen, R. B. (2006) An Introduction to Copulas. 2nd edition. Springer,
New York, doi:10.1007/0-387-28678-0.

Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC,
Boca Raton, doi:10.1201/b17116.

Genest, C. and Nešlehová, J. (2007) A primer on copulas for count data.
ASTIN Bulletin, 37, 475-515, doi:10.2143/AST.37.2.2024077.

Song, P. X.-K., Li, M. and Yuan, Y. (2009) Joint regression analysis of
correlated data using Gaussian copulas. Biometrics, 65, 60-68,
doi:10.1111/j.1541-0420.2008.01058.x.

Stöber, J., Hong, H. G., Czado, C. and Ghosh, P. (2015) Comorbidity of
chronic diseases in the elderly: Patterns identified by a copula design
for mixed responses. Computational Statistics and Data Analysis, 88,
28-39, doi:10.1016/j.csda.2015.02.001.

Aas, K., Czado, C., Frigessi, A. and Bakken, H. (2009) Pair-copula
constructions of multiple dependence. Insurance: Mathematics and
Economics, 44, 182-198, doi:10.1016/j.insmatheco.2007.02.001.

Czado, C. (2019) Analyzing Dependent Data with Vine Copulas. Lecture
Notes in Statistics. Springer, Cham, doi:10.1007/978-3-030-13785-4.

## See also

[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
for margin objects, simulation, the available copulas and rotations;
[`dmvcopula()`](https://janolefi.github.io/RTMBdist/reference/dmvcopula.md)
for more than two margins.

## Examples

``` r
# Normal + exponential margins with a Gaussian copula
x <- c(0.5, 1); y <- c(1, 2)
d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE)
p1 <- pnorm(x, 1); p2 <- pexp(y, 2)
dcopula_custom(d1, d2, p1, p2, copula = cgaussian(0.5), log = TRUE)
#> [1] -2.818014 -4.809862

# Normal margin + Poisson count with a Clayton copula
y <- c(0, 3)
d2 <- dpois(y, 2, log = TRUE); p2 <- ppois(y, 2)
dcopula_custom(d1, d2, p1, p2, copula = cclayton(2), discrete = c(FALSE, TRUE), log = TRUE)
#> [1] -3.756937 -2.525456

# the same with the count first
dcopula_custom(d2, d1, p2, p1, copula = cclayton(2), discrete = c(TRUE, FALSE), log = TRUE)
#> [1] -3.756937 -2.525456

# two Poisson counts with a Frank copula
y1 <- c(1, 4); y2 <- c(0, 3)
d1 <- dpois(y1, 3, log = TRUE); d2 <- dpois(y2, 2, log = TRUE)
p1 <- ppois(y1, 3); p2 <- ppois(y2, 2)
dcopula_custom(d1, d2, p1, p2, copula = cfrank(4), discrete = TRUE, log = TRUE)
#> [1] -3.066399 -3.070425

# negative dependence with a rotated Gumbel copula
cop <- cgumbel(1.5, rotation = 90)
cop
#> Gumbel copula, theta = 1.5, rotated by 90 degrees
#> Margins: any combination of continuous and discrete
dcopula_custom(d1, d2, p1, p2, copula = cop, discrete = TRUE, log = TRUE)
#> [1] -5.159877 -3.863207
```
