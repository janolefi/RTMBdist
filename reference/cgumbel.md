# Gumbel copula

Constructs the bivariate Gumbel copula as a copula object for
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md),
which can combine any continuous and discrete margins with it.

## Usage

``` r
cgumbel(theta, rotation = 0)

Cgumbel(theta)
```

## Arguments

- theta:

  Dependence parameter (\\\theta \geq 1\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Value

`cgumbel()` returns a copula object of class `bicopula`: a list with the
log density `logc`, the distribution function `C` and the h-functions
`h1` and `h2`, each a function of `(u, v)`. `Cgumbel()` returns the
distribution function.

## Details

With \\\tilde u = -\log u\\, \\\tilde v = -\log v\\, \\S = \tilde
u^\theta + \tilde v^\theta\\ and \\A = S^{1/\theta}\\, the Gumbel copula
has distribution function \$\$C(u,v) = e^{-A}, \quad \theta \geq 1,\$\$
density \$\$c(u,v) = \frac{e^{-A}}{uv} \\ (\tilde u \tilde v)^{\theta -
1} S^{1/\theta - 2} (A + \theta - 1)\$\$ and h-functions \$\$h_1(v \mid
u) = \frac{\partial C}{\partial u} = \frac{e^{-A}}{u} \\ \tilde
u^{\theta - 1} S^{1/\theta - 1},\$\$ with \\h_2(u \mid v)\\ the same
with \\u\\ and \\v\\ swapped. \\\theta = 1\\ is independence. Its
dependence is positive and strongest in the upper tail; a rotation by 90
or 270 degrees gives negative dependence, a rotation by 180 degrees
dependence in the lower tail (see
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)).
\\\log S\\ is computed with
[`logspace_add()`](https://rdrr.io/pkg/RTMB/man/Distributions.html), so
the pieces stay finite for strong dependence.

`Cgumbel()` is deprecated: use `cgumbel(theta)$C`, or
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
with `discrete = TRUE` for two discrete margins.

## References

Gumbel, E. J. (1960) Bivariate exponential distributions. Journal of the
American Statistical Association, 55, 698-707,
doi:10.1080/01621459.1960.10483368.

Hougaard, P. (1986) A class of multivariate failure time distributions.
Biometrika, 73, 671-678, doi:10.1093/biomet/73.3.671.

Nelsen, R. B. (2006) An Introduction to Copulas. 2nd edition. Springer,
New York, doi:10.1007/0-387-28678-0.

## See also

[`cgaussian()`](https://janolefi.github.io/RTMBdist/reference/cgaussian.md),
[`cclayton()`](https://janolefi.github.io/RTMBdist/reference/cclayton.md),
[`cfrank()`](https://janolefi.github.io/RTMBdist/reference/cfrank.md),
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
x <- c(0.5, 1); y <- c(0.2, 0.4)
d1 <- dnorm(x, 1, log = TRUE); d2 <- dbeta(y, 2, 1, log = TRUE)
p1 <- pnorm(x, 1); p2 <- pbeta(y, 2, 1)
dcopula_custom(d1, d2, p1, p2, copula = cgumbel(1.5), log = TRUE)
#> [1] -1.751222 -1.135706

# two counts
y1 <- c(0, 4); y2 <- c(2, 5)
d1 <- dpois(y1, 3, log = TRUE); d2 <- dpois(y2, 3, log = TRUE)
p1 <- ppois(y1, 3); p2 <- ppois(y2, 3)
dcopula_custom(d1, d2, p1, p2, copula = cgumbel(1.5), discrete = TRUE, log = TRUE)
#> [1] -4.323533 -3.718513
```
