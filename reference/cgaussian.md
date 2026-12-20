# Gaussian copula

Constructs the bivariate Gaussian copula as a copula object for
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Usage

``` r
cgaussian(rho = 0, rotation = 0, sparse = TRUE)
```

## Arguments

- rho:

  Correlation parameter (\\-1 \< \rho \< 1\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

- sparse:

  logical; passed to
  [`pbvnorm`](https://janolefi.github.io/RTMBdist/reference/pbvnorm.md)
  for the distribution function `C`, needed only for discrete margins.
  `FALSE` makes fits much faster, but must not be used with random
  effects in the margins or in `rho`.

## Value

A copula object of class `bicopula`: a list with the log density `logc`,
the distribution function `C` and the h-functions `h1` and `h2`, each a
function of `(u, v)`.

## Details

With \\z_1 = \Phi^{-1}(u)\\ and \\z_2 = \Phi^{-1}(v)\\, the Gaussian
copula has density \$\$ c(u,v) = \frac{1}{\sqrt{1-\rho^2}}
\exp\left\\-\frac{1}{2(1-\rho^2)} (z_1^2 - 2 \rho z_1 z_2 + z_2^2) +
\frac{1}{2}(z_1^2 + z_2^2) \right\\, \quad -1 \< \rho \< 1, \$\$ and
h-functions \$\$h_1(v \mid u) = \frac{\partial C}{\partial u} =
\Phi\left(\frac{z_2 - \rho z_1}{\sqrt{1 - \rho^2}}\right),\$\$ with
\\h_2(u \mid v)\\ the same with \\u\\ and \\v\\ swapped. Its
distribution function is the bivariate normal distribution function,
\\C(u, v) = \Phi_2(z_1, z_2; \rho)\\, computed by
[`pbvnorm`](https://janolefi.github.io/RTMBdist/reference/pbvnorm.md),
so the Gaussian copula can combine any continuous and discrete margins.
Negative dependence needs no rotation (use \\\rho \< 0\\), but
`rotation` is accepted as for the other families.

## References

Song, P. X.-K. (2000) Multivariate dispersion models generated from
Gaussian copula. Scandinavian Journal of Statistics, 27, 305-320,
doi:10.1111/1467-9469.00191.

Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC,
Boca Raton, doi:10.1201/b17116.

## See also

[`pbvnorm()`](https://janolefi.github.io/RTMBdist/reference/pbvnorm.md),
[`cstudent()`](https://janolefi.github.io/RTMBdist/reference/cstudent.md),
[`cclayton()`](https://janolefi.github.io/RTMBdist/reference/cclayton.md),
[`cgumbel()`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md),
[`cfrank()`](https://janolefi.github.io/RTMBdist/reference/cfrank.md),
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
x <- c(0.5, 1); y <- c(1, 2)
d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE)
p1 <- pnorm(x, 1); p2 <- pexp(y, 2)
dcopula_custom(d1, d2, p1, p2, copula = cgaussian(0.5), log = TRUE)
#> [1] -2.818014 -4.809862

# a count as the second margin
y <- c(0, 3)
d2 <- dpois(y, 2, log = TRUE); p2 <- ppois(y, 2)
dcopula_custom(d1, d2, p1, p2, copula = cgaussian(0.5), discrete = c(FALSE, TRUE), log = TRUE)
#> [1] -2.859527 -2.582697

# two counts
x <- c(1, 4)
d1 <- dpois(x, 3, log = TRUE); p1 <- ppois(x, 3)
dcopula_custom(d1, d2, p1, p2, copula = cgaussian(0.5), discrete = TRUE, log = TRUE)
#> [1] -3.176986 -3.207854
```
