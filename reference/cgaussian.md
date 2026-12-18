# Gaussian copula

Constructs the bivariate Gaussian copula as a copula object for
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Usage

``` r
cgaussian(rho = 0, rotation = 0)
```

## Arguments

- rho:

  Correlation parameter (\\-1 \< \rho \< 1\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Value

A copula object of class `bicopula`: a list with the log density `logc`
and the h-functions `h1` and `h2`, each a function of `(u, v)`, and
`C = NULL`.

## Details

With \\z_1 = \Phi^{-1}(u)\\ and \\z_2 = \Phi^{-1}(v)\\, the Gaussian
copula has density \$\$ c(u,v) = \frac{1}{\sqrt{1-\rho^2}}
\exp\left\\-\frac{1}{2(1-\rho^2)} (z_1^2 - 2 \rho z_1 z_2 + z_2^2) +
\frac{1}{2}(z_1^2 + z_2^2) \right\\, \quad -1 \< \rho \< 1, \$\$ and
h-functions \$\$h_1(v \mid u) = \frac{\partial C}{\partial u} =
\Phi\left(\frac{z_2 - \rho z_1}{\sqrt{1 - \rho^2}}\right),\$\$ with
\\h_2(u \mid v)\\ the same with \\u\\ and \\v\\ swapped. Its
distribution function, the bivariate normal distribution function, is
not available yet, so the Gaussian copula cannot be used with two
discrete margins. It can be used with two continuous margins or with one
continuous and one discrete margin. Negative dependence needs no
rotation (use \\\rho \< 0\\), but `rotation` is accepted as for the
other families.

## References

Song, P. X.-K. (2000) Multivariate dispersion models generated from
Gaussian copula. Scandinavian Journal of Statistics, 27, 305-320,
doi:10.1111/1467-9469.00191.

Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC,
Boca Raton, doi:10.1201/b17116.

## See also

[`cclayton()`](https://janolefi.github.io/RTMBdist/reference/cclayton.md),
[`cgumbel()`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md),
[`cfrank()`](https://janolefi.github.io/RTMBdist/reference/cfrank.md),
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
x <- c(0.5, 1); y <- c(1, 2)
d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE)
p1 <- pnorm(x, 1); p2 <- pexp(y, 2)
dcopula(d1, d2, p1, p2, copula = cgaussian(0.5), log = TRUE)
#> [1] -2.818014 -4.809862

# a count as the second margin
y <- c(0, 3)
d2 <- dpois(y, 2, log = TRUE); p2 <- ppois(y, 2)
dcopula(d1, d2, p1, p2, copula = cgaussian(0.5), discrete = c(FALSE, TRUE), log = TRUE)
#> [1] -2.859527 -2.582697
```
