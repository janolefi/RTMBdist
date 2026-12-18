# BB7 copula constructor

Constructs the BB7 (Joe-Clayton) copula, a two-parameter Archimedean
copula with lower and upper tail dependence, for use with
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Usage

``` r
cbb7(theta, delta, rotation = 0)
```

## Arguments

- theta:

  Dependence parameter of the upper tail (\\\theta \ge 1\\).

- delta:

  Dependence parameter of the lower tail (\\\delta \> 0\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Value

A copula object of class `bicopula`: a list with the log density `logc`,
the distribution function `C` and the h-functions `h1` and `h2`, each a
function of `(u, v)`.

## Details

The BB7 copula has distribution function \$\$C(u, v) = 1 - \left(1 -
\left\[(1 - \bar u^\theta)^{-\delta} + (1 - \bar v^\theta)^{-\delta} -
1\right\]^{-1/\delta}\right)^{1/\theta}, \quad \theta \ge 1, \\ \delta
\> 0,\$\$ with \\\bar u = 1 - u\\, \\\bar v = 1 - v\\, and generator
\\\varphi(t) = \\1 - (1 - t)^\theta\\^{-\delta} - 1\\. Its lower and
upper tail dependence coefficients are \\2^{-1/\delta}\\ and \\2 -
2^{1/\theta}\\. \\\theta = 1\\ gives the Clayton copula with parameter
\\\delta\\, and \\\delta \to 0\\ the Joe copula with parameter
\\\theta\\.

The density and h-functions follow from the generator, see
[`cjoe`](https://janolefi.github.io/RTMBdist/reference/cjoe.md), and are
computed on the log scale.

## References

Joe, H. and Hu, T. (1996) Multivariate distributions from mixtures of
max-infinitely divisible distributions. Journal of Multivariate
Analysis, 57, 240-265, doi:10.1006/jmva.1996.0032.

Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC,
Boca Raton, doi:10.1201/b17116.

## See also

[`cjoe()`](https://janolefi.github.io/RTMBdist/reference/cjoe.md),
[`cclayton()`](https://janolefi.github.io/RTMBdist/reference/cclayton.md),
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
cop <- cbb7(1.5, 0.8)
cop$C(c(0.05, 0.95), c(0.1, 0.9))
#> [1] 0.0311179 0.8788322
```
