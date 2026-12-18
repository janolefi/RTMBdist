# BB6 copula constructor

Constructs the BB6 (Joe-Gumbel) copula, a two-parameter Archimedean
copula with upper tail dependence, for use with
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Usage

``` r
cbb6(theta, delta, rotation = 0)
```

## Arguments

- theta:

  Dependence parameter (\\\theta \ge 1\\).

- delta:

  Dependence parameter (\\\delta \ge 1\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Value

A copula object of class `bicopula`: a list with the log density `logc`,
the distribution function `C` and the h-functions `h1` and `h2`, each a
function of `(u, v)`.

## Details

The BB6 copula has distribution function \$\$C(u, v) = 1 - \left(1 -
\exp\left\[-\left\\(-\log(1 - \bar u^\theta))^\delta + (-\log(1 - \bar
v^\theta))^\delta\right\\^{1/\delta}\right\]\right)^{1/\theta}, \quad
\theta \ge 1, \\ \delta \ge 1,\$\$ with \\\bar u = 1 - u\\, \\\bar v =
1 - v\\, and generator \\\varphi(t) = \[-\log\\1 - (1 -
t)^\theta\\\]^\delta\\. Its upper tail dependence coefficient is \\2 -
2^{1/(\theta\delta)}\\. \\\theta = 1\\ gives the Gumbel copula with
parameter \\\delta\\, and \\\delta = 1\\ the Joe copula with parameter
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
[`cgumbel()`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md),
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
cop <- cbb6(1.5, 1.2)
cop$C(0.9, 0.95)
#> [1] 0.8854035
```
