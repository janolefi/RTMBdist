# BB8 copula constructor

Constructs the BB8 (Joe-Frank) copula, a two-parameter Archimedean
copula, for use with
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Usage

``` r
cbb8(theta, delta, rotation = 0)
```

## Arguments

- theta:

  Dependence parameter (\\\theta \ge 1\\).

- delta:

  Dependence parameter (\\0 \< \delta \le 1\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Value

A copula object of class `bicopula`: a list with the log density `logc`,
the distribution function `C` and the h-functions `h1` and `h2`, each a
function of `(u, v)`.

## Details

The BB8 copula has distribution function \$\$C(u, v) =
\frac{1}{\delta}\left(1 - \left\[1 - \frac{\\1 - (1 - \delta u)^\theta\\
\\1 - (1 - \delta v)^\theta\\}{1 - (1 -
\delta)^\theta}\right\]^{1/\theta}\right), \quad \theta \ge 1, \\ 0 \<
\delta \le 1,\$\$ and generator \\\varphi(t) = -\log\[\\1 - (1 - \delta
t)^\theta\\ / \\1 - (1 - \delta)^\theta\\\]\\. It has upper tail
dependence only for \\\delta = 1\\, which gives the Joe copula with
parameter \\\theta\\; use
[`cjoe`](https://janolefi.github.io/RTMBdist/reference/cjoe.md) for that
case, as derivatives at \\\delta = 1\\ are not finite (when \\\delta\\
is estimated, keep it below 1, e.g. with
[`plogis()`](https://rdrr.io/r/stats/Logistic.html)). \\\theta = 1\\
gives independence.

The density and h-functions follow from the generator, see
[`cjoe`](https://janolefi.github.io/RTMBdist/reference/cjoe.md), and are
computed on the log scale.

## References

Joe, H. (1997) Multivariate Models and Dependence Concepts. Chapman and
Hall/CRC, London, doi:10.1201/b13150.

Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC,
Boca Raton, doi:10.1201/b17116.

## See also

[`cjoe()`](https://janolefi.github.io/RTMBdist/reference/cjoe.md),
[`cfrank()`](https://janolefi.github.io/RTMBdist/reference/cfrank.md),
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
cop <- cbb8(3, 0.7)
cop$C(0.5, 0.5)
#> [1] 0.3264093
```
