# BB1 copula constructor

Constructs the BB1 (Clayton-Gumbel) copula, a two-parameter Archimedean
copula with lower and upper tail dependence, for use with
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Usage

``` r
cbb1(theta, delta, rotation = 0)
```

## Arguments

- theta:

  Dependence parameter of the lower tail (\\\theta \> 0\\).

- delta:

  Dependence parameter of the upper tail (\\\delta \ge 1\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Value

A copula object of class `bicopula`: a list with the log density `logc`,
the distribution function `C` and the h-functions `h1` and `h2`, each a
function of `(u, v)`.

## Details

The BB1 copula has distribution function \$\$C(u, v) = \left\[1 +
\left\\(u^{-\theta} - 1)^\delta + (v^{-\theta} - 1)^\delta
\right\\^{1/\delta}\right\]^{-1/\theta}, \quad \theta \> 0, \\ \delta
\ge 1,\$\$ and generator \\\varphi(t) = (t^{-\theta} - 1)^\delta\\. Its
lower and upper tail dependence coefficients are
\\2^{-1/(\theta\delta)}\\ and \\2 - 2^{1/\delta}\\, and Kendall's tau is
\\1 - 2 / \\\delta(\theta + 2)\\\\. \\\delta = 1\\ gives the Clayton
copula, and \\\theta \to 0\\ the Gumbel copula with parameter
\\\delta\\.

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

[`cclayton()`](https://janolefi.github.io/RTMBdist/reference/cclayton.md),
[`cgumbel()`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md),
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
cop <- cbb1(0.5, 1.5)
cop
#> BB1 copula, theta = 0.5, delta = 1.5
#> Margins: any combination of continuous and discrete

# two counts
y1 <- c(0, 2, 5); y2 <- c(1, 3, 4)
dcopula_custom(dpois(y1, 2, log = TRUE), dpois(y2, 3, log = TRUE), ppois(y1, 2), ppois(y2, 3),
        copula = cbb1(0.5, 1.5), discrete = TRUE, log = TRUE)
#> [1] -2.955902 -2.481609 -5.178582
```
