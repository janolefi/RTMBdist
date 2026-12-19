# Joe copula constructor

Constructs the Joe copula, an Archimedean copula with upper tail
dependence, for use with
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Usage

``` r
cjoe(theta, rotation = 0)
```

## Arguments

- theta:

  Dependence parameter (\\\theta \ge 1\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Value

A copula object of class `bicopula`: a list with the log density `logc`,
the distribution function `C` and the h-functions `h1` and `h2`, each a
function of `(u, v)`.

## Details

The Joe copula has distribution function \$\$C(u, v) = 1 - \left(\bar
u^\theta + \bar v^\theta - \bar u^\theta \bar
v^\theta\right)^{1/\theta}, \quad \theta \ge 1,\$\$ with \\\bar u = 1 -
u\\ and \\\bar v = 1 - v\\, and generator \\\varphi(t) = -\log\\1 - (1 -
t)^\theta\\\\. Its upper tail dependence coefficient is \\2 -
2^{1/\theta}\\, and it has no lower tail dependence. \\\theta = 1\\
gives independence. Rotations by 90 or 270 degrees give negative
dependence, a rotation by 180 degrees lower tail dependence.

The density and h-functions follow from the generator as for every
Archimedean copula \\C(u, v) = \psi(\varphi(u) + \varphi(v))\\ with
\\\psi = \varphi^{-1}\\: \$\$h_1(v \mid u) =
\frac{\varphi'(u)}{\varphi'(C(u, v))}, \qquad c(u, v) =
-\frac{\varphi''(C)\\\varphi'(u)\\\varphi'(v)}{\varphi'(C)^3},\$\$ and
\\h_2(u \mid v)\\ is \\h_1\\ with \\u\\ and \\v\\ swapped. All of them
are computed on the log scale, which keeps them accurate for strong
dependence.

## References

Joe, H. (1993) Parametric families of multivariate distributions with
given margins. Journal of Multivariate Analysis, 46, 262-282,
doi:10.1006/jmva.1993.1061.

Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC,
Boca Raton, doi:10.1201/b17116.

## See also

[`cbb6()`](https://janolefi.github.io/RTMBdist/reference/cbb6.md),
[`cbb7()`](https://janolefi.github.io/RTMBdist/reference/cbb7.md) and
[`cbb8()`](https://janolefi.github.io/RTMBdist/reference/cbb8.md), which
extend the Joe copula;
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
cop <- cjoe(2)
cop
#> Joe copula, theta = 2
#> Margins: any combination of continuous and discrete
cop$C(0.9, 0.95)
#> [1] 0.8883085

# a count and a continuous margin
x <- c(0.3, 1.2, 2.5); y <- c(1, 4, 6)
dcopula_custom(dexp(x, log = TRUE), dpois(y, 3, log = TRUE), pexp(x), ppois(y, 3),
        copula = cjoe(2), discrete = c(FALSE, TRUE), log = TRUE)
#> [1] -1.829521 -2.587516 -3.970959
```
