# Clayton copula

Constructs the bivariate Clayton copula as a copula object for
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md),
which can combine any continuous and discrete margins with it.

## Usage

``` r
cclayton(theta, rotation = 0)

Cclayton(theta)
```

## Arguments

- theta:

  Positive dependence parameter (\\\theta \> 0\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Value

`cclayton()` returns a copula object of class `bicopula`: a list with
the log density `logc`, the distribution function `C` and the
h-functions `h1` and `h2`, each a function of `(u, v)`. `Cclayton()`
returns the distribution function.

## Details

The Clayton copula has distribution function \$\$C(u,v) =
\left(u^{-\theta} + v^{-\theta} - 1\right)^{-1/\theta}, \quad \theta \>
0,\$\$ density \$\$c(u,v) = (1+\theta) (uv)^{-(1+\theta)} \left(
u^{-\theta} + v^{-\theta} - 1 \right)^{-(2\theta+1)/\theta}\$\$ and
h-functions \$\$h_1(v \mid u) = \frac{\partial C}{\partial u} =
u^{-(1+\theta)} \left( u^{-\theta} + v^{-\theta} - 1
\right)^{-(1+\theta)/\theta},\$\$ with \\h_2(u \mid v)\\ the same with
\\u\\ and \\v\\ swapped. Its dependence is positive and strongest in the
lower tail; a rotation by 90 or 270 degrees gives negative dependence, a
rotation by 180 degrees dependence in the upper tail (see
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)).
All pieces are evaluated on the log scale, so they neither overflow for
strong dependence nor lose accuracy near independence (\\\theta \to
0\\).

`Cclayton()` is deprecated: use `cclayton(theta)$C`, or
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
with `discrete = TRUE` for two discrete margins.

## References

Clayton, D. G. (1978) A model for association in bivariate life tables
and its application in epidemiological studies of familial tendency in
chronic disease incidence. Biometrika, 65, 141-151,
doi:10.1093/biomet/65.1.141.

Nelsen, R. B. (2006) An Introduction to Copulas. 2nd edition. Springer,
New York, doi:10.1007/0-387-28678-0.

## See also

[`cgaussian()`](https://janolefi.github.io/RTMBdist/reference/cgaussian.md),
[`cgumbel()`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md),
[`cfrank()`](https://janolefi.github.io/RTMBdist/reference/cfrank.md),
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
cop <- cclayton(2)
cop
#> Clayton copula, theta = 2
#> Margins: any combination of continuous and discrete

x <- c(0.5, 1); y <- c(0.2, 0.8)
d1 <- dnorm(x, 1, log = TRUE); d2 <- dbeta(y, 2, 1, log = TRUE)
p1 <- pnorm(x, 1); p2 <- pbeta(y, 2, 1)
dcopula_custom(d1, d2, p1, p2, copula = cop, log = TRUE)
#> [1] -3.8093660 -0.1671136

# negative dependence
dcopula_custom(d1, d2, p1, p2, copula = cclayton(2, rotation = 90), log = TRUE)
#> [1] -6.1968917 -0.1671136

# the pieces
cop$C(0.5, 0.4)
#> [1] 0.328798
cop$h1(0.5, 0.4)
#> [1] 0.2843658
```
