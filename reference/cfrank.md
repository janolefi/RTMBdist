# Frank copula

Constructs the bivariate Frank copula as a copula object for
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md),
which can combine any continuous and discrete margins with it.

## Usage

``` r
cfrank(theta, rotation = 0)

Cfrank(theta)
```

## Arguments

- theta:

  Dependence parameter (\\\theta \neq 0\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Value

`cfrank()` returns a copula object of class `bicopula`: a list with the
log density `logc`, the distribution function `C` and the h-functions
`h1` and `h2`, each a function of `(u, v)`. `Cfrank()` returns the
distribution function.

## Details

The Frank copula has distribution function \$\$C(u,v) =
-\frac{1}{\theta} \log\left(1 + \frac{(e^{-\theta u} - 1)(e^{-\theta
v} - 1)}{e^{-\theta} - 1}\right), \quad \theta \neq 0,\$\$ density \$\$
c(u,v) = \frac{\theta (1-e^{-\theta}) e^{-\theta(u+v)}} {\left\[(1 -
e^{-\theta}) - (1 - e^{-\theta u})(1 - e^{-\theta v}) \right\]^2} \$\$
and h-functions \$\$h_1(v \mid u) = \frac{\partial C}{\partial u} =
\frac{e^{-\theta u} (1 - e^{-\theta v})} {(1 - e^{-\theta}) - (1 -
e^{-\theta u})(1 - e^{-\theta v})},\$\$ with \\h_2(u \mid v)\\ the same
with \\u\\ and \\v\\ swapped. Positive \\\theta\\ gives positive,
negative \\\theta\\ negative dependence, so no rotation is needed, but
`rotation` is accepted as for the other families.

`Cfrank()` is deprecated: use `cfrank(theta)$C`, or
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
with `discrete = TRUE` for two discrete margins.

## References

Frank, M. J. (1979) On the simultaneous associativity of F(x, y) and x +
y - F(x, y). Aequationes Mathematicae, 19, 194-226,
doi:10.1007/BF02189866.

Genest, C. (1987) Frank's family of bivariate distributions. Biometrika,
74, 549-555, doi:10.1093/biomet/74.3.549.

Nelsen, R. B. (2006) An Introduction to Copulas. 2nd edition. Springer,
New York, doi:10.1007/0-387-28678-0.

## See also

[`cgaussian()`](https://janolefi.github.io/RTMBdist/reference/cgaussian.md),
[`cclayton()`](https://janolefi.github.io/RTMBdist/reference/cclayton.md),
[`cgumbel()`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md),
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
x <- c(0.5, 1); y <- c(1, 2)
d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE)
p1 <- pnorm(x, 1); p2 <- pexp(y, 2)
dcopula_custom(d1, d2, p1, p2, copula = cfrank(2), log = TRUE)
#> [1] -2.705857 -4.370568
```
