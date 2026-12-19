# Tawn copula

Constructs the asymmetric Tawn (asymmetric logistic) copula, an
extreme-value copula with upper tail dependence, as a copula object for
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Usage

``` r
ctawn(theta, psi1 = 1, psi2 = 1, rotation = 0)
```

## Arguments

- theta:

  Dependence parameter (\\\theta \ge 1\\).

- psi1, psi2:

  Asymmetry parameters of the first and second margin (\\0 \< \psi_1,
  \psi_2 \le 1\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Value

A copula object of class `bicopula`: a list with the log density `logc`,
the distribution function `C` and the h-functions `h1` and `h2`, each a
function of `(u, v)`.

## Details

With \\x = -\log u\\ and \\y = -\log v\\, the Tawn copula has
distribution function \$\$C(u, v) = u^{1 - \psi_1} v^{1 - \psi_2}
\exp\left\[-\left\\(\psi_1 x)^\theta + (\psi_2
y)^\theta\right\\^{1/\theta}\right\], \quad \theta \ge 1, \\ 0 \<
\psi_1, \psi_2 \le 1.\$\$ Writing \\A = \\(\psi_1 x)^\theta + (\psi_2
y)^\theta\\^{1/\theta}\\, \\L_x = 1 - \psi_1 + \psi_1 (\psi_1 x /
A)^{\theta - 1}\\ and \\L_y = 1 - \psi_2 + \psi_2 (\psi_2 y /
A)^{\theta - 1}\\, its h-functions and density are \$\$h_1(v \mid u) =
\frac{C(u, v)}{u} L_x, \qquad h_2(u \mid v) = \frac{C(u, v)}{v} L_y,\$\$
\$\$c(u, v) = \frac{C(u, v)}{u v}\left\\L_x L_y + (\theta - 1) \psi_1
\psi_2 \frac{(\psi_1 x / A)^{\theta - 1} (\psi_2 y / A)^{\theta -
1}}{A}\right\\.\$\$ Unless \\\psi_1 = \psi_2\\, the copula is not
exchangeable: \\C(u, v) \ne C(v, u)\\. \\\psi_1 = \psi_2 = 1\\ gives the
Gumbel copula, and \\\theta = 1\\ independence. Its upper tail
dependence coefficient is \\\psi_1 + \psi_2 - (\psi_1^\theta +
\psi_2^\theta)^{1/\theta}\\. The parameterisation is that of the
`"tawn"` family of rvinecopulib, with parameters `(psi1, psi2, theta)`.
VineCopula's Tawn type 1 (family 104) is
`ctawn(par, psi1 = par2, psi2 = 1)`, its Tawn type 2 (family 204)
`ctawn(par, psi1 = 1, psi2 = par2)`, and their survival versions (114,
214) are the same with `rotation = 180`. The pieces are computed on the
log scale, as for
[`cgumbel`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md).

## References

Tawn, J. A. (1988) Bivariate extreme value theory: models and
estimation. Biometrika, 75, 397-415, doi:10.1093/biomet/75.3.397.

Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC,
Boca Raton, doi:10.1201/b17116.

## See also

[`cgumbel()`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md),
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
cop <- ctawn(2, psi1 = 0.4, psi2 = 0.9)
cop
#> Tawn copula, theta = 2, psi1 = 0.4, psi2 = 0.9
#> Margins: any combination of continuous and discrete
cop$C(0.3, 0.7) - cop$C(0.7, 0.3) # not exchangeable
#> [1] 0.02273077

x <- c(0.5, 1.5, 2); y <- c(1, 2, 4)
dcopula_custom(dexp(x, log = TRUE), dgamma(y, 2, log = TRUE), pexp(x), pgamma(y, 2),
        copula = ctawn(2, 0.4, 0.9), log = TRUE)
#> [1] -1.443525 -2.909012 -3.741481
```
