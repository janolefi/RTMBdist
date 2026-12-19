# Student t copula

Constructs the bivariate t copula as a copula object for
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Usage

``` r
cstudent(rho = 0, df, rotation = 0)
```

## Arguments

- rho:

  Correlation parameter (\\-1 \< \rho \< 1\\).

- df:

  Degrees of freedom (\\\nu \> 0\\).

- rotation:

  Rotation of the copula in degrees: 0, 90, 180 or 270, see
  [`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Value

A copula object of class `bicopula`: a list with the log density `logc`,
the distribution function `C` and the h-functions `h1` and `h2`, each a
function of `(u, v)`.

## Details

With \\x = t\_\nu^{-1}(u)\\ and \\y = t\_\nu^{-1}(v)\\, where \\t\_\nu\\
is the distribution function of the t distribution with \\\nu\\ degrees
of freedom, the t copula has density \$\$ c(u,v) =
\frac{\Gamma\left(\frac{\nu+2}{2}\right)
\Gamma\left(\frac{\nu}{2}\right)} {\Gamma\left(\frac{\nu+1}{2}\right)^2
\sqrt{1-\rho^2}} \left(1 + \frac{x^2 - 2 \rho x y + y^2}{\nu
(1-\rho^2)}\right)^{-\frac{\nu+2}{2}} \left(1 +
\frac{x^2}{\nu}\right)^{\frac{\nu+1}{2}} \left(1 +
\frac{y^2}{\nu}\right)^{\frac{\nu+1}{2}}, \quad -1 \< \rho \< 1, \\ \nu
\> 0, \$\$ the bivariate t density divided by its two margins, and
h-functions \$\$h_1(v \mid u) = \frac{\partial C}{\partial u} =
t\_{\nu+1}\left(\frac{y - \rho x}{\sqrt{(\nu + x^2)(1 - \rho^2) / (\nu +
1)}}\right),\$\$ with \\h_2(u \mid v)\\ the same with \\u\\ and \\v\\
swapped.

Unlike the Gaussian copula, it has symmetric tail dependence,
\\\lambda_L = \lambda_U = 2\\
t\_{\nu+1}\left(-\sqrt{(\nu+1)(1-\rho)/(1+\rho)}\right)\\, which is
larger for smaller \\\nu\\; Kendall's tau is \\2 \arcsin(\rho) / \pi\\,
as for the Gaussian copula, which is the limit for \\\nu \to \infty\\.
Both \\\rho\\ and \\\nu\\ can be estimated: the quantiles \\x\\ and
\\y\\ are computed by
[`qt.ad`](https://janolefi.github.io/RTMBdist/reference/t2.md), which
has exact derivatives in \\\nu\\.

Its distribution function is the bivariate t distribution function,
\\C(u, v) = T_2(x, y; \rho, \nu)\\, computed by
[`pbvt`](https://janolefi.github.io/RTMBdist/reference/pbvt.md), so the
t copula can combine any continuous and discrete margins. With two
discrete margins, each observation needs four values of \\T_2\\, each
from adaptive integrals, so fits are much slower than with one discrete
margin (a gradient costs about 6 ms per observation). Because of a
limitation of RTMB (see
[`pbvt`](https://janolefi.github.io/RTMBdist/reference/pbvt.md)), two
discrete margins also cannot be combined with random effects or with
`obj$he()`, as their second derivatives are wrong; fits and `sdreport()`
work.

For very large \\\nu\\ the t copula is indistinguishable from the
Gaussian copula, and the likelihood becomes numerically flat in \\\nu\\:
up to about \\\nu = 10^7\\ it is computed accurately, beyond that the
quantiles lose accuracy. If an estimate of \\\nu\\ drifts upwards,
bounding it (for example `df = 1e6 * plogis(par)`) or switching to
[`cgaussian`](https://janolefi.github.io/RTMBdist/reference/cgaussian.md)
helps. Negative dependence needs no rotation (use \\\rho \< 0\\), but
`rotation` is accepted as for the other families.

## References

Demarta, S. and McNeil, A. J. (2005) The t copula and related copulas.
International Statistical Review, 73, 111-129,
doi:10.1111/j.1751-5823.2005.tb00254.x.

Joe, H. (2014) Dependence Modeling with Copulas. Chapman and Hall/CRC,
Boca Raton, doi:10.1201/b17116.

## See also

[`pbvt()`](https://janolefi.github.io/RTMBdist/reference/pbvt.md),
[`cgaussian()`](https://janolefi.github.io/RTMBdist/reference/cgaussian.md),
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
x <- c(0.5, 1); y <- c(1, 2)
d1 <- dnorm(x, 1, log = TRUE); d2 <- dexp(y, 2, log = TRUE)
p1 <- pnorm(x, 1); p2 <- pexp(y, 2)
dcopula_custom(d1, d2, p1, p2, copula = cstudent(0.5, df = 4), log = TRUE)
#> [1] -2.932052 -5.200620

# a count as the second margin
y <- c(0, 3)
d2 <- dpois(y, 2, log = TRUE); p2 <- ppois(y, 2)
dcopula_custom(d1, d2, p1, p2, copula = cstudent(0.5, df = 4),
               discrete = c(FALSE, TRUE), log = TRUE)
#> [1] -3.064331 -2.584558
```
