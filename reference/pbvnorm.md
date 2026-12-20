# Bivariate normal distribution function

Distribution function of the standard bivariate normal distribution with
correlation `rho`, \\\Phi_2(x, y; \rho) = P(X \le x, Y \le y)\\, which
allows for automatic differentiation with `RTMB` with respect to all
three arguments.

## Usage

``` r
pbvnorm(x, y, rho = 0, sparse = TRUE)
```

## Arguments

- x, y:

  vectors of quantiles (recycled to a common length).

- rho:

  correlation, \\-1 \< \rho \< 1\\, a scalar or a vector.

- sparse:

  logical; if `TRUE` (the default), Genz's algorithm is taped in full,
  so each result depends only on its own arguments and Hessians stay
  sparse, as random effects need. If `FALSE`, a single atomic operation
  with derivatives in closed form, much faster for fits without random
  effects in `x`, `y` or `rho` (see Details). Ignored outside AD.

## Value

\\P(X \le x, Y \le y)\\ for a standard bivariate normal \\(X, Y)\\ with
correlation `rho`. For means \\\mu_1, \mu_2\\ and standard deviations
\\\sigma_1, \sigma_2\\, standardise first:
`pbvnorm((x - mu1) / sigma1, (y - mu2) / sigma2, rho)`.

## Details

The function follows Genz (2004), who refined the method of Drezner and
Wesolowsky (1990), and is accurate to about \\10^{-15}\\ (absolute) for
all arguments. It uses one of two formulas, depending on the size of
\\\|\rho\|\\.

For \\\|\rho\| \< 0.925\\, the derivative of \\\Phi_2\\ with respect to
\\\rho\\ is the bivariate normal density (Plackett's identity).
Integrating it from \\\rho = 0\\, where \\\Phi_2 = \Phi(x)\Phi(y)\\, and
substituting \\\rho = \sin \theta\\ gives \$\$ \Phi_2(x, y; \rho) =
\Phi(x)\Phi(y) + \frac{1}{2\pi} \int_0^{\arcsin \rho} \exp(-\frac{x^2 -
2xy\sin \theta + y^2}{2\cos^2\theta}) d\theta . \$\$ The integrand is
smooth, so 20-point Gauss-Legendre quadrature is accurate to machine
precision.

For \\\|\rho\| \ge 0.925\\, the integrand above becomes a narrow peak
when \\x \approx y\\, which fixed quadrature nodes miss. Instead, the
integral runs from \\\rho = 1\\, where \\P(X \> h, Y \> k) =
\Phi(-\max(h, k))\\, with \\h = -x\\, \\k = -y\\. Substituting \\t =
\sqrt{1 - r^2}\\ for the correlation \\r\\ gives \$\$ P(X \> h, Y \> k)
= \Phi(-\max(h, k)) - \frac{1}{2\pi} \int_0^{\sqrt{1-\rho^2}}
\exp(-\frac{(h-k)^2}{2t^2}) \frac{\exp(-\frac{hk}{2} - \frac{hk\\
t^2}{2(1+\sqrt{1-t^2})^2})}{\sqrt{1-t^2}} \\ dt . \$\$ The first factor
is peaked, the second is smooth. Following Genz, the second factor is
replaced by its Taylor expansion \\e^{-hk/2}(1 + c\\ t^2 (1 + d\\
t^2))\\ with \\c = (4 - hk)/8\\ and \\d = (12 - hk)/16\\; times the
peaked factor, this can be integrated in closed form, which gives terms
in \\\Phi(-\|h - k\| / \sqrt{1-\rho^2})\\. The remaining difference is
smooth and is integrated by 20-point Gauss-Legendre quadrature. For
\\\rho \< 0\\, the same formula is used for \\(X, -Y)\\, which has
correlation \\-\rho\\, since \\P(X \> h, Y \> k) = P(X \> h) - P(X \> h,
-Y \> -k)\\.

Under automatic differentiation, both formulas are evaluated and the
result is chosen by a switch that is recorded on the tape, so that `rho`
can be estimated and cross \\\|\rho\| = 0.925\\ during the optimisation.
The result for \\\|\rho\| \ge 0.925\\ has kinks in \\\max(h, k)\\ and
\\\|h - k\|\\ that cancel; both are taken on the same side at \\h = k\\,
so the derivatives are correct there, too.

With `sparse = FALSE`, the whole call is a single (atomic) operation on
the AD tape: the values come from the same algorithm, evaluated on plain
numbers, and the derivatives from the closed forms \\\partial \Phi_2 /
\partial x = \phi(x) \Phi((y - \rho x) / \sqrt{1 - \rho^2})\\, the same
with \\x\\ and \\y\\ swapped, and \\\partial \Phi_2 / \partial \rho\\,
the bivariate normal density. For 50,000 values, this makes a gradient
about 5 times and a Hessian about 50 times faster and needs much less
memory. Two drawbacks:

- Every result depends on every argument as far as RTMB can tell, so the
  Hessian with respect to random effects that enter `x`, `y` or `rho`
  becomes dense. Do not use it with random effects in these arguments
  (Laplace approximation).

- The derivatives are those of the exact \\\Phi_2\\, while the value is
  its approximation (accurate to about \\10^{-15}\\), so optimisers can
  report false convergence at the optimum, e.g. code 8 of `nlminb`.

## References

Genz, A. (2004) Numerical computation of rectangular bivariate and
trivariate normal and t probabilities. Statistics and Computing, 14,
251-260, doi:10.1023/B:STCO.0000035304.20635.31.

Drezner, Z. and Wesolowsky, G. O. (1990) On the computation of the
bivariate normal integral. Journal of Statistical Computation and
Simulation, 35, 101-107, doi:10.1080/00949659008811236.

## See also

[`cgaussian()`](https://janolefi.github.io/RTMBdist/reference/cgaussian.md),
whose distribution function it is.

## Examples

``` r
pbvnorm(0.5, -1, 0.3)
#> [1] 0.1332561
pbvnorm(0, 0, 0.5) # 1/4 + asin(0.5) / (2 pi) = 1/3
#> [1] 0.3333333

# derivative with respect to the correlation: the bivariate normal density
F <- RTMB::MakeTape(function(rho) pbvnorm(0.5, -1, rho), 0.3)
F$jacobian(0.3)
#>            [,1]
#> [1,] 0.07119234
```
