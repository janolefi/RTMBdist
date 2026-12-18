# Bivariate t distribution function

Distribution function of the standard bivariate t distribution with
correlation `rho` and `df` degrees of freedom, \\T_2(x, y; \rho, \nu) =
P(X \le x, Y \le y)\\, which allows for automatic differentiation with
`RTMB` with respect to all four arguments, also for non-integer degrees
of freedom.

## Usage

``` r
pbvt(x, y, rho = 0, df)
```

## Arguments

- x, y:

  vectors of quantiles (recycled to a common length).

- rho:

  correlation, \\-1 \< \rho \< 1\\.

- df:

  degrees of freedom, \\\nu \> 0\\.

## Value

\\P(X \le x, Y \le y)\\ for a standard bivariate t vector \\(X, Y)\\
with correlation `rho` and `df` degrees of freedom.

## Details

A bivariate t vector is a bivariate normal vector divided by an
independent scale \\S = \sqrt{W / \nu}\\ with \\W \sim \chi^2\_\nu\\.
Conditioning on \\S\\ gives \$\$ T_2(x, y; \rho, \nu) = \int_0^\infty
\Phi_2(x s, y s; \rho)\\ f_S(s)\\ ds, \qquad f_S(s) = \frac{2
(\nu/2)^{\nu/2}}{\Gamma(\nu/2)}\\ s^{\nu - 1} e^{-\nu s^2 / 2}, \$\$
where \\\Phi_2\\ is the bivariate normal distribution function, computed
by
[`pbvnorm`](https://janolefi.github.io/RTMBdist/reference/pbvnorm.md).
The integral is split at \\s = 1\\, the mode of \\f_S\\, and each half
is taken over \\t = k \log s\\, with the density \$\$ \log f(t) = \log
2 - \log k + B(\nu/2) - \tfrac{\nu}{2}\left(e^{z} - 1 - z\right), \qquad
z = 2t/k, \$\$ where \\B(a) = a \log a - a - \log\Gamma(a)\\ is computed
by Stirling's series for \\a \> 15\\, where the direct formula would
lose digits to cancellation. The scale \\k\\ makes \\f(t)\\ well behaved
for every \\\nu\\: \\k = \min(\nu, \sqrt{\nu})\\ for \\s \< 1\\, where
\\f_S\\ decays only like \\s^{\nu - 1}\\, slowly for small \\\nu\\, and
\\k = \max(1, \sqrt{\nu})\\ for \\s \> 1\\; for large \\\nu\\, \\f_S\\
is a narrow peak of width about \\1/\sqrt{2\nu}\\, and \\f(t)\\ is about
as wide as a standard normal density. The ranges \\-50 \< t \< 0\\ and
\\0 \< t \< 8 + \log(1 + 1/\nu)/2\\ hold all the mass but \\10^{-17}\\.

Both integrals are computed by RTMB's
[`integrate()`](https://rdrr.io/r/stats/integrate.html), which
integrates adaptively and can be differentiated, and RTMB's
[`Vectorize()`](https://rdrr.io/r/base/Vectorize.html) tapes them once
and replays them for every element. The result agrees with the exact
algorithm of Genz (2004) for integer degrees of freedom (as in
`mvtnorm`) to about \\10^{-11}\\, and approaches `pbvnorm` as \\\nu \to
\infty\\. Each value needs two adaptive integrals, so `pbvt` is much
slower than `pbvnorm`: a gradient costs about 1.5 ms per value.

Two limitations come from RTMB's
[`integrate()`](https://rdrr.io/r/stats/integrate.html) (RTMB 3.0):

- Second derivatives are only correct for a single value. For two or
  more values (`x` of length 2 or more, with any argument an AD
  variable) they are wrong or crash R, so `pbvt` cannot be used with a
  Laplace approximation (random effects) or with the Hessian `obj$he()`
  of `RTMB::MakeADFun`. Fits and `sdreport()`, which needs only first
  derivatives, work.

- At a small share of arguments (about 1 in 150 for random quantiles and
  \\\nu\\ between 0.01 and \\10^6\\, mostly for \\\nu \< 1\\ or values
  near 0 or 1), first derivatives are NaN although the value is right.

## References

Genz, A. (2004) Numerical computation of rectangular bivariate and
trivariate normal and t probabilities. Statistics and Computing, 14,
251-260, doi:10.1023/B:STCO.0000035304.20635.31.

## See also

[`pbvnorm()`](https://janolefi.github.io/RTMBdist/reference/pbvnorm.md),
[`cstudent()`](https://janolefi.github.io/RTMBdist/reference/cstudent.md),
whose distribution function it is.

## Examples

``` r
pbvt(0.5, -1, 0.3, df = 4)
#> [1] 0.1480679
pbvt(0, 0, 0.5, df = 2.5) # 1/4 + asin(0.5) / (2 pi) = 1/3, as for the normal
#> [1] 0.3333333

# derivative with respect to the degrees of freedom
F <- RTMB::MakeTape(function(df) pbvt(0.5, -1, 0.3, df), 4)
F$jacobian(4)
#>              [,1]
#> [1,] -0.003326698
```
