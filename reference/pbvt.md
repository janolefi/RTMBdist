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
For large \\\nu\\, \\f_S\\ is a narrow peak at \\s = 1\\ of width about
\\1/\sqrt{2\nu}\\, so the integral is taken over \\t = \sqrt{\nu} \log
s\\, whose density has about the same width for every \\\nu\\: \$\$ \log
f(t) = \log 2 - \tfrac{1}{2}\log \nu + B(\nu/2) -
\tfrac{\nu}{2}\left(e^{z} - 1 - z\right), \qquad z = 2t/\sqrt{\nu}, \$\$
with \\B(a) = a \log a - a - \log\Gamma(a)\\, which is computed by
Stirling's series for \\a \> 15\\, where the direct formula would lose
digits to cancellation.

The integral is computed by RTMB's
[`integrate()`](https://rdrr.io/r/stats/integrate.html), which
integrates adaptively and can be differentiated, to an absolute accuracy
of \\10^{-13}\\, and RTMB's
[`Vectorize()`](https://rdrr.io/r/base/Vectorize.html) tapes it once and
replays it for every element. The result agrees with the exact algorithm
of Genz (2004) for integer degrees of freedom (as in `mvtnorm`) to about
\\10^{-14}\\, and approaches `pbvnorm` as \\\nu \to \infty\\.

Each value needs an adaptive integral, so `pbvt` is much slower than
`pbvnorm`: a gradient costs about 1 ms per value.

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
