# Skewed students t distribution

Density, distribution function, quantile function, and random generation
for the skew t distribution (type 2).

## Usage

``` r
dskewt(x, mu = 0, sigma = 1, skew = 0, df = 100, log = FALSE)

pskewt(q, mu = 0, sigma = 1, skew = 0, df = 100,
       method = 0, lower.tail = TRUE, log.p = FALSE)

qskewt(p, mu = 0, sigma = 1, skew = 0, df = 100,
       tol = 1e-8, method = 0, lower.tail = TRUE, log.p = FALSE)

rskewt(n, mu = 0, sigma = 1, skew = 0, df = 100)
```

## Arguments

- x, q:

  vector of quantiles

- mu:

  location parameter

- sigma:

  scale parameter, must be positive.

- skew:

  skewness parameter, can be positive or negative.

- df:

  degrees of freedom, must be positive.

- log, log.p:

  logical; if `TRUE`, probabilities/ densities \\p\\ are returned as
  \\\log(p)\\.

- lower.tail:

  logical; if `TRUE`, probabilities are \\P\[X \le x\]\\, otherwise,
  \\P\[X \> x\]\\.

- p:

  vector of probabilities

- tol, method:

  ignored; kept so that code written for earlier versions, which used
  [`sn::pst`](https://rdrr.io/pkg/sn/man/dst.html) and
  [`sn::qst`](https://rdrr.io/pkg/sn/man/dst.html), still runs.

- n:

  number of random values to return.

## Value

`dskewt` gives the density, `pskewt` gives the distribution function,
`qskewt` gives the quantile function, and `rskewt` generates random
deviates.

## Details

This corresponds to the skew t type 2 distribution in GAMLSS (`ST2`),
see pp. 411-412 of Rigby et al. (2019) and the version implemented in
the `sn` package. This implementation of `dskewt`, `pskewt` and `qskewt`
allows for automatic differentiation with `RTMB`. `pskewt` writes the
distribution function as a one-dimensional integral (the skew t analogue
of Owen's T function), which is computed by Gauss-Legendre quadrature
such that both tails keep their relative accuracy far out, and `qskewt`
inverts `pskewt` numerically. See
`sn::`[`dst`](https://rdrr.io/pkg/sn/man/dst.html) for more details.

\$\$f(x;\\\mu,\sigma,\lambda,\nu) = \frac{2}{\sigma}\\
f_t\\\left(\frac{x-\mu}{\sigma};\\\nu\right)
F_t\\\left(\lambda\sqrt{\frac{\nu+1}{\nu + z^2}}\cdot
z;\\\nu+1\right),\$\$ where \\z=(x-\mu)/\sigma\\, \\f_t(\cdot;\nu)\\ is
the Student-\\t\\ PDF, and \\F_t(\cdot;\nu+1)\\ is its CDF.

## See also

[skewt2](https://janolefi.github.io/RTMBdist/reference/skewt2.md),
[skewnorm](https://janolefi.github.io/RTMBdist/reference/skewnorm.md),
[skewnorm2](https://janolefi.github.io/RTMBdist/reference/skewnorm2.md)

## Examples

``` r
x <- rskewt(1, 1, 2, 5, 2)
d <- dskewt(x, 1, 2, 5, 2)
p <- pskewt(x, 1, 2, 5, 2)
q <- qskewt(p, 1, 2, 5, 2)
```
