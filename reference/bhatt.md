# Bhattacharjee distribution

Density, distribution function, quantile function, and random generation
for the Bhattacharjee distribution, the sum of a uniform and a normal
random variable.

## Usage

``` r
dbhatt(x, mu = 0, sigma = 1, a = 1, log = FALSE)

pbhatt(q, mu = 0, sigma = 1, a = 1, lower.tail = TRUE, log.p = FALSE)

qbhatt(p, mu = 0, sigma = 1, a = 1, lower.tail = TRUE, log.p = FALSE)

rbhatt(n, mu = 0, sigma = 1, a = 1)
```

## Arguments

- x, q:

  vector of quantiles.

- mu:

  location parameter, the mean.

- sigma:

  standard deviation of the normal part, must be positive.

- a:

  half-width of the uniform part, must be positive.

- log, log.p:

  logical; if `TRUE`, probabilities/ densities \\p\\ are returned as
  \\\log(p)\\.

- lower.tail:

  logical; if `TRUE` (default), probabilities are \\P\[X \le x\]\\,
  otherwise \\P\[X \> x\]\\.

- p:

  vector of probabilities.

- n:

  number of random values to return.

## Value

`dbhatt` gives the density, `pbhatt` gives the distribution function,
`qbhatt` gives the quantile function, and `rbhatt` generates random
deviates.

## Details

`dbhatt`, `pbhatt` and `qbhatt` allow for automatic differentiation with
`RTMB`. `qbhatt` inverts `pbhatt` numerically, as there is no
closed-form quantile function.

If \\U \sim \text{Unif}(\mu - a, \mu + a)\\ and \\E \sim N(0,
\sigma^2)\\ are independent, then \\X = U + E\\ follows the
Bhattacharjee distribution, with density \$\$f(x) = \frac{\Phi(u) -
\Phi(l)}{2a}, \qquad u = \frac{x - \mu + a}{\sigma}, \quad l = \frac{x -
\mu - a}{\sigma},\$\$ and distribution function \$\$F(x) =
\frac{\sigma}{2a}\left(G(u) - G(l)\right), \qquad G(t) = t\\\Phi(t) +
\phi(t).\$\$ It is symmetric about its mean \\\mu\\, with variance
\\\sigma^2 + a^2/3\\ and lighter tails than the normal distribution. It
approaches the normal distribution for \\a \to 0\\ and the uniform
distribution for \\\sigma \to 0\\. When \\a\\ is small relative to
\\\sigma\\, it is almost normal and \\a\\ is hard to estimate.

## References

Bhattacharjee, G. P., Pandit, S. N. N. and Mohan, R. (1963) Dimensional
chains involving rectangular and normal error-distributions.
Technometrics, 5, 404-406.

## See also

[exgauss](https://janolefi.github.io/RTMBdist/reference/exgauss.md),
[powerexp](https://janolefi.github.io/RTMBdist/reference/powerexp.md)

## Examples

``` r
set.seed(1)
x <- rbhatt(5, mu = 1, sigma = 0.5, a = 2)
d <- dbhatt(x, 1, 0.5, 2)
p <- pbhatt(x, 1, 0.5, 2)
q <- qbhatt(p, 1, 0.5, 2)
```
