# Generalised beta distribution of the first kind

Density, distribution function, quantile function, and random generation
for the generalised beta distribution of the first kind (GB1) on the
unit interval.

## Usage

``` r
dgenbeta(x, mu, sigma, nu = 1, tau = 1, log = FALSE)

pgenbeta(q, mu, sigma, nu = 1, tau = 1, lower.tail = TRUE, log.p = FALSE)

qgenbeta(p, mu, sigma, nu = 1, tau = 1, lower.tail = TRUE, log.p = FALSE)

rgenbeta(n, mu, sigma, nu = 1, tau = 1)
```

## Arguments

- x, q:

  vector of quantiles.

- mu:

  location parameter, must be in \\(0, 1)\\.

- sigma:

  scale parameter, must be in \\(0, 1)\\.

- nu:

  shape parameter, must be positive.

- tau:

  shape parameter, must be positive.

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

`dgenbeta` gives the density, `pgenbeta` gives the distribution
function, `qgenbeta` gives the quantile function, and `rgenbeta`
generates random deviates.

## Details

This implementation allows for automatic differentiation with `RTMB`.

The parameterisation is that of the `GB1` family of the `gamlss.dist`
package. With \\\alpha = \mu(1/\sigma^2 - 1)\\ and \\\beta = (1 -
\mu)(1/\sigma^2 - 1)\\, the density is \$\$f(x) = \frac{\tau \nu^\beta
x^{\tau\alpha - 1} (1 - x^\tau)^{\beta - 1}}{B(\alpha, \beta)
\left(\nu + (1 - \nu) x^\tau\right)^{\alpha + \beta}}, \quad 0 \< x \<
1.\$\$ It is the distribution of \\X\\ for which \$\$Z =
\frac{X^\tau}{\nu + (1 - \nu) X^\tau}\$\$ is beta distributed with mean
\\\mu\\ and standard deviation \\\sigma\sqrt{\mu(1 - \mu)}\\. In other
words, \\\nu\\ multiplies the odds of \\Z\\ and \\\tau\\ is a power
transformation. For \\\nu = \tau = 1\\, this is the beta distribution,
and \\\mu\\ is the mean of \\X\\ only in that case. The four parameters
can largely compensate for each other, so estimating all of them takes a
lot of data; fixing `nu` or `tau` at one helps.

The generalised beta distribution of the second kind,
[`dgenbeta2`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md),
is a different distribution on the positive real line.

The distribution function is differentiable, so one-step-ahead (OSA)
residuals via
`RTMB::`[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
with `method = "cdf"` are supported.

## References

McDonald, J. B. and Xu, Y. J. (1995) A generalization of the beta
distribution with applications. Journal of Econometrics, 66, 133-152.

Rigby, R. A., Stasinopoulos, D. M., Heller, G. Z., and De Bastiani, F.
(2019) Distributions for modeling location, scale, and shape: Using
GAMLSS in R, Chapman and Hall/CRC, doi:10.1201/9780429298547. An older
version can be found in https://www.gamlss.com/.

## See also

[beta2](https://janolefi.github.io/RTMBdist/reference/beta2.md),
[kumar](https://janolefi.github.io/RTMBdist/reference/kumar.md),
[genbeta2](https://janolefi.github.io/RTMBdist/reference/genbeta2.md)

## Examples

``` r
set.seed(1)
x <- rgenbeta(5, mu = 0.4, sigma = 0.3, nu = 2, tau = 1.5)
d <- dgenbeta(x, 0.4, 0.3, 2, 1.5)
p <- pgenbeta(x, 0.4, 0.3, 2, 1.5)
q <- qgenbeta(p, 0.4, 0.3, 2, 1.5)
```
