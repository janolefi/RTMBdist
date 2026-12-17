# Dirichlet-multinomial distribution

Density and and random generation for the Dirichlet-multinomial
distribution.

## Usage

``` r
ddirmult(x, size, alpha, log = FALSE)

rdirmult(n, size, alpha)
```

## Arguments

- x:

  vector or matrix of non-negative counts, where rows are observations
  and columns are categories.

- size:

  vector of total counts for each observation. Needs to match the row
  sums of `x`.

- alpha:

  vector or matrix of positive shape parameters

- log:

  logical; if `TRUE`, densities \\p\\ are returned as \\\log(p)\\.

- n:

  number of random values to return.

## Value

`ddirmult` gives the density and `rdirmult` generates random samples.

## Details

This implementation of `ddirmult` allows for automatic differentiation
with `RTMB`.

\$\$P(\mathbf{x};\\\boldsymbol{\alpha}, n) =
\frac{\Gamma(\alpha_0)\\\Gamma(n+1)}{\Gamma(n+\alpha_0)} \prod_i
\frac{\Gamma(x_i + \alpha_i)}{\Gamma(\alpha_i)\\\Gamma(x_i+1)},\$\$
where \\\alpha_0 = \sum_i \alpha_i\\ and \\n = \sum_i x_i\\.

One-step-ahead (OSA) residuals via
`RTMB::`[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
are supported with `method = "cdf"` and `discrete = TRUE`. There is one
residual per category: given the counts of the previous categories, each
count follows a beta-binomial distribution, see
[`dbetabinom`](https://janolefi.github.io/RTMBdist/reference/betabinom.md).
The last count is determined by the others, so its residual is only
random noise and should be discarded. By default, `oneStepPredict` goes
through a matrix `x` column by column. If the rows are ordered in time,
use its argument `subset` to go through `x` row by row, as in the
example.

## Examples

``` r
# single alpha
alpha <- c(1,2,3)
size <- 10
x <- rdirmult(1, size, alpha)
d <- ddirmult(x, size, alpha)
# vectorised over alpha and size
alpha <- rbind(alpha, 2*alpha)
size <- c(size, 3*size)
x <- rdirmult(2, size, alpha)
d <- ddirmult(x, size, alpha)

# OSA residuals, going through x row by row
x <- rdirmult(20, 10, c(1,2,3))
nll <- function(par) {
  x <- RTMB::OBS(x)
  -sum(ddirmult(x, 10, exp(par$logalpha), log = TRUE))
}
obj <- RTMB::MakeADFun(nll, list(logalpha = log(c(1,2,3))), silent = TRUE)
byrow <- as.vector(t(matrix(seq_along(x), nrow(x))))
osa <- RTMB::oneStepPredict(obj, method = "cdf", discrete = TRUE,
                            subset = byrow, trace = FALSE)
res <- matrix(osa$residual, nrow(x), byrow = TRUE)
res <- res[, -ncol(x)] # the last category is only noise
```
