# Ordered beta distribution

Density, distribution function, and random generation for the ordered
beta distribution of Kubinec (2023).

## Usage

``` r
dordbeta(x, mu, phi, cut0, cut1, log = FALSE)

pordbeta(q, mu, phi, cut0, cut1, lower.tail = TRUE, log.p = FALSE)

rordbeta(n, mu, phi, cut0, cut1)
```

## Arguments

- x, q:

  vector of quantiles

- mu:

  mean of the beta part, must be in the interval from 0 to 1.

- phi:

  concentration parameter of the beta part, must be positive.

- cut0, cut1:

  lower and upper cutpoint on the logit scale, with `cut0 < cut1`.

- log, log.p:

  logical; if `TRUE`, probabilities/ densities \\p\\ are returned as
  \\\log(p)\\.

- lower.tail:

  logical; if `TRUE`, probabilities are \\P\[X \le x\]\\, otherwise,
  \\P\[X \> x\]\\.

- n:

  number of random values to return.

## Value

`dordbeta` gives the density, `pordbeta` gives the distribution
function, and `rordbeta` generates random deviates.

## Details

This implementation allows for automatic differentiation with `RTMB`.

The ordered beta distribution is a model for proportions on the closed
interval \\\[0,1\]\\. It is a zero- and one-inflated beta distribution
(see
[`zoibeta2`](https://janolefi.github.io/RTMBdist/reference/zoibeta2.md))
in which the probabilities of exact zeros and ones are not free
parameters, but follow from \\\mu\\ by an ordered logit model with
cutpoints \\c_0 \< c_1\\ (`cut0` and `cut1`): \$\$p_0 =
\mathrm{logit}^{-1}(c_0 - \mathrm{logit}(\mu)), \qquad p_1 =
\mathrm{logit}^{-1}(\mathrm{logit}(\mu) - c_1),\$\$
\$\$f(x;\\\mu,\phi,c_0,c_1) = p_0\\\mathbf{1}\[x=0\] +
(1-p_0-p_1)\\f\_{\mathrm{Beta}}(x;\\\mu\phi,(1-\mu)\phi)\\\mathbf{1}\[x\in(0,1)\] +
p_1\\\mathbf{1}\[x=1\].\$\$ A covariate effect on \\\mu\\ therefore acts
on the zeros, the ones and the proportions in between at the same time.

\\\mu\\ is the mean of the beta part only. The mean of the distribution
is \\p_1 + (1-p_0-p_1)\mu\\.

For estimation, you can ensure the order of the cutpoints by estimating
an unconstrained `log_diff` and setting `cut1 = cut0 + exp(log_diff)`.

## References

Kubinec, R. (2023). Ordered Beta Regression: A Parsimonious,
Well-Fitting Model for Continuous Data with Lower and Upper Bounds.
*Political Analysis*, 31(4), 519-536.
[doi:10.1017/pan.2022.20](https://doi.org/10.1017/pan.2022.20)

## See also

[`zoibeta2`](https://janolefi.github.io/RTMBdist/reference/zoibeta2.md)

## Examples

``` r
set.seed(123)
x <- rordbeta(5, mu = 0.6, phi = 2, cut0 = -1, cut1 = 1)
d <- dordbeta(x, mu = 0.6, phi = 2, cut0 = -1, cut1 = 1)
p <- pordbeta(x, mu = 0.6, phi = 2, cut0 = -1, cut1 = 1)
```
