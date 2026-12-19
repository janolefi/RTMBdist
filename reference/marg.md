# Margin of a copula model

Describes one margin of a copula model by the name of its distribution
and its parameters, for use with
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md).

## Usage

``` r
marg(family, ..., discrete = NULL)
```

## Arguments

- family:

  Name of the distribution without its prefix, e.g. `"pois"` for
  [`dpois()`](https://rdrr.io/r/stats/Poisson.html),
  [`ppois()`](https://rdrr.io/r/stats/Poisson.html) and
  [`qpois()`](https://rdrr.io/r/stats/Poisson.html), or `"gamma2"`.

- ...:

  Parameters of the distribution, as for its density, e.g. `lambda = 4`;
  they may be AD values and may have one value per observation.

- discrete:

  Logical: is the margin discrete? By default, `TRUE` for the count
  distributions of RTMB, RTMBdist and stats (e.g. `"pois"`, `"nbinom2"`,
  `"zipois"`) and `FALSE` otherwise.

## Value

A margin object of class `margin`: a list with the `family`, the
functions `d`, `p` and `q` (`NULL` if there is no quantile function),
the `parameters` and `discrete`.

## Details

The functions `d<family>`, `p<family>` and `q<family>` are looked up
where `marg()` is called, so the families of RTMB, RTMBdist and stats
can be used, and also your own, if you define e.g.
`dmyfam(x, ..., log = FALSE)` and `pmyfam(q, ...)`. The density (or
probability mass function) and the distribution function are needed for
the likelihood. The quantile function is only needed to simulate from a
model with a continuous margin; for a discrete margin without one,
quantiles are found from the distribution function.

## See also

[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
marg("pois", lambda = 4)
#> pois margin (discrete), lambda = 4
marg("norm", mean = 1, sd = 2)
#> norm margin (continuous), mean = 1, sd = 2
marg("gamma2", mean = 2, sd = 1)
#> gamma2 margin (continuous), mean = 2, sd = 1
```
