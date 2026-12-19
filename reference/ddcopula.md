# Joint probability under a discrete bivariate copula (deprecated)

Deprecated: use
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
with margin objects, or
[`dcopula_custom`](https://janolefi.github.io/RTMBdist/reference/dcopula_custom.md)
with `discrete = TRUE`; both can also combine a discrete with a
continuous margin.

## Usage

``` r
ddcopula(d1, d2, p1, p2, Copula, log = FALSE)
```

## Arguments

- d1, d2:

  Marginal probability mass functions at the observations, **not** on
  the log scale, also when `log = TRUE`.

- p1, p2:

  Marginal distribution functions at the observations.

- Copula:

  A copula object such as `cclayton(2)`, or a function of `(u, v)`
  returning the copula distribution function.

- log:

  Logical; if `TRUE`, return the log joint probability.

## Value

Joint probability (or log-probability).

## Details

Unlike
[`dcopula_custom`](https://janolefi.github.io/RTMBdist/reference/dcopula_custom.md),
`ddcopula()` takes the raw probability mass functions `d1`, `d2` also
when `log = TRUE`.

## References

Genest, C. and Nešlehová, J. (2007) A primer on copulas for count data.
ASTIN Bulletin, 37, 475-515, doi:10.2143/AST.37.2.2024077.

## See also

[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
x <- c(3, 5); y <- c(2, 4)
d1 <- dpois(x, 4); d2 <- dpois(y, 3)
p1 <- ppois(x, 4); p2 <- ppois(y, 3)
# instead of ddcopula(d1, d2, p1, p2, Cclayton(2)), use
dcopula_custom(d1, d2, p1, p2, cclayton(2), discrete = TRUE)
#> [1] 0.07616878 0.04042844
```
