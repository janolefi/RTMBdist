# Independence copula

Constructs the independence copula \\C(u, v) = u v\\ as a copula object
for
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md),
e.g. as a baseline or for a state without dependence in a hidden Markov
model. Its density is \\c(u, v) = 1\\ and its h-functions are \\h_1(v
\mid u) = v\\ and \\h_2(u \mid v) = u\\, so
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
returns the product of the margins.

## Usage

``` r
cindep()
```

## Value

A copula object of class `bicopula`: a list with the log density `logc`,
the distribution function `C` and the h-functions `h1` and `h2`, each a
function of `(u, v)`.

## See also

[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)

## Examples

``` r
cindep()
#> independence copula
#> Margins: any combination of continuous and discrete
dcopula_custom(dnorm(0.3), dexp(1), pnorm(0.3), pexp(1), cindep())
#> [1] 0.1403047
```
