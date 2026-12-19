# Plot a bivariate copula

Draws contours of the density of a bivariate copula object, such as
`cclayton(2)`, optionally with data.

## Usage

``` r
# S3 method for class 'bicopula'
plot(x, margins = c("norm", "unif"), data = NULL, n = 100, ...)
```

## Arguments

- x:

  a copula object of class `bicopula`, with numbers as parameters (for a
  fitted copula, build it again with the estimates).

- margins:

  `"norm"` for standard normal margins, `"unif"` for the unit square.

- data:

  optional two-column matrix of pseudo-observations \\(u, v)\\ in \\(0,
  1)\\, for example
  `cbind(pnorm(x, mu1, sigma1), pnorm(y, mu2, sigma2))` from a fitted
  model, drawn as points on the same scale.

- n:

  number of grid points in each direction.

- ...:

  further arguments for
  [`contour`](https://rdrr.io/r/graphics/contour.html), such as
  `nlevels`, `col`, `main` or `add = TRUE`.

## Value

The grid and the density values, invisibly: a list with `x`, `y` and the
matrix `z`, as for
[`contour()`](https://rdrr.io/r/graphics/contour.html).

## Details

With `margins = "norm"` (the default), the contours are those of the
joint density with standard normal margins, \$\$f(x, y) = c\big(\Phi(x),
\Phi(y)\big)\\ \varphi(x)\\ \varphi(y), \qquad -3 \le x, y \le 3,\$\$
the usual way to show a copula: the Gaussian copula gives ellipses, and
the shape of the tails is easy to see. With `margins = "unif"`, they are
the contours of the copula density \\c(u, v)\\ itself, on \\0.01 \le u,
v \le 0.99\\. There the density can be huge in the corners, so the
contour levels span only the lower 90\\ `zlim` or `levels` is given.

## See also

[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
for the copula constructors.

## Examples

``` r
plot(cclayton(2))

plot(cstudent(0.5, df = 3), margins = "unif")


# with data, here simulated from the Gaussian copula
z1 <- rnorm(200); z2 <- 0.6 * z1 + 0.8 * rnorm(200)
plot(cgaussian(0.6), data = cbind(pnorm(z1), pnorm(z2)))
```
