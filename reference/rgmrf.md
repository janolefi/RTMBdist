# Sample from a multivariate Gaussian with a sparse precision matrix

Draw samples from a multivariate Gaussian distribution specified by a
sparse precision matrix. This is numerically efficient for
high-dimensional but sparse systems.

## Usage

``` r
rgmrf(n, mean = 0, Q)
```

## Arguments

- n:

  Number of samples to draw.

- mean:

  Mean vector (or scalar, which will be recycled to match the dimension
  of `Q`).

- Q:

  Sparse precision matrix (\\\Sigma^{-1}\\).

## Value

A matrix of samples with rows corresponding to samples and columns to
dimensions.

## Examples

``` r
rgmrf(3, mean = c(1, 2, 3), Q = Matrix::Diagonal(3))
#>           [,1]      [,2]     [,3]
#> [1,] 0.9443794 2.4334064 3.510374
#> [2,] 2.1959072 0.9160958 1.854895
#> [3,] 1.1552189 1.5077486 5.367032
```
