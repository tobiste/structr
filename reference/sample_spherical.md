# Random Samples and Permutations of Spherical Objects

`sample_spherical` takes a sample of the specified size from the
elements of the spherical object `x` using either with or without
replacement.

## Usage

``` r
sample_spherical(x, size, replace = FALSE, prob = NULL)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`.

- size:

  a non-negative integer giving the number of items to choose.

- replace:

  should sampling be with replacement?

- prob:

  a vector of probability weights for obtaining the elements of the
  vector being sampled.

## Value

A spherical object of length `size` with elements drawn from `x`

## Examples

``` r
set.seed(20250411)
x <- rvmf(n = 100, mu = Line(90, 45))
sample_spherical(x, size = 5)
#> Ray object (n = 5):
#>        azimuth   plunge
#> [1,]  87.65242 32.84563
#> [2,] 342.77044 69.75058
#> [3,]  88.26138 13.18373
#> [4,]  35.23818 25.20950
#> [5,] 232.40943 49.77193
```
