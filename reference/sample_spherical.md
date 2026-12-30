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
#>       azimuth    plunge
#> [1,]  85.7441  19.62921
#> [2,] 293.2958  18.08502
#> [3,] 446.8094 -22.07031
#> [4,] 355.4902 -11.76457
#> [5,] 259.2702 -20.80058
```
