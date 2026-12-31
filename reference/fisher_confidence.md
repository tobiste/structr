# Confidence region for Fisher statistics

Circle of angular radius \\\alpha\\ around the mean vector \\\mu\\.

## Usage

``` r
fisher_confidence(mu, alpha, n = 512L)
```

## Arguments

- mu:

  Mean vector. Object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`
  with one row.

- alpha:

  numeric. Angular radius, e.g. from
  [`sph_confidence_angle()`](https://tobiste.github.io/structr/reference/stats.md).
  In radians if `mu` is a `"Vec3"` object, in degrees if otherwise.

- n:

  integer. Number of points along the boundary of the region

## Value

object of class `"confidence_region"`, a list with the `center` and the
boundary (`ellipse`) as `"Vec3"` object. For planes, the latter are the
poles.

## See also

Other confidence:
[`bingham_confidence()`](https://tobiste.github.io/structr/reference/bingham_confidence.md),
[`bingham_ellipse()`](https://tobiste.github.io/structr/reference/bingham_ellipse.md),
[`confidence_ellipse()`](https://tobiste.github.io/structr/reference/confidence_ellipse.md),
[`stereo_confidence()`](https://tobiste.github.io/structr/reference/stereo_confidence.md)

## Examples

``` r
set.seed(20250411)
x <- rvmf(n = 100, Line(120, 55), k = 10)
mu <- sph_mean(x)
alpha <- sph_confidence_angle(x)

r1 <- fisher_confidence(mu, alpha = alpha)

plot(x, col = "grey")
stereo_confidence(r1, col = "red")
```
