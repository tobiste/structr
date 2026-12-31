# Confidence region for Bingham statistics

Bingham confidence ellipse

## Usage

``` r
bingham_confidence(stats, n = 512L)
```

## Arguments

- stats:

  Output of
  [`bingham_statistics()`](https://tobiste.github.io/structr/reference/bingham_statistics.md)
  or
  [`bingham_ellipse()`](https://tobiste.github.io/structr/reference/bingham_ellipse.md)

- n:

  integer. Number of points along the boundary of the region

## Value

object of class `"confidence_region"`, a list with the `center` and the
boundary (`ellipse`) as `"Vec3"` object. For planes, the latter are the
poles.

## See also

Other confidence:
[`bingham_ellipse()`](https://tobiste.github.io/structr/reference/bingham_ellipse.md),
[`confidence_ellipse()`](https://tobiste.github.io/structr/reference/confidence_ellipse.md),
[`fisher_confidence()`](https://tobiste.github.io/structr/reference/fisher_confidence.md),
[`stereo_confidence()`](https://tobiste.github.io/structr/reference/stereo_confidence.md)

## Examples

``` r
set.seed(20250411)
a <- cov(iris[, 1:3])
x <- rbingham(100, a, "Line")
plot(x, col = "grey")
stereo_confidence(bingham_confidence(bingham_statistics(x)), col = "red")


stereoplot()
points(example_planes, col = "grey", pch = 16)
stereo_confidence(bingham_confidence(bingham_statistics(example_planes)), col = "red")
```
