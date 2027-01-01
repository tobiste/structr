# Confidence region for the mean of the Bingham distribution.

Large-sample confidence region for the mean of a Bingham distribution
for anisotropic axial vectors.

## Usage

``` r
bingham_inference(x, n_points = 0L, alpha = 0.05)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates. All are
  treated as axes.

- n_points:

  A real number (non-negative integer). If `n_points` \> 0, then this
  function constructs a curve for the boundary of the confidence region.

- alpha:

  A real number, between 0 and 1. The significance level for the
  confidence region (`0.05` by default).

## Value

A list with members `directions`, `scatter`, and `angles`. The first two
members are identical to `vectors` and `values` in
[`ot_eigen()`](https://tobiste.github.io/structr/reference/ot_eigen.md).
`angles` is a pair of real numbers. They describe the confidence region,
as two distances from the mean toward the two other principal directions
(intermediate, minimum), measured along the unit sphere's surface. In
radians if `x` is a `"Vec3"` object, in degrees otherwise. If the
inference fails, then the angles are `NA`. If `n_points` \> 0, then
there is also a member `points`, with `n_points` + 1 lines delineating
the confidence region.

## Details

The semi-axis of the region from the mean (axis 1) toward axis \\j\\ is
\$\$\epsilon\_{j} = \sqrt{\frac{\chi^2\_{2; \alpha}}{2 n (a_j - a_1)
(\lambda_1 - \lambda_j)}}\$\$ where \\\lambda\\ are the eigenvalues of
the orientation tensor (trace 1) and \\a\\ the eigenvalues of \\A\\ from
[`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md).
It follows from the second derivative of the log-likelihood with respect
to a rotation of the axes. If a semi-axis is larger than 90°, the data
do not constrain the mean.

## See also

[`rbingham()`](https://tobiste.github.io/structr/reference/rbing.md) for
simulating a Bingham distribution, and
[`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md)
to estimate distribution parameters.
[`bingham_ellipse()`](https://tobiste.github.io/structr/reference/bingham_ellipse.md)
does not need a Bingham distribution.

Other distribution-inference:
[`fisher_inference()`](https://tobiste.github.io/structr/reference/fisher_inference.md),
[`watson_inference()`](https://tobiste.github.io/structr/reference/watson_inference.md)

## Examples

``` r
r <- bingham_inference(example_planes, n_points = 1e3)
r$directions
#> Line object (n = 3):
#>        azimuth   plunge
#> [1,] 169.08091 19.46169
#> [2,] 300.98901 62.11934
#> [3,]  72.03016 19.15562

stereoplot()
points(example_planes, cex = 0.7)
points(r$directions, col = 1:3, pch = 16, cex = 1.5)
stereo_lines(r$points, col = "red")
```
