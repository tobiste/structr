# Bootstrapped confidence ellipse

Bootstrapped projected mean with percentile confidence region and
hypothesis tests

## Usage

``` r
confidence_ellipse(
  x,
  n_iter = 10000L,
  alpha = 0.05,
  res = 512L,
  isotropic = FALSE,
  axial = !is.Ray(x),
  bootstrap = TRUE
)
```

## Source

modified after `geologyGeometry` (J.R. Davis):
http://www.joshuadavis.us/software/

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`

- n_iter:

  integer. Number of bootstrap iterations (`10000` by default).

- alpha:

  numeric. Level of significance \\\alpha\\ (`0.05` by default).

- res:

  integer. Number of vectors along the boundary of the (1 - `alpha`) \*
  100% percentile region. No boundary is returned if `0`.

- isotropic:

  logical. If `TRUE`, forces the inverse covariance to the identity
  matrix and hence the region to be circular.

- axial:

  logical. Whether `x` are axes (`TRUE`) or directed vectors (`FALSE`).
  By default, only `"Ray"` objects are directed.

- bootstrap:

  logical. Set to `FALSE` if `x` already contains bootstrapped
  estimates, e.g. the principal stress axes of resampled fault data.
  Then `x` is not resampled and the region contains \\1 - \alpha\\ of
  `x`.

## Value

object of class `"confidence_region"`, a list with

- `center`:

  Projected mean of `x`, in the class of `x`

- `cov_inv`:

  Inverse covariance matrix in the tangent space, which is the identity
  if `isotropic` is `TRUE`

- `rotation`:

  Rotation matrix. The rows are the center and the two axes of the
  tangent space.

- `quantiles`:

  Quantiles of the Mahalanobis distance of the bootstrapped means

- `pvalue`:

  p-value of each bootstrapped mean, i.e. the fraction of bootstrapped
  means that are farther from `center`

- `pvalue.FUN`:

  Function that gives the p-value for the null-hypothesis that the given
  vector (spherical object) is the mean

- `angles`:

  Semi-axes of the confidence ellipse, in ascending order (in radians if
  `x` is a `"Vec3"` object, in degrees if otherwise.)

- `ellipse`:

  Confidence ellipse given as `"Vec3"` object with `res` vectors. For
  planes, these are the poles.

- `boot`:

  Bootstrapped means as `"Vec3"` object

## Details

The data are resampled with replacement `n_iter` times. The region is
centered on the projected mean of `x` and contains \\1 - \alpha\\ of the
bootstrapped means, based on their Mahalanobis distance in the tangent
space at the center (Davis and Titus, 2017, Sections 5.3 and 5.5).

## Note

The user should check that the bootstrapped means (`boot`) form a tight
ellipsoidal cluster, before taking such a region seriously. The regions
tend to be too small for small samples (Davis and Titus, 2017, Section
5.6).

## References

Davis, J. R., & Titus, S. J. (2017). Modern methods of analysis for
three-dimensional orientational data. Journal of Structural Geology, 96,
65–89.
[doi:10.1016/j.jsg.2017.01.002](https://doi.org/10.1016/j.jsg.2017.01.002)

## See also

Other confidence:
[`bingham_confidence()`](https://tobiste.github.io/structr/reference/bingham_confidence.md),
[`bingham_ellipse()`](https://tobiste.github.io/structr/reference/bingham_ellipse.md),
[`fisher_confidence()`](https://tobiste.github.io/structr/reference/fisher_confidence.md),
[`stereo_confidence()`](https://tobiste.github.io/structr/reference/stereo_confidence.md)

## Examples

``` r
set.seed(20250411)
ce <- confidence_ellipse(example_lines, n_iter = 1000)

# Do the bootstrapped means form an ellipsoidal cluster?
plot(example_lines, col = "grey")
points(ce$boot, pch = 16, cex = 0.3)
stereo_confidence(ce, col = "red")


# Hypothesis testing (reject if p-value < alpha):
ce$pvalue.FUN(Line(90, 0))
#> [1] 0
```
