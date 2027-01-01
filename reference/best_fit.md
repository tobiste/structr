# Least-Squares Geodesic Regression of Small and Great Circles for Spherical Data

Fits a great or small circle to a set of vectors, either to the
directions alone, or as a steady rotation that depends on an independent
scalar variable.

## Usage

``` r
regression_greatcircle(
  x,
  val = NULL,
  iterations = 1000L,
  n_points = 100L,
  num_seeds = 5L,
  max_rotation = 360
)

regression_smallcircle(
  x,
  val = NULL,
  num_seeds = 5L,
  iterations = 1000L,
  n_points = 100L,
  max_rotation = 360
)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- val:

  A vector of real numbers. Values of the independent scalar variable,
  e.g. distance or time. Same length as `x`. If `NULL` (the default),
  the circle is fitted to the directions alone.

- iterations:

  A real number (positive integer). A bound on the number of numerical
  optimization iterations allowed.

- n_points:

  A real number (positive integer). The number of points along the
  regression curve requested.

- num_seeds:

  A real number (positive integer). The number of starting solutions
  that are optimized if there is a `val`. They are the best ones of a
  regular grid, i.e. the result is not random.

- max_rotation:

  numeric. Bound on the total rotation between the smallest and the
  largest `val`, in degrees. Default is 360, i.e. one full turn in both
  directions.

## Value

list.

- `vec`:

  axis of best-fit great- or small-circle. `"Vec3"` or `"Ray"` if `x`
  has this class, `"Line"` otherwise

- `cone`:

  half-apical angle of the best-fit circle, never more than 90°, which
  is a great circle

- `convergence`:

  An integer code. `0` indicates successful completion.

- `min_eigenvalue`:

  Positive if successful completion

- `r_squared`:

  \\R^2 = 1 - E / J\\ of the regression, where \\E\\ is half of the mean
  squared residual and \\J\\ is the Fréchet variance

- `points`:

  A set of Vec3 points for the regression line, or for the entire circle
  if there is no `val`

- `range`:

  Rotation about `vec` (right-hand rule) per unit of `val`. `NA` if
  there is no `val`.

- `prediction`:

  Function that returns the predicted vectors for given values of `val`.
  `NULL` if there is no `val`.

Angles are in radians if `x` is of class `"Vec3"`, and in degrees
otherwise.

## Details

**Without `val`**, the squared angular distances of the vectors from the
circle are minimized, as in
[`regression_gray()`](https://tobiste.github.io/structr/reference/regression-gray.md).
The order of the vectors does not matter. This is what is needed for
fold axes, i.e. for poles to bedding or cleavage.

**With `val`**, the vector \\x_i\\ is predicted at the position \\\exp(M
s_i) b\\ on the circle, where \\s_i\\ is the value of `val`. The squared
angular distances of the vectors from their *predicted positions* are
minimized (Davis and Titus, 2017, Section 6.2). Use this only if `val`
has a meaning. Row numbers (`val = seq_len(nrow(x))`) assume that the
data are equally spaced along the circle and sorted. A fast enough
rotation fits any data. Hence `max_rotation`, and the significance
should be tested using
[`perm_rsq()`](https://tobiste.github.io/structr/reference/perm-rsq.md).

Lines and planes are axes, rays and vectors are directed.

## References

Davis, J.R. and Titus, S.J. (2017). Modern methods of analysis for
three-dimensional orientational data. Journal of Structural Geology, 96,
65–89.
[doi:10.1016/j.jsg.2017.01.002](https://doi.org/10.1016/j.jsg.2017.01.002)

## See also

Other geodesic-regression:
[`perm-rsq`](https://tobiste.github.io/structr/reference/perm-rsq.md)

## Examples

``` r
data("gray_example")
cleavage <- gray_example[1:8, ]
bedding <- gray_example[9:16, ]

bestgc_clea <- regression_greatcircle(cleavage)
bestgc_bedd <- regression_greatcircle(bedding)

bestsc_clea <- regression_smallcircle(cleavage)
bestsc_bedd <- regression_smallcircle(bedding)

stereoplot()
points(cleavage, col = "blue")
points(bedding, col = "red", pch = "x")

# best for cleavage
lines(bestsc_clea$vec, bestsc_clea$cone, col = "lightblue")
points(bestsc_clea$vec, col = "lightblue", pch = 16)
lines(bestgc_clea$vec, lty = 2, col = "blue")
points(bestgc_clea$vec, col = "blue", pch = 17)

# best for bedding
lines(bestsc_bedd$vec, bestsc_bedd$cone, col = "sienna")
points(bestsc_bedd$vec, col = "sienna", pch = 16)
lines(bestgc_bedd$vec, lty = 2, col = "red")
points(bestgc_bedd$vec, col = "red", pch = 17)


# Lines that rotate by 2 degrees per km along a profile
set.seed(20250411)
km <- sort(runif(30, 0, 50))
l <- Line(20 + 2 * km, rnorm(30, 10, 5))
r <- regression_greatcircle(l, val = km)
r$range
#> [1] 1.965186
r$r_squared
#> [1] 0.9468815
Line(r$prediction(c(0, 25, 50)))
#> Line object (n = 3):
#>        azimuth    plunge
#> [1,]  20.58566  5.090149
#> [2,]  69.90600 10.856050
#> [3,] 119.80892  9.076910
```
