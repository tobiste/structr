# Least-Squares Small and Great Circle Fit for Spherical Data

Finds the small and great circles that minimize the sum of the squared
angular distances between the data and the circle (Gray et al., 1980).

## Usage

``` r
regression_gray(
  x,
  out = c("great", "small", "both"),
  sigma = 10,
  tol = NULL,
  max_iter = 100,
  verbose = FALSE,
  axial = NULL
)

regression_smallcircle_gray(
  x,
  sigma = 10,
  tol = NULL,
  max_iter = 100,
  verbose = FALSE,
  axial = NULL
)

regression_greatcircle_gray(
  x,
  sigma = 10,
  tol = NULL,
  max_iter = 100,
  verbose = FALSE,
  axial = NULL
)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- out:

  character. Type of regression. `"small"` for a small-circle fit,
  `"great"` for the great-circle fit, and `"both"` for small- and
  great-circle estimates.

- sigma:

  numeric. Known standard deviation of the angular errors (in degrees)
  for the goodness-of-fit test. Default is `10`

- tol:

  numeric. Convergence tolerance (radians). Defaults to
  `getOption("structr.tol")`.

- max_iter:

  integer. Maximum number of iterations. Default is `100`

- verbose:

  logical. Whether results of the iteration should be printed during the
  calculation. Default is `FALSE`

- axial:

  logical. Whether the data are axes, i.e. \\x\\ and \\-x\\ are the
  same. By default, `TRUE` for lines and planes, and `FALSE` for rays
  and vectors.

## Value

list.

- `vec`:

  the axis of the circle solution. `"Vec3"` or `"Ray"` if `x` has this
  class, `"Line"` otherwise

- `cone`:

  Half-apical angle of the small-circle (never more than 90°). Always
  90° for a great-circle solution.

- `rss`:

  Residual sum of squares

- `r_squared`:

  \\R^2\\, the proportion of the Fréchet variance explained by the
  circle

- `residuals`:

  Angle of each observation from the circle

- `iterations`, `converged`, `p`:

  Diagnostics of the iteration, and the number of observations

- `type`:

  character. Type of the solution

- `statistic`, `df`, `p_value`:

  Statistic, degrees of freedom and p-value of the \\\chi^2\\
  goodness-of-fit test

Angles are in radians if `x` is a `"Vec3"` object, and in degrees
otherwise.

If `out = "both"`, a list of both solutions (`great` and `small`) and
their `comparison`:

- `Vr`:

  Test statistic \\V_r\\

- `df1`, `df2`:

  Degrees of freedom of the F distribution

- `p_value`:

  P-value of the comparison test

- `interpretation`:

  character. Result of the test at the 5% level

## Details

**Axes:** a small circle that crosses the edge of the stereonet
continues on the opposite side. Hence, the signs of lines and poles are
chosen so that they lie on one continuous arc, and the result does not
change if the data are rotated. Gray et al. (1980) fit the direction
cosines as they are. To do so, use `axial = FALSE`. Then, lines and
poles are vectors that point to the lower hemisphere. The great circle
is the same in both cases.

The order of the data does not matter. To fit the change of a direction
along a profile or through time, see
[`regression_greatcircle()`](https://tobiste.github.io/structr/reference/best_fit.md).

### Goodness-of-fit test

\\\chi^2\\ goodness-of-fit check against an independently known error
variance \\\sigma^2\\: \$\$\sum R_i^2 / \sigma^2 \sim \chi^2\_{p-q}\$\$
where \\p\\ is the number of data, and \\q\\ the number of estimated
parameters: \\q=2\\ for a great circle (the axis is a unit vector, i.e.
it has two free parameters) and \\q=3\\ for a small circle. A small
p-value indicates that the circle does not explain the data.

### Test whether a small-circle fit is a significant improvement over the

corresponding great-circle fit

\$\$V_r = (p-3) \[(r_g - r_c) / r_c\] \sim F(1, p-3)\$\$ under the
paper's normal-residual assumptions, where \\r_g\\ and \\r_c\\ are the
residual sum of squares of the great and the small circle.

## References

Gray, N.H., Geiser, P.A., Geiser, J.R. (1980). On the least-squares fit
of small and great circles to spherically projected orientation data.
Mathematical Geology, 12(3), 173–184.

## See also

[`regression_smallcircle()`](https://tobiste.github.io/structr/reference/best_fit.md),
[`regression_greatcircle()`](https://tobiste.github.io/structr/reference/best_fit.md)

## Examples

``` r
data("gray_example")
cleavage <- gray_example[1:8, ]
bedding <- gray_example[9:16, ]

# regression:
best_clea <- regression_gray(cleavage, out = "both")
best_bedd <- regression_gray(bedding, out = "both")
best_all <- regression_gray(gray_example, out = "both")

# R-squared values:
best_clea$great$r_squared
#> [1] 0.9935579
best_bedd$great$r_squared
#> [1] 0.9958869
best_all$great$r_squared
#> [1] 0.9885134

stereoplot()
points(cleavage, col = "blue")
points(bedding, col = "red", pch = "x")

# best for cleavage
lines(best_clea$small$vec, best_clea$small$cone, col = "lightblue")
lines(best_clea$great$vec, 90, lty = 2, col = "blue")

# best for bedding
lines(best_bedd$small$vec, best_bedd$small$cone, col = "sienna")
lines(best_bedd$great$vec, 90, lty = 2, col = "red")

# best for all
lines(best_all$small$vec, best_all$small$cone, col = "gray70")
lines(best_all$great$vec, 90, lty = 2, col = "gray60")


# Compare small and great-circle solution:
best_clea$comparison
#> $Vr
#> [1] 8.240347
#> 
#> $df1
#> [1] 1
#> 
#> $df2
#> [1] 5
#> 
#> $p_value
#> [1] 0.03497006
#> 
#> $interpretation
#> [1] "small circle is a significant improvement over the great circle (p<0.05)"
#> 
best_bedd$comparison
#> $Vr
#> [1] 0.09670531
#> 
#> $df1
#> [1] 1
#> 
#> $df2
#> [1] 5
#> 
#> $p_value
#> [1] 0.7683665
#> 
#> $interpretation
#> [1] "no significant improvement over the great circle (p>=0.05)"
#> 
best_all$comparison
#> $Vr
#> [1] 0.3358811
#> 
#> $df1
#> [1] 1
#> 
#> $df2
#> [1] 13
#> 
#> $p_value
#> [1] 0.5721236
#> 
#> $interpretation
#> [1] "no significant improvement over the great circle (p>=0.05)"
#> 
```
