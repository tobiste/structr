# Plot Spherical Objects

Plot Spherical Objects

## Usage

``` r
# S3 method for class 'Line'
plot(x, upper.hem = NULL, earea = NULL, grid.params = list(), ...)

# S3 method for class 'Vec3'
plot(x, upper.hem = NULL, earea = NULL, grid.params = list(), ...)

# S3 method for class 'Ray'
plot(x, upper.hem = NULL, earea = NULL, grid.params = list(), pch = NULL, ...)

# S3 method for class 'Plane'
plot(x, upper.hem = NULL, earea = NULL, grid.params = list(), ...)

# S3 method for class 'Pair'
plot(x, upper.hem = NULL, earea = NULL, grid.params = list(), ...)

# S3 method for class 'Fault'
plot(x, upper.hem = NULL, earea = NULL, grid.params = list(), ...)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`, where the rows are the observations and the columns are the
  coordinates.

- upper.hem:

  logical. Whether the projection is shown for upper hemisphere (`TRUE`)
  or lower hemisphere (`FALSE`). Defaults to
  `getOption("structr.upper.hem")`.

- earea:

  logical. Projection, either `TRUE` for equal-area (Lambert or Schmidt)
  projection, or `FALSE` for equal-angle (Wulff or stereographic)
  projection. Defaults to `getOption("structr.earea")`.

- grid.params:

  list. Parameters passed to
  [`stereoplot()`](https://tobiste.github.io/structr/reference/stereoplot.md).
  `radius` is also used for `x`.

- ...:

  parameters passed to
  [`stereo_point()`](https://tobiste.github.io/structr/reference/stereo_point.md),
  [`stereo_smallcircle()`](https://tobiste.github.io/structr/reference/stereo_cones.md),
  [`stereo_greatcircle()`](https://tobiste.github.io/structr/reference/stereo_cones.md),
  or
  [`fault_plot()`](https://tobiste.github.io/structr/reference/fault-plot.md)

- pch:

  plotting character

## Details

If `x` is a Ray and `pch` is `NULL`, solid symbols show rays pointing
into the displayed hemisphere (the lower one by default), while open
symbols point into the other hemisphere.

Rows of `x` with missing values are omitted. Arguments with one value
for each row, such as `col`, `pch`, or `lab`, still refer to the rows of
the original `x`.

## See also

Other stereo-plot:
[`arrows`](https://tobiste.github.io/structr/reference/arrows.md),
[`fault-plot`](https://tobiste.github.io/structr/reference/fault-plot.md),
[`lines`](https://tobiste.github.io/structr/reference/lines.md),
[`points.spherical()`](https://tobiste.github.io/structr/reference/points.spherical.md),
[`stereo_cones`](https://tobiste.github.io/structr/reference/stereo_cones.md),
[`stereo_confidence()`](https://tobiste.github.io/structr/reference/stereo_confidence.md),
[`stereo_contour`](https://tobiste.github.io/structr/reference/stereo_contour.md),
[`stereo_lines()`](https://tobiste.github.io/structr/reference/stereo_lines.md),
[`stereo_point()`](https://tobiste.github.io/structr/reference/stereo_point.md),
[`stereo_segment()`](https://tobiste.github.io/structr/reference/stereo_segment.md),
[`stereoplot()`](https://tobiste.github.io/structr/reference/stereoplot.md),
[`stereoplot_guides()`](https://tobiste.github.io/structr/reference/stereoplot_guides.md),
[`stereoplot_ticks()`](https://tobiste.github.io/structr/reference/stereoplot_ticks.md),
[`text.spherical()`](https://tobiste.github.io/structr/reference/text.spherical.md)

## Examples

``` r
plot(rvmf(10, mu = Vec3(1, 0, 0))) # Vec

plot(Line(c(90, 80), c(10, 75)), lab = c("L1", "L2"))

plot(Ray(c(90, 80), c(10, 75), sense = c(1, -1)), lab = c("L1", "L2"))

plot(Plane(120, 30), col = "red")

plot(Pair(120, 50, 36, 8))

plot(Fault(120, 50, 36, 8, -1))
```
