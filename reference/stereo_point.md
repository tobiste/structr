# Stereographic Projection of Lines and Planes

Visualization of lines, planes in a stereographic projection.

## Usage

``` r
stereo_point(
  x,
  col = 1,
  pch = 20,
  lab = NULL,
  text.pos = 4,
  cex = 1,
  upper.hem = NULL,
  earea = NULL,
  radius = NULL,
  ...
)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`, where the rows are the observations and the columns are the
  coordinates.

- col:

  color

- pch:

  plotting character

- lab:

  character. text labels

- text.pos:

  position for labels

- cex:

  character expansion of the points

- upper.hem:

  logical. Whether the projection is shown for upper hemisphere (`TRUE`)
  or lower hemisphere (`FALSE`). Defaults to
  `getOption("structr.upper.hem")`.

- earea:

  logical. Projection, either `TRUE` for equal-area (Lambert or Schmidt)
  projection, or `FALSE` for equal-angle (Wulff or stereographic)
  projection. Defaults to `getOption("structr.earea")`.

- radius:

  numeric. Radius of circle. Defaults to `getOption("structr.radius")`.

- ...:

  optional graphical parameters passed to
  [`graphics::points()`](https://rdrr.io/r/graphics/points.html)

## Value

two-column matrix of the stereographic or equal-area coordinates

## Note

`"Plane"`, `"Pair"`, and `"Fault"` objects will be displayed as pole to
the plane (only).

Rows of `x` with missing values are omitted. Arguments with one value
for each row, such as `col`, `pch`, or `lab`, still refer to the rows of
the original `x`.

## See also

Other stereo-plot:
[`arrows`](https://tobiste.github.io/structr/reference/arrows.md),
[`fault-plot`](https://tobiste.github.io/structr/reference/fault-plot.md),
[`lines`](https://tobiste.github.io/structr/reference/lines.md),
[`plot-spherical`](https://tobiste.github.io/structr/reference/plot-spherical.md),
[`points.spherical()`](https://tobiste.github.io/structr/reference/points.spherical.md),
[`stereo_cones`](https://tobiste.github.io/structr/reference/stereo_cones.md),
[`stereo_confidence()`](https://tobiste.github.io/structr/reference/stereo_confidence.md),
[`stereo_contour`](https://tobiste.github.io/structr/reference/stereo_contour.md),
[`stereo_lines()`](https://tobiste.github.io/structr/reference/stereo_lines.md),
[`stereo_segment()`](https://tobiste.github.io/structr/reference/stereo_segment.md),
[`stereoplot()`](https://tobiste.github.io/structr/reference/stereoplot.md),
[`stereoplot_guides()`](https://tobiste.github.io/structr/reference/stereoplot_guides.md),
[`stereoplot_ticks()`](https://tobiste.github.io/structr/reference/stereoplot_ticks.md),
[`text.spherical()`](https://tobiste.github.io/structr/reference/text.spherical.md)

## Examples

``` r
stereoplot()
stereo_point(Line(c(90, 80), c(10, 75)), lab = c("L1", "L2"))
stereo_point(Plane(120, 30), lab = "P", col = "red")
```
