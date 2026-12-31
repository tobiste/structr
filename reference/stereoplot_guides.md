# Stereoplot Gridlines

Adds equal-area or equal-angle projection grid to an existing stereoplot

## Usage

``` r
stereoplot_guides(
  d = 10,
  earea = NULL,
  radius = NULL,
  center = NULL,
  equator = TRUE,
  lwd = NULL,
  equator_lwd = NULL,
  rotation = 0,
  col = NULL,
  lty = NULL,
  ...
)
```

## Arguments

- d:

  angle spacing between grid lines of the projection, counted from the
  equator and from the central meridian of the grid

- earea:

  logical. Projection, either `TRUE` for equal-area (Lambert or Schmidt)
  projection, or `FALSE` for equal-angle (Wulff or stereographic)
  projection. Defaults to `getOption("structr.earea")`.

- radius:

  numeric. Radius of circle. Defaults to `getOption("structr.radius")`.

- center:

  Center position of grid lines. If `NULL` (the default), grid lines are
  centered on the origin of the stereoplot. Otherwise, this should be a
  spherical object.

- equator:

  logical. Whether the grid equator should be shown no matter how the
  grid is constructed via `d`. `TRUE` by default.

- lwd:

  Width of guide lines. Defaults to `getOption("structr.lwd")`.

- equator_lwd:

  numeric. The line width of the drawn equator grid line. By default,
  the equator is `1.5` times thicker than `lwd`.

- rotation:

  numeric. Rotation of the grid in degrees (positive for
  counter-clockwise). Ignored if `center` is given.

- col:

  Color of guide lines. Defaults to `getOption("structr.col")`.

- lty:

  Type of guide lines. Defaults to `getOption("structr.lty")`.

- ...:

  optional arguments passed to
  [`stereo_smallcircle()`](https://tobiste.github.io/structr/reference/stereo_cones.md)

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
[`stereo_point()`](https://tobiste.github.io/structr/reference/stereo_point.md),
[`stereo_segment()`](https://tobiste.github.io/structr/reference/stereo_segment.md),
[`stereoplot()`](https://tobiste.github.io/structr/reference/stereoplot.md),
[`stereoplot_ticks()`](https://tobiste.github.io/structr/reference/stereoplot_ticks.md),
[`text.spherical()`](https://tobiste.github.io/structr/reference/text.spherical.md)

## Examples

``` r
plot(c(-1, 1), c(-1, 1), type = "n", asp = 1)
stereoplot_guides(d = 5, earea = FALSE, col = "green", rotation = 20)


plot(c(-1, 1), c(-1, 1), type = "n", asp = 1)
stereoplot_guides(d = 15, earea = TRUE, col = "orange", rotation = 90)


plot(c(-1, 1), c(-1, 1), type = "n", asp = 1)
stereoplot_guides(d = 15, earea = FALSE, center = Line(120, 50), col = "red")
```
