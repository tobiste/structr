# Meridional Projections

Initialize the plot for meridional equal-angle projections (Wulff or
"stereographic") or equal-area (Schmidt or Lambert) projections.

## Usage

``` r
stereoplot(
  earea = NULL,
  guides = NULL,
  d = NULL,
  col = NULL,
  lwd = NULL,
  lty = NULL,
  border.col = NULL,
  title = NULL,
  sub = NULL,
  origin.text = NULL,
  labels = NULL,
  ladj = NULL,
  centercross = NULL,
  ticks = NULL,
  radius = NULL,
  center = NULL,
  upper.hem = NULL
)
```

## Arguments

- earea:

  logical. Projection, either `TRUE` for equal-area (Lambert or Schmidt)
  projection, or `FALSE` for equal-angle (Wulff or stereographic)
  projection. Defaults to `getOption("structr.earea")`.

- guides:

  logical. Whether guides of the projection grid should be added to the
  plot. Defaults to `getOption("structr.guides")`.

- d:

  integer. Angle distance between guides. Defaults to
  `getOption("structr.d")`.

- col:

  Color of guide lines. Defaults to `getOption("structr.col")`.

- lwd:

  Width of guide lines. Defaults to `getOption("structr.lwd")`.

- lty:

  Type of guide lines. Defaults to `getOption("structr.lty")`.

- border.col:

  color of primitive circle (frame), center-cross and ticks of the
  stereo plot. Defaults to `getOption("structr.border.col")`.

- title, sub:

  character. Title and subtitle of plot

- origin.text:

  character. Text at the origin of the azimuth, i.e. at the top of the
  plot. Defaults to `getOption("structr.origin.text")`.

- labels:

  this can either be a logical value specifying whether (numerical)
  annotations are to be made next to the tick marks, or a character or
  expression vector of labels to be placed next to the tick points (one
  for each tick, clockwise from north). Defaults to
  `getOption("structr.labels")`.

- ladj:

  adjustment for all labels away from origin of projection circle. This
  essentially an amount that is added to `radius` and the length of the
  ticks. Defaults to `getOption("structr.ladj")`.

- centercross:

  logical. Whether a center cross should be added (`TRUE` by default).
  Defaults to `getOption("structr.centercross")`.

- ticks:

  integer. Angle between ticks, or `FALSE` for no ticks. Defaults to
  `getOption("structr.ticks")`.

- radius:

  numeric. Radius of circle. Defaults to `getOption("structr.radius")`.

- center:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"` specifying
  the center of the projection grid. If `NULL` (the default), the center
  is at the origin of the plot (i.e. meridonal). Overwrites `guides`.

- upper.hem:

  logical. Hemisphere in which the grid around `center` is shown.
  Defaults to `getOption("structr.upper.hem")`.

## See also

[structr-options](https://tobiste.github.io/structr/reference/structr-options.md)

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
[`stereoplot_guides()`](https://tobiste.github.io/structr/reference/stereoplot_guides.md),
[`stereoplot_ticks()`](https://tobiste.github.io/structr/reference/stereoplot_ticks.md),
[`text.spherical()`](https://tobiste.github.io/structr/reference/text.spherical.md)

## Examples

``` r
stereoplot(guides = TRUE)


stereoplot(ticks = 30, title = "title", sub = "subtitle", border.col = "purple", labels = TRUE)


stereoplot(center = Line(120, 50))
```
