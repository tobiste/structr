# Add Arrows to a Stereoplot

A quiver plot displays displacement vectors pointing into the direction
of movement.

## Usage

``` r
stereo_arrows(
  x,
  sense,
  scale = 0.1,
  angle = 10,
  length = 0.1,
  upper.hem = NULL,
  earea = NULL,
  radius = NULL,
  ...
)

stereo_hoeppener(
  pole,
  slip,
  scale = 0.1,
  angle = 10,
  length = 0.1,
  upper.hem = NULL,
  earea = NULL,
  radius = NULL,
  ...
)

# S3 method for class 'spherical'
arrows(x, sense, ...)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- sense:

  numeric. Sense of the line on a fault plane. Either `1` or `-1` for
  normal or thrust offset, respectively. The `"sense"` is the sign of
  the fault's rake (see
  [`Fault_from_rake()`](https://tobiste.github.io/structr/reference/fault-rake.md)
  for details).

- scale:

  numeric. Scales the length of the vector (as fraction of the radius).
  `0.1` by default

- angle:

  numeric. Angle from the shaft of the arrow to the edge of the arrow
  head.

- length:

  numeric. Length of the edges of the arrow head (in inches).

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

  arguments passed to
  [`graphics::arrows()`](https://rdrr.io/r/graphics/arrows.html)

- pole, slip:

  spherical object. The plane normal and a slip vector

## See also

[`hoeppener()`](https://tobiste.github.io/structr/reference/fault-plot.md),
[`angelier()`](https://tobiste.github.io/structr/reference/fault-plot.md)

Other stereo-plot:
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
[`stereoplot_guides()`](https://tobiste.github.io/structr/reference/stereoplot_guides.md),
[`stereoplot_ticks()`](https://tobiste.github.io/structr/reference/stereoplot_ticks.md),
[`text.spherical()`](https://tobiste.github.io/structr/reference/text.spherical.md)

## Examples

``` r
set.seed(20250411)
stereoplot()
p <- rvmf(n = 100)
stereo_arrows(p, sense = 1, col = "red")
```
