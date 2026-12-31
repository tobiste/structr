# Plot Focal Mechanism Solution in a Spherical Plot

Shows the principal faults associated with a stress tensor and a given
friction coefficient using the focal mechanism / beach ball style.

## Usage

``` r
stereo_fms(
  sigma,
  friction = 0.6,
  fill = TRUE,
  col = "#BEBEBE80",
  border = "black",
  upper.hem = NULL,
  earea = NULL,
  radius = NULL,
  ...
)
```

## Arguments

- sigma:

  symmetric 3x3 matrix. The (reduced) stress tensor.

- friction:

  numeric. Coefficient of friction (0.6 by default)

- fill:

  logical. Whether to fill the quadrants that contain \\\sigma_3\\?

- col:

  fill color of the quadrants

- border:

  color of the principal fault planes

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

  optional plotting parameters passed to
  [`stereo_greatcircle()`](https://tobiste.github.io/structr/reference/stereo_cones.md)

## Value

`"Fault"` object

## See also

[`principal_fault()`](https://tobiste.github.io/structr/reference/principal_fault.md)

## Examples

``` r
f <- angelier1990$TYM
sig <- reduced_stress(f)

stereoplot()
stereo_fms(sig)
```
