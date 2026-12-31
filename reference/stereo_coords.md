# Projections of Spherical Data

Transformation of spherical coordinates into the equal-angle (Wulff or
"stereographic") or equal-area (Lambert or Schmidt) projection

## Usage

``` r
stereo_coords(
  az,
  inc,
  upper.hem = NULL,
  earea = NULL,
  radius = NULL,
  fix = TRUE
)
```

## Arguments

- az, inc:

  numeric vectors. Azimuth and Inclination in degrees.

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

- fix:

  logical. Whether coordinates should always plot in one hemisphere? If
  `FALSE`, directions pointing into the other hemisphere plot outside of
  the net.

## Value

two-column matrix with the transformed coordinates

## Details

In the equations below, \\\theta\\ is the angle between the vector and
the centre of the net, i.e. \\\theta = 90^\circ - \mathrm{inc}\\ for the
lower hemisphere and \\\theta = 90^\circ + \mathrm{inc}\\ for the upper
hemisphere, \\\phi\\ is the azimuth measured clockwise from north, and
\\r\\ is the radius of the net (`radius`). A point with the polar
coordinates \\(\rho, \psi)\\ is plotted at \$\$x = \rho \sin{\psi},
\quad y = \rho \cos{\psi}\$\$

### Wulff, or "stereographic", projection

**Definition** \\\rho = r \tan{\frac{\theta}{2}}\\, \\\psi = \phi\\, \\0
\le \rho \le r\\, and \\0 \le \psi \< 2\pi\\.

**Properties** This is an equal-angle projection: great and small
circles project as circular arcs, hence, for example, a contour plot of
a unimodal data set which exhibits circular contours following
projection onto a Wulff net indicates that the data are isotropic about
their preferred direction.

### Lambert, or Schmidt, projection

**Definition** \\\rho = r \sqrt{2} \sin{\frac{\theta}{2}}\\, \\\psi =
\phi\\, \\0 \le \rho \le r\\, and \\0 \le \psi \< 2\pi\\.

**Properties** This is an equal-area projection: equal areas on the
surface of the sphere map to equal areas on the plane of projection.
Hence, densities of points are preserved, an important consideration
when using contoured densities.

Note that Fisher et al. (1987) define this projection as \\\rho = 2
\sin{\frac{\theta}{2}}\\ with \\0 \le \rho \le \sqrt{2}\\, which
corresponds to \\r = \sqrt{2}\\. Here, the projection is scaled so that
both nets have the same radius.

## References

Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). *Statistical
Analysis of Spherical Data*. Cambridge University Press.

## See also

[structr-options](https://tobiste.github.io/structr/reference/structr-options.md)

## Examples

``` r
stereo_coords(90, 10)
#>            x            y
#> inc 0.909039 5.566258e-17
stereo_coords(90, 10, earea = TRUE, upper.hem = TRUE)
#>             x             y
#> inc -0.909039 -1.669877e-16
```
