# Convert spherical coordinates to Cartesian direction cosines

Convert polar, geographical or geological coordinates to unit vectors
(direction cosines).

## Usage

``` r
polar_to_vec3(colatitude, longitude)

geographical_to_vec3(latitude, longitude)

geological_to_vec3(declination, inclination)

line_to_vec3(azimuth, plunge)

plane_to_vec3(dip_direction, dip)
```

## Arguments

- colatitude:

  Angle from the positive z-axis, in degrees (0 to 180).

- longitude:

  Angle in the xy-plane from the positive x-axis towards the positive
  y-axis, in degrees.

- latitude:

  Geographical latitude in degrees (-90 to 90).

- declination, azimuth:

  Direction clockwise from north, in degrees.

- inclination, plunge:

  Angle from the horizontal, in degrees, positive downwards.

- dip_direction:

  Dip direction of the plane, clockwise from north, in degrees.

- dip:

  Dip angle of the plane in degrees (0 to 90).

## Value

A `Vec3` object holding the x, y and z direction cosines.

## Details

All functions use the polar form \$\$x = \sin\theta \cos\phi, \quad y =
\sin\theta \sin\phi, \quad z = \cos\theta\$\$ where \\\theta\\ is the
colatitude and \\\phi\\ the longitude.

The meaning of the axes depends on the coordinate system:

- Geographical:

  x points to latitude 0, longitude 0, y to latitude 0, longitude 90 and
  z to the North Pole.

- Geological:

  x points north, y east and z down.

`plane_to_vec3()` returns the downward pole (normal) of the plane, not
its dip vector. For the dip vector use
`line_to_vec3(dip_direction, dip)`.

## References

Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). *Statistical
Analysis of Spherical Data*. Cambridge University Press.

## See also

[`vec3_to_polar()`](https://tobiste.github.io/structr/reference/vec3_to_spherical.md)
and related functions for the inverse, and
[astronomical_coordinates](https://tobiste.github.io/structr/reference/astronomical_coordinates.md)
for astronomical systems.

## Examples

``` r
polar_to_vec3(colatitude = 90, longitude = 0)
#> Vector (Vec3) object (n = 1):
#>            x            y            z 
#> 1.000000e+00 0.000000e+00 6.123234e-17 
geographical_to_vec3(latitude = 50, longitude = 8)
#> Vector (Vec3) object (n = 1):
#>          x          y          z 
#> 0.63653204 0.08945874 0.76604444 
geological_to_vec3(declination = 120, inclination = -30)
#> Vector (Vec3) object (n = 1):
#>          x          y          z 
#> -0.4330127  0.7500000 -0.5000000 
line_to_vec3(azimuth = 120, plunge = 30)
#> Vector (Vec3) object (n = 1):
#>          x          y          z 
#> -0.4330127  0.7500000  0.5000000 
plane_to_vec3(dip_direction = 120, dip = 30)
#> Vector (Vec3) object (n = 1):
#>          x          y          z 
#>  0.2500000 -0.4330127  0.8660254 
```
