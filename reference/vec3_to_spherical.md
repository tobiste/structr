# Convert Cartesian vectors to spherical coordinates

Convert Cartesian vectors to polar, geographical or geological
coordinates. These functions are the inverse of
[`polar_to_vec3()`](https://tobiste.github.io/structr/reference/spherical_to_vec3.md)
and related functions.

## Usage

``` r
vec3_to_polar(x)

vec3_to_geographical(x)

vec3_to_geological(x)

vec3_to_line(x)

vec3_to_plane(x)
```

## Arguments

- x:

  A `Vec3` object, a three-column matrix or data frame with the x, y and
  z components, or a numeric vector of length 3. Vectors do not need to
  have unit length.

## Value

A data frame with one row per vector and angles in degrees:

- `vec3_to_polar()`:

  `colatitude` from 0 to 180, `longitude` from 0 to below 360.

- `vec3_to_geographical()`:

  `latitude` from -90 to 90, `longitude` from -180 to below 180.

- `vec3_to_geological()`:

  `declination` from 0 to below 360, `inclination` from -90 to 90.

- `vec3_to_line()`:

  `azimuth` from 0 to below 360, `plunge` from 0 to 90.

- `vec3_to_plane()`:

  `dip_direction` from 0 to below 360, `dip` from 0 to 90.

## Details

`vec3_to_polar()`, `vec3_to_geographical()` and `vec3_to_geological()`
treat `x` as directed vectors and keep their sense.

`vec3_to_line()` and `vec3_to_plane()` treat `x` as undirected axes.
Vectors that point upwards (z \< 0) are replaced by their antipode, so
plunge and dip are always between 0 and 90 degrees. `vec3_to_plane()`
expects the pole of the plane, as returned by
[`plane_to_vec3()`](https://tobiste.github.io/structr/reference/spherical_to_vec3.md).

Some angles are not unique. The longitude, azimuth or declination of a
vector parallel to the z-axis and the dip direction of a horizontal
plane are arbitrary. A horizontal line has two equivalent azimuths, and
a vertical plane two equivalent dip directions, 180 degrees apart.
Zero-length vectors give `NA`.

## References

Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). *Statistical
Analysis of Spherical Data*. Cambridge University Press.

## See also

[`polar_to_vec3()`](https://tobiste.github.io/structr/reference/spherical_to_vec3.md)
and related functions for the inverse, and
[astronomical_coordinates](https://tobiste.github.io/structr/reference/astronomical_coordinates.md)
for astronomical systems.

## Examples

``` r
vec3_to_polar(c(0, 0, 1))
#>   colatitude longitude
#> 1          0         0
vec3_to_geographical(geographical_to_vec3(latitude = 50, longitude = 8))
#>   latitude longitude
#> 1       50         8
vec3_to_geological(geological_to_vec3(declination = 120, inclination = -30))
#>   declination inclination
#> 1         120         -30
vec3_to_line(line_to_vec3(azimuth = 120, plunge = 30))
#>   azimuth plunge
#> 1     120     30
vec3_to_plane(plane_to_vec3(dip_direction = 120, dip = 30))
#>   dip_direction dip
#> 1           120  30
```
