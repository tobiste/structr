# Convert between astronomical coordinates and Cartesian vectors

Convert horizon, equatorial, ecliptic or galactic coordinates to unit
vectors (direction cosines) and back.

## Usage

``` r
horizon_to_vec3(azimuth, altitude)

equatorial_to_vec3(right_ascension, declination)

ecliptic_to_vec3(longitude, latitude)

galactic_to_vec3(longitude, latitude)

vec3_to_horizon(x)

vec3_to_equatorial(x)

vec3_to_ecliptic(x)

vec3_to_galactic(x)
```

## Arguments

- azimuth:

  Azimuth clockwise from north, in degrees.

- altitude:

  Angle above the horizon in degrees (-90 to 90).

- right_ascension:

  Right ascension in degrees. Multiply hours by 15.

- declination:

  Angle north of the celestial equator, in degrees (-90 to 90). Not to
  be confused with the geological declination in
  [`geological_to_vec3()`](https://tobiste.github.io/structr/reference/spherical_to_vec3.md).

- longitude, latitude:

  Ecliptic or galactic longitude and latitude in degrees.

- x:

  A `Vec3` object, a three-column matrix or data frame with the x, y and
  z components, or a numeric vector of length 3. Vectors do not need to
  have unit length.

## Value

The `*_to_vec3()` functions return a `Vec3` object. The `vec3_to_*()`
functions return a data frame with one row per vector and angles in
degrees. Azimuth, right ascension and longitude range from 0 to below
360, and altitude, declination and latitude from -90 to 90.

## Details

Each system has its own right-handed axes:

- Horizon:

  x points north, y west and z to the zenith.

- Equatorial:

  x points to the vernal equinox, y to a right ascension of 90 degrees
  and z to the north celestial pole.

- Ecliptic:

  x points to the vernal equinox, y to an ecliptic longitude of 90
  degrees and z to the north ecliptic pole.

- Galactic:

  x points to the galactic centre, y to a galactic longitude of 90
  degrees and z to the north galactic pole.

These functions only change between angles and vectors within one
system. They do not rotate from one system to another, so vectors from
different systems must not be combined. This includes horizon and
geological vectors:
[`geological_to_vec3()`](https://tobiste.github.io/structr/reference/spherical_to_vec3.md)
uses x north, y east and z down.

The longitude, azimuth or right ascension of a vector parallel to the
z-axis is arbitrary. Zero-length vectors give `NA`.

## References

Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). *Statistical
Analysis of Spherical Data*. Cambridge University Press.

## See also

[`polar_to_vec3()`](https://tobiste.github.io/structr/reference/spherical_to_vec3.md)
and
[`vec3_to_polar()`](https://tobiste.github.io/structr/reference/vec3_to_spherical.md)
for polar, geographical and geological coordinates.

## Examples

``` r
horizon_to_vec3(azimuth = 120, altitude = 30)
#> Vector (Vec3) object (n = 1):
#>          x          y          z 
#> -0.4330127 -0.7500000  0.5000000 
ecliptic_to_vec3(longitude = 200, latitude = -10)
#> Vector (Vec3) object (n = 1):
#>          x          y          z 
#> -0.9254166 -0.3368241 -0.1736482 
galactic_to_vec3(longitude = 200, latitude = -10)
#> Vector (Vec3) object (n = 1):
#>          x          y          z 
#> -0.9254166 -0.3368241 -0.1736482 

# Right ascension of 6.75 hours
sirius <- equatorial_to_vec3(right_ascension = 6.75 * 15, declination = -16.7)
vec3_to_equatorial(sirius)
#>   right_ascension declination
#> 1          101.25       -16.7
```
