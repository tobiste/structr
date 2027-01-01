# Spherical Linear Interpolation (Slerp)

Returns the spherical linear interpolation of points between two vectors

## Usage

``` r
slerp(x0, x1, t, ...)

# Default S3 method
slerp(x0, x1, t, ...)

# S3 method for class 'spherical'
slerp(x0, x1, t, axial = NULL, ...)

# S3 method for class 'Pair'
slerp(x0, x1, t, ...)
```

## Arguments

- x0, x1:

  objects of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"` for the
  first and the last points of the to be interpolated arc. Each must be
  a single vector.

- t:

  numeric. Interpolation factor(s) (`t = [0, 1]`).

- ...:

  not used.

- axial:

  logical. If `TRUE`, `x0` and `x1` are axes and the path is the shorter
  way between them (never more than 90 degrees). If `FALSE`, the path
  connects the directed vectors (up to 180 degrees). By default
  (`NULL`), the path is axial if either is a `"Line"` or `"Plane"`, as
  in
  [`angle()`](https://tobiste.github.io/structr/reference/vector-angle.md)
  and
  [`stereo_segment()`](https://tobiste.github.io/structr/reference/stereo_segment.md).

## Value

object of class `x0` with one row for each `t`

## Details

A Slerp path is the spherical geometry equivalent of a path along a line
segment in the plane; a great circle is a spherical geodesic. The Slerp
formula is derived from the spherical law of sines. The formula for
Slerp between two unit vectors `x0` and `x1` is: \$\$\text{Slerp}(x_0,
x_1; t) = \frac{sin((1 - t) \theta)}{sin(\theta)} x_0 + \frac{sin(t
\theta)}{sin(\theta)} x_1\$\$ where the angle \\\theta\\ is the angle
between `x0` and `x1`, and `t` is the interpolation factor (ranging from
0 to 1), i.e. the fraction along the geodesic path between `x0` and `x1`
for which interpolated vector will be calculated.

## Note

For opposite vectors, the path is not unique. An arbitrary one is
returned with a warning.

## See also

[`stereo_segment()`](https://tobiste.github.io/structr/reference/stereo_segment.md)
for plotting the Slerp path as a line

## Examples

``` r
x0 <- Line(120, 7)
x1 <- Line(10, 13)
t <- seq(0, 1, .05)
xslerp <- slerp(x0, x1, t)

plot(xslerp, col = assign_col(t))
points(rbind(x0, x1))
```
