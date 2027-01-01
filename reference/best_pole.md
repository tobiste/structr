# Cone or Plane Best Fit of Conically or Cylindrical Disposed Plane Poles

Finding the best fit pole of rotation for a given set of points that are
assumed to lie on a mutual small or great circle using the algorithm of
Ramsay (1967).

## Usage

``` r
regression_cone_ramsay(x)

regression_plane_ramsay(x)
```

## Arguments

- x:

  matrix, where the rows are the observations and the columns are the
  coordinates of points

## Value

numeric vector with

- `x`,`y`,`z`:

  Cartesian coordinates of best fit pole of plane or cone axis,

- `e`:

  sum of the squared deviations of the vectors from the best fit plane,
  measured normal to the plane, and

- `K`:

  (only for cones) half apical angle of best fit cone (in radians),
  never more than \\\pi/2\\.

## Details

A plane \\z = -(A x + B y + C)\\ is fitted to the end points of the unit
vectors (\\C = 0\\ for a great circle) by linear least squares. Only the
deviations along \\z\\ are minimized. Thus, the result depends on the
coordinate system, and there is no solution for a horizontal axis.
[`regression_gray()`](https://tobiste.github.io/structr/reference/regression-gray.md)
does not have these limitations.

## References

Ramsay, J. G. (1967). Folding and Fracturing of Rocks. McGraw-Hill. p.
18-21

## Examples

``` r
if (FALSE) { # \dontrun{
# example from Ramsay, 1967, p. 20. Direction angles, a minus sign means a negative cosine
x <- rbind(
  c(-67, -31, -71),
  c(-62, -53, -50),
  c(-62, -75, -34),
  c(-58, 85, -34),
  c(-79, 40, -52),
  c(90, 14, -75),
  c(80, 10, 90)
)
x <- ifelse(x < 0, -1, 1) * cos(x * pi / 180)

# the same axes as in the book, pointing to the other side
regression_cone_ramsay(x) # expect: -c(0.856, -0.157, -0.492), K = 1.56207
regression_plane_ramsay(x) # expect: c(0.852, -0.154, -0.502)
} # }
```
