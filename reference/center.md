# Centering Vectors

Rotates the data so that the eigenvectors of their orientation tensor
are parallel to the axes of the coordinate system. This helps to inspect
the distribution of data that plot near the perimeter of the stereonet.

## Usage

``` r
center(x, max_vertical = TRUE)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`.

- max_vertical:

  logical. If `TRUE` (the default), the eigenvector with the largest
  eigenvalue (E1) becomes vertical, E2 east-west, and E3 north-south. If
  `FALSE`, E1 becomes north-south, E2 east-west, and E3 vertical.

## Value

Object of the same class as `x`

## Details

The result is a pure rotation (never a mirror image) of `x`. For planes,
the eigenvectors are those of the poles. For `"Vec3"` and `"Ray"`
objects, E1 points to the side of the resultant vector, and thus down if
`max_vertical = TRUE`. The sign of E2 is arbitrary.

## See also

[`ot_eigen()`](https://tobiste.github.io/structr/reference/ot_eigen.md)

## Examples

``` r
set.seed(1)
mu <- Line(120, 10)
x <- rkent(100, mu = mu, k = 20, b = 5)
x_centered <- center(x)

# plot results
plot(x, col = "grey", grid.params = list(center = Line(0, 90)))
points(x_centered, col = "#B63679", pch = 16)
legend("topright", legend = c("original", "centered"), col = c("grey", "#B63679"), pch = 16)
```
