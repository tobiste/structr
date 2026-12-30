# Uniformly Distributed Vectors on the Sphere

Create uniformly distributed vectors on the sphere

## Usage

``` r
runif.spherical(
  n = 100,
  class = c("Vec3", "Ray", "Line", "Plane"),
  method = c("fisher", "geologyGeometry", "rotasym")
)
```

## Source

Adapted from
[`rotasym::r_unif_sphere()`](https://rdrr.io/pkg/rotasym/man/unif.html)
and `rayUniform()` from `geologyGeometry` by Davis, J.R.

## Arguments

- n:

  integer. number of random samples to be generated

- class:

  character. Coordinate class of the output vectors.

- method:

  character. The algorithm for generating uniformly distributed vectors.
  Either `"fisher"` (the default) for the algorithm from Fisher, Lewis
  and Embleton (1987), `"geologyGeometry"` for generating random points
  in Cartesian coordinates (as in the `geologyGeometry` code
  compilation), or the algorithm
  [`rotasym::r_unif_sphere()`](https://rdrr.io/pkg/rotasym/man/unif.html)
  from the rotasym package.

## Value

object of class specified by `"class"` argument

## References

Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). Statistical
analysis of spherical data.

## See also

Other random:
[`rbing`](https://tobiste.github.io/structr/reference/rbing.md),
[`rfb()`](https://tobiste.github.io/structr/reference/rfb.md),
[`rkent()`](https://tobiste.github.io/structr/reference/rkent.md),
[`rrot()`](https://tobiste.github.io/structr/reference/rrot.md),
[`rwatson()`](https://tobiste.github.io/structr/reference/rwatson.md),
[`vonmises-fisher`](https://tobiste.github.io/structr/reference/vonmises-fisher.md)

## Examples

``` r
set.seed(20250411)
x1 <- runif.spherical(n = 100, "Ray", method = "fisher")
contour(x1)


x2 <- runif.spherical(n = 100, "Ray", method = "rotasym")
contour(x2)


x3 <- runif.spherical(n = 100, "Ray", method = "geologyGeometry")
contour(x3)
```
