# Uniform Distribution on the Sphere

Density, distribution function, quantile function and random generation
for uniformly distributed vectors on the sphere.

## Usage

``` r
dunif.spherical(x, log = FALSE)

punif.spherical(
  q,
  mu = Vec3(1, 0, 0),
  axial = NULL,
  lower.tail = TRUE,
  log.p = FALSE
)

qunif.spherical(
  p,
  mu = Vec3(1, 0, 0),
  axial = FALSE,
  lower.tail = TRUE,
  log.p = FALSE
)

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

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- log, log.p:

  logical. If `TRUE`, densities or probabilities are given as
  logarithms.

- q:

  angles from `mu` (numeric, in radians if `mu` is a `"Vec3"`, otherwise
  in degrees), or an object of class `"Vec3"`, `"Line"`, `"Ray"`, or
  `"Plane"`, whose angles from `mu` are used.

- mu:

  Reference direction from which the angles are measured. Object of
  class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"` with a single row.

- axial:

  logical. Whether the data are axes, i.e. a vector and its opposite are
  the same observation. By default (`NULL`), `TRUE` if `x` or `q` is a
  `"Line"` or a `"Plane"`, and `FALSE` otherwise.

- lower.tail:

  logical. If `TRUE` (the default), probabilities are \\P(\Theta \le
  q)\\, otherwise \\P(\Theta \> q)\\.

- p:

  numeric. Vector of probabilities.

- n:

  integer. Number of random samples to be generated.

- class:

  character. Coordinate class of the output vectors.

- method:

  character. The algorithm for generating uniformly distributed vectors.
  Either `"fisher"` (the default) for normalized vectors of three normal
  random numbers (Fisher, Lewis and Embleton, 1987), `"geologyGeometry"`
  for generating random points in Cartesian coordinates (as in the
  `geologyGeometry` code compilation), or `"rotasym"` for
  [`rotasym::r_unif_sphere()`](https://rdrr.io/pkg/rotasym/man/unif.html).

## Value

`runif.spherical()` gives an object of the class specified by the
`class` argument. The other functions give numeric vectors, see
[vonmises-fisher](https://tobiste.github.io/structr/reference/vonmises-fisher.md).

## Details

The density is \\1 / (4 \pi)\\ everywhere. The angle between a random
vector and any fixed direction has the distribution function \\(1 - \cos
\theta) / 2\\, and \\1 - \cos \theta\\ for axes.

## References

Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). Statistical
analysis of spherical data.

## See also

Other spherical distributions:
[`fisher-bingham`](https://tobiste.github.io/structr/reference/fisher-bingham.md),
[`kent`](https://tobiste.github.io/structr/reference/kent.md),
[`rbing`](https://tobiste.github.io/structr/reference/rbing.md),
[`rrot()`](https://tobiste.github.io/structr/reference/rrot.md),
[`vonmises-fisher`](https://tobiste.github.io/structr/reference/vonmises-fisher.md),
[`watson`](https://tobiste.github.io/structr/reference/watson.md)

## Examples

``` r
set.seed(20250411)
x1 <- runif.spherical(n = 100, "Ray", method = "fisher")
contour(x1)


x2 <- runif.spherical(n = 100, "Ray", method = "rotasym")
contour(x2)


x3 <- runif.spherical(n = 100, "Ray", method = "geologyGeometry")
contour(x3)


# half of all random lines are more than 60 degrees away from any given line
qunif.spherical(0.5, mu = Line(120, 50), axial = TRUE)
#> [1] 60
```
