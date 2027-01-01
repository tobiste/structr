# Kent Distribution

Density, distribution function, quantile function and random generation
for the spherical Kent distribution, the analogue of a bivariate normal
distribution with elliptical contours.

## Usage

``` r
dkent(x, mu = Vec3(1, 0, 0), k = 5, b, major = NULL, axial = NULL, log = FALSE)

pkent(
  q,
  mu = Vec3(1, 0, 0),
  k = 5,
  b,
  axial = NULL,
  lower.tail = TRUE,
  log.p = FALSE
)

qkent(
  p,
  mu = Vec3(1, 0, 0),
  k = 5,
  b,
  axial = FALSE,
  lower.tail = TRUE,
  log.p = FALSE
)

rkent(n = 100, mu = Vec3(1, 0, 0), k = 5, b, major = NULL)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- mu:

  Mean direction. Object of class `"Vec3"`, `"Line"`, `"Ray"`, or
  `"Plane"` with a single row.

- k:

  numeric. The concentration parameter (\\\kappa \ge 0\\).

- b:

  numeric. \\\beta \ge 0\\ (ellipticity). The distribution has a single
  mode at `mu` if \\2 \beta \< \kappa\\, otherwise there is a warning.
  `b = 0` gives the von Mises-Fisher distribution.

- major:

  Direction of the major axis of the elliptical contours. Object of
  class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"` with a single row.
  Only the component perpendicular to `mu` is used. By default (`NULL`),
  the major axis is horizontal (north if `mu` is vertical).

- axial:

  logical. Whether the data are axes, i.e. a vector and its opposite are
  the same observation. By default (`NULL`), `TRUE` if `x` or `q` is a
  `"Line"` or a `"Plane"`, and `FALSE` otherwise.

- log, log.p:

  logical. If `TRUE`, densities or probabilities are given as
  logarithms.

- q:

  angles from `mu` (numeric, in radians if `mu` is a `"Vec3"`, otherwise
  in degrees), or an object of class `"Vec3"`, `"Line"`, `"Ray"`, or
  `"Plane"`, whose angles from `mu` are used.

- lower.tail:

  logical. If `TRUE` (the default), probabilities are \\P(\Theta \le
  q)\\, otherwise \\P(\Theta \> q)\\.

- p:

  numeric. Vector of probabilities.

- n:

  integer. Number of random samples to be generated.

## Value

`dkent()` and `pkent()` give numeric vectors. `qkent()` gives angles in
radians if `mu` is a `"Vec3"`, and in degrees otherwise. `rkent()` gives
an object of class `"Vec3"` or `"Plane"` if `mu` has this class, and
`"Ray"` otherwise, because the vectors are directed.

## Details

The density with respect to the surface area of the unit sphere is
(Kent, 1982, eq. 1.1) \$\$f(x) = C^{-1} \exp(\kappa \gamma_1^T x + \beta
((\gamma_2^T x)^2 - (\gamma_3^T x)^2))\$\$ where \\\gamma_1\\ is `mu`,
and \\\gamma_2\\ and \\\gamma_3\\ are the major and the minor axis.

As for
[`pvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md),
`pkent()` and `qkent()` describe the angle between a random vector and
`mu`, in any direction from `mu`. They do not depend on the major axis,
and the cone with the radius `qkent(0.95, ...)` is not an elliptical
contour of the density. Both are computed by numerical integration.

## References

Kent, J. T. (1982). The Fisher-Bingham distribution on the sphere. J. R.
Stat. Soc. B 44, 71–80.

## See also

[`kent_MLE()`](https://tobiste.github.io/structr/reference/dist.mle.md)
to estimate the parameters,
[fisher-bingham](https://tobiste.github.io/structr/reference/fisher-bingham.md)
for the random generation.

Other spherical distributions:
[`fisher-bingham`](https://tobiste.github.io/structr/reference/fisher-bingham.md),
[`rbing`](https://tobiste.github.io/structr/reference/rbing.md),
[`rrot()`](https://tobiste.github.io/structr/reference/rrot.md),
[`uniform-spherical`](https://tobiste.github.io/structr/reference/uniform-spherical.md),
[`vonmises-fisher`](https://tobiste.github.io/structr/reference/vonmises-fisher.md),
[`watson`](https://tobiste.github.io/structr/reference/watson.md)

## Examples

``` r
set.seed(20250411)
mu <- Ray(120, 50)
r <- rkent(100, mu = mu, k = 20, b = 8)

contour(r)
points(r)


head(dkent(r, mu = mu, k = 20, b = 8))
#> [1] 1.3013295 0.8064123 1.1588100 2.1055134 0.8338770 0.6795439

# radius of the cone that contains 95% of the vectors
qkent(0.95, mu = mu, k = 20, b = 8)
#> [1] 43.56674
```
