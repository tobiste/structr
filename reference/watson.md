# Watson Distribution

Density, distribution function, quantile function and random generation
for the Watson distribution of axes.

## Usage

``` r
dwatson(x, mu = Vec3(1, 0, 0), k = 5, log = FALSE)

pwatson(q, mu = Vec3(1, 0, 0), k = 5, lower.tail = TRUE, log.p = FALSE)

qwatson(p, mu = Vec3(1, 0, 0), k = 5, lower.tail = TRUE, log.p = FALSE)

rwatson(n = 100, mu = Vec3(1, 0, 0), k = 5)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- mu:

  Mean axis if `k > 0`, or the pole to the girdle if `k < 0`. Object of
  class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"` with a single row.

- k:

  numeric. The concentration parameter (\\\kappa\\). The axes cluster
  around `mu` for `k > 0`, and around the great circle perpendicular to
  `mu` for `k < 0`.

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

`dwatson()` and `pwatson()` give numeric vectors. `qwatson()` gives
angles in radians if `mu` is a `"Vec3"`, and in degrees otherwise.
`rwatson()` gives an object of class `"Vec3"` or `"Plane"` if `mu` has
this class, and `"Line"` otherwise, because the vectors are axes.

## Details

The density with respect to the surface area of the unit sphere is (Jupp
and Mardia, 1989, eq. 2.9) \$\$f(x) = C^{-1} \exp(\kappa (\mu^T
x)^2)\$\$ It is the Bingham distribution with \\A = -\kappa \mu \mu^T\\,
which `rwatson()` uses to generate random axes, see
[rbing](https://tobiste.github.io/structr/reference/rbing.md).

`pwatson()` and `qwatson()` describe the angle (at most 90 degrees)
between a random axis and `mu`, as in
[`pvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md).
They are computed by numerical integration.

## References

Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
directional statistics, 1975-1988. Int. Stat. Rev. 57, 261–294.

## See also

[`watson_MLE()`](https://tobiste.github.io/structr/reference/watson_MLE.md)
to estimate the parameters

Other spherical distributions:
[`fisher-bingham`](https://tobiste.github.io/structr/reference/fisher-bingham.md),
[`kent`](https://tobiste.github.io/structr/reference/kent.md),
[`rbing`](https://tobiste.github.io/structr/reference/rbing.md),
[`rrot()`](https://tobiste.github.io/structr/reference/rrot.md),
[`uniform-spherical`](https://tobiste.github.io/structr/reference/uniform-spherical.md),
[`vonmises-fisher`](https://tobiste.github.io/structr/reference/vonmises-fisher.md)

## Examples

``` r
set.seed(20250411)
mu <- Line(120, 50)
r <- rwatson(100, mu = mu, k = 10)

contour(r)
points(r)


head(dwatson(r, mu = mu, k = 10))
#> [1] 0.6626859 0.8405502 0.2515131 0.2861391 0.7101219 0.3166095

# radius of the cone that contains 95% of the axes
qwatson(0.95, mu = mu, k = 10)
#> [1] 34.63303
```
