# Spherical Fisher-Bingham Distribution

Density and random generation for the spherical Fisher-Bingham
distribution.

## Usage

``` r
dfb(
  x,
  mu = Vec3(1, 0, 0),
  k = 5,
  A,
  frame = c("mean", "data"),
  axial = NULL,
  log = FALSE
)

rfb(n = 100, mu = Vec3(1, 0, 0), k = 5, A, frame = c("mean", "data"))
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- mu:

  Direction of the Fisher part. Object of class `"Vec3"`, `"Line"`,
  `"Ray"`, or `"Plane"` with a single row. It is the mode of the
  distribution only if it is an eigenvector of `A` and `k` is large
  enough.

- k:

  numeric. Concentration parameter of the Fisher part (\\\kappa \ge
  0\\).

- A:

  symmetric 3x3 matrix of the Bingham part.

- frame:

  character. Coordinate system of `A`. Either `"mean"` (the default) for
  a system in which `mu` is the *second* axis, or `"data"` for the
  coordinates of `x` (north, east, down).

- axial:

  logical. Whether the data are axes, i.e. a vector and its opposite are
  the same observation. By default (`NULL`), `TRUE` if `x` or `q` is a
  `"Line"` or a `"Plane"`, and `FALSE` otherwise.

- log:

  logical. If `TRUE`, the logarithm of the density is given.

- n:

  integer. Number of random samples to be generated.

## Value

`dfb()` gives a numeric vector. `rfb()` gives an object of class
`"Vec3"` or `"Plane"` if `mu` has this class, and `"Ray"` otherwise,
because the vectors are directed.

## Details

The density with respect to the surface area of the unit sphere is
\$\$f(x) = C^{-1} \exp(\kappa \mu^T x - x^T A x)\$\$ with the minus sign
as in [rbing](https://tobiste.github.io/structr/reference/rbing.md) and
[`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham-mle.md).
Jupp and Mardia (1989, eq. 2.2) use \\+x^T A x\\, i.e. their matrix is
\\-A\\. Large *negative* eigenvalues of `A` attract the vectors.

For `frame = "mean"`, `A` is turned by the smallest rotation that moves
the second axis (east) to `mu`. A diagonal `A = diag(c(a1, a2, a3))`
then has `mu` as its second eigenvector, which gives an elliptical
distribution around `mu`, elongated along the axis with the smaller one
of `a1` and `a3`.

The normalizing constant \\C\\ is computed by numerical inversion of its
Laplace transform (Kume and Wood, 2005).

There is no distribution or quantile function, because `mu` is in
general neither the mean nor the mode, and the distribution is not
symmetric around it. See
[`pkent()`](https://tobiste.github.io/structr/reference/kent.md) for the
elliptical case.

## References

Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
directional statistics, 1975-1988. Int. Stat. Rev. 57, 261–294.

Kent, J. T., Ganeiber, A. M., & Mardia, K. V. (2018). A new unified
approach for the simulation of a wide class of directional
distributions. J. Comput. Graph. Stat. 27, 291–301.

Kume, A., & Wood, A. T. A. (2005). Saddlepoint approximations for the
Bingham and Fisher-Bingham normalising constants. Biometrika 92,
465–476.

## See also

Other spherical distributions:
[`kent`](https://tobiste.github.io/structr/reference/kent.md),
[`rbing`](https://tobiste.github.io/structr/reference/rbing.md),
[`rrot()`](https://tobiste.github.io/structr/reference/rrot.md),
[`uniform-spherical`](https://tobiste.github.io/structr/reference/uniform-spherical.md),
[`vonmises-fisher`](https://tobiste.github.io/structr/reference/vonmises-fisher.md),
[`watson`](https://tobiste.github.io/structr/reference/watson.md)

## Examples

``` r
set.seed(20250411)
A <- diag(c(-1, 0, 1))
x <- rfb(100, mu = Ray(120, 50), k = 5, A = A)

contour(x)
points(x)


head(dfb(x, mu = Ray(120, 50), k = 5, A = A))
#> [1] 0.49400293 0.24740799 0.33758515 0.22963758 0.18113041 0.04593423
```
