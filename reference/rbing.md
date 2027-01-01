# Bingham Distribution

Density, distribution function, quantile function and random generation
for the Bingham distribution of axes with any given symmetric matrix A.

## Usage

``` r
dbingham(x, A, log = FALSE)

pbingham(
  q,
  A,
  .class = c("Vec3", "Line", "Ray", "Plane"),
  lower.tail = TRUE,
  log.p = FALSE
)

qbingham(
  p,
  A,
  .class = c("Vec3", "Line", "Ray", "Plane"),
  lower.tail = TRUE,
  log.p = FALSE
)

rbingham(n = 100, A, .class = c("Vec3", "Line", "Ray", "Plane"))

rbingham_eig(n = 100, eigenvalues, .class = c("Vec3", "Line", "Ray", "Plane"))
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- A:

  symmetric 3x3 matrix, or a vector of its diagonal elements, as
  `eigenvalues`.

- log, log.p:

  logical. If `TRUE`, densities or probabilities are given as
  logarithms.

- q:

  angles from the mode (numeric, in radians if `.class` is `"Vec3"`,
  otherwise in degrees), or an object of class `"Vec3"`, `"Line"`,
  `"Ray"`, or `"Plane"`, whose angles from the mode are used.

- .class:

  character. Class of the random vectors, or the class that defines the
  unit of the angles (radians for `"Vec3"`, degrees otherwise).

- lower.tail:

  logical. If `TRUE` (the default), probabilities are \\P(\Theta \le
  q)\\, otherwise \\P(\Theta \> q)\\.

- p:

  numeric. Vector of probabilities.

- n:

  integer. Number of random samples to be generated.

- eigenvalues:

  numeric, three-element vector. Eigenvalues of the diagonal symmetric
  matrix of the Bingham distribution, in the order of the coordinate
  axes (north, east, down). A missing third value is 0.

## Value

`dbingham()` and `pbingham()` give numeric vectors, `qbingham()` gives
angles. `rbingham()` and `rbingham_eig()` give a spherical object of
class `.class` and length `n`.

## Details

The density with respect to the surface area of the unit sphere is
\$\$f(x) = C^{-1} \exp(-x^T A x)\$\$ with the same sign of `A` as in
[`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md).
Jupp and Mardia (1989, eq. 2.8) use \\+x^T A x\\, i.e. their matrix is
\\-A\\. The axes cluster around the eigenvector with the *smallest*
eigenvalue, which is the mode, and avoid the eigenvector with the
largest eigenvalue. Adding the same number to all eigenvalues changes
nothing.

`pbingham()` and `qbingham()` describe the angle (at most 90 degrees)
between a random axis and the mode, in any direction from the mode. They
are computed by numerical integration. If the two smallest eigenvalues
are equal, the density is the same along a great circle, and the angle
is measured from an arbitrary axis on it.

## References

Fallaize C. J. and Kypraios T. (2016). Exact Bayesian inference for the
Bingham distribution. Statistics and Computing, 26(1), 349–360.
<https://arxiv.org/abs/1401.2894>

Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
directional statistics, 1975-1988. Int. Stat. Rev. 57, 261–294.

## See also

[`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md)
to estimate the parameters

Other spherical distributions:
[`fisher-bingham`](https://tobiste.github.io/structr/reference/fisher-bingham.md),
[`kent`](https://tobiste.github.io/structr/reference/kent.md),
[`rrot()`](https://tobiste.github.io/structr/reference/rrot.md),
[`uniform-spherical`](https://tobiste.github.io/structr/reference/uniform-spherical.md),
[`vonmises-fisher`](https://tobiste.github.io/structr/reference/vonmises-fisher.md),
[`watson`](https://tobiste.github.io/structr/reference/watson.md)

## Examples

``` r
set.seed(20250411)
a <- cov(iris[, 1:3])
r <- rbingham(100, a, "Line")
contour(r)
points(r)

head(dbingham(r, a))
#> [1] 0.15601153 0.11399593 0.10477465 0.08679144 0.16573552 0.13023253

re <- rbingham_eig(100, c(100, 1, 0), "Line")
contour(re)
points(re)


# half of the axes are closer to the mode than this angle (in degrees)
qbingham(0.5, c(100, 1, 0), "Line")
#> [1] 32.15925
```
