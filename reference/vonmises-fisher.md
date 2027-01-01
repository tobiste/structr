# von Mises-Fisher Distribution

Density, distribution function, quantile function and random generation
for the spherical normal distribution with mean direction `mu` and
concentration parameter `k` (\\\kappa\\). Sometimes called the *Fisher
distribution*, or the *von Mises-Arnold-Fisher* distribution.

## Usage

``` r
dvmf(x, mu = Vec3(1, 0, 0), k = 5, axial = NULL, log = FALSE)

pvmf(
  q,
  mu = Vec3(1, 0, 0),
  k = 5,
  axial = NULL,
  lower.tail = TRUE,
  log.p = FALSE
)

qvmf(
  p,
  mu = Vec3(1, 0, 0),
  k = 5,
  axial = FALSE,
  lower.tail = TRUE,
  log.p = FALSE
)

rvmf(
  n = 100,
  mu = Vec3(1, 0, 0),
  k = 5,
  method = c("fisher", "geologyGeometry", "rotasym")
)
```

## Source

Adapted from
[`rotasym::r_vMF()`](https://rdrr.io/pkg/rotasym/man/vMF.html), and
`geologyGeometry` by Davis, J.R.

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- mu:

  Mean direction. Object of class `"Vec3"`, `"Line"`, `"Ray"`, or
  `"Plane"` with a single row.

- k:

  numeric. The concentration parameter (\\\kappa \ge 0\\). The
  distribution is uniform for `k = 0`.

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

- method:

  character. Algorithm to generate random vectors from a Fisher
  distribution. Either `"fisher"` (the default) for the Fisher, Lewis
  and Willcox (1981) algorithm, `"geologyGeometry"` to pick the
  `rayFisher()` algorithm from the *geologyGeometry* code compilation,
  or `"rotasym"` to pick the
  [`rotasym::r_vMF()`](https://rdrr.io/pkg/rotasym/man/vMF.html)
  algorithm from the *rotasym* package after Wood (1994).

## Value

`dvmf()` and `pvmf()` give numeric vectors. `qvmf()` gives angles in
radians if `mu` is a `"Vec3"`, and in degrees otherwise. `rvmf()` gives
an object of class `"Vec3"` or `"Plane"` if `mu` has this class, and
`"Ray"` otherwise, because the vectors are directed.

## Details

The density with respect to the surface area of the unit sphere is
\$\$f(x) = \frac{\kappa}{4 \pi \sinh \kappa} \exp(\kappa \mu^T x)\$\$
All densities in this package integrate to 1 over the *whole* sphere,
also for axes. The uniform distribution has the density \\1 / (4 \pi)\\.

There is no natural order of the points on a sphere. The distribution
function `pvmf()` and the quantile function `qvmf()` therefore describe
the angle \\\Theta\\ between a random vector and `mu`: \$\$P(\Theta \le
\theta) = \frac{1 - \exp(-\kappa (1 - \cos \theta))}{1 - \exp(-2
\kappa)}\$\$ Hence `qvmf(0.95, mu, k)` is the radius of the cone around
`mu` that contains 95% of the vectors. This is not the confidence cone
of the mean direction.

For axes, `dvmf()` is the mean of the densities of the two ends, and the
angle is at most 90 degrees.

## References

Fisher, N. I., Lewis, T., & Willcox, M. E. (1981). Tests of discordancy
for samples from Fisher's distribution on the sphere. Appl. Statist. 30,
230–237. [doi:10.2307/2346346](https://doi.org/10.2307/2346346)

Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
directional statistics, 1975-1988. Int. Stat. Rev. 57, 261–294.

Wood, A. T. A. (1994). Simulation of the von Mises Fisher distribution.
Commun. Stat. Simulat., 23(1), 157–164.
[doi:10.1080/03610919408813161](https://doi.org/10.1080/03610919408813161)

## See also

Other spherical distributions:
[`fisher-bingham`](https://tobiste.github.io/structr/reference/fisher-bingham.md),
[`kent`](https://tobiste.github.io/structr/reference/kent.md),
[`rbing`](https://tobiste.github.io/structr/reference/rbing.md),
[`rrot()`](https://tobiste.github.io/structr/reference/rrot.md),
[`uniform-spherical`](https://tobiste.github.io/structr/reference/uniform-spherical.md),
[`watson`](https://tobiste.github.io/structr/reference/watson.md)

## Examples

``` r
set.seed(20250411)
mu <- Ray(120, 50)
x <- rvmf(100, mu = mu, k = 5)
contour(x)
points(x)


dx <- dvmf(x, mu = mu, k = 5)
head(dx)
#> [1] 0.13968102 0.64113965 0.03133549 0.37483722 0.05787566 0.72540357
plot(x, col = assign_col(dx))


# cone around the mean that contains half of the vectors
qvmf(0.5, mu = mu, k = 5)
#> [1] 30.52816
mean(pvmf(x, mu = mu, k = 5) <= 0.5)
#> [1] 0.42
```
