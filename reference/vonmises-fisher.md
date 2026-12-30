# von Mises-Fisher Distribution

Density and random generation for the spherical normal distribution with
mean and concentration parameter (\\\kappa\\). Sometimes called the
*Fisher distribution*, or the *von Mises-Arnold-Fisher* distribution.

## Usage

``` r
rvmf(
  n = 100,
  mu = Vec3(1, 0, 0),
  k = 1,
  method = c("fisher", "geologyGeometry", "rotasym")
)

dvmf(x, mu, k = 5)
```

## Source

Adapted from
[`rotasym::r_vMF()`](https://rdrr.io/pkg/rotasym/man/vMF.html) and
[`rotasym::d_vMF()`](https://rdrr.io/pkg/rotasym/man/vMF.html), and
`geologyGeometry` by Davis, J.R.

## Arguments

- n:

  integer. number of random samples to be generated

- mu:

  Mean vector. object of class `"Vec3"`, `"Line"`, `"Ray"`, or
  `"Plane"`, where the rows are the observations and the columns are the
  coordinates.

- k:

  numeric. The concentration parameter (\\\kappa\\) of the von
  Mises-Fisher distribution

- method:

  character. Algorithm to generate random vectors from a Fisher
  distribution. Either `"fisher"` (the default) for the Fisher, Lewis
  and Wilcox (1981) algorithm, `"geologyGeometry"` to pick the
  `rayFisher()` algorithm from the *geologyGeometry* code compilation,
  or `"rotasym"` to pick the
  [`rotasym::r_vMF()`](https://rdrr.io/pkg/rotasym/man/vMF.html)
  algorithm from the *rotasym* package after Wood (1994).

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

## References

Fisher, N. I., Lewis, T., & Wilcox, M. E. (1981). Tests of discordancy
for samples from Fisher's distribution on the sphere. Appl. Statist. 30,
230–237. [doi:10.2307/2346346](https://doi.org/10.2307/2346346)

Wood, A. T. A. (1994) Simulation of the von Mises Fisher distribution.
Commun. Stat. Simulat., 23(1):157–164.
[doi:10.1080/03610919408813161](https://doi.org/10.1080/03610919408813161)

## See also

Other random:
[`rbing`](https://tobiste.github.io/structr/reference/rbing.md),
[`rfb()`](https://tobiste.github.io/structr/reference/rfb.md),
[`rkent()`](https://tobiste.github.io/structr/reference/rkent.md),
[`rrot()`](https://tobiste.github.io/structr/reference/rrot.md),
[`runif.spherical()`](https://tobiste.github.io/structr/reference/runif.spherical.md),
[`rwatson()`](https://tobiste.github.io/structr/reference/rwatson.md)

## Examples

``` r
set.seed(20250411)
x <- rvmf(100, mu = Ray(120, 50), k = 5)
contour(x)
points(x)


dx <- dvmf(x, mu = Ray(120, 50))
head(dx)
#> [1] 0.13968102 0.64113965 0.03133549 0.37483722 0.05787566 0.72540357

plot(x, col = assign_col(dx))
```
