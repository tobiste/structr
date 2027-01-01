# Cluster Spherical Data by the Modes of their Density

Mode clustering after Schaeben (1984): the density of the data is
estimated with a von Mises-Fisher kernel, and each observation climbs
along the steepest ascent to a mode (local maximum) of the density.
Observations that reach the same mode are a cluster. The number of
clusters is a result, and not an argument.

## Usage

``` r
sph_cluster_modes(x, hw = NULL, threshold = 0, group = NULL)

count_modes(x, hw = NULL, group = NULL)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`, where the rows are the observations and the columns are the
  coordinates.

- hw:

  numeric. Kernel bandwidth in degrees, a single number for
  `sph_cluster_modes()`, and the bandwidths to be compared for
  `count_modes()`. Smaller values give more clusters. For pairs and
  faults, this is a rotation angle. If `NULL` (the default), 1.5 times
  the bandwidth with the best cross-validated likelihood (never more
  than one radian). `count_modes()` then uses 0.5 to 4 times the
  cross-validated bandwidth.

- threshold:

  numeric between 0 and 1. Density below which observations are not
  classified, as a fraction of the highest density. Clusters that are
  connected above this density are joined. `0` (the default) classifies
  all observations and joins nothing.

- group:

  Symmetry group of the pairs or faults, see
  [`symmetry_group()`](https://tobiste.github.io/structr/reference/symmetry_group.md).
  The default is the same as in
  [`sph_dist()`](https://tobiste.github.io/structr/reference/sph-dist.md).

## Value

`sph_cluster_modes()` returns a list with

- `cluster`:

  integer. The cluster of each observation, `NA` if not classified.
  Cluster 1 has the highest density.

- `size`:

  number of observations in each cluster

- `centers`:

  the (highest) mode of each cluster, same class as `x`

- `centers_density`:

  density of these modes, in multiples of the uniform density

- `density`:

  density at each observation, in multiples of the uniform density

- `hw`:

  the bandwidth in degrees

- `threshold`:

  the threshold, as a fraction of the highest density

`count_modes()` returns a data.frame with the bandwidth `hw` and the
number of `modes` (before any are joined).

## Details

The bandwidth \\h\\ (in radians) is the concentration \\\rho = 1/h^2\\
in Schaeben (1984), e.g. \\\rho = 10\\ is a bandwidth of 18°. The result
depends strongly on it. Schaeben (1984, p. 144) recommends trying
several values: a number of clusters that stays the same over a wide
range is a natural classification. `count_modes()` gives the number for
each bandwidth. The cross-validated bandwidth itself is best for the
density, but it gives too many modes. The factor 1.5 comes from
simulations and is not from the paper.

`threshold` is \\d^\*\\ in Schaeben (1984, p. 145-146), who used 0.5 and
0.66. Use it

- for girdles: they usually have several modes, which are joined if the
  density along the girdle stays above the threshold.

- for scattered observations between the clusters, which become `NA`.

As it is relative to the highest density, a high threshold removes weak
clusters next to a strong one.

Lines and planes are axes, rays and vectors are directed. Pairs and
faults are clustered as rotations, i.e. unit quaternions, including
their symmetry.

Instead of the line search of Schaeben (1984, p. 149), each step goes to
the normalized gradient of the density. This is a rotation about the
same axis, and the density never decreases, because the kernel is a
convex function of the coordinates.

## References

Schaeben, H. (1984). A new cluster algorithm for orientation data.
Mathematical Geology, 16(2), 139-153.

## See also

[`sph_cluster()`](https://tobiste.github.io/structr/reference/sph_cluster.md)
for methods with a given number of clusters,
[`density()`](https://tobiste.github.io/structr/reference/density.md)
for the density

## Examples

``` r
set.seed(20250411)
x1 <- rvmf(100, mu = Line(90, 0), k = 20)
x2 <- rvmf(100, mu = Line(0, 0), k = 20)
x3 <- rvmf(100, mu = Line(0, 90), k = 20)
x123 <- Line(rbind(x1, x2, x3)) # rvmf() gives rays

cl <- sph_cluster_modes(x123)
cl$centers
#> Line object (n = 3):
#>       azimuth    plunge
#> [1,] 357.6735  1.463561
#> [2,] 267.4015  4.052135
#> [3,] 325.7339 89.077129
plot(x123, col = assign_col_d(cl$cluster))


# Which number of clusters is stable?
m <- count_modes(x123)
plot(modes ~ hw, m, type = "b", log = "xy")


# Without the scattered observations
sph_cluster_modes(x123, threshold = 0.2)$size
#> [1] 92 92 96

sph_cluster_modes(simongomez)$centers
#> Fault object (n = 6):
#>      dip_direction      dip   azimuth    plunge sense
#> [1,]      302.8465 86.54022  32.46923  6.215837    -1
#> [2,]      258.7296 82.79179 169.44979  5.675754     1
#> [3,]      249.3012 82.20123 338.51698  5.706527     1
#> [4,]      101.7185 77.68214  73.66291 76.102002     1
#> [5,]      289.3207 48.22494 271.32417 46.793567     1
#> [6,]      187.0007 79.99918 170.19950 79.562842     1
```
