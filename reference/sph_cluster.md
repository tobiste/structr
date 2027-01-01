# Cluster Spherical Data

Finds `k` groups of clusters using the angular distance matrix

## Usage

``` r
sph_cluster(
  x,
  k = NULL,
  method = c("hclust", "kmeans", "diana", "agnes", "pam", "clara", "fanny", "modes"),
  ...
)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`, where the rows are the observations and the columns are the
  coordinates.

- k:

  integer. Number of desired clusters. Optional for `method = "modes"`,
  which otherwise finds the number itself.

- method:

  character. Clustering method to be applied. Currently implemented are

  `"hclust"`

  :   Hierarchical Clustering using
      [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html), the
      default)

  `"kmeans"`

  :   K-Means Clustering using
      [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html))

  `"pam"`

  :   Partitioning Around Medoids using
      [`cluster::pam()`](https://rdrr.io/pkg/cluster/man/pam.html)

  `"agnes"`

  :   Agglomerative hierarchical clustering using
      [`cluster::agnes()`](https://rdrr.io/pkg/cluster/man/agnes.html)

  `"diana"`

  :   Divisive hierarchical clustering using
      [`cluster::diana()`](https://rdrr.io/pkg/cluster/man/diana.html)

  `"clara"`

  :   Clustering Large Applications using
      [`cluster::clara()`](https://rdrr.io/pkg/cluster/man/clara.html)

  `"fanny"`

  :   Fuzzy Analysis Clustering using
      [`cluster::fanny()`](https://rdrr.io/pkg/cluster/man/fanny.html)

  `"modes"`

  :   Modes of the density after Schaeben (1984) using
      [`sph_cluster_modes()`](https://tobiste.github.io/structr/reference/sph_cluster_modes.md).
      If `k` is given, the bandwidth is in the middle of the widest
      range that gives `k` modes.

- ...:

  optional arguments passed to cluster algorithm.

## Value

output of applied cluster function. The element `cluster` gives the
cluster of each observation.

## Details

`"kmeans"` and `"clara"` need coordinates instead of distances. They use
the unit vectors \\\mathbf{x}\\ for rays and vectors, and the products
\\\mathbf{x} \mathbf{x}^\mathsf{T}\\ for lines and planes (which are the
same for \\\mathbf{x}\\ and \\-\mathbf{x}\\). For pairs and faults, the
coordinates are the distances to all other observations.

## See also

[`sph_dist()`](https://tobiste.github.io/structr/reference/sph-dist.md),
[`sph_cluster_modes()`](https://tobiste.github.io/structr/reference/sph_cluster_modes.md)

## Examples

``` r
set.seed(20250411)
x1 <- rvmf(100, mu = Line(90, 0), k = 20)
x2 <- rvmf(100, mu = Line(0, 0), k = 20)
x3 <- rvmf(100, mu = Line(0, 90), k = 20)
x123 <- rbind(x1, x2, x3)
cl <- sph_cluster(x123, k = 3)
plot(x123, col = cl$cluster)


# find the number of clusters
sph_cluster(x123, method = "modes")$size
#> [1]  99 101 100

sph_cluster(simongomez, k = 3)
#> 
#> Call:
#> FUN(d = x)
#> 
#> Cluster method   : complete 
#> Number of objects: 80 
#> 
```
