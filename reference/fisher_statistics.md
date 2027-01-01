# Fisher's Statistics

Estimates concentration parameter, angular standard deviation, and
confidence limit.

## Usage

``` r
fisher_statistics(x, w = NULL, conf.level = 0.95, na.rm = TRUE)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- w:

  numeric. Optional weights, one for each observation. Only their ratios
  matter, i.e. `w` and `10 * w` give the same result.

- conf.level:

  numeric. Level of confidence.

- na.rm:

  logical. Whether observations with `NA` values (also in `w`) should be
  removed before the computation proceeds.

## Value

list, with

- `"mu"`:

  Mean vector

- `"k"`:

  estimated concentration parameter \\\kappa\\ for the von Mises-Fisher
  distribution. `Inf` if all vectors are identical.

- `"csd"`:

  estimated angular standard deviation enclosing 63% of the orientation
  data (\\81^\circ / \sqrt{k}\\).

- `"csd_2s"`:

  estimated angle enclosing 95% of the orientation data (\\140^\circ /
  \sqrt{k}\\).

- `"alpha"`:

  Confidence limit for given `conf.level`. If the data are too
  dispersed, the cone covers everything: 90° for lines and planes, and
  180° for rays and vectors.

All angles are in radians if `x` is a `"Vec3"` object, and in degrees
otherwise.

## Details

With the resultant length \\R\\ of \\n\\ unit vectors: \$\$k = \frac{n -
1}{n - R}, \quad \cos \alpha = 1 - \frac{n - R}{R} \left( \left(
\frac{1}{1 - \text{conf.level}} \right)^{\frac{1}{n - 1}} - 1
\right)\$\$ Lines and planes, and weights are treated as explained in
[`sph_mean()`](https://tobiste.github.io/structr/reference/stats.md).

## Examples

``` r
set.seed(20250411)
x <- rvmf(100, mu = Line(120, 50), k = 5)
fisher_statistics(x)
#> $mu
#> Ray object (n = 1):
#>   azimuth    plunge 
#> 114.05152  44.53034 
#> 
#> $k
#> [1] 4.151405
#> 
#> $csd
#> [1] 39.75461
#> 
#> $csd_2s
#> [1] 68.71167
#> 
#> $alpha
#> [1] 7.95411
#> 
```
