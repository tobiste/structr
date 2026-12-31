# Statistics of a Bingham Distribution

Statistics of a Bingham Distribution

## Usage

``` r
bingham_statistics(x, w = NULL, na.rm = TRUE)
```

## Source

Borradaile, G. (2003). Spherical-Orientation Data. In: Statistics of
Earth Science Data. Springer, Berlin, Heidelberg.
https://doi.org/10.1007/978-3-662-05223-5_10

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- w:

  numeric. Optional weights for each observation.

- na.rm:

  logical. Whether `NA` values should be removed before the computation
  proceeds.

## Value

list

- `"mu"`:

  Maximum concentration vector

- `"axes"`:

  Axes of the Bingham ellipse: the intermediate and the minimum
  concentration vector

- `"k"`:

  two-element vector containing the estimates for the maximum
  (\\k\_\text{max}\\) and minimum concentration (\\k\_\text{min}\\).

- `"a95"`:

  two-element vector containing the semi-angles of the 95% confidence
  ellipse along `axes`, i.e. the maximum and the minimum. In radians
  when `x` is an object of class `"Vec3"`, otherwise in degrees.

- `"beta"`:

  The shape factor of the distribution given by the ratio
  \\\frac{k\_\text{min}}{k\_\text{max}}\\.

## Details

The concentrations and confidence angles follow from the eigenvalues
\\\lambda_1 \ge \lambda_2 \ge \lambda_3\\ of the orientation tensor
(scaled to trace 1): \$\$k\_\text{max} = \frac{1 + \lambda_1}{2
\lambda_3}, \quad k\_\text{min} = \frac{1 + \lambda_1}{2 \lambda_2},
\quad \alpha\_{95} = \frac{140^\circ}{\sqrt{k n}}\$\$ The confidence
angles hold for concentrated data only and are too small for dispersed
data. Use
[`bingham_ellipse()`](https://tobiste.github.io/structr/reference/bingham_ellipse.md)
for the latter.

## See also

[`inertia_tensor.spherical()`](https://tobiste.github.io/structr/reference/inertia.md),
[`bingham_confidence()`](https://tobiste.github.io/structr/reference/bingham_confidence.md)

## Examples

``` r
set.seed(1234)
x <- rfb(100, mu = Line(120, 50), k = 15, A = diag(c(-5, 0, 5)))

stereoplot()
stereo_point(x)


bingham_statistics(x)
#> $mu
#> Line object (n = 1):
#>   azimuth    plunge 
#> 118.97488  48.74017 
#> 
#> $axes
#> Line object (n = 2):
#>        azimuth   plunge
#> [1,]  13.12232 13.47624
#> [2,] 272.29509 38.09204
#> 
#> $k
#> [1] 28.327841  6.347496
#> 
#> $a95
#> [1] 5.556826 2.630397
#> 
#> $beta
#> [1] 0.2240727
#> 
```
