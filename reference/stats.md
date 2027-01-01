# Statistical Estimators of the Distribution of a Set of Vectors

Statistical Estimators of the Distribution of a Set of Vectors

## Usage

``` r
sph_mean(x, w = NULL, na.rm = TRUE)

sph_sd(x, w = NULL, na.rm = TRUE)

sph_var(x, w = NULL, na.rm = TRUE)

sph_confidence_angle(x, w = NULL, alpha = 0.05, na.rm = TRUE)

rdegree(x, w = NULL, na.rm = TRUE)

sd_error(x, w = NULL, na.rm = TRUE)

delta(x, w = NULL, na.rm = TRUE)

estimate_k(x, w = NULL, na.rm = TRUE, p = 3L)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- w:

  numeric. Optional weights, one for each observation. Only their ratios
  matter, i.e. `w` and `10 * w` give the same result.

- na.rm:

  logical. Whether observations with `NA` values (also in `w`) should be
  removed before the computation proceeds.

- alpha:

  numeric. Significance level for the confidence angle (default is 0.05
  for a 95% confidence angle).

- p:

  integer. Number of parameters in the data space (2 for circle, 3 for a
  sphere)

## Details

These statistical estimators are based on the mean resultant vector of a
set of \\n\\ unit vectors \\x_1, \ldots, x_n\\ \$\$\bar{\mathbf{x}} =
\frac{1}{n} \sum\_{i=1}^{n} \mathbf{x}\_i\$\$ and its length, the mean
resultant length \$\$\bar{R} = \|\|\bar{\mathbf{x}}\|\| =
\sqrt{\bar{x}^2 + \bar{y}^2 + \bar{z}^2}\$\$

`"Vec3"` objects are normalized to unit length. To weight them by their
length, use `w = vector_length(x)`.

**Lines and planes** are axes, i.e. \\\mathbf{x}\\ and \\-\mathbf{x}\\
are the same observation. The signs are chosen so that the resultant is
as long as possible. Hence, almost horizontal lines that plunge in
opposite directions do not cancel out. For axes, \\\bar{R}\\ is never
less than 0.5, and the estimators are only meaningful if the data are
concentrated about one axis. Otherwise, use
[`projected_mean()`](https://tobiste.github.io/structr/reference/projected_mean.md),
[`bingham_statistics()`](https://tobiste.github.io/structr/reference/bingham_statistics.md)
or
[`bingham_ellipse()`](https://tobiste.github.io/structr/reference/bingham_ellipse.md).
To treat lines as directed, convert them using
[`Ray()`](https://tobiste.github.io/structr/reference/classes.md) or
[`Vec3()`](https://tobiste.github.io/structr/reference/classes.md).

**Weights:** the mean resultant is \\\sum w_i \mathbf{x}\_i / \sum
w_i\\, and \\n\\ is the effective sample size \\(\sum w_i)^2 / \sum
w_i^2\\, which is the number of observations if all weights are equal.

`sph_mean` returns the spherical mean of a set of vectors (object of
class of `x`), that is the maximum likelihood estimate of the mean
direction of a von Mises-Fisher distribution: \$\$\mu =
\frac{\bar{\mathbf{x}}}{\bar{R}}\$\$

`sph_var` returns the spherical variance (numeric). \$\$S = 1 -
\bar{R}\$\$

`sph_sd` returns the spherical standard deviation (numeric) given as the
half apical angle of a cone about the mean vector. In radians if `x` is
a `"Vec3"` object, and in degrees otherwise. \$\$s = \sqrt{\log(1 /
\bar{R}^2)}\$\$

`delta` returns the half apical angle of the cone containing ~63% of the
data (in radians if `x` is a `"Vec3"` object, and in degrees otherwise).
For concentrated data, it approaches the angular standard deviation
(`"csd"`) of
[`fisher_statistics()`](https://tobiste.github.io/structr/reference/fisher_statistics.md).
\$\$\delta = \arccos(\bar{R})\$\$

`rdegree` returns the degree of preferred orientation. It ranges from 0
(uniform distribution) to 1 (identical) for lines and planes. For rays
and vectors, it is negative if \\\bar{R} \< 0.5\\. \$\$r = \frac{2 R -
n}{n} = 2 \bar{R} - 1\$\$ where \\R = n \bar{R}\\ is the resultant
length.

`sd_error` returns the spherical standard error (numeric), in radians if
`x` is a `"Vec3"` object, and in degrees otherwise. A warning is given
if \\n \< 25\\, because the value might not be a good estimator.
\$\$\text{SDE} = \sqrt{\frac{1 - \frac{1}{n} \sum\_{i=1}^{n} (\mu \cdot
\mathbf{x}\_i)^2}{n \bar{R}^2}}\$\$

`sph_confidence_angle` returns the half-apical angle \\q\\ of the
\\100(1-\alpha)\\\\ confidence cone about the mean \\\mu\\ (in radians
if `x` is a `"Vec3"` object, and in degrees otherwise). It assumes a
large sample from a distribution that is symmetric about its mean
direction. \$\$q = \arcsin(\sqrt{-\log(\alpha)} \cdot \text{SDE})\$\$ If
the data are so dispersed that \\q\\ does not exist, the cone covers
everything: 90° for lines and planes, and 180° for rays and vectors.

`estimate_k` returns the estimated concentration of the von Mises-Fisher
distribution \\\hat{\kappa}\\, using the approximation by Banerjee et
al. (2005). \$\$\hat{\kappa} = \frac{\bar{R}(p - \bar{R}^2)}{1 -
\bar{R}^2}\$\$ where \\p\\ is the dimension of the data (3 for spherical
data).

## References

Banerjee, A., Dhillon, I. S., Ghosh, J., & Sra, S. (2005). Clustering on
the unit hypersphere using von Mises-Fisher distributions. Journal of
Machine Learning Research, 6, 1345–1382.

Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). Statistical
Analysis of Spherical Data. Cambridge University Press.

Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
directional statistics, 1975-1988. International Statistical Review,
57(3), 261–294.

Mardia, K. V., & Jupp, P. E. (1999). Directional Statistics. John Wiley
& Sons Ltd. ISBN 978-0-471-95333-3.

## See also

[`projected_mean()`](https://tobiste.github.io/structr/reference/projected_mean.md)
for projected mean,
[`geodesic_mean_line()`](https://tobiste.github.io/structr/reference/geodesic-line.md)
and
[`geodesic_mean_pair()`](https://tobiste.github.io/structr/reference/mean-pair.md)
for the geodesic mean of lines and pairs, respectively, or
[`geodesic_mean()`](https://tobiste.github.io/structr/reference/geodesic-mean.md)
and
[`geodesic_var()`](https://tobiste.github.io/structr/reference/geodesic-var.md)
as a convenience wrapper for all spherical data types.

## Examples

``` r
set.seed(20250411)
x <- rvmf(100, mu = Line(120, 50), k = 5)
sph_mean(x)
#> Ray object (n = 1):
#>   azimuth    plunge 
#> 114.05152  44.53034 
sph_sd(x)
#> [1] 42.29269
sph_var(x)
#> [1] 0.2384735
delta(x)
#> [1] 40.40104
rdegree(x)
#> [1] 0.523053
sd_error(x)
#> [1] 4.535193
sph_confidence_angle(x)
#> [1] 7.87436
estimate_k(x)
#> [1] 4.387176

# weights:
x2 <- Line(c(0, 0), c(0, 90))
sph_mean(x2)
#> Line object (n = 1):
#> azimuth  plunge 
#>       0      45 
sph_mean(x2, w = c(1, 2))
#> Line object (n = 1):
#>  azimuth   plunge 
#>  0.00000 63.43495 
sph_var(x2)
#> [1] 0.2928932
sph_var(x2, w = c(1, 2))
#> [1] 0.254644

# lines are axes, rays are directed:
sph_mean(Line(c(0, 180), c(5, 5)))
#> Line object (n = 1):
#> azimuth  plunge 
#>       0       0 
sph_mean(Ray(c(0, 180), c(5, 5)))
#> Ray object (n = 1):
#> azimuth  plunge 
#>      90      90 
```
