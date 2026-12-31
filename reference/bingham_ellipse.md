# Confidence ellipse of an Eigenvector of the orientation tensor

Confidence ellipse of an Eigenvector of the orientation tensor

## Usage

``` r
bingham_ellipse(lambda, nu, cross_moments, n, level = 0.95, which = 1L)
```

## Source

modified after the python package `apsg` (v.2.0.6) by O. Lexa

## Arguments

- lambda:

  numeric. Eigenvalues of the orientation tensor (scaled to trace 1),
  descending. See
  [`ot_eigen()`](https://tobiste.github.io/structr/reference/ot_eigen.md)
  for details

- nu:

  Corresponding Eigenvectors. Object of class `Spherical`. See
  [`ot_eigen()`](https://tobiste.github.io/structr/reference/ot_eigen.md)
  for details

- cross_moments:

  3x3 matrix (see
  [`axial_cross_moments()`](https://tobiste.github.io/structr/reference/axial_cross_moments.md))

- n:

  integer. Sample size

- level:

  numeric. Confidence level (\\1-\alpha\\). Default is `0.95`

- which:

  integer. Index of the Eigenvector the ellipse is centered on. One of
  `1` (the default), `2` or `3`.

## Value

list with the center `mu`, the confidence `level`, the `axes` of the
ellipse, and the corresponding semi-angles `gamma` (in degrees). See
[`bingham_confidence()`](https://tobiste.github.io/structr/reference/bingham_confidence.md)
to plot it.

## Details

Large-sample (central limit theorem) approximation: the angle of the
sample eigenvector \\\nu_i\\ toward \\\nu_j\\ is approximately normal
with variance \\m\_{ij} / (n (\lambda_i - \lambda_j)^2)\\, with
\\m\_{ij} = \text{mean}((x \cdot \nu_i)^2 (x \cdot \nu_j)^2)\\. The
semi-angles of the region are
\$\$\arcsin\left(\sqrt{\frac{\chi^2_2(\text{level}) \\ m\_{ij}}{n
(\lambda_i - \lambda_j)^2}}\right),\$\$ and 90° for equal eigenvalues.

The axes of the ellipse are the other two eigenvectors. This is exact
(for large samples) if the distribution is symmetric about the planes of
the eigenvectors, such as the Bingham distribution, and an approximation
for skewed data.

For rotationally symmetric data, the region is the cone of Fisher et al.
(1987, eq. 6.11-6.13). Under the Bingham model with concentrations
\\\kappa_i\\, \\m\_{ij} / (\lambda_i - \lambda_j)^2\\ tends to \\1 / (2
\Delta\_{ij})\\ with \\\Delta\_{ij} = (\kappa_i - \kappa_j)(\lambda_i -
\lambda_j)\\, which gives the semi-axes \\\sqrt{\chi^2_2(\text{level}) /
(2 n \Delta\_{ij})}\\ of Bingham (1974, eq. 7.24).

## References

Bingham, C. (1974). An antipodally symmetric distribution on the sphere.
Annals of Statistics, 2, 1201–1225.

Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). Statistical
Analysis of Spherical Data. Cambridge: Cambridge University Press.

## See also

Other confidence:
[`bingham_confidence()`](https://tobiste.github.io/structr/reference/bingham_confidence.md),
[`confidence_ellipse()`](https://tobiste.github.io/structr/reference/confidence_ellipse.md),
[`fisher_confidence()`](https://tobiste.github.io/structr/reference/fisher_confidence.md),
[`stereo_confidence()`](https://tobiste.github.io/structr/reference/stereo_confidence.md)

## Examples

``` r
x <- example_planes
t <- ot_eigen(x)
m <- axial_cross_moments(x, t$vectors)
r4 <- bingham_ellipse(lambda = t$values, nu = t$vectors, cross_moments = m, n = nrow(x))
print(r4)
#> $mu
#> Vector (Vec3) object (n = 1):
#>          x          y          z 
#> -0.9257945  0.1785999  0.3331765 
#> 
#> $level
#> [1] 0.95
#> 
#> $axes
#> Vector (Vec3) object (n = 2):
#>              x          y         z
#> [1,] 0.2407711 -0.4008846 0.8839235
#> [2,] 0.2914340  0.8985508 0.3281351
#> 
#> $gamma
#> [1] 9.028139 3.794581
#> 

stereoplot()
points(x, col = "grey", pch = 16)
stereo_confidence(bingham_confidence(r4), col = "red")
```
