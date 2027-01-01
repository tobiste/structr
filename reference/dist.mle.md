# Maximum likelihood estimation of Spherical Rotational Symmetric Distributions

MLE parameters of a von Mises-Fisher or Kent distribution.

## Usage

``` r
vmf_MLE(x)

kent_MLE(x)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

## Value

`vmf_MLE()` returns a list with

- `loglik`:

  the maximum of the log-likelihood,

- `mu`:

  the mean direction, same class as `x`, and

- `kappa`:

  the concentration.

`kent_MLE()` returns a list with

- `G`:

  the mean, major, and minor axis (one per row), same class as `x`,

- `param`:

  the concentration \\\kappa\\, the ellipticity \\\beta\\, and the angle
  \\\psi\\ (radians) of the major axis (Kent, 1982, eq. 4.6),

- `logcon`:

  the logarithm of the normalizing constant, and

- `loglik`:

  the maximum of the log-likelihood.

## Details

Both are distributions of directed vectors. The signs of lines and
planes are chosen as explained in
[`sph_mean()`](https://tobiste.github.io/structr/reference/stats.md),
which is a good approximation for concentrated data only.

For the Kent distribution, the axes are the moment estimates (Kent,
1982, Section 4). They are close to the MLE if the distribution is
concentrated or not too elliptical (Kent, 1982, p. 75). Given the axes,
\\\kappa\\ and \\\beta\\ maximize the likelihood, using the exact
normalizing constant.

## References

Kent, J. T. (1982). The Fisher-Bingham distribution on the sphere.
Journal of the Royal Statistical Society B, 44(1), 71–80.

## See also

[`fisher_inference()`](https://tobiste.github.io/structr/reference/fisher_inference.md)
for confidence regions, and
[`rvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md)
and [`rkent()`](https://tobiste.github.io/structr/reference/kent.md) to
simulate a distribution.
[`fisher_MLE()`](https://tobiste.github.io/structr/reference/fisher_MLE.md)
gives the same estimates for the Fisher distribution.

Other distribution-MLE:
[`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md),
[`fisher_MLE()`](https://tobiste.github.io/structr/reference/fisher_MLE.md),
[`watson_MLE()`](https://tobiste.github.io/structr/reference/watson_MLE.md)

## Examples

``` r
set.seed(20250411)
x <- rvmf(100, mu = Ray(120, 50), k = 5)
vmf_MLE(x)
#> $loglik
#> [1] -140.415
#> 
#> $mu
#> Ray object (n = 1):
#>   azimuth    plunge 
#> 114.05152  44.53034 
#> 
#> $kappa
#> [1] 4.185207
#> 

x2 <- rkent(100, mu = Ray(120, 50), k = 5, b = 1)
kent_MLE(x2)
#> $G
#> Ray object (n = 3):
#>        azimuth   plunge
#> mean  115.3701 48.89623
#> major 220.5826 12.89481
#> minor 320.9608 38.19866
#> 
#> $param
#>     kappa      beta       psi 
#> 5.1554869 0.9538975 0.6895083 
#> 
#> $logcon
#> [1] 5.389911
#> 
#> $loglik
#> [1] -120.8729
#> 
```
