# Maximum likelihood estimation of the Fisher parameters.

MLE parameters describing a von Mises-Fisher distribution for isotropic
directional vectors.

## Usage

``` r
fisher_MLE(x, w = NULL, na.rm = TRUE)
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

## Value

A list with members

- `muHat`:

  the mean, identical to
  [`sph_mean()`](https://tobiste.github.io/structr/reference/stats.md).
  Same class as `x`.

- `rBar`:

  non-negative real number. Mean resultant length.

- `kappaHat`:

  a non-negative real number. Concentration parameter \\\kappa\\ of the
  Fisher distribution. `Inf` if all vectors are identical.

## Details

The MLE of the mean direction is the sample mean direction, and
\\\hat{\kappa}\\ is the solution of \$\$\coth \hat{\kappa} - 1 /
\hat{\kappa} = \bar{R}\$\$ (Jupp and Mardia, 1989, Section 3.2; Mardia
and Jupp, 2000, p. 198). \\\hat{\kappa}\\ is biased. The estimate of
[`fisher_inference()`](https://tobiste.github.io/structr/reference/fisher_inference.md)
is less biased, especially for small samples.

Lines and planes are axes. Their signs are chosen as explained in
[`sph_mean()`](https://tobiste.github.io/structr/reference/stats.md).
This is a good approximation for concentrated data only. Otherwise, use
[`watson_MLE()`](https://tobiste.github.io/structr/reference/watson_MLE.md)
or
[`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md).

## References

Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
directional statistics, 1975-1988. International Statistical Review,
57(3), 261–294.

Mardia, K. V., & Jupp, P. E. (2000). Directional Statistics. John Wiley
& Sons Ltd.

## See also

[`fisher_inference()`](https://tobiste.github.io/structr/reference/fisher_inference.md)
for confidence regions, and
[`rvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md)
to simulate a distribution.
[`vmf_MLE()`](https://tobiste.github.io/structr/reference/dist.mle.md)
gives the same estimates and the log-likelihood.

Other distribution-MLE:
[`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md),
[`dist.mle`](https://tobiste.github.io/structr/reference/dist.mle.md),
[`watson_MLE()`](https://tobiste.github.io/structr/reference/watson_MLE.md)

## Examples

``` r
set.seed(20250411)
x <- rvmf(100, mu = Ray(120, 50), k = 5)

fisher_MLE(x)
#> $muHat
#> Ray object (n = 1):
#>   azimuth    plunge 
#> 114.05152  44.53034 
#> 
#> $rBar
#> [1] 0.7615265
#> 
#> $kappaHat
#> [1] 4.185207
#> 
```
