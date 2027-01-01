# Confidence Region for the Fisher Distribution Mean.

Confidence Region for the Fisher Distribution Mean.

## Usage

``` r
fisher_inference(x, alpha = 0.05)
```

## Source

modified after `geologyGeometry` by Davis, J.R.

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- alpha:

  A real number, between 0 and 1. The significance level for the
  confidence region.

## Value

A list with members

- `muHat`:

  the mean vector of the distribution (identical to
  [`sph_mean()`](https://tobiste.github.io/structr/reference/stats.md)).
  A line if `x` are lines or planes (the mean pole), and the same class
  as `x` otherwise.

- `kappaHat`:

  a non-negative real number. The concentration parameter.

- `angle`:

  a real number in `[0, pi]`. `angle` is the radius of the confidence
  region, measured along the surface of the sphere. In radians if `x` is
  a `Vec3` class, in degrees otherwise.

## Details

These are the values of
[`fisher_statistics()`](https://tobiste.github.io/structr/reference/fisher_statistics.md)
under other names. Lines and planes are axes, see
[`sph_mean()`](https://tobiste.github.io/structr/reference/stats.md). To
treat lines as directed, convert them using
[`Ray()`](https://tobiste.github.io/structr/reference/classes.md).

Experiments with Fisher-distributed data sets suggest that the sample
size n doesn't affect the accuracy much. kappa == 1 is too dispersed,
but kappa == 3 is fine.

## References

Tauxe (2010, p. 214). L. Tauxe 2010. Essentials of Paleomagnetism. xvi +
489 pp. Berkeley: University of California Press.

## See also

[`rvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md)
for simulating a von Mises-Fisher distribution, and
[`fisher_MLE()`](https://tobiste.github.io/structr/reference/fisher_MLE.md)
to estimate distribution parameters.

Other distribution-inference:
[`bingham_inference()`](https://tobiste.github.io/structr/reference/bingham_inference.md),
[`watson_inference()`](https://tobiste.github.io/structr/reference/watson_inference.md)

## Examples

``` r
set.seed(20250411)
x <- rvmf(100, mu = Ray(120, 50), k = 5)
r <- fisher_inference(x)
print(r)
#> $muHat
#> Ray object (n = 1):
#>   azimuth    plunge 
#> 114.05152  44.53034 
#> 
#> $kappaHat
#> [1] 4.151405
#> 
#> $angle
#> [1] 7.95411
#> 

plot(x)
points(r$muHat, col = "red")
lines(r$muHat, ang = r$angle, col = "red")
```
