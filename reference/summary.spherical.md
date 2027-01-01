# Summary Statistics

Calculates the arithmetic mean, variance, 63% cone, and the confidence
cone around the mean.

## Usage

``` r
# S3 method for class 'spherical'
summary(object, w = NULL, alpha = 0.05, na.rm = TRUE, ...)
```

## Arguments

- object:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- w:

  numeric. Optional weights, one for each observation. Only their ratios
  matter, i.e. `w` and `10 * w` give the same result.

- alpha:

  numeric. Significance level for the confidence angle (default is 0.05
  for a 95% confidence angle).

- na.rm:

  logical. Whether observations with `NA` values (also in `w`) should be
  removed before the computation proceeds.

- ...:

  not used

## Value

named vector

## See also

[`sph_mean()`](https://tobiste.github.io/structr/reference/stats.md),
[`sph_var()`](https://tobiste.github.io/structr/reference/stats.md),
[`delta()`](https://tobiste.github.io/structr/reference/stats.md), and
[`sph_confidence_angle()`](https://tobiste.github.io/structr/reference/stats.md)

## Examples

``` r
set.seed(20250411)
summary(rvmf(100, mu = Ray(90, 20), k = 20))
#>         azimuth          plunge        variance        63% cone confidence cone 
#>     88.05801166     17.74290631      0.05976194     19.90842531      3.53809987 
```
