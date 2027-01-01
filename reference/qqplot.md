# Quantile-Quantile Plots

For spherical objects, a graphical device to test the goodness-of-fit of
the Fisher model. Three plots are generated which permit a general
assessment of the plausibility of the model, and ready identification of
any isolated points subject to whose omission or adjustment the model
would appear reasonable. For all other objects,
[`stats::qqplot()`](https://rdrr.io/r/stats/qqnorm.html) is called.

## Usage

``` r
qqplot(x, ...)

# Default S3 method
qqplot(
  x,
  y,
  ...,
  xlab = deparse1(substitute(x)),
  ylab = deparse1(substitute(y))
)

# S3 method for class 'spherical'
qqplot(x, ...)
```

## Arguments

- x:

  object of class `"Vec3"` or `"Ray"`, i.e. directed vectors. Lines and
  planes (axes), pairs, and faults are rejected. For the default method,
  the first sample for
  [`stats::qqplot()`](https://rdrr.io/r/stats/qqnorm.html).

- ...:

  arguments passed to
  [`graphics::abline()`](https://rdrr.io/r/graphics/abline.html)
  (spherical objects) or
  [`stats::qqplot()`](https://rdrr.io/r/stats/qqnorm.html) (default
  method)

- y:

  the second sample for
  [`stats::qqplot()`](https://rdrr.io/r/stats/qqnorm.html).

- xlab, ylab:

  axis labels for
  [`stats::qqplot()`](https://rdrr.io/r/stats/qqnorm.html).

## Value

`NULL`, invisibly, for spherical objects. Otherwise the value of
[`stats::qqplot()`](https://rdrr.io/r/stats/qqnorm.html).

## Details

[`stats::qqplot()`](https://rdrr.io/r/stats/qqnorm.html) compares two
samples and is not a generic function. `structr` therefore masks it with
a generic whose default method calls
[`stats::qqplot()`](https://rdrr.io/r/stats/qqnorm.html). The method for
spherical objects compares *one* sample with the Fisher distribution.

The first (*Colatitude plot*) and second (*Longitude plot*) plots are
specifically concerned with the distribution of the deviations from the
pole, and with the distribution of the longitudes or azimuths of these
deviations. The third plot (*Two-variable plot*) is a check on the
independence or otherwise of the deviation and the longitude of this
deviation. Any outliers in the data set will tend to show up in the
colatitude plot. The first and third plots provide separate graphical
estimates of \\\kappa\\, which should be in reasonable agreement if the
underlying distribution is Fisherian.

The plotted samples are the ones tested by
[`fisher_goodness_of_fit()`](https://tobiste.github.io/structr/reference/fisher_goodness_of_fit.md).

## References

Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). *Statistical
Analysis of Spherical Data*. Cambridge University Press.

## See also

[`fisher_goodness_of_fit()`](https://tobiste.github.io/structr/reference/fisher_goodness_of_fit.md)
for formal testing the Fisher model

## Examples

``` r
data(fisher_B2)
fisher_B2_vec <- geological_to_vec3(fisher_B2[, 1], fisher_B2[, 2])
qqplot(fisher_B2_vec, col = "red")
```
