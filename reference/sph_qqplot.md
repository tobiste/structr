# Quantile-Quantile Plots

Graphical device to test the goodness-of-fit of the Fisher model. Three
plots are generated which permit a general assessment of the
plausibility of the model, and ready identification of any isolated
points subject to whose omission or adjustment the model would appear
reasonable.

## Usage

``` r
sph_qqplot(x, ...)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- ...:

  arguments passed to
  [`graphics::abline()`](https://rdrr.io/r/graphics/abline.html)

## Value

`NULL`

`NULL`, invisibly

## Details

The first (*Colatitude plot*) and second (*Longitude plots*) plots are
specifically concerned with the distribution of the deviations from the
pole, and with the distribution of the longitudes or azimuths of these
deviations. The third plot (*Two-variable plot*) is a check on the
independence or otherwise of the deviation and the longitude of this
deviation. Any outliers in the data set will tend to show up in the
colatitude pot. The first and third plots provide separate graphical
estimates of \\\kappa\\, which should be in reasonable agreement if the
underlying distribution is Fisherian.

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

Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). *Statistical
Analysis of Spherical Data*. Cambridge University Press.

## See also

[`fisher_goodness_of_fit()`](https://tobiste.github.io/structr/reference/fisher_goodness_of_fit.md)
for formal testing the Fisher model

## Examples
