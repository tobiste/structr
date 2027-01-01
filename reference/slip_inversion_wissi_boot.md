# Bootstrap Uncertainty for a WISSI Result

Repeats
[`slip_inversion_wissi()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi.md)
with resampled faults to derive confidence intervals and the dispersion
of the stress tensors.

## Usage

``` r
slip_inversion_wissi_boot(
  x,
  n_iter = 500L,
  conf.level = 0.95,
  seed = NULL,
  weights = NULL,
  ...
)
```

## Arguments

- x:

  `"Fault"` object where the rows are the observations, and the columns
  the coordinates. Object must be complete, i.e. no `NA` values. For
  Michael's, Angelier's, and Yamaji-Sato's methods, at least 4 rows of
  fault measurements are required, while Hansen's method requires at
  least 7.

- n_iter:

  integer. Number of bootstrap replicates (`500` by default).

- conf.level:

  numeric. Confidence level of the intervals (`0.95` by default).

- seed:

  integer. Optional seed of the random number generator.

- weights:

  numeric. Optional quality weights of the faults, one for each row of
  `x`. Only the ratios between the weights matter. Missing weights are
  replaced by the mean. Use
  [`scale_weights()`](https://tobiste.github.io/structr/reference/scale_weights.md)
  to construct weights from field quality ranks, measurement errors, or
  RUP values of a previous inversion.

- ...:

  arguments passed to
  [`slip_inversion_wissi()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi.md),
  e.g. `robust_kernel`.

## Value

A named list with:

- `optimal`:

  [`slip_inversion_wissi()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi.md)
  result for the full dataset

- `thetas`:

  angular stress distances (in degrees) of the replicates from `optimal`

- `dispersion`, `sd`:

  mean and standard deviation of `thetas`

- `D_bar`:

  mean Orife-Lisle distance from `optimal`

- `DM_bar`:

  mean Michael distance from `optimal`

- `principal_axes_CI`, `principal_vals_CI`, `SHmax_CI`, `R_CI`,
  `phi_CI`, `bott_CI`, `alpha_CI`, `rup_CI`:

  confidence regions and intervals, as in
  [`slip_inversion_michael()`](https://tobiste.github.io/structr/reference/slip_inversion_michael.md)

## See also

Other wissi:
[`slip_inversion_wissi()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi.md),
[`slip_inversion_wissi_polyphase()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi_polyphase.md)

## Examples

``` r
set.seed(20250411)
res <- slip_inversion_wissi_boot(angelier1990$AVB, n_iter = 100)
res$phi_CI
#> [1] 0.3018835 0.5417695
#> attr(,"conf.level")
#> [1] 0.95

stereoplot()
angelier(angelier1990$AVB, col = "grey")
stereo_confidence(res$principal_axes_CI$sigma1, col = 2)
stereo_confidence(res$principal_axes_CI$sigma2, col = 3)
stereo_confidence(res$principal_axes_CI$sigma3, col = 4)
points(res$optimal$principal_axes, pch = 16:18, cex = 2, col = 2:4)
text(res$optimal$principal_axes,
  label = rownames(res$optimal$principal_axes), col = 2:4, adj = -.25
)
```
