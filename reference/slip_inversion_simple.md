# Simple Statistical Fault-Slip Inversion

Measurements of fault-slip data are often scattered due to measurement
errors and the wavy nature of fault planes and fault
striations/slickenlines. The fault scatter is large due to noise, rather
than representing the actual geometry of the fault set. The idea of this
algorithm is to cluster the fault data set to identify the conjugate set
of faults and their the mean orientation Using the Wallace-Bott
Hypothesis and Anderson's theory, it then calculates the orientation of
the principal stresses, and uses the slip directions to derive a
best-fit stress shape parameter R (after Gephart and Forsyth, 1984).

## Usage

``` r
slip_inversion_simple(x, cluster_fun = stats::kmeans, n_grid = 1000L)
```

## Arguments

- x:

  object of class `"Fault"`

- cluster_fun:

  function for cluster, must have number of desired cluster as second
  input outputs and vector `cluster`. The default is
  [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html)

- n_grid:

  integer. Number to optimize grid search for stress shape parameter R

## Value

list.

- `principal_axes`:

  principal stress axes as `"Line"` objects

- `beta`, `beta_angles`:

  mean and individual angles between the slip and the line on the plane
  that is perpendicular to \\\sigma_2\\, in degrees

- `theta`:

  angles between the planes and \\\sigma_1\\, in degrees

- `x_split`, `mean_planes`, `cluster`:

  the faults of the two clusters, their means, and the cluster of each
  fault

- `R`:

  stress shape ratio

## See also

Other stress-inversion:
[`Fault_PT()`](https://tobiste.github.io/structr/reference/Fault_PT.md),
[`slip_inversion()`](https://tobiste.github.io/structr/reference/slip_inversion.md),
[`slip_inversion_angelier()`](https://tobiste.github.io/structr/reference/slip_inversion_angelier.md),
[`slip_inversion_hansen()`](https://tobiste.github.io/structr/reference/slip_inversion_hansen.md),
[`slip_inversion_michael()`](https://tobiste.github.io/structr/reference/slip_inversion_michael.md),
[`slip_inversion_wissi()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi.md),
[`slip_inversion_yamaji_sato()`](https://tobiste.github.io/structr/reference/slip_inversion_yamaji_sato.md)

## Examples

``` r
set.seed(20250411)

nx <- length(angelier1990)
par(mfrow = c(2, nx / 2))

invisible(lapply(seq_len(nx), function(i) {
  x <- angelier1990[[i]]
  xres <- slip_inversion_simple(x)

  stereoplot(
    title = names(angelier1990)[i], guides = FALSE,
    sub = paste0(
      "beta: ", round(xres$beta, 2),
      " deg | R: ", round(xres$R, 2)
    )
  )
  hoeppener(x, col = assign_col(xres$beta_angles))
  angelier(xres$mean_planes, pch = 16, col = viridis::magma(2, end = 0.8), cex = 1)
  points(xres$principal_axes, pch = 16, col = viridis::rocket(3, end = 0.8), cex = 1)
  text(xres$principal_axes,
    labels = rownames(xres$principal_axes),
    col = viridis::rocket(3, end = 0.8), cex = 1, adj = c(-.25, -.25)
  )
}))


dev.off()
#> null device 
#>           1 
```
