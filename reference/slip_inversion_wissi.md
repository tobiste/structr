# Weighted Iterative Sigma-Space Inversion (WISSI)

Robust direct inversion of fault-slip data. It combines the stress space
of Yamaji and Sato (2006), the misfit criterion of Angelier (1990), and
iterative downweighting of faults that do not fit.

## Usage

``` r
slip_inversion_wissi(
  x,
  weights = NULL,
  robust = TRUE,
  robust_kernel = c("huber", "tukey", "andrews"),
  robust_k_deg = 30,
  robust_mad_k = 2.5,
  max_iter = 200L,
  tol_deg = 1e-04,
  uncertainty = TRUE,
  sigma_alpha_deg = 10
)
```

## Arguments

- x:

  `"Fault"` object where the rows are the observations, and the columns
  the coordinates. Object must be complete, i.e. no `NA` values. For
  Michael's, Angelier's, and Yamaji-Sato's methods, at least 4 rows of
  fault measurements are required, while Hansen's method requires at
  least 7.

- weights:

  numeric. Optional quality weights of the faults, one for each row of
  `x`. Only the ratios between the weights matter. Missing weights are
  replaced by the mean. Use
  [`scale_weights()`](https://tobiste.github.io/structr/reference/scale_weights.md)
  to construct weights from field quality ranks, measurement errors, or
  RUP values of a previous inversion.

- robust:

  logical. If `TRUE` (the default), faults with a large angle between
  the slip and the predicted shear traction are downweighted
  iteratively.

- robust_kernel:

  character. How the weight decreases with the angle \\\alpha\\:

  `"huber"`

  :   (the default) Full weight up to `robust_k_deg`, then \\k/\alpha\\.
      No fault is excluded.

  `"tukey"`

  :   Tukey's bisquare \\(1 - (\alpha/k)^2)^2\\. Faults beyond
      `robust_k_deg` are excluded.

  `"andrews"`

  :   Andrews' sine \\\sin(\pi\alpha/k) / (\pi\alpha/k)\\. Faults beyond
      `robust_k_deg` are excluded.

- robust_k_deg:

  numeric. Threshold angle \\k\\ of the kernel in degrees (`30` by
  default). Use larger values for `"tukey"` and `"andrews"`.

- robust_mad_k:

  numeric. Faults are reported in `outliers_mad` if their angle exceeds
  the median by more than `robust_mad_k` robust standard deviations
  (1.4826 times the median absolute deviation). This does not affect the
  inversion.

- max_iter:

  integer. Maximum number of iterations.

- tol_deg:

  numeric. The iteration stops if the angular stress distance between
  successive solutions is smaller (in degrees).

- uncertainty:

  logical. Should the analytic standard errors be calculated?

- sigma_alpha_deg:

  numeric. Measurement error (standard deviation) of the slip directions
  within the fault planes in degrees. Only used for the standard errors.

## Value

The elements of
[`slip_inversion()`](https://tobiste.github.io/structr/reference/slip_inversion.md)
and:

- `y`:

  6D unit y-vector that represents the stress tensor

- `alpha_signed_deg`:

  angles between slip and shear traction from 0 to 180°. Above 90°, the
  recorded sense is opposite to the predicted one.

- `median_alpha`:

  median of `alpha_signed_deg`

- `suspected_flipped`:

  indices of the faults with `alpha_signed_deg` above 90°

- `outliers_mad`:

  indices of the outliers (see `robust_mad_k`)

- `w_robust`:

  final weights from the robust kernel

- `wt_combined`:

  final weights \\w_i\\

- `unc`:

  only if `uncertainty = TRUE`: list of the covariance matrices of \\x\\
  (`Cov5`) and `y` (`Cov_y6`), the standard error of the direction of
  \\\sigma_1\\ where it is largest (`sigma1_unc_deg`, in degrees), and
  the standard error of the stress shape ratio (`Phi_unc`)

- `n_iter`:

  number of iterations

## Details

### Misfit

A reduced stress tensor is a unit vector \\x\\ on the sphere \\S^5\\
(see
[`slip_inversion_yamaji_sato()`](https://tobiste.github.io/structr/reference/slip_inversion_yamaji_sato.md)).
*WISSI* finds the vector that minimises \$\$F(x) = \sum_i w_i \|\lambda
\hat{s}\_i - \tau_i(x)\|^2, \quad \lambda = \sqrt{3}/2\$\$ where
\\\hat{s}\_i\\ is the unit slip vector of the hanging wall and
\\\tau_i\\ the shear traction on the plane of fault \\i\\. \\\|\lambda
\hat{s}\_i - \tau_i\|\\ is the \\\upsilon_i\\ of Angelier (1990). It is
large if the shear traction deviates from the slip, has the opposite
sense, or is small.

As \\\tau_i\\ is linear in \\x\\, the best solution for given weights is
exact and does not need a starting value. In contrast to Angelier's
parameterisation, it does not depend on the orientation of the
coordinate system.

### Weights

The weights are \\w_i = \omega_i \kappa(\alpha_i)\\, where \\\omega_i\\
is the quality of the observation, and \\\kappa\\ the robust kernel of
the angle \\\alpha_i\\ (0 to 180°) between \\\hat{s}\_i\\ and
\\\tau_i\\. Thus, faults with a wrong sense of slip lose weight, too.
The weights and the solution are updated in turns until the solution
does not change.

### Assumptions

As in the method of Michael (1984), the shear stress is assumed to be
similar on all faults. If it is not, the solution is slightly biased,
even for perfect data. The sense of slip must be known for most of the
faults.

### Standard errors

The measurement error `sigma_alpha_deg` is propagated to first order
through the inversion, with fixed weights. The standard errors do not
contain the bias, or the scatter due to other causes. See
[`slip_inversion_wissi_boot()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi_boot.md)
for confidence intervals from the scatter of the data.

## References

Angelier, J. (1990). Inversion of field data in fault tectonics to
obtain the regional stress—III. A new rapid direct inversion method by
analytical means. Geophys. J. Int, 103, 363–376.
[doi:10.1111/j.1365-246X.1990.tb01777.x](https://doi.org/10.1111/j.1365-246X.1990.tb01777.x)

Michael, A. J. (1984). Determination of stress from slip data: Faults
and folds. Journal of Geophysical Research: Solid Earth, 89(B13),
11517–11526.
[doi:10.1029/JB089iB13p11517](https://doi.org/10.1029/JB089iB13p11517)

Yamaji, A., & Sato, K. (2006). Distances for the solutions of stress
tensor inversion in relation to misfit angles that accompany the
solutions. Geophysical Journal International, 167(2), 933–942.
[doi:10.1111/j.1365-246X.2006.03188.x](https://doi.org/10.1111/j.1365-246X.2006.03188.x)

Stephan (in prep)

## See also

Other stress-inversion:
[`Fault_PT()`](https://tobiste.github.io/structr/reference/Fault_PT.md),
[`slip_inversion()`](https://tobiste.github.io/structr/reference/slip_inversion.md),
[`slip_inversion_angelier()`](https://tobiste.github.io/structr/reference/slip_inversion_angelier.md),
[`slip_inversion_hansen()`](https://tobiste.github.io/structr/reference/slip_inversion_hansen.md),
[`slip_inversion_michael()`](https://tobiste.github.io/structr/reference/slip_inversion_michael.md),
[`slip_inversion_simple()`](https://tobiste.github.io/structr/reference/slip_inversion_simple.md),
[`slip_inversion_yamaji_sato()`](https://tobiste.github.io/structr/reference/slip_inversion_yamaji_sato.md)

Other wissi:
[`slip_inversion_wissi_boot()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi_boot.md),
[`slip_inversion_wissi_polyphase()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi_polyphase.md)

## Examples

``` r
nx <- length(angelier1990)
par(mfrow = c(2, nx / 2))

invisible(lapply(seq_len(nx), function(i) {
  # inversion
  x <- angelier1990[[i]]
  res <- slip_inversion_wissi(x)

  # some stress shape
  phi_val <- round(res$stress_shape$phi, 2)

  # misfit
  rup_val <- round(res$misfit$rup_mean, 2)

  # Plot the faults (color-coded by RUP%) and show the principal stress axes
  stereoplot(title = names(angelier1990)[i], guides = FALSE)
  stereo_shmax(res$SHmax)
  fault_plot(x, col = assign_col(res$misfit$rup))
  points(res$principal_axes, col = 2:4, pch = 16, cex = 1.5)
  text(res$principal_axes,
    label = rownames(res$principal_axes),
    col = 2:4, adj = -.25
  )
  legend("topleft", col = 2:4, legend = rownames(res$principal_axes), pch = 16)
  title(sub = bquote(Phi == .(phi_val) ~ "|" ~ bar("RUP") == .(rup_val) * "%"))
}))
```
