# Separation of Stress Phases

Divides faults that slipped under different stress states into groups,
and inverts each group with
[`slip_inversion_wissi()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi.md).

## Usage

``` r
slip_inversion_wissi_polyphase(
  x,
  weights = NULL,
  k = NULL,
  k_max = 4L,
  n_start = 200L,
  seed = NULL,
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

- weights:

  numeric. Optional quality weights of the faults, one for each row of
  `x`. Only the ratios between the weights matter. Missing weights are
  replaced by the mean. Use
  [`scale_weights()`](https://tobiste.github.io/structr/reference/scale_weights.md)
  to construct weights from field quality ranks, measurement errors, or
  RUP values of a previous inversion.

- k:

  integer. Number of phases. If `NULL` (the default), it is estimated.

- k_max:

  integer. Maximum number of phases to consider if `k` is `NULL`.

- n_start:

  integer. Number of random starts for each number of phases. Small
  numbers may miss the best solution.

- seed:

  integer. Optional seed of the random number generator.

- ...:

  arguments passed to
  [`slip_inversion_wissi()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi.md)
  for each phase.

## Value

A named list with:

- `assignment`:

  integer. The phase of each fault. The first phase is the largest one.

- `k_opt`:

  number of phases

- `bic`:

  BIC for each number of phases. `NA` if there are too few faults.

- `phase_results`:

  list of the
  [`slip_inversion_wissi()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi.md)
  results, one for each phase

## Details

The algorithm works like k-means clustering, but the centers are stress
tensors: each fault is assigned to the tensor with the smallest misfit
\\\|\lambda \hat{s}\_i - \tau_i\|\\, then the tensor of each group is
determined again, until the groups do not change. The best of `n_start`
random starts is used. Each phase needs at least 5 faults.

The number of phases has the smallest Bayesian information criterion
(BIC). It is calculated from a von Mises distribution of the angles
between slip and shear traction, with 4 parameters for each tensor. If
the values in `bic` differ by less than about 2, the data do not decide
between these numbers of phases, and `k` should be chosen from field
evidence.

A fault can fit several stress states. Therefore, the assignment of
single faults is uncertain, even if the number of phases and the tensors
are correct. Check the result against field evidence, such as
cross-cutting striations.

## See also

Other wissi:
[`slip_inversion_wissi()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi.md),
[`slip_inversion_wissi_boot()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi_boot.md)

## Examples

``` r
set.seed(20250411)

# Mix normal faults with reverse faults (normal faults with the opposite sense)
reverse <- angelier1990$MD1
reverse[, 5] <- -reverse[, 5]
x <- rbind(angelier1990$TYM, reverse)

res <- slip_inversion_wissi_polyphase(x)
res$bic
#>        1        2        3        4 
#> 201.8175 155.9196 181.5054 229.8487 
res$k_opt
#> [1] 2
table(res$assignment, rep(c("TYM", "MD1 reversed"), c(nrow(angelier1990$TYM), nrow(reverse))))
#>    
#>     MD1 reversed TYM
#>   1            0  37
#>   2           20   1

# plot the results in lambert projection:
cols <- assign_col_d(seq_len(res$k_opt))
stereoplot()
angelier(x, col = cols[res$assignment])
for (k in seq_len(res$k_opt)) {
  points(res$phase_results[[k]]$principal_axes, col = cols[k], pch = 16:18, cex = 2)
}
legend("topleft", title = "Phases", fill = cols, legend = seq_len(res$k_opt))
legend("topright",
  title = "Principal axes", pch = 16:18, col = "black",
  legend = c("S1", "S2", "S3")
)
```
