# Misfit parameters of slip inversion

Misfit parameters of slip inversion

## Usage

``` r
slip_inversion_misfit(sigma, fault, tol = NULL)
```

## Arguments

- sigma:

  symmetric 3x3 matrix. The (reduced) stress tensor.

- fault:

  `"Fault"` object where the rows are the observations, and the columns
  the coordinates.

- tol:

  numeric. Convergence tolerance on max absolute change in TR elements
  between iterations. Defaults to `getOption("structr.tol")`.

## Value

list.

- `alpha`:

  numeric. Deviation angle between slickenline and shear traction.
  Ranging from 0&degree; (perfect fit) to 90° (inconsistent fit).

- `alpha_mean`:

  numeric. The mean of `alpha`, the i.e. the mean deviation of predicted
  from observed slip.

- `rup`:

  numeric. "Ratio Upsilon" (RUP) parameter after Angelier (1990),
  ranging from 0 (perfect fit) to 200% (misfit). See
  [`sigma2rup()`](https://tobiste.github.io/structr/reference/sigma2rup.md).

- `quality`:

  factor. Ranked misfit classification based on RUP values. See
  [`sigma2rup()`](https://tobiste.github.io/structr/reference/sigma2rup.md).

- `rup_mean`:

  numeric. The mean RUP.

- `quality_summary`:

  integer. Counts of faults in the RUP-based quality ranks.

- `flipped`:

  logical. Are the signs of slip vectors flipped, i.e., dot product of
  the slip ray and the predicted shear traction is negative?

## Examples

``` r
f <- angelier1990$TYM
s <- reduced_stress(f)
slip_inversion_misfit(s, f)
#> $alpha
#>  [1] 19.0581833  0.4300616 17.6971171  8.5078919  9.3257870  5.9565593
#>  [7] 15.0070188  1.1696222 12.2657156  6.2970707 12.1518725  7.3901878
#> [13]  4.3095800 12.5543133  1.0365795 13.9582802  3.2573252  5.5898020
#> [19] 28.9782473 29.3190948 12.5920654 16.1272918 37.6709469  4.6992775
#> [25]  5.0514715 25.5265174 21.6148031 23.1509507  3.9315776 20.8077306
#> [31] 17.5255311  3.9282757 15.8194428 12.8556026  5.1748022  6.1157113
#> [37]  7.4467402 11.3905892
#> 
#> $alpha_mean
#> [1] 12.25499
#> 
#> $rup
#>  [1] 37.40413 19.79000 60.71113 37.38683 30.45499 76.83581 57.73366 22.27183
#>  [9] 26.83868 21.58702 46.09966 17.73913 14.24919 36.71768 22.99023 33.64860
#> [17] 21.69607 27.55758 63.21481 48.97186 26.03887 28.31533 77.16728 15.01955
#> [25] 20.62469 65.11505 41.23036 40.02648 39.19269 37.39411 44.44226 27.37000
#> [33] 40.98078 23.24439 34.86925 46.74801 34.85698 39.11279
#> 
#> $rup_mean
#> [1] 36.99073
#> 
#> $quality
#>  [1] good       good       acceptable good       good       poor      
#>  [7] acceptable good       good       good       good       good      
#> [13] good       good       good       good       good       good      
#> [19] acceptable good       good       good       poor       good      
#> [25] good       acceptable good       good       good       good      
#> [31] good       good       good       good       good       good      
#> [37] good       good      
#> Levels: good acceptable poor
#> 
#> $quality_summary
#>       n_good n_acceptable       n_poor 
#>           32            4            2 
#> 
#> $flipped
#>  [1] FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
#> [13] FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
#> [25] FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
#> [37] FALSE FALSE
#> 
```
