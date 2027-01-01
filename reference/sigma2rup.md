# Angelier's Ratio Upsilon (RUP)

The per-fault "ratio upsilon" (RUP) parameter after Angelier (1990) as
an estimator for the quality-of-fit of fault-slip inversions.

## Usage

``` r
sigma2rup(sigma, fault, lambda = sqrt(3)/2)
```

## Arguments

- sigma:

  symmetric 3x3 matrix. The (reduced) stress tensor.

- fault:

  `"Fault"` object where the rows are the observations, and the columns
  the coordinates.

- lambda:

  numeric. The maximum shear stress. \\\sqrt{3}/2\\ by default.

## Value

numeric. The per-fault "ratio upsilon" (RUP) parameter in percent.

## Details

The RUP estimator varies from 0%, indicating maximum shear stress
parallel to fault slip and with same sense (i.e. perfect fit), to 200%,
corresponding to maximum shear stress parallel to fault slip but with
opposite sense (i.e. largest misfit). The quality of the fit is good if
RUP \\\le\\ 50%, (potentially) acceptable if 50%\<RUP\\\le\\ 75%, and
poor otherwise.

Angelier (1990) introduced the *ratio upsilon*, which is the ratio of
\\\upsilon_i\\ to the largest shear stress on a fault \\i\\ expressed in
percentage: \$\$\text{RUP} = \upsilon_i / \lambda \times 100\$\$ where
\\\lambda = \frac{\sqrt{3}}{2}\\ is the maximum shear stress. This holds
for principal values with \\\sigma_1^2 + \sigma_2^2 + \sigma_3^2 =
3/2\\, so `sigma` is scaled accordingly. The result does not depend on
the magnitude of `sigma`.

## References

Angelier, J. (1990). Inversion of field data in fault tectonics to
obtain the regional stress—III. A new rapid direct inversion method by
analytical means. Geophys. J. Int, 103, 363–376.
[doi:10.1111/j.1365-246X.1990.tb01777.x](https://doi.org/10.1111/j.1365-246X.1990.tb01777.x)

## See also

[`slip_inversion()`](https://tobiste.github.io/structr/reference/slip_inversion.md)

Other stress-tensor:
[`fault_instability_criterion()`](https://tobiste.github.io/structr/reference/fault_instability_criterion.md),
[`reduced_stress()`](https://tobiste.github.io/structr/reference/reduced_stress.md),
[`sigma-comp`](https://tobiste.github.io/structr/reference/sigma-comp.md),
[`sigma2stress()`](https://tobiste.github.io/structr/reference/sigma2stress.md),
[`stress_shape()`](https://tobiste.github.io/structr/reference/stress_shape.md)

## Examples

``` r
f <- angelier1990$TYM
s <- reduced_stress(f)
sigma2rup(s, f)
#>  [1] 37.40413 19.79000 60.71113 37.38683 30.45499 76.83581 57.73366 22.27183
#>  [9] 26.83868 21.58702 46.09966 17.73913 14.24919 36.71768 22.99023 33.64860
#> [17] 21.69607 27.55758 63.21481 48.97186 26.03887 28.31533 77.16728 15.01955
#> [25] 20.62469 65.11505 41.23036 40.02648 39.19269 37.39411 44.44226 27.37000
#> [33] 40.98078 23.24439 34.86925 46.74801 34.85698 39.11279
```
