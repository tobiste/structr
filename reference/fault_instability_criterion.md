# Fault Instability Criterion

Calculates the instability criterion \\I\\ after Vavrycuk (2013, Eq. 3).
Instability ranges from 0 (most stable) to 1 (most unstable) The most
unstable fault is the optimally oriented fault for shear faulting.

## Usage

``` r
fault_instability_criterion(fault, sigma, friction = 0.6)
```

## Arguments

- fault:

  `"Fault"` object where the rows are the observations, and the columns
  the coordinates.

- sigma:

  symmetric 3x3 matrix. The (reduced) stress tensor. Its principal axes
  and stress shape ratio are used.

- friction:

  numeric. Coefficient of friction (0.6 by default)

## Value

numeric. Instability ranges from 0 (most stable) to 1 (most unstable).
The most unstable fault is the optimally oriented fault for shear
faulting.

## Details

\$\$I = \frac{\tau - \mu(\sigma - \sigma_1)}{\tau_c - \mu(\sigma_c -
\sigma_1)}\$\$

where \\\tau_c\\ and \\\sigma_c\\ are the shear traction and effective
normal traction along the optimally oriented fault, and \\\tau\\ and
\\\sigma\\ are the shear traction and effective normal traction along
the analysed fault plane.

## References

Vavrycuk, V., Bouchaala, F. & Fischer, T., 2013. High-resolution fault
image from accurate locations and focal mechanisms of the 2008 swarm
earthquakes in West Bohemia, Czech Republic, Tectonophysics, 590,
189–195.

## See also

Other stress-tensor:
[`reduced_stress()`](https://tobiste.github.io/structr/reference/reduced_stress.md),
[`sigma-comp`](https://tobiste.github.io/structr/reference/sigma-comp.md),
[`sigma2rup()`](https://tobiste.github.io/structr/reference/sigma2rup.md),
[`sigma2stress()`](https://tobiste.github.io/structr/reference/sigma2stress.md),
[`stress_shape()`](https://tobiste.github.io/structr/reference/stress_shape.md)

## Examples

``` r
f <- angelier1990$TYM
s <- reduced_stress(f)

fault_instability_criterion(f, s)
#>  [1] 0.9957996 0.9866843 0.8899230 0.9785953 0.9886370 0.7746219 0.9120706
#>  [8] 0.9967418 0.9920859 0.9954530 0.9569120 0.9427821 0.9752938 0.9785956
#> [15] 0.9984625 0.9767886 0.9853672 0.9875178 0.9210864 0.9805120 0.8960494
#> [22] 0.8910706 0.8144245 0.8578541 0.9722044 0.8910358 0.9983976 0.9906069
#> [29] 0.9719505 0.9725300 0.9596375 0.9906264 0.9577832 0.9142992 0.9835710
#> [36] 0.9095393 0.9635892 0.9665509
```
