# Goodness-of-fit tests of the Fisher distribution

Goodness-of-fit tests of the Fisher distribution

## Usage

``` r
fisher_goodness_of_fit(x, level = 0.95)
```

## Arguments

- x:

  object of class `"Vec3"` or `"Ray"`, i.e. directed vectors.

- level:

  numeric. Confidence level (\\1-\alpha\\). Default is `0.95`

## Value

object of class `"Test"`

## Details

The data are rotated to their mean direction. Under the Fisher model the
colatitudes \\\theta'\\ give \\1 - \cos\theta'\\ approximately
exponential with rate \\k = (n - 1) / \sum(1 - \cos\theta')\\ and the
longitudes are uniform. Lines and planes (axes), pairs, and faults are
rejected.

The *colatitude test* \$\$M_E = (D_n - \frac{0.2}{n})(\sqrt{n} + 0.26 +
\frac{\sqrt{n}}{2})\$\$ uses the Kolmogorov statistic \\D_n\\ against
the exponential distribution (Fisher et al., 1987; eq. 5.15), while the
*longitude test* \$\$M_U = V_n(\sqrt{n} - 0.467 +
\frac{1.623}{\sqrt{n}})\$\$ uses the Kuiper statistic \\V_n\\ against
the uniform distribution (Fisher et al., 1987; eq. 5.16). The *two-pair
test* \$\$M_N = D_N (\sqrt{n} - 0.01 + \frac{0.85}{\sqrt{n}})\$\$ uses
the Kolmogorov-Smirnov statistic \\D_N\\ against the normal distribution
with mean 0 and estimated variance (Fisher et al., 1987; eq. 5.17).

Critical values are known for the levels 0.90, 0.95 and 0.99.

## Note

The constants are Fisher et al. (1987)'s, which are the original ones of
Stephens (1974) and Fisher & Best (1984). Eq. 5.16 in FLE misprints the
constant 0.467 in \\M_U\\ as 0.567. The value used here is that of
Fisher & Best (1984) and reproduces Fisher et al. (1987)'s own example.

## References

Fisher, N.I., Lewis, T. and Embleton, B.J.J. (1987) Statistical Analysis
of Spherical Data. Cambridge University Press, Cambridge.

Fisher, N.I. and Best, D.J. (1984), GOODNESS-OF-FIT TESTS FOR FISHER'S
DISTRIBUTION ON THE SPHERE. Australian Journal of Statistics, 26:
142-150.
[doi:10.1111/j.1467-842X.1984.tb01228.x](https://doi.org/10.1111/j.1467-842X.1984.tb01228.x)

## See also

[`qqplot.spherical()`](https://tobiste.github.io/structr/reference/qqplot.md)
to assess the Fisher Goodness-of-fit graphically using Q-Q plots

Other tests:
[`bingham_test()`](https://tobiste.github.io/structr/reference/bingham_test.md),
[`fisher_ftest()`](https://tobiste.github.io/structr/reference/fisher_ftest.md),
[`fisher_kent_test()`](https://tobiste.github.io/structr/reference/fisher_kent_test.md),
[`rayleigh_test3()`](https://tobiste.github.io/structr/reference/rayleigh_test3.md),
[`rotational_symmetry_test()`](https://tobiste.github.io/structr/reference/rotational_symmetry_test.md),
[`watson_symmetry_test()`](https://tobiste.github.io/structr/reference/watson_symmetry_test.md),
[`wellner()`](https://tobiste.github.io/structr/reference/wellner.md)

## Examples

``` r
set.seed(20250411)
x <- rvmf(100)
fisher_goodness_of_fit(x)
#> $colatitude
#> 
#>  Fisher colatitude M_E
#> 
#> statistic = 0.79122
#> critical value (95% confidence level) = 1.094
#> null hypothesis rejected at the 95% confidence level: no
#> further statistics:
#>          D          k 
#> 0.07874323 4.15140504 
#> source: Fisher, Lewis & Embleton (1987), eq. 5.15-5.17 
#> 
#> 
#> $longitude
#> 
#>  Fisher longitude M_U
#> 
#> statistic = 0.90607
#> critical value (95% confidence level) = 1.207
#> null hypothesis rejected at the 95% confidence level: no
#> further statistics:
#>          V 
#> 0.09345474 
#> source: Fisher, Lewis & Embleton (1987), eq. 5.15-5.17 
#> 
#> 
#> $two.variable
#> 
#>  Fisher Two-Variable M_N
#> 
#> statistic = 0.698
#> critical value (95% confidence level) = 0.895
#> null hypothesis rejected at the 95% confidence level: no
#> further statistics:
#>         D 
#> 0.0692802 
#> source: Fisher, Lewis & Embleton (1987), eq. 5.15-5.17 
#> 
#> 

data(fisher_B2)
fisher_B2_vec <- geological_to_vec3(fisher_B2[, 1], fisher_B2[, 2])
fisher_goodness_of_fit(fisher_B2_vec)
#> $colatitude
#> 
#>  Fisher colatitude M_E
#> 
#> statistic = 0.56187
#> critical value (95% confidence level) = 1.094
#> null hypothesis rejected at the 95% confidence level: no
#> further statistics:
#>           D           k 
#>   0.1106539 108.9342157 
#> source: Fisher, Lewis & Embleton (1987), eq. 5.15-5.17 
#> 
#> 
#> $longitude
#> 
#>  Fisher longitude M_U
#> 
#> statistic = 0.77983
#> critical value (95% confidence level) = 1.207
#> null hypothesis rejected at the 95% confidence level: no
#> further statistics:
#>         V 
#> 0.1575311 
#> source: Fisher, Lewis & Embleton (1987), eq. 5.15-5.17 
#> 
#> 
#> $two.variable
#> 
#>  Fisher Two-Variable M_N
#> 
#> statistic = 0.54569
#> critical value (95% confidence level) = 0.895
#> null hypothesis rejected at the 95% confidence level: no
#> further statistics:
#>         D 
#> 0.1038287 
#> source: Fisher, Lewis & Embleton (1987), eq. 5.15-5.17 
#> 
#> 
```
