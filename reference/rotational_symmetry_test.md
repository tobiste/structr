# Tests of rotational symmetry of axes and rotations

Tests whether the distribution of axes (lines, planes) is rotationally
symmetric about its major or minor principal axis, and whether the
distribution of rotations (pairs, faults) about their mean is spherical,
prolate or oblate (Bachmann et al., 2010).

## Usage

``` r
rotational_symmetry_test(
  x,
  method = c("nonparametric", "bingham", "concentrated"),
  level = 0.95,
  group = NULL
)
```

## Arguments

- x:

  object of class `"Line"`, `"Plane"`, `"Ray"`, `"Vec3"`, `"Pair"`, or
  `"Fault"`, where the rows are the observations and the columns are the
  coordinates. Rays and vectors are treated as axes. Rows with missing
  values are removed.

- method:

  character. `"nonparametric"` (the default) is a large-sample test that
  does not assume a particular distribution. `"bingham"` assumes a
  Bingham distribution and uses the maximum likelihood estimates of its
  concentrations. `"concentrated"` is the approximation of `"bingham"`
  for highly concentrated data. See details.

- level:

  numeric. Confidence level (\\1-\alpha\\). Default is `0.95`

- group:

  Symmetry group of pairs or faults, see
  [`symmetry_group()`](https://tobiste.github.io/structr/reference/symmetry_group.md).
  `NULL` (the default) is `"line_in_plane"` for pairs, and
  `"ray_in_plane"` for faults. Ignored for other classes.

## Value

Named list of objects of class `"Test"`: `bipolar` and `girdle` (axes),
or `spherical`, `prolate`, and `oblate` (pairs and faults). The
eigenvalues of the orientation tensor are given in `"extra"`, and the
Bingham concentrations \\\kappa_i\\ (largest is 0) if they are used.

## Details

Let \\\lambda_1 \ge \dots \ge \lambda_p\\ be the eigenvalues of the
orientation tensor of \\n\\ axes in \\p\\ dimensions, and \\a_i\\ its
eigenvectors.

**Lines, planes, and vectors** (\\p = 3\\):

- `bipolar`:

  The null hypothesis is symmetry about the major axis \\a_1\\, i.e.
  \\\lambda_2 = \lambda_3\\ (circular cluster).

- `girdle`:

  The null hypothesis is symmetry about the minor axis \\a_3\\, i.e.
  \\\lambda_1 = \lambda_2\\ (uniform girdle).

**Pairs and faults** are rotations, i.e. axes in \\p = 4\\ dimensions
(unit quaternions \\\pm q\\). \\a_1\\ is the mean rotation, and
\\\lambda_2, \lambda_3, \lambda_4\\ describe the rotations from the mean
to the data:

- `spherical`:

  \\\lambda_2 = \lambda_3 = \lambda_4\\: no preferred rotation axis.

- `prolate`:

  \\\lambda_3 = \lambda_4\\: symmetric about a single dominating
  rotation axis.

- `oblate`:

  \\\lambda_2 = \lambda_3\\: the rotation axes are symmetric about the
  axis with the least rotation.

Spherical symmetry includes the other two. Hence, look at `prolate` and
`oblate` only if `spherical` is rejected.

**Nonparametric statistics** (Bachmann et al., 2010, eqs. 49-51, 101,
104, 107, and 109). Let \\S\\ be the \\r\\ axes that are not tested for
equality, \\q = p - r\\ the number of the others, and \\\bar\lambda\\
the mean of their eigenvalues. Then \$\$T = n q (q + 2) \frac{\sum\_{i
\notin S} (\lambda_i - \bar\lambda)^2}{2 \\ \frac{1}{n}\sum_k (1 -
\sum\_{i \in S} (x_k^T a_i)^2)^2}\$\$ is asymptotically chi-square
distributed with \\(q - 1)(q + 2) / 2\\ degrees of freedom: 2 if two,
and 5 if three eigenvalues are compared.

**Bingham statistics** (eqs. 39, 42, 43, 69, and 70): \$\$T = n \sum\_{i
\notin S} (\hat\kappa_i - \bar\kappa) (\lambda_i - \bar\lambda)\$\$ with
the same degrees of freedom. For axes, they are identical to
[`watson_symmetry_test()`](https://tobiste.github.io/structr/reference/watson_symmetry_test.md).
For `method = "concentrated"`, \\\hat\kappa_i \approx -1 / (2
\lambda_i)\\ (eqs. 44-47), which is valid only for \\\lambda_1 \approx
1\\. Hence, there is no such test of a girdle.

A rejected null hypothesis proves the absence of the symmetry, but a
large p-value does not prove the symmetry. All tests assume independent
observations and large samples, and that the eigenvalues that are not
compared differ from the others: the tests are meaningless for (almost)
uniformly distributed data (test with
[`bingham_test()`](https://tobiste.github.io/structr/reference/bingham_test.md)
first). In simulations of symmetric Bingham distributions, the
nonparametric test rejected 3 to 6% of the samples at the 95% level, for
20 to 200 observations. The Bingham statistics rejected 5 to 15% for 20
observations, and 4 to 6% for 200. They reject true symmetry far too
often if the tails of the distribution are heavier than those of a
Bingham distribution. The nonparametric test does not.

Pairs and faults have equivalent rotations (see `group`). The ones
closest to the mean
([`projected_mean()`](https://tobiste.github.io/structr/reference/projected_mean.md))
are used. This cuts the tails of widely scattered data.

## References

Bachmann, F., Hielscher, R., Jupp, P. E., Pantleon, W., Schaeben, H., &
Wegert, E. (2010). Inferential statistics of electron backscatter
diffraction data from within individual crystalline grains. Journal of
Applied Crystallography, 43(6), 1338–1355.

## See also

Other tests:
[`bingham_test()`](https://tobiste.github.io/structr/reference/bingham_test.md),
[`fisher_ftest()`](https://tobiste.github.io/structr/reference/fisher_ftest.md),
[`fisher_goodness_of_fit()`](https://tobiste.github.io/structr/reference/fisher_goodness_of_fit.md),
[`fisher_kent_test()`](https://tobiste.github.io/structr/reference/fisher_kent_test.md),
[`rayleigh_test3()`](https://tobiste.github.io/structr/reference/rayleigh_test3.md),
[`watson_symmetry_test()`](https://tobiste.github.io/structr/reference/watson_symmetry_test.md),
[`wellner()`](https://tobiste.github.io/structr/reference/wellner.md)

## Examples

``` r
set.seed(20250411)
# circular cluster
rotational_symmetry_test(rwatson(200, mu = Line(120, 50), k = 10))
#> $bipolar
#> 
#>  Test of bipolar symmetry (large-sample)
#> 
#> statistic = 0.045635, df = 2, p-value = 0.9774
#> critical value (95% confidence level) = 5.9915
#> null hypothesis rejected at the 95% confidence level: no
#> further statistics:
#>    lambda1    lambda2    lambda3 
#> 0.89831094 0.05163268 0.05005639 
#> source: Bachmann et al. (2010) 
#> 
#> 
#> $girdle
#> 
#>  Test of girdle symmetry (large-sample)
#> 
#> statistic = 316, df = 2, p-value < 2.2e-16
#> critical value (95% confidence level) = 5.9915
#> null hypothesis rejected at the 95% confidence level: yes
#> further statistics:
#>    lambda1    lambda2    lambda3 
#> 0.89831094 0.05163268 0.05005639 
#> source: Bachmann et al. (2010) 
#> 
#> 

# elongated cluster
x <- rbingham_eig(200, c(20, 5, 1), "Line")
rotational_symmetry_test(x)$bipolar
#> 
#>  Test of bipolar symmetry (large-sample)
#> 
#> statistic = 61.917, df = 2, p-value = 3.588e-14
#> critical value (95% confidence level) = 5.9915
#> null hypothesis rejected at the 95% confidence level: yes
#> further statistics:
#>    lambda1    lambda2    lambda3 
#> 0.84101320 0.12693665 0.03205016 
#> source: Bachmann et al. (2010) 
#> 
rotational_symmetry_test(x, method = "bingham")$bipolar
#> 
#>  Test of bipolar symmetry (Bingham)
#> 
#> statistic = 109.86, df = 2, p-value < 2.2e-16
#> critical value (95% confidence level) = 5.9915
#> null hypothesis rejected at the 95% confidence level: yes
#> further statistics:
#>      lambda1      lambda2      lambda3       kappa1       kappa2       kappa3 
#>   0.84101320   0.12693665   0.03205016   0.00000000  -4.69276804 -16.27119125 
#> source: Bachmann et al. (2010) 
#> 

# orientation of faults
rotational_symmetry_test(simongomez)
#> $spherical
#> 
#>  Test of spherical symmetry (large-sample)
#> 
#> statistic = 38.909, df = 5, p-value = 2.477e-07
#> critical value (95% confidence level) = 11.07
#> null hypothesis rejected at the 95% confidence level: yes
#> further statistics:
#>    lambda1    lambda2    lambda3    lambda4 
#> 0.69370179 0.20294631 0.06744470 0.03590721 
#> source: Bachmann et al. (2010) 
#> 
#> 
#> $prolate
#> 
#>  Test of prolate symmetry (large-sample)
#> 
#> statistic = 2.5899, df = 2, p-value = 0.2739
#> critical value (95% confidence level) = 5.9915
#> null hypothesis rejected at the 95% confidence level: no
#> further statistics:
#>    lambda1    lambda2    lambda3    lambda4 
#> 0.69370179 0.20294631 0.06744470 0.03590721 
#> source: Bachmann et al. (2010) 
#> 
#> 
#> $oblate
#> 
#>  Test of oblate symmetry (large-sample)
#> 
#> statistic = 12.686, df = 2, p-value = 0.001759
#> critical value (95% confidence level) = 5.9915
#> null hypothesis rejected at the 95% confidence level: yes
#> further statistics:
#>    lambda1    lambda2    lambda3    lambda4 
#> 0.69370179 0.20294631 0.06744470 0.03590721 
#> source: Bachmann et al. (2010) 
#> 
#> 
```
