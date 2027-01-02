# Spherical Density Estimation

Density of axes or directed data on a regular grid in the equal-area
projection.

## Usage

``` r
# S3 method for class 'spherical'
density(x, ...)

density_calc(
  x,
  FUN = exponential_kamb,
  n = 128L,
  sigma = 3,
  weights = NULL,
  upper.hem = NULL,
  radius = NULL,
  kamb = NULL,
  vmf_hw = NULL,
  vmf_optimal = c("cross", "rot"),
  axial = NULL,
  kernel = NULL,
  halfwidth = NULL
)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates.

- ...:

  arguments passed to `density_calc()`

- FUN:

  Counting method. One of
  [`exponential_kamb()`](https://tobiste.github.io/structr/reference/density-funs.md)
  (the default for `kamb = TRUE`),
  [`linear_inverse_kamb()`](https://tobiste.github.io/structr/reference/density-funs.md),
  [`square_inverse_kamb()`](https://tobiste.github.io/structr/reference/density-funs.md),
  [`kamb_count()`](https://tobiste.github.io/structr/reference/density-funs.md),
  and
  [`schmidt_count()`](https://tobiste.github.io/structr/reference/density-funs.md).

- n:

  integer. Number of grid points in each direction.

- sigma:

  numeric. Only for Kamb's methods. Smoothing factor: the expected count
  of a uniform distribution, in standard deviations. Higher values give
  a larger counting circle, and thus more smoothing.

- weights:

  (optional) numeric vector of length of `nrow(x)`. Only their relative
  size matters.

- upper.hem:

  logical. Whether the projection is shown for upper hemisphere (`TRUE`)
  or lower hemisphere (`FALSE`). Defaults to
  `getOption("structr.upper.hem")`.

- radius:

  numeric. Radius of circle. Defaults to `getOption("structr.radius")`.

- kamb:

  logical. Whether to use a counting method, i.e. Kamb or Schmidt
  (`TRUE`), or a kernel density estimate (`FALSE`). If `NULL` (the
  default), it is `TRUE` if `FUN` or `sigma` is given, and `FALSE`
  otherwise.

- vmf_hw:

  numeric. Only for `kernel = "vmf"`. Kernel bandwidth in degrees, i.e.
  \\1 / \sqrt{\kappa}\\ in radians.

- vmf_optimal:

  character. Only for kernel density estimates. How to find the
  bandwidth if `vmf_hw` or `halfwidth` is `NULL`: by cross-validation
  (`"cross"`) or with a rule of thumb for a single cluster (`"rot"`).

- axial:

  logical. Whether `x` are axes (`TRUE`), so that a direction and its
  opposite are the same, or directed data (`FALSE`). If `NULL` (the
  default), `"Ray"` and `"Vec3"` objects are directed, and all other
  objects are axes. The density of directed data is only given for the
  lower (or upper) hemisphere, as set by `upper.hem`.

- kernel:

  character. The kernel of the density estimate: `"vmf"` for von
  Mises-Fisher (the default), or `"poussin"` for de la Vallée Poussin
  (Schaeben 1997).

- halfwidth:

  numeric. Only for `kernel = "poussin"`. Full width of the kernel at
  half of its maximum, in degrees (\\b\\ in Schaeben 1997). If `NULL`
  (the default), it is found with the method in `vmf_optimal`.

## Value

Object of class `"sph_density"`: a list with the grid coordinates `x`
and `y` and the matrix `density` (`NA` outside the net). The units are
multiples of the uniform density, except for Kamb's methods, see
[`exponential_kamb()`](https://tobiste.github.io/structr/reference/density-funs.md).
For `kernel = "poussin"`, the list also contains the `halfwidth` in
degrees.

## Details

By default, the density is a kernel density estimate with the von
Mises-Fisher kernel and a bandwidth found by cross-validation. The
counting methods are used if `FUN` or `sigma` is given, or with
`kamb = TRUE`.

All methods sum up a function of the angle \\\eta\\ between a grid point
and each of the \\n\\ observations. For axes, \\\eta \le 90^\circ\\ is
the angle to the closer end of the axis. The methods differ in the shape
of the function, its width, and the units. The width has by far the
largest effect. For weighted data, the counts are weighted, and \\n\\ is
the effective sample size.

### Schmidt counting

`FUN = schmidt_count` counts the observations within a circle with 1% of
the area of the hemisphere (of the sphere for directed data):
\$\$\frac{1}{0.01 n} \sum\_{i=1}^{n} I(\cos \eta_i \ge 1 - 0.01)\$\$
where \\I\\ is 1 if the condition is true, and 0 otherwise (0.02 instead
of 0.01 in the condition for directed data). The units are multiples of
the uniform density, i.e. percent of the observations per 1% area. The
circle does not depend on \\n\\, so that small samples give isolated
spots. The density has steps, as observations are either inside or
outside (Schaeben 1984, p. 148).

### Kamb's method

The area of the counting circle depends on \\n\\. Under a uniform
distribution, the count in a circle with the area fraction \\p\\ has the
expected value \\n p\\ and the standard deviation \\s = \sqrt{n p (1 -
p)}\\. Kamb (1959) chooses the area so that \\n p = k s\\, where \\k\\
is `sigma`: \$\$p = \frac{k^2}{n + k^2}\$\$ (Davis & Titus 2017, Section
3.5). The density is the count divided by \\s\\. Hence, a uniform
distribution has the density \\k\\, not 0 or 1. `FUN = kamb_count` is
this method without smoothing. `linear_inverse_kamb` and
`square_inverse_kamb` give less weight to observations close to the edge
of the circle.

`FUN = exponential_kamb` (the default for `kamb = TRUE`) has no circle,
but the weights \$\$\exp(f (\cos \eta - 1)), \quad f = 2 (1 + n /
k^2)\$\$ (\\f = 1 + n / k^2\\ for directed data). This is a von
Mises-Fisher kernel with the concentration \\\kappa = f\\: the density
divided by `sigma` is the von Mises-Fisher density for `vmf_hw` = \\1 /
\sqrt{f}\\ (in degrees). For axes, it only counts the closer end, which
makes a difference for very small samples.

The width of Kamb's methods only depends on \\n\\ and `sigma`, not on
how clustered the data are. They smooth small samples strongly, which
blunts and widens clusters, and large samples weakly.

### Von Mises-Fisher kernel

`kernel = "vmf"` is the mean of von Mises-Fisher densities centered at
the observations (e.g. Schaeben 1984, p. 148; Jupp & Mardia 1989,
Section 10). In multiples of the uniform density, the kernel is
\$\$\frac{\kappa}{\sinh \kappa} \exp(\kappa \cos \eta)\$\$ For axes, it
is the mean of the kernels at both ends of the axis:
\$\$\frac{\kappa}{\sinh \kappa} \cosh(\kappa \cos \eta)\$\$ The
concentration \\\kappa\\ follows from the bandwidth \\h\\ (`vmf_hw`, in
radians): \$\$\kappa = 1 / h^2\$\$ For small \\h\\, the kernel is close
to a normal distribution with the standard deviation \\h\\ in each
direction.

### De la Vallée Poussin kernel

`kernel = "poussin"`, in multiples of the uniform density, is
\$\$(\kappa + 1) \cos^{2 \kappa}(\eta / 2)\$\$ (Schaeben 1997, eq. 24).
For axes, it is the mean of the kernels at both ends of the axis. The
concentration \\\kappa\\ follows from the halfwidth \\b\\ (eq. 23):
\$\$\kappa = \frac{\ln(1/2)}{2 \ln \cos(b / 4)}\$\$ The shape is close
to that of a von Mises-Fisher kernel with the concentration \\\kappa /
2\\, but it drops to 0 at the opposite direction. This relation is used
for `vmf_optimal = "rot"`. Note that MTEX calls \\b / 2\\ the halfwidth.

### Bandwidth of the kernels

`vmf_optimal = "cross"` maximizes the likelihood of each observation
under the density of all others. It adapts to clusters and girdles. As
its time increases with \\n^2\\, samples of more than 2000 observations
use 1000 evenly spaced rows, and the bandwidth is multiplied by \\(1000
/ n)^{1/6}\\, the rate at which the optimal bandwidth decreases
(García-Portugués 2013). `"rot"` is fast, but assumes a single cluster.
It smooths girdles and several clusters too much. A single observation
gets the bandwidth of Kamb's method, as nothing can be estimated from
it.

## References

Davis, J. R., & Titus, S. J. (2017). Modern methods of analysis for
three-dimensional orientational data. Journal of Structural Geology, 96,
65-89.
[doi:10.1016/j.jsg.2017.01.002](https://doi.org/10.1016/j.jsg.2017.01.002)

García-Portugués, E. (2013). Exact risk improvement of bandwidth
selectors for kernel density estimation with directional data.
Electronic Journal of Statistics, 7, 1655-1685.
[doi:10.1214/13-EJS821](https://doi.org/10.1214/13-EJS821)

Hall, P., Watson, G. S., & Cabrera, J. (1987). Kernel density estimation
with spherical data. Biometrika, 74(4), 751-762.
[doi:10.1093/biomet/74.4.751](https://doi.org/10.1093/biomet/74.4.751)

Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
directional statistics, 1975-1988. International Statistical Review,
57(3), 261-294.

Kamb, W. B. (1959). Ice Petrofabric Observations from Blue Glacier,
Washington, in Relation to Theory and Experiment. Journal of Geophysical
Research, 54(11).

Schaeben, H. (1997). A simple standard orientation density function: The
hyperspherical de la Vallée Poussin kernel. Physica Status Solidi (B),
200(2), 367-376.
[doi:10.1002/1521-3951(199704)200:2\<367::AID-PSSB367\>3.0.CO;2-I](https://doi.org/10.1002/1521-3951%28199704%29200%3A2%3C367%3A%3AAID-PSSB367%3E3.0.CO%3B2-I)

Vollmer, F. W. (1995). C program for automatic contouring of spherical
orientation data using a modified Kamb method. Computers & Geosciences,
21(1), 31–49.
[doi:10.1016/0098-3004(94)00058-3](https://doi.org/10.1016/0098-3004%2894%2900058-3)

## See also

Other density:
[`density-funs`](https://tobiste.github.io/structr/reference/density-funs.md),
[`stereo_contour`](https://tobiste.github.io/structr/reference/stereo_contour.md)

## Examples

``` r
set.seed(20250411)
test <- rfb(100, mu = Line(120, 10), k = 5, A = diag(c(-1, 0, 1)))

# Von Mises-Fisher Kernel density with weights
density(x = test, n = 100, weights = runif(100))
#> $x
#>   [1] -1.00000000 -0.97979798 -0.95959596 -0.93939394 -0.91919192 -0.89898990
#>   [7] -0.87878788 -0.85858586 -0.83838384 -0.81818182 -0.79797980 -0.77777778
#>  [13] -0.75757576 -0.73737374 -0.71717172 -0.69696970 -0.67676768 -0.65656566
#>  [19] -0.63636364 -0.61616162 -0.59595960 -0.57575758 -0.55555556 -0.53535354
#>  [25] -0.51515152 -0.49494949 -0.47474747 -0.45454545 -0.43434343 -0.41414141
#>  [31] -0.39393939 -0.37373737 -0.35353535 -0.33333333 -0.31313131 -0.29292929
#>  [37] -0.27272727 -0.25252525 -0.23232323 -0.21212121 -0.19191919 -0.17171717
#>  [43] -0.15151515 -0.13131313 -0.11111111 -0.09090909 -0.07070707 -0.05050505
#>  [49] -0.03030303 -0.01010101  0.01010101  0.03030303  0.05050505  0.07070707
#>  [55]  0.09090909  0.11111111  0.13131313  0.15151515  0.17171717  0.19191919
#>  [61]  0.21212121  0.23232323  0.25252525  0.27272727  0.29292929  0.31313131
#>  [67]  0.33333333  0.35353535  0.37373737  0.39393939  0.41414141  0.43434343
#>  [73]  0.45454545  0.47474747  0.49494949  0.51515152  0.53535354  0.55555556
#>  [79]  0.57575758  0.59595960  0.61616162  0.63636364  0.65656566  0.67676768
#>  [85]  0.69696970  0.71717172  0.73737374  0.75757576  0.77777778  0.79797980
#>  [91]  0.81818182  0.83838384  0.85858586  0.87878788  0.89898990  0.91919192
#>  [97]  0.93939394  0.95959596  0.97979798  1.00000000
#> 
#> $y
#>   [1] -1.00000000 -0.97979798 -0.95959596 -0.93939394 -0.91919192 -0.89898990
#>   [7] -0.87878788 -0.85858586 -0.83838384 -0.81818182 -0.79797980 -0.77777778
#>  [13] -0.75757576 -0.73737374 -0.71717172 -0.69696970 -0.67676768 -0.65656566
#>  [19] -0.63636364 -0.61616162 -0.59595960 -0.57575758 -0.55555556 -0.53535354
#>  [25] -0.51515152 -0.49494949 -0.47474747 -0.45454545 -0.43434343 -0.41414141
#>  [31] -0.39393939 -0.37373737 -0.35353535 -0.33333333 -0.31313131 -0.29292929
#>  [37] -0.27272727 -0.25252525 -0.23232323 -0.21212121 -0.19191919 -0.17171717
#>  [43] -0.15151515 -0.13131313 -0.11111111 -0.09090909 -0.07070707 -0.05050505
#>  [49] -0.03030303 -0.01010101  0.01010101  0.03030303  0.05050505  0.07070707
#>  [55]  0.09090909  0.11111111  0.13131313  0.15151515  0.17171717  0.19191919
#>  [61]  0.21212121  0.23232323  0.25252525  0.27272727  0.29292929  0.31313131
#>  [67]  0.33333333  0.35353535  0.37373737  0.39393939  0.41414141  0.43434343
#>  [73]  0.45454545  0.47474747  0.49494949  0.51515152  0.53535354  0.55555556
#>  [79]  0.57575758  0.59595960  0.61616162  0.63636364  0.65656566  0.67676768
#>  [85]  0.69696970  0.71717172  0.73737374  0.75757576  0.77777778  0.79797980
#>  [91]  0.81818182  0.83838384  0.85858586  0.87878788  0.89898990  0.91919192
#>  [97]  0.93939394  0.95959596  0.97979798  1.00000000
#> 
#> $density
#>        [,1]      [,2]      [,3]      [,4]      [,5]      [,6]      [,7]
#>   [1,]   NA        NA        NA        NA        NA        NA        NA
#>   [2,]   NA        NA        NA        NA        NA        NA        NA
#>   [3,]   NA        NA        NA        NA        NA        NA        NA
#>   [4,]   NA        NA        NA        NA        NA        NA        NA
#>   [5,]   NA        NA        NA        NA        NA        NA        NA
#>   [6,]   NA        NA        NA        NA        NA        NA        NA
#>   [7,]   NA        NA        NA        NA        NA        NA        NA
#>   [8,]   NA        NA        NA        NA        NA        NA        NA
#>   [9,]   NA        NA        NA        NA        NA        NA        NA
#>  [10,]   NA        NA        NA        NA        NA        NA        NA
#>  [11,]   NA        NA        NA        NA        NA        NA        NA
#>  [12,]   NA        NA        NA        NA        NA        NA        NA
#>  [13,]   NA        NA        NA        NA        NA        NA        NA
#>  [14,]   NA        NA        NA        NA        NA        NA        NA
#>  [15,]   NA        NA        NA        NA        NA        NA        NA
#>  [16,]   NA        NA        NA        NA        NA        NA        NA
#>  [17,]   NA        NA        NA        NA        NA        NA        NA
#>  [18,]   NA        NA        NA        NA        NA        NA        NA
#>  [19,]   NA        NA        NA        NA        NA        NA        NA
#>  [20,]   NA        NA        NA        NA        NA        NA        NA
#>  [21,]   NA        NA        NA        NA        NA        NA        NA
#>  [22,]   NA        NA        NA        NA        NA        NA        NA
#>  [23,]   NA        NA        NA        NA        NA        NA        NA
#>  [24,]   NA        NA        NA        NA        NA        NA        NA
#>  [25,]   NA        NA        NA        NA        NA        NA        NA
#>  [26,]   NA        NA        NA        NA        NA        NA        NA
#>  [27,]   NA        NA        NA        NA        NA        NA 0.6881684
#>  [28,]   NA        NA        NA        NA        NA        NA 0.7006602
#>  [29,]   NA        NA        NA        NA        NA 0.7087670 0.7145795
#>  [30,]   NA        NA        NA        NA        NA 0.7243295 0.7300958
#>  [31,]   NA        NA        NA        NA        NA 0.7416003 0.7473541
#>  [32,]   NA        NA        NA        NA 0.7508475 0.7607114 0.7664803
#>  [33,]   NA        NA        NA        NA 0.7716639 0.7817787 0.7875865
#>  [34,]   NA        NA        NA 0.7801085 0.7945210 0.8049085 0.8107788
#>  [35,]   NA        NA        NA 0.8046073 0.8195242 0.8302050 0.8361635
#>  [36,]   NA        NA        NA 0.8313392 0.8467804 0.8577768 0.8638554
#>  [37,]   NA        NA 0.8403449 0.8604168 0.8764042 0.8877447 0.8939839
#>  [38,]   NA        NA 0.8711090 0.8919624 0.9085244 0.9202468 0.9266997
#>  [39,]   NA        NA 0.9044451 0.9261134 0.9432887 0.9554441 0.9621785
#>  [40,]   NA        NA 0.9404969 0.9630256 0.9808677 0.9935235 1.0006249
#>  [41,]   NA 0.9516690 0.9794247 1.0028758 1.0214565 1.0346997 1.0422732
#>  [42,]   NA 0.9924397 1.0214055 1.0458620 1.0652749 1.0792143 1.0873868
#>  [43,]   NA 1.0363539 1.0666321 1.0922017 1.1125654 1.1273340 1.1362553
#>  [44,]   NA 1.0835891 1.1153101 1.1421285 1.1635888 1.1793458 1.1891891
#>  [45,]   NA 1.1343267 1.1676521 1.1958860 1.2186184 1.2355501 1.2465132
#>  [46,]   NA 1.1887454 1.2238714 1.2537208 1.2779318 1.2962528 1.3085576
#>  [47,]   NA 1.2470135 1.2841729 1.3158728 1.3418013 1.3617545 1.3756475
#>  [48,]   NA 1.3092788 1.3487431 1.3825647 1.4104822 1.4323395 1.4480909
#>  [49,]   NA 1.3756589 1.4177385 1.4539898 1.4842012 1.5082626 1.5261660
#>  [50,]   NA 1.4462290 1.4912740 1.5302994 1.5631422 1.5897361 1.6101074
#>  [51,]   NA 1.5210104 1.5694096 1.6115899 1.6474336 1.6769153 1.7000926
#>  [52,]   NA 1.5999590 1.6521385 1.6978891 1.7371340 1.7698851 1.7962273
#>  [53,]   NA 1.6829534 1.7393745 1.7891434 1.8322194 1.8686465 1.8985328
#>  [54,]   NA 1.7697847 1.8309406 1.8852062 1.9325705 1.9731037 2.0069325
#>  [55,]   NA 1.8601476 1.9265593 1.9858270 2.0379615 2.0830530 2.1212407
#>  [56,]   NA 1.9536325 2.0258440 2.0906423 2.1480508 2.1981722 2.2411526
#>  [57,]   NA 2.0497206 2.1282930 2.1991686 2.2623732 2.3180134 2.3662358
#>  [58,]   NA 2.1477814 2.2332857 2.3107981 2.3803347 2.4419970 2.4959246
#>  [59,]   NA 2.2470725 2.3400820 2.4247965 2.5012101 2.5694084 2.6295162
#>  [60,]   NA 2.3467432 2.4478243 2.5403050 2.6241436 2.6993980 2.7661698
#>  [61,]   NA        NA 2.5555433 2.6563445 2.7481521 2.8309842 2.9049093
#>  [62,]   NA        NA 2.6621672 2.7718238 2.8721328 2.9630592 3.0446277
#>  [63,]   NA        NA 2.7665345 2.8855514 2.9948738 3.0943989 3.1840967
#>  [64,]   NA        NA 2.8674104 2.9962509 3.1150680 3.2236761 3.3219782
#>  [65,]   NA        NA        NA 3.1025800 3.2313317 3.3494773 3.4568398
#>  [66,]   NA        NA        NA 3.2031529 3.3422252 3.4703227 3.5871742
#>  [67,]   NA        NA        NA 3.2965657 3.4462783 3.5846899 3.7114211
#>  [68,]   NA        NA        NA        NA 3.5420170 3.6910405 3.8279927
#>  [69,]   NA        NA        NA        NA 3.6279943 3.7878494 3.9353021
#>  [70,]   NA        NA        NA        NA        NA 3.8736363 4.0317936
#>  [71,]   NA        NA        NA        NA        NA 3.9469985 4.1159755
#>  [72,]   NA        NA        NA        NA        NA 4.0066448 4.1864532
#>  [73,]   NA        NA        NA        NA        NA        NA 4.2419638
#>  [74,]   NA        NA        NA        NA        NA        NA 4.2814088
#>  [75,]   NA        NA        NA        NA        NA        NA        NA
#>  [76,]   NA        NA        NA        NA        NA        NA        NA
#>  [77,]   NA        NA        NA        NA        NA        NA        NA
#>  [78,]   NA        NA        NA        NA        NA        NA        NA
#>  [79,]   NA        NA        NA        NA        NA        NA        NA
#>  [80,]   NA        NA        NA        NA        NA        NA        NA
#>  [81,]   NA        NA        NA        NA        NA        NA        NA
#>  [82,]   NA        NA        NA        NA        NA        NA        NA
#>  [83,]   NA        NA        NA        NA        NA        NA        NA
#>  [84,]   NA        NA        NA        NA        NA        NA        NA
#>  [85,]   NA        NA        NA        NA        NA        NA        NA
#>  [86,]   NA        NA        NA        NA        NA        NA        NA
#>  [87,]   NA        NA        NA        NA        NA        NA        NA
#>  [88,]   NA        NA        NA        NA        NA        NA        NA
#>  [89,]   NA        NA        NA        NA        NA        NA        NA
#>  [90,]   NA        NA        NA        NA        NA        NA        NA
#>  [91,]   NA        NA        NA        NA        NA        NA        NA
#>  [92,]   NA        NA        NA        NA        NA        NA        NA
#>  [93,]   NA        NA        NA        NA        NA        NA        NA
#>  [94,]   NA        NA        NA        NA        NA        NA        NA
#>  [95,]   NA        NA        NA        NA        NA        NA        NA
#>  [96,]   NA        NA        NA        NA        NA        NA        NA
#>  [97,]   NA        NA        NA        NA        NA        NA        NA
#>  [98,]   NA        NA        NA        NA        NA        NA        NA
#>  [99,]   NA        NA        NA        NA        NA        NA        NA
#> [100,]   NA        NA        NA        NA        NA        NA        NA
#>             [,8]      [,9]     [,10]     [,11]     [,12]     [,13]     [,14]
#>   [1,]        NA        NA        NA        NA        NA        NA        NA
#>   [2,]        NA        NA        NA        NA        NA        NA        NA
#>   [3,]        NA        NA        NA        NA        NA        NA        NA
#>   [4,]        NA        NA        NA        NA        NA        NA        NA
#>   [5,]        NA        NA        NA        NA        NA        NA        NA
#>   [6,]        NA        NA        NA        NA        NA        NA        NA
#>   [7,]        NA        NA        NA        NA        NA        NA        NA
#>   [8,]        NA        NA        NA        NA        NA        NA        NA
#>   [9,]        NA        NA        NA        NA        NA        NA        NA
#>  [10,]        NA        NA        NA        NA        NA        NA        NA
#>  [11,]        NA        NA        NA        NA        NA        NA        NA
#>  [12,]        NA        NA        NA        NA        NA        NA        NA
#>  [13,]        NA        NA        NA        NA        NA        NA        NA
#>  [14,]        NA        NA        NA        NA        NA        NA        NA
#>  [15,]        NA        NA        NA        NA        NA        NA        NA
#>  [16,]        NA        NA        NA        NA        NA        NA        NA
#>  [17,]        NA        NA        NA        NA        NA        NA        NA
#>  [18,]        NA        NA        NA        NA        NA        NA 0.5962330
#>  [19,]        NA        NA        NA        NA        NA 0.6103497 0.5993791
#>  [20,]        NA        NA        NA        NA 0.6231877 0.6140905 0.6017414
#>  [21,]        NA        NA        NA 0.6347239 0.6277231 0.6173439 0.6036372
#>  [22,]        NA        NA        NA 0.6402237 0.6320647 0.6204269 0.6053891
#>  [23,]        NA        NA 0.6515093 0.6458130 0.6365234 0.6236542 0.6073165
#>  [24,]        NA 0.6614707 0.6584612 0.6517909 0.6414000 0.6273297 0.6097276
#>  [25,]        NA 0.6698527 0.6660518 0.6584400 0.6469786 0.6317407 0.6129132
#>  [26,] 0.6798133 0.6790979 0.6745424 0.6660214 0.6535220 0.6371530 0.6171427
#>  [27,] 0.6907065 0.6894455 0.6841697 0.6747718 0.6612690 0.6438086 0.6226617
#>  [28,] 0.7028774 0.7011075 0.6951439 0.6849023 0.6704335 0.6519252 0.6296920
#>  [29,] 0.7165152 0.7142693 0.7076498 0.6965996 0.6812059 0.6616980 0.6384341
#>  [30,] 0.7317831 0.7290917 0.7218490 0.7100286 0.6937561 0.6733030 0.6490703
#>  [31,] 0.7488220 0.7457151 0.7378845 0.7253373 0.7082387 0.6869024 0.6617706
#>  [32,] 0.7677557 0.7642648 0.7558861 0.7426623 0.7247987 0.7026502 0.6766980
#>  [33,] 0.7886969 0.7848574 0.7759772 0.7621358 0.7435783 0.7206991 0.6940161
#>  [34,] 0.8117546 0.8076085 0.7982823 0.7838928 0.7647241 0.7412077 0.7138947
#>  [35,] 0.8370415 0.8326395 0.8229337 0.8080781 0.7883939 0.7643468 0.7365170
#>  [36,] 0.8646810 0.8600852 0.8500792 0.8348534 0.8147634 0.7903054 0.7620844
#>  [37,] 0.8948144 0.8901002 0.8798880 0.8644026 0.8440311 0.8192957 0.7908211
#>  [38,] 0.9276061 0.9228644 0.9125556 0.8969369 0.8764227 0.8515566 0.8229773
#>  [39,] 0.9632483 0.9585866 0.9483076 0.9326974 0.9121935 0.8873555 0.8588301
#>  [40,] 1.0019635 0.9975072 0.9874010 0.9719566 0.9516294 0.9269890 0.8986839
#>  [41,] 1.0440056 1.0398983 1.0301249 1.0150178 0.9950454 0.9707809 0.9428683
#>  [42,] 1.0896582 1.0860621 1.0767972 1.0622125 1.0427830 1.0190794 0.9917344
#>  [43,] 1.1392316 1.1363271 1.1277619 1.1138960 1.0952055 1.0722519 1.0456499
#>  [44,] 1.1930574 1.1910425 1.1833817 1.1704411 1.1526914 1.1306785 1.1049927
#>  [45,] 1.2514811 1.2505704 1.2440312 1.2322303 1.2156268 1.1947446 1.1701432
#>  [46,] 1.3148530 1.3152767 1.3100872 1.2996463 1.2843958 1.2648312 1.2414754
#>  [47,] 1.3835177 1.3855204 1.3819180 1.3730618 1.3593704 1.3413056 1.3193477
#>  [48,] 1.4578017 1.4616414 1.4598712 1.4528272 1.4408994 1.4245101 1.4040926
#>  [49,] 1.5380012 1.5439479 1.5442620 1.5392593 1.5292964 1.5147514 1.4960062
#>  [50,] 1.6243677 1.6327029 1.6353593 1.6326281 1.6248279 1.6122888 1.5953377
#>  [51,] 1.7170949 1.7281107 1.7333729 1.7331439 1.7277010 1.7173229 1.7022786
#>  [52,] 1.8163043 1.8303032 1.8384400 1.8409453 1.8380519 1.8299845 1.8169524
#>  [53,] 1.9220321 1.9393270 1.9506131 1.9560866 1.9559337 1.9503235 1.9394046
#>  [54,] 2.0342166 2.0551307 2.0698475 2.0785267 2.0813063 2.0782991 2.0695931
#>  [55,] 2.1526867 2.1775540 2.1959906 2.2081180 2.2140256 2.2137702 2.2073794
#>  [56,] 2.2771515 2.3063177 2.3287721 2.3445977 2.3538354 2.3564866 2.3525205
#>  [57,] 2.4071926 2.4410153 2.4677964 2.4875799 2.5003593 2.5060823 2.5046624
#>  [58,] 2.5422575 2.5811068 2.6125355 2.6365489 2.6530945 2.6620692 2.6633336
#>  [59,] 2.6816557 2.7259147 2.7623254 2.7908554 2.8114081 2.8238327 2.8279412
#>  [60,] 2.8245576 2.8746220 2.9163638 2.9497137 2.9745338 2.9906292 2.9977674
#>  [61,] 2.9699956 3.0262735 3.0737108 3.1122025 3.1415721 3.1615848 3.1719688
#>  [62,] 3.1168693 3.1797794 3.2332918 3.2772666 3.3114919 3.3356973 3.3495766
#>  [63,] 3.2639525 3.3339221 3.3939035 3.4437227 3.4831350 3.5118389 3.5294992
#>  [64,] 3.4099047 3.4873665 3.5542230 3.6102667 3.6552227 3.6887624 3.7105274
#>  [65,] 3.5532851 3.6386725 3.7128196 3.7754848 3.8263655 3.8651099 3.8913409
#>  [66,] 3.6925705 3.7863116 3.8681694 3.9378672 3.9950755 4.0394229 4.0705185
#>  [67,] 3.8261758 3.9286866 4.0186740 4.0958241 4.1597812 4.2101566 4.2465495
#>  [68,] 3.9524786 4.0641536 4.1626808 4.2477056 4.3188452 4.3756955 4.4178487
#>  [69,] 4.0698456 4.1910478 4.2985071 4.3918232 4.4705848 4.5343722 4.5827729
#>  [70,] 4.1766621 4.3077114 4.4244662 4.5264752 4.6132947 4.6844885 4.7396403
#>  [71,] 4.2713638 4.4125236 4.5388966 4.6499730 4.7452722 4.8243390 4.8867523
#>  [72,] 4.3524696 4.5039330 4.6401922 4.7606706 4.8648447 4.9522362 5.0224168
#>  [73,] 4.4186152 4.5804903 4.7268344 4.8569953 4.9703989 5.0665382 5.1449742
#>  [74,] 4.4685874 4.6408823 4.7974255 4.9374794 5.0604110 5.1656777 5.2528244
#>  [75,] 4.5013562 4.6839648 4.8507212 5.0007928 5.1334786 5.2481924 5.3444558
#>  [76,]        NA 4.7087948 4.8856636 5.0457756 5.1883527 5.3127558 5.4184755
#>  [77,]        NA 4.7146591 4.9014114 5.0714695 5.2239688 5.3582087 5.4736397
#>  [78,]        NA        NA 4.8973679 5.0771467 5.2394779 5.3835901 5.5088847
#>  [79,]        NA        NA        NA 5.0623364 5.2342741 5.3881667 5.5233571
#>  [80,]        NA        NA        NA 5.0268457 5.2080192 5.3714593 5.5164427
#>  [81,]        NA        NA        NA        NA 5.1606615 5.3332661 5.4877916
#>  [82,]        NA        NA        NA        NA        NA 5.2736790 5.4373402
#>  [83,]        NA        NA        NA        NA        NA        NA 5.3653257
#>  [84,]        NA        NA        NA        NA        NA        NA        NA
#>  [85,]        NA        NA        NA        NA        NA        NA        NA
#>  [86,]        NA        NA        NA        NA        NA        NA        NA
#>  [87,]        NA        NA        NA        NA        NA        NA        NA
#>  [88,]        NA        NA        NA        NA        NA        NA        NA
#>  [89,]        NA        NA        NA        NA        NA        NA        NA
#>  [90,]        NA        NA        NA        NA        NA        NA        NA
#>  [91,]        NA        NA        NA        NA        NA        NA        NA
#>  [92,]        NA        NA        NA        NA        NA        NA        NA
#>  [93,]        NA        NA        NA        NA        NA        NA        NA
#>  [94,]        NA        NA        NA        NA        NA        NA        NA
#>  [95,]        NA        NA        NA        NA        NA        NA        NA
#>  [96,]        NA        NA        NA        NA        NA        NA        NA
#>  [97,]        NA        NA        NA        NA        NA        NA        NA
#>  [98,]        NA        NA        NA        NA        NA        NA        NA
#>  [99,]        NA        NA        NA        NA        NA        NA        NA
#> [100,]        NA        NA        NA        NA        NA        NA        NA
#>            [,15]     [,16]     [,17]     [,18]     [,19]     [,20]     [,21]
#>   [1,]        NA        NA        NA        NA        NA        NA        NA
#>   [2,]        NA        NA        NA        NA        NA        NA        NA
#>   [3,]        NA        NA        NA        NA        NA        NA        NA
#>   [4,]        NA        NA        NA        NA        NA        NA        NA
#>   [5,]        NA        NA        NA        NA        NA        NA        NA
#>   [6,]        NA        NA        NA        NA        NA        NA        NA
#>   [7,]        NA        NA        NA        NA        NA        NA        NA
#>   [8,]        NA        NA        NA        NA        NA        NA        NA
#>   [9,]        NA        NA        NA        NA        NA        NA        NA
#>  [10,]        NA        NA        NA        NA        NA        NA        NA
#>  [11,]        NA        NA        NA        NA        NA        NA 0.4617056
#>  [12,]        NA        NA        NA        NA        NA 0.4846334 0.4664969
#>  [13,]        NA        NA        NA        NA 0.5064055 0.4887013 0.4690696
#>  [14,]        NA        NA        NA 0.5269435 0.5098575 0.4906386 0.4695495
#>  [15,]        NA        NA 0.5462033 0.5299279 0.5113143 0.4906147 0.4681216
#>  [16,]        NA 0.5641688 0.5489028 0.5310963 0.5109851 0.4888532 0.4650233
#>  [17,] 0.5808419 0.5667919 0.5500044 0.5306930 0.5091273 0.4856239 0.4605352
#>  [18,] 0.5836126 0.5680672 0.5497812 0.5290029 0.5060367 0.4812323 0.4549708
#>  [19,] 0.5853099 0.5682900 0.5485388 0.5263411 0.5020374 0.4760093 0.4486647
#>  [20,] 0.5862436 0.5677789 0.5466043 0.5230427 0.4974701 0.4702991 0.4419620
#>  [21,] 0.5867380 0.5668655 0.5443162 0.5194515 0.4926821 0.4644495 0.4352079
#>  [22,] 0.5871220 0.5658848 0.5420144 0.5159105 0.4880171 0.4588024 0.4287399
#>  [23,] 0.5877201 0.5651657 0.5400311 0.5127533 0.4838076 0.4536868 0.4228807
#>  [24,] 0.5888446 0.5650239 0.5386839 0.5102974 0.4803691 0.4494134 0.4179338
#>  [25,] 0.5907899 0.5657565 0.5382710 0.5088402 0.4779959 0.4462716 0.4141818
#>  [26,] 0.5938284 0.5676381 0.5390678 0.5086564 0.4769601 0.4445288 0.4118853
#>  [27,] 0.5982091 0.5709202 0.5413271 0.5099983 0.4775118 0.4444312 0.4112850
#>  [28,] 0.6041579 0.5758317 0.5452797 0.5130972 0.4798812 0.4462062 0.4126040
#>  [29,] 0.6118799 0.5825819 0.5511379 0.5181671 0.4842824 0.4500664 0.4160519
#>  [30,] 0.6215638 0.5913649 0.5591000 0.5254090 0.4909178 0.4562143 0.4218294
#>  [31,] 0.6333867 0.6023645 0.5693553 0.5350164 0.4999834 0.4648465 0.4301326
#>  [32,] 0.6475207 0.6157606 0.5820902 0.5471808 0.5116742 0.4761598 0.4411581
#>  [33,] 0.6641390 0.6317350 0.5974941 0.5620972 0.5261887 0.4903547 0.4551066
#>  [34,] 0.6834223 0.6504779 0.6157645 0.5799689 0.5437344 0.5076402 0.4721866
#>  [35,] 0.7055646 0.6721927 0.6371125 0.6010122 0.5645305 0.5282366 0.4926171
#>  [36,] 0.7307782 0.6971005 0.6617660 0.6254595 0.5888112 0.5523775 0.5166292
#>  [37,] 0.7592975 0.7254437 0.6899725 0.6535612 0.6168273 0.5803113 0.5444663
#>  [38,] 0.7913815 0.7574874 0.7220008 0.6855866 0.6488460 0.6123008 0.5763842
#>  [39,] 0.8273144 0.7935202 0.7581407 0.7218239 0.6851510 0.6486222 0.6126493
#>  [40,] 0.8674055 0.8338529 0.7987016 0.7625779 0.7260395 0.6895627 0.6535366
#>  [41,] 0.9119866 0.8788162 0.8440097 0.8081674 0.7718201 0.7354181 0.6993267
#>  [42,] 0.9614081 0.9287568 0.8944044 0.8589213 0.8228086 0.7864886 0.7503024
#>  [43,] 1.0160346 0.9840319 0.9502328 0.9151738 0.8793233 0.8430747 0.8067444
#>  [44,] 1.0762378 1.0450039 1.0118444 0.9772585 0.9416802 0.9054725 0.8689280
#>  [45,] 1.1423893 1.1120323 1.0795838 1.0455029 1.0101871 0.9739691 0.9371180
#>  [46,] 1.2148525 1.1854666 1.1537840 1.1202211 1.0851381 1.0488371 1.0115650
#>  [47,] 1.2939737 1.2656380 1.2347587 1.2017078 1.1668073 1.1303295 1.0925010
#>  [48,] 1.3800720 1.3528502 1.3227942 1.2902306 1.2554431 1.2186753 1.1801356
#>  [49,] 1.4734307 1.4473709 1.4181418 1.3860234 1.3512619 1.3140736 1.2746518
#>  [50,] 1.5742862 1.5494230 1.5210095 1.4892794 1.4544424 1.4166896 1.3762019
#>  [51,] 1.6828195 1.6591756 1.6315544 1.6001442 1.5651195 1.5266490 1.4849041
#>  [52,] 1.7991458 1.7767353 1.7498750 1.7187090 1.6833787 1.6440332 1.6008385
#>  [53,] 1.9233054 1.9021376 1.8760033 1.8450038 1.8092502 1.7688750 1.7240422
#>  [54,] 2.0552552 2.0353397 2.0098979 1.9789910 1.9427028 1.9011524 1.8545060
#>  [55,] 2.1948605 2.1762118 2.1514367 2.1205591 2.0836385 2.0407844 1.9921688
#>  [56,] 2.3418869 2.3245309 2.3004108 2.2695165 2.2318866 2.1876250 2.1369130
#>  [57,] 2.4959946 2.4799741 2.4565179 2.4255853 2.3871981 2.3414577 2.2885585
#>  [58,] 2.6567317 2.6421130 2.6193569 2.5883963 2.5492398 2.5019900 2.4468578
#>  [59,] 2.8235306 2.8104091 2.7884231 2.7574833 2.7175891 2.6688476 2.6114890
#>  [60,] 2.9957037 2.9842100 2.9631041 2.9322792 2.8917290 2.8415688 2.7820504
#>  [61,] 3.1724427 3.1627472 3.1426770 3.1121120 3.0710441 3.0195995 2.9580541
#>  [62,] 3.3528175 3.3451353 3.3263066 3.2962023 3.2548164 3.2022887 3.1389207
#>  [63,] 3.5357787 3.5303726 3.5130448 3.4836619 3.4422233 3.3888846 3.3239741
#>  [64,] 3.7201608 3.7173437 3.7018326 3.6734940 3.6323358 3.5785319 3.5124377
#>  [65,] 3.9046881 3.9048241 3.8915027 3.8645946 3.8241196 3.7702707 3.7034312
#>  [66,] 4.0879833 4.0914867 4.0807849 4.0557568 4.0164362 3.9630370 3.8959694
#>  [67,] 4.2685773 4.2759110 4.2683136 4.2456756 4.2080474 4.1556642 4.0889627
#>  [68,] 4.4449225 4.4565940 4.4526368 4.4329561 4.3976207 4.3468878 4.2812188
#>  [69,] 4.6154079 4.6319637 4.6322280 4.6161232 4.5837380 4.5353512 4.4714477
#>  [70,] 4.7783762 4.8003948 4.8055000 4.7936337 4.7649052 4.7196142 4.6582671
#>  [71,] 4.9321442 4.9602266 4.9708213 4.9638906 4.9395646 4.8981635 4.8402121
#>  [72,] 5.0750239 5.1097827 5.1265334 5.1252589 5.1061098 5.0694250 5.0157451
#>  [73,] 5.2053468 5.2473935 5.2709720 5.2760849 5.2629022 5.2317793 5.1832697
#>  [74,] 5.3214895 5.3714197 5.4024884 5.4147159 5.4082895 5.3835786 5.3411457
#>  [75,] 5.4219006 5.4802783 5.5194740 5.5395232 5.5406272 5.5231661 5.4877074
#>  [76,] 5.5051299 5.5724694 5.6203863 5.6489264 5.6583013 5.6488979 5.6212841
#>  [77,] 5.5698581 5.6466059 5.7037762 5.7414200 5.7597540 5.7591671 5.7402229
#>  [78,] 5.6149270 5.7014426 5.7683178 5.8156021 5.8435115 5.8524310 5.8429150
#>  [79,] 5.6393707 5.7359075 5.8128387 5.8702044 5.9082133 5.9272405 5.9278250
#>  [80,] 5.6424453 5.7491324 5.8363511 5.9041240 5.9526446 5.9822715 5.9935222
#>  [81,] 5.6236567 5.7404829 5.8380838 5.9164560 5.9757698 6.0163599 6.0387160
#>  [82,] 5.5827860 5.7095860 5.8175120 5.9065257 5.9767659 6.0285364 6.0622924
#>  [83,] 5.5199089 5.6563546 5.7743853 5.8739196 5.9550574 6.0180637 6.0633531
#>  [84,] 5.4354084 5.5810056 5.7087510 5.8185136 5.9103469 5.9844709 6.0412534
#>  [85,]        NA 5.4840698 5.6209705 5.7404944 5.8426433 5.9275862 5.9956391
#>  [86,]        NA        NA 5.5117262 5.6403743 5.7522821 5.8475635 5.9264786
#>  [87,]        NA        NA        NA 5.5189938 5.6399359 5.7448998 5.8340872
#>  [88,]        NA        NA        NA        NA 5.5066124 5.6204413 5.7191408
#>  [89,]        NA        NA        NA        NA        NA 5.4753742 5.5826750
#>  [90,]        NA        NA        NA        NA        NA        NA 5.4260667
#>  [91,]        NA        NA        NA        NA        NA        NA        NA
#>  [92,]        NA        NA        NA        NA        NA        NA        NA
#>  [93,]        NA        NA        NA        NA        NA        NA        NA
#>  [94,]        NA        NA        NA        NA        NA        NA        NA
#>  [95,]        NA        NA        NA        NA        NA        NA        NA
#>  [96,]        NA        NA        NA        NA        NA        NA        NA
#>  [97,]        NA        NA        NA        NA        NA        NA        NA
#>  [98,]        NA        NA        NA        NA        NA        NA        NA
#>  [99,]        NA        NA        NA        NA        NA        NA        NA
#> [100,]        NA        NA        NA        NA        NA        NA        NA
#>            [,22]     [,23]     [,24]     [,25]     [,26]     [,27]     [,28]
#>   [1,]        NA        NA        NA        NA        NA        NA        NA
#>   [2,]        NA        NA        NA        NA        NA        NA        NA
#>   [3,]        NA        NA        NA        NA        NA        NA        NA
#>   [4,]        NA        NA        NA        NA        NA        NA        NA
#>   [5,]        NA        NA        NA        NA        NA        NA        NA
#>   [6,]        NA        NA        NA        NA        NA        NA        NA
#>   [7,]        NA        NA        NA        NA        NA 0.3250992 0.3060191
#>   [8,]        NA        NA        NA        NA 0.3501355 0.3303314 0.3100561
#>   [9,]        NA        NA 0.3945130 0.3749963 0.3545947 0.3335674 0.3121724
#>  [10,]        NA 0.4192724 0.3994780 0.3786183 0.3569657 0.3347946 0.3123748
#>  [11,] 0.4433169 0.4234051 0.4022382 0.3800990 0.3572769 0.3340600 0.3107273
#>  [12,] 0.4466368 0.4253232 0.4028467 0.3795098 0.3556174 0.3314688 0.3073487
#>  [13,] 0.4477790 0.4251246 0.4014191 0.3769828 0.3521340 0.3271794 0.3024066
#>  [14,] 0.4468861 0.4229684 0.3981295 0.3727053 0.3470239 0.3213966 0.2961097
#>  [15,] 0.4441583 0.4190683 0.3932031 0.3669111 0.3405269 0.3143623 0.2886993
#>  [16,] 0.4398453 0.4136841 0.3869070 0.3598713 0.3329146 0.3063458 0.2804389
#>  [17,] 0.4342364 0.4071113 0.3795392 0.3518835 0.3244808 0.2976338 0.2716055
#>  [18,] 0.4276499 0.3996696 0.3714182 0.3432610 0.3155308 0.2885210 0.2624809
#>  [19,] 0.4204216 0.3916926 0.3628718 0.3343234 0.3063730 0.2793019 0.2533438
#>  [20,] 0.4128938 0.3835171 0.3542284 0.3253875 0.2973104 0.2702640 0.2444645
#>  [21,] 0.4054068 0.3754751 0.3458088 0.3167609 0.2886352 0.2616826 0.2361004
#>  [22,] 0.3982903 0.3678863 0.3379204 0.3087365 0.2806244 0.2538174 0.2284932
#>  [23,] 0.3918583 0.3610535 0.3308530 0.3015894 0.2735371 0.2469108 0.2218680
#>  [24,] 0.3864053 0.3552600 0.3248768 0.2955757 0.2676140 0.2411877 0.2164337
#>  [25,] 0.3822046 0.3507683 0.3202424 0.2909324 0.2630784 0.2368566 0.2123839
#>  [26,] 0.3795086 0.3478211 0.3171812 0.2878792 0.2601371 0.2341116 0.2098996
#>  [27,] 0.3785507 0.3466434 0.3159088 0.2866211 0.2589840 0.2331349 0.2091511
#>  [28,] 0.3795485 0.3474455 0.3166274 0.2873514 0.2598028 0.2341001 0.2103018
#>  [29,] 0.3827071 0.3504272 0.3195297 0.2902552 0.2627703 0.2371749 0.2135100
#>  [30,] 0.3882240 0.3557813 0.3248033 0.2955131 0.2680595 0.2425244 0.2189320
#>  [31,] 0.3962933 0.3636981 0.3326334 0.3033046 0.2758429 0.2503131 0.2267243
#>  [32,] 0.4071095 0.3743692 0.3432068 0.3138105 0.2862943 0.2607073 0.2370443
#>  [33,] 0.4208718 0.3879902 0.3567143 0.3272153 0.2995910 0.2738757 0.2500519
#>  [34,] 0.4377865 0.4047633 0.3733524 0.3437086 0.3159141 0.2899904 0.2659093
#>  [35,] 0.4580692 0.4248989 0.3933248 0.3634855 0.3354495 0.3092267 0.2847806
#>  [36,] 0.4819460 0.4486162 0.4168419 0.3867466 0.3583865 0.3317621 0.3068309
#>  [37,] 0.5096534 0.4761430 0.4441210 0.4136974 0.3849176 0.3577754 0.3322248
#>  [38,] 0.5414379 0.5077146 0.4753847 0.4445463 0.4152366 0.3874448 0.3611249
#>  [39,] 0.5775541 0.5435719 0.5108590 0.4795033 0.4495364 0.4209465 0.3936903
#>  [40,] 0.6182627 0.5839596 0.5507711 0.5187776 0.4880079 0.4584524 0.4300746
#>  [41,] 0.6638274 0.6291231 0.5953473 0.5625755 0.5308373 0.5001290 0.4704250
#>  [42,] 0.7145117 0.6793057 0.6448099 0.6110983 0.5782048 0.5461357 0.5148810
#>  [43,] 0.7705758 0.7347459 0.6993754 0.6645401 0.6302827 0.5966243 0.5635746
#>  [44,] 0.8322726 0.7956740 0.7592513 0.7230864 0.6872351 0.6517380 0.6166298
#>  [45,] 0.8998445 0.8623098 0.8246352 0.7869129 0.7492169 0.7116124 0.6741643
#>  [46,] 0.9735199 0.9348598 0.8957121 0.8561844 0.8163738 0.7763755 0.7362900
#>  [47,] 1.0535100 1.0135147 0.9726536 0.9310544 0.8888426 0.8461493 0.8031159
#>  [48,] 1.1400056 1.0984480 1.0556167 1.0116649 0.9667523 0.9210511 0.8747494
#>  [49,] 1.2331743 1.1898132 1.1447427 1.0981466 1.0502245 1.0011954 0.9512996
#>  [50,] 1.3331578 1.2877427 1.2401562 1.1906184 1.1393743 1.0866952 1.0328792
#>  [51,] 1.4400684 1.3923451 1.3419643 1.2891878 1.2343111 1.1776637 1.1196064
#>  [52,] 1.5539866 1.5037036 1.4502552 1.3939498 1.3351388 1.2742149 1.2116066
#>  [53,] 1.6749572 1.6218731 1.5650960 1.5049857 1.4419548 1.3764635 1.3090128
#>  [54,] 1.8029860 1.7468772 1.6865303 1.6223616 1.5548487 1.4845239 1.4119649
#>  [55,] 1.9380352 1.8787041 1.8145752 1.7461247 1.6738996 1.5985081 1.5206074
#>  [56,] 2.0800188 2.0173025 1.9492162 1.8762997 1.7991725 1.7185214 1.6350864
#>  [57,] 2.2287971 2.1625760 2.0904027 2.0128834 1.9307124 1.8446578 1.7555438
#>  [58,] 2.3841708 2.3143769 2.2380410 2.1558379 2.0685383 1.9769927 1.8821107
#>  [59,] 2.5458747 2.4724996 2.3919879 2.3050837 2.2126349 2.1155748 2.0148990
#>  [60,] 2.7135708 2.6366733 2.5520420 2.4604904 2.3629436 2.2604168 2.1539907
#>  [61,] 2.8868416 2.8065542 2.7179358 2.6218682 2.5193524 2.4114842 2.2994272
#>  [62,] 3.0651836 2.9817180 2.8893263 2.7889574 2.6816854 2.5686839 2.4511966
#>  [63,] 3.2480005 3.1616520 3.0657872 2.9614191 2.8496915 2.7318520 2.6092205
#>  [64,] 3.4345987 3.3457486 3.2467996 3.1388247 3.0230332 2.9007417 2.7733409
#>  [65,] 3.6241817 3.5332990 3.4317449 3.3206476 3.2012764 3.0750108 2.9433062
#>  [66,] 3.8158478 3.7234884 3.6198979 3.5062542 3.3838800 3.2542105 3.1187591
#>  [67,] 4.0085882 3.9153925 3.8104218 3.6948972 3.5701872 3.4377751 3.2992237
#>  [68,] 4.2012874 4.1079761 4.0023647 3.8857101 3.7594185 3.6250127 3.4840954
#>  [69,] 4.3927256 4.3000933 4.1946577 4.0777036 3.9506661 3.8150978 3.6726317
#>  [70,] 4.5815828 4.4904901 4.3861158 4.2697643 4.1428904 4.0070661 3.8639447
#>  [71,] 4.7664461 4.6778091 4.5754404 4.4606555 4.3349189 4.1998119 4.0569965
#>  [72,] 4.9458182 4.8605965 4.7612247 4.6490203 4.5254478 4.3920866 4.2505966
#>  [73,] 5.1181290 5.0373121 4.9419615 4.8333880 4.7130459 4.5825022 4.4434027
#>  [74,] 5.2817494 5.2063412 5.1160538 5.0121826 4.8961620 4.7695356 4.6339241
#>  [75,] 5.4350080 5.3660096 5.2818279 5.1837348 5.0731348 4.9515379 4.8205284
#>  [76,] 5.5762098 5.5146014 5.4375505 5.3462969 5.2422069 5.1267465 5.0014528
#>  [77,] 5.7036589 5.6503803 5.5814479 5.4980622 5.4015423 5.2933012 5.1748190
#>  [78,] 5.8156833 5.7716136 5.7117302 5.6371870 5.5492483 5.4492656 5.3386528
#>  [79,] 5.9106634 5.8766009 5.8266187 5.7618182 5.6834019 5.5926524 5.4909092
#>  [80,] 5.9870644 5.9637051 5.9243775 5.8701247 5.8020815 5.7214549 5.6295033
#>  [81,] 6.0434711 6.0313892 6.0033502 5.9603341 5.9034032 5.8336837 5.7523470
#>  [82,] 6.0786267 6.0782550 6.0619998 6.0307739 5.9855633 5.9274094 5.8573923
#>  [83,] 6.0914727 6.1030855 6.0989528 6.0799171 6.0468851 6.0008107 5.9426799
#>  [84,] 6.0811908 6.1048894 6.1130462 6.1064312 6.0858698 6.0522274 6.0063943
#>  [85,] 6.0472434 6.0829451 6.1033749 6.1092288 6.1012507 6.0802169 6.0469225
#>  [86,] 5.9894105 6.0368428 6.0693383 6.0875188 6.0920471 6.0836120 6.0629149
#>  [87,] 5.9078209 5.9665210 6.0106821 6.0408528 6.0576167 6.0615775 6.0533461
#>  [88,] 5.8029729 5.8722945 5.9275333 5.9691664 5.9977017 6.0136616 6.0175714
#>  [89,] 5.6757417 5.7548695 5.8204219 5.8728084 5.9124651 5.9398389 5.9553751
#>  [90,] 5.5273691 5.6153418 5.6902883 5.7525552 5.8025128 5.8405390 5.8670069
#>  [91,]        NA 5.4551757 5.5384694 5.6096057 5.6688962 5.7166577 5.7531994
#>  [92,]        NA        NA 5.3666635 5.4455542 5.5130930 5.5695447 5.6151647
#>  [93,]        NA        NA        NA        NA 5.3369619 5.4009670 5.4545647
#>  [94,]        NA        NA        NA        NA        NA 5.2130443 5.2734541
#>  [95,]        NA        NA        NA        NA        NA        NA        NA
#>  [96,]        NA        NA        NA        NA        NA        NA        NA
#>  [97,]        NA        NA        NA        NA        NA        NA        NA
#>  [98,]        NA        NA        NA        NA        NA        NA        NA
#>  [99,]        NA        NA        NA        NA        NA        NA        NA
#> [100,]        NA        NA        NA        NA        NA        NA        NA
#>            [,29]     [,30]     [,31]     [,32]     [,33]     [,34]      [,35]
#>   [1,]        NA        NA        NA        NA        NA        NA         NA
#>   [2,]        NA        NA        NA        NA        NA        NA         NA
#>   [3,]        NA        NA        NA        NA        NA        NA         NA
#>   [4,]        NA        NA        NA        NA        NA 0.1866319 0.17124451
#>   [5,]        NA        NA        NA 0.2233630 0.2062988 0.1896407 0.17352025
#>   [6,] 0.2818663 0.2634172 0.2449650 0.2266976 0.2087864 0.1913828 0.17461724
#>   [7,] 0.2866084 0.2670880 0.2476668 0.2285374 0.2098724 0.1918224 0.17451407
#>   [8,] 0.2895495 0.2690411 0.2487453 0.2288567 0.2095473 0.1909637 0.17322647
#>   [9,] 0.2906596 0.2692652 0.2482063 0.2276767 0.2078447 0.1888506 0.17080641
#>  [10,] 0.2899638 0.2678015 0.2461047 0.2250637 0.2048398 0.1855645 0.16733916
#>  [11,] 0.2875411 0.2647415 0.2425420 0.2211259 0.2006452 0.1812198 0.16293877
#>  [12,] 0.2835210 0.2602227 0.2376604 0.2160079 0.1954051 0.1759585 0.15774259
#>  [13,] 0.2780770 0.2544215 0.2316368 0.2098842 0.1892892 0.1699432 0.15190517
#>  [14,] 0.2714192 0.2475461 0.2246746 0.2029510 0.1824850 0.1633512 0.14559223
#>  [15,] 0.2637846 0.2398269 0.2169952 0.1954191 0.1751909 0.1563676 0.13897493
#>  [16,] 0.2554287 0.2315087 0.2088309 0.1875068 0.1676100 0.1491798 0.13222488
#>  [17,] 0.2466163 0.2228424 0.2004172 0.1794329 0.1599444 0.1419727 0.12550999
#>  [18,] 0.2376140 0.2140781 0.1919867 0.1714123 0.1523906 0.1349249 0.11899136
#>  [19,] 0.2286837 0.2054595 0.1837644 0.1636511 0.1451362 0.1282060 0.11282124
#>  [20,] 0.2200774 0.1972198 0.1759646 0.1563445 0.1383581 0.1219750 0.10714186
#>  [21,] 0.2120336 0.1895788 0.1687881 0.1496753 0.1322211 0.1163800 0.10208527
#>  [22,] 0.2047760 0.1827416 0.1624223 0.1438130 0.1268783 0.1115581 0.09777385
#>  [23,] 0.1985123 0.1768988 0.1570406 0.1389152 0.1224716 0.1076367 0.09432134
#>  [24,] 0.1934350 0.1722270 0.1528043 0.1351281 0.1191331 0.1047347 0.09183434
#>  [25,] 0.1897232 0.1688908 0.1498641 0.1325889 0.1169874 0.1029645 0.09041388
#>  [26,] 0.1875446 0.1670449 0.1483619 0.1314276 0.1161527 0.1024334 0.09015705
#>  [27,] 0.1870578 0.1668365 0.1484336 0.1317690 0.1167434 0.1032457 0.09115851
#>  [28,] 0.1884157 0.1684078 0.1502111 0.1337347 0.1188713 0.1055039 0.09351171
#>  [29,] 0.1917670 0.1718979 0.1538239 0.1374449 0.1226472 0.1093096 0.09730971
#>  [30,] 0.1972592 0.1774450 0.1594008 0.1430193 0.1281816 0.1147646 0.10264565
#>  [31,] 0.2050396 0.1851875 0.1670712 0.1505776 0.1355854 0.1219707 0.10961273
#>  [32,] 0.2152570 0.1952648 0.1769647 0.1602403 0.1449694 0.1310297 0.11830381
#>  [33,] 0.2280616 0.2078173 0.1892119 0.1721278 0.1564442 0.1420425 0.12881056
#>  [34,] 0.2436052 0.2229859 0.2039429 0.1863597 0.1701190 0.1551081 0.14122247
#>  [35,] 0.2620404 0.2409117 0.2212870 0.2030535 0.1861002 0.1703224 0.15562549
#>  [36,] 0.2835193 0.2617339 0.2413708 0.2223237 0.2044905 0.1877771 0.17210084
#>  [37,] 0.3081926 0.2855890 0.2643170 0.2442799 0.2253870 0.2075578 0.19072372
#>  [38,] 0.3362072 0.3126088 0.2902430 0.2690255 0.2488806 0.2297434 0.21156247
#>  [39,] 0.3677053 0.3429194 0.3192593 0.2966570 0.2750543 0.2544053 0.23467803
#>  [40,] 0.4028230 0.3766398 0.3514692 0.3272629 0.3039835 0.2816073 0.26012400
#>  [41,] 0.4416887 0.4138812 0.3869680 0.3609239 0.3357363 0.3114060 0.28794740
#>  [42,] 0.4844235 0.4547473 0.4258433 0.3977137 0.3703736 0.3438519 0.31819015
#>  [43,] 0.5311407 0.4993344 0.4681765 0.4377001 0.4079521 0.3789921 0.35089146
#>  [44,] 0.5819469 0.5477332 0.5140439 0.4809476 0.4485258 0.4168724 0.38609089
#>  [45,] 0.6369432 0.6000304 0.5635201 0.5275198 0.4921500 0.4575415 0.42383234
#>  [46,] 0.6962277 0.6563119 0.6166803 0.5774839 0.5388854 0.5010553 0.46416860
#>  [47,] 0.7598977 0.7166654 0.6736048 0.6309143 0.5888020 0.5474814 0.50716642
#>  [48,] 0.8280529 0.7811846 0.7343827 0.6878971 0.6419848 0.5969047 0.55291190
#>  [49,] 0.9007986 0.8499724 0.7991162 0.7485352 0.6985384 0.6494327 0.60151588
#>  [50,] 0.9782484 0.9231448 0.8679249 0.8129525 0.7585918 0.7051999 0.65311913
#>  [51,] 1.0605270 1.0008340 0.9409488 0.8812977 0.8223026 0.7643728 0.70789695
#>  [52,] 1.1477721 1.0831904 1.0183518 0.9537476 0.8898603 0.8271535 0.76606290
#>  [53,] 1.2401354 1.1703846 1.1003227 1.0305092 0.9614891 0.8937817 0.82787136
#>  [54,] 1.3377822 1.2626068 1.1870761 1.1118200 1.0374477 0.9645361 0.89361855
#>  [55,] 1.4408895 1.3600658 1.2788508 1.1979469 1.1180294 1.0397332 0.96364191
#>  [56,] 1.5496430 1.4629852 1.3759067 1.2891836 1.2035583 1.1197249 1.03831744
#>  [57,] 1.6642315 1.5715988 1.4785196 1.3858450 1.2943850 1.2048934 1.11805498
#>  [58,] 1.7848401 1.6861430 1.5869745 1.4882605 1.3908793 1.2956444 1.20329131
#>  [59,] 1.9116412 1.8068482 1.7015557 1.5967647 1.4934209 1.3923977 1.29448103
#>  [60,] 2.0447842 1.9339279 1.8225367 1.7116859 1.6023883 1.4955760 1.39208531
#>  [61,] 2.1843838 2.0675660 1.9501668 1.8333337 1.7181453 1.6055917 1.49655868
#>  [62,] 2.3305063 2.2079037 2.0846571 1.9619839 1.8410268 1.7228320 1.60833398
#>  [63,] 2.4831562 2.3550244 2.2261652 2.0978631 1.9713218 1.8476423 1.72780583
#>  [64,] 2.6422613 2.5089383 2.3747791 2.2411314 2.1092570 1.9803086 1.85531288
#>  [65,] 2.8076584 2.6695669 2.5305006 2.3918658 2.2549782 2.1210394 1.99111927
#>  [66,] 2.9790792 2.8367277 2.6932290 2.5500424 2.4085328 2.2699472 2.13539562
#>  [67,] 3.1561362 3.0101189 2.8627448 2.7155194 2.5698517 2.4270295 2.28820000
#>  [68,] 3.3383110 3.1893064 3.0386948 2.8880211 2.7387321 2.5921513 2.44945937
#>  [69,] 3.5249432 3.3737107 3.2205785 3.0671229 2.9148215 2.7650278 2.61895177
#>  [70,] 3.7152217 3.5625966 3.4077356 3.2522374 3.0976027 2.9452089 2.79628979
#>  [71,] 3.9081776 3.7550650 3.5993363 3.4426032 3.2863814 3.1320648 2.98090578
#>  [72,] 4.1026804 3.9500466 3.7943736 3.6372761 3.4802756 3.3247751 3.17203902
#>  [73,] 4.2974364 4.1462990 3.9916584 3.8351219 3.6782075 3.5223187 3.36872555
#>  [74,] 4.4909907 4.3424068 4.1898183 4.0348143 3.8788992 3.7234688 3.56979084
#>  [75,] 4.6817324 4.5367851 4.3872991 4.2348343 4.0808715 3.9267895 3.77384610
#>  [76,] 4.8679040 4.7276876 4.5823715 4.4334757 4.2824471 4.1306381 3.97928851
#>  [77,] 5.0476149 4.9132184 4.7731416 4.6288539 4.4817582 4.3331711 4.18430619
#>  [78,] 5.2188605 5.0913497 4.9575670 4.8189208 4.6767601 4.5323564 4.38688852
#>  [79,] 5.3795455 5.2599451 5.1334790 5.0014854 4.8652501 4.7259907 4.58484263
#>  [80,] 5.5275151 5.4167884 5.2986109 5.1742416 5.0448946 4.9117249 4.77581671
#>  [81,] 5.6605908 5.5596207 5.4506337 5.3348026 5.2132618 5.0870963 4.95733104
#>  [82,] 5.7766139 5.6861827 5.5871992 5.4807436 5.3678643 5.2495691 5.12681715
#>  [83,] 5.8734958 5.7942660 5.7059905 5.6096521 5.5062082 5.3965836 5.28166561
#>  [84,] 5.9492734 5.8817694 5.8047795 5.7191861 5.6258514 5.5256134 5.41928233
#>  [85,] 6.0021703 5.9467618 5.8814908 5.8071380 5.7244687 5.6342304 5.53715289
#>  [86,] 6.0306603 5.9875483 5.9342702 5.8715055 5.7999220 5.7201759 5.63291368
#>  [87,] 6.0335322 6.0027378 5.9615545 5.9105632 5.8503354 5.7814362 5.70442790
#>  [88,] 6.0099506 5.9913082 5.9621411 5.9229353 5.8741694 5.8163191 5.74986354
#>  [89,] 5.9595099 5.9526658 5.9352512 5.9076632 5.8702921 5.8235283 5.76776980
#>  [90,] 5.8822769 5.8866932 5.8805838 5.8642640 5.8380428 5.8022304 5.75714749
#>  [91,] 5.7788156 5.7937814 5.7983537 5.7927752 5.7772814 5.7521095 5.71750830
#>  [92,] 5.6501911 5.6748408 5.6893101 5.6937794 5.6884203 5.6734050 5.64891788
#>  [93,] 5.4979482 5.5312875 5.5547302 5.5684056 5.5724318 5.5669265 5.55201738
#>  [94,] 5.3240609 5.3650006 5.3963839 5.4183012 5.4308294 5.4340417 5.42801897
#>  [95,] 5.1308544 5.1782502 5.2164693 5.2455758 5.2656174 5.2766346 5.27867214
#>  [96,]        NA        NA        NA 5.0527128 5.0792109 5.0970331 5.10619905
#>  [97,]        NA        NA        NA        NA        NA 4.8979067 4.91320006
#>  [98,]        NA        NA        NA        NA        NA        NA         NA
#>  [99,]        NA        NA        NA        NA        NA        NA         NA
#> [100,]        NA        NA        NA        NA        NA        NA         NA
#>             [,36]      [,37]      [,38]      [,39]      [,40]      [,41]
#>   [1,]         NA         NA         NA         NA         NA         NA
#>   [2,]         NA         NA         NA         NA         NA 0.09187955
#>   [3,]         NA 0.14017460 0.12725708 0.11503769 0.10355934 0.09284901
#>   [4,] 0.15641207 0.14222808 0.12876681 0.11608359 0.10421580 0.09318415
#>   [5,] 0.15804850 0.14331571 0.12939128 0.11632452 0.10414593 0.09286879
#>   [6,] 0.15859727 0.14340794 0.12911206 0.11575138 0.10334822 0.09190744
#>   [7,] 0.15804940 0.14250624 0.12793909 0.11438071 0.10184413 0.09032500
#>   [8,] 0.15642999 0.14064296 0.12590999 0.11225365 0.09967677 0.08816518
#>   [9,] 0.15379672 0.13787939 0.12308787 0.10943350 0.09690833 0.08548803
#>  [10,] 0.15023657 0.13430239 0.11955781 0.10600233 0.09361685 0.08236683
#>  [11,] 0.14586134 0.13001990 0.11542267 0.10205695 0.08989246 0.07888466
#>  [12,] 0.14080233 0.12515597 0.11079839 0.09770467 0.08583354 0.07513094
#>  [13,] 0.13520471 0.11984561 0.10580939 0.09305911 0.08154306 0.07119824
#>  [14,] 0.12922206 0.11422989 0.10058415 0.08823642 0.07712519 0.06717937
#>  [15,] 0.12301125 0.10845145 0.09525141 0.08335192 0.07268255 0.06316505
#>  [16,] 0.11672817 0.10265087 0.08993701 0.07851754 0.06831407 0.05924216
#>  [17,] 0.11052422 0.09696369 0.08476155 0.07383989 0.06411339 0.05549252
#>  [18,] 0.10454379 0.09151849 0.07983879 0.06941902 0.06016806 0.05199230
#>  [19,] 0.09892264 0.08643562 0.07527482 0.06534796 0.05655920 0.04881188
#>  [20,] 0.09378723 0.08182690 0.07116798 0.06171273 0.05336169 0.04601616
#>  [21,] 0.08925479 0.07779582 0.06760920 0.05859287 0.05064479 0.04366520
#>  [22,] 0.08543392 0.07443835 0.06468289 0.05606230 0.04847299 0.04181505
#>  [23,] 0.08242577 0.07184405 0.06246804 0.05419041 0.04690704 0.04051869
#>  [24,] 0.08032545 0.07009744 0.06103948 0.05304325 0.04600501 0.03982704
#>  [25,] 0.07922349 0.06927937 0.06046918 0.05268463 0.04582333 0.03978985
#>  [26,] 0.07920736 0.06946835 0.06082734 0.05317715 0.04641763 0.04045643
#>  [27,] 0.08036274 0.07074164 0.06218341 0.05458302 0.04784346 0.04187623
#>  [28,] 0.08277451 0.07317611 0.06460671 0.05696454 0.05015664 0.04409912
#>  [29,] 0.08652748 0.07684867 0.06816678 0.06038436 0.05341342 0.04717547
#>  [30,] 0.09170656 0.08183644 0.07293338 0.06490533 0.05767026 0.05115588
#>  [31,] 0.09839665 0.08821644 0.07897609 0.07059013 0.06298347 0.05609081
#>  [32,] 0.10668211 0.09606500 0.08636372 0.07750059 0.06940846 0.06202987
#>  [33,] 0.11664588 0.10545683 0.09516336 0.08569678 0.07699895 0.06902105
#>  [34,] 0.12836841 0.11646400 0.10543937 0.09523609 0.08580604 0.07710992
#>  [35,] 0.14192639 0.12915471 0.11725226 0.10617215 0.09587732 0.08633883
#>  [36,] 0.15739160 0.14359221 0.13065769 0.11855398 0.10725610 0.09674622
#>  [37,] 0.17482978 0.15983383 0.14570568 0.13242531 0.11998084 0.10836628
#>  [38,] 0.19429988 0.17793041 0.16244012 0.14782429 0.13408501 0.12122884
#>  [39,] 0.21585378 0.19792609 0.18089880 0.16478359 0.14959740 0.13535983
#>  [40,] 0.23953647 0.21985880 0.20111399 0.18333119 0.16654291 0.15078224
#>  [41,] 0.26538708 0.24376137 0.22311376 0.20349181 0.18494415 0.16751766
#>  [42,] 0.29344056 0.26966344 0.24692399 0.22528897 0.20482358 0.18558857
#>  [43,] 0.32373021 0.29759414 0.27257118 0.24874794 0.22620643 0.20502124
#>  [44,] 0.35629105 0.32758555 0.30008600 0.27389930 0.24912436 0.22584929
#>  [45,] 0.39116389 0.35967697 0.32950760 0.30078327 0.27361962 0.24811789
#>  [46,] 0.42840007 0.39391968 0.36088843 0.32945448 0.29974991 0.27188838
#>  [47,] 0.46806665 0.43038224 0.39429954 0.35998726 0.32759343 0.29724330
#>  [48,] 0.51025197 0.46915606 0.42983610 0.39248108 0.35725428 0.32429155
#>  [49,] 0.55507109 0.51036092 0.46762293 0.42706597 0.38886773 0.35317350
#>  [50,] 0.60267108 0.55415027 0.50781976 0.46390770 0.42260525 0.38406589
#>  [51,] 0.65323571 0.60071589 0.55062585 0.50321235 0.45867899 0.41718608
#>  [52,] 0.70698929 0.65029183 0.59628388 0.54523008 0.49734539 0.45279560
#>  [53,] 0.76419922 0.70315698 0.64508257 0.59025777 0.53890779 0.49120260
#>  [54,] 0.82517726 0.75963634 0.69735793 0.63864019 0.58371757 0.53276294
#>  [55,] 0.89027883 0.82010050 0.75349282 0.69076967 0.63217380 0.57787983
#>  [56,] 0.95990061 0.88496323 0.81391464 0.74708381 0.68472102 0.62700170
#>  [57,] 1.03447585 0.95467701 0.87909093 0.80806125 0.74184514 0.68061814
#>  [58,] 1.11446764 1.02972639 0.94952296 0.87421536 0.80406730 0.73925399
#>  [59,] 1.20035987 1.11061912 1.02573701 0.94608579 0.87193565 0.80346130
#>  [60,] 1.29264616 1.19787524 1.10827362 1.02422795 0.94601505 0.87380934
#>  [61,] 1.39181665 1.29201402 1.19767484 1.10920049 1.02687486 0.95087273
#>  [62,] 1.49834305 1.39353916 1.29446958 1.20155090 1.11507495 1.03521776
#>  [63,] 1.61266210 1.50292235 1.39915733 1.30179961 1.21114999 1.12738713
#>  [64,] 1.73515777 1.62058550 1.51219063 1.41042261 1.31559256 1.22788347
#>  [65,] 1.86614255 1.74688206 1.63395648 1.52783316 1.42883512 1.33715173
#>  [66,] 2.00583825 1.88207773 1.76475715 1.65436278 1.55123137 1.45556096
#>  [67,] 2.15435664 2.02633099 1.90479065 1.79024196 1.68303723 1.58338581
#>  [68,] 2.31168044 2.17967380 2.05413151 1.93558093 1.82439193 1.72078795
#>  [69,] 2.47764505 2.34199306 2.21271194 2.09035099 1.97529957 1.86779804
#>  [70,] 2.65192137 2.51301295 2.38030411 2.25436669 2.13561140 2.02429844
#>  [71,] 2.83400023 2.69227888 2.55650366 2.42726929 2.30500948 2.19000707
#>  [72,] 3.02317877 2.87914323 2.74071509 2.60851193 2.48299179 2.36446279
#>  [73,] 3.21854929 3.07275340 2.93213927 2.79734678 2.66885933 2.54701264
#>  [74,] 3.41899092 3.27204271 3.12976364 2.99281486 2.86170563 2.73680126
#>  [75,] 3.62316471 3.47572443 3.33235545 3.19373862 3.06040898 2.93276290
#>  [76,] 3.82951267 3.68228968 3.53845871 3.39871805 3.26362788 3.13361646
#>  [77,] 4.03626130 3.89000978 3.74639536 3.60613087 3.46980030 3.33786397
#>  [78,] 4.24143055 4.09694370 3.95427133 3.81413730 3.67714733 3.54379317
#>  [79,] 4.44284866 4.30095137 4.15998833 4.02069026 3.88368180 3.74948469
#>  [80,] 4.63817393 4.49971372 4.36126205 4.22355178 4.08722292 3.95282480
#>  [81,] 4.82492401 4.69076012 4.55564766 4.42031638 4.28541732 4.15152420
#>  [82,] 5.00051345 4.87150405 4.74057330 4.60844215 4.47576772 4.34314391
#>  [83,] 5.16229990 5.03928733 4.91338205 4.78529023 4.65566947 4.52512884
#>  [84,] 5.30763898 5.19143318 5.07138278 4.94817296 4.82245575 4.69484957
#>  [85,] 5.43394753 5.32530782 5.21190951 5.09441065 4.97345125 4.84965255
#>  [86,] 5.53877398 5.43838956 5.33238878 5.22139651 5.10603413 4.98691866
#>  [87,] 5.61987432 5.52834401 5.43041337 5.32666837 5.21770513 5.10412907
#>  [88,] 5.67529069 5.59310271 5.50382024 5.40798522 5.30616209 5.19893716
#>  [89,] 5.70342946 5.63094201 5.55076962 5.46340582 5.36937739 5.26924407
#>  [90,] 5.70313418 5.64055809 5.56982138 5.49136567 5.40567476 5.31327487
#>  [91,] 5.67374883 5.62113344 5.56000401 5.49074795 5.41380170 5.32965157
#>  [92,] 5.61516590 5.57238946 5.52087136 5.46094374 5.39299243 5.31745848
#>  [93,] 5.52785425 5.49462031 5.45254191 5.40189631 5.34301687 5.27629525
#>  [94,] 5.41286197 5.38870285 5.35571563 5.31412464 5.26421043 5.20631266
#>  [95,] 5.27179077 5.25607914 5.23166458 5.19872202 5.15748052 5.10822688
#>  [96,] 5.10673973 5.09870897 5.08219439 5.05732664 5.02428635 4.98330851
#>  [97,] 4.92021900 4.91899223 4.90957588 4.89206288 4.86659031 4.83334426
#>  [98,]         NA 4.71966345 4.71644844 4.70545435 4.68678116 4.66057098
#>  [99,]         NA         NA         NA         NA         NA 4.46758386
#> [100,]         NA         NA         NA         NA         NA         NA
#>             [,42]      [,43]      [,44]      [,45]      [,46]      [,47]
#>   [1,]         NA         NA         NA         NA         NA         NA
#>   [2,] 0.08227491 0.07339249 0.06522656 0.05776186 0.05097516 0.04483690
#>   [3,] 0.08291907 0.07376887 0.06538643 0.05775026 0.05083113 0.04459378
#>   [4,] 0.08299428 0.07363864 0.06509838 0.05734537 0.05034411 0.04405351
#>   [5,] 0.08249113 0.07299780 0.06436263 0.05655059 0.04951976 0.04322331
#>   [6,] 0.08141870 0.07185878 0.06319387 0.05538191 0.04837470 0.04211979
#>   [7,] 0.07980403 0.07024960 0.06162024 0.05386693 0.04693538 0.04076790
#>   [8,] 0.07769036 0.06821224 0.05968173 0.05204320 0.04523663 0.03919955
#>   [9,] 0.07513480 0.06580023 0.05742799 0.04995624 0.04331979 0.03745197
#>  [10,] 0.07220537 0.06307610 0.05491594 0.04765741 0.04123083 0.03556600
#>  [11,] 0.06897793 0.06010853 0.05220724 0.04520170 0.03901843 0.03358444
#>  [12,] 0.06553314 0.05696968 0.04936602 0.04264570 0.03673223 0.03155060
#>  [13,] 0.06195359 0.05373279 0.04645680 0.04004589 0.03442139 0.02950704
#>  [14,] 0.05832142 0.05047008 0.04354270 0.03745714 0.03213338 0.02749461
#>  [15,] 0.05471636 0.04725119 0.04068420 0.03493174 0.02991313 0.02555177
#>  [16,] 0.05121424 0.04414198 0.03793823 0.03251859 0.02780254 0.02371425
#>  [17,] 0.04788618 0.04120392 0.03535765 0.03026299 0.02584021 0.02201486
#>  [18,] 0.04479811 0.03849380 0.03299117 0.02820655 0.02406158 0.02048366
#>  [19,] 0.04201080 0.03606390 0.03088355 0.02638743 0.02249910 0.01914823
#>  [20,] 0.03958026 0.03396233 0.02907600 0.02484084 0.02118276 0.01803405
#>  [21,] 0.03755836 0.03223374 0.02760682 0.02359956 0.02014057 0.01716508
#>  [22,] 0.03599365 0.03092004 0.02651211 0.02269461 0.01939920 0.01656422
#>  [23,] 0.03493220 0.03006121 0.02582648 0.02215593 0.01898451 0.01625388
#>  [24,] 0.03441854 0.02969609 0.02558374 0.02201294 0.01892215 0.01625645
#>  [25,] 0.03449641 0.02986305 0.02581754 0.02229512 0.01923797 0.01659470
#>  [26,] 0.03520941 0.03060057 0.02656180 0.02303238 0.01995838 0.01729204
#>  [27,] 0.03660145 0.03194759 0.02785101 0.02425530 0.02111056 0.01837274
#>  [28,] 0.03871699 0.03394369 0.02972039 0.02599524 0.02272254 0.01986196
#>  [29,] 0.04160104 0.03662903 0.03220578 0.02828425 0.02482307 0.02178570
#>  [30,] 0.04529889 0.04004410 0.03534342 0.03115485 0.02744147 0.02417059
#>  [31,] 0.04985568 0.04422932 0.03916957 0.03463968 0.03060732 0.02704367
#>  [32,] 0.05531581 0.04922449 0.04371999 0.03877106 0.03435007 0.03043208
#>  [33,] 0.06172223 0.05506812 0.04902939 0.04358052 0.03869866 0.03436273
#>  [34,] 0.06911567 0.06179681 0.05513093 0.04909838 0.04368115 0.03886204
#>  [35,] 0.07753400 0.06944469 0.06205568 0.05535333 0.04932450 0.04395575
#>  [36,] 0.08701167 0.07804299 0.06983239 0.06237230 0.05565441 0.04966891
#>  [37,] 0.09757944 0.08761990 0.07848740 0.07018045 0.06269546 0.05602607
#>  [38,] 0.10926447 0.09820072 0.08804491 0.07880155 0.07047155 0.06305176
#>  [39,] 0.12209081 0.10980848 0.09852768 0.08825870 0.07900667 0.07077126
#>  [40,] 0.13608047 0.12246507 0.10995815 0.09857551 0.08832605 0.07921183
#>  [41,] 0.15125503 0.13619283 0.12236015 0.10977775 0.09845784 0.08840424
#>  [42,] 0.16763789 0.15101688 0.13576105 0.12189555 0.10943517 0.09838484
#>  [43,] 0.18525721 0.16696791 0.15019459 0.13496601 0.12129874 0.10919797
#>  [44,] 0.20414936 0.18408558 0.16570414 0.14903644 0.13409983 0.12089886
#>  [45,] 0.22436299 0.20242252 0.18234649 0.16416788 0.14790371 0.13355679
#>  [46,] 0.24596358 0.22204855 0.20019598 0.18043909 0.16279336 0.14725863
#>  [47,] 0.26903822 0.24305544 0.21934890 0.19795071 0.17887339 0.16211248
#>  [48,] 0.29370063 0.26556157 0.23992805 0.21682953 0.19627406 0.17825145
#>  [49,] 0.32009605 0.28971666 0.26208714 0.23723266 0.21515515 0.19583722
#>  [50,] 0.34840590 0.31570620 0.28601499 0.25935142 0.23570967 0.21506351
#>  [51,] 0.37885192 0.34375532 0.31193918 0.28341482 0.25816698 0.23615896
#>  [52,] 0.41169946 0.37413199 0.34012901 0.30969229 0.28279535 0.25938942
#>  [53,] 0.44725985 0.40714916 0.37089752 0.33849545 0.30990359 0.28505944
#>  [54,] 0.48589142 0.44316568 0.40460231 0.37017890 0.33984161 0.31351268
#>  [55,] 0.52799910 0.48258592 0.44164501 0.40513957 0.37299978 0.34513121
#>  [56,] 0.57403230 0.52585760 0.48246921 0.44381465 0.40980683 0.38033333
#>  [57,] 0.62448099 0.57346802 0.52755673 0.48667795 0.45072623 0.41957008
#>  [58,] 0.67986992 0.62593838 0.57742211 0.53423448 0.49625095 0.46332012
#>  [59,] 0.74075082 0.68381626 0.63260525 0.58701340 0.54689659 0.51208300
#>  [60,] 0.80769274 0.74766618 0.69366238 0.64555918 0.60319285 0.56637100
#>  [61,] 0.88127044 0.81805846 0.76115517 0.71042113 0.66567343 0.62669936
#>  [62,] 0.96205118 0.89555634 0.83563834 0.78214149 0.73486456 0.69357526
#>  [63,] 1.05057990 0.98070167 0.91764586 0.86124209 0.81127220 0.76748562
#>  [64,] 1.14736318 1.07399938 1.00767599 0.94821000 0.89536834 0.84888395
#>  [65,] 1.25285215 1.17590103 1.10617541 1.04348238 0.98757652 0.93817669
#>  [66,] 1.36742487 1.28678769 1.21352287 1.14743080 1.08825693 1.03570909
#>  [67,] 1.49136825 1.40695264 1.33001252 1.26034544 1.19769152 1.14175122
#>  [68,] 1.62486017 1.53658405 1.45583745 1.38241946 1.31606925 1.25648425
#>  [69,] 1.76795188 1.67574815 1.59107364 1.51373386 1.44347201 1.37998742
#>  [70,] 1.92055132 1.82437317 1.73566473 1.65424320 1.57986134 1.51222586
#>  [71,] 2.08240742 1.98223436 1.88940779 1.80376234 1.72506620 1.65303954
#>  [72,] 2.25309592 2.14894033 2.05194052 1.96195448 1.87877213 1.80213351
#>  [73,] 2.43200688 2.32392115 2.22272997 2.12832074 2.04051167 1.95906941
#>  [74,] 2.61833432 2.50641828 2.40106299 2.30219134 2.20965641 2.12325842
#>  [75,] 2.81106820 2.69547672 2.58603873 2.48271852 2.38541055 2.29395555
#>  [76,] 3.00898913 2.88993965 2.77656335 2.66887146 2.56680608 2.47025523
#>  [77,] 3.21066632 3.08844590 2.97134715 2.85943326 2.75269977 2.65108831
#>  [78,] 3.41445914 3.28943070 3.16890464 3.05300038 2.94177199 2.83522050
#>  [79,] 3.61852300 3.49113022 3.36755781 3.24798475 3.13252786 3.02125241
#>  [80,] 3.82082014 3.69159055 3.56544333 3.44261924 3.32330093 3.20762167
#>  [81,] 4.01913616 3.88868184 3.76052432 3.63496703 3.51226017 3.39260750
#>  [82,] 4.21110306 4.08011842 3.95060743 3.82293561 3.69742094 3.57433858
#>  [83,] 4.39422947 4.26348559 4.13336606 4.00429635 3.87666078 3.75080513
#>  [84,] 4.56593888 4.43627392 4.30637059 4.17671046 4.04774101 3.91987598
#>  [85,] 4.72361593 4.59592143 4.46712606 4.33776204 4.20833494 4.07932199
#>  [86,] 4.86466110 4.73986390 4.61311790 4.48499883 4.35606356 4.22684635
#>  [87,] 4.98655283 4.86559290 4.74186536 4.61598083 4.48853898 4.36012283
#>  [88,] 5.08691624 4.97072073 4.85098229 4.72833649 4.60341577 4.47684198
#>  [89,] 5.16359624 5.05305053 4.93824373 4.81982540 4.69844947 4.57476527
#>  [90,] 5.21473236 5.11064922 5.00165651 4.88840607 4.77156112 4.65178607
#>  [91,] 5.23883181 5.14192012 5.03953081 4.93230603 4.82090561 4.70599598
#>  [92,] 5.23483668 5.14567131 5.05054932 4.95009137 4.84494119 4.73575395
#>  [93,] 5.20218056 5.12117552 5.03382992 4.94073173 4.84249639 4.73975493
#>  [94,] 5.14082999 5.06821682 4.98897722 4.90365646 4.81283052 4.71709430
#>  [95,] 5.05130628 4.98711975 4.91611881 4.83879763 4.75568310 4.66732355
#>  [96,] 4.93468375 4.87875674 4.81592169 4.74661536 4.67130800 4.59049283
#>  [97,] 4.79256196 4.74453099 4.68958586 4.62810206 4.56048807 4.48717597
#>  [98,] 4.62701089 4.58633312 4.53881266 4.48476255 4.42452720 4.35847423
#>  [99,] 4.44049025 4.40647208 4.36574768 4.31856928 4.26521780 4.20599619
#> [100,]         NA         NA         NA         NA         NA         NA
#>             [,48]      [,49]      [,50]       [,51]       [,52]       [,53]
#>   [1,]         NA         NA         NA          NA          NA          NA
#>   [2,] 0.03931267 0.03436464 0.02995278 0.026036006 0.022573099 0.019523488
#>   [3,] 0.03899852 0.03400271 0.02956201 0.025631543 0.022166799 0.019124387
#>   [4,] 0.03842864 0.03342212 0.02898553 0.025070408 0.021629233 0.018616099
#>   [5,] 0.03761116 0.03263147 0.02823198 0.024361009 0.020968384 0.018006046
#>   [6,] 0.03656225 0.03164614 0.02731575 0.023516610 0.020196306 0.017305056
#>   [7,] 0.03530511 0.03048742 0.02625616 0.022554550 0.019328427 0.016526738
#>   [8,] 0.03386869 0.02918132 0.02507638 0.021495318 0.018382730 0.015686777
#>   [9,] 0.03228621 0.02775728 0.02380232 0.020361569 0.017378909 0.014802201
#>  [10,] 0.03059372 0.02624691 0.02246152 0.019177173 0.016337556 0.013890700
#>  [11,] 0.02882863 0.02468272 0.02108212 0.017966348 0.015279437 0.012970021
#>  [12,] 0.02702850 0.02309715 0.01969196 0.016752939 0.014224895 0.012057478
#>  [13,] 0.02523001 0.02152164 0.01831793 0.015559849 0.013193395 0.011169596
#>  [14,] 0.02346816 0.01998607 0.01698546 0.014408649 0.012203225 0.010321876
#>  [15,] 0.02177575 0.01851834 0.01571817 0.013319361 0.011271337 0.009528701
#>  [16,] 0.02018313 0.01714414 0.01453785 0.012310396 0.010413332 0.008803345
#>  [17,] 0.01871813 0.01588704 0.01346440 0.011398624 0.009643555 0.008158086
#>  [18,] 0.01740620 0.01476859 0.01251608 0.010599568 0.008975285 0.007604398
#>  [19,] 0.01627073 0.01380861 0.01170977 0.009927674 0.008420998 0.007153202
#>  [20,] 0.01533340 0.01302561 0.01106132 0.009396633 0.007992667 0.006815148
#>  [21,] 0.01461470 0.01243718 0.01058596 0.009019742 0.007702091 0.006600918
#>  [22,] 0.01413439 0.01206045 0.01029863 0.008810262 0.007561227 0.006521534
#>  [23,] 0.01391195 0.01191247 0.01021446 0.008781754 0.007582495 0.006588641
#>  [24,] 0.01396703 0.01201062 0.01034899 0.008948386 0.007779058 0.006814773
#>  [25,] 0.01431978 0.01237292 0.01071854 0.009325184 0.008165060 0.007213571
#>  [26,] 0.01499111 0.01301824 0.01134037 0.009928226 0.008755808 0.007799967
#>  [27,] 0.01600285 0.01396642 0.01223282 0.010774768 0.009567899 0.008590316
#>  [28,] 0.01737781 0.01523838 0.01341535 0.011883307 0.010619299 0.009602487
#>  [29,] 0.01913969 0.01685603 0.01490857 0.013273588 0.011929367 0.010855911
#>  [30,] 0.02131296 0.01884217 0.01673411 0.014966558 0.013518841 0.012371589
#>  [31,] 0.02392266 0.02122035 0.01891453 0.016984292 0.015409801 0.014172093
#>  [32,] 0.02699413 0.02401467 0.02147319 0.019349907 0.017625622 0.016281549
#>  [33,] 0.03055282 0.02724960 0.02443411 0.022087492 0.020190945 0.018725639
#>  [34,] 0.03462402 0.03094986 0.02782193 0.025222088 0.023131693 0.021531639
#>  [35,] 0.03923282 0.03514039 0.03166192 0.028779743 0.026475152 0.024728522
#>  [36,] 0.04440414 0.03984643 0.03598010 0.032787691 0.030250169 0.028347148
#>  [37,] 0.05016297 0.04509383 0.04080359 0.037274684 0.034487480 0.032420581
#>  [38,] 0.05653487 0.05090961 0.04616115 0.042271524 0.039220214 0.036984546
#>  [39,] 0.06354682 0.05732270 0.05208393 0.047811809 0.044484596 0.042078077
#>  [40,] 0.07122833 0.06436511 0.05860660 0.053932952 0.050320886 0.047744351
#>  [41,] 0.07961303 0.07207339 0.06576868 0.060677471 0.056774557 0.054031757
#>  [42,] 0.08874054 0.08049046 0.07361630 0.068094568 0.063897742 0.060995182
#>  [43,] 0.09865881 0.08966774 0.08220417 0.076241996 0.071750930 0.068697538
#>  [44,] 0.10942685 0.09966774 0.09159797 0.085188201 0.080404915 0.077211501
#>  [45,] 0.12111765 0.11056680 0.10187688 0.095014696 0.089942948 0.086621448
#>  [46,] 0.13382153 0.12245813 0.11313642 0.105818616 0.100463059 0.097025537
#>  [47,] 0.14764951 0.13545500 0.12549134 0.117715386 0.112080476 0.108537888
#>  [48,] 0.16273679 0.14969390 0.13907857 0.130841402 0.124930058 0.121290764
#>  [49,] 0.17924612 0.16533770 0.15406005 0.145356614 0.139168633 0.135436680
#>  [50,] 0.19737091 0.18257843 0.17062532 0.161446886 0.154977126 0.151150312
#>  [51,] 0.21733791 0.20163978 0.18899376 0.179325985 0.172562344 0.168630096
#>  [52,] 0.23940931 0.22277894 0.20941622 0.199237049 0.192158269 0.188099362
#>  [53,] 0.26388397 0.24628770 0.23217599 0.221453378 0.214026718 0.209806885
#>  [54,] 0.29109778 0.27249263 0.25758881 0.246278391 0.238457218 0.234026700
#>  [55,] 0.32142280 0.30175419 0.28600197 0.274044613 0.265765962 0.261057060
#>  [56,] 0.35526513 0.33446459 0.31779213 0.305111565 0.296293736 0.291218420
#>  [57,] 0.39306146 0.37104435 0.35336197 0.339862455 0.330402715 0.324850363
#>  [58,] 0.43527404 0.41193743 0.39313544 0.378699629 0.368472080 0.362307420
#>  [59,] 0.48238420 0.45760501 0.43755177 0.422038749 0.410892458 0.403953786
#>  [60,] 0.53488446 0.50851778 0.48705807 0.470301752 0.458059200 0.450156956
#>  [61,] 0.59326913 0.56514703 0.54210076 0.523908672 0.510364631 0.501280416
#>  [62,] 0.65802377 0.62795448 0.60311595 0.583268493 0.568189397 0.557675515
#>  [63,] 0.72961351 0.69738127 0.67051893 0.648769222 0.631893147 0.619672762
#>  [64,] 0.80847063 0.77383610 0.74469302 0.720767457 0.701804791 0.687572795
#>  [65,] 0.89498152 0.85768303 0.82597817 0.799577733 0.778212643 0.761637321
#>  [66,] 0.98947354 0.94922918 0.91465949 0.885461974 0.861354766 0.842080357
#>  [67,] 1.09220193 1.04871259 1.01095614 0.978619355 0.951409827 0.929060065
#>  [68,] 1.20333710 1.15629064 1.11501082 1.079176889 1.048488760 1.022671474
#>  [69,] 1.32295273 1.27202926 1.22688015 1.187180971 1.152627466 1.122940304
#>  [70,] 1.45101482 1.39589315 1.34652610 1.302590073 1.263780713 1.229818033
#>  [71,] 1.58737177 1.52773723 1.47380874 1.425268664 1.381817283 1.343178212
#>  [72,] 1.73174585 1.66729922 1.60848004 1.554982345 1.506516310 1.462813952
#>  [73,] 1.88372585 1.81419351 1.75017896 1.691394059 1.637564618 1.588436321
#>  [74,] 2.04276101 1.96790616 1.89842746 1.834061139 1.774554767 1.719673307
#>  [75,] 2.20815605 2.12779074 2.05262722 1.982432885 1.916983404 1.856068865
#>  [76,] 2.37906737 2.29306501 2.21205687 2.135848289 2.064249472 1.997081548
#>  [77,] 2.55450002 2.46280814 2.37586935 2.293533562 2.215651842 2.142082175
#>  [78,] 2.73330586 2.63595842 2.54308926 2.454599160 2.370385983 2.290350089
#>  [79,] 2.91418257 2.81131142 2.71261018 2.618036166 2.527539426 2.441067701
#>  [80,] 3.09567415 2.98751887 2.88319196 2.782712067 2.686086030 2.593313230
#>  [81,] 3.27617321 3.16308863 3.05345843 2.947366252 2.844879294 2.746051892
#>  [82,] 3.45392574 3.33638647 3.22189619 3.110605860 3.002645348 2.898126116
#>  [83,] 3.62703938 3.50564054 3.38685537 3.270902915 3.157976579 3.048245794
#>  [84,] 3.79349609 3.66894967 3.54655359 3.426594027 3.309327225 3.194979951
#>  [85,] 3.95117055 3.82429675 3.69908442 3.575884149 3.455012548 3.336751554
#>  [86,] 4.09785522 3.96956854 3.84243202 3.716856045 3.593213415 3.471837469
#>  [87,] 4.23129313 4.10258303 3.97449312 3.847487136 3.721988169 3.598375630
#>  [88,] 4.34921896 4.22112531 4.09310777 3.965675216 3.839293547 3.714381468
#>  [89,] 4.44940851 4.32299243 4.19609953 4.069274165 3.943016112 3.817775320
#>  [90,] 4.52973612 4.40604701 4.28132543 4.156140265 4.031015106 3.906422078
#>  [91,] 4.58823865 4.46827891 4.34673512 4.224188943 4.101176911 3.978183552
#>  [92,] 4.62318403 4.50787296 4.39043784 4.271460908 4.151480390 4.030983125
#>  [93,] 4.63314140 4.52328036 4.41077489 4.296195621 4.180071325 4.062881154
#>  [94,] 4.61704914 4.51329018 4.40639430 4.296909040 4.185343068 4.072158406
#>  [95,] 4.57427655 4.47709669 4.37632369 4.272471604 4.166019424 4.057403587
#>  [96,] 4.50467460 4.41435800 4.32003640 4.222181573 4.121234826 4.017599947
#>  [97,] 4.40861098 4.32524090 4.23750575 4.145828324 4.050606143 3.952205068
#>  [98,] 4.28698544 4.21044741 4.12924240 4.043740011 3.954290106 3.861217410
#>  [99,] 4.14122187 4.07121885 3.99631005 3.916810297 3.833020487 3.745223207
#> [100,]         NA         NA         NA          NA          NA          NA
#>              [,54]       [,55]       [,56]       [,57]       [,58]       [,59]
#>   [1,]          NA          NA          NA          NA          NA          NA
#>   [2,] 0.016847877 0.014508728 0.012470613 0.010700450 0.009167644 0.007844144
#>   [3,] 0.016462640 0.014142054 0.012125595 0.010378896 0.008870353 0.007571139
#>   [4,] 0.015987277 0.013701606 0.011720749 0.010009339 0.008535028 0.007268460
#>   [5,] 0.015428570 0.013193488 0.011261493 0.009596529 0.008165789 0.006939642
#>   [6,] 0.014796140 0.012626169 0.010755218 0.009146866 0.007768135 0.006589384
#>   [7,] 0.014101905 0.012010011 0.010210879 0.008668043 0.007348650 0.006223293
#>   [8,] 0.013359461 0.011356740 0.009638541 0.008168673 0.006914678 0.005847627
#>   [9,] 0.012583465 0.010678923 0.009048947 0.007657918 0.006474027 0.005469041
#>  [10,] 0.011789060 0.009989488 0.008453115 0.007145162 0.006034702 0.005094384
#>  [11,] 0.010991375 0.009301312 0.007862005 0.006639751 0.005604695 0.004730531
#>  [12,] 0.010205129 0.008626909 0.007286274 0.006150794 0.005191843 0.004384282
#>  [13,] 0.009444349 0.007978211 0.006736112 0.005687049 0.004803746 0.004062321
#>  [14,] 0.008722205 0.007366449 0.006221164 0.005256884 0.004447764 0.003771230
#>  [15,] 0.008050946 0.006802131 0.005750539 0.004868308 0.004131064 0.003517561
#>  [16,] 0.007441945 0.006295105 0.005332888 0.004529065 0.003860733 0.003307963
#>  [17,] 0.006905822 0.005854693 0.004976550 0.004246785 0.003643938 0.003149345
#>  [18,] 0.006452636 0.005489877 0.004689736 0.004029175 0.003488114 0.003049082
#>  [19,] 0.006092121 0.005209535 0.004480760 0.003884245 0.003401199 0.003015243
#>  [20,] 0.005833956 0.005022697 0.004358286 0.003820553 0.003391877 0.003056846
#>  [21,] 0.005688054 0.004938816 0.004331595 0.003847467 0.003469839 0.003184123
#>  [22,] 0.005664842 0.004968040 0.004410845 0.003975423 0.003646051 0.003408794
#>  [23,] 0.005775534 0.005121473 0.004607331 0.004216190 0.003933015 0.003744346
#>  [24,] 0.006032383 0.005411419 0.004933725 0.004583109 0.004345027 0.004206297
#>  [25,] 0.006448894 0.005851599 0.005404300 0.005091325 0.004898418 0.004812456
#>  [26,] 0.007040008 0.006457336 0.006035121 0.005757998 0.005611776 0.005583167
#>  [27,] 0.007822245 0.007245708 0.006844214 0.006602478 0.006506143 0.006541519
#>  [28,] 0.008813805 0.008235669 0.007851701 0.007646461 0.007605190 0.007713541
#>  [29,] 0.010034639 0.009448136 0.009079904 0.008914113 0.008935348 0.009128351
#>  [30,] 0.011506483 0.010906048 0.010553427 0.010432159 0.010525923 0.010818273
#>  [31,] 0.013252886 0.012634408 0.012299211 0.012229957 0.012409160 0.012818911
#>  [32,] 0.015299212 0.014660313 0.014346576 0.014339538 0.014620291 0.015169180
#>  [33,] 0.017672673 0.017012991 0.016727254 0.016795635 0.017197544 0.017911292
#>  [34,] 0.020402372 0.019723849 0.019475437 0.019635706 0.020182129 0.021090698
#>  [35,] 0.023519411 0.022826566 0.022627837 0.022899960 0.023618221 0.024756006
#>  [36,] 0.027057068 0.026357244 0.026223796 0.026631404 0.027552925 0.028958859
#>  [37,] 0.031051076 0.030354638 0.030305449 0.030875925 0.032036263 0.033753806
#>  [38,] 0.035540030 0.034860486 0.034917966 0.035682428 0.037121189 0.039198177
#>  [39,] 0.040565946 0.039919975 0.040109903 0.041103046 0.042863647 0.045351968
#>  [40,] 0.046174997 0.045582348 0.045933662 0.047193454 0.049322703 0.052277777
#>  [41,] 0.052418433 0.051901676 0.052446105 0.054013284 0.056560761 0.060040800
#>  [42,] 0.059353718 0.058937816 0.059709310 0.061626679 0.064643894 0.068708915
#>  [43,] 0.067045855 0.066757538 0.067791493 0.070102989 0.073642291 0.078352875
#>  [44,] 0.075568928 0.075435845 0.076768092 0.079517615 0.083630847 0.089046625
#>  [45,] 0.085007801 0.085057443 0.086723000 0.089952986 0.094689892 0.100867763
#>  [46,] 0.095459969 0.095718348 0.097749931 0.101499683 0.106906045 0.113898137
#>  [47,] 0.107037490 0.107527578 0.109953865 0.114257643 0.120373191 0.128224571
#>  [48,] 0.119868932 0.120608872 0.123452550 0.128337438 0.135193532 0.143939714
#>  [49,] 0.134101258 0.135102357 0.138377959 0.143861538 0.151478677 0.161142943
#>  [50,] 0.149901533 0.151166072 0.154877640 0.160965512 0.169350692 0.179941303
#>  [51,] 0.167458346 0.168977232 0.173115858 0.179799049 0.188943047 0.200450388
#>  [52,] 0.186982820 0.188733131 0.193274408 0.200526727 0.210401354 0.222795081
#>  [53,] 0.208709068 0.210651549 0.215552996 0.223328398 0.233883795 0.247110077
#>  [54,] 0.232893988 0.234970533 0.240169063 0.248399088 0.259561147 0.273540057
#>  [55,] 0.259816237 0.261947449 0.267356933 0.275948296 0.287616274 0.302239444
#>  [56,] 0.289774318 0.291857192 0.297366205 0.306198606 0.318243015 0.333371613
#>  [57,] 0.323083664 0.324989476 0.330459289 0.339383527 0.351644380 0.367107507
#>  [58,] 0.360072699 0.361645173 0.366908067 0.375744525 0.388030021 0.403623598
#>  [59,] 0.401077858 0.402131679 0.406989660 0.415527247 0.427612952 0.443099181
#>  [60,] 0.446437620 0.446757384 0.450981368 0.458976976 0.470605591 0.485713039
#>  [61,] 0.496485660 0.495825320 0.499154868 0.506333424 0.517215182 0.531639561
#>  [62,] 0.551543282 0.549626182 0.551769845 0.557825018 0.567638782 0.581044456
#>  [63,] 0.611911348 0.608430916 0.609067268 0.613662883 0.622057979 0.634080248
#>  [64,] 0.677861966 0.672483137 0.671262565 0.674034787 0.680633619 0.690881781
#>  [65,] 0.749630241 0.741991698 0.738538989 0.739099316 0.743500784 0.751562003
#>  [66,] 0.827406398 0.817123683 0.811041487 0.808980583 0.810764325 0.816208288
#>  [67,] 0.911328584 0.897998151 0.888871343 0.883763749 0.882495200 0.884879540
#>  [68,] 1.001476619 0.984680876 0.972081862 0.963491571 0.958727835 0.957604283
#>  [69,] 1.097866897 1.077180270 1.060675237 1.048162150 1.039458642 1.034379850
#>  [70,] 1.200448559 1.175444583 1.154600697 1.137727905 1.124645710 1.115172661
#>  [71,] 1.309100916 1.279360340 1.253753836 1.232095679 1.214209550 1.199919455
#>  [72,] 1.423631986 1.388751826 1.357976931 1.331127745 1.308034624 1.288529177
#>  [73,] 1.543777861 1.503381307 1.467059865 1.434643277 1.405971204 1.380885044
#>  [74,] 1.669202483 1.622949486 1.580741138 1.542419745 1.507836975 1.476846173
#>  [75,] 1.799497292 1.747095638 1.698708322 1.654193545 1.613417664 1.576248037
#>  [76,] 1.934180174 1.875396740 1.820597258 1.769659102 1.722465903 1.678900925
#>  [77,] 2.072693079 2.007364959 1.945989275 1.888465708 1.834697540 1.784585607
#>  [78,] 2.214397816 2.142442881 2.074405793 2.010211385 1.949784692 1.893045474
#>  [79,] 2.358569621 2.279996087 2.205299835 2.134433310 2.067345022 2.003974647
#>  [80,] 2.504388403 2.419302882 2.338044261 2.260594555 2.186927014 2.117001815
#>  [81,] 2.650927834 2.559541368 2.471916884 2.388067317 2.307991410 2.231669994
#>  [82,] 2.797142912 2.699774454 2.606083059 2.516113255 2.429889457 2.347412862
#>  [83,] 2.941856985 2.838933842 2.739576847 2.643862040 2.551839111 2.463528899
#>  [84,] 3.083749708 2.975804528 2.871282324 2.770289799 2.672900923 2.579155072
#>  [85,] 3.221347772 3.109011739 2.999917085 2.894199543 2.791955825 2.693242391
#>  [86,] 3.353020525 3.237012600 3.124020345 3.014206159 2.907687448 2.804536054
#>  [87,] 3.476982804 3.358095005 3.241948302 3.128728719 3.018571903 2.911563207
#>  [88,] 3.591307209 3.470386164 3.351879398 3.235992970 3.122878003 3.012631438
#>  [89,] 3.693947859 3.571873086 3.451831993 3.334046661 3.218680754 3.105840936
#>  [90,] 3.782777123 3.660436782 3.539696430 3.420789915 3.303890470 3.189112806
#>  [91,] 3.855636146 3.733901223 3.613282770 3.494022079 3.376299110 3.260235232
#>  [92,] 3.910398966 3.790097128 3.670384447 3.551505492 3.433644379 3.316928141
#>  [93,] 3.945048919 3.826939423 3.708856874 3.591045297 3.473690819 3.356925611
#>  [94,] 3.957764748 3.842515932 3.726708600 3.610582975 3.494325587 3.378073749
#>  [95,] 3.947012517 3.835183394 3.722201164 3.608299705 3.493664992 3.378440025
#>  [96,] 3.911638221 3.803665633 3.693952314 3.582724127 3.470166235 3.356428397
#>  [97,] 3.850954966 3.747147491 3.641036026 3.532837711 3.422737360 3.310893030
#>  [98,] 3.764817923 3.665357397 3.563071832 3.458169931 3.350837318 3.241242254
#>  [99,] 3.653680108 3.558631127 3.460295569 3.358874966 3.254557514 3.147523816
#> [100,]          NA          NA          NA          NA          NA          NA
#>              [,60]       [,61]       [,62]       [,63]       [,64]       [,65]
#>   [1,]          NA          NA          NA          NA          NA          NA
#>   [2,] 0.006704435          NA          NA          NA          NA          NA
#>   [3,] 0.006455159 0.005498954 0.004681573 0.003984410 0.003391042          NA
#>   [4,] 0.006183183 0.005255522 0.004464415 0.003791231 0.003219582 0.002735122
#>   [5,] 0.005891512 0.004997708 0.004237236 0.003591596 0.003044565 0.002581992
#>   [6,] 0.005584135 0.004728884 0.004002877 0.003387890 0.002867995 0.002429336
#>   [7,] 0.005265819 0.004453094 0.003764770 0.003183032 0.002692360 0.002279292
#>   [8,] 0.004941890 0.004174882 0.003526801 0.002980364 0.002520559 0.002134397
#>   [9,] 0.004618039 0.003899132 0.003293190 0.002783567 0.002355838 0.001997552
#>  [10,] 0.004300151 0.003630942 0.003068400 0.002596594 0.002201750 0.001872004
#>  [11,] 0.003994192 0.003375543 0.002857080 0.002423646 0.002062160 0.001761373
#>  [12,] 0.003706134 0.003138261 0.002664063 0.002269191 0.001941278 0.001669701
#>  [13,] 0.003441947 0.002924528 0.002494394 0.002138014 0.001843736 0.001601551
#>  [14,] 0.003207638 0.002739947 0.002353417 0.002035322 0.001774706 0.001562143
#>  [15,] 0.003009338 0.002590396 0.002246895 0.001966885 0.001740057 0.001557525
#>  [16,] 0.002853445 0.002482180 0.002181183 0.001939215 0.001746557 0.001594792
#>  [17,] 0.002746796 0.002422224 0.002163421 0.001959788 0.001802104 0.001682341
#>  [18,] 0.002696882 0.002418290 0.002201782 0.002037293 0.001916004 0.001830161
#>  [19,] 0.002712086 0.002479234 0.002305730 0.002181923 0.002099270 0.002050164
#>  [20,] 0.002801945 0.002615278 0.002486316 0.002405681 0.002364958 0.002356540
#>  [21,] 0.002977428 0.002838302 0.002756487 0.002722715 0.002728531 0.002766151
#>  [22,] 0.003251222 0.003162150 0.003131414 0.003149670 0.003208232 0.003298939
#>  [23,] 0.003638023 0.003602940 0.003628824 0.003706050 0.003825480 0.003978348
#>  [24,] 0.004154825 0.004179372 0.004269337 0.004414580 0.004605266 0.004831763
#>  [25,] 0.004821195 0.004913031 0.005076793 0.005301566 0.005576543 0.005890929
#>  [26,] 0.005659538 0.005828673 0.006078564 0.006397235 0.006772598 0.007192354
#>  [27,] 0.006695331 0.006954481 0.007305837 0.007736044 0.008231384 0.008777679
#>  [28,] 0.007957333 0.008322298 0.008793861 0.009356945 0.009995814 0.010693984
#>  [29,] 0.009477748 0.009967797 0.010582140 0.011303591 0.012113972 0.012994013
#>  [30,] 0.011292353 0.011930619 0.012714560 0.013624466 0.014639245 0.015736308
#>  [31,] 0.013440565 0.014254427 0.015239441 0.016372922 0.017630341 0.018985199
#>  [32,] 0.015965453 0.016986901 0.018209503 0.019607106 0.021151178 0.022810662
#>  [33,] 0.018913694 0.020179648 0.021681721 0.023389767 0.025270634 0.027287992
#>  [34,] 0.022335460 0.023888029 0.025717085 0.027787930 0.030062127 0.032497293
#>  [35,] 0.026284260 0.028170905 0.030380245 0.032872430 0.035603027 0.038522762
#>  [36,] 0.030816713 0.033090301 0.035739041 0.038717303 0.041973900 0.045451765
#>  [37,] 0.035992289 0.038711000 0.041863938 0.045399042 0.049257569 0.053373704
#>  [38,] 0.041873025 0.045100072 0.048827364 0.052995728 0.057538025 0.062378689
#>  [39,] 0.048523221 0.052326378 0.056702984 0.061586057 0.066899199 0.072556039
#>  [40,] 0.056009160 0.060460043 0.065564923 0.071248300 0.077423630 0.083992652
#>  [41,] 0.064398862 0.069571955 0.075486982 0.082059218 0.089191069 0.096771280
#>  [42,] 0.073761907 0.079733305 0.086541887 0.094092992 0.102277079 0.110968784
#>  [43,] 0.084169351 0.091015214 0.098800596 0.107420212 0.116751679 0.126654431
#>  [44,] 0.095693765 0.103488468 0.112331729 0.122106970 0.132678109 0.143888301
#>  [45,] 0.108409406 0.117223403 0.127201146 0.138214135 0.150111769 0.162719903
#>  [46,] 0.122392553 0.132289958 0.143471719 0.155796827 0.169099405 0.183187065
#>  [47,] 0.137721986 0.148757917 0.161203318 0.174904156 0.189678599 0.205315165
#>  [48,] 0.154479624 0.166697327 0.180453038 0.195579251 0.211877599 0.229116786
#>  [49,] 0.172751268 0.186179102 0.201275651 0.217859581 0.235715529 0.254591816
#>  [50,] 0.192627435 0.207275761 0.223724283 0.241777581 0.261202980 0.281728029
#>  [51,] 0.214204196 0.230062260 0.247851255 0.267361542 0.288342972 0.310502138
#>  [52,] 0.237583969 0.254616855 0.273709060 0.294636720 0.317132233 0.340881291
#>  [53,] 0.262876152 0.281021907 0.301351370 0.323626598 0.347562761 0.372824950
#>  [54,] 0.290197523 0.309364532 0.330834001 0.354354211 0.379623544 0.406287072
#>  [55,] 0.319672283 0.339737011 0.362215732 0.386843430 0.413302369 0.441218473
#>  [56,] 0.351431669 0.372236850 0.395558879 0.421120103 0.448587582 0.477569269
#>  [57,] 0.385613042 0.406966410 0.430929522 0.457212948 0.485469706 0.515291260
#>  [58,] 0.422358405 0.444032044 0.468397333 0.495154124 0.523942804 0.554340130
#>  [59,] 0.461812329 0.483542711 0.508034938 0.534979394 0.564005498 0.594677378
#>  [60,] 0.504119303 0.525608081 0.549916815 0.576727881 0.605661620 0.636271876
#>  [61,] 0.549420594 0.570336171 0.594117773 0.620441410 0.648920453 0.679101046
#>  [62,] 0.597850731 0.617830647 0.640711088 0.666163513 0.693796620 0.723151636
#>  [63,] 0.649533795 0.668187920 0.689766430 0.713938200 0.740309695 0.768420158
#>  [64,] 0.704579719 0.721494255 0.741347771 0.763808642 0.788483651 0.814913072
#>  [65,] 0.763080860 0.777823102 0.795511449 0.815815948 0.838346299 0.862646841
#>  [66,] 0.825109071 0.837232879 0.852304619 0.869998217 0.889928877 0.911647977
#>  [67,] 0.890713514 0.899765427 0.911764267 0.926390028 0.943265933 0.961953230
#>  [68,] 0.959919394 0.965445285 0.973916925 0.985022496 0.998395602 1.013609968
#>  [69,] 1.032727697 1.034279866 1.038779159 1.045923934 1.055360310 1.066676801
#>  [70,] 1.109115923 1.106260497 1.106358766 1.109121052 1.114207845 1.121224360
#>  [71,] 1.189039646 1.181364138 1.176656490 1.174640515 1.174992569 1.177336045
#>  [72,] 1.272434584 1.259555460 1.249667922 1.242510492 1.237776471 1.235108400
#>  [73,] 1.359218683 1.340788766 1.325385084 1.312761718 1.302629543 1.294650680
#>  [74,] 1.449293595 1.425009125 1.403797037 1.385427426 1.369628884 1.356083002
#>  [75,] 1.542544776 1.512151950 1.484888782 1.460541414 1.438855822 1.419532411
#>  [76,] 1.638839389 1.602140197 1.568637619 1.538133462 1.510390283 1.485126156
#>  [77,] 1.738021199 1.694878376 1.655006187 1.618221322 1.584301698 1.552981493
#>  [78,] 1.839901735 1.790242670 1.743931495 1.700798645 1.660635833 1.623191450
#>  [79,] 1.944247197 1.888066653 1.835309465 1.785818397 1.739397149 1.695806235
#>  [80,] 2.050760918 1.988122427 1.928974850 1.873171667 1.820526634 1.770810257
#>  [81,] 2.159061560 2.090097420 2.024676786 1.962662166 1.903875463 1.848095164
#>  [82,] 2.268657766 2.193567566 2.122050757 2.053977244 1.989175340 1.927429810
#>  [83,] 2.378920503 2.297968182 2.220588329 2.146656807 2.076006949 2.008428566
#>  [84,] 2.489054941 2.402564406 2.319606547 2.240062083 2.163768476 2.090520004
#>  [85,] 2.598074212 2.506423627 2.418219484 2.333346734 2.251646728 2.172918431
#>  [86,] 2.704777875 2.608392768 2.515314837 2.425433254 2.338593789 2.254601228
#>  [87,] 2.807738194 2.707083599 2.609538799 2.514997878 2.423312422 2.334295163
#>  [88,] 2.905297426 2.800869353 2.699292488 2.600467302 2.504253510 2.410474916
#>  [89,] 2.995579157 2.887895714 2.782743060 2.680030331 2.579628592 2.481376828
#>  [90,] 3.076516251 2.966108822 2.857852131 2.751667051 2.647440073 2.545030336
#>  [91,] 3.145897181 3.033302070 2.922423314 2.813197308 2.705530786 2.599308711
#>  [92,] 3.201431437 3.087182419 2.974169535 2.862349099 2.751653443 2.641999509
#>  [93,] 3.240833280 3.125455461 3.010799357 2.896846004 2.783559021 2.670893660
#>  [94,] 3.261921520 3.145926881 3.030119832 2.914511131 2.799101412 2.683890410
#>  [95,] 3.262731246 3.146616129 3.030151631 2.913383169 2.796353825 2.679113485
#>  [96,] 3.241631698 3.125876371 3.009250374 2.891838350 2.773730646 2.655032064
#>  [97,] 3.197442908 3.082513171 2.966226448 2.848710507 2.730106800 2.610578540
#>  [98,] 3.129542522 3.015893126 2.900454399 2.783400156 2.664925496          NA
#>  [99,] 3.037953600          NA          NA          NA          NA          NA
#> [100,]          NA          NA          NA          NA          NA          NA
#>              [,66]       [,67]       [,68]        [,69]        [,70]
#>   [1,]          NA          NA          NA           NA           NA
#>   [2,]          NA          NA          NA           NA           NA
#>   [3,]          NA          NA          NA           NA           NA
#>   [4,] 0.002325360 0.001979470          NA           NA           NA
#>   [5,] 0.002191588 0.001862735 0.001586301 0.0013544747           NA
#>   [6,] 0.002059920 0.001749406 0.001488927 0.0012709115 0.0010889388
#>   [7,] 0.001932204 0.001641100 0.001397426 0.0011938953 0.0010243401
#>   [8,] 0.001810689 0.001539836 0.001313638 0.0011251252 0.0009684075
#>   [9,] 0.001698006 0.001448037 0.001239829 0.0010667502 0.0009232029
#>  [10,] 0.001597175 0.001368556 0.001178735 0.0010214245 0.0008913277
#>  [11,] 0.001511642 0.001304730 0.001133626 0.0009923918 0.0008760202
#>  [12,] 0.001445356 0.001260469 0.001108422 0.0009836050 0.0008812879
#>  [13,] 0.001402881 0.001240390 0.001107827 0.0009998847 0.0009120786
#>  [14,] 0.001389545 0.001249979 0.001137520 0.0010471182 0.0009744945
#>  [15,] 0.001411636 0.001295806 0.001204378 0.0011325034 0.0010760517
#>  [16,] 0.001476635 0.001385774 0.001316748 0.0012648380 0.0012259878
#>  [17,] 0.001593487 0.001529415 0.001484765 0.0014548572 0.0014356198
#>  [18,] 0.001772921 0.001738227 0.001720712 0.0017156183 0.0017187529
#>  [19,] 0.002027798 0.002026055 0.002039422 0.0020629336 0.0020921393
#>  [20,] 0.002373501 0.002409504 0.002458731 0.0025158478 0.0025759866
#>  [21,] 0.002828353 0.002908393 0.002999959 0.0030971563 0.0031945088
#>  [22,] 0.003414061 0.003546232 0.003688427 0.0038339573 0.0039765144
#>  [23,] 0.004156176 0.004350726 0.004553990 0.0047582269 0.0049560198
#>  [24,] 0.005084567 0.005354272 0.005631590 0.0059074043 0.0061728726
#>  [25,] 0.006233873 0.006594468 0.006961786 0.0073249673 0.0076733664
#>  [26,] 0.007643949 0.008114580 0.008591267 0.0090609784 0.0095108207
#>  [27,] 0.009360254 0.009963967 0.010573308 0.0111725705 0.0117460980
#>  [28,] 0.011434190 0.012198439 0.012968143 0.0137243453 0.0144480230
#>  [29,] 0.013923331 0.014880501 0.015843231 0.0167886450 0.0176936652
#>  [30,] 0.016891556 0.018079477 0.019273364 0.0204456614 0.0215684427
#>  [31,] 0.020409019 0.021871463 0.023340602 0.0247833419 0.0261660031
#>  [32,] 0.024551960 0.026339085 0.028133984 0.0298970515 0.0315878374
#>  [33,] 0.029402308 0.031571033 0.033748980 0.0358889527 0.0379425843
#>  [34,] 0.035047071 0.037661339 0.040286670 0.0428670706 0.0453449876
#>  [35,] 0.041577481 0.044708393 0.047852608 0.0509440163 0.0539144786
#>  [36,] 0.049087903 0.052813663 0.056555369 0.0602353533 0.0637733637
#>  [37,] 0.057674492 0.062080144 0.066504775 0.0708576041 0.0750446158
#>  [38,] 0.067433619 0.072610532 0.077809813 0.0829259118 0.0878492840
#>  [39,] 0.078460092 0.084505152 0.090576274 0.0965513891 0.1023035560
#>  [40,] 0.090845211 0.097859697 0.104904168 0.1118382077 0.1185155326
#>  [41,] 0.104674711 0.112762825 0.120884969 0.1288805036 0.1365817948
#>  [42,] 0.120026658 0.129293695 0.138598795 0.1477591912 0.1565838677
#>  [43,] 0.136969383 0.147519534 0.158111604 0.1685388030 0.1785847089
#>  [44,] 0.155559542 0.167493336 0.179472540 0.1912644819 0.2026253619
#>  [45,] 0.175840390 0.189251809 0.202711539 0.2159592679 0.2287219321
#>  [46,] 0.197840373 0.212813662 0.227837342 0.2426218225 0.2568630460
#>  [47,] 0.221572119 0.238178362 0.254836006 0.2712247323 0.2870079515
#>  [48,] 0.247031910 0.265325439 0.283670064 0.3017135201 0.3190854048
#>  [49,] 0.274199694 0.294214420 0.314278394 0.3340064729 0.3529934688
#>  [50,] 0.303039675 0.324785444 0.346576882 0.3679953658 0.3886003156
#>  [51,] 0.333501481 0.356960580 0.380459899 0.4035471237 0.4257460855
#>  [52,] 0.365521905 0.390645826 0.415802597 0.4405064222 0.4642458088
#>  [53,] 0.399027145 0.425733747 0.452463963 0.4786991811 0.5038933462
#>  [54,] 0.433935468 0.462106665 0.490290550 0.5179368590 0.5444662518
#>  [55,] 0.470160190 0.499640269 0.529120761 0.5580214127 0.5857314108
#>  [56,] 0.507612828 0.538207523 0.568789523 0.5987507500 0.6274512660
#>  [57,] 0.546206289 0.577682695 0.609133169 0.6399244735 0.6693904069
#>  [58,] 0.585857959 0.617945345 0.649994349 0.6813497014 0.7113222815
#>  [59,] 0.626492555 0.658884127 0.691226773 0.7228467479 0.7530357802
#>  [60,] 0.668044632 0.700400249 0.732699629 0.7642544592 0.7943414546
#>  [61,] 0.710460691 0.742410511 0.774301518 0.8054350306 0.8350771574
#>  [62,] 0.753700844 0.784849837 0.815943829 0.8462781663 0.8751129319
#>  [63,] 0.797740057 0.827673290 0.857563483 0.8867044922 0.9143550231
#>  [64,] 0.842569027 0.870857598 0.899125039 0.9266681806 0.9527489388
#>  [65,] 0.888194794 0.914402249 0.940622203 0.9661587880 0.9902815366
#>  [66,] 0.934641178 0.958330229 0.982078788 1.0052023438 1.0269821542
#>  [67,] 0.981949153 1.002688509 1.023549192 1.0438617433 1.0629228273
#>  [68,] 1.030177240 1.047548307 1.065118460 1.0822364930 1.0982176408
#>  [69,] 1.079401912 1.093005181 1.106901925 1.1204618271 1.1330212435
#>  [70,] 1.129717954 1.139178838 1.149044387 1.1587071556 1.1675265085
#>  [71,] 1.181238598 1.186212539 1.191718676 1.1971737306 1.2019612574
#>  [72,] 1.234095108 1.234271787 1.235123365 1.2360913212 1.2365838822
#>  [73,] 1.288435404 1.283541913 1.279479263 1.2757135905 1.2716776120
#>  [74,] 1.344421163 1.334224066 1.325024250 1.3163117819 1.3075430920
#>  [75,] 1.402222771 1.386529009 1.372005933 1.3581662601 1.3444888843
#>  [76,] 1.462011471 1.440668147 1.420671573 1.4015554329 1.3828194876
#>  [77,] 1.523948070 1.496841192 1.471254809 1.4467416275 1.4228205137
#>  [78,] 1.588167726 1.555220059 1.523958785 1.4939536095 1.4647407721
#>  [79,] 1.654760513 1.615928751 1.578935522 1.5433656375 1.5087712098
#>  [80,] 1.723747818 1.679019328 1.636261681 1.5950732385 1.5550209270
#>  [81,] 1.795055006 1.744444446 1.695911230 1.6490662553 1.6034908472
#>  [82,] 1.868481289 1.812027428 1.757725995 1.7052001556 1.6540460301
#>  [83,] 1.943668256 1.881431330 1.821385576 1.7631670642 1.7063880688
#>  [84,] 2.020069067 1.952128998 1.886378579 1.8224684498 1.7600294554
#>  [85,] 2.096920807 2.023376584 1.951977597 1.8823918272 1.8142722031
#>  [86,] 2.173222882 2.094193351 2.017220703 1.9419941582 1.8681933112
#>  [87,] 2.247724613 2.163350834 2.080902425 2.0000948098 1.9206398053
#>  [88,] 2.318925159 2.229374417 2.141577149 2.0552808860 1.9702360279
#>  [89,] 2.385088706 2.290560131 2.197577620 2.1059274522 2.0154055336
#>  [90,] 2.444277280 2.345008910 2.247050630 2.1502345759 2.0544093422
#>  [91,] 2.494402669 2.390679637 2.288011072 2.1862822063 2.0854013929
#>  [92,] 2.533297741 2.425461138 2.318414357 2.2121027007 2.1065008390
#>  [93,] 2.558805947 2.447261762 2.336245670 2.2257693438 2.1158793776
#>  [94,] 2.568886097 2.454113482 2.339622893 2.2254975469 2.1118601838
#>  [95,] 2.561727656 2.444285693 2.326908250 2.2097537020 2.0930233603
#>  [96,] 2.535870058 2.416402109 2.296822037 2.1773650416           NA
#>  [97,] 2.490317988 2.369552690          NA           NA           NA
#>  [98,]          NA          NA          NA           NA           NA
#>  [99,]          NA          NA          NA           NA           NA
#> [100,]          NA          NA          NA           NA           NA
#>               [,71]        [,72]        [,73]        [,74]        [,75]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,] 0.0009375978 0.0008123714           NA           NA           NA
#>   [7,] 0.0008835731 0.0007672732 0.0006718857 0.0005945400           NA
#>   [8,] 0.0008385411 0.0007314156 0.0006436585 0.0005725554 0.0005159865
#>   [9,] 0.0008044975 0.0007067426 0.0006267530 0.0005619747 0.0005104250
#>  [10,] 0.0007840100 0.0006957982 0.0006236929 0.0005652990 0.0005187701
#>  [11,] 0.0007803255 0.0007018435 0.0006377518 0.0005858059 0.0005442893
#>  [12,] 0.0007975141 0.0007290104 0.0006731145 0.0006277176 0.0005912211
#>  [13,] 0.0008406525 0.0007824962 0.0007350816 0.0006964132 0.0006649916
#>  [14,] 0.0009160513 0.0008688025 0.0008303188 0.0007986869 0.0007724812
#>  [15,] 0.0010315296 0.0009960240 0.0009671577 0.0009430591 0.0009223428
#>  [16,] 0.0011967397 0.0011741887 0.0011559505 0.0011401432 0.0011253785
#>  [17,] 0.0014235449 0.0014156541 0.0014094824 0.0014030722 0.0013949774
#>  [18,] 0.0017264503 0.0017355597 0.0017434431 0.0017479861 0.0017476167
#>  [19,] 0.0021230887 0.0021523358 0.0021769575 0.0021945824 0.0022034274
#>  [20,] 0.0026347563 0.0026882677 0.0027331747 0.0027667258 0.0027868217
#>  [21,] 0.0032869972 0.0033701093 0.0034399088 0.0034931135 0.0035271781
#>  [22,] 0.0041102253 0.0042297383 0.0043303241 0.0044079858 0.0044595742
#>  [23,] 0.0051403746 0.0053048408 0.0054436505 0.0055518700 0.0056255529
#>  [24,] 0.0064195605 0.0066396069 0.0068259122 0.0069723369 0.0070739031
#>  [25,] 0.0079967299 0.0082854171 0.0085306449 0.0087247459 0.0088614279
#>  [26,] 0.0099282766 0.0103014881 0.0106195713 0.0108729464 0.0110536685
#>  [27,] 0.0122785864 0.0127554461 0.0131631992 0.0134898980 0.0137255421
#>  [28,] 0.0151204779 0.0157237866 0.0162412992 0.0166581639 0.0169618490
#>  [29,] 0.0185354941 0.0192921754 0.0199432140 0.0204702272 0.0208575944
#>  [30,] 0.0226140013 0.0235555422 0.0243679466 0.0250285746 0.0255180684
#>  [31,] 0.0274550458 0.0286179144 0.0296239729 0.0304454894 0.0310586215
#>  [32,] 0.0331659210 0.0345919389 0.0358287222 0.0368424949 0.0376040760
#>  [33,] 0.0398613976 0.0415980431 0.0431076729 0.0443493915 0.0452877132
#>  [34,] 0.0476625775 0.0497631894 0.0515930162 0.0531028391 0.0542497843
#>  [35,] 0.0566953385 0.0592191904 0.0614218504 0.0632444428 0.0646355037
#>  [36,] 0.0670883499 0.0701005607 0.0727338824 0.0749183198 0.0765924997
#>  [37,] 0.0789706556 0.0825419030 0.0856686316 0.0882681401 0.0902677153
#>  [38,] 0.0924688398 0.0966748439 0.1003621535 0.1034336612 0.1058037796
#>  [39,] 0.1077038142 0.1126245606 0.1169433271 0.1205468010 0.1233348989
#>  [40,] 0.1247872887 0.1305059655 0.1355297767 0.1397273271 0.1429823456
#>  [41,] 0.1438180143 0.1504196447 0.1562235316 0.1610782682 0.1648496600
#>  [42,] 0.1648779117 0.1724476728 0.1791065544 0.1846811894 0.1890177108
#>  [43,] 0.1880282244 0.1966494525 0.2042362963 0.2105914984 0.2155397924
#>  [44,] 0.2133058509 0.2230577499 0.2316414636 0.2388339774 0.2444369610
#>  [45,] 0.2407200288 0.2516751088 0.2613181921 0.2693987507 0.2756938334
#>  [46,] 0.2702495467 0.2824708395 0.2932268387 0.3022379095 0.3092550789
#>  [47,] 0.3018406595 0.3153787704 0.3272895935 0.3372630117 0.3450228340
#>  [48,] 0.3354058694 0.3502959412 0.3633891057 0.3743436605 0.3828552547
#>  [49,] 0.3708237104 0.3870823897 0.4013682871 0.4133073375 0.4225663908
#>  [50,] 0.4079396430 0.4255621495 0.4410314207 0.4539406265 0.4639275237
#>  [51,] 0.4465681204 0.4655255291 0.4821466514 0.4959919093 0.5066700559
#>  [52,] 0.4864958377 0.5067326862 0.5244498767 0.5391755549 0.5504899697
#>  [53,] 0.5274861200 0.5489184540 0.5676499908 0.5831775491 0.5950538028
#>  [54,] 0.5692843469 0.5917983095 0.6114353656 0.6276624451 0.6400060098
#>  [55,] 0.6116242566 0.6350753161 0.6554813877 0.6722814374 0.6849775017
#>  [56,] 0.6542349237 0.6784478146 0.6994588104 0.7166813027 0.7295950895
#>  [57,] 0.6968481641 0.7216175961 0.7430426271 0.7605138926 0.7734914984
#>  [58,] 0.7392060977 0.7642982573 0.7859211443 0.8034458302 0.8163155792
#>  [59,] 0.7810685865 0.8062234262 0.8278049090 0.8451680387 0.8577423238
#>  [60,] 0.8222202773 0.8471545521 0.8684351545 0.8854047368 0.8974822912
#>  [61,] 0.8624769986 0.8868879763 0.9075914488 0.9239215561 0.9352900769
#>  [62,] 0.9016913030 0.9252610413 0.9450982719 0.9605324802 0.9709715036
#>  [63,] 0.9397569965 0.9621570481 0.9808303046 0.9951053665 1.0043892740
#>  [64,] 0.9766125520 0.9975089330 1.0147162793 1.0275658797 1.0354669034
#>  [65,] 1.0122433595 1.0313015969 1.0467413072 1.0578997446 1.0641908331
#>  [66,] 1.0466828156 1.0635728778 1.0769476667 1.0861532957 1.0906107017
#>  [67,] 1.0800122887 1.0944131989 1.1054340865 1.1124323641 1.1148378249
#>  [68,] 1.1123600102 1.1239639520 1.1323535939 1.1368995873 1.1370419866
#>  [69,] 1.1438989354 1.1524146769 1.1579100111 1.1597702472 1.1574466720
#>  [70,] 1.1748435825 1.1799990749 1.1823531692 1.1813067420 1.1763228822
#>  [71,] 1.2054458047 1.2069898510 1.2059728760 1.2018117668 1.1939816451
#>  [72,] 1.2359893755 1.2336923135 1.2290916162 1.2216202315 1.2107652977
#>  [73,] 1.2667831900 1.2604365920 1.2520559000 1.2410898859 1.2270375565
#>  [74,] 1.2981528124 1.2875682637 1.2752261110 1.2605905573 1.2431723344
#>  [75,] 1.3304300455 1.3154371309 1.2989646574 1.2804918622 1.2595412119
#>  [76,] 1.3639401861 1.3443838767 1.3236222129 1.3011492296 1.2764994458
#>  [77,] 1.3989866690 1.3747243623 1.3495218643 1.3228881008 1.2943704184
#>  [78,] 1.4358329090 1.4067314267 1.3769410725 1.3459862482 1.3134284957
#>  [79,] 1.4746813344 1.4406142241 1.4060915129 1.3706543020 1.3338804002
#>  [80,] 1.5156498669 1.4764953761 1.4370970899 1.3970147887 1.3558454004
#>  [81,] 1.5587464382 1.5143865364 1.4699707190 1.4250802619 1.3793348799
#>  [82,] 1.6038425268 1.5541633338 1.5045908165 1.4547314346 1.4042321569
#>  [83,] 1.6506471219 1.5955410598 1.5406788164 1.4856965756 1.4302737582
#>  [84,] 1.6986829443 1.6380528638 1.5777794016 1.5175337797 1.4570336761
#>  [85,] 1.7472671260 1.6810325655 1.6152454600 1.5496180207 1.4839124123
#>  [86,] 1.7954988268 1.7236044438 1.6522300038 1.5811350968 1.5101327962
#>  [87,] 1.8422563862 1.7646824616 1.6876873639 1.6110846369 1.5347445982
#>  [88,] 1.8862065311 1.8029812838 1.7203858541 1.6382941984 1.5566398113
#>  [89,] 1.9258278240 1.8370411002 1.7489337404 1.6614461152 1.5745800853
#>  [90,] 1.9594499243 1.8652676423 1.7718197208 1.6791181247 1.5872371723
#>  [91,] 1.9853093260 1.8859878758 1.7874682227 1.6898379066 1.5932463482
#>  [92,] 2.0016210410 1.8975206742 1.7943086592 1.6921505253 1.5912716655
#>  [93,] 2.0066642769 1.8982603814 1.7908564299 1.6846964472 1.5800806060
#>  [94,] 1.9988785734 1.8867696416 1.7758019692 1.6662963826           NA
#>  [95,] 1.9769652648 1.8618763381           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,76]        [,77]        [,78]        [,79]        [,80]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,]           NA           NA           NA           NA           NA
#>   [8,]           NA           NA           NA           NA           NA
#>   [9,] 0.0004706477 0.0004416811           NA           NA           NA
#>  [10,] 0.0004827677 0.0004564338 0.0004393758           NA           NA
#>  [11,] 0.0005119776 0.0004881150 0.0004724030 0.0004650014 0.0004665391
#>  [12,] 0.0005625056 0.0005409132 0.0005262396 0.0005187384 0.0005191353
#>  [13,] 0.0006397895 0.0006202381 0.0006062250 0.0005981011 0.0005966983
#>  [14,] 0.0007507470 0.0007329929 0.0007191932 0.0007097993 0.0007057593
#>  [15,] 0.0009041009 0.0008879026 0.0008738015 0.0008623513 0.0008546287
#>  [16,] 0.0011107619 0.0010959007 0.0010809175 0.0010664701 0.0010537768
#>  [17,] 0.0013842747 0.0013705806 0.0013540722 0.0013355119 0.0013162760
#>  [18,] 0.0017413291 0.0017287120 0.0017099778 0.0016859935 0.0016583113
#>  [19,] 0.0022023370 0.0021908254 0.0021691154 0.0021381762 0.0020997578
#>  [20,] 0.0027920737 0.0027818622 0.0027563879 0.0027167181 0.0026648248
#>  [21,] 0.0035403776 0.0035318838 0.0035018340 0.0034513860 0.0033827615
#>  [22,] 0.0044828995 0.0044768330 0.0044413943 0.0043778206 0.0042886139
#>  [23,] 0.0056618875 0.0056593295 0.0056177135 0.0055383381 0.0054240207
#>  [24,] 0.0071269854 0.0071294824 0.0070809585 0.0069827488 0.0068380236
#>  [25,] 0.0089360197 0.0089456895 0.0088896247 0.0087691630 0.0085878684
#>  [26,] 0.0111557403 0.0111753893 0.0111112946 0.0109647506 0.0107397582
#>  [27,] 0.0138624732 0.0138957245 0.0138233063 0.0136464097 0.0133695184
#>  [28,] 0.0171426376 0.0171940663 0.0171132816 0.0169012952 0.0165631208
#>  [29,] 0.0210930728 0.0211683435 0.0210794565 0.0208271482 0.0204170110
#>  [30,] 0.0258211134 0.0259271152 0.0258307511 0.0255323649 0.0250381763
#>  [31,] 0.0314443520 0.0315893225 0.0314865144 0.0311357366 0.0305438861
#>  [32,] 0.0380900233 0.0382836527 0.0381758752 0.0377657965 0.0370610401
#>  [33,] 0.0458939503 0.0461474547 0.0460366379 0.0455597063 0.0447250591
#>  [34,] 0.0549989981 0.0553251492 0.0552136653 0.0546616278 0.0536782613
#>  [35,] 0.0655529910 0.0659660897 0.0658567028 0.0652205332 0.0640676811
#>  [36,] 0.0777060685 0.0782218476 0.0781176194 0.0773874275 0.0760423008
#>  [37,] 0.0916074724 0.0922429145 0.0921470564 0.0913119771 0.0897496917
#>  [38,] 0.1074017868 0.1081748445 0.1080905082 0.1071385675 0.1053320875
#>  [39,] 0.1252246809 0.1261538878 0.1260838881 0.1250018438 0.1229219443
#>  [40,] 0.1451982373 0.1463022014 0.1462486670 0.1450218251 0.1426370776
#>  [41,] 0.1674259856 0.1687227593 0.1686867098 0.1672987173 0.1645755028
#>  [42,] 0.1919877925 0.1934941210 0.1934749711 0.1919075889 0.1888101437
#>  [43,] 0.2189347937 0.2206652455 0.2206602440 0.2188931057 0.2153836042
#>  [44,] 0.2482845790 0.2502505724 0.2502541843 0.2482645485 0.2443032298
#>  [45,] 0.2800168621 0.2822256058 0.2822288547 0.2799913612 0.2755367020
#>  [46,] 0.3140698758 0.3165232507 0.3165130383 0.3139994803 0.3090084210
#>  [47,] 0.3503377311 0.3530311450 0.3529895741 0.3501686999 0.3445969239
#>  [48,] 0.3886689628 0.3915902174 0.3914939431 0.3883313011 0.3821335709
#>  [49,] 0.4288664531 0.4319946665 0.4318143058 0.4282721476 0.4214026932
#>  [50,] 0.4706888803 0.4739935107 0.4736931398 0.4697303926 0.4621433496
#>  [51,] 0.5138537809 0.5172937982 0.5168305661 0.5124028856 0.5040527717
#>  [52,] 0.5580422442 0.5615654932 0.5608893773 0.5559492861 0.5467915044
#>  [53,] 0.6029051807 0.6064479763 0.6055017001 0.5999988128 0.5899901615
#>  [54,] 0.6480710256 0.6515580112 0.6502771369 0.6441584672 0.6332576342
#>  [55,] 0.6931546596 0.6964989494 0.6948121510 0.6880224874 0.6761905003
#>  [56,] 0.7377672555 0.7408708700 0.7387003800 0.7311827114 0.7183833131
#>  [57,] 0.7815267013 0.7842812897 0.7815435019 0.7732394665 0.7594393803
#>  [58,] 0.8240682070 0.8263560332 0.8229622342 0.8138125585 0.7989816078
#>  [59,] 0.8650546797 0.8667498347 0.8626070230 0.8525519122 0.8366629604
#>  [60,] 0.9041864535 0.9051562402 0.9001679864 0.8891474245 0.8721761017
#>  [61,] 0.9412099890 0.9413164124 0.9353837003 0.9233376177 0.9052618096
#>  [62,] 0.9759252014 0.9750264851 0.9680484767 0.9549167431 0.9357158207
#>  [63,] 1.0081911476 1.0061431930 0.9980178512 0.9837400582 0.9633938425
#>  [64,] 1.0379298804 1.0345875803 1.0252120934 1.0097270979 0.9882145613
#>  [65,] 1.0651283696 1.0603466922 1.0496176462 1.0328628574 1.0101605806
#>  [66,] 1.0898384727 1.0834732399 1.0712864996 1.0531969062 1.0292773235
#>  [67,] 1.1121750178 1.1040833170 1.0903335908 1.0708405415 1.0456700243
#>  [68,] 1.1323121190 1.1223523073 1.1069323924 1.0859621610 1.0594990032
#>  [69,] 1.1504778845 1.1385091689 1.1213088947 1.0987810818 1.0709734671
#>  [70,] 1.1669476855 1.1528292933 1.1337342082 1.1095600487 1.0803440931
#>  [71,] 1.1820361406 1.1656261273 1.1445159988 1.1185966677 1.0878946404
#>  [72,] 1.1960879311 1.1772417051 1.1539889326 1.1262139563 1.0939327925
#>  [73,] 1.2094675062 1.1880361888 1.1625042522 1.1327501512 1.0987803750
#>  [74,] 1.2225476793 1.1983764488 1.1704185410 1.1385478427 1.1027630223
#>  [75,] 1.2356970634 1.2086236641 1.1780816764 1.1439424453 1.1061993029
#>  [76,] 1.2492662648 1.2191198872 1.1858239309 1.1492499721 1.1093892674
#>  [77,] 1.2635727650 1.2301735209 1.1939421784 1.1547540696 1.1126023716
#>  [78,] 1.2788844785 1.2420437076 1.2026852087 1.1606923122 1.1160647637
#>  [79,] 1.2954020994 1.2549237390 1.2122382506 1.1672418463 1.1199460146
#>  [80,] 1.3132405302 1.2689237699 1.2227069725 1.1745046342 1.1243455224
#>  [81,] 1.3324099322 1.2840533475 1.2341014407 1.1824927514 1.1292790208
#>  [82,] 1.3527972287 1.3002045435 1.2463207828 1.1911144447 1.1346658665
#>  [83,] 1.3741492007 1.3171367703 1.2591395807 1.2001619255 1.1403180351
#>  [84,] 1.3960586262 1.3344646527 1.2721972897 1.2093021276 1.1459319951
#>  [85,] 1.4179551630 1.3516505580 1.2849921971 1.2180718584 1.1510848163
#>  [86,] 1.4391028412 1.3680035345 1.2968815580 1.2258788813 1.1552359550
#>  [87,] 1.4586060465 1.3826864040 1.3070895305 1.2320104315 1.1577361083
#>  [88,] 1.4754257101 1.3947325757 1.3147243333 1.2356504539 1.1578443013
#>  [89,] 1.4884070261 1.4030737461 1.3188056413 1.2359064398 1.1547539469
#>  [90,] 1.4963193877 1.4065790144 1.3183026007 1.2318460990 1.1476279871
#>  [91,] 1.4979083525 1.4041050822 1.3121819946           NA           NA
#>  [92,] 1.4919583618 1.3945561438           NA           NA           NA
#>  [93,]           NA           NA           NA           NA           NA
#>  [94,]           NA           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,81]        [,82]        [,83]        [,84]       [,85]
#>   [1,]           NA           NA           NA           NA          NA
#>   [2,]           NA           NA           NA           NA          NA
#>   [3,]           NA           NA           NA           NA          NA
#>   [4,]           NA           NA           NA           NA          NA
#>   [5,]           NA           NA           NA           NA          NA
#>   [6,]           NA           NA           NA           NA          NA
#>   [7,]           NA           NA           NA           NA          NA
#>   [8,]           NA           NA           NA           NA          NA
#>   [9,]           NA           NA           NA           NA          NA
#>  [10,]           NA           NA           NA           NA          NA
#>  [11,]           NA           NA           NA           NA          NA
#>  [12,] 0.0005286529           NA           NA           NA          NA
#>  [13,] 0.0006033562 0.0006199585           NA           NA          NA
#>  [14,] 0.0007085474 0.0007202017 0.0007433708           NA          NA
#>  [15,] 0.0008522634 0.0008574773 0.0008731310 0.0009027789          NA
#>  [16,] 0.0010446484 0.0010415266 0.0010475298 0.0010665070 0.001103098
#>  [17,] 0.0012983867 0.0012845493 0.0012781965 0.0012835381 0.001305619
#>  [18,] 0.0016292017 0.0016016879 0.0015795852 0.0015675463 0.001571113
#>  [19,] 0.0020564226 0.0020115769 0.0019695035 0.0019353983 0.001915413
#>  [20,] 0.0026036151 0.0025369574 0.0024697047 0.0024077192 0.002357902
#>  [21,] 0.0032992745 0.0032053505 0.0031065374 0.0030095137 0.002922099
#>  [22,] 0.0041775691 0.0040497822 0.0039116458 0.0037708358 0.003636296
#>  [23,] 0.0052791223 0.0051095449 0.0049227053 0.0047274948 0.004534231
#>  [24,] 0.0066518104 0.0064309761 0.0061841758 0.0059217770 0.005655769
#>  [25,] 0.0083515501 0.0080682276 0.0077480468 0.0074031609 0.007047587
#>  [26,] 0.0104430415 0.0100839905 0.0096745395 0.0092289930 0.008763818
#>  [27,] 0.0130004225 0.0125501361 0.0120327290 0.0114650862 0.010866619
#>  [28,] 0.0161077862 0.0155482222 0.0149010365 0.0141861947 0.013426631
#>  [29,] 0.0198595047 0.0191698105 0.0183675393 0.0174763154 0.016523268
#>  [30,] 0.0243602949 0.0235165338 0.0225300386 0.0214287571 0.020244787
#>  [31,] 0.0297249650 0.0286998490 0.0274958238 0.0261459191 0.024688086
#>  [32,] 0.0360777706 0.0348404108 0.0333810697 0.0317387177 0.029958161
#>  [33,] 0.0435513216 0.0420670047 0.0403098071 0.0383256043 0.036167187
#>  [34,] 0.0522849806 0.0505149842 0.0484124128 0.0460311223 0.043433146
#>  [35,] 0.0624227106 0.0603241686 0.0578235787 0.0549839653 0.051877997
#>  [36,] 0.0741103445 0.0716361766 0.0686797336 0.0653145092 0.061625332
#>  [37,] 0.0874922718 0.0845911906 0.0811159147 0.0771518193 0.072797547
#>  [38,] 0.1027075659 0.0993241745 0.0952621115 0.0906201500 0.085512523
#>  [39,] 0.1198856063 0.1159606006 0.1112391352 0.1058349923 0.099879880
#>  [40,] 0.1391412862 0.1346117721 0.1291540990 0.1228987500 0.115996886
#>  [41,] 0.1605699306 0.1553698673 0.1490956314 0.1418961617 0.133944116
#>  [42,] 0.1842420884 0.1783028631 0.1711289776 0.1628896189 0.153781026
#>  [43,] 0.2101983920 0.2034495308 0.1952911732 0.1859145570 0.175541589
#>  [44,] 0.2384447084 0.2308147211 0.2215865041 0.2109751242 0.199230206
#>  [45,] 0.2689478241 0.2603651762 0.2499824800 0.2380403453 0.224818081
#>  [46,] 0.3016319112 0.2920261119 0.2804065573 0.2670410080 0.252240287
#>  [47,] 0.3363760241 0.3256788094 0.3127438427 0.2978674885 0.281393723
#>  [48,] 0.3730128488 0.3611594350 0.3468359852 0.3303687159 0.312136145
#>  [49,] 0.4113288984 0.3982592723 0.3824814329 0.3643524400 0.344286436
#>  [50,] 0.4510662928 0.4367264991 0.4194371798 0.3995869202 0.377626203
#>  [51,] 0.4919262007 0.4762695811 0.4574220656 0.4358040895 0.411902773
#>  [52,] 0.5335739428 0.5165622757 0.4961216208 0.4727041825 0.446833549
#>  [53,] 0.5756456747 0.5572501616 0.5351943664 0.5099617377 0.482111655
#>  [54,] 0.6177564812 0.5979585247 0.5742794024 0.5472328071 0.517412698
#>  [55,] 0.6595096303 0.6383013493 0.6130050371 0.5841631369 0.552402430
#>  [56,] 0.7005066638 0.6778910951 0.6509981456 0.6203970152 0.586745003
#>  [57,] 0.7403579387 0.7163488814 0.6878938902 0.6555864382 0.620111517
#>  [58,] 0.7786931966 0.7533146655 0.7233454046 0.6894002159 0.652188474
#>  [59,] 0.8151717221 0.7884569877 0.7570330328 0.7215326304 0.682685810
#>  [60,] 0.8494916588 0.8214818688 0.7886727298 0.7517112803 0.711344137
#>  [61,] 0.8813980934 0.8521404861 0.8180232713 0.7797037850 0.737940927
#>  [62,] 0.9106895744 0.8802353145 0.8448919820 0.8053230849 0.762295383
#>  [63,] 0.9372228178 0.9056245023 0.8691387771 0.8284311563 0.784271845
#>  [64,] 0.9609154450 0.9282243489 0.8906784012 0.8489410454 0.803781668
#>  [65,] 0.9817467046 0.9480098502 0.9094808489 0.8668172238 0.820783569
#>  [66,] 0.9997562256 0.9650133757 0.9255700450 0.8820743518 0.835282551
#>  [67,] 1.0150409421 0.9793216274 0.9390209407 0.8947746075 0.847327549
#>  [68,] 1.0277503948 0.9910710949 0.9499552409 0.9050237955 0.857008013
#>  [69,] 1.0380806622 1.0004422591 0.9585360116 0.9129664676 0.864449620
#>  [70,] 1.0462671831 1.0076528058 0.9649614170 0.9187802902 0.869809355
#>  [71,] 1.0525767176 1.0129500886 0.9694578096 0.9226698541 0.873270085
#>  [72,] 1.0572986496 1.0166030332 0.9722723465 0.9248600738 0.875034781
#>  [73,] 1.0607357694 1.0188936082 0.9736652333 0.9255892492 0.875320391
#>  [74,] 1.0631946047 1.0201079155 0.9739016274 0.9251017914 0.874351361
#>  [75,] 1.0649753002 1.0205268837 0.9732431628 0.9236405534 0.872352704
#>  [76,] 1.0663610015 1.0204165064 0.9719390188 0.9214386673 0.869542508
#>  [77,] 1.0676066828 1.0200175516 0.9702164483 0.9187107932 0.866123785
#>  [78,] 1.0689273995 1.0195347105 0.9682707209 0.9156437298 0.862275602
#>  [79,] 1.0704860291 1.0191252417 0.9662545362 0.9123864443 0.858143572
#>  [80,] 1.0723807193 1.0188873175 0.9642671069 0.9090397266 0.853829917
#>  [81,] 1.0746324524 1.0188484728 0.9623433121 0.9056458732 0.849383531
#>  [82,] 1.0771733766 1.0189547858 0.9604435406 0.9021790220 0.844790662
#>  [83,] 1.0798367965 1.0190616595 0.9584450740 0.8985369786 0.839967064
#>  [84,] 1.0823499433 1.0189272816 0.9561360582 0.8945355565 0.834752612
#>  [85,] 1.0843308149 1.0182099969 0.9532132423 0.8899065678 0.828909481
#>  [86,] 1.0852904440 1.0164708696 0.9492846961 0.8843006047          NA
#>  [87,] 1.0846418803 1.0131826299 0.9438786033           NA          NA
#>  [88,] 1.0817169365 1.0077459348           NA           NA          NA
#>  [89,] 1.0757913057           NA           NA           NA          NA
#>  [90,]           NA           NA           NA           NA          NA
#>  [91,]           NA           NA           NA           NA          NA
#>  [92,]           NA           NA           NA           NA          NA
#>  [93,]           NA           NA           NA           NA          NA
#>  [94,]           NA           NA           NA           NA          NA
#>  [95,]           NA           NA           NA           NA          NA
#>  [96,]           NA           NA           NA           NA          NA
#>  [97,]           NA           NA           NA           NA          NA
#>  [98,]           NA           NA           NA           NA          NA
#>  [99,]           NA           NA           NA           NA          NA
#> [100,]           NA           NA           NA           NA          NA
#>              [,86]       [,87]       [,88]       [,89]       [,90]       [,91]
#>   [1,]          NA          NA          NA          NA          NA          NA
#>   [2,]          NA          NA          NA          NA          NA          NA
#>   [3,]          NA          NA          NA          NA          NA          NA
#>   [4,]          NA          NA          NA          NA          NA          NA
#>   [5,]          NA          NA          NA          NA          NA          NA
#>   [6,]          NA          NA          NA          NA          NA          NA
#>   [7,]          NA          NA          NA          NA          NA          NA
#>   [8,]          NA          NA          NA          NA          NA          NA
#>   [9,]          NA          NA          NA          NA          NA          NA
#>  [10,]          NA          NA          NA          NA          NA          NA
#>  [11,]          NA          NA          NA          NA          NA          NA
#>  [12,]          NA          NA          NA          NA          NA          NA
#>  [13,]          NA          NA          NA          NA          NA          NA
#>  [14,]          NA          NA          NA          NA          NA          NA
#>  [15,]          NA          NA          NA          NA          NA          NA
#>  [16,]          NA          NA          NA          NA          NA          NA
#>  [17,] 0.001350381          NA          NA          NA          NA          NA
#>  [18,] 0.001596773 0.001652021          NA          NA          NA          NA
#>  [19,] 0.001916704 0.001947485 0.002017083          NA          NA          NA
#>  [20,] 0.002328226 0.002327784 0.002366825 0.002456795          NA          NA
#>  [21,] 0.002853268 0.002813181 0.002813205 0.002865947 0.002985259          NA
#>  [22,] 0.003518230 0.003428095 0.003378613 0.003383783 0.003458877          NA
#>  [23,] 0.004354613 0.004201684 0.004089808 0.004034652 0.004053175 0.004163581
#>  [24,] 0.005399674 0.005168459 0.004978476 0.004847405 0.004794211 0.004839092
#>  [25,] 0.006697059 0.006368878 0.006081798 0.005855916 0.005712596 0.005674385
#>  [26,] 0.008297418 0.007849920 0.007442969 0.007099569 0.006843943 0.006701415
#>  [27,] 0.010258948 0.009665595 0.009111685 0.008623699 0.008229271 0.007957008
#>  [28,] 0.012647822 0.011877354 0.011144519 0.010479953 0.009915340 0.009483171
#>  [29,] 0.015538469 0.014554355 0.013605181 0.012726524 0.011954876 0.011327302
#>  [30,] 0.019013650 0.017773538 0.016564590 0.015428240 0.014406652 0.013542277
#>  [31,] 0.023164271 0.021619461 0.020100739 0.018656436 0.017335394 0.016186371
#>  [32,] 0.028088886 0.026183847 0.024298277 0.022488597 0.020811460 0.019322990
#>  [33,] 0.033892829 0.031564783 0.029247791 0.027007701 0.024910269 0.023020168
#>  [34,] 0.040686944 0.037865548 0.035044726 0.032301258 0.029711433 0.027349810
#>  [35,] 0.048585862 0.045193017 0.041787931 0.038459981 0.035297579 0.032386643
#>  [36,] 0.057705813 0.053655630 0.049577798 0.045576107 0.041752839 0.038206883
#>  [37,] 0.068161969 0.063360932 0.058513996 0.053741338 0.049161001 0.044886597
#>  [38,] 0.080065329 0.074412682 0.068692824 0.063044437 0.057603349 0.052499775
#>  [39,] 0.093519217 0.086907598 0.080204215 0.073568501 0.067156211 0.061116153
#>  [40,] 0.108615431 0.100931784 0.093128461 0.085387981 0.077888275 0.070798815
#>  [41,] 0.125430186 0.116556966 0.107532739 0.098565528 0.089857743 0.081601661
#>  [42,] 0.144019955 0.133836629 0.123467574 0.113148763 0.103109421 0.093566801
#>  [43,] 0.164417389 0.152802229 0.140963348 0.129167100 0.117671854 0.106721990
#>  [44,] 0.186627479 0.173459634 0.160027028 0.146628765 0.133554623 0.121078214
#>  [45,] 0.210624173 0.195785984 0.180639276 0.165518154 0.150745957 0.136627527
#>  [46,] 0.236347625 0.219727136 0.202752095 0.185793679 0.169210770 0.153341288
#>  [47,] 0.263702290 0.245195897 0.226287194 0.207386260 0.188889275 0.171168881
#>  [48,] 0.292556018 0.272071175 0.251135192 0.230198576 0.209696276 0.190037043
#>  [49,] 0.322740307 0.300198201 0.277155793 0.254105186 0.231521225 0.209849861
#>  [50,] 0.354051793 0.329389885 0.304179003 0.278953586 0.254229124 0.230489503
#>  [51,] 0.386255031 0.359429369 0.332007418 0.304566235 0.277662264 0.251817698
#>  [52,] 0.419086550 0.390073731 0.360419568 0.330743509 0.301642814 0.273677939
#>  [53,] 0.452260080 0.421058771 0.389174226 0.357267540 0.325976165 0.295898369
#>  [54,] 0.485472822 0.452104733 0.418015569 0.383906793 0.350454947 0.318295247
#>  [55,] 0.518412517 0.482922760 0.446678988 0.410421231 0.374863559 0.340676864
#>  [56,] 0.550765073 0.513221839 0.474897339 0.436567876 0.398983046 0.362847785
#>  [57,] 0.582222423 0.542715951 0.502407368 0.462106516 0.422596128 0.384613218
#>  [58,] 0.612490303 0.571131133 0.528956067 0.486805364 0.445492181 0.405783373
#>  [59,] 0.641295603 0.598212160 0.554306673 0.510446407 0.467471976 0.426177628
#>  [60,] 0.668393007 0.623728562 0.578244096 0.532830266 0.488352009 0.445628371
#>  [61,] 0.693570645 0.647479763 0.600579564 0.553780385 0.507968271 0.463984396
#>  [62,] 0.716654546 0.669299150 0.621154342 0.573146433 0.526179372 0.481113784
#>  [63,] 0.737511781 0.689056975 0.639842433 0.590806846 0.542868958 0.496906200
#>  [64,] 0.756052214 0.706662041 0.656552237 0.606670495 0.557947399 0.511274629
#>  [65,] 0.772228909 0.722062214 0.671227213 0.620677515 0.571352798 0.524156538
#>  [66,] 0.786037280 0.735243848 0.683845613 0.632799358 0.583051360 0.535514523
#>  [67,] 0.797513124 0.746230258 0.694419409 0.643038184 0.593037192 0.545336473
#>  [68,] 0.806729736 0.755079399 0.702992555 0.651425661 0.601331606 0.553635278
#>  [69,] 0.813794281 0.761880918 0.709638693 0.658021287 0.607981964 0.560448097
#>  [70,] 0.818843604 0.766752704 0.714458403 0.662910264 0.613060078 0.565835154
#>  [71,] 0.822039610 0.769837024 0.717576045 0.666200946 0.616660131 0.569877998
#>  [72,] 0.823564272 0.771296293 0.719136180 0.668021797 0.618896041 0.572677109
#>  [73,] 0.823614290 0.771308415 0.719299507 0.668517777 0.619898150 0.574348749
#>  [74,] 0.822395328 0.770061647 0.718238200 0.667846023 0.619809088 0.575020876
#>  [75,] 0.820115723 0.767748817 0.716130507 0.666170674 0.618778695 0.574828035
#>  [76,] 0.816979548 0.764560793 0.713154483 0.663656727 0.616957885 0.573905145
#>  [77,] 0.813178905 0.760679098 0.709480773 0.660462873 0.614491436 0.572380203
#>  [78,] 0.808885443 0.756267646 0.705264452 0.656733350 0.611509808 0.570366054
#>  [79,] 0.804241151 0.751463717 0.700636082 0.652589013 0.608120217          NA
#>  [80,] 0.799348691 0.746368450 0.695692290 0.648117982 0.604397390          NA
#>  [81,] 0.794261710 0.741037321 0.690486379 0.643366412          NA          NA
#>  [82,] 0.788975779 0.735471280 0.685019672          NA          NA          NA
#>  [83,] 0.783420790 0.729609389          NA          NA          NA          NA
#>  [84,] 0.777455813          NA          NA          NA          NA          NA
#>  [85,]          NA          NA          NA          NA          NA          NA
#>  [86,]          NA          NA          NA          NA          NA          NA
#>  [87,]          NA          NA          NA          NA          NA          NA
#>  [88,]          NA          NA          NA          NA          NA          NA
#>  [89,]          NA          NA          NA          NA          NA          NA
#>  [90,]          NA          NA          NA          NA          NA          NA
#>  [91,]          NA          NA          NA          NA          NA          NA
#>  [92,]          NA          NA          NA          NA          NA          NA
#>  [93,]          NA          NA          NA          NA          NA          NA
#>  [94,]          NA          NA          NA          NA          NA          NA
#>  [95,]          NA          NA          NA          NA          NA          NA
#>  [96,]          NA          NA          NA          NA          NA          NA
#>  [97,]          NA          NA          NA          NA          NA          NA
#>  [98,]          NA          NA          NA          NA          NA          NA
#>  [99,]          NA          NA          NA          NA          NA          NA
#> [100,]          NA          NA          NA          NA          NA          NA
#>              [,92]       [,93]       [,94]      [,95]      [,96]      [,97]
#>   [1,]          NA          NA          NA         NA         NA         NA
#>   [2,]          NA          NA          NA         NA         NA         NA
#>   [3,]          NA          NA          NA         NA         NA         NA
#>   [4,]          NA          NA          NA         NA         NA         NA
#>   [5,]          NA          NA          NA         NA         NA         NA
#>   [6,]          NA          NA          NA         NA         NA         NA
#>   [7,]          NA          NA          NA         NA         NA         NA
#>   [8,]          NA          NA          NA         NA         NA         NA
#>   [9,]          NA          NA          NA         NA         NA         NA
#>  [10,]          NA          NA          NA         NA         NA         NA
#>  [11,]          NA          NA          NA         NA         NA         NA
#>  [12,]          NA          NA          NA         NA         NA         NA
#>  [13,]          NA          NA          NA         NA         NA         NA
#>  [14,]          NA          NA          NA         NA         NA         NA
#>  [15,]          NA          NA          NA         NA         NA         NA
#>  [16,]          NA          NA          NA         NA         NA         NA
#>  [17,]          NA          NA          NA         NA         NA         NA
#>  [18,]          NA          NA          NA         NA         NA         NA
#>  [19,]          NA          NA          NA         NA         NA         NA
#>  [20,]          NA          NA          NA         NA         NA         NA
#>  [21,]          NA          NA          NA         NA         NA         NA
#>  [22,]          NA          NA          NA         NA         NA         NA
#>  [23,]          NA          NA          NA         NA         NA         NA
#>  [24,] 0.005003362          NA          NA         NA         NA         NA
#>  [25,] 0.005764893          NA          NA         NA         NA         NA
#>  [26,] 0.006698272 0.006861550          NA         NA         NA         NA
#>  [27,] 0.007836328 0.007897230 0.008169944         NA         NA         NA
#>  [28,] 0.009216526 0.009148829 0.009313500         NA         NA         NA
#>  [29,] 0.010881170 0.010653867 0.010682445 0.01100306         NA         NA
#>  [30,] 0.012877488 0.012454260 0.012313792 0.01249596         NA         NA
#>  [31,] 0.015257577 0.014596287 0.014248441 0.01425810         NA         NA
#>  [32,] 0.018078176 0.017130409 0.016531039 0.01632884 0.01656919         NA
#>  [33,] 0.021400237 0.020110897 0.019209671 0.01875064 0.01878364         NA
#>  [34,] 0.025288263 0.023595277 0.022335395 0.02156866 0.02134987 0.02172726
#>  [35,] 0.029809403 0.027643544 0.025961570 0.02483023 0.02430977 0.02445275
#>  [36,] 0.035032275 0.032317149 0.030142999 0.02858408 0.02770668 0.02756800
#>  [37,] 0.041025536 0.037677754 0.034934852 0.03287946 0.03158454 0.03111232
#>  [38,] 0.047856180 0.043785755 0.040391410 0.03776508 0.03598708 0.03512506
#>  [39,] 0.055587627 0.050698617 0.046564612 0.04328786 0.04095670 0.03964469
#>  [40,] 0.064277602 0.058469020 0.053502469 0.04949154 0.04653338 0.04470784
#>  [41,] 0.073975899 0.067142903 0.061247357 0.05641527 0.05275337 0.05034830
#>  [42,] 0.084722078 0.076757444 0.069834267 0.06409208 0.05964796 0.05659585
#>  [43,] 0.096543185 0.087339055 0.079289054 0.07254733 0.06724214 0.06347519
#>  [44,] 0.109451604 0.098901485 0.089626772 0.08179733 0.07555338 0.07100488
#>  [45,] 0.123443129 0.111444106 0.100850166 0.09184796 0.08459042 0.07919628
#>  [46,] 0.138495370 0.124950489 0.112948394 0.10269352 0.09435231 0.08805268
#>  [47,] 0.154566588 0.139387333 0.125896058 0.11431593 0.10482758 0.09756858
#>  [48,] 0.171595047 0.154703849 0.139652603 0.12668405 0.11599368 0.10772914
#>  [49,] 0.189498948 0.170831633 0.154162140 0.13975354 0.12781675 0.11850989
#>  [50,] 0.208177007 0.187685086 0.169353730 0.15346696 0.14025164 0.12987668
#>  [51,] 0.227509665 0.205162390 0.185142131 0.16775434 0.15324227 0.14178589
#>  [52,] 0.247360942 0.223147028 0.201429019 0.18253416 0.16672239 0.15418497
#>  [53,] 0.267580879 0.241509807 0.218104633 0.19771459 0.18061654 0.16701315
#>  [54,] 0.288008479 0.260111327 0.235049813 0.21319520 0.19484138 0.18020247
#>  [55,] 0.308475065 0.278804809 0.252138344 0.22886886 0.20930724 0.19367895
#>  [56,] 0.328807904 0.297439167 0.269239540 0.24462386 0.22391984 0.20736405
#>  [57,] 0.348833984 0.315862236 0.286220964 0.26034622 0.23858218 0.22117612
#>  [58,] 0.368383788 0.333924021 0.302951208 0.27592199 0.25319650 0.23503204
#>  [59,] 0.387294940 0.351479862 0.319302634 0.29123967 0.26766629 0.24884888
#>  [60,] 0.405415605 0.368393444 0.335154009 0.30619246 0.28189825 0.26254558
#>  [61,] 0.422607549 0.384539537 0.350392961 0.32068045 0.29580419 0.27604450
#>  [62,] 0.438748787 0.399806441 0.364918225 0.33461264 0.30930284 0.28927304
#>  [63,] 0.453735793 0.414098096 0.378641618 0.34790879 0.32232145 0.30216497
#>  [64,] 0.467485250 0.427335819 0.391489739 0.36050099 0.33479728 0.31466168
#>  [65,] 0.479935348 0.439459689 0.403405366 0.37233502 0.34667875 0.32671313
#>  [66,] 0.491046647 0.450429548 0.414348509 0.38337134 0.35792633 0.33827854
#>  [67,] 0.500802518 0.460225623 0.424297101 0.39358575 0.36851302 0.34932662
#>  [68,] 0.509209158 0.468848725 0.433247254 0.40296958 0.37842442         NA
#>  [69,] 0.516295153 0.476319969 0.441213010 0.41152933 0.38765814         NA
#>  [70,] 0.522110526 0.482679938 0.448225471 0.41928571         NA         NA
#>  [71,] 0.526725186 0.487987171 0.454331210 0.42627178         NA         NA
#>  [72,] 0.530226639 0.492315844 0.459589813 0.43253036         NA         NA
#>  [73,] 0.532716849 0.495752533 0.464070461         NA         NA         NA
#>  [74,] 0.534308093 0.498391922 0.467847463         NA         NA         NA
#>  [75,] 0.535117737 0.500331430          NA         NA         NA         NA
#>  [76,] 0.535261900          NA          NA         NA         NA         NA
#>  [77,] 0.534848071          NA          NA         NA         NA         NA
#>  [78,]          NA          NA          NA         NA         NA         NA
#>  [79,]          NA          NA          NA         NA         NA         NA
#>  [80,]          NA          NA          NA         NA         NA         NA
#>  [81,]          NA          NA          NA         NA         NA         NA
#>  [82,]          NA          NA          NA         NA         NA         NA
#>  [83,]          NA          NA          NA         NA         NA         NA
#>  [84,]          NA          NA          NA         NA         NA         NA
#>  [85,]          NA          NA          NA         NA         NA         NA
#>  [86,]          NA          NA          NA         NA         NA         NA
#>  [87,]          NA          NA          NA         NA         NA         NA
#>  [88,]          NA          NA          NA         NA         NA         NA
#>  [89,]          NA          NA          NA         NA         NA         NA
#>  [90,]          NA          NA          NA         NA         NA         NA
#>  [91,]          NA          NA          NA         NA         NA         NA
#>  [92,]          NA          NA          NA         NA         NA         NA
#>  [93,]          NA          NA          NA         NA         NA         NA
#>  [94,]          NA          NA          NA         NA         NA         NA
#>  [95,]          NA          NA          NA         NA         NA         NA
#>  [96,]          NA          NA          NA         NA         NA         NA
#>  [97,]          NA          NA          NA         NA         NA         NA
#>  [98,]          NA          NA          NA         NA         NA         NA
#>  [99,]          NA          NA          NA         NA         NA         NA
#> [100,]          NA          NA          NA         NA         NA         NA
#>             [,98]      [,99] [,100]
#>   [1,]         NA         NA     NA
#>   [2,]         NA         NA     NA
#>   [3,]         NA         NA     NA
#>   [4,]         NA         NA     NA
#>   [5,]         NA         NA     NA
#>   [6,]         NA         NA     NA
#>   [7,]         NA         NA     NA
#>   [8,]         NA         NA     NA
#>   [9,]         NA         NA     NA
#>  [10,]         NA         NA     NA
#>  [11,]         NA         NA     NA
#>  [12,]         NA         NA     NA
#>  [13,]         NA         NA     NA
#>  [14,]         NA         NA     NA
#>  [15,]         NA         NA     NA
#>  [16,]         NA         NA     NA
#>  [17,]         NA         NA     NA
#>  [18,]         NA         NA     NA
#>  [19,]         NA         NA     NA
#>  [20,]         NA         NA     NA
#>  [21,]         NA         NA     NA
#>  [22,]         NA         NA     NA
#>  [23,]         NA         NA     NA
#>  [24,]         NA         NA     NA
#>  [25,]         NA         NA     NA
#>  [26,]         NA         NA     NA
#>  [27,]         NA         NA     NA
#>  [28,]         NA         NA     NA
#>  [29,]         NA         NA     NA
#>  [30,]         NA         NA     NA
#>  [31,]         NA         NA     NA
#>  [32,]         NA         NA     NA
#>  [33,]         NA         NA     NA
#>  [34,]         NA         NA     NA
#>  [35,]         NA         NA     NA
#>  [36,]         NA         NA     NA
#>  [37,] 0.03151244         NA     NA
#>  [38,] 0.03523227         NA     NA
#>  [39,] 0.03940882         NA     NA
#>  [40,] 0.04407589         NA     NA
#>  [41,] 0.04926513 0.04954447     NA
#>  [42,] 0.05500509 0.05491765     NA
#>  [43,] 0.06132029 0.06082059     NA
#>  [44,] 0.06823028 0.06727378     NA
#>  [45,] 0.07574877 0.07429299     NA
#>  [46,] 0.08388285 0.08188860     NA
#>  [47,] 0.09263228 0.09006496     NA
#>  [48,] 0.10198903 0.09881992     NA
#>  [49,] 0.11193691 0.10814444     NA
#>  [50,] 0.12245146 0.11802246     NA
#>  [51,] 0.13350007 0.12843077     NA
#>  [52,] 0.14504224 0.13933929     NA
#>  [53,] 0.15703014 0.15071130     NA
#>  [54,] 0.16940935 0.16250396     NA
#>  [55,] 0.18211976 0.17466901     NA
#>  [56,] 0.19509664 0.18715347     NA
#>  [57,] 0.20827186 0.19990059     NA
#>  [58,] 0.22157512 0.21285081     NA
#>  [59,] 0.23493535 0.22594273     NA
#>  [60,] 0.24828200 0.23911421     NA
#>  [61,] 0.26154639         NA     NA
#>  [62,] 0.27466293         NA     NA
#>  [63,] 0.28757025         NA     NA
#>  [64,] 0.30021214         NA     NA
#>  [65,]         NA         NA     NA
#>  [66,]         NA         NA     NA
#>  [67,]         NA         NA     NA
#>  [68,]         NA         NA     NA
#>  [69,]         NA         NA     NA
#>  [70,]         NA         NA     NA
#>  [71,]         NA         NA     NA
#>  [72,]         NA         NA     NA
#>  [73,]         NA         NA     NA
#>  [74,]         NA         NA     NA
#>  [75,]         NA         NA     NA
#>  [76,]         NA         NA     NA
#>  [77,]         NA         NA     NA
#>  [78,]         NA         NA     NA
#>  [79,]         NA         NA     NA
#>  [80,]         NA         NA     NA
#>  [81,]         NA         NA     NA
#>  [82,]         NA         NA     NA
#>  [83,]         NA         NA     NA
#>  [84,]         NA         NA     NA
#>  [85,]         NA         NA     NA
#>  [86,]         NA         NA     NA
#>  [87,]         NA         NA     NA
#>  [88,]         NA         NA     NA
#>  [89,]         NA         NA     NA
#>  [90,]         NA         NA     NA
#>  [91,]         NA         NA     NA
#>  [92,]         NA         NA     NA
#>  [93,]         NA         NA     NA
#>  [94,]         NA         NA     NA
#>  [95,]         NA         NA     NA
#>  [96,]         NA         NA     NA
#>  [97,]         NA         NA     NA
#>  [98,]         NA         NA     NA
#>  [99,]         NA         NA     NA
#> [100,]         NA         NA     NA
#> 
#> $kernel
#> [1] "vmf"
#> 
#> $halfwidth
#> [1] 18.24185
#> 
#> attr(,"class")
#> [1] "list"        "sph_density"

# Von Mises-Fisher Kernel density with a fixed bandwidth
density(x = test, n = 100, vmf_hw = 10)
#> $x
#>   [1] -1.00000000 -0.97979798 -0.95959596 -0.93939394 -0.91919192 -0.89898990
#>   [7] -0.87878788 -0.85858586 -0.83838384 -0.81818182 -0.79797980 -0.77777778
#>  [13] -0.75757576 -0.73737374 -0.71717172 -0.69696970 -0.67676768 -0.65656566
#>  [19] -0.63636364 -0.61616162 -0.59595960 -0.57575758 -0.55555556 -0.53535354
#>  [25] -0.51515152 -0.49494949 -0.47474747 -0.45454545 -0.43434343 -0.41414141
#>  [31] -0.39393939 -0.37373737 -0.35353535 -0.33333333 -0.31313131 -0.29292929
#>  [37] -0.27272727 -0.25252525 -0.23232323 -0.21212121 -0.19191919 -0.17171717
#>  [43] -0.15151515 -0.13131313 -0.11111111 -0.09090909 -0.07070707 -0.05050505
#>  [49] -0.03030303 -0.01010101  0.01010101  0.03030303  0.05050505  0.07070707
#>  [55]  0.09090909  0.11111111  0.13131313  0.15151515  0.17171717  0.19191919
#>  [61]  0.21212121  0.23232323  0.25252525  0.27272727  0.29292929  0.31313131
#>  [67]  0.33333333  0.35353535  0.37373737  0.39393939  0.41414141  0.43434343
#>  [73]  0.45454545  0.47474747  0.49494949  0.51515152  0.53535354  0.55555556
#>  [79]  0.57575758  0.59595960  0.61616162  0.63636364  0.65656566  0.67676768
#>  [85]  0.69696970  0.71717172  0.73737374  0.75757576  0.77777778  0.79797980
#>  [91]  0.81818182  0.83838384  0.85858586  0.87878788  0.89898990  0.91919192
#>  [97]  0.93939394  0.95959596  0.97979798  1.00000000
#> 
#> $y
#>   [1] -1.00000000 -0.97979798 -0.95959596 -0.93939394 -0.91919192 -0.89898990
#>   [7] -0.87878788 -0.85858586 -0.83838384 -0.81818182 -0.79797980 -0.77777778
#>  [13] -0.75757576 -0.73737374 -0.71717172 -0.69696970 -0.67676768 -0.65656566
#>  [19] -0.63636364 -0.61616162 -0.59595960 -0.57575758 -0.55555556 -0.53535354
#>  [25] -0.51515152 -0.49494949 -0.47474747 -0.45454545 -0.43434343 -0.41414141
#>  [31] -0.39393939 -0.37373737 -0.35353535 -0.33333333 -0.31313131 -0.29292929
#>  [37] -0.27272727 -0.25252525 -0.23232323 -0.21212121 -0.19191919 -0.17171717
#>  [43] -0.15151515 -0.13131313 -0.11111111 -0.09090909 -0.07070707 -0.05050505
#>  [49] -0.03030303 -0.01010101  0.01010101  0.03030303  0.05050505  0.07070707
#>  [55]  0.09090909  0.11111111  0.13131313  0.15151515  0.17171717  0.19191919
#>  [61]  0.21212121  0.23232323  0.25252525  0.27272727  0.29292929  0.31313131
#>  [67]  0.33333333  0.35353535  0.37373737  0.39393939  0.41414141  0.43434343
#>  [73]  0.45454545  0.47474747  0.49494949  0.51515152  0.53535354  0.55555556
#>  [79]  0.57575758  0.59595960  0.61616162  0.63636364  0.65656566  0.67676768
#>  [85]  0.69696970  0.71717172  0.73737374  0.75757576  0.77777778  0.79797980
#>  [91]  0.81818182  0.83838384  0.85858586  0.87878788  0.89898990  0.91919192
#>  [97]  0.93939394  0.95959596  0.97979798  1.00000000
#> 
#> $density
#>        [,1]      [,2]      [,3]      [,4]      [,5]      [,6]      [,7]
#>   [1,]   NA        NA        NA        NA        NA        NA        NA
#>   [2,]   NA        NA        NA        NA        NA        NA        NA
#>   [3,]   NA        NA        NA        NA        NA        NA        NA
#>   [4,]   NA        NA        NA        NA        NA        NA        NA
#>   [5,]   NA        NA        NA        NA        NA        NA        NA
#>   [6,]   NA        NA        NA        NA        NA        NA        NA
#>   [7,]   NA        NA        NA        NA        NA        NA        NA
#>   [8,]   NA        NA        NA        NA        NA        NA        NA
#>   [9,]   NA        NA        NA        NA        NA        NA        NA
#>  [10,]   NA        NA        NA        NA        NA        NA        NA
#>  [11,]   NA        NA        NA        NA        NA        NA        NA
#>  [12,]   NA        NA        NA        NA        NA        NA        NA
#>  [13,]   NA        NA        NA        NA        NA        NA        NA
#>  [14,]   NA        NA        NA        NA        NA        NA        NA
#>  [15,]   NA        NA        NA        NA        NA        NA        NA
#>  [16,]   NA        NA        NA        NA        NA        NA        NA
#>  [17,]   NA        NA        NA        NA        NA        NA        NA
#>  [18,]   NA        NA        NA        NA        NA        NA        NA
#>  [19,]   NA        NA        NA        NA        NA        NA        NA
#>  [20,]   NA        NA        NA        NA        NA        NA        NA
#>  [21,]   NA        NA        NA        NA        NA        NA        NA
#>  [22,]   NA        NA        NA        NA        NA        NA        NA
#>  [23,]   NA        NA        NA        NA        NA        NA        NA
#>  [24,]   NA        NA        NA        NA        NA        NA        NA
#>  [25,]   NA        NA        NA        NA        NA        NA        NA
#>  [26,]   NA        NA        NA        NA        NA        NA        NA
#>  [27,]   NA        NA        NA        NA        NA        NA 0.5533330
#>  [28,]   NA        NA        NA        NA        NA        NA 0.6143309
#>  [29,]   NA        NA        NA        NA        NA 0.6264405 0.6915958
#>  [30,]   NA        NA        NA        NA        NA 0.7028644 0.7840137
#>  [31,]   NA        NA        NA        NA        NA 0.7924173 0.8894231
#>  [32,]   NA        NA        NA        NA 0.7894005 0.8924947 1.0046423
#>  [33,]   NA        NA        NA        NA 0.8779379 0.9996300 1.1256001
#>  [34,]   NA        NA        NA 0.8530331 0.9708288 1.1096596 1.2475602
#>  [35,]   NA        NA        NA 0.9274661 1.0641090 1.2179685 1.3654183
#>  [36,]   NA        NA        NA 1.0003831 1.1535801 1.3197955 1.4740481
#>  [37,]   NA        NA 0.9341475 1.0682438 1.2351063 1.4105724 1.5686657
#>  [38,]   NA        NA 0.9801213 1.1277438 1.3049293 1.4862684 1.6451845
#>  [39,]   NA        NA 1.0183022 1.1760881 1.3599725 1.5437086 1.7005299
#>  [40,]   NA        NA 1.0468977 1.2112410 1.3981065 1.5808405 1.7328897
#>  [41,]   NA 0.9391990 1.0648799 1.2321265 1.4183519 1.5969231 1.7418782
#>  [42,]   NA 0.9438010 1.0721191 1.2387607 1.4209980 1.5926235 1.7286011
#>  [43,]   NA 0.9415512 1.0694497 1.2323021 1.4076284 1.5700103 1.6956155
#>  [44,]   NA 0.9338739 1.0586615 1.2150136 1.3810490 1.5324457 1.6467889
#>  [45,]   NA 0.9229335 1.0424155 1.1901403 1.3451249 1.4843849 1.5870681
#>  [46,]   NA 0.9115245 1.0240922 1.1617131 1.3045412 1.4310998 1.5221779
#>  [47,]   NA 0.9029106 1.0075863 1.1342971 1.2645085 1.3783524 1.4582754
#>  [48,]   NA 0.9006295 0.9970655 1.1127057 1.2304389 1.3320429 1.4015846
#>  [49,]   NA 0.9082785 0.9967151 1.1017059 1.2076192 1.2978617 1.3580422
#>  [50,]   NA 0.9292985 1.0104880 1.1057379 1.2009070 1.2809727 1.3329785
#>  [51,]   NA 0.9667727 1.0418801 1.1286709 1.2144719 1.2857480 1.3308548
#>  [52,]   NA 1.0232509 1.0937442 1.1736085 1.2515984 1.3155720 1.3550741
#>  [53,]   NA 1.1006114 1.1681523 1.2427561 1.3145597 1.3727244 1.4078722
#>  [54,]   NA 1.1999615 1.2663103 1.3373518 1.4045655 1.4583430 1.4902942
#>  [55,]   NA 1.3215810 1.3885244 1.4576585 1.5217798 1.5724634 1.6022487
#>  [56,]   NA 1.4649024 1.5342121 1.6030088 1.6653986 1.7141238 1.7426316
#>  [57,]   NA 1.6285267 1.7019507 1.7718912 1.8337721 1.8815193 1.9095027
#>  [58,]   NA 1.8102658 1.8895529 1.9620627 2.0245568 2.0721867 2.1002945
#>  [59,]   NA 2.0072078 2.0941585 2.1706747 2.2348755 2.2831975 2.3120321
#>  [60,]   NA 2.2157997 2.3123349 2.3943974 2.4614712 2.5113409 2.5415396
#>  [61,]   NA        NA 2.5401779 2.6295338 2.7008390 2.7532766 2.7856140
#>  [62,]   NA        NA 2.7734106 2.8721150 2.9493266 3.0056453 3.0411488
#>  [63,]   NA        NA 3.0074766 3.1179761 3.2031974 3.2651287 3.3051965
#>  [64,]   NA        NA 3.2376297 3.3628107 3.4586590 3.5284581 3.5749689
#>  [65,]   NA        NA        NA 3.6022110 3.7118592 3.7923780 3.8477773
#>  [66,]   NA        NA        NA 3.8316957 3.9588604 4.0535728 4.1209257
#>  [67,]   NA        NA        NA 4.0467348 4.1956017 4.3085725 4.3915712
#>  [68,]   NA        NA        NA        NA 4.4178606 4.5536513 4.6565704
#>  [69,]   NA        NA        NA        NA 4.6212246 4.7847342 4.9123281
#>  [70,]   NA        NA        NA        NA        NA 4.9973285 5.1546678
#>  [71,]   NA        NA        NA        NA        NA 5.1864942 5.3787401
#>  [72,]   NA        NA        NA        NA        NA 5.3468742 5.5789898
#>  [73,]   NA        NA        NA        NA        NA        NA 5.7492045
#>  [74,]   NA        NA        NA        NA        NA        NA 5.8826734
#>  [75,]   NA        NA        NA        NA        NA        NA        NA
#>  [76,]   NA        NA        NA        NA        NA        NA        NA
#>  [77,]   NA        NA        NA        NA        NA        NA        NA
#>  [78,]   NA        NA        NA        NA        NA        NA        NA
#>  [79,]   NA        NA        NA        NA        NA        NA        NA
#>  [80,]   NA        NA        NA        NA        NA        NA        NA
#>  [81,]   NA        NA        NA        NA        NA        NA        NA
#>  [82,]   NA        NA        NA        NA        NA        NA        NA
#>  [83,]   NA        NA        NA        NA        NA        NA        NA
#>  [84,]   NA        NA        NA        NA        NA        NA        NA
#>  [85,]   NA        NA        NA        NA        NA        NA        NA
#>  [86,]   NA        NA        NA        NA        NA        NA        NA
#>  [87,]   NA        NA        NA        NA        NA        NA        NA
#>  [88,]   NA        NA        NA        NA        NA        NA        NA
#>  [89,]   NA        NA        NA        NA        NA        NA        NA
#>  [90,]   NA        NA        NA        NA        NA        NA        NA
#>  [91,]   NA        NA        NA        NA        NA        NA        NA
#>  [92,]   NA        NA        NA        NA        NA        NA        NA
#>  [93,]   NA        NA        NA        NA        NA        NA        NA
#>  [94,]   NA        NA        NA        NA        NA        NA        NA
#>  [95,]   NA        NA        NA        NA        NA        NA        NA
#>  [96,]   NA        NA        NA        NA        NA        NA        NA
#>  [97,]   NA        NA        NA        NA        NA        NA        NA
#>  [98,]   NA        NA        NA        NA        NA        NA        NA
#>  [99,]   NA        NA        NA        NA        NA        NA        NA
#> [100,]   NA        NA        NA        NA        NA        NA        NA
#>             [,8]      [,9]     [,10]     [,11]     [,12]     [,13]     [,14]
#>   [1,]        NA        NA        NA        NA        NA        NA        NA
#>   [2,]        NA        NA        NA        NA        NA        NA        NA
#>   [3,]        NA        NA        NA        NA        NA        NA        NA
#>   [4,]        NA        NA        NA        NA        NA        NA        NA
#>   [5,]        NA        NA        NA        NA        NA        NA        NA
#>   [6,]        NA        NA        NA        NA        NA        NA        NA
#>   [7,]        NA        NA        NA        NA        NA        NA        NA
#>   [8,]        NA        NA        NA        NA        NA        NA        NA
#>   [9,]        NA        NA        NA        NA        NA        NA        NA
#>  [10,]        NA        NA        NA        NA        NA        NA        NA
#>  [11,]        NA        NA        NA        NA        NA        NA        NA
#>  [12,]        NA        NA        NA        NA        NA        NA        NA
#>  [13,]        NA        NA        NA        NA        NA        NA        NA
#>  [14,]        NA        NA        NA        NA        NA        NA        NA
#>  [15,]        NA        NA        NA        NA        NA        NA        NA
#>  [16,]        NA        NA        NA        NA        NA        NA        NA
#>  [17,]        NA        NA        NA        NA        NA        NA        NA
#>  [18,]        NA        NA        NA        NA        NA        NA 0.6484473
#>  [19,]        NA        NA        NA        NA        NA 0.6159370 0.6432139
#>  [20,]        NA        NA        NA        NA 0.5804197 0.6107809 0.6308500
#>  [21,]        NA        NA        NA 0.5462091 0.5783212 0.6029612 0.6147750
#>  [22,]        NA        NA        NA 0.5496162 0.5781297 0.5960176 0.5991258
#>  [23,]        NA        NA 0.5273524 0.5592643 0.5832653 0.5938579 0.5881176
#>  [24,]        NA 0.5129615 0.5478162 0.5782458 0.5971985 0.6001700 0.5854658
#>  [25,]        NA 0.5437740 0.5808990 0.6094282 0.6229268 0.6179202 0.5939464
#>  [26,] 0.5460695 0.5895532 0.6287496 0.6550032 0.6625529 0.6489965 0.6151325
#>  [27,] 0.6015647 0.6516667 0.6926888 0.7161418 0.7170062 0.6940219 0.6493084
#>  [28,] 0.6738845 0.7305547 0.7729377 0.7927875 0.7859233 0.7523287 0.6955334
#>  [29,] 0.7626369 0.8255257 0.8684762 0.8835961 0.8676746 0.8220671 0.7518172
#>  [30,] 0.8663160 0.9346759 0.9770368 0.9860090 0.9595110 0.9004101 0.8153642
#>  [31,] 0.9822770 1.0549323 1.0952196 1.0964341 1.0577960 0.9838176 0.8828479
#>  [32,] 1.1068257 1.1822082 1.2187078 1.2105062 1.1582915 1.0683266 0.9506880
#>  [33,] 1.2354111 1.3116515 1.3425562 1.3233957 1.2564664 1.1498421 1.0153083
#>  [34,] 1.3629026 1.4379592 1.4615240 1.4301398 1.3478069 1.2244105 1.0733659
#>  [35,] 1.4839256 1.5557322 1.5704276 1.5259723 1.4281074 1.2884635 1.1219434
#>  [36,] 1.5932283 1.6598429 1.6644871 1.6066328 1.4937316 1.3390257 1.1587045
#>  [37,] 1.6860523 1.7457886 1.7396459 1.6686392 1.5418316 1.3738795 1.1820103
#>  [38,] 1.7584762 1.8100076 1.7928435 1.7095093 1.5705167 1.3916860 1.1909981
#>  [39,] 1.8077095 1.8501354 1.8222262 1.7279230 1.5789684 1.3920583 1.1856230
#>  [40,] 1.8323118 1.8651848 1.8272828 1.7238141 1.5674954 1.3755875 1.1666636
#>  [41,] 1.8323233 1.8556373 1.8088979 1.6983915 1.5375284 1.3438216 1.1356928
#>  [42,] 1.8092948 1.8234392 1.7693204 1.6540866 1.4915576 1.2991993 1.0950162
#>  [43,] 1.7662157 1.7719053 1.7120493 1.5944334 1.4330148 1.2449442 1.0475820
#>  [44,] 1.7073472 1.7055348 1.6416471 1.5238883 1.3661104 1.1849236 0.9968663
#>  [45,] 1.6379723 1.6297572 1.5634927 1.4476031 1.2956338 1.1234816 0.9467379
#>  [46,] 1.5640843 1.5506244 1.4834922 1.3711649 1.2267293 1.0652533 0.9013099
#>  [47,] 1.4920366 1.4744735 1.4077674 1.3003198 1.1646602 1.0149690 0.8647815
#>  [48,] 1.4281812 1.4075826 1.3423417 1.2406964 1.1145725 0.9772583 0.8412770
#>  [49,] 1.3785216 1.3558444 1.2928432 1.1975446 1.0812716 0.9564609 0.8346862
#>  [50,] 1.3484034 1.3244766 1.2642425 1.1755040 1.0690201 0.9564519 0.8485128
#>  [51,] 1.3422627 1.3177874 1.2606394 1.1784123 1.0813682 0.9804905 0.8857366
#>  [52,] 1.3634467 1.3390086 1.2851092 1.2091653 1.1210238 1.0310983 0.9486972
#>  [53,] 1.4141138 1.3902038 1.3396163 1.2696331 1.1897698 1.1099746 1.0390072
#>  [54,] 1.4952177 1.4722543 1.4249987 1.3606388 1.2884342 1.2179576 1.1575035
#>  [55,] 1.6065693 1.5849220 1.5410233 1.4820013 1.4169172 1.3550353 1.3042440
#>  [56,] 1.7469695 1.7269793 1.6865051 1.6326379 1.5742750 1.5204091 1.4785543
#>  [57,] 1.9143957 1.8963954 1.8594831 1.8107222 1.7588552 1.7126091 1.6791251
#>  [58,] 2.1062245 2.0905599 2.0574344 2.0138826 1.9684765 1.9296529 1.9041528
#>  [59,] 2.3194667 2.3065229 2.2775094 2.2394235 2.2006320 2.1692316 2.1515101
#>  [60,] 2.5509911 2.5412265 2.5167619 2.4845475 2.4526991 2.4289043 2.4189267
#>  [61,] 2.7977151 2.7917046 2.7723508 2.7465528 2.7221270 2.7062750 2.7041538
#>  [62,] 3.0567403 3.0552291 3.0416915 3.0229834 3.0065815 2.9991279 3.0050892
#>  [63,] 3.3254229 3.3293873 3.3225386 3.3117131 3.3040258 3.3055008 3.3198413
#>  [64,] 3.6013720 3.6120842 3.6129927 3.6109550 3.6127288 3.6236890 3.6467233
#>  [65,] 3.8823795 3.9014710 3.9114327 3.9191985 3.9312032 3.9521788 3.9841803
#>  [66,] 4.1662934 4.1958110 4.2163842 4.2350835 4.2580858 4.2895303 4.3306668
#>  [67,] 4.4508498 4.4933004 4.5263427 4.5572345 4.5919834 4.6342318 4.6845054
#>  [68,] 4.7334826 4.7918626 4.8395696 4.8840728 4.9313076 4.9845558 5.0437578
#>  [69,] 5.0111317 5.0889343 5.1538817 5.2136268 5.2741178 5.3384391 5.4061370
#>  [70,] 5.2800639 5.3812612 5.4664453 5.5433501 5.6179833 5.6933963 5.7689726
#>  [71,] 5.5357278 5.6647158 5.7735841 5.8699505 5.9598574 6.0464588 6.1292207
#>  [72,] 5.7726579 5.9341522 6.0706092 6.1892249 6.2959522 6.3941157 6.4834866
#>  [73,] 5.9844538 6.1833176 6.3516802 6.4959011 6.6215971 6.7322243 6.8280153
#>  [74,] 6.1638627 6.4048502 6.6097235 6.7834976 6.9310758 7.0558667 7.1586054
#>  [75,] 6.3030023 6.5904020 6.8364436 7.0442329 7.2174598 7.3591485 7.4704200
#>  [76,]        NA 6.7309336 7.0224846 7.2690396 7.4724875 7.6349755 7.7577079
#>  [77,]        NA 6.8172245 7.1578000 7.4477580 7.6865673 7.8748812 8.0134943
#>  [78,]        NA        NA 7.2322844 7.5695843 7.8490016 8.0690136 8.2293502
#>  [79,]        NA        NA        NA 7.6238330 7.9485235 8.2064005 8.3953743
#>  [80,]        NA        NA        NA 7.6010210 7.9742029 8.2755936 8.5005254
#>  [81,]        NA        NA        NA        NA 7.9167108 8.2657359 8.5334023
#>  [82,]        NA        NA        NA        NA        NA 8.1680118 8.4834901
#>  [83,]        NA        NA        NA        NA        NA        NA 8.3427921
#>  [84,]        NA        NA        NA        NA        NA        NA        NA
#>  [85,]        NA        NA        NA        NA        NA        NA        NA
#>  [86,]        NA        NA        NA        NA        NA        NA        NA
#>  [87,]        NA        NA        NA        NA        NA        NA        NA
#>  [88,]        NA        NA        NA        NA        NA        NA        NA
#>  [89,]        NA        NA        NA        NA        NA        NA        NA
#>  [90,]        NA        NA        NA        NA        NA        NA        NA
#>  [91,]        NA        NA        NA        NA        NA        NA        NA
#>  [92,]        NA        NA        NA        NA        NA        NA        NA
#>  [93,]        NA        NA        NA        NA        NA        NA        NA
#>  [94,]        NA        NA        NA        NA        NA        NA        NA
#>  [95,]        NA        NA        NA        NA        NA        NA        NA
#>  [96,]        NA        NA        NA        NA        NA        NA        NA
#>  [97,]        NA        NA        NA        NA        NA        NA        NA
#>  [98,]        NA        NA        NA        NA        NA        NA        NA
#>  [99,]        NA        NA        NA        NA        NA        NA        NA
#> [100,]        NA        NA        NA        NA        NA        NA        NA
#>            [,15]     [,16]     [,17]     [,18]     [,19]     [,20]     [,21]
#>   [1,]        NA        NA        NA        NA        NA        NA        NA
#>   [2,]        NA        NA        NA        NA        NA        NA        NA
#>   [3,]        NA        NA        NA        NA        NA        NA        NA
#>   [4,]        NA        NA        NA        NA        NA        NA        NA
#>   [5,]        NA        NA        NA        NA        NA        NA        NA
#>   [6,]        NA        NA        NA        NA        NA        NA        NA
#>   [7,]        NA        NA        NA        NA        NA        NA        NA
#>   [8,]        NA        NA        NA        NA        NA        NA        NA
#>   [9,]        NA        NA        NA        NA        NA        NA        NA
#>  [10,]        NA        NA        NA        NA        NA        NA        NA
#>  [11,]        NA        NA        NA        NA        NA        NA 0.5265792
#>  [12,]        NA        NA        NA        NA        NA 0.5861333 0.5690744
#>  [13,]        NA        NA        NA        NA 0.6343066 0.6226816 0.5964734
#>  [14,]        NA        NA        NA 0.6680234 0.6630785 0.6422053 0.6063244
#>  [15,]        NA        NA 0.6855606 0.6880106 0.6738017 0.6431733 0.5981988
#>  [16,]        NA 0.6868336 0.6967623 0.6900063 0.6659892 0.6261851 0.5736032
#>  [17,] 0.6734410 0.6903067 0.6911834 0.6745922 0.6412677 0.5937134 0.5355935
#>  [18,] 0.6711991 0.6793250 0.6704024 0.6443284 0.6029668 0.5495847 0.4882056
#>  [19,] 0.6577972 0.6563074 0.6377391 0.6032176 0.5554968 0.4983287 0.4358281
#>  [20,] 0.6362787 0.6251048 0.5976349 0.5560210 0.5036579 0.4445324 0.3826353
#>  [21,] 0.6107677 0.5903366 0.5549460 0.5075657 0.4520095 0.3923012 0.3321582
#>  [22,] 0.5858016 0.5567005 0.5142850 0.4621602 0.4043872 0.3448908 0.2870291
#>  [23,] 0.5656863 0.5283734 0.4795053 0.4231865 0.3636110 0.3045266 0.2488979
#>  [24,] 0.5539741 0.5085783 0.4533775 0.3928908 0.3313822 0.2723906 0.2184869
#>  [25,] 0.5531163 0.4993463 0.4374616 0.3723554 0.3083375 0.2487343 0.1957401
#>  [26,] 0.5643060 0.5014636 0.4321461 0.3616110 0.2942108 0.2330680 0.1800200
#>  [27,] 0.5874889 0.5145660 0.4368068 0.3598364 0.2880524 0.2243799 0.1703119
#>  [28,] 0.6215031 0.5373344 0.4500352 0.3655984 0.2884615 0.2213484 0.1654088
#>  [29,] 0.6643016 0.5677418 0.4698895 0.3770902 0.2938012 0.2225268 0.1640614
#>  [30,] 0.7132133 0.6033129 0.4941367 0.3923459 0.3023780 0.2264863 0.1650889
#>  [31,] 0.7652103 0.6413686 0.5204649 0.4094143 0.3125792 0.2319196 0.1674525
#>  [32,] 0.8171567 0.6792373 0.5466542 0.4264920 0.3229695 0.2377077 0.1702990
#>  [33,] 0.8660260 0.7144295 0.5707088 0.4420165 0.3323536 0.2429589 0.1729834
#>  [34,] 0.9090820 0.7447723 0.5909511 0.4547280 0.3398130 0.2470278 0.1750769
#>  [35,] 0.9440225 0.7685093 0.6060862 0.4637066 0.3447249 0.2495231 0.1763690
#>  [36,] 0.9690871 0.7843706 0.6152424 0.4683929 0.3467696 0.2503082 0.1768659
#>  [37,] 0.9831336 0.7916173 0.6179940 0.4685970 0.3459320 0.2495007 0.1767899
#>  [38,] 0.9856840 0.7900647 0.6143700 0.4644990 0.3425004 0.2474703 0.1765794
#>  [39,] 0.9769439 0.7800880 0.6048523 0.4566457 0.3370630 0.2448378 0.1768890
#>  [40,] 0.9577956 0.7626100 0.5903639 0.4459413 0.3305024 0.2424726 0.1785889
#>  [41,] 0.9297685 0.7390753 0.5722494 0.4336344 0.3239885 0.2414888 0.1827604
#>  [42,] 0.8949866 0.7114097 0.5522455 0.4212988 0.3189660 0.2432358 0.1906863
#>  [43,] 0.8560964 0.6819662 0.5324434 0.4108083 0.3171369 0.2492837 0.2038336
#>  [44,] 0.8161780 0.6534586 0.5152408 0.4043013 0.3204335 0.2613988 0.2238269
#>  [45,] 0.7786406 0.6288829 0.5032832 0.4041364 0.3309806 0.2815081 0.2524115
#>  [46,] 0.7471056 0.6114268 0.4993926 0.4128341 0.3510453 0.3116525 0.2914055
#>  [47,] 0.7252811 0.6043689 0.5064848 0.4330047 0.3829717 0.3539246 0.3426412
#>  [48,] 0.7168290 0.6109670 0.5274725 0.4672623 0.4291013 0.4103952 0.4078971
#>  [49,] 0.7252290 0.6343400 0.5651585 0.5181255 0.4916798 0.4830273 0.4888234
#>  [50,] 0.7536440 0.6773443 0.6221209 0.5879085 0.5727556 0.5735841 0.5868638
#>  [51,] 0.8047923 0.7424529 0.7005965 0.6786098 0.6740758 0.6835368 0.7031814
#>  [52,] 0.8808346 0.8316445 0.8023720 0.7918079 0.7969888 0.8139803 0.8385938
#>  [53,] 0.9832837 0.9463115 0.9286928 0.9285736 0.9423662 0.9655687 0.9935285
#>  [54,] 1.1129491 1.0871996 1.0802019 1.0894126 1.1105533 1.1384795 1.1680047
#>  [55,] 1.2699220 1.2543866 1.2569172 1.2742469 1.3013591 1.3324150 1.3616486
#>  [56,] 1.4536101 1.4473100 1.4582570 1.4824426 1.5140900 1.5466443 1.5737434
#>  [57,] 1.6628207 1.6648418 1.6831122 1.7128836 1.7476261 1.7800821 1.8033100
#>  [58,] 1.8958890 1.9054083 1.9299613 1.9640837 2.0005326 2.0313967 2.0492058
#>  [59,] 2.1508354 2.1671389 2.1970126 2.2343235 2.2711881 2.2991277 2.3102266
#>  [60,] 2.4255348 2.4480246 2.4823540 2.5217900 2.5579119 2.5817934 2.5851887
#>  [61,] 2.7178695 2.7460614 2.7840853 2.8246952 2.8590633 2.8779665 2.8729725
#>  [62,] 3.0258440 3.0593529 3.1004076 3.1413493 3.1730941 3.1862980 3.1725111
#>  [63,] 3.3476375 3.3861513 3.4296511 3.4701726 3.4985390 3.5054804 3.4827191
#>  [64,] 3.6815870 3.7248285 3.7702332 3.8096383 3.8339411 3.8341502 3.8023668
#>  [65,] 4.0261041 4.0737805 4.1205515 4.1581549 4.1777225 4.1707457 4.1299206
#>  [66,] 4.3795443 4.4312879 4.4788353 4.5139114 4.5280264 4.5133471 4.4633809
#>  [67,] 4.7400633 4.7953661 4.8429911 4.8747224 4.8825669 4.8595362 4.8001544
#>  [68,] 5.1054961 5.1636474 5.2104863 5.2379160 5.2385291 5.2063171 5.1370022
#>  [69,] 5.4732931 5.5333319 5.5783102 5.6003067 5.5925593 5.5501336 5.4700939
#>  [70,] 5.8405290 5.9012303 5.9430408 5.9582811 5.9408728 5.8870064 5.7951856
#>  [71,] 6.2039792 6.2638937 6.3010151 6.3079990 6.2794816 6.2127920 6.1079180
#>  [72,] 6.5602271 6.6177978 6.6485746 6.6456840 6.6045186 6.5235364 6.4042048
#>  [73,] 6.9057483 6.9595198 6.9823221 6.9679416 6.9126002 6.8158701 6.6806569
#>  [74,] 7.2369095 7.2858337 7.2993096 7.2720246 7.2011472 7.0873677 6.9349695
#>  [75,] 7.5498321 7.5936548 7.5970741 7.5559534 7.4685741 7.3367834 7.1661875
#>  [76,] 7.8401096 7.8797968 7.8734633 7.8184206 7.7142643 7.5640818 7.3747719
#>  [77,] 8.1024160 8.1405544 8.1262384 8.0584441 7.9382858 7.7702091 7.5624127
#>  [78,] 8.3301014 8.3711852 8.3525051 8.2747976 8.1408518 7.9565970 7.7315716
#>  [79,] 8.5149153 8.5654263 8.5480877 8.4653072 8.3215939 8.1244458 7.8847903
#>  [80,] 8.6470182 8.7152120 8.7070099 8.6261655 8.4787765 8.2738942 8.0238497
#>  [81,] 8.7154196 8.8107628 8.8212662 8.7514440 8.6086222 8.4032255 8.1489110
#>  [82,] 8.7089245 8.8411747 8.8810451 8.8329833 8.7049289 8.5082819 8.2577950
#>  [83,] 8.6175687 8.7955549 8.8755056 8.8607994 8.7591362 8.5822501 8.3455528
#>  [84,] 8.4344135 8.6646420 8.7941106 8.8240659 8.7609434 8.6159409 8.4044625
#>  [85,]        NA 8.4427273 8.6284072 8.7126333 8.6994959 8.5986246 8.4245344
#>  [86,]        NA        NA 8.3740284 8.5189319 8.5650617 8.5194035 8.3945545
#>  [87,]        NA        NA        NA 8.2399990 8.3510146 8.3690131 8.3036195
#>  [88,]        NA        NA        NA        NA 8.0558370 8.1418465 8.1430361
#>  [89,]        NA        NA        NA        NA        NA 7.8378930 7.9083570
#>  [90,]        NA        NA        NA        NA        NA        NA 7.6012140
#>  [91,]        NA        NA        NA        NA        NA        NA        NA
#>  [92,]        NA        NA        NA        NA        NA        NA        NA
#>  [93,]        NA        NA        NA        NA        NA        NA        NA
#>  [94,]        NA        NA        NA        NA        NA        NA        NA
#>  [95,]        NA        NA        NA        NA        NA        NA        NA
#>  [96,]        NA        NA        NA        NA        NA        NA        NA
#>  [97,]        NA        NA        NA        NA        NA        NA        NA
#>  [98,]        NA        NA        NA        NA        NA        NA        NA
#>  [99,]        NA        NA        NA        NA        NA        NA        NA
#> [100,]        NA        NA        NA        NA        NA        NA        NA
#>            [,22]      [,23]      [,24]      [,25]      [,26]      [,27]
#>   [1,]        NA         NA         NA         NA         NA         NA
#>   [2,]        NA         NA         NA         NA         NA         NA
#>   [3,]        NA         NA         NA         NA         NA         NA
#>   [4,]        NA         NA         NA         NA         NA         NA
#>   [5,]        NA         NA         NA         NA         NA         NA
#>   [6,]        NA         NA         NA         NA         NA         NA
#>   [7,]        NA         NA         NA         NA         NA 0.21179182
#>   [8,]        NA         NA         NA         NA 0.27087157 0.24064501
#>   [9,]        NA         NA 0.36607919 0.33619204 0.30153142 0.26411982
#>  [10,]        NA 0.43661157 0.40509161 0.36688260 0.32435326 0.28001025
#>  [11,] 0.5056848 0.47409931 0.43369483 0.38710257 0.33724690 0.28694090
#>  [12,] 0.5392403 0.49837573 0.44924421 0.39510376 0.33922615 0.28452186
#>  [13,] 0.5571107 0.50732010 0.45056328 0.39048873 0.33047791 0.27333049
#>  [14,] 0.5579332 0.50053018 0.43801540 0.37416458 0.31223724 0.25474331
#>  [15,] 0.5422261 0.47924884 0.41332213 0.34809718 0.28651604 0.23066886
#>  [16,] 0.5121574 0.44604019 0.37919466 0.31493821 0.25575536 0.20324396
#>  [17,] 0.4710869 0.40430904 0.33887174 0.27761028 0.22247402 0.17455137
#>  [18,] 0.4229968 0.35777268 0.29565931 0.23892755 0.18897230 0.14640038
#>  [19,] 0.3719272 0.30998209 0.25254706 0.20130614 0.15712647 0.12019124
#>  [20,] 0.3215082 0.26395983 0.21194674 0.16658978 0.12828479 0.09686384
#>  [21,] 0.2746423 0.22198514 0.17556407 0.13598935 0.10325545 0.07691661
#>  [22,] 0.2333510 0.18552310 0.14438998 0.11011581 0.08236344 0.06047359
#>  [23,] 0.1987663 0.15527128 0.11878068 0.08907616 0.06554907 0.04737647
#>  [24,] 0.1712323 0.13128491 0.09859028 0.07260090 0.05248223 0.03728154
#>  [25,] 0.1504694 0.11314107 0.08332258 0.06017649 0.04267257 0.02974756
#>  [26,] 0.1357629 0.10010840 0.07227634 0.05116427 0.03556303 0.02430675
#>  [27,] 0.1261437 0.09129927 0.06466809 0.04489581 0.03060128 0.02051658
#>  [28,] 0.1205419 0.08579180 0.05972548 0.04074180 0.02728895 0.01799399
#>  [29,] 0.1179039 0.08271823 0.05675132 0.03815697 0.02521228 0.01643612
#>  [30,] 0.1172738 0.08132239 0.05516276 0.03670603 0.02405932 0.01563215
#>  [31,] 0.1178440 0.08099258 0.05451209 0.03607704 0.02362927 0.01547105
#>  [32,] 0.1189819 0.08127737 0.05449616 0.03608787 0.02383851 0.01594891
#>  [33,] 0.1202415 0.08189137 0.05496008 0.03669051 0.02472706 0.01717819
#>  [34,] 0.1213661 0.08271666 0.05589968 0.03797606 0.02646694 0.01939965
#>  [35,] 0.1222888 0.08380356 0.05746490 0.04018153 0.02937247 0.02299595
#>  [36,] 0.1231312 0.08537254 0.05996460 0.04369764 0.03391072 0.02850408
#>  [37,] 0.1242052 0.08781728 0.06387164 0.04907522 0.04070850 0.03662223
#>  [38,] 0.1260138 0.09170729 0.06982548 0.05702661 0.05055140 0.04820570
#>  [39,] 0.1292527 0.09778772 0.07862901 0.06841784 0.06436995 0.06424604
#>  [40,] 0.1348075 0.10697353 0.09123636 0.08424785 0.08320867 0.08582920
#>  [41,] 0.1437469 0.12033528 0.10872889 0.10561214 0.10817574 0.11407044
#>  [42,] 0.1573074 0.13907505 0.13227856 0.13365096 0.14037430 0.15002845
#>  [43,] 0.1768695 0.16449206 0.16309962 0.16948476 0.18082039 0.19460548
#>  [44,] 0.2039246 0.19793925 0.20239235 0.21414316 0.23035632 0.24844544
#>  [45,] 0.2400328 0.24077346 0.25128407 0.26849607 0.28957185 0.31184571
#>  [46,] 0.2867729 0.29430301 0.31077411 0.33319672 0.35874616 0.38469921
#>  [47,] 0.3456871 0.35973654 0.38168918 0.40864574 0.43782275 0.46648142
#>  [48,] 0.4182217 0.43813678 0.46465405 0.49498270 0.52642480 0.55629121
#>  [49,] 0.5056683 0.53038229 0.56008040 0.59210740 0.62391271 0.65294633
#>  [50,] 0.6091064 0.63713910 0.66817394 0.69972859 0.72947850 0.75512492
#>  [51,] 0.7293542 0.75884393 0.78895803 0.81743384 0.84226582 0.86153654
#>  [52,] 0.8669309 0.89570071 0.92231048 0.94477181 0.96150046 0.97110110
#>  [53,] 1.0220373 1.04769194 1.06801052 1.08133789 1.08661591 1.08311349
#>  [54,] 1.1945593 1.21460676 1.22579306 1.22685517 1.21736039 1.19737460
#>  [55,] 1.3840981 1.39608610 1.39540744 1.38124473 1.35387593 1.31427628
#>  [56,] 1.5900272 1.59168282 1.57667712 1.54468035 1.49674381 1.43483395
#>  [57,] 1.8115690 1.80093052 1.76955398 1.71762244 1.64699320 1.56066659
#>  [58,] 2.0478815 2.02340961 1.97415760 1.90082449 1.80607008 1.69392578
#>  [59,] 2.2981360 2.25879496 2.19078628 2.09530235 1.97576207 1.83717573
#>  [60,] 2.5615671 2.50686761 2.41988514 2.30225597 2.15807341 1.99322401
#>  [61,] 2.8374778 2.76747493 2.66195880 2.52293438 2.35504503 2.16490225
#>  [62,] 3.1251860 3.04043086 2.91742341 2.75844131 2.56851923 2.35479832
#>  [63,] 3.4239121 3.32535885 3.18640381 3.00948959 2.79985812 2.56494879
#>  [64,] 3.7326201 3.62149408 3.46849611 3.27612639 3.04963773 2.79651159
#>  [65,] 4.0498351 3.92747520 3.76252962 3.55746531 3.31735377 3.04945254
#>  [66,] 4.3734759 4.24116514 4.06637192 3.85147156 3.60118561 3.32229015
#>  [67,] 4.7007396 4.55954463 4.37682324 4.15484923 3.89786907 3.61194906
#>  [68,] 5.0280793 4.87871674 4.68964041 4.46307290 4.20272242 3.91376803
#>  [69,] 5.3513016 5.19404775 4.99971446 4.77058884 4.50985353 4.22169395
#>  [70,] 5.6657944 5.50044971 5.30140398 5.07118698 4.81255127 4.52866900
#>  [71,] 5.9668754 5.79278622 5.58899960 5.35851614 5.10383414 4.82718832
#>  [72,] 6.2502241 6.06635873 5.85727039 5.62668842 5.37710089 5.10997561
#>  [73,] 6.5123411 6.31741071 6.10202283 5.87089791 5.62680494 5.37069923
#>  [74,] 6.7509609 6.54357407 6.32059239 6.08796819 5.84906296 5.60463745
#>  [75,] 6.9653393 6.74417967 6.51218806 6.27674544 6.04210909 5.80919985
#>  [76,] 7.1563414 6.92036337 6.67802267 6.43826750 6.20652075 5.98422489
#>  [77,] 7.3262802 7.07492062 6.82118475 6.57566485 6.34516747 6.13199767
#>  [78,] 7.4784874 7.21189500 6.94624038 6.69378194 6.46286817 6.25696540
#>  [79,] 7.6166456 7.33592570 7.05859009 6.79854452 6.56577959 6.36516658
#>  [80,] 7.7439524 7.45141933 7.16364340 6.89613416 6.66057535 6.46342831
#>  [81,] 7.8622321 7.56164657 7.26590422 6.99206056 6.75350535 6.55841967
#>  [82,] 7.9711299 7.66788632 7.36808029 7.09024047 6.84944409 6.65567182
#>  [83,] 8.0675334 7.76874610 7.47033414 7.19219512 6.95104052 6.75868263
#>  [84,] 8.1453483 7.85977649 7.56978359 7.29646811 7.05807069 6.86821316
#>  [85,] 8.1957231 7.93347495 7.66034090 7.39834588 7.16707282 6.98185906
#>  [86,] 8.2077791 7.97974506 7.73295710 7.48994281 7.27132093 7.09395039
#>  [87,] 8.1698460 7.98684307 7.77631692 7.56069656 7.36117580 7.19580939
#>  [88,] 8.0711444 7.94280039 7.77800303 7.59830535 7.42484352 7.27638456
#>  [89,] 7.9037642 7.83724351 7.72610419 7.59011411 7.44956068 7.32327565
#>  [90,] 7.6646818 7.66343215 7.61115971 7.52489795 7.42319084 7.32414866
#>  [91,]        NA 7.42020226 7.42820686 7.39488401 7.33613413 7.26848579
#>  [92,]        NA         NA 7.17854424 7.19769965 7.18331462 7.14950295
#>  [93,]        NA         NA         NA         NA 6.96584415 6.96591020
#>  [94,]        NA         NA         NA         NA         NA 6.72304041
#>  [95,]        NA         NA         NA         NA         NA         NA
#>  [96,]        NA         NA         NA         NA         NA         NA
#>  [97,]        NA         NA         NA         NA         NA         NA
#>  [98,]        NA         NA         NA         NA         NA         NA
#>  [99,]        NA         NA         NA         NA         NA         NA
#> [100,]        NA         NA         NA         NA         NA         NA
#>             [,28]       [,29]       [,30]       [,31]       [,32]       [,33]
#>   [1,]         NA          NA          NA          NA          NA          NA
#>   [2,]         NA          NA          NA          NA          NA          NA
#>   [3,]         NA          NA          NA          NA          NA          NA
#>   [4,]         NA          NA          NA          NA          NA          NA
#>   [5,]         NA          NA          NA          NA 0.071528142 0.058000963
#>   [6,]         NA 0.140095630 0.119515104 0.099756689 0.081495273 0.065194107
#>   [7,] 0.18640698 0.160402228 0.134970668 0.111103956 0.089519774 0.070644714
#>   [8,] 0.20889977 0.177239557 0.147044457 0.119360063 0.094859073 0.073860174
#>   [9,] 0.22600963 0.189030449 0.154627768 0.123792286 0.097064964 0.074595163
#>  [10,] 0.23617191 0.194744356 0.157106281 0.124089644 0.096031756 0.072870709
#>  [11,] 0.23858986 0.194019199 0.154418608 0.120378152 0.091984863 0.068948833
#>  [12,] 0.23330021 0.187164551 0.147020654 0.113165165 0.085418762 0.063272914
#>  [13,] 0.22109925 0.175058559 0.135773611 0.103232158 0.077002523 0.056389502
#>  [14,] 0.20336024 0.158971501 0.121786586 0.091502754 0.067474683 0.048868244
#>  [15,] 0.18179054 0.140358442 0.106248665 0.078912934 0.057547178 0.041233663
#>  [16,] 0.15818054 0.120661712 0.090280537 0.066304480 0.047832216 0.033917301
#>  [17,] 0.13418777 0.101153686 0.074825682 0.054353695 0.038798492 0.027232996
#>  [18,] 0.11118339 0.082836019 0.060589177 0.043538141 0.030756342 0.021373215
#>  [19,] 0.09017073 0.066397364 0.048021713 0.034136737 0.023866460 0.016421357
#>  [20,] 0.07177030 0.052220915 0.037339240 0.026254171 0.018164396 0.012373724
#>  [21,] 0.05625566 0.040427054 0.028565459 0.019859192 0.013592765 0.009165226
#>  [22,] 0.04362090 0.030935007 0.021584524 0.014827377 0.010034483 0.006694269
#>  [23,] 0.03366096 0.023529396 0.016193782 0.010981349 0.007342415 0.004843945
#>  [24,] 0.02605028 0.017921474 0.012149815 0.008124304 0.005363080 0.003498352
#>  [25,] 0.02041027 0.013799262 0.009204540 0.006065287 0.003953924 0.002554164
#>  [26,] 0.01636144 0.010864683 0.007130991 0.004636726 0.002995074 0.001928466
#>  [27,] 0.01355990 0.008858688 0.005740369 0.003705967 0.002397253 0.001564381
#>  [28,] 0.01172072 0.007577152 0.004893040 0.003183232 0.002107942 0.001436175
#>  [29,] 0.01063206 0.006881042 0.004506507 0.003028517 0.002117812 0.001555503
#>  [30,] 0.01016431 0.006704385 0.004563241 0.003259735 0.002469270 0.001980203
#>  [31,] 0.01027782 0.007062987 0.005120641 0.003963849 0.003268433 0.002826670
#>  [32,] 0.01103228 0.008065958 0.006324578 0.005311956 0.004701155 0.004286164
#>  [33,] 0.01259894 0.009930819 0.008426759 0.007578210 0.007052719 0.006644501
#>  [34,] 0.01527594 0.013001482 0.011804728 0.011161032 0.010729440 0.010303294
#>  [35,] 0.01950454 0.017766641 0.016981582 0.016603398 0.016278817 0.015799335
#>  [36,] 0.02588305 0.024874343 0.024640683 0.024607179 0.024403087 0.023817046
#>  [37,] 0.03517284 0.035136850 0.035629020 0.036034930 0.035959509 0.035187450
#>  [38,] 0.04829055 0.049518992 0.050941991 0.051891641 0.051939885 0.050866384
#>  [39,] 0.06628014 0.069103324 0.071682615 0.073279407 0.073422360 0.071885259
#>  [40,] 0.09025995 0.095027259 0.098990356 0.101320231 0.101490921 0.099270071
#>  [41,] 0.12134349 0.128391027 0.133938776 0.137046602 0.137122544 0.133928910
#>  [42,] 0.16053700 0.170140805 0.177407310 0.181265810 0.181048441 0.176514576
#>  [43,] 0.20862297 0.220937903 0.229939526 0.234411446 0.233603383 0.227276359
#>  [44,] 0.26604424 0.281031243 0.291607071 0.296402608 0.294584269 0.285922048
#>  [45,] 0.33280779 0.350154842 0.361903277 0.366536252 0.363143964 0.351515898
#>  [46,] 0.40842783 0.427473064 0.439691292 0.443438876 0.437747058 0.422438841
#>  [47,] 0.49192562 0.511592757 0.523227414 0.525099141 0.516209390 0.496432306
#>  [48,] 0.58189568 0.600653029 0.610270862 0.608992833 0.595832590 0.570736491
#>  [49,] 0.67663833 0.692491378 0.698277774 0.692297171 0.673630069 0.642319153
#>  [50,] 0.77434666 0.784871462 0.784662210 0.772175398 0.746624331 0.708174543
#>  [51,] 0.87332637 0.875746042 0.867093815 0.846098546 0.812181003 0.765657694
#>  [52,] 0.97222023 0.963521306 0.943793621 0.912162511 0.868335959 0.812810350
#>  [53,] 1.07020855 1.047287888 1.013788551 0.969357657 0.914071036 0.848633908
#>  [54,] 1.16716114 1.126989534 1.077091792 1.017755481 0.949501523 0.873272586
#>  [55,] 1.26372513 1.203511076 1.134788722 1.058590764 0.975953321 0.888084884
#>  [56,] 1.36134251 1.278680073 1.189023257 1.094234642 0.995925812 0.895599970
#>  [57,] 1.46220003 1.355187806 1.242893326 1.128069889 1.012953655 0.899373345
#>  [58,] 1.56911890 1.436442544 1.300273474 1.164290671 1.031392853 0.903768884
#>  [59,] 1.68539230 1.526369908 1.365585581 1.207652933 1.056161089 0.913699486
#>  [60,] 1.81457703 1.629172693 1.443535880 1.263198604 1.092459303 0.934355659
#>  [61,] 1.96024274 1.749058062 1.538830337 1.335969276 1.145492997 0.970942347
#>  [62,] 2.12568199 1.889936909 1.655874493 1.430716617 1.220201392 1.028432719
#>  [63,] 2.31358875 2.055101113 1.798461482 1.551611205 1.320994480 1.111337665
#>  [64,] 2.52572183 2.246890592 1.969454936 1.701951495 1.451495133 1.223484623
#>  [65,] 2.76258191 2.466372478 2.170481871 1.883880502 1.614287048 1.367800757
#>  [66,] 3.02314268 2.713066487 2.401661780 2.098128043 1.810678096 1.546102866
#>  [67,] 3.30468351 2.984759368 2.661408361 2.343807299 2.040499834 1.758907097
#>  [68,] 3.60277015 3.277453193 2.946345211 2.618301971 2.301973295 2.005282112
#>  [69,] 3.91141795 3.585484416 3.251373216 2.917280816 2.591675211 2.282775884
#>  [70,] 4.22345047 3.901832750 3.569914108 3.234867927 2.904634997 2.587446456
#>  [71,] 4.53103823 4.218613215 3.894332953 3.563980200 3.234580850 2.914019523
#>  [72,] 4.82637131 4.527715565 4.216515727 3.896820476 3.574334709 3.256181670
#>  [73,] 5.10239407 4.821528068 4.528551307 4.225489747 3.916333631 3.606999462
#>  [74,] 5.35351202 5.093662456 4.823445025 4.542658858 4.253232722 3.959434057
#>  [75,] 5.57617669 5.339587417 5.095777162 4.842222882 4.578525405 4.306901050
#>  [76,] 5.76926229 5.557081096 5.342216753 5.119852469 4.887103028 4.643808082
#>  [77,] 5.93416929 5.746428682 5.561809847 5.373357773 5.175669954 4.965990953
#>  [78,] 6.07462113 5.910318065 5.755981984 5.602793518 5.442935080 5.270965965
#>  [79,] 6.19615847 6.053422574 5.928226578 5.810259719 5.689519313 5.557926865
#>  [80,] 6.30537596 6.181701856 6.083492581 5.999391831 5.917553407 5.827443764
#>  [81,] 6.40898474 6.301495098 6.227332228 6.174584238 6.129991373 6.080870693
#>  [82,] 6.51281302 6.418517900 6.364915450 6.340044888 6.329725119 6.319533296
#>  [83,] 6.62087025 6.536896560 6.500050977 6.498824175 6.518642733 6.543834957
#>  [84,] 6.73459386 6.658373627 6.634364060 6.651982900 6.696807503 6.752467178
#>  [85,] 6.85237172 6.781793964 6.766760055 6.798050443 6.861930305 6.941916265
#>  [86,] 6.96939679 6.902937034 6.893254731 6.932873349 7.009257296 7.106410416
#>  [87,] 7.07787564 7.014713114 7.007190004 7.049879108 7.131907853 7.238355179
#>  [88,] 7.16759184 7.107705617 7.099799663 7.140704885 7.221601391 7.329188469
#>  [89,] 7.22682089 7.171029002 7.161061984 7.196093379 7.269640636 7.370490056
#>  [90,] 7.24359117 7.193475508 7.180778566 7.206952029 7.267998764 7.355141372
#>  [91,] 7.20725776 7.164919920 7.149832635 7.165497602 7.210389085 7.278362172
#>  [92,] 7.11027684 7.077907360 7.061571151 7.066432272 7.093249169 7.138527954
#>  [93,] 6.94993225 6.929246306 6.913192571 6.908079347 6.916599471 6.937745477
#>  [94,] 6.72961133 6.721285890 6.706905042 6.693327143 6.684702521 6.682180934
#>  [95,]         NA 6.462436949 6.450493748 6.430112862 6.406355377 6.382076551
#>  [96,]         NA          NA          NA          NA 6.094549576 6.051290736
#>  [97,]         NA          NA          NA          NA          NA          NA
#>  [98,]         NA          NA          NA          NA          NA          NA
#>  [99,]         NA          NA          NA          NA          NA          NA
#> [100,]         NA          NA          NA          NA          NA          NA
#>              [,34]        [,35]        [,36]        [,37]        [,38]
#>   [1,]          NA           NA           NA           NA           NA
#>   [2,]          NA           NA           NA           NA           NA
#>   [3,]          NA           NA           NA 0.0161434742 0.0121822580
#>   [4,] 0.040037067 0.0315879684 0.0244394496 0.0185526291 0.0138266895
#>   [5,] 0.046076554 0.0358790580 0.0274015648 0.0205378597 0.0151168006
#>   [6,] 0.051100245 0.0392691574 0.0296060566 0.0219129319 0.0159331487
#>   [7,] 0.054638855 0.0414460182 0.0308548320 0.0225590309 0.0162094330
#>   [8,] 0.056384704 0.0422318059 0.0310562962 0.0224383032 0.0159386924
#>   [9,] 0.056228053 0.0416006277 0.0302311668 0.0215930702 0.0151693439
#>  [10,] 0.054258246 0.0396699535 0.0284997639 0.0201324465 0.0139930165
#>  [11,] 0.050733238 0.0366705964 0.0260554653 0.0182105129 0.0125275632
#>  [12,] 0.046027272 0.0329037155 0.0231311540 0.0160012480 0.0108990292
#>  [13,] 0.040569365 0.0286944933 0.0199656705 0.0136750889 0.0092258233
#>  [14,] 0.034784766 0.0243509341 0.0167758707 0.0113806663 0.0076072184
#>  [15,] 0.029048437 0.0201334470 0.0137375972 0.0092334773 0.0061170028
#>  [16,] 0.023655365 0.0162375622 0.0109764397 0.0073115676 0.0048019699
#>  [17,] 0.018808255 0.0127891832 0.0085671981 0.0056570426 0.0036841794
#>  [18,] 0.014619959 0.0098497589 0.0065397661 0.0042815683 0.0027655910
#>  [19,] 0.011126251 0.0074278407 0.0048887503 0.0031739167 0.0020337169
#>  [20,] 0.008304127 0.0054935206 0.0035843704 0.0023078981 0.0014672138
#>  [21,] 0.006091465 0.0039929177 0.0025827984 0.0016495298 0.0010407230
#>  [22,] 0.004405048 0.0028608540 0.0018348333 0.0011628266 0.0007286483
#>  [23,] 0.003155296 0.0020308350 0.0012925066 0.0008140802 0.0005078762
#>  [24,] 0.002257237 0.0014422746 0.0009137575 0.0005748464 0.0003596689
#>  [25,] 0.001638137 0.0010454784 0.0006656888 0.0004240890 0.0002711010
#>  [26,] 0.001242764 0.0008052597 0.0005271278 0.0003500624 0.0002364897
#>  [27,] 0.001037578 0.0007042280 0.0004913202 0.0003525755 0.0002593110
#>  [28,] 0.001015218 0.0007468363 0.0005696059 0.0004462925 0.0003551059
#>  [29,] 0.001200576 0.0009652184 0.0007968847 0.0006657050 0.0005558653
#>  [30,] 0.001659599 0.0014276928 0.0012395600 0.0010723094 0.0009163130
#>  [31,] 0.002511568 0.0022505163 0.0020064046 0.0017643293 0.0015223384
#>  [32,] 0.003945071 0.0036129763 0.0032623607 0.0028889479 0.0025015230
#>  [33,] 0.006237005 0.0057751349 0.0052446040 0.0046564279 0.0040352015
#>  [34,] 0.009772777 0.0090964681 0.0082792440 0.0073546572 0.0063707882
#>  [35,] 0.015064410 0.0140522985 0.0127958361 0.0113616246 0.0098322192
#>  [36,] 0.022761671 0.0212434872 0.0193356050 0.0171522186 0.0148254302
#>  [37,] 0.033650001 0.0313936270 0.0285482031 0.0252948235 0.0218350158
#>  [38,] 0.048628369 0.0453274135 0.0411713507 0.0364327971 0.0314079089
#>  [39,] 0.068660769 0.0639244829 0.0579882941 0.0512464549 0.0441204058
#>  [40,] 0.094697459 0.0880452315 0.0797600570 0.0703930068 0.0605264291
#>  [41,] 0.127566379 0.1184291990 0.1071331463 0.0944251326 0.0810877025
#>  [42,] 0.167841294 0.1555722754 0.1405284960 0.1236933729 0.1060903306
#>  [43,] 0.215700312 0.1995955376 0.1800233111 0.1582426427 0.1355566377
#>  [44,] 0.270795034 0.2501246311 0.2252429320 0.1977179241 0.1691651349
#>  [45,] 0.332155018 0.3062026287 0.2752834171 0.2412972814 0.2061940818
#>  [46,] 0.398152649 0.3662596157 0.3286857589 0.2876704935 0.2455042111
#>  [47,] 0.466548710 0.4281577330 0.3834785395 0.3350779696 0.2855730738
#>  [48,] 0.534628819 0.4893209535 0.4372972742 0.3814171036 0.3245870702
#>  [49,] 0.599426669 0.5469456081 0.4875767241 0.4244127449 0.3605883230
#>  [50,] 0.658014211 0.5982730063 0.5317992236 0.4618368780 0.3916637067
#>  [51,] 0.707825081 0.6408925707 0.5677704045 0.4917523940 0.4161546732
#>  [52,] 0.746968951 0.6730359056 0.5938864731 0.5127495007 0.4328611243
#>  [53,] 0.774493656 0.6938214442 0.6093564878 0.5241426933 0.4412120380
#>  [54,] 0.790559535 0.7034164159 0.6143495148 0.5261018321 0.4413803170
#>  [55,] 0.796504948 0.7030965413 0.6100489450 0.5197017660 0.4343285773
#>  [56,] 0.794800100 0.6952010357 0.5986119121 0.5068887153 0.4217842842
#>  [57,] 0.788903872 0.6829971845 0.5830470217 0.4903750995 0.4061540868
#>  [58,] 0.783051110 0.6704810492 0.5670349494 0.4734845338 0.3903957008
#>  [59,] 0.782003215 0.6621461411 0.5547214085 0.4599731121 0.3778693543
#>  [60,] 0.790792127 0.6627494536 0.5505098214 0.4538511656 0.3721890686
#>  [61,] 0.814478746 0.6770955193 0.5588729514 0.4592224712 0.3770877800
#>  [62,] 0.857934752 0.7098472123 0.5841915283 0.4801477959 0.3963016457
#>  [63,] 0.925645650 0.7653606398 0.6306169663 0.5205297855 0.4334704904
#>  [64,] 1.021526253 0.8475340058 0.7019477814 0.5840093676 0.4920457370
#>  [65,] 1.148739433 0.9596587987 0.8015072339 0.6738618436 0.5751958469
#>  [66,] 1.309514809 1.1042661839 0.9320133121 0.7928839644 0.6857024399
#>  [67,] 1.504973993 1.2829704090 1.0954400524 0.9432702605 0.8258466271
#>  [68,] 1.734979816 1.4963214709 1.2928788002 1.1264854200 0.9972924668
#>  [69,] 1.998035150 1.7436880730 1.5244164748 1.3431469610 1.2009804420
#>  [70,] 2.291259871 2.0231964235 1.7890528602 1.5929367645 1.4370466741
#>  [71,] 2.610470805 2.3317493846 2.0846791959 1.8745602703 1.7047826330
#>  [72,] 2.950379642 2.6651438649 2.4081358790 2.1857685227 2.0026460185
#>  [73,] 3.304908963 3.0182931366 2.7553587244 2.5234516986 2.3283275704
#>  [74,] 3.667608795 3.3855461799 3.1216118141 2.8838040493 2.6788718228
#>  [75,] 4.032137002 3.7610792021 3.5017909185 3.2625493757 3.0508421547
#>  [76,] 4.392748162 4.1393160406 3.8907648758 3.6552025914 3.4405107021
#>  [77,] 4.744719471 4.5153159357 4.2837040446 4.0573265217 3.8440406485
#>  [78,] 5.084632721 4.8850529470 4.6763282500 4.4647261281 4.2576132249
#>  [79,] 5.410434375 5.2455077417 5.0649982462 4.8735111311 4.6774397410
#>  [80,] 5.721218050 5.5945079712 5.4465840655 5.2799623970 5.0995999261
#>  [81,] 6.016719608 5.9302946096 5.8180793363 5.6801676407 5.5196729369
#>  [82,] 6.296581889 6.2508580772 6.1759947491 6.0694522868 5.9321829931
#>  [83,] 6.559520689 6.5531677663 6.5156461795 6.4417137468 6.3299620872
#>  [84,] 6.802582882 6.8324876545 6.8305294004 6.7888485722 6.7036157641
#>  [85,] 7.020704955 7.0819987834 7.1120109536 7.1005074808 7.0413295684
#>  [86,] 7.206737022 7.2929122876 7.3495344804 7.3643899604 7.3292372156
#>  [87,] 7.351994790 7.4551502712 7.5314340881 7.5671832679 7.5524673295
#>  [88,] 7.447266665 7.5585207179 7.6462825627 7.6960776304 7.6968068133
#>  [89,] 7.484081365 7.5941663452 7.6845337237 7.7406017854 7.7507157905
#>  [90,] 7.455980315 7.5559824398 7.6401091743 7.6943906708 7.7072753970
#>  [91,] 7.359563650 7.4417125032 7.5115791173 7.5564795720 7.5656138480
#>  [92,] 7.195174589 7.2535390093 7.3027019048 7.3318347925 7.3314674683
#>  [93,] 6.967202795 6.9981403889 7.0222727922 7.0310417283 7.0167615727
#>  [94,] 6.684058408 6.6863101228 6.6834082287 6.6692932038 6.6383572417
#>  [95,] 6.357853102 6.3322680869 6.3024790149 6.2649608756 6.2163002899
#>  [96,] 6.003734630 5.9527264406 5.8978690848 5.8380339879 5.7719522783
#>  [97,] 5.638725052 5.5656542995 5.4886093185 5.4085848082 5.3262711974
#>  [98,]          NA           NA           NA 4.9952475924 4.8983069260
#>  [99,]          NA           NA           NA           NA           NA
#> [100,]          NA           NA           NA           NA           NA
#>               [,39]        [,40]        [,41]        [,42]        [,43]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA 4.141959e-03 2.951857e-03 2.070391e-03
#>   [3,] 0.0090286904 0.0065756056 4.708880e-03 3.317655e-03 2.301114e-03
#>   [4,] 0.0101226730 0.0072846223 5.156147e-03 3.591866e-03 2.464099e-03
#>   [5,] 0.0109337942 0.0077762168 5.441631e-03 3.749086e-03 2.544628e-03
#>   [6,] 0.0113886205 0.0080073997 5.541657e-03 3.777342e-03 2.537441e-03
#>   [7,] 0.0114538843 0.0079644592 5.453214e-03 3.678823e-03 2.446732e-03
#>   [8,] 0.0111383911 0.0076626108 5.192611e-03 3.468269e-03 2.284621e-03
#>   [9,] 0.0104880006 0.0071410990 4.791257e-03 3.169600e-03 2.068626e-03
#>  [10,] 0.0095754977 0.0064552731 4.289749e-03 2.811688e-03 1.818728e-03
#>  [11,] 0.0084879472 0.0056675242 3.731596e-03 2.424130e-03 1.554605e-03
#>  [12,] 0.0073141613 0.0048388485 3.157704e-03 2.033750e-03 1.293479e-03
#>  [13,] 0.0061343563 0.0040223039 2.602372e-03 1.662236e-03 1.048770e-03
#>  [14,] 0.0050131966 0.0032589864 2.091083e-03 1.325004e-03 8.295669e-04
#>  [15,] 0.0039965105 0.0025765328 1.639987e-03 1.031163e-03 6.408007e-04
#>  [16,] 0.0031112378 0.0019897138 1.256680e-03 7.842662e-04 4.838715e-04
#>  [17,] 0.0023677317 0.0015024449 9.418193e-04 5.835302e-04 3.575239e-04
#>  [18,] 0.0017634043 0.0011105135 6.910795e-04 4.251912e-04 2.587665e-04
#>  [19,] 0.0012868042 0.0008044264 4.970874e-04 3.037866e-04 1.836991e-04
#>  [20,] 0.0009214475 0.0005719684 3.510902e-04 2.132202e-04 1.281787e-04
#>  [21,] 0.0006490085 0.0004002582 2.442525e-04 1.475638e-04 8.830666e-05
#>  [22,] 0.0004517314 0.0002772580 1.685845e-04 1.016181e-04 6.076191e-05
#>  [23,] 0.0003141318 0.0001928235 1.175828e-04 7.130139e-05 4.303532e-05
#>  [24,] 0.0002241936 0.0001394627 8.671540e-05 5.396262e-05 3.363501e-05
#>  [25,] 0.0001743527 0.0001130262 7.391576e-05 4.873943e-05 3.234605e-05
#>  [26,] 0.0001626098 0.0001135817 8.026899e-05 5.709124e-05 4.063809e-05
#>  [27,] 0.0001941423 0.0001467483 1.110935e-04 8.365489e-05 6.232485e-05
#>  [28,] 0.0002837980 0.0002257791 1.776317e-04 1.375789e-04 1.045885e-04
#>  [29,] 0.0004598475 0.0003746771 2.995629e-04 2.344941e-04 1.794827e-04
#>  [30,] 0.0007693165 0.0006325895 5.085233e-04 3.992554e-04 3.060120e-04
#>  [31,] 0.0012850872 0.0010596192 8.527309e-04 6.695253e-04 5.128350e-04
#>  [32,] 0.0021147011 0.0017439840 1.402653e-03 1.100143e-03 8.415459e-04
#>  [33,] 0.0034103796 0.0028101199 2.257388e-03 1.768016e-03 1.350333e-03
#>  [34,] 0.0053791909 0.0044268467 3.551051e-03 2.776996e-03 2.117597e-03
#>  [35,] 0.0082915645 0.0068141321 5.458013e-03 4.261824e-03 3.244858e-03
#>  [36,] 0.0124855899 0.0102463767 8.195344e-03 6.389905e-03 4.858005e-03
#>  [37,] 0.0183639067 0.0150496454 1.202044e-02 9.359344e-03 7.105724e-03
#>  [38,] 0.0263797581 0.0215900942 1.722170e-02 1.339163e-02 1.015391e-02
#>  [39,] 0.0370091979 0.0302511921 2.410034e-02 1.871752e-02 1.417500e-02
#>  [40,] 0.0507077632 0.0413984207 3.294241e-02 2.555544e-02 1.933170e-02
#>  [41,] 0.0678522350 0.0553320060 4.398147e-02 3.408273e-02 2.575548e-02
#>  [42,] 0.0886712814 0.0722307950 5.735432e-02 4.440172e-02 3.352117e-02
#>  [43,] 0.1131723749 0.0920932875 7.305474e-02 5.650431e-02 4.262060e-02
#>  [44,] 0.1410756890 0.1146844882 9.089182e-02 7.024026e-02 5.293907e-02
#>  [45,] 0.1717678016 0.1394989442 1.104613e-01 8.529554e-02 6.423953e-02
#>  [46,] 0.2042881039 0.1657503788 1.311380e-01 1.011869e-01 7.615906e-02
#>  [47,] 0.2373582275 0.1923962523 1.520958e-01 1.172782e-01 8.822156e-02
#>  [48,] 0.2694595185 0.2182013400 1.723585e-01 1.328202e-01 9.986880e-02
#>  [49,] 0.2989562337 0.2418385234 1.908807e-01 1.470137e-01 1.105093e-01
#>  [50,] 0.3242540171 0.2620184921 2.066515e-01 1.590917e-01 1.195815e-01
#>  [51,] 0.3439760571 0.2776343229 2.188109e-01 1.684114e-01 1.266267e-01
#>  [52,] 0.3571348790 0.2879033422 2.267652e-01 1.745466e-01 1.313626e-01
#>  [53,] 0.3632772617 0.2924882869 2.302870e-01 1.773707e-01 1.337521e-01
#>  [54,] 0.3625836689 0.2915828667 2.295891e-01 1.771206e-01 1.340602e-01
#>  [55,] 0.3559111655 0.2859528088 2.253644e-01 1.744371e-01 1.328947e-01
#>  [56,] 0.3447783536 0.2769309876 2.187917e-01 1.703793e-01 1.312294e-01
#>  [57,] 0.3313001875 0.2663724786 2.115091e-01 1.664162e-01 1.304112e-01
#>  [58,] 0.3180873729 0.2565805658 2.055648e-01 1.643988e-01 1.321501e-01
#>  [59,] 0.3081278799 0.2502166517 2.033529e-01 1.665180e-01 1.384959e-01
#>  [60,] 0.3046664555 0.2502053924 2.075403e-01 1.752499e-01 1.517979e-01
#>  [61,] 0.3110927201 0.2596419846 2.209893e-01 1.932891e-01 1.746446e-01
#>  [62,] 0.3308413212 0.2817029860 2.466737e-01 2.234661e-01 2.097791e-01
#>  [63,] 0.3673010185 0.3195573737 2.875862e-01 2.686456e-01 2.599847e-01
#>  [64,] 0.4237255912 0.3762724659 3.466323e-01 3.316036e-01 3.279413e-01
#>  [65,] 0.5031393266 0.4547107620 4.265114e-01 4.148859e-01 4.160584e-01
#>  [66,] 0.6082335041 0.5574183433 5.295891e-01 5.206600e-01 5.263016e-01
#>  [67,] 0.7412563869 0.6865116901 6.577747e-01 6.505770e-01 6.600350e-01
#>  [68,] 0.9039055761 0.8435752739 8.124195e-01 8.056659e-01 8.179090e-01
#>  [69,] 1.0972358666 1.0295848134 9.942548e-01 9.862842e-01 9.998189e-01
#>  [70,] 1.3215964326 1.2448692696 1.203382e+00 1.192136e+00 1.204951e+00
#>  [71,] 1.5766080674 1.4891187118 1.439318e+00 1.422365e+00 1.431920e+00
#>  [72,] 1.8611854808 1.7614369067 1.701097e+00 1.675702e+00 1.678969e+00
#>  [73,] 2.1736032118 2.0604294955 1.987395e+00 1.950649e+00 1.944222e+00
#>  [74,] 2.5115980196 2.3843130710 2.296667e+00 2.245662e+00 2.225918e+00
#>  [75,] 2.8724957113 2.7310277399 2.627274e+00 2.559302e+00 2.522602e+00
#>  [76,] 3.2533446359 3.0983339968 2.977557e+00 2.890320e+00 2.833246e+00
#>  [77,] 3.6510294183 3.4838709709 3.345865e+00 3.237666e+00 3.157245e+00
#>  [78,] 4.0623266674 3.8851456748 3.730484e+00 3.600381e+00 3.494309e+00
#>  [79,] 4.4838534322 4.2994143472 4.129463e+00 3.977370e+00 3.844196e+00
#>  [80,] 4.9118582275 4.7234154935 4.540281e+00 4.367026e+00 4.206299e+00
#>  [81,] 5.3418252000 5.1529315345 4.959362e+00 4.766688e+00 4.579064e+00
#>  [82,] 5.7679125518 5.5822015317 5.381448e+00 5.171972e+00 4.959273e+00
#>  [83,] 6.1823234397 6.0032802936 5.798931e+00 5.576056e+00 5.341287e+00
#>  [84,] 6.5747914026 6.4055217477 6.201310e+00 5.969099e+00 5.716393e+00
#>  [85,] 6.9324182814 6.7754232207 6.575013e+00 6.338014e+00 6.072509e+00
#>  [86,] 7.2400923705 7.0970628878 6.903821e+00 6.666833e+00 6.394461e+00
#>  [87,] 7.4816145444 7.3532681787 7.170036e+00 6.937830e+00 6.665010e+00
#>  [88,] 7.6414789487 7.5274725606 7.356361e+00 7.133379e+00 6.866626e+00
#>  [89,] 7.7070403032 7.6059963431 7.448250e+00 7.238309e+00 6.983806e+00
#>  [90,] 7.6706276948 7.5802998712 7.436261e+00 7.242318e+00 7.005492e+00
#>  [91,] 7.5311101360 7.4486846978 7.317880e+00 7.141893e+00 6.927055e+00
#>  [92,] 7.2945214201 7.2170079248 7.098338e+00 6.941243e+00 6.751345e+00
#>  [93,] 6.9735895336 6.8982145321 6.790202e+00 6.651981e+00 6.488498e+00
#>  [94,] 6.5863078061 6.5108058168 6.411811e+00 6.291608e+00 6.154538e+00
#>  [95,] 6.1539203001 6.0766351239 5.984966e+00 5.881188e+00 5.769117e+00
#>  [96,] 5.6987807806 5.6185506118 5.532432e+00 5.442781e+00 5.352973e+00
#>  [97,] 5.2424535203 5.1583409931 5.075766e+00 4.997218e+00 4.925709e+00
#>  [98,] 4.8042046446 4.7152159670 4.633796e+00 4.562591e+00 4.504328e+00
#>  [99,]           NA           NA 4.221734e+00 4.153506e+00 4.102608e+00
#> [100,]           NA           NA           NA           NA           NA
#>               [,44]        [,45]        [,46]        [,47]        [,48]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,] 1.429973e-03 9.731354e-04 6.528897e-04 4.320922e-04 2.822469e-04
#>   [3,] 1.572166e-03 1.058693e-03 7.030830e-04 4.607424e-04 2.981060e-04
#>   [4,] 1.665722e-03 1.110225e-03 7.300230e-04 4.738358e-04 3.037585e-04
#>   [5,] 1.702500e-03 1.123493e-03 7.316844e-04 4.705363e-04 2.989637e-04
#>   [6,] 1.680844e-03 1.098583e-03 7.088580e-04 4.518021e-04 2.846010e-04
#>   [7,] 1.605238e-03 1.039481e-03 6.647534e-04 4.200581e-04 2.624192e-04
#>   [8,] 1.485047e-03 9.530932e-04 6.042804e-04 3.786896e-04 2.346925e-04
#>   [9,] 1.332687e-03 8.479754e-04 5.331899e-04 3.314777e-04 2.038571e-04
#>  [10,] 1.161650e-03 7.330380e-04 4.572480e-04 2.820836e-04 1.721975e-04
#>  [11,] 9.847472e-04 6.164563e-04 3.815751e-04 2.336581e-04 1.416197e-04
#>  [12,] 8.128130e-04 5.049164e-04 3.102201e-04 1.886086e-04 1.135299e-04
#>  [13,] 6.539747e-04 4.032369e-04 2.459793e-04 1.485225e-04 8.880847e-05
#>  [14,] 5.134516e-04 3.143281e-04 1.904230e-04 1.142147e-04 6.785798e-05
#>  [15,] 3.937769e-04 2.394015e-04 1.440678e-04 8.585807e-05 5.069634e-05
#>  [16,] 2.952861e-04 1.783271e-04 1.066261e-04 6.315238e-05 3.706808e-05
#>  [17,] 2.167245e-04 1.300420e-04 7.727510e-05 4.549677e-05 2.655267e-05
#>  [18,] 1.558516e-04 9.293994e-05 5.490172e-05 3.214131e-05 1.865666e-05
#>  [19,] 1.099657e-04 6.519668e-05 3.830135e-05 2.230599e-05 1.288376e-05
#>  [20,] 7.631197e-05 4.501587e-05 2.632310e-05 1.526521e-05 8.783176e-06
#>  [21,] 5.237288e-05 3.079907e-05 1.796778e-05 1.040329e-05 5.980545e-06
#>  [22,] 3.606383e-05 2.125903e-05 1.245268e-05 7.251049e-06 4.198319e-06
#>  [23,] 2.587399e-05 1.550447e-05 9.262494e-06 5.516456e-06 3.274145e-06
#>  [24,] 2.100200e-05 1.313014e-05 8.209246e-06 5.124172e-06 3.186760e-06
#>  [25,] 2.154391e-05 1.435135e-05 9.527053e-06 6.281113e-06 4.100350e-06
#>  [26,] 2.879828e-05 2.022726e-05 1.403156e-05 9.587524e-06 6.440051e-06
#>  [27,] 4.576145e-05 3.302303e-05 2.337804e-05 1.621622e-05 1.101330e-05
#>  [28,] 7.789278e-05 5.676650e-05 4.045588e-05 2.818506e-05 1.919341e-05
#>  [29,] 1.342308e-04 9.805558e-05 6.995775e-05 4.874829e-05 3.318201e-05
#>  [30,] 2.289288e-04 1.671635e-04 1.191553e-04 8.292743e-05 5.636371e-05
#>  [31,] 3.832427e-04 2.794632e-04 1.988947e-04 1.381903e-04 9.375802e-05
#>  [32,] 6.279324e-04 4.571422e-04 3.247904e-04 2.252619e-04 1.525571e-04
#>  [33,] 1.005928e-03 7.310965e-04 5.185388e-04 3.590130e-04 2.427126e-04
#>  [34,] 1.574954e-03 1.142785e-03 8.091955e-04 5.593200e-04 3.775002e-04
#>  [35,] 2.409610e-03 1.745685e-03 1.234170e-03 8.517258e-04 5.739496e-04
#>  [36,] 3.602227e-03 2.605864e-03 1.839593e-03 1.267673e-03 8.529870e-04
#>  [37,] 5.261655e-03 3.801065e-03 2.679653e-03 1.844031e-03 1.239108e-03
#>  [38,] 7.509101e-03 5.417692e-03 3.814461e-03 2.621626e-03 1.759395e-03
#>  [39,] 1.047027e-02 7.545167e-03 5.306108e-03 3.642553e-03 2.441723e-03
#>  [40,] 1.426345e-02 1.026742e-02 7.212729e-03 4.946145e-03 3.312107e-03
#>  [41,] 1.898377e-02 1.365167e-02 9.580738e-03 6.563732e-03 4.391243e-03
#>  [42,] 2.468475e-02 1.773536e-02 1.243579e-02 8.512568e-03 5.690564e-03
#>  [43,] 3.135913e-02 2.251264e-02 1.577352e-02 1.078967e-02 7.208266e-03
#>  [44,] 3.892200e-02 2.792251e-02 1.955151e-02 1.336658e-02 8.926058e-03
#>  [45,] 4.719947e-02 3.384116e-02 2.368432e-02 1.618634e-02 1.080751e-02
#>  [46,] 5.592671e-02 4.008103e-02 2.804336e-02 1.916397e-02 1.279896e-02
#>  [47,] 6.475790e-02 4.639876e-02 3.246326e-02 2.219175e-02 1.483399e-02
#>  [48,] 7.329004e-02 5.251332e-02 3.675589e-02 2.515013e-02 1.684221e-02
#>  [49,] 8.110029e-02 5.813458e-02 4.073231e-02 2.792499e-02 1.876314e-02
#>  [50,] 8.779485e-02 6.300104e-02 4.423221e-02 3.043110e-02 2.056554e-02
#>  [51,] 9.306571e-02 6.692454e-02 4.715983e-02 3.264176e-02 2.227253e-02
#>  [52,] 9.675025e-02 6.983902e-02 4.952472e-02 3.462381e-02 2.399272e-02
#>  [53,] 9.888896e-02 7.185011e-02 5.148559e-02 3.657759e-02 2.595731e-02
#>  [54,] 9.977679e-02 7.328285e-02 5.339567e-02 3.888073e-02 2.856301e-02
#>  [55,] 1.000053e-01 7.472533e-02 5.584792e-02 4.213485e-02 3.241965e-02
#>  [56,] 1.004935e-01 7.706635e-02 5.971811e-02 4.721272e-02 3.840033e-02
#>  [57,] 1.025077e-01 8.152508e-02 6.620265e-02 5.530227e-02 4.768964e-02
#>  [58,] 1.076668e-01 8.966946e-02 7.684629e-02 6.794102e-02 6.182263e-02
#>  [59,] 1.179340e-01 1.034181e-01 9.355226e-02 8.703188e-02 8.270434e-02
#>  [60,] 1.355862e-01 1.250181e-01 1.185649e-01 1.148286e-01 1.125967e-01
#>  [61,] 1.631585e-01 1.569899e-01 1.544136e-01 1.538783e-01 1.540590e-01
#>  [62,] 2.033534e-01 2.020297e-01 2.038082e-01 2.069093e-01 2.098305e-01
#>  [63,] 2.589125e-01 2.628660e-01 2.694803e-01 2.766603e-01 2.826492e-01
#>  [64,] 3.324496e-01 3.420703e-01 3.539739e-01 3.656529e-01 3.750121e-01
#>  [65,] 4.262575e-01 4.418369e-01 4.594004e-01 4.759274e-01 4.888948e-01
#>  [66,] 5.421065e-01 5.637553e-01 5.871869e-01 6.087697e-01 6.254648e-01
#>  [67,] 6.810660e-01 7.086096e-01 7.378560e-01 7.644746e-01 7.848305e-01
#>  [68,] 8.433823e-01 8.762449e-01 9.108793e-01 9.421885e-01 9.658756e-01
#>  [69,] 1.028442e+00 1.065534e+00 1.104646e+00 1.139875e+00 1.166220e+00
#>  [70,] 1.234845e+00 1.274468e+00 1.316563e+00 1.354426e+00 1.382336e+00
#>  [71,] 1.460575e+00 1.500364e+00 1.543300e+00 1.581921e+00 1.609810e+00
#>  [72,] 1.703268e+00 1.740182e+00 1.781132e+00 1.818003e+00 1.843747e+00
#>  [73,] 1.960511e+00 1.990881e+00 2.026357e+00 2.058331e+00 2.079233e+00
#>  [74,] 2.230147e+00 2.249783e+00 2.275710e+00 2.299037e+00 2.311836e+00
#>  [75,] 2.510520e+00 2.514876e+00 2.526718e+00 2.537136e+00 2.538053e+00
#>  [76,] 2.800626e+00 2.785013e+00 2.777956e+00 2.770832e+00 2.755665e+00
#>  [77,] 3.100141e+00 3.059978e+00 3.029162e+00 2.999690e+00 2.963977e+00
#>  [78,] 3.409310e+00 3.340400e+00 3.281192e+00 3.224649e+00 3.163890e+00
#>  [79,] 3.728676e+00 3.627496e+00 3.535798e+00 3.447853e+00 3.357805e+00
#>  [80,] 4.058647e+00 3.922637e+00 3.795219e+00 3.672284e+00 3.549308e+00
#>  [81,] 4.398883e+00 4.226727e+00 4.061570e+00 3.901175e+00 3.742627e+00
#>  [82,] 4.747543e+00 4.539426e+00 4.336043e+00 4.137216e+00 3.941851e+00
#>  [83,] 5.100475e+00 4.858281e+00 4.618002e+00 4.381609e+00 4.149962e+00
#>  [84,] 5.450493e+00 5.177932e+00 4.904106e+00 4.633118e+00 4.367807e+00
#>  [85,] 5.786982e+00 5.489601e+00 5.187673e+00 4.887300e+00 4.593214e+00
#>  [86,] 6.096053e+00 5.781097e+00 5.458523e+00 5.136176e+00 4.820475e+00
#>  [87,] 6.361435e+00 6.037541e+00 5.703499e+00 5.368536e+00 5.040437e+00
#>  [88,] 6.566124e+00 6.242835e+00 5.907724e+00 5.570957e+00 5.241269e+00
#>  [89,] 6.694591e+00 6.381723e+00 6.056481e+00 5.729465e+00 5.409881e+00
#>  [90,] 6.735165e+00 6.442085e+00 6.137360e+00 5.831515e+00 5.533714e+00
#>  [91,] 6.682045e+00 6.416942e+00 6.142237e+00 5.867894e+00 5.602544e+00
#>  [92,] 6.536454e+00 6.305700e+00 6.068584e+00 5.834084e+00 5.609873e+00
#>  [93,] 6.306607e+00 6.114287e+00 5.919779e+00 5.730753e+00 5.553587e+00
#>  [94,] 6.006474e+00 5.854140e+00 5.704350e+00 5.563264e+00 5.435751e+00
#>  [95,] 5.653676e+00 5.540314e+00 5.434360e+00 5.340385e+00 5.261668e+00
#>  [96,] 5.267048e+00 5.189234e+00 5.123414e+00 5.072607e+00 5.038540e+00
#>  [97,] 4.864494e+00 4.816690e+00 4.784854e+00 4.770586e+00 4.774206e+00
#>  [98,] 4.461596e+00 4.436554e+00 4.430623e+00 4.444187e+00 4.476381e+00
#>  [99,] 4.071107e+00 4.060402e+00 4.071003e+00 4.102344e+00 4.152647e+00
#> [100,]           NA           NA           NA           NA           NA
#>               [,49]        [,50]        [,51]        [,52]        [,53]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,] 1.820712e-04 1.160520e-04 7.313073e-05 4.558447e-05 2.812126e-05
#>   [3,] 1.905398e-04 1.203763e-04 7.520915e-05 4.649485e-05 2.845581e-05
#>   [4,] 1.924318e-04 1.205336e-04 7.468832e-05 4.580759e-05 2.782186e-05
#>   [5,] 1.877739e-04 1.166474e-04 7.170747e-05 4.364428e-05 2.631382e-05
#>   [6,] 1.772783e-04 1.092530e-04 6.664904e-05 4.026772e-05 2.410683e-05
#>   [7,] 1.621615e-04 9.917224e-05 6.005413e-05 3.602661e-05 2.142129e-05
#>   [8,] 1.439165e-04 8.736525e-05 5.252919e-05 3.129758e-05 1.848758e-05
#>   [9,] 1.240847e-04 7.479096e-05 4.466144e-05 2.643507e-05 1.551675e-05
#>  [10,] 1.040679e-04 6.229640e-05 3.695526e-05 2.173530e-05 1.268052e-05
#>  [11,] 8.500098e-05 5.054674e-05 2.979479e-05 1.741693e-05 1.010160e-05
#>  [12,] 6.769062e-05 3.999679e-05 2.343185e-05 1.361684e-05 7.853008e-06
#>  [13,] 5.261316e-05 3.089717e-05 1.799415e-05 1.039761e-05 5.963820e-06
#>  [14,] 3.995424e-05 2.332447e-05 1.350671e-05 7.762023e-06 4.428793e-06
#>  [15,] 2.967273e-05 1.722367e-05 9.919277e-06 5.670453e-06 3.219096e-06
#>  [16,] 2.157229e-05 1.245310e-05 7.134121e-06 4.057702e-06 2.292395e-06
#>  [17,] 1.536814e-05 8.825038e-06 5.030231e-06 2.847263e-06 1.601129e-06
#>  [18,] 1.074218e-05 6.138073e-06 3.482117e-06 1.962071e-06 1.098584e-06
#>  [19,] 7.383595e-06 4.200341e-06 2.372881e-06 1.331749e-06 7.428563e-07
#>  [20,] 5.016085e-06 2.844563e-06 1.602394e-06 8.969876e-07 4.991486e-07
#>  [21,] 3.414757e-06 1.937139e-06 1.092087e-06 6.120009e-07 3.410034e-07
#>  [22,] 2.417384e-06 1.384251e-06 7.882062e-07 4.462326e-07 2.511693e-07
#>  [23,] 1.935352e-06 1.138337e-06 6.655933e-07 3.865306e-07 2.228357e-07
#>  [24,] 1.970365e-06 1.208687e-06 7.342764e-07 4.411655e-07 2.620379e-07
#>  [25,] 2.643808e-06 1.680428e-06 1.051469e-06 6.472435e-07 3.921491e-07
#>  [26,] 4.246807e-06 2.746919e-06 1.742034e-06 1.083351e-06 6.615462e-07
#>  [27,] 7.320371e-06 4.761403e-06 3.031008e-06 1.889589e-06 1.155730e-06
#>  [28,] 1.277607e-05 8.314466e-06 5.292180e-06 3.297398e-06 2.015337e-06
#>  [29,] 2.206784e-05 1.434386e-05 9.116735e-06 5.671588e-06 3.461478e-06
#>  [30,] 3.742326e-05 2.428190e-05 1.540507e-05 9.566416e-06 5.829536e-06
#>  [31,] 6.213729e-05 4.024192e-05 2.548266e-05 1.579620e-05 9.611749e-06
#>  [32,] 1.009205e-04 6.523870e-05 4.123654e-05 2.551844e-05 1.550746e-05
#>  [33,] 1.602776e-04 1.034271e-04 6.526279e-05 4.032346e-05 2.447769e-05
#>  [34,] 2.488696e-04 1.603295e-04 1.010064e-04 6.231971e-05 3.779768e-05
#>  [35,] 3.777869e-04 2.430052e-04 1.528654e-04 9.419760e-05 5.709800e-05
#>  [36,] 5.606345e-04 3.601016e-04 2.262213e-04 1.392497e-04 8.438131e-05
#>  [37,] 8.133134e-04 5.217117e-04 3.273514e-04 2.013216e-04 1.220007e-04
#>  [38,] 1.153378e-03 7.389679e-04 4.631808e-04 2.846677e-04 1.725864e-04
#>  [39,] 1.598877e-03 1.023313e-03 6.408396e-04 3.936972e-04 2.389125e-04
#>  [40,] 2.166644e-03 1.385434e-03 8.670222e-04 5.326078e-04 3.237091e-04
#>  [41,] 2.870098e-03 1.833903e-03 1.147184e-03 7.049399e-04 4.294425e-04
#>  [42,] 3.716744e-03 2.373669e-03 1.484673e-03 9.131193e-04 5.581162e-04
#>  [43,] 4.705732e-03 3.004625e-03 1.879967e-03 1.158115e-03 7.111879e-04
#>  [44,] 5.825963e-03 3.720626e-03 2.330272e-03 1.439402e-03 8.897469e-04
#>  [45,] 7.055377e-03 4.509404e-03 2.829833e-03 1.755500e-03 1.095172e-03
#>  [46,] 8.362158e-03 5.353946e-03 3.371398e-03 2.105460e-03 1.330577e-03
#>  [47,] 9.708622e-03 6.235971e-03 3.949389e-03 2.491769e-03 1.603481e-03
#>  [48,] 1.105855e-02 7.142227e-03 4.565445e-03 2.925326e-03 1.930281e-03
#>  [49,] 1.238869e-02 8.074388e-03 5.237154e-03 3.433264e-03 2.343318e-03
#>  [50,] 1.370522e-02 9.063429e-03 6.010929e-03 4.070633e-03 2.901508e-03
#>  [51,] 1.506576e-02 1.018944e-02 6.980124e-03 4.937103e-03 3.705722e-03
#>  [52,] 1.660766e-02 1.160787e-02 8.309566e-03 6.199925e-03 4.920174e-03
#>  [53,] 1.858317e-02 1.358298e-02 1.026749e-02 8.124252e-03 6.800942e-03
#>  [54,] 2.140141e-02 1.652894e-02 1.326540e-02 1.111138e-02 9.732219e-03
#>  [55,] 2.567656e-02 2.105779e-02 1.790517e-02 1.574437e-02 1.426983e-02
#>  [56,] 3.227968e-02 2.803188e-02 2.503100e-02 2.283861e-02 2.118971e-02
#>  [57,] 4.238945e-02 3.861568e-02 3.578113e-02 3.349239e-02 3.153664e-02
#>  [58,] 5.753395e-02 5.431880e-02 5.163090e-02 4.912925e-02 4.666532e-02
#>  [59,] 7.961222e-02 7.701856e-02 7.441568e-02 7.152086e-02 6.826310e-02
#>  [60,] 1.108819e-01 1.089481e-01 1.063195e-01 1.027766e-01 9.834113e-02
#>  [61,] 1.538984e-01 1.526351e-01 1.498146e-01 1.452855e-01 1.391805e-01
#>  [62,] 2.113937e-01 2.107793e-01 2.075407e-01 2.015999e-01 1.932220e-01
#>  [63,] 2.860890e-01 2.860633e-01 2.821178e-01 2.742542e-01 2.628956e-01
#>  [64,] 3.804470e-01 3.809022e-01 3.758989e-01 3.655256e-01 3.503920e-01
#>  [65,] 4.963828e-01 4.971521e-01 4.906811e-01 4.771536e-01 4.573956e-01
#>  [66,] 6.349675e-01 6.358099e-01 6.274090e-01 6.100506e-01 5.848053e-01
#>  [67,] 7.961695e-01 7.967513e-01 7.859122e-01 7.640431e-01 7.324824e-01
#>  [68,] 9.786810e-01 9.785526e-01 9.647243e-01 9.376893e-01 8.990659e-01
#>  [69,] 1.179875e+00 1.178440e+00 1.161025e+00 1.128211e+00 1.081894e+00
#>  [70,] 1.395915e+00 1.392394e+00 1.370727e+00 1.331564e+00 1.277052e+00
#>  [71,] 1.622024e+00 1.615403e+00 1.588723e+00 1.542658e+00 1.479569e+00
#>  [72,] 1.852882e+00 1.841862e+00 1.809252e+00 1.755705e+00 1.683726e+00
#>  [73,] 2.083110e+00 2.066046e+00 2.026375e+00 1.964668e+00 1.883492e+00
#>  [74,] 2.307785e+00 2.282639e+00 2.234491e+00 2.163772e+00 2.073013e+00
#>  [75,] 2.522917e+00 2.487235e+00 2.428861e+00 2.348036e+00 2.247158e+00
#>  [76,] 2.725863e+00 2.676787e+00 2.606091e+00 2.513788e+00 2.402056e+00
#>  [77,] 2.915612e+00 2.849961e+00 2.764538e+00 2.659126e+00 2.535605e+00
#>  [78,] 3.092943e+00 3.007355e+00 2.904610e+00 2.784274e+00 2.647890e+00
#>  [79,] 3.260393e+00 3.151560e+00 3.028887e+00 2.891784e+00 2.741438e+00
#>  [80,] 3.422019e+00 3.286982e+00 3.142032e+00 2.986505e+00 2.821244e+00
#>  [81,] 3.582903e+00 3.419410e+00 3.250404e+00 3.075251e+00 2.894480e+00
#>  [82,] 3.748393e+00 3.555286e+00 3.361367e+00 3.166129e+00 2.969845e+00
#>  [83,] 3.923121e+00 3.700716e+00 3.482287e+00 3.267553e+00 3.056579e+00
#>  [84,] 4.109913e+00 3.860324e+00 3.619359e+00 3.387026e+00 3.163227e+00
#>  [85,] 4.308784e+00 4.036147e+00 3.776409e+00 3.529888e+00 3.296342e+00
#>  [86,] 4.516262e+00 4.226806e+00 3.953933e+00 3.698235e+00 3.459325e+00
#>  [87,] 4.725247e+00 4.427160e+00 4.148569e+00 3.890251e+00 3.651635e+00
#>  [88,] 4.925543e+00 4.628597e+00 4.353172e+00 4.100083e+00 3.868500e+00
#>  [89,] 5.105016e+00 4.819950e+00 4.557491e+00 4.318303e+00 4.101197e+00
#>  [90,] 5.251182e+00 4.988866e+00 4.749329e+00 4.532871e+00 4.337820e+00
#>  [91,] 5.352893e+00 5.123359e+00 4.915954e+00 4.730395e+00 4.564410e+00
#>  [92,] 5.401731e+00 5.213199e+00 5.045459e+00 4.897460e+00 4.766229e+00
#>  [93,] 5.392824e+00 5.250854e+00 5.127824e+00 5.021781e+00 4.928992e+00
#>  [94,] 5.324920e+00 5.231844e+00 5.155522e+00 5.093038e+00 5.039894e+00
#>  [95,] 5.199808e+00 5.154519e+00 5.123640e+00 5.103317e+00 5.088354e+00
#>  [96,] 5.021354e+00 5.019475e+00 5.029668e+00 5.047254e+00 5.066467e+00
#>  [97,] 4.794550e+00 4.828924e+00 4.873194e+00 4.922037e+00 4.969286e+00
#>  [98,] 4.524975e+00 4.586385e+00 4.655817e+00 4.727520e+00 4.795135e+00
#>  [99,] 4.218897e+00 4.296900e+00 4.381460e+00 4.466642e+00 4.546097e+00
#> [100,]           NA           NA           NA           NA           NA
#>               [,54]        [,55]        [,56]        [,57]        [,58]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,] 1.717839e-05 1.039649e-05 6.236978e-06 3.710822e-06 2.190792e-06
#>   [3,] 1.725017e-05 1.036322e-05 6.172981e-06 3.647654e-06 2.139289e-06
#>   [4,] 1.674247e-05 9.987475e-06 5.908960e-06 3.468966e-06 2.021791e-06
#>   [5,] 1.572358e-05 9.316335e-06 5.476174e-06 3.194911e-06 1.850971e-06
#>   [6,] 1.430728e-05 8.422091e-06 4.919697e-06 2.853121e-06 1.643509e-06
#>   [7,] 1.263051e-05 7.388531e-06 4.290071e-06 2.473690e-06 1.417113e-06
#>   [8,] 1.083222e-05 6.298385e-06 3.635967e-06 2.084935e-06 1.188088e-06
#>   [9,] 9.036493e-06 5.223745e-06 2.998811e-06 1.710418e-06 9.697083e-07
#>  [10,] 7.341656e-06 4.220257e-06 2.409747e-06 1.367385e-06 7.714262e-07
#>  [11,] 5.815652e-06 3.325029e-06 1.888772e-06 1.066468e-06 5.988200e-07
#>  [12,] 4.496609e-06 2.557533e-06 1.445575e-06 8.123417e-07 4.540565e-07
#>  [13,] 3.397050e-06 1.922479e-06 1.081429e-06 6.049296e-07 3.366474e-07
#>  [14,] 2.510015e-06 1.413650e-06 7.915444e-07 4.408276e-07 2.442953e-07
#>  [15,] 1.815609e-06 1.017831e-06 5.673947e-07 3.146617e-07 1.736786e-07
#>  [16,] 1.286947e-06 7.182645e-07 3.987061e-07 2.202223e-07 1.210922e-07
#>  [17,] 8.948997e-07 4.973502e-07 2.749701e-07 1.513051e-07 8.291130e-08
#>  [18,] 6.114869e-07 3.385088e-07 1.864629e-07 1.022622e-07 5.588929e-08
#>  [19,] 4.120107e-07 2.273212e-07 1.248436e-07 6.831574e-08 3.732328e-08
#>  [20,] 2.762376e-07 1.521242e-07 8.345090e-08 4.570734e-08 2.513698e-08
#>  [21,] 1.889991e-07 1.042940e-07 5.743756e-08 3.176941e-08 1.793558e-08
#>  [22,] 1.406218e-07 7.845983e-08 4.388503e-08 2.500825e-08 1.509648e-08
#>  [23,] 1.276219e-07 7.290054e-08 4.205234e-08 2.529850e-08 1.697411e-08
#>  [24,] 1.541294e-07 9.040014e-08 5.392856e-08 3.431004e-08 2.532825e-08
#>  [25,] 2.345809e-07 1.398825e-07 8.529719e-08 5.632966e-08 4.413986e-08
#>  [26,] 3.983228e-07 2.392185e-07 1.475812e-07 9.970721e-08 8.107054e-08
#>  [27,] 6.968903e-07 4.196885e-07 2.608213e-07 1.792578e-07 1.499654e-07
#>  [28,] 1.214834e-06 7.326712e-07 4.582417e-07 3.200939e-07 2.750157e-07
#>  [29,] 2.084987e-06 1.259190e-06 7.929699e-07 5.635543e-07 4.975100e-07
#>  [30,] 3.508921e-06 2.122930e-06 1.347582e-06 9.761410e-07 8.865412e-07
#>  [31,] 5.782935e-06 3.507202e-06 2.247226e-06 1.662686e-06 1.555620e-06
#>  [32,] 9.329131e-06 5.676008e-06 3.677109e-06 2.785329e-06 2.687896e-06
#>  [33,] 1.472996e-05 8.998867e-06 5.905126e-06 4.590311e-06 4.573588e-06
#>  [34,] 2.276306e-05 1.397835e-05 9.310310e-06 7.445017e-06 7.664218e-06
#>  [35,] 3.443140e-05 2.127850e-05 1.441770e-05 1.188814e-05 1.264923e-05
#>  [36,] 5.098238e-05 3.175179e-05 2.194011e-05 1.869616e-05 2.056130e-05
#>  [37,] 7.390852e-05 4.646178e-05 3.282751e-05 2.896961e-05 3.291687e-05
#>  [38,] 1.049237e-04 6.669994e-05 4.832492e-05 4.424246e-05 5.189771e-05
#>  [39,] 1.459127e-04 9.399712e-05 7.004140e-05 6.661802e-05 8.057760e-05
#>  [40,] 1.988591e-04 1.301355e-04 1.000350e-04 9.893468e-05 1.231949e-04
#>  [41,] 2.657716e-04 1.771758e-04 1.409238e-04 1.449660e-04 1.854680e-04
#>  [42,] 3.486481e-04 2.375296e-04 1.960425e-04 2.096634e-04 2.749479e-04
#>  [43,] 4.495485e-04 3.141292e-04 2.696817e-04 2.994595e-04 4.014027e-04
#>  [44,] 5.708918e-04 4.107854e-04 3.674736e-04 4.226707e-04 5.772397e-04
#>  [45,] 7.161547e-04 5.328761e-04 4.970368e-04 5.900746e-04 8.179980e-04
#>  [46,] 8.912371e-04 6.885915e-04 6.690649e-04 8.158027e-04 1.142999e-03
#>  [47,] 1.106879e-03 8.910746e-04 8.991502e-04 1.118789e-03 1.576334e-03
#>  [48,] 1.382669e-03 1.161950e-03 1.210782e-03 1.525152e-03 2.148508e-03
#>  [49,] 1.753391e-03 1.536929e-03 1.640147e-03 2.072087e-03 2.899247e-03
#>  [50,] 2.278638e-03 2.074382e-03 2.243572e-03 2.814029e-03 3.882189e-03
#>  [51,] 3.056871e-03 2.867985e-03 3.108644e-03 3.832095e-03 5.172426e-03
#>  [52,] 4.245128e-03 4.064634e-03 4.370169e-03 5.247926e-03 6.878021e-03
#>  [53,] 6.085529e-03 5.888722e-03 6.232062e-03 7.243026e-03 9.156665e-03
#>  [54,] 8.939203e-03 8.673462e-03 8.995872e-03 1.008441e-02 1.223838e-02
#>  [55,] 1.332723e-02 1.289895e-02 1.309582e-02 1.415657e-02 1.645460e-02
#>  [56,] 1.997651e-02 1.923515e-02 1.913880e-02 1.999868e-02 2.227270e-02
#>  [57,] 2.986622e-02 2.858581e-02 2.794583e-02 2.834381e-02 3.033370e-02
#>  [58,] 4.426735e-02 4.212657e-02 4.058897e-02 4.015514e-02 4.148825e-02
#>  [59,] 6.476548e-02 6.132803e-02 5.841524e-02 5.665130e-02 5.682427e-02
#>  [60,] 9.325420e-02 8.795233e-02 8.304699e-02 7.931141e-02 7.767721e-02
#>  [61,] 1.318866e-01 1.240112e-01 1.163476e-01 1.098490e-01 1.056129e-01
#>  [62,] 1.829744e-01 1.716757e-01 1.603428e-01 1.501455e-01 1.423730e-01
#>  [63,] 2.488289e-01 2.331313e-01 2.170914e-01 2.021365e-01 1.897766e-01
#>  [64,] 3.315485e-01 3.103828e-01 2.885069e-01 2.676502e-01 2.495741e-01
#>  [65,] 4.327666e-01 4.050183e-01 3.761391e-01 3.482054e-01 3.232590e-01
#>  [66,] 5.533853e-01 5.179571e-01 4.809354e-01 4.447839e-01 4.118502e-01
#>  [67,] 6.933308e-01 6.492123e-01 6.030082e-01 5.576019e-01 5.156649e-01
#>  [68,] 8.513667e-01 7.977004e-01 7.414413e-01 6.859107e-01 6.341112e-01
#>  [69,] 1.025002e+00 9.611356e-01 8.941674e-01 8.278574e-01 7.655331e-01
#>  [70,] 1.210518e+00 1.136031e+00 1.057945e+00 9.804375e-01 9.071400e-01
#>  [71,] 1.403127e+00 1.317828e+00 1.228455e+00 1.139564e+00 1.055053e+00
#>  [72,] 1.597260e+00 1.501146e+00 1.400527e+00 1.300269e+00 1.204489e+00
#>  [73,] 1.786963e+00 1.680163e+00 1.568492e+00 1.457043e+00 1.350092e+00
#>  [74,] 1.966386e+00 1.849087e+00 1.726653e+00 1.604307e+00 1.486410e+00
#>  [75,] 2.130325e+00 2.002708e+00 1.869850e+00 1.736987e+00 1.608488e+00
#>  [76,] 2.274791e+00 2.136994e+00 1.994072e+00 1.851152e+00 1.712525e+00
#>  [77,] 2.397557e+00 2.249670e+00 2.097069e+00 1.944650e+00 1.796529e+00
#>  [78,] 2.498622e+00 2.340719e+00 2.178885e+00 2.017654e+00 1.860865e+00
#>  [79,] 2.580521e+00 2.412729e+00 2.242215e+00 2.073021e+00 1.908602e+00
#>  [80,] 2.648382e+00 2.470969e+00 2.292486e+00 2.116364e+00 1.945557e+00
#>  [81,] 2.709664e+00 2.523136e+00 2.337606e+00 2.155776e+00 1.979988e+00
#>  [82,] 2.773522e+00 2.578725e+00 2.387317e+00 2.201170e+00 2.021912e+00
#>  [83,] 2.849817e+00 2.648041e+00 2.452209e+00 2.263290e+00 2.082110e+00
#>  [84,] 2.947878e+00 2.740956e+00 2.542484e+00 2.352484e+00 2.170926e+00
#>  [85,] 3.075173e+00 2.865573e+00 2.666633e+00 2.477414e+00 2.297007e+00
#>  [86,] 3.236103e+00 3.027001e+00 2.830204e+00 2.643840e+00 2.466140e+00
#>  [87,] 3.431120e+00 3.226412e+00 3.034843e+00 2.853668e+00 2.680310e+00
#>  [88,] 3.656313e+00 3.460538e+00 3.277725e+00 3.104338e+00 2.937091e+00
#>  [89,] 3.903526e+00 3.721655e+00 3.551434e+00 3.388647e+00 3.229410e+00
#>  [90,] 4.160964e+00 3.998051e+00 3.844319e+00 3.694996e+00 3.545737e+00
#>  [91,] 4.414186e+00 4.274897e+00 4.141261e+00 4.008079e+00 3.870691e+00
#>  [92,] 4.647333e+00 4.535418e+00 4.424788e+00 4.309944e+00 4.186060e+00
#>  [93,] 4.844409e+00 4.762221e+00 4.676421e+00 4.581347e+00 4.472145e+00
#>  [94,] 4.990483e+00 4.938622e+00 4.878111e+00 4.803254e+00 4.709295e+00
#>  [95,] 5.072676e+00 5.049845e+00 5.013594e+00 4.958310e+00 4.879444e+00
#>  [96,] 5.080896e+00 5.083988e+00 5.069532e+00 5.032109e+00 4.967449e+00
#>  [97,] 5.008367e+00 5.032752e+00 5.036408e+00 5.014193e+00 4.962162e+00
#>  [98,] 4.852096e+00 4.892044e+00 4.909223e+00 4.898826e+00 4.857245e+00
#>  [99,] 4.613435e+00 4.662587e+00 4.688154e+00 4.685686e+00 4.651903e+00
#> [100,]           NA           NA           NA           NA           NA
#>               [,59]        [,60]        [,61]        [,62]        [,63]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,] 1.284090e-06 7.476274e-07           NA           NA           NA
#>   [3,] 1.245895e-06 7.208924e-07 4.146287e-07 2.371789e-07 1.350064e-07
#>   [4,] 1.170396e-06 6.732916e-07 3.850896e-07 2.190915e-07 1.240552e-07
#>   [5,] 1.065390e-06 6.095284e-07 3.467888e-07 1.963052e-07 1.106131e-07
#>   [6,] 9.408049e-07 5.354364e-07 3.031113e-07 1.707607e-07 9.577940e-08
#>   [7,] 8.069469e-07 4.569506e-07 2.574421e-07 1.443705e-07 8.062486e-08
#>   [8,] 6.731151e-07 3.793276e-07 2.127277e-07 1.187731e-07 6.605373e-08
#>   [9,] 5.467190e-07 3.066690e-07 1.712206e-07 9.519652e-08 5.273071e-08
#>  [10,] 4.328918e-07 2.417364e-07 1.343937e-07 7.441955e-08 4.106424e-08
#>  [11,] 3.345185e-07 1.860006e-07 1.029851e-07 5.680631e-08 3.123053e-08
#>  [12,] 2.525504e-07 1.398451e-07 7.712643e-08 4.238518e-08 2.322122e-08
#>  [13,] 1.864673e-07 1.028447e-07 5.650829e-08 3.094585e-08 1.689994e-08
#>  [14,] 1.347749e-07 7.405451e-08 4.054689e-08 2.213489e-08 1.205705e-08
#>  [15,] 9.545435e-08 5.226560e-08 2.852869e-08 1.553777e-08 8.456866e-09
#>  [16,] 6.632110e-08 3.620556e-08 1.972285e-08 1.074327e-08 5.876655e-09
#>  [17,] 4.528064e-08 2.467997e-08 1.346204e-08 7.393132e-09 4.141778e-09
#>  [18,] 3.049031e-08 1.666440e-08 9.200341e-09 5.226199e-09 3.167778e-09
#>  [19,] 2.045279e-08 1.136577e-08 6.565260e-09 4.134640e-09 3.030156e-09
#>  [20,] 1.407430e-08 8.280229e-09 5.430455e-09 4.263188e-09 4.100867e-09
#>  [21,] 1.072975e-08 7.286359e-09 6.052795e-09 6.206655e-09 7.325140e-09
#>  [22,] 1.038922e-08 8.832927e-09 9.348639e-09 1.140686e-08 1.477718e-08
#>  [23,] 1.388533e-08 1.431881e-08 1.744187e-08 2.293399e-08 3.075212e-08
#>  [24,] 2.344678e-08 2.683235e-08 3.471927e-08 4.698694e-08 6.386355e-08
#>  [25,] 4.370443e-08 5.253788e-08 6.980712e-08 9.570553e-08 1.309825e-07
#>  [26,] 8.351082e-08 1.031985e-07 1.391807e-07 1.923209e-07 2.644704e-07
#>  [27,] 1.591296e-07 2.006487e-07 2.736016e-07 3.803742e-07 5.251618e-07
#>  [28,] 2.996844e-07 3.845377e-07 5.293337e-07 7.398394e-07 1.025134e-06
#>  [29,] 5.562498e-07 7.254222e-07 1.007230e-06 1.414662e-06 1.966703e-06
#>  [30,] 1.016677e-06 1.346391e-06 1.884444e-06 2.658660e-06 3.707580e-06
#>  [31,] 1.829216e-06 2.457913e-06 3.465801e-06 4.910126e-06 6.867003e-06
#>  [32,] 3.239252e-06 4.412601e-06 6.264915e-06 8.909916e-06 1.249407e-05
#>  [33,] 5.645029e-06 7.788995e-06 1.112877e-05 1.588327e-05 2.232740e-05
#>  [34,] 9.679918e-06 1.351619e-05 1.942370e-05 2.781175e-05 3.918403e-05
#>  [35,] 1.633049e-05 2.305378e-05 3.330456e-05 4.782745e-05 6.752401e-05
#>  [36,] 2.710080e-05 3.864333e-05 5.609170e-05 8.076588e-05 1.142428e-04
#>  [37,] 4.423356e-05 6.364783e-05 9.278035e-05 1.339133e-04 1.897433e-04
#>  [38,] 7.099708e-05 1.029924e-04 1.507018e-04 2.179769e-04 3.093278e-04
#>  [39,] 1.120427e-04 1.637117e-04 2.403439e-04 3.482876e-04 4.949223e-04
#>  [40,] 1.738300e-04 2.555971e-04 3.763151e-04 5.462102e-04 7.770957e-04
#>  [41,] 2.651065e-04 3.919147e-04 5.784064e-04 8.406860e-04 1.197261e-03
#>  [42,] 3.974169e-04 5.901434e-04 8.726594e-04 1.269768e-03 1.809847e-03
#>  [43,] 5.856056e-04 8.726542e-04 1.292306e-03 1.881927e-03 2.684117e-03
#>  [44,] 8.482752e-04 1.267235e-03 1.878398e-03 2.736850e-03 3.905187e-03
#>  [45,] 1.208178e-03 1.807360e-03 2.679935e-03 3.905378e-03 5.573741e-03
#>  [46,] 1.692560e-03 2.532145e-03 3.753305e-03 5.468271e-03 7.803894e-03
#>  [47,] 2.333572e-03 3.486004e-03 5.160944e-03 7.513555e-03 1.071880e-02
#>  [48,] 3.168985e-03 4.718171e-03 6.969305e-03 1.013242e-02 1.444384e-02
#>  [49,] 4.243664e-03 6.282496e-03 9.246463e-03 1.341398e-02 1.909763e-02
#>  [50,] 5.612500e-03 8.238180e-03 1.206007e-02 1.743961e-02 2.478173e-02
#>  [51,] 7.345738e-03 1.065246e-02 1.547677e-02 2.227828e-02 3.157072e-02
#>  [52,] 9.537901e-03 1.360653e-02 1.956454e-02 2.798448e-02 3.950470e-02
#>  [53,] 1.232157e-02 1.720619e-02 2.439982e-02 3.460123e-02 4.858731e-02
#>  [54,] 1.588714e-02 2.159859e-02 3.008107e-02 4.217025e-02 5.879215e-02
#>  [55,] 2.050915e-02 2.699606e-02 3.675036e-02 5.075144e-02 7.008029e-02
#>  [56,] 2.657872e-02 3.370694e-02 4.462327e-02 6.045263e-02 8.243060e-02
#>  [57,] 3.464018e-02 4.217214e-02 5.402631e-02 7.146899e-02 9.588269e-02
#>  [58,] 4.542793e-02 5.300370e-02 6.543855e-02 8.412936e-02 1.105896e-01
#>  [59,] 5.989710e-02 6.701974e-02 7.953212e-02 9.894387e-02 1.268749e-01
#>  [60,] 7.923989e-02 8.526764e-02 9.720328e-02 1.166444e-01 1.452840e-01
#>  [61,] 1.048775e-01 1.090255e-01 1.195840e-01 1.382070e-01 1.666192e-01
#>  [62,] 1.384179e-01 1.397713e-01 1.480225e-01 1.648442e-01 1.919443e-01
#>  [63,] 1.815704e-01 1.791109e-01 1.840228e-01 1.979551e-01 2.225448e-01
#>  [64,] 2.360148e-01 2.286579e-01 2.291346e-01 2.390236e-01 2.598345e-01
#>  [65,] 3.032238e-01 2.898663e-01 2.847924e-01 2.894634e-01 3.052034e-01
#>  [66,] 3.842522e-01 3.638230e-01 3.521106e-01 3.504118e-01 3.598120e-01
#>  [67,] 4.795094e-01 4.510182e-01 4.316495e-01 4.224930e-01 4.243495e-01
#>  [68,] 5.885432e-01 5.511204e-01 5.231815e-01 5.055754e-01 4.987845e-01
#>  [69,] 7.098693e-01 6.627909e-01 6.254943e-01 5.985651e-01 5.821513e-01
#>  [70,] 8.408815e-01 7.835793e-01 7.362738e-01 6.992816e-01 6.724206e-01
#>  [71,] 9.778797e-01 9.099382e-01 8.521117e-01 8.044610e-01 7.665018e-01
#>  [72,] 1.116242e+00 1.037390e+00 9.686724e-01 9.099263e-01 8.604167e-01
#>  [73,] 1.250757e+00 1.160865e+00 1.081037e+00 1.010940e+00 9.496579e-01
#>  [74,] 1.376108e+00 1.275197e+00 1.184216e+00 1.102726e+00 1.029718e+00
#>  [75,] 1.487489e+00 1.375756e+00 1.273790e+00 1.181122e+00 1.096735e+00
#>  [76,] 1.581272e+00 1.459133e+00 1.346608e+00 1.243265e+00 1.148168e+00
#>  [77,] 1.655680e+00 1.523804e+00 1.401433e+00 1.288228e+00 1.183402e+00
#>  [78,] 1.711320e+00 1.570656e+00 1.439444e+00 1.317476e+00 1.204159e+00
#>  [79,] 1.751506e+00 1.603263e+00 1.464469e+00 1.335054e+00 1.214639e+00
#>  [80,] 1.782269e+00 1.627855e+00 1.482901e+00 1.347453e+00 1.221342e+00
#>  [81,] 1.812003e+00 1.652922e+00 1.503259e+00 1.363136e+00 1.232562e+00
#>  [82,] 1.850762e+00 1.688480e+00 1.535437e+00 1.391778e+00 1.257638e+00
#>  [83,] 1.909262e+00 1.745084e+00 1.589732e+00 1.443311e+00 1.306036e+00
#>  [84,] 1.997709e+00 1.832688e+00 1.675744e+00 1.526889e+00 1.386375e+00
#>  [85,] 2.124592e+00 1.959501e+00 1.801305e+00 1.649887e+00 1.505507e+00
#>  [86,] 2.295568e+00 2.130939e+00 1.971502e+00 1.817004e+00 1.667712e+00
#>  [87,] 2.512571e+00 2.348781e+00 2.187899e+00 2.029557e+00 1.874050e+00
#>  [88,] 2.773203e+00 2.610594e+00 2.447995e+00 2.284976e+00 2.121913e+00
#>  [89,] 3.070479e+00 2.909469e+00 2.744971e+00 2.576575e+00 2.404811e+00
#>  [90,] 3.392968e+00 3.234126e+00 3.067775e+00 2.893624e+00 2.712440e+00
#>  [91,] 3.725341e+00 3.569422e+00 3.401594e+00 3.221787e+00 3.031094e+00
#>  [92,] 4.049343e+00 3.897279e+00 3.728736e+00 3.543957e+00 3.344428e+00
#>  [93,] 4.345120e+00 4.197966e+00 4.029855e+00 3.841403e+00 3.634525e+00
#>  [94,] 4.592750e+00 4.451608e+00 4.285397e+00 4.095130e+00 3.883137e+00
#>  [95,] 4.773800e+00 4.639708e+00 4.477062e+00 4.287241e+00 4.072925e+00
#>  [96,] 4.872689e+00 4.746498e+00 4.589098e+00 4.402155e+00 4.188590e+00
#>  [97,] 4.877783e+00 4.760028e+00 4.609363e+00 4.427628e+00 4.217850e+00
#>  [98,] 4.782249e+00 4.673038e+00 4.530215e+00 4.355672e+00 4.152399e+00
#>  [99,] 4.584814e+00 4.483765e+00           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,64]        [,65]        [,66]        [,67]        [,68]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,] 7.651364e-08           NA           NA           NA           NA
#>   [4,] 6.994490e-08 3.929012e-08 2.200102e-08 1.228845e-08           NA
#>   [5,] 6.207333e-08 3.470943e-08 1.934914e-08 1.075933e-08 5.971326e-09
#>   [6,] 5.351356e-08 2.979719e-08 1.654335e-08 9.162865e-09 5.065611e-09
#>   [7,] 4.485968e-08 2.487980e-08 1.376105e-08 7.594253e-09 4.183781e-09
#>   [8,] 3.660697e-08 2.022652e-08 1.114745e-08 6.131099e-09 3.366863e-09
#>   [9,] 2.911279e-08 1.602816e-08 8.803773e-09 4.826698e-09 2.642697e-09
#>  [10,] 2.258963e-08 1.239442e-08 6.786184e-09 3.709621e-09 2.025735e-09
#>  [11,] 1.712088e-08 9.363764e-09 5.111929e-09 2.787404e-09 1.519282e-09
#>  [12,] 1.268928e-08 6.920244e-09 3.769261e-09 2.052526e-09 1.119225e-09
#>  [13,] 9.209665e-09 5.012694e-09 2.728901e-09 1.489599e-09 8.189488e-10
#>  [14,] 6.560786e-09 3.573650e-09 1.956088e-09 1.083896e-09 6.162371e-10
#>  [15,] 4.613540e-09 2.537788e-09 1.424276e-09 8.332207e-10 5.249512e-10
#>  [16,] 3.257286e-09 1.862762e-09 1.134689e-09 7.685967e-10 5.982459e-10
#>  [17,] 2.430088e-09 1.560195e-09 1.151552e-09 9.959922e-10 9.782012e-10
#>  [18,] 2.166075e-09 1.753344e-09 1.673823e-09 1.784991e-09 2.003531e-09
#>  [19,] 2.686034e-09 2.794927e-09 3.186098e-09 3.757988e-09 4.441207e-09
#>  [20,] 4.582204e-09 5.511706e-09 6.774595e-09 8.288441e-09 9.976027e-09
#>  [21,] 9.195864e-09 1.170638e-08 1.477774e-08 1.832349e-08 2.222511e-08
#>  [22,] 1.937588e-08 2.516783e-08 3.209903e-08 4.004868e-08 4.879698e-08
#>  [23,] 4.097064e-08 5.366208e-08 6.880111e-08 8.618647e-08 1.053833e-07
#>  [24,] 8.569893e-08 1.127727e-07 1.451226e-07 1.823927e-07 2.237153e-07
#>  [25,] 1.765540e-07 2.331482e-07 3.009699e-07 3.793905e-07 4.666966e-07
#>  [26,] 3.577515e-07 4.738768e-07 6.134791e-07 7.754764e-07 9.565412e-07
#>  [27,] 7.126322e-07 9.466142e-07 1.228770e-06 1.557311e-06 1.925891e-06
#>  [28,] 1.395136e-06 1.858100e-06 2.418032e-06 3.072120e-06 3.808489e-06
#>  [29,] 2.683826e-06 3.583294e-06 4.674190e-06 5.952398e-06 7.396113e-06
#>  [30,] 5.072355e-06 6.788082e-06 8.874419e-06 1.132594e-05 1.410337e-05
#>  [31,] 9.417095e-06 1.262989e-05 1.654630e-05 2.116045e-05 2.640290e-05
#>  [32,] 1.717172e-05 2.307699e-05 3.029209e-05 3.881366e-05 4.852121e-05
#>  [33,] 3.074958e-05 4.140247e-05 5.444610e-05 6.988697e-05 8.751990e-05
#>  [34,] 5.406728e-05 7.292611e-05 9.606317e-05 1.235106e-04 1.549255e-04
#>  [35,] 9.333458e-05 1.260938e-04 1.663584e-04 2.142176e-04 2.691081e-04
#>  [36,] 1.581642e-04 2.139954e-04 2.827336e-04 3.645830e-04 4.586357e-04
#>  [37,] 2.630740e-04 3.564206e-04 4.715237e-04 6.088051e-04 7.668260e-04
#>  [38,] 4.294388e-04 5.825305e-04 7.715676e-04 9.973609e-04 1.257670e-03
#>  [39,] 6.879061e-04 9.341665e-04 1.238630e-03 1.602775e-03 2.023170e-03
#>  [40,] 1.081225e-03 1.469719e-03 1.950573e-03 2.526360e-03 3.191914e-03
#>  [41,] 1.667319e-03 2.268328e-03 3.012958e-03 3.905523e-03 4.938363e-03
#>  [42,] 2.522310e-03 3.433998e-03 4.564527e-03 5.920879e-03 7.491878e-03
#>  [43,] 3.743006e-03 5.098954e-03 6.781636e-03 8.801995e-03 1.114397e-02
#>  [44,] 5.448234e-03 7.425368e-03 9.880474e-03 1.283018e-02 1.625176e-02
#>  [45,] 7.778244e-03 1.060438e-02 1.411559e-02 1.833641e-02 2.323517e-02
#>  [46,] 1.089142e-02 1.485131e-02 1.977322e-02 2.569238e-02 3.256526e-02
#>  [47,] 1.495760e-02 2.039607e-02 2.715809e-02 3.529287e-02 4.474150e-02
#>  [48,] 2.014773e-02 2.746831e-02 3.657295e-02 4.752858e-02 6.025663e-02
#>  [49,] 2.662006e-02 3.627748e-02 4.829102e-02 6.274937e-02 7.954930e-02
#>  [50,] 3.450390e-02 4.698908e-02 6.252305e-02 8.122024e-02 1.029471e-01
#>  [51,] 4.388298e-02 5.969970e-02 7.938200e-02 1.030738e-01 1.306048e-01
#>  [52,] 5.478125e-02 7.441439e-02 9.885039e-02 1.282655e-01 1.624461e-01
#>  [53,] 6.715485e-02 9.103138e-02 1.207561e-01 1.565394e-01 1.981170e-01
#>  [54,] 8.089412e-02 1.093390e-01 1.447636e-01 1.874122e-01 2.369630e-01
#>  [55,] 9.583935e-02 1.290296e-01 1.703861e-01 2.201840e-01 2.780380e-01
#>  [56,] 1.118125e-01 1.497338e-01 1.970230e-01 2.539807e-01 3.201523e-01
#>  [57,] 1.286654e-01 1.710756e-01 2.240243e-01 2.878291e-01 3.619610e-01
#>  [58,] 1.463410e-01 1.927449e-01 2.507771e-01 3.207604e-01 4.020883e-01
#>  [59,] 1.649418e-01 2.145805e-01 2.768072e-01 3.519342e-01 4.392763e-01
#>  [60,] 1.847958e-01 2.366530e-01 3.018813e-01 3.807648e-01 4.725402e-01
#>  [61,] 2.065053e-01 2.593305e-01 3.260942e-01 4.070324e-01 5.013073e-01
#>  [62,] 2.309649e-01 2.833126e-01 3.499207e-01 4.309567e-01 5.255161e-01
#>  [63,] 2.593332e-01 3.096142e-01 3.742138e-01 4.532130e-01 5.456526e-01
#>  [64,] 2.929470e-01 3.394881e-01 4.001376e-01 4.748759e-01 5.627075e-01
#>  [65,] 3.331726e-01 3.742801e-01 4.290265e-01 4.972848e-01 5.780490e-01
#>  [66,] 3.811991e-01 4.152220e-01 4.621790e-01 5.218382e-01 5.932187e-01
#>  [67,] 4.377929e-01 4.631828e-01 5.006051e-01 5.497388e-01 6.096725e-01
#>  [68,] 5.030429e-01 5.184088e-01 5.447629e-01 5.817243e-01 6.285042e-01
#>  [69,] 5.761414e-01 5.803006e-01 5.943297e-01 6.178313e-01 6.501983e-01
#>  [70,] 6.552510e-01 6.472761e-01 6.480604e-01 6.572444e-01 6.744640e-01
#>  [71,] 7.375074e-01 7.167713e-01 7.037810e-01 6.982764e-01 7.001938e-01
#>  [72,] 8.191936e-01 7.854111e-01 7.585499e-01 7.385107e-01 7.255763e-01
#>  [73,] 8.961000e-01 8.493632e-01 8.089945e-01 7.751098e-01 7.483656e-01
#>  [74,] 9.640497e-01 9.048480e-01 8.517947e-01 8.052605e-01 7.662785e-01
#>  [75,] 1.019530e+00 9.487460e-01 8.842537e-01 8.266980e-01 7.774625e-01
#>  [76,] 1.060345e+00 9.792119e-01 9.048659e-01 8.382202e-01 7.809559e-01
#>  [77,] 1.086177e+00 9.961911e-01 9.137833e-01 8.401049e-01 7.770579e-01
#>  [78,] 1.098951e+00 1.001739e+00 9.130896e-01 8.343452e-01 7.675378e-01
#>  [79,] 1.102936e+00 1.000074e+00 9.068237e-01 8.246572e-01 7.556428e-01
#>  [80,] 1.104518e+00 9.973382e-01 9.007361e-01 8.162501e-01 7.459006e-01
#>  [81,] 1.111699e+00 1.001098e+00 9.018119e-01 8.153937e-01 7.437516e-01
#>  [82,] 1.133358e+00 1.019641e+00 9.176280e-01 8.288487e-01 7.550653e-01
#>  [83,] 1.178382e+00 1.061180e+00 9.556323e-01 8.632355e-01 7.856063e-01
#>  [84,] 1.254778e+00 1.133040e+00 1.022424e+00 9.244098e-01 8.405042e-01
#>  [85,] 1.368832e+00 1.240913e+00 1.123097e+00 1.016891e+00 9.237603e-01
#>  [86,] 1.524388e+00 1.388216e+00 1.260674e+00 1.143365e+00 1.037809e+00
#>  [87,] 1.722269e+00 1.575579e+00 1.435654e+00 1.304281e+00 1.183143e+00
#>  [88,] 1.959879e+00 1.800485e+00 1.645683e+00 1.497543e+00 1.358024e+00
#>  [89,] 2.231006e+00 2.057095e+00 1.885393e+00 1.718347e+00 1.558298e+00
#>  [90,] 2.525887e+00 2.336300e+00 2.146433e+00 1.959188e+00 1.777363e+00
#>  [91,] 2.831583e+00 2.626053e+00 2.417746e+00 2.210068e+00 2.006312e+00
#>  [92,] 3.132672e+00 2.911975e+00 2.686088e+00 2.458918e+00 2.234249e+00
#>  [93,] 3.412204e+00 3.178201e+00 2.936737e+00 2.692176e+00 2.448742e+00
#>  [94,] 3.652817e+00 3.408339e+00 3.154311e+00 2.895468e+00 2.636380e+00
#>  [95,] 3.837840e+00 3.586445e+00 3.323619e+00 3.054342e+00 2.783428e+00
#>  [96,] 3.952322e+00 3.697964e+00 3.430519e+00 3.155089e+00 2.876619e+00
#>  [97,] 3.983992e+00 3.730671e+00 3.462881e+00 3.185728e+00           NA
#>  [98,] 3.924263e+00           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,69]        [,70]        [,71]        [,72]        [,73]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,] 3.309719e-09           NA           NA           NA           NA
#>   [6,] 2.796861e-09 1.543168e-09 8.514343e-10 4.701308e-10           NA
#>   [7,] 2.302152e-09 1.265974e-09 6.961543e-10 3.830631e-10 2.110889e-10
#>   [8,] 1.846981e-09 1.012716e-09 5.553421e-10 3.047694e-10 1.675192e-10
#>   [9,] 1.445756e-09 7.907711e-10 4.327250e-10 2.371035e-10 1.302237e-10
#>  [10,] 1.105782e-09 6.038696e-10 3.302733e-10 1.811834e-10 9.991432e-11
#>  [11,] 8.286595e-10 4.530266e-10 2.488789e-10 1.379416e-10 7.759712e-11
#>  [12,] 6.127790e-10 3.383846e-10 1.898708e-10 1.094830e-10 6.585210e-11
#>  [13,] 4.570905e-10 2.624583e-10 1.580647e-10 1.020908e-10 7.184392e-11
#>  [14,] 3.674279e-10 2.364388e-10 1.682976e-10 1.330600e-10 1.144007e-10
#>  [15,] 3.688774e-10 2.936654e-10 2.601143e-10 2.464877e-10 2.406415e-10
#>  [16,] 5.322554e-10 5.196298e-10 5.311792e-10 5.496501e-10 5.645970e-10
#>  [17,] 1.032407e-09 1.119081e-09 1.212708e-09 1.295662e-09 1.355423e-09
#>  [18,] 2.276150e-09 2.564340e-09 2.837058e-09 3.067942e-09 3.235069e-09
#>  [19,] 5.178890e-09 5.917337e-09 6.603045e-09 7.183821e-09 7.612359e-09
#>  [20,] 1.175144e-08 1.351521e-08 1.515638e-08 1.655974e-08 1.761672e-08
#>  [21,] 2.631992e-08 3.040016e-08 3.422257e-08 3.752742e-08 4.006458e-08
#>  [22,] 5.800939e-08 6.723943e-08 7.595186e-08 8.356561e-08 8.951237e-08
#>  [23,] 1.256934e-07 1.461614e-07 1.656242e-07 1.828024e-07 1.964284e-07
#>  [24,] 2.676450e-07 3.121671e-07 3.547958e-07 3.927659e-07 4.233045e-07
#>  [25,] 5.599415e-07 6.549481e-07 7.465001e-07 8.287332e-07 8.957015e-07
#>  [26,] 1.150769e-06 1.349654e-06 1.542452e-06 1.716962e-06 1.860686e-06
#>  [27,] 2.322889e-06 2.731297e-06 3.129396e-06 3.492285e-06 3.794213e-06
#>  [28,] 4.604678e-06 5.427299e-06 6.233259e-06 6.972715e-06 7.593653e-06
#>  [29,] 8.962700e-06 1.058781e-05 1.218755e-05 1.366404e-05 1.491431e-05
#>  [30,] 1.712723e-05 2.027578e-05 2.338872e-05 2.627757e-05 2.874246e-05
#>  [31,] 3.212817e-05 3.811013e-05 4.404830e-05 4.958668e-05 5.434499e-05
#>  [32,] 5.915322e-05 7.029743e-05 8.140110e-05 9.180481e-05 1.007994e-04
#>  [33,] 1.068832e-04 1.272391e-04 1.475900e-04 1.667382e-04 1.833871e-04
#>  [34,] 1.895073e-04 2.259600e-04 2.625176e-04 2.970462e-04 3.272230e-04
#>  [35,] 3.296673e-04 3.936607e-04 4.580208e-04 5.190202e-04 5.725804e-04
#>  [36,] 5.626129e-04 6.727338e-04 7.837721e-04 8.893439e-04 9.824306e-04
#>  [37,] 9.418447e-04 1.127583e-03 1.315306e-03 1.494295e-03 1.652712e-03
#>  [38,] 1.546460e-03 1.853501e-03 2.164477e-03 2.461739e-03 2.725725e-03
#>  [39,] 2.490258e-03 2.987679e-03 3.492422e-03 3.976006e-03 4.406748e-03
#>  [40,] 3.932371e-03 4.722062e-03 5.524711e-03 6.295265e-03 6.983447e-03
#>  [41,] 6.088779e-03 7.317258e-03 8.567722e-03 9.770313e-03 1.084686e-02
#>  [42,] 9.243481e-03 1.111602e-02 1.302449e-02 1.486274e-02 1.651167e-02
#>  [43,] 1.375744e-02 1.655400e-02 1.940733e-02 2.215932e-02 2.463223e-02
#>  [44,] 2.007274e-02 2.416468e-02 2.834353e-02 3.237849e-02 3.600970e-02
#>  [45,] 2.870899e-02 3.457480e-02 4.056976e-02 4.636371e-02 5.158444e-02
#>  [46,] 4.024853e-02 4.848630e-02 5.691058e-02 6.505856e-02 7.240801e-02
#>  [47,] 5.530795e-02 6.664146e-02 7.823699e-02 8.945890e-02 9.958932e-02
#>  [48,] 7.449398e-02 8.976912e-02 1.054027e-01 1.205393e-01 1.342122e-01
#>  [49,] 9.834417e-02 1.185125e-01 1.391587e-01 1.591545e-01 1.772249e-01
#>  [50,] 1.272554e-01 1.533421e-01 1.800498e-01 2.059207e-01 2.293071e-01
#>  [51,] 1.614066e-01 1.944614e-01 2.283034e-01 2.610868e-01 2.907258e-01
#>  [52,] 2.006845e-01 2.417163e-01 2.837217e-01 3.244108e-01 3.611970e-01
#>  [53,] 2.446247e-01 2.945221e-01 3.455951e-01 3.950599e-01 4.397736e-01
#>  [54,] 2.923804e-01 3.518241e-01 4.126541e-01 4.715538e-01 5.247819e-01
#>  [55,] 3.427297e-01 4.121040e-01 4.830746e-01 5.517700e-01 6.138267e-01
#>  [56,] 3.941311e-01 4.734419e-01 5.545490e-01 6.330231e-01 7.038785e-01
#>  [57,] 4.448263e-01 5.336376e-01 6.244240e-01 7.122206e-01 7.914464e-01
#>  [58,] 4.929883e-01 5.903822e-01 6.899000e-01 7.860888e-01 8.728292e-01
#>  [59,] 5.368986e-01 6.414685e-01 7.482737e-01 8.514478e-01 9.444207e-01
#>  [60,] 5.751346e-01 6.850125e-01 7.971965e-01 9.055076e-01 1.003041e+00
#>  [61,] 6.067409e-01 7.196596e-01 8.349175e-01 9.461468e-01 1.046250e+00
#>  [62,] 6.313566e-01 7.447437e-01 8.604760e-01 9.721391e-01 1.072604e+00
#>  [63,] 6.492747e-01 7.603719e-01 8.738123e-01 9.832909e-01 1.081822e+00
#>  [64,] 6.614153e-01 7.674149e-01 8.757775e-01 9.804695e-01 1.074827e+00
#>  [65,] 6.692065e-01 7.673977e-01 8.680320e-01 9.655090e-01 1.053659e+00
#>  [66,] 6.743819e-01 7.622962e-01 8.528421e-01 9.410038e-01 1.021265e+00
#>  [67,] 6.787155e-01 7.542657e-01 8.327969e-01 9.100121e-01 9.811810e-01
#>  [68,] 6.837352e-01 7.453387e-01 8.104866e-01 8.757076e-01 9.371536e-01
#>  [69,] 6.904594e-01 7.371385e-01 7.881859e-01 8.410272e-01 8.927489e-01
#>  [70,] 6.992070e-01 7.306588e-01 7.675948e-01 8.083653e-01 8.509931e-01
#>  [71,] 7.095267e-01 7.261521e-01 7.496778e-01 7.793577e-01 8.140979e-01
#>  [72,] 7.202693e-01 7.231533e-01 7.346308e-01 7.547871e-01 7.833054e-01
#>  [73,] 7.298076e-01 7.206415e-01 7.219811e-01 7.346213e-01 7.588680e-01
#>  [74,] 7.363773e-01 7.173205e-01 7.108062e-01 7.181754e-01 7.401648e-01
#>  [75,] 7.384855e-01 7.119684e-01 7.000313e-01 7.043669e-01 7.259298e-01
#>  [76,] 7.353183e-01 7.037988e-01 6.887552e-01 6.920229e-01 7.145602e-01
#>  [77,] 7.270726e-01 6.927680e-01 6.765487e-01 6.801901e-01 7.044578e-01
#>  [78,] 7.151528e-01 6.797761e-01 6.636811e-01 6.684043e-01 6.943610e-01
#>  [79,] 7.021976e-01 6.667326e-01 6.512415e-01 6.568862e-01 6.836264e-01
#>  [80,] 6.919354e-01 6.564811e-01 6.411490e-01 6.466445e-01 6.724299e-01
#>  [81,] 6.888956e-01 6.526037e-01 6.360555e-01 6.394798e-01 6.618637e-01
#>  [82,] 6.980224e-01 6.591356e-01 6.391610e-01 6.378909e-01 6.539173e-01
#>  [83,] 7.242403e-01 6.802269e-01 6.539607e-01 6.448893e-01 6.513351e-01
#>  [84,] 7.720118e-01 7.197770e-01 6.839388e-01 6.637302e-01 6.573575e-01
#>  [85,] 8.449115e-01 7.810593e-01 7.322224e-01 6.975714e-01 6.753572e-01
#>  [86,] 9.452291e-01 8.663469e-01 8.012098e-01 7.490803e-01 7.084041e-01
#>  [87,] 1.073612e+00 9.765547e-01 8.921919e-01 8.200179e-01 7.587961e-01
#>  [88,] 1.228770e+00 1.110921e+00 1.005000e+00 9.108402e-01 8.276100e-01
#>  [89,] 1.407263e+00 1.266765e+00 1.137713e+00 1.020360e+00 9.143181e-01
#>  [90,] 1.603426e+00 1.439345e+00 1.286472e+00 1.145504e+00 1.016512e+00
#>  [91,] 1.809431e+00 1.621858e+00 1.445401e+00 1.281198e+00 1.129755e+00
#>  [92,] 2.015504e+00 1.805567e+00 1.606673e+00 1.420379e+00 1.247588e+00
#>  [93,] 2.210273e+00 1.980054e+00 1.760706e+00 1.554163e+00 1.361696e+00
#>  [94,] 2.381224e+00 2.133618e+00 1.896519e+00 1.672204e+00 1.462294e+00
#>  [95,] 2.515301e+00 2.253844e+00 2.002311e+00 1.763301e+00           NA
#>  [96,] 2.599702e+00           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,74]        [,75]        [,76]        [,77]        [,78]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,] 1.166113e-10           NA           NA           NA           NA
#>   [8,] 9.231952e-11 5.109580e-11           NA           NA           NA
#>   [9,] 7.179707e-11 3.982891e-11 2.233461e-11 1.281566e-11           NA
#>  [10,] 5.556352e-11 3.130910e-11 1.801341e-11 1.074163e-11 6.886762e-12
#>  [11,] 4.467724e-11 2.660794e-11 1.658519e-11 1.095796e-11 7.824832e-12
#>  [12,] 4.196751e-11 2.862880e-11 2.088974e-11 1.613419e-11 1.304728e-11
#>  [13,] 5.503496e-11 4.504923e-11 3.838517e-11 3.326884e-11 2.891003e-11
#>  [14,] 1.034495e-10 9.546943e-11 8.806325e-11 8.019538e-11 7.165066e-11
#>  [15,] 2.358344e-10 2.285063e-10 2.170857e-10 2.013172e-10 1.818417e-10
#>  [16,] 5.697943e-10 5.619530e-10 5.400547e-10 5.049184e-10 4.588141e-10
#>  [17,] 1.383532e-09 1.375324e-09 1.329886e-09 1.249859e-09 1.140976e-09
#>  [18,] 3.321949e-09 3.318858e-09 3.223830e-09 3.042894e-09 2.789331e-09
#>  [19,] 7.850916e-09 7.875849e-09 7.680892e-09 7.278373e-09 6.697951e-09
#>  [20,] 1.823776e-08 1.836403e-08 1.797600e-08 1.709727e-08 1.579242e-08
#>  [21,] 4.162295e-08 4.205829e-08 4.131445e-08 3.943367e-08 3.655349e-08
#>  [22,] 9.330328e-08 9.459316e-08 9.323086e-08 8.928580e-08 8.304453e-08
#>  [23,] 2.053933e-07 2.088916e-07 2.065375e-07 1.984300e-07 1.851533e-07
#>  [24,] 4.439494e-07 4.528670e-07 4.491141e-07 4.327937e-07 4.050703e-07
#>  [25,] 9.420525e-07 9.637113e-07 9.584578e-07 9.262849e-07 8.694617e-07
#>  [26,] 1.962231e-06 2.012753e-06 2.007196e-06 1.945099e-06 1.830782e-06
#>  [27,] 4.011433e-06 4.125185e-06 4.124308e-06 4.006985e-06 3.781253e-06
#>  [28,] 8.047595e-06 8.295644e-06 8.313851e-06 8.096912e-06 7.659426e-06
#>  [29,] 1.584143e-05 1.636652e-05 1.643957e-05 1.604707e-05 1.521488e-05
#>  [30,] 3.059358e-05 3.167449e-05 3.188342e-05 3.118868e-05 2.963495e-05
#>  [31,] 5.795912e-05 6.012554e-05 6.064234e-05 5.943951e-05 5.659229e-05
#>  [32,] 1.077006e-04 1.119323e-04 1.131035e-04 1.110668e-04 1.059456e-04
#>  [33,] 1.962776e-04 2.043391e-04 2.068326e-04 2.034605e-04 1.944190e-04
#>  [34,] 3.507780e-04 3.657643e-04 3.708181e-04 3.653588e-04 3.496902e-04
#>  [35,] 6.146921e-04 6.418910e-04 6.517178e-04 6.430763e-04 6.164224e-04
#>  [36,] 1.056096e-03 1.104307e-03 1.122728e-03 1.109354e-03 1.064846e-03
#>  [37,] 1.778805e-03 1.862288e-03 1.895694e-03 1.875455e-03 1.802495e-03
#>  [38,] 2.936930e-03 3.078189e-03 3.136929e-03 3.106973e-03 2.989568e-03
#>  [39,] 4.752940e-03 4.986549e-03 5.086871e-03 5.043499e-03 4.858031e-03
#>  [40,] 7.538774e-03 7.916425e-03 8.083062e-03 8.021601e-03 7.733981e-03
#>  [41,] 1.171865e-02 1.231552e-02 1.258499e-02 1.249969e-02 1.206183e-02
#>  [42,] 1.785107e-02 1.877348e-02 1.919804e-02 1.908203e-02 1.842768e-02
#>  [43,] 2.664628e-02 2.804027e-02 2.869243e-02 2.853762e-02 2.757771e-02
#>  [44,] 3.897380e-02 4.103418e-02 4.201136e-02 4.180840e-02 4.042620e-02
#>  [45,] 5.585418e-02 5.883287e-02 6.026177e-02 5.999994e-02 5.804648e-02
#>  [46,] 7.842820e-02 8.264068e-02 8.468052e-02 8.434755e-02 8.163793e-02
#>  [47,] 1.078981e-01 1.137262e-01 1.165701e-01 1.161518e-01 1.124633e-01
#>  [48,] 1.454377e-01 1.533270e-01 1.572000e-01 1.566799e-01 1.517528e-01
#>  [49,] 1.920717e-01 2.025217e-01 2.076756e-01 2.070341e-01 2.005760e-01
#>  [50,] 2.485313e-01 2.620765e-01 2.687796e-01 2.679934e-01 2.596880e-01
#>  [51,] 3.150968e-01 3.322797e-01 3.408017e-01 3.398429e-01 3.293639e-01
#>  [52,] 3.914473e-01 4.127815e-01 4.233743e-01 4.222100e-01 4.092401e-01
#>  [53,] 4.765387e-01 5.024660e-01 5.153411e-01 5.139333e-01 4.981872e-01
#>  [54,] 5.685349e-01 5.993780e-01 6.146821e-01 6.129891e-01 5.942405e-01
#>  [55,] 6.648125e-01 7.007295e-01 7.185214e-01 7.165005e-01 6.946114e-01
#>  [56,] 7.620564e-01 8.029997e-01 8.232324e-01 8.208449e-01 7.957947e-01
#>  [57,] 8.564466e-01 9.021355e-01 9.246447e-01 9.218646e-01 8.937783e-01
#>  [58,] 9.439312e-01 9.938400e-01 1.018345e+00 1.015172e+00 9.843445e-01
#>  [59,] 1.020560e+00 1.073927e+00 1.100044e+00 1.096521e+00 1.063440e+00
#>  [60,] 1.082842e+00 1.138707e+00 1.165980e+00 1.162215e+00 1.127574e+00
#>  [61,] 1.128097e+00 1.185354e+00 1.213298e+00 1.209496e+00 1.174205e+00
#>  [62,] 1.154733e+00 1.212211e+00 1.240371e+00 1.236865e+00 1.202051e+00
#>  [63,] 1.162435e+00 1.218997e+00 1.247016e+00 1.244295e+00 1.211299e+00
#>  [64,] 1.152225e+00 1.206868e+00 1.234555e+00 1.233298e+00 1.203648e+00
#>  [65,] 1.126373e+00 1.178333e+00 1.205729e+00 1.206817e+00 1.182197e+00
#>  [66,] 1.088178e+00 1.137022e+00 1.164447e+00 1.168960e+00 1.151148e+00
#>  [67,] 1.041631e+00 1.087322e+00 1.115397e+00 1.124585e+00 1.115369e+00
#>  [68,] 9.910020e-01 1.033929e+00 1.063560e+00 1.078782e+00 1.079852e+00
#>  [69,] 9.404020e-01 9.813654e-01 1.013687e+00 1.036310e+00 1.049122e+00
#>  [70,] 8.933716e-01 9.335146e-01 9.697893e-01 1.001058e+00 1.026677e+00
#>  [71,] 8.525481e-01 8.932389e-01 9.347127e-01 9.755901e-01 1.014538e+00
#>  [72,] 8.194541e-01 8.621201e-01 9.098486e-01 9.608509e-01 1.012961e+00
#>  [73,] 7.944298e-01 8.403599e-01 8.950229e-01 9.560638e-01 1.020377e+00
#>  [74,] 7.767179e-01 8.268538e-01 8.885811e-01 9.588529e-01 1.033571e+00
#>  [75,] 7.646859e-01 8.194285e-01 8.876648e-01 9.655805e-01 1.048101e+00
#>  [76,] 7.561555e-01 8.152155e-01 8.886491e-01 9.718646e-01 1.058904e+00
#>  [77,] 7.487968e-01 8.111154e-01 8.876905e-01 9.732160e-01 1.061021e+00
#>  [78,] 7.405374e-01 8.042945e-01 8.813135e-01 9.657087e-01 1.050331e+00
#>  [79,] 7.299374e-01 7.926520e-01 8.669601e-01 9.465920e-01 1.024201e+00
#>  [80,] 7.164837e-01 7.751947e-01 8.434233e-01 9.147525e-01 9.819336e-01
#>  [81,] 7.007654e-01 7.522676e-01 8.111012e-01 8.709532e-01 9.249551e-01
#>  [82,] 6.845044e-01 7.256028e-01 7.720277e-01 8.178084e-01 8.566933e-01
#>  [83,] 6.704275e-01 6.981716e-01 7.296696e-01 7.594917e-01 7.821720e-01
#>  [84,] 6.619852e-01 6.738506e-01 6.885111e-01 7.012172e-01 7.073763e-01
#>  [85,] 6.629408e-01 6.569386e-01 6.534813e-01 6.485694e-01 6.384883e-01
#>  [86,] 6.768721e-01 6.515839e-01 6.293023e-01 6.067782e-01 5.811078e-01
#>  [87,] 7.066422e-01 6.611924e-01 6.198432e-01 5.800382e-01 5.395649e-01
#>  [88,] 7.538999e-01 6.878884e-01 6.275605e-01 5.709549e-01 5.164052e-01
#>  [89,] 8.186636e-01 7.320851e-01 6.530813e-01 5.801714e-01 5.120908e-01
#>  [90,] 8.990298e-01 7.922038e-01 6.949622e-01 6.061971e-01 5.249243e-01
#>  [91,] 9.910276e-01 8.645593e-01 7.496347e-01 6.454364e-01 5.511780e-01
#>  [92,] 1.088638e+00 9.434242e-01 8.115398e-01 6.924096e-01           NA
#>  [93,] 1.183997e+00 1.021291e+00           NA           NA           NA
#>  [94,] 1.267829e+00           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,79]        [,80]        [,81]        [,82]        [,83]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,]           NA           NA           NA           NA           NA
#>   [8,]           NA           NA           NA           NA           NA
#>   [9,]           NA           NA           NA           NA           NA
#>  [10,]           NA           NA           NA           NA           NA
#>  [11,] 6.315449e-12 6.298621e-12           NA           NA           NA
#>  [12,] 1.109419e-11 1.032507e-11 1.146866e-11           NA           NA
#>  [13,] 2.512436e-11 2.220114e-11 2.101218e-11 2.348534e-11           NA
#>  [14,] 6.274151e-11 5.419390e-11 4.723715e-11 4.403756e-11 4.881408e-11
#>  [15,] 1.599123e-10 1.372225e-10 1.159042e-10 9.886508e-11 9.081662e-11
#>  [16,] 4.050596e-10 3.476331e-10 2.909169e-10 2.397909e-10 2.004709e-10
#>  [17,] 1.011283e-09 8.701948e-10 7.275984e-10 5.933395e-10 4.775948e-10
#>  [18,] 2.482025e-09 2.143181e-09 1.795885e-09 1.462112e-09 1.161941e-09
#>  [19,] 5.983013e-09 5.185334e-09 4.359027e-09 3.555027e-09 2.817440e-09
#>  [20,] 1.415926e-08 1.231666e-08 1.039025e-08 8.498633e-09 6.742912e-09
#>  [21,] 3.289031e-08 2.871232e-08 2.430673e-08 1.994711e-08 1.586685e-08
#>  [22,] 7.497687e-08 6.567695e-08 5.578989e-08 4.593689e-08 3.665198e-08
#>  [23,] 1.677082e-07 1.473864e-07 1.256104e-07 1.037653e-07 8.305408e-08
#>  [24,] 3.680353e-07 3.244452e-07 2.773765e-07 2.298597e-07 1.845551e-07
#>  [25,] 7.922769e-07 7.005010e-07 6.006619e-07 4.992614e-07 4.020678e-07
#>  [26,] 1.672873e-06 1.483224e-06 1.275423e-06 1.063144e-06 8.586457e-07
#>  [27,] 3.464141e-06 3.079536e-06 2.655172e-06 2.219246e-06 1.797283e-06
#>  [28,] 7.034365e-06 6.268963e-06 5.418736e-06 4.540685e-06 3.686880e-06
#>  [29,] 1.400563e-05 1.251098e-05 1.083990e-05 9.105343e-06 7.411371e-06
#>  [30,] 2.733901e-05 2.447527e-05 2.125355e-05 1.789322e-05 1.459804e-05
#>  [31,] 5.231428e-05 4.693114e-05 4.083901e-05 3.445548e-05 2.817141e-05
#>  [32,] 9.812332e-05 8.819641e-05 7.689834e-05 6.500822e-05 5.326049e-05
#>  [33,] 1.803838e-04 1.624268e-04 1.418794e-04 1.201663e-04 9.863942e-05
#>  [34,] 3.249805e-04 2.931192e-04 2.564761e-04 2.176046e-04 1.789423e-04
#>  [35,] 5.737387e-04 5.182928e-04 4.542201e-04 3.860052e-04 3.179535e-04
#>  [36,] 9.925064e-04 8.978784e-04 7.880373e-04 6.707012e-04 5.533187e-04
#>  [37,] 1.682218e-03 1.523845e-03 1.339243e-03 1.141430e-03 9.430270e-04
#>  [38,] 2.793384e-03 2.533475e-03 2.229352e-03 1.902524e-03 1.573941e-03
#>  [39,] 4.544137e-03 4.125912e-03 3.634803e-03 3.105636e-03 2.572467e-03
#>  [40,] 7.241354e-03 6.581551e-03 5.804250e-03 4.964698e-03 4.117113e-03
#>  [41,] 1.130354e-02 1.028306e-02 9.077313e-03 7.772169e-03 6.452164e-03
#>  [42,] 1.728292e-02 1.573570e-02 1.390276e-02 1.191482e-02 9.901004e-03
#>  [43,] 2.588291e-02 2.358345e-02 2.085292e-02 1.788635e-02 1.487681e-02
#>  [44,] 3.796574e-02 3.461604e-02 3.063014e-02 2.629304e-02 2.188752e-02
#>  [45,] 5.454390e-02 4.976131e-02 4.406010e-02 3.784828e-02 3.153147e-02
#>  [46,] 7.674915e-02 7.005679e-02 6.206670e-02 5.335106e-02 4.447971e-02
#>  [47,] 1.057732e-01 9.659553e-02 8.562402e-02 7.364482e-02 6.144194e-02
#>  [48,] 1.427774e-01 1.304432e-01 1.156828e-01 9.955428e-02 8.311418e-02
#>  [49,] 1.887713e-01 1.725272e-01 1.530721e-01 1.318012e-01 1.101089e-01
#>  [50,] 2.444684e-01 2.235044e-01 1.983819e-01 1.709034e-01 1.428716e-01
#>  [51,] 3.101292e-01 2.836179e-01 2.518368e-01 2.170675e-01 1.815926e-01
#>  [52,] 3.854126e-01 3.525620e-01 3.131769e-01 2.700872e-01 2.261241e-01
#>  [53,] 4.692572e-01 4.293745e-01 3.815644e-01 3.292660e-01 2.759191e-01
#>  [54,] 5.598174e-01 5.123813e-01 4.555375e-01 3.933813e-01 3.300060e-01
#>  [55,] 6.544774e-01 5.992128e-01 5.330297e-01 4.607066e-01 3.870130e-01
#>  [56,] 7.499568e-01 6.869065e-01 6.114675e-01 5.291021e-01 4.452516e-01
#>  [57,] 8.425144e-01 7.720998e-01 6.879492e-01 5.961781e-01 5.028610e-01
#>  [58,] 9.282394e-01 8.513053e-01 7.594980e-01 6.595202e-01 5.580040e-01
#>  [59,] 1.003407e+00 9.212442e-01 8.233658e-01 7.169589e-01 6.090968e-01
#>  [60,] 1.064865e+00 9.792043e-01 8.773563e-01 7.668495e-01 6.550427e-01
#>  [61,] 1.110392e+00 1.023377e+00 9.201234e-01 8.083261e-01 6.954358e-01
#>  [62,] 1.139005e+00 1.053123e+00 9.514007e-01 8.414845e-01 7.306932e-01
#>  [63,] 1.151132e+00 1.069131e+00 9.721169e-01 8.674551e-01 7.620832e-01
#>  [64,] 1.148650e+00 1.073413e+00 9.843658e-01 8.883366e-01 7.916228e-01
#>  [65,] 1.134739e+00 1.069143e+00 9.912126e-01 9.069768e-01 8.218363e-01
#>  [66,] 1.113570e+00 1.060322e+00 9.963417e-01 9.266081e-01 8.553880e-01
#>  [67,] 1.089845e+00 1.051299e+00 1.003575e+00 9.503715e-01 8.946242e-01
#>  [68,] 1.068235e+00 1.046208e+00 1.016314e+00 9.807851e-01 9.410849e-01
#>  [69,] 1.052780e+00 1.048375e+00 1.036979e+00 1.019230e+00 9.950577e-01
#>  [70,] 1.046337e+00 1.059787e+00 1.066523e+00 1.065539e+00 1.055258e+00
#>  [71,] 1.050139e+00 1.080705e+00 1.104117e+00 1.117769e+00 1.118705e+00
#>  [72,] 1.063557e+00 1.109483e+00 1.147058e+00 1.172219e+00 1.180856e+00
#>  [73,] 1.084098e+00 1.142655e+00 1.190956e+00 1.223719e+00 1.235996e+00
#>  [74,] 1.107666e+00 1.175295e+00 1.230192e+00 1.266189e+00 1.277877e+00
#>  [75,] 1.129074e+00 1.201614e+00 1.258609e+00 1.293394e+00 1.300517e+00
#>  [76,] 1.142738e+00 1.215742e+00 1.270345e+00 1.299809e+00 1.299047e+00
#>  [77,] 1.143472e+00 1.212569e+00 1.260693e+00 1.281447e+00 1.270471e+00
#>  [78,] 1.127268e+00 1.188526e+00 1.226841e+00 1.236520e+00 1.214208e+00
#>  [79,] 1.091937e+00 1.142185e+00 1.168382e+00 1.165822e+00 1.132313e+00
#>  [80,] 1.037509e+00 1.074557e+00 1.087485e+00 1.072735e+00 1.029311e+00
#>  [81,] 9.663187e-01 9.890576e-01 9.886989e-01 9.628763e-01 9.116931e-01
#>  [82,] 8.827676e-01 8.911132e-01 8.784157e-01 8.434173e-01 7.871256e-01
#>  [83,] 7.927799e-01 7.874915e-01 7.640754e-01 7.222036e-01 6.635217e-01
#>  [84,] 7.030558e-01 6.854523e-01 6.532527e-01 6.068149e-01 5.481285e-01
#>  [85,] 6.202310e-01 5.918627e-01 5.527661e-01 5.037167e-01 4.467684e-01
#>  [86,] 5.500722e-01 5.124055e-01 4.679442e-01 4.176260e-01 3.633364e-01
#>  [87,] 4.968185e-01 4.509888e-01 4.021384e-01 3.511563e-01 2.995958e-01
#>  [88,] 4.627401e-01 4.094096e-01 3.565171e-01 3.047545e-01           NA
#>  [89,] 4.479420e-01 3.872808e-01 3.301241e-01           NA           NA
#>  [90,] 4.504011e-01 3.821880e-01           NA           NA           NA
#>  [91,]           NA           NA           NA           NA           NA
#>  [92,]           NA           NA           NA           NA           NA
#>  [93,]           NA           NA           NA           NA           NA
#>  [94,]           NA           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,84]        [,85]        [,86]        [,87]        [,88]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,]           NA           NA           NA           NA           NA
#>   [8,]           NA           NA           NA           NA           NA
#>   [9,]           NA           NA           NA           NA           NA
#>  [10,]           NA           NA           NA           NA           NA
#>  [11,]           NA           NA           NA           NA           NA
#>  [12,]           NA           NA           NA           NA           NA
#>  [13,]           NA           NA           NA           NA           NA
#>  [14,]           NA           NA           NA           NA           NA
#>  [15,] 1.007364e-10           NA           NA           NA           NA
#>  [16,] 1.828671e-10 2.060350e-10           NA           NA           NA
#>  [17,] 3.929813e-10 3.600346e-10 4.193833e-10           NA           NA
#>  [18,] 9.149864e-10 7.458228e-10 6.968142e-10 8.554221e-10           NA
#>  [19,] 2.183225e-09 1.687188e-09 1.375833e-09 1.337316e-09 1.762585e-09
#>  [20,] 5.201904e-09 3.935630e-09 3.000683e-09 2.484674e-09 2.575296e-09
#>  [21,] 1.224354e-08 9.198042e-09 6.811981e-09 5.170207e-09 4.443388e-09
#>  [22,] 2.834073e-08 2.126770e-08 1.557639e-08 1.134651e-08 8.701335e-09
#>  [23,] 6.439718e-08 4.839079e-08 3.532850e-08 2.528639e-08 1.827750e-08
#>  [24,] 1.435201e-07 1.080986e-07 7.893915e-08 5.613192e-08 3.945572e-08
#>  [25,] 3.135946e-07 2.368322e-07 1.732443e-07 1.230031e-07 8.541669e-08
#>  [26,] 6.716315e-07 5.086312e-07 3.729287e-07 2.649766e-07 1.831767e-07
#>  [27,] 1.409713e-06 1.070497e-06 7.868690e-07 5.600742e-07 3.868296e-07
#>  [28,] 2.899436e-06 2.207552e-06 1.626803e-06 1.160439e-06 8.021473e-07
#>  [29,] 5.842978e-06 4.459890e-06 3.294823e-06 2.355741e-06 1.631042e-06
#>  [30,] 1.153592e-05 8.826340e-06 6.536318e-06 4.684281e-06 3.249686e-06
#>  [31,] 2.231158e-05 1.710969e-05 1.269968e-05 9.122117e-06 6.341825e-06
#>  [32,] 4.227018e-05 3.248438e-05 2.416429e-05 1.739546e-05 1.211954e-05
#>  [33,] 7.843891e-05 6.040147e-05 4.502422e-05 3.248084e-05 2.267758e-05
#>  [34,] 1.425585e-04 1.099849e-04 8.214522e-05 5.938009e-05 4.154375e-05
#>  [35,] 2.537417e-04 1.961128e-04 1.467435e-04 1.062805e-04 7.450501e-05
#>  [36,] 4.422860e-04 3.424082e-04 2.566588e-04 1.862289e-04 1.308027e-04
#>  [37,] 7.549273e-04 5.853670e-04 4.394983e-04 3.194531e-04 2.247950e-04
#>  [38,] 1.261766e-03 9.798101e-04 7.367984e-04 5.364428e-04 3.781711e-04
#>  [39,] 2.064943e-03 1.605728e-03 1.209263e-03 8.818411e-04 6.227595e-04
#>  [40,] 3.308876e-03 2.576376e-03 1.942976e-03 1.419079e-03 1.003893e-03
#>  [41,] 5.191427e-03 4.047133e-03 3.056242e-03 2.235507e-03 1.584168e-03
#>  [42,] 7.974836e-03 6.224229e-03 4.706353e-03 3.447536e-03 2.447261e-03
#>  [43,] 1.199456e-02 9.371876e-03 7.095236e-03 5.205010e-03 3.701289e-03
#>  [44,] 1.766355e-02 1.381589e-02 1.047249e-02 7.693773e-03 5.480979e-03
#>  [45,] 2.546897e-02 1.994148e-02 1.513412e-02 1.113518e-02 7.947821e-03
#>  [46,] 3.595830e-02 2.818276e-02 2.141510e-02 1.578126e-02 1.128734e-02
#>  [47,] 4.971217e-02 3.900208e-02 2.967441e-02 2.190462e-02 1.570287e-02
#>  [48,] 6.730259e-02 5.285806e-02 4.027179e-02 2.978249e-02 2.140557e-02
#>  [49,] 8.923721e-02 7.016300e-02 5.353680e-02 3.967568e-02 2.860129e-02
#>  [50,] 1.158932e-01 9.123261e-02 6.973260e-02 5.180421e-02 3.747566e-02
#>  [51,] 1.474473e-01 1.162335e-01 8.901878e-02 6.632293e-02 4.817995e-02
#>  [52,] 1.838118e-01 1.451363e-01 1.114193e-01 8.330193e-02 6.082106e-02
#>  [53,] 2.245888e-01 1.776837e-01 1.368032e-01 1.027170e-01 7.545935e-02
#>  [54,] 2.690545e-01 2.133844e-01 1.648852e-01 1.244557e-01 9.211808e-02
#>  [55,] 3.161863e-01 2.515402e-01 1.952529e-01 1.483431e-01 1.108064e-01
#>  [56,] 3.647369e-01 2.913118e-01 2.274232e-01 1.741882e-01 1.315561e-01
#>  [57,] 4.133595e-01 3.318232e-01 2.609260e-01 2.018484e-01 1.544683e-01
#>  [58,] 4.607722e-01 3.722946e-01 2.954072e-01 2.313043e-01 1.797626e-01
#>  [59,] 5.059462e-01 4.121897e-01 3.307363e-01 2.627314e-01 2.078181e-01
#>  [60,] 5.482919e-01 4.513532e-01 3.670984e-01 2.965511e-01 2.391899e-01
#>  [61,] 5.878089e-01 4.901097e-01 4.050464e-01 3.334433e-01 2.745896e-01
#>  [62,] 6.251680e-01 5.292977e-01 4.454915e-01 3.743007e-01 3.148145e-01
#>  [63,] 6.616951e-01 5.702119e-01 4.896130e-01 4.201156e-01 3.606208e-01
#>  [64,] 6.992352e-01 6.144429e-01 5.386806e-01 4.717961e-01 4.125449e-01
#>  [65,] 7.398970e-01 6.636148e-01 5.937970e-01 5.299247e-01 4.706886e-01
#>  [66,] 7.856921e-01 7.190433e-01 6.555871e-01 5.944886e-01 5.344975e-01
#>  [67,] 8.381094e-01 7.813571e-01 7.238764e-01 6.646230e-01 6.025737e-01
#>  [68,] 8.976865e-01 8.501401e-01 7.974151e-01 7.384213e-01 6.725683e-01
#>  [69,] 9.636472e-01 9.236660e-01 8.737116e-01 8.128639e-01 7.411958e-01
#>  [70,] 1.033685e+00 9.987894e-01 9.490301e-01 8.839108e-01 8.044014e-01
#>  [71,] 1.103956e+00 1.071049e+00 1.018591e+00 9.467774e-01 8.576868e-01
#>  [72,] 1.169313e+00 1.135000e+00 1.076979e+00 9.963869e-01 8.965720e-01
#>  [73,] 1.223799e+00 1.184770e+00 1.118726e+00 1.027951e+00 9.171389e-01
#>  [74,] 1.261328e+00 1.214762e+00 1.139001e+00 1.037601e+00 9.165764e-01
#>  [75,] 1.276493e+00 1.220421e+00 1.134300e+00 1.022973e+00 8.936338e-01
#>  [76,] 1.265356e+00 1.198932e+00 1.103014e+00 9.836278e-01 8.488966e-01
#>  [77,] 1.226101e+00 1.149732e+00 1.045784e+00 9.212429e-01 7.848208e-01
#>  [78,] 1.159418e+00 1.074725e+00 9.655428e-01 8.395016e-01 7.055056e-01
#>  [79,] 1.068554e+00 9.781549e-01 8.672393e-01 7.437028e-01 6.162327e-01
#>  [80,] 9.589839e-01 8.661440e-01 7.572743e-01 6.401424e-01 5.228456e-01
#>  [81,] 8.377726e-01 7.459643e-01 6.427380e-01 5.353709e-01 4.310748e-01
#>  [82,] 7.127224e-01 6.251713e-01 5.305831e-01 4.354539e-01 3.459194e-01
#>  [83,] 5.914502e-01 5.107418e-01 4.268682e-01 3.453540e-01           NA
#>  [84,] 4.805501e-01 4.083548e-01 3.361882e-01           NA           NA
#>  [85,] 3.849628e-01 3.219159e-01           NA           NA           NA
#>  [86,] 3.076278e-01           NA           NA           NA           NA
#>  [87,]           NA           NA           NA           NA           NA
#>  [88,]           NA           NA           NA           NA           NA
#>  [89,]           NA           NA           NA           NA           NA
#>  [90,]           NA           NA           NA           NA           NA
#>  [91,]           NA           NA           NA           NA           NA
#>  [92,]           NA           NA           NA           NA           NA
#>  [93,]           NA           NA           NA           NA           NA
#>  [94,]           NA           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,89]        [,90]        [,91]        [,92]        [,93]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,]           NA           NA           NA           NA           NA
#>   [8,]           NA           NA           NA           NA           NA
#>   [9,]           NA           NA           NA           NA           NA
#>  [10,]           NA           NA           NA           NA           NA
#>  [11,]           NA           NA           NA           NA           NA
#>  [12,]           NA           NA           NA           NA           NA
#>  [13,]           NA           NA           NA           NA           NA
#>  [14,]           NA           NA           NA           NA           NA
#>  [15,]           NA           NA           NA           NA           NA
#>  [16,]           NA           NA           NA           NA           NA
#>  [17,]           NA           NA           NA           NA           NA
#>  [18,]           NA           NA           NA           NA           NA
#>  [19,]           NA           NA           NA           NA           NA
#>  [20,] 3.696378e-09           NA           NA           NA           NA
#>  [21,] 5.044547e-09 7.929272e-09           NA           NA           NA
#>  [22,] 7.998358e-09 1.017797e-08           NA           NA           NA
#>  [23,] 1.450405e-08 1.478338e-08 2.131253e-08           NA           NA
#>  [24,] 2.874634e-08 2.445651e-08 2.858360e-08 4.632509e-08           NA
#>  [25,] 5.952411e-08 4.490095e-08 4.285342e-08 5.840556e-08           NA
#>  [26,] 1.249191e-07 8.785539e-08 7.155749e-08 8.000649e-08 1.258078e-07
#>  [27,] 2.612324e-07 1.769347e-07 1.296514e-07 1.204628e-07 1.609585e-07
#>  [28,] 5.396347e-07 3.585449e-07 2.465544e-07 1.980717e-07 2.207517e-07
#>  [29,] 1.096345e-06 7.217252e-07 4.788099e-07 3.479619e-07 3.269447e-07
#>  [30,] 2.185801e-06 1.433211e-06 9.325286e-07 6.360897e-07 5.201635e-07
#>  [31,] 4.271651e-06 2.797620e-06 1.802039e-06 1.183427e-06 8.747593e-07
#>  [32,] 8.177847e-06 5.357696e-06 3.434495e-06 2.206561e-06 1.523856e-06
#>  [33,] 1.533182e-05 1.005618e-05 6.434595e-06 4.083801e-06 2.700358e-06
#>  [34,] 2.814335e-05 1.848885e-05 1.182898e-05 7.459515e-06 4.802108e-06
#>  [35,] 5.057487e-05 3.328688e-05 2.131583e-05 1.340353e-05 8.492230e-06
#>  [36,] 8.896946e-05 5.867435e-05 3.763087e-05 2.364663e-05 1.484885e-05
#>  [37,] 1.532069e-04 1.012505e-04 6.506441e-05 4.091629e-05 2.558123e-05
#>  [38,] 2.582505e-04 1.710432e-04 1.101636e-04 6.939819e-05 4.333150e-05
#>  [39,] 4.261208e-04 2.828635e-04 1.826460e-04 1.153460e-04 7.208152e-05
#>  [40,] 6.882792e-04 4.579619e-04 2.965341e-04 1.878544e-04 1.176829e-04
#>  [41,] 1.088324e-03 7.259316e-04 4.714897e-04 2.997974e-04 1.885233e-04
#>  [42,] 1.684786e-03 1.126742e-03 7.342936e-04 4.689143e-04 2.963374e-04
#>  [43,] 2.553694e-03 1.712700e-03 1.120366e-03 7.190071e-04 4.571631e-04
#>  [44,] 3.790435e-03 2.550077e-03 1.675194e-03 1.081198e-03 6.924435e-04
#>  [45,] 5.510395e-03 3.720081e-03 2.455511e-03 1.595195e-03 1.030281e-03
#>  [46,] 7.847843e-03 5.318898e-03 3.530101e-03 2.310535e-03 1.506867e-03
#>  [47,] 1.095268e-02 7.456617e-03 4.980177e-03 3.287836e-03 2.168154e-03
#>  [48,] 1.498505e-02 1.025511e-02 6.899452e-03 4.600175e-03 3.071867e-03
#>  [49,] 2.010818e-02 1.384521e-02 9.394196e-03 6.334815e-03 4.290022e-03
#>  [50,] 2.648071e-02 1.836410e-02 1.258384e-02 8.595644e-03 5.912120e-03
#>  [51,] 3.425007e-02 2.395391e-02 1.660284e-02 1.150668e-02 8.049159e-03
#>  [52,] 4.354946e-02 3.076320e-02 2.160463e-02 1.521697e-02 1.083845e-02
#>  [53,] 5.450059e-02 3.895252e-02 2.776822e-02 1.990698e-02 1.444895e-02
#>  [54,] 6.722453e-02 4.870500e-02 3.530748e-02 2.579582e-02 1.908633e-02
#>  [55,] 8.186120e-02 6.024184e-02 4.448227e-02 3.314832e-02 2.499634e-02
#>  [56,] 9.859661e-02 7.384069e-02 5.560916e-02 4.227938e-02 3.246454e-02
#>  [57,] 1.176937e-01 8.985303e-02 6.906797e-02 5.355253e-02 4.180950e-02
#>  [58,] 1.395200e-01 1.087145e-01 8.529918e-02 6.736857e-02 5.336657e-02
#>  [59,] 1.645627e-01 1.309405e-01 1.047861e-01 8.414007e-02 6.745954e-02
#>  [60,] 1.934196e-01 1.570985e-01 1.280161e-01 1.042484e-01 8.435860e-02
#>  [61,] 2.267553e-01 1.877505e-01 1.554178e-01 1.279818e-01 1.042252e-01
#>  [62,] 2.652160e-01 2.233618e-01 1.872728e-01 1.554574e-01 1.270474e-01
#>  [63,] 3.093001e-01 2.641800e-01 2.236089e-01 1.865338e-01 1.525735e-01
#>  [64,] 3.591945e-01 3.100927e-01 2.640863e-01 2.207254e-01 1.802547e-01
#>  [65,] 4.145936e-01 3.604860e-01 3.078945e-01 2.571369e-01 2.092104e-01
#>  [66,] 4.745307e-01 4.141276e-01 3.536841e-01 2.944352e-01 2.382300e-01
#>  [67,] 5.372577e-01 4.691080e-01 3.995574e-01 3.308766e-01 2.658236e-01
#>  [68,] 6.002115e-01 5.228659e-01 4.431374e-01 3.644011e-01 2.903257e-01
#>  [69,] 6.600972e-01 5.723205e-01 4.817265e-01 3.927976e-01 3.100490e-01
#>  [70,] 7.131063e-01 6.141141e-01 5.125486e-01 4.139255e-01 3.234727e-01
#>  [71,] 7.552618e-01 6.449481e-01 5.330536e-01 4.259707e-01 3.294424e-01
#>  [72,] 7.828587e-01 6.619756e-01 5.412429e-01 4.276969e-01 3.273477e-01
#>  [73,] 7.929406e-01 6.631918e-01 5.359658e-01 4.186500e-01 3.172461e-01
#>  [74,] 7.837378e-01 6.477568e-01 5.171317e-01 3.992745e-01 2.999052e-01
#>  [75,] 7.549863e-01 6.161876e-01 4.857935e-01 3.709148e-01 2.767492e-01
#>  [76,] 7.080623e-01 5.703746e-01 4.440777e-01 3.356914e-01           NA
#>  [77,] 6.458941e-01 5.134071e-01 3.949621e-01 2.962673e-01           NA
#>  [78,] 5.726550e-01 4.492299e-01 3.419361e-01           NA           NA
#>  [79,] 4.932809e-01 3.821842e-01           NA           NA           NA
#>  [80,] 4.128950e-01 3.165096e-01           NA           NA           NA
#>  [81,] 3.362338e-01           NA           NA           NA           NA
#>  [82,]           NA           NA           NA           NA           NA
#>  [83,]           NA           NA           NA           NA           NA
#>  [84,]           NA           NA           NA           NA           NA
#>  [85,]           NA           NA           NA           NA           NA
#>  [86,]           NA           NA           NA           NA           NA
#>  [87,]           NA           NA           NA           NA           NA
#>  [88,]           NA           NA           NA           NA           NA
#>  [89,]           NA           NA           NA           NA           NA
#>  [90,]           NA           NA           NA           NA           NA
#>  [91,]           NA           NA           NA           NA           NA
#>  [92,]           NA           NA           NA           NA           NA
#>  [93,]           NA           NA           NA           NA           NA
#>  [94,]           NA           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,94]        [,95]        [,96]        [,97]        [,98]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,]           NA           NA           NA           NA           NA
#>   [8,]           NA           NA           NA           NA           NA
#>   [9,]           NA           NA           NA           NA           NA
#>  [10,]           NA           NA           NA           NA           NA
#>  [11,]           NA           NA           NA           NA           NA
#>  [12,]           NA           NA           NA           NA           NA
#>  [13,]           NA           NA           NA           NA           NA
#>  [14,]           NA           NA           NA           NA           NA
#>  [15,]           NA           NA           NA           NA           NA
#>  [16,]           NA           NA           NA           NA           NA
#>  [17,]           NA           NA           NA           NA           NA
#>  [18,]           NA           NA           NA           NA           NA
#>  [19,]           NA           NA           NA           NA           NA
#>  [20,]           NA           NA           NA           NA           NA
#>  [21,]           NA           NA           NA           NA           NA
#>  [22,]           NA           NA           NA           NA           NA
#>  [23,]           NA           NA           NA           NA           NA
#>  [24,]           NA           NA           NA           NA           NA
#>  [25,]           NA           NA           NA           NA           NA
#>  [26,]           NA           NA           NA           NA           NA
#>  [27,] 2.821186e-07           NA           NA           NA           NA
#>  [28,] 3.461352e-07           NA           NA           NA           NA
#>  [29,] 4.439029e-07 7.793901e-07           NA           NA           NA
#>  [30,] 6.011973e-07 9.621163e-07           NA           NA           NA
#>  [31,] 8.644981e-07 1.228200e-06           NA           NA           NA
#>  [32,] 1.316354e-06 1.632373e-06 2.702074e-06           NA           NA
#>  [33,] 2.100685e-06 2.268135e-06 3.427575e-06           NA           NA
#>  [34,] 3.463298e-06 3.293342e-06 4.472989e-06 7.663920e-06           NA
#>  [35,] 5.814903e-06 4.970417e-06 6.023163e-06 9.676261e-06           NA
#>  [36,] 9.826312e-06 7.727920e-06 8.375083e-06 1.245639e-05           NA
#>  [37,] 1.656802e-05 1.225243e-05 1.200080e-05 1.638118e-05 2.756419e-05
#>  [38,] 2.770890e-05 1.962221e-05 1.764075e-05 2.202816e-05 3.518748e-05
#>  [39,] 4.579083e-05 3.149681e-05 2.643931e-05 3.027751e-05 4.556382e-05
#>  [40,] 7.459754e-05 5.038004e-05 4.013797e-05 4.245969e-05 5.988726e-05
#>  [41,] 1.196370e-04 7.997676e-05 6.134529e-05 6.056568e-05 7.990226e-05
#>  [42,] 1.887576e-04 1.256683e-04 9.390824e-05 8.754131e-05 1.081451e-04
#>  [43,] 2.929189e-04 1.951355e-04 1.434145e-04 1.276922e-04 1.482769e-04
#>  [44,] 4.471447e-04 2.991661e-04 2.178620e-04 1.872307e-04 2.055336e-04
#>  [45,] 6.716910e-04 4.526895e-04 3.285369e-04 2.750000e-04 2.873207e-04
#>  [46,] 9.934791e-04 6.760909e-04 4.911468e-04 4.034103e-04 4.039783e-04
#>  [47,] 1.447860e-03 9.968640e-04 7.272508e-04 5.896161e-04 5.697345e-04
#>  [48,] 2.080796e-03 1.451657e-03 1.066017e-03 8.569445e-04 8.038460e-04
#>  [49,] 2.951542e-03 2.088748e-03 1.546307e-03 1.236551e-03 1.131897e-03
#>  [50,] 4.135891e-03 2.970923e-03 2.219014e-03 1.769221e-03 1.587173e-03
#>  [51,] 5.729958e-03 4.178644e-03 3.149496e-03 2.507142e-03 2.211970e-03
#>  [52,] 7.854285e-03 5.813198e-03 4.419790e-03 3.515374e-03 3.058611e-03
#>  [53,] 1.065781e-02 7.999311e-03 6.130110e-03 4.872600e-03 4.189854e-03
#>  [54,] 1.432084e-02 1.088639e-02 8.398919e-03 6.670613e-03 5.678331e-03
#>  [55,] 1.905563e-02 1.464729e-02 1.136071e-02 9.011908e-03 7.604593e-03
#>  [56,] 2.510297e-02 1.947315e-02 1.516048e-02 1.200477e-02 1.005343e-02
#>  [57,] 3.272249e-02 2.556299e-02 1.994407e-02 1.575534e-02 1.310827e-02
#>  [58,] 4.217490e-02 3.310676e-02 2.584371e-02 2.035659e-02 1.684376e-02
#>  [59,] 5.369448e-02 4.226131e-02 3.295889e-02 2.587457e-02 2.131721e-02
#>  [60,] 6.745183e-02 5.312006e-02 4.133380e-02 3.233327e-02 2.655975e-02
#>  [61,] 8.350835e-02 6.567850e-02 5.093340e-02 3.969999e-02 3.256913e-02
#>  [62,] 1.017671e-01 7.979977e-02 6.162214e-02 4.787435e-02 3.930598e-02
#>  [63,] 1.219265e-01 9.518649e-02 7.314971e-02 5.668404e-02 4.669564e-02
#>  [64,] 1.434472e-01 1.113658e-01 8.514925e-02 6.589077e-02 5.463736e-02
#>  [65,] 1.655411e-01 1.276952e-01 9.715232e-02 7.520860e-02           NA
#>  [66,] 1.871934e-01 1.433946e-01 1.086235e-01 8.433525e-02           NA
#>  [67,] 2.072234e-01 1.576073e-01 1.190140e-01 9.299452e-02           NA
#>  [68,] 2.243839e-01 1.694860e-01 1.278301e-01           NA           NA
#>  [69,] 2.374932e-01 1.782975e-01 1.347082e-01           NA           NA
#>  [70,] 2.455832e-01 1.835291e-01           NA           NA           NA
#>  [71,] 2.480428e-01 1.849812e-01           NA           NA           NA
#>  [72,] 2.447301e-01 1.828282e-01           NA           NA           NA
#>  [73,] 2.360329e-01           NA           NA           NA           NA
#>  [74,] 2.228587e-01           NA           NA           NA           NA
#>  [75,]           NA           NA           NA           NA           NA
#>  [76,]           NA           NA           NA           NA           NA
#>  [77,]           NA           NA           NA           NA           NA
#>  [78,]           NA           NA           NA           NA           NA
#>  [79,]           NA           NA           NA           NA           NA
#>  [80,]           NA           NA           NA           NA           NA
#>  [81,]           NA           NA           NA           NA           NA
#>  [82,]           NA           NA           NA           NA           NA
#>  [83,]           NA           NA           NA           NA           NA
#>  [84,]           NA           NA           NA           NA           NA
#>  [85,]           NA           NA           NA           NA           NA
#>  [86,]           NA           NA           NA           NA           NA
#>  [87,]           NA           NA           NA           NA           NA
#>  [88,]           NA           NA           NA           NA           NA
#>  [89,]           NA           NA           NA           NA           NA
#>  [90,]           NA           NA           NA           NA           NA
#>  [91,]           NA           NA           NA           NA           NA
#>  [92,]           NA           NA           NA           NA           NA
#>  [93,]           NA           NA           NA           NA           NA
#>  [94,]           NA           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,99] [,100]
#>   [1,]           NA     NA
#>   [2,]           NA     NA
#>   [3,]           NA     NA
#>   [4,]           NA     NA
#>   [5,]           NA     NA
#>   [6,]           NA     NA
#>   [7,]           NA     NA
#>   [8,]           NA     NA
#>   [9,]           NA     NA
#>  [10,]           NA     NA
#>  [11,]           NA     NA
#>  [12,]           NA     NA
#>  [13,]           NA     NA
#>  [14,]           NA     NA
#>  [15,]           NA     NA
#>  [16,]           NA     NA
#>  [17,]           NA     NA
#>  [18,]           NA     NA
#>  [19,]           NA     NA
#>  [20,]           NA     NA
#>  [21,]           NA     NA
#>  [22,]           NA     NA
#>  [23,]           NA     NA
#>  [24,]           NA     NA
#>  [25,]           NA     NA
#>  [26,]           NA     NA
#>  [27,]           NA     NA
#>  [28,]           NA     NA
#>  [29,]           NA     NA
#>  [30,]           NA     NA
#>  [31,]           NA     NA
#>  [32,]           NA     NA
#>  [33,]           NA     NA
#>  [34,]           NA     NA
#>  [35,]           NA     NA
#>  [36,]           NA     NA
#>  [37,]           NA     NA
#>  [38,]           NA     NA
#>  [39,]           NA     NA
#>  [40,]           NA     NA
#>  [41,] 0.0001281738     NA
#>  [42,] 0.0001659662     NA
#>  [43,] 0.0002169682     NA
#>  [44,] 0.0002862583     NA
#>  [45,] 0.0003808541     NA
#>  [46,] 0.0005103640     NA
#>  [47,] 0.0006877898     NA
#>  [48,] 0.0009304796     NA
#>  [49,] 0.0012612033     NA
#>  [50,] 0.0017092878     NA
#>  [51,] 0.0023117061     NA
#>  [52,] 0.0031139587     NA
#>  [53,] 0.0041705420     NA
#>  [54,] 0.0055447665     NA
#>  [55,] 0.0073076982     NA
#>  [56,] 0.0095360634     NA
#>  [57,] 0.0123091052     NA
#>  [58,] 0.0157046097     NA
#>  [59,] 0.0197946151     NA
#>  [60,] 0.0246416325     NA
#>  [61,]           NA     NA
#>  [62,]           NA     NA
#>  [63,]           NA     NA
#>  [64,]           NA     NA
#>  [65,]           NA     NA
#>  [66,]           NA     NA
#>  [67,]           NA     NA
#>  [68,]           NA     NA
#>  [69,]           NA     NA
#>  [70,]           NA     NA
#>  [71,]           NA     NA
#>  [72,]           NA     NA
#>  [73,]           NA     NA
#>  [74,]           NA     NA
#>  [75,]           NA     NA
#>  [76,]           NA     NA
#>  [77,]           NA     NA
#>  [78,]           NA     NA
#>  [79,]           NA     NA
#>  [80,]           NA     NA
#>  [81,]           NA     NA
#>  [82,]           NA     NA
#>  [83,]           NA     NA
#>  [84,]           NA     NA
#>  [85,]           NA     NA
#>  [86,]           NA     NA
#>  [87,]           NA     NA
#>  [88,]           NA     NA
#>  [89,]           NA     NA
#>  [90,]           NA     NA
#>  [91,]           NA     NA
#>  [92,]           NA     NA
#>  [93,]           NA     NA
#>  [94,]           NA     NA
#>  [95,]           NA     NA
#>  [96,]           NA     NA
#>  [97,]           NA     NA
#>  [98,]           NA     NA
#>  [99,]           NA     NA
#> [100,]           NA     NA
#> 
#> $kernel
#> [1] "vmf"
#> 
#> $halfwidth
#> [1] 10
#> 
#> attr(,"class")
#> [1] "list"        "sph_density"

# De la Vallée Poussin Kernel density with a fixed halfwidth
density(x = test, n = 100, kernel = "poussin", halfwidth = 30)
#> $x
#>   [1] -1.00000000 -0.97979798 -0.95959596 -0.93939394 -0.91919192 -0.89898990
#>   [7] -0.87878788 -0.85858586 -0.83838384 -0.81818182 -0.79797980 -0.77777778
#>  [13] -0.75757576 -0.73737374 -0.71717172 -0.69696970 -0.67676768 -0.65656566
#>  [19] -0.63636364 -0.61616162 -0.59595960 -0.57575758 -0.55555556 -0.53535354
#>  [25] -0.51515152 -0.49494949 -0.47474747 -0.45454545 -0.43434343 -0.41414141
#>  [31] -0.39393939 -0.37373737 -0.35353535 -0.33333333 -0.31313131 -0.29292929
#>  [37] -0.27272727 -0.25252525 -0.23232323 -0.21212121 -0.19191919 -0.17171717
#>  [43] -0.15151515 -0.13131313 -0.11111111 -0.09090909 -0.07070707 -0.05050505
#>  [49] -0.03030303 -0.01010101  0.01010101  0.03030303  0.05050505  0.07070707
#>  [55]  0.09090909  0.11111111  0.13131313  0.15151515  0.17171717  0.19191919
#>  [61]  0.21212121  0.23232323  0.25252525  0.27272727  0.29292929  0.31313131
#>  [67]  0.33333333  0.35353535  0.37373737  0.39393939  0.41414141  0.43434343
#>  [73]  0.45454545  0.47474747  0.49494949  0.51515152  0.53535354  0.55555556
#>  [79]  0.57575758  0.59595960  0.61616162  0.63636364  0.65656566  0.67676768
#>  [85]  0.69696970  0.71717172  0.73737374  0.75757576  0.77777778  0.79797980
#>  [91]  0.81818182  0.83838384  0.85858586  0.87878788  0.89898990  0.91919192
#>  [97]  0.93939394  0.95959596  0.97979798  1.00000000
#> 
#> $y
#>   [1] -1.00000000 -0.97979798 -0.95959596 -0.93939394 -0.91919192 -0.89898990
#>   [7] -0.87878788 -0.85858586 -0.83838384 -0.81818182 -0.79797980 -0.77777778
#>  [13] -0.75757576 -0.73737374 -0.71717172 -0.69696970 -0.67676768 -0.65656566
#>  [19] -0.63636364 -0.61616162 -0.59595960 -0.57575758 -0.55555556 -0.53535354
#>  [25] -0.51515152 -0.49494949 -0.47474747 -0.45454545 -0.43434343 -0.41414141
#>  [31] -0.39393939 -0.37373737 -0.35353535 -0.33333333 -0.31313131 -0.29292929
#>  [37] -0.27272727 -0.25252525 -0.23232323 -0.21212121 -0.19191919 -0.17171717
#>  [43] -0.15151515 -0.13131313 -0.11111111 -0.09090909 -0.07070707 -0.05050505
#>  [49] -0.03030303 -0.01010101  0.01010101  0.03030303  0.05050505  0.07070707
#>  [55]  0.09090909  0.11111111  0.13131313  0.15151515  0.17171717  0.19191919
#>  [61]  0.21212121  0.23232323  0.25252525  0.27272727  0.29292929  0.31313131
#>  [67]  0.33333333  0.35353535  0.37373737  0.39393939  0.41414141  0.43434343
#>  [73]  0.45454545  0.47474747  0.49494949  0.51515152  0.53535354  0.55555556
#>  [79]  0.57575758  0.59595960  0.61616162  0.63636364  0.65656566  0.67676768
#>  [85]  0.69696970  0.71717172  0.73737374  0.75757576  0.77777778  0.79797980
#>  [91]  0.81818182  0.83838384  0.85858586  0.87878788  0.89898990  0.91919192
#>  [97]  0.93939394  0.95959596  0.97979798  1.00000000
#> 
#> $density
#>        [,1]     [,2]     [,3]      [,4]      [,5]      [,6]      [,7]      [,8]
#>   [1,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [2,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [3,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [4,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [5,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [6,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [7,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [8,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [9,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [10,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [11,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [12,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [13,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [14,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [15,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [16,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [17,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [18,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [19,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [20,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [21,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [22,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [23,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [24,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [25,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [26,]   NA       NA       NA        NA        NA        NA        NA 0.7059972
#>  [27,]   NA       NA       NA        NA        NA        NA 0.7285248 0.7427192
#>  [28,]   NA       NA       NA        NA        NA        NA 0.7670913 0.7853341
#>  [29,]   NA       NA       NA        NA        NA 0.7886885 0.8112324 0.8331573
#>  [30,]   NA       NA       NA        NA        NA 0.8323328 0.8600715 0.8851957
#>  [31,]   NA       NA       NA        NA        NA 0.8799872 0.9124529 0.9401894
#>  [32,]   NA       NA       NA        NA 0.8929551 0.9304119 0.9670003 0.9966770
#>  [33,]   NA       NA       NA        NA 0.9393635 0.9821998 1.0221919 1.0530767
#>  [34,]   NA       NA       NA 0.9408394 0.9864064 1.0338602 1.0764503 1.1077803
#>  [35,]   NA       NA       NA 0.9816746 1.0327119 1.0839107 1.1282393 1.1592523
#>  [36,]   NA       NA       NA 1.0213869 1.0769759 1.1309732 1.1761615 1.2061274
#>  [37,]   NA       NA 1.003750 1.0589182 1.1180526 1.1738661 1.2190506 1.2473010
#>  [38,]   NA       NA 1.034290 1.0934091 1.1550367 1.2116872 1.2560528 1.2820062
#>  [39,]   NA       NA 1.062267 1.1242682 1.1873341 1.2438823 1.2866914 1.3098724
#>  [40,]   NA       NA 1.087413 1.1512275 1.2147147 1.2702946 1.3109104 1.3309643
#>  [41,]   NA 1.050586 1.109777 1.1743785 1.2373452 1.2911919 1.3290971 1.3457966
#>  [42,]   NA 1.069478 1.129742 1.1941875 1.2557992 1.3072718 1.3420799 1.3553262
#>  [43,]   NA 1.087543 1.148024 1.2114888 1.2710447 1.3196421 1.3511034 1.3609221
#>  [44,]   NA 1.105679 1.165653 1.2274575 1.2844094 1.3297806 1.3577823 1.3643152
#>  [45,]   NA 1.125025 1.183927 1.2435613 1.2975275 1.3394752 1.3640375 1.3675304
#>  [46,]   NA 1.146915 1.204362 1.2614976 1.3122690 1.3507493 1.3720174 1.3728065
#>  [47,]   NA 1.172812 1.228618 1.2831165 1.3306583 1.3657755 1.3840092 1.3825074
#>  [48,]   NA 1.204239 1.258421 1.3103375 1.3547853 1.3867840 1.4023466 1.3990288
#>  [49,]   NA 1.242706 1.295484 1.3450617 1.3867150 1.4159700 1.4293159 1.4247069
#>  [50,]   NA 1.289628 1.341423 1.3890867 1.4283988 1.4554040 1.4670676 1.4617315
#>  [51,]   NA 1.346254 1.397680 1.4440263 1.4815936 1.5069511 1.5175369 1.5120685
#>  [52,]   NA 1.413605 1.465454 1.5112406 1.5477911 1.5722012 1.5823752 1.5773947
#>  [53,]   NA 1.492414 1.545647 1.5917776 1.6281603 1.6524123 1.6628965 1.6590469
#>  [54,]   NA 1.583081 1.638813 1.6863289 1.7235042 1.7484704 1.7600391 1.7579858
#>  [55,]   NA 1.685646 1.745132 1.7951996 1.8342322 1.8608632 1.8743423 1.8747763
#>  [56,]   NA 1.799767 1.864390 1.9182925 1.9603457 1.9896692 2.0059378 2.0095805
#>  [57,]   NA 1.924716 1.995974 2.0551045 2.1014376 2.1345590 2.1545541 2.1621643
#>  [58,]   NA 2.059383 2.138879 2.2047339 2.2567015 2.2948072 2.3195297 2.3319129
#>  [59,]   NA 2.202292 2.291722 2.3658963 2.4249485 2.4693109 2.4998340 2.5178528
#>  [60,]   NA 2.351623 2.452763 2.5369458 2.6046296 2.6566130 2.6940918 2.7186774
#>  [61,]   NA       NA 2.619931 2.7158994 2.7938593 2.8549263 2.9006075 2.9327724
#>  [62,]   NA       NA 2.790858 2.9004643 2.9904402 3.0621564 3.1173885 3.1582384
#>  [63,]   NA       NA 2.962906 3.0880644 3.1918862 3.2759222 3.3421630 3.3929097
#>  [64,]   NA       NA 3.133205 3.2758682 3.3954432 3.4935724 3.5723947 3.6343656
#>  [65,]   NA       NA       NA 3.4608182 3.5981106 3.7121997 3.8052911 3.8799379
#>  [66,]   NA       NA       NA 3.6396635 3.7966627 3.9286531 4.0378099 4.1267112
#>  [67,]   NA       NA       NA 3.8089992 3.9876749 4.1395527 4.2666634 4.3715218
#>  [68,]   NA       NA       NA        NA 4.1675584 4.3413096 4.4883274 4.6109567
#>  [69,]   NA       NA       NA        NA 4.3326072 4.5301576 4.6990567 4.8413573
#>  [70,]   NA       NA       NA        NA        NA 4.7022003 4.8949158 5.0588335
#>  [71,]   NA       NA       NA        NA        NA 4.8534810 5.0718286 5.2592954
#>  [72,]   NA       NA       NA        NA        NA 4.9800781 5.2256544 5.4385075
#>  [73,]   NA       NA       NA        NA        NA        NA 5.3522947 5.5921728
#>  [74,]   NA       NA       NA        NA        NA        NA 5.4478343 5.7160529
#>  [75,]   NA       NA       NA        NA        NA        NA        NA 5.8061240
#>  [76,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [77,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [78,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [79,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [80,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [81,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [82,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [83,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [84,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [85,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [86,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [87,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [88,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [89,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [90,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [91,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [92,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [93,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [94,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [95,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [96,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [97,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [98,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [99,]   NA       NA       NA        NA        NA        NA        NA        NA
#> [100,]   NA       NA       NA        NA        NA        NA        NA        NA
#>             [,9]     [,10]     [,11]     [,12]     [,13]     [,14]     [,15]
#>   [1,]        NA        NA        NA        NA        NA        NA        NA
#>   [2,]        NA        NA        NA        NA        NA        NA        NA
#>   [3,]        NA        NA        NA        NA        NA        NA        NA
#>   [4,]        NA        NA        NA        NA        NA        NA        NA
#>   [5,]        NA        NA        NA        NA        NA        NA        NA
#>   [6,]        NA        NA        NA        NA        NA        NA        NA
#>   [7,]        NA        NA        NA        NA        NA        NA        NA
#>   [8,]        NA        NA        NA        NA        NA        NA        NA
#>   [9,]        NA        NA        NA        NA        NA        NA        NA
#>  [10,]        NA        NA        NA        NA        NA        NA        NA
#>  [11,]        NA        NA        NA        NA        NA        NA        NA
#>  [12,]        NA        NA        NA        NA        NA        NA        NA
#>  [13,]        NA        NA        NA        NA        NA        NA        NA
#>  [14,]        NA        NA        NA        NA        NA        NA        NA
#>  [15,]        NA        NA        NA        NA        NA        NA        NA
#>  [16,]        NA        NA        NA        NA        NA        NA        NA
#>  [17,]        NA        NA        NA        NA        NA        NA 0.5567294
#>  [18,]        NA        NA        NA        NA        NA 0.5696473 0.5617834
#>  [19,]        NA        NA        NA        NA 0.5814845 0.5757903 0.5654494
#>  [20,]        NA        NA        NA 0.5931775 0.5896702 0.5819331 0.5685416
#>  [21,]        NA        NA 0.6055314 0.6042086 0.5992878 0.5889232 0.5719907
#>  [22,]        NA        NA 0.6199506 0.6180578 0.6111537 0.5976384 0.5767397
#>  [23,]        NA 0.6371463 0.6384387 0.6354491 0.6260298 0.6088877 0.5836417
#>  [24,] 0.6557566 0.6602534 0.6615739 0.6569727 0.6445333 0.6233196 0.5933698
#>  [25,] 0.6830040 0.6888555 0.6897313 0.6830081 0.6670599 0.6413477 0.6063500
#>  [26,] 0.7162880 0.7230850 0.7230216 0.7136639 0.6937274 0.6631022 0.6227222
#>  [27,] 0.7554908 0.7627719 0.7612504 0.7487421 0.7243468 0.6884098 0.6423299
#>  [28,] 0.8001699 0.8074227 0.8039028 0.7877290 0.7584223 0.7168023 0.6647375
#>  [29,] 0.8495587 0.8562261 0.8501555 0.8298155 0.7951783 0.7475511 0.6892713
#>  [30,] 0.9025911 0.9080846 0.8989149 0.8739416 0.8336105 0.7797231 0.7150788
#>  [31,] 0.9579510 0.9616696 0.9488787 0.9188624 0.8725551 0.8122515 0.7411994
#>  [32,] 1.0141425 1.0154972 0.9986148 0.9632290 0.9107696 0.8440151 0.7666409
#>  [33,] 1.0695760 1.0680169 1.0466508 1.0056775 0.9470194 0.8739209 0.7904567
#>  [34,] 1.1226647 1.1177084 1.0915695 1.0449203 0.9801638 0.9009835 0.8118174
#>  [35,] 1.1719232 1.1631782 1.1321009 1.0798331 1.0092359 0.9243969 0.8300745
#>  [36,] 1.2160632 1.2032508 1.1672079 1.1095323 1.0335120 0.9435954 0.8448128
#>  [37,] 1.2540798 1.2370487 1.1961588 1.1334400 1.0525677 0.9583013 0.8558897
#>  [38,] 1.2853220 1.2640567 1.2185833 1.1513319 1.0663180 0.9685571 0.8634603
#>  [39,] 1.3095457 1.2841669 1.2345108 1.1633675 1.0750403 0.9747422 0.8679880
#>  [40,] 1.3269452 1.2977035 1.2443873 1.1701015 1.0793802 0.9775738 0.8702422
#>  [41,] 1.3381616 1.3054249 1.2490733 1.1724763 1.0803406 0.9780929 0.8712814
#>  [42,] 1.3442698 1.3085059 1.2498213 1.1717972 1.0792542 0.9776364 0.8724254
#>  [43,] 1.3467434 1.3084997 1.2482354 1.1696910 1.0777432 0.9777971 0.8752166
#>  [44,] 1.3474015 1.3072826 1.2462168 1.1680520 1.0776664 0.9803736 0.8813731
#>  [45,] 1.3483397 1.3069849 1.2458952 1.1689763 1.0810573 0.9873125 0.8927351
#>  [46,] 1.3518496 1.3099119 1.2495526 1.1746893 1.0900560 1.0006453 0.9112075
#>  [47,] 1.3603304 1.3184584 1.2595419 1.1874687 1.1068377 1.0224229 0.9387000
#>  [48,] 1.3761985 1.3350212 1.2782033 1.2095670 1.1335411 1.0546500 0.9770689
#>  [49,] 1.4017985 1.3619137 1.3077846 1.2431368 1.1721997 1.0992231 1.0280605
#>  [50,] 1.4393190 1.4012870 1.3503668 1.2901616 1.2246787 1.1578731 1.0932608
#>  [51,] 1.4907196 1.4550598 1.4077984 1.3523959 1.2926198 1.2321158 1.1740512
#>  [52,] 1.5576681 1.5248603 1.4816418 1.4313153 1.3773962 1.3232116 1.2715729
#>  [53,] 1.6414929 1.6119817 1.5731319 1.5280790 1.4800786 1.4321345 1.3866998
#>  [54,] 1.7431504 1.7173518 1.6831493 1.6435052 1.6014128 1.5595525 1.5200214
#>  [55,] 1.8632068 1.8415180 1.8122058 1.7780582 1.7418085 1.7058177 1.6718334
#>  [56,] 2.0018338 1.9846438 1.9604429 1.9318484 1.9013391 1.8709658 1.8421374
#>  [57,] 2.1588165 2.1465182 2.1276417 2.1046404 2.0797496 2.0547232 2.0306464
#>  [58,] 2.3335704 2.3265729 2.3132395 2.2958706 2.2764726 2.2565203 2.2367957
#>  [59,] 2.5251642 2.5239060 2.5163533 2.5046684 2.4906476 2.4755092 2.4597569
#>  [60,] 2.7323463 2.7373079 2.7358056 2.7298813 2.7211443 2.7105833 2.6984538
#>  [61,] 2.9535706 2.9652883 2.9701505 2.9700997 2.9665851 2.9603974 2.9515793
#>  [62,] 3.1870200 3.2060991 3.2176969 3.2236799 3.2253672 3.2233880 3.2176120
#>  [63,] 3.4306244 3.4577536 3.4765284 3.4887637 3.4956821 3.4977909 3.4948323
#>  [64,] 3.6820730 3.7180391 3.7445166 3.7632936 3.7755312 3.7816583 3.7813386
#>  [65,] 3.9388196 3.9845230 4.0193293 4.0450224 4.0627381 4.0728721 4.0750626
#>  [66,] 4.1980821 4.2545520 4.2984309 4.3315176 4.3549564 4.3691563 4.3737848
#>  [67,] 4.4568369 4.5252460 4.5790782 4.6201596 4.6496732 4.6680861 4.6751500
#>  [68,] 4.7118120 4.7934884 4.8583114 4.9081365 4.9442087 4.9670934 4.9766804
#>  [69,] 4.9594819 5.0559154 5.1329414 5.1924330 5.2357104 5.2634697 5.2757870
#>  [70,] 5.1960690 5.3089095 5.3995387 5.4698193 5.5211445 5.5543627 5.5697759
#>  [71,] 5.4175584 5.5486000 5.6544253 5.7368378 5.7972837 5.8367690 5.8558482
#>  [72,] 5.6197318 5.7708793 5.8936764 5.9897959 6.0606945 6.1075209 6.1310915
#>  [73,] 5.7982276 5.9714403 6.1131377 6.2247665 6.3077268 6.3632708 6.3924639
#>  [74,] 5.9486348 6.1458425 6.3084655 6.4376058 6.5345132 6.6004767 6.6367711
#>  [75,] 6.0666254 6.2896157 6.4751991 6.6239951 6.7369835 6.8153945 6.8606426
#>  [76,] 6.1481274 6.3984043 6.6088720 6.7795166 6.9109063 7.0040883 7.0605154
#>  [77,] 6.1895389 6.4681571 6.7051686 6.8997720 7.0519669 7.1624684 7.2326350
#>  [78,]        NA 6.4953585 6.7601285 6.9805499 7.1558918 7.2863704 7.3730900
#>  [79,]        NA        NA 6.7703954 7.0180450 7.2186270 7.3716857 7.4778920
#>  [80,]        NA        NA 6.7334983 7.0091229 7.2365718 7.4145522 7.5431147
#>  [81,]        NA        NA        NA 6.9516185 7.2068611 7.4116042 7.5650992
#>  [82,]        NA        NA        NA        NA 7.1276788 7.3602732 7.5407242
#>  [83,]        NA        NA        NA        NA        NA 7.2591173 7.4677270
#>  [84,]        NA        NA        NA        NA        NA        NA 7.3450501
#>  [85,]        NA        NA        NA        NA        NA        NA        NA
#>  [86,]        NA        NA        NA        NA        NA        NA        NA
#>  [87,]        NA        NA        NA        NA        NA        NA        NA
#>  [88,]        NA        NA        NA        NA        NA        NA        NA
#>  [89,]        NA        NA        NA        NA        NA        NA        NA
#>  [90,]        NA        NA        NA        NA        NA        NA        NA
#>  [91,]        NA        NA        NA        NA        NA        NA        NA
#>  [92,]        NA        NA        NA        NA        NA        NA        NA
#>  [93,]        NA        NA        NA        NA        NA        NA        NA
#>  [94,]        NA        NA        NA        NA        NA        NA        NA
#>  [95,]        NA        NA        NA        NA        NA        NA        NA
#>  [96,]        NA        NA        NA        NA        NA        NA        NA
#>  [97,]        NA        NA        NA        NA        NA        NA        NA
#>  [98,]        NA        NA        NA        NA        NA        NA        NA
#>  [99,]        NA        NA        NA        NA        NA        NA        NA
#> [100,]        NA        NA        NA        NA        NA        NA        NA
#>            [,16]     [,17]     [,18]     [,19]     [,20]     [,21]     [,22]
#>   [1,]        NA        NA        NA        NA        NA        NA        NA
#>   [2,]        NA        NA        NA        NA        NA        NA        NA
#>   [3,]        NA        NA        NA        NA        NA        NA        NA
#>   [4,]        NA        NA        NA        NA        NA        NA        NA
#>   [5,]        NA        NA        NA        NA        NA        NA        NA
#>   [6,]        NA        NA        NA        NA        NA        NA        NA
#>   [7,]        NA        NA        NA        NA        NA        NA        NA
#>   [8,]        NA        NA        NA        NA        NA        NA        NA
#>   [9,]        NA        NA        NA        NA        NA        NA        NA
#>  [10,]        NA        NA        NA        NA        NA        NA        NA
#>  [11,]        NA        NA        NA        NA        NA 0.4150591 0.3954256
#>  [12,]        NA        NA        NA        NA 0.4479171 0.4291583 0.4066923
#>  [13,]        NA        NA        NA 0.4771741 0.4596809 0.4380337 0.4124664
#>  [14,]        NA        NA 0.5025001 0.4865933 0.4661674 0.4413348 0.4125851
#>  [15,]        NA 0.5239129 0.5098331 0.4909667 0.4672707 0.4391359 0.4072964
#>  [16,] 0.5417717 0.5296811 0.5126465 0.4904336 0.4632998 0.4319075 0.3972094
#>  [17,] 0.5467254 0.5317399 0.5113090 0.4855187 0.4549265 0.4204457 0.3832122
#>  [18,] 0.5490313 0.5306555 0.5065268 0.4770597 0.4430979 0.4057748 0.3663698
#>  [19,] 0.5494074 0.5272684 0.4992561 0.4661075 0.4289290 0.3890386 0.3478186
#>  [20,] 0.5487715 0.5225954 0.4905943 0.4538125 0.4135895 0.3713919 0.3286671
#>  [21,] 0.5481365 0.5177176 0.4816662 0.4413128 0.3981993 0.3539069 0.3099140
#>  [22,] 0.5485016 0.5136703 0.4735176 0.4296364 0.3837420 0.3374986 0.2923884
#>  [23,] 0.5507501 0.5113469 0.4670282 0.4196262 0.3710019 0.3228768 0.2767140
#>  [24,] 0.5555661 0.5114249 0.4628499 0.4118903 0.3605290 0.3105226 0.2632974
#>  [25,] 0.5633775 0.5143201 0.4613729 0.4067808 0.3526282 0.3006884 0.2523365
#>  [26,] 0.5743269 0.5201695 0.4627194 0.4043984 0.3473731 0.2934182 0.2438462
#>  [27,] 0.5882722 0.5288409 0.4667626 0.4046171 0.3446363 0.2885819 0.2376945
#>  [28,] 0.6048116 0.5399653 0.4731640 0.4071264 0.3441332 0.2859199 0.2336466
#>  [29,] 0.6233300 0.5529867 0.4814251 0.4114833 0.3454734 0.2850920 0.2314101
#>  [30,] 0.6430598 0.5672230 0.4909476 0.4171694 0.3482144 0.2857270 0.2306809
#>  [31,] 0.6631504 0.5819329 0.5010956 0.4236492 0.3519142 0.2874698 0.2311838
#>  [32,] 0.6827402 0.5963826 0.5112573 0.4304243 0.3561795 0.2900230 0.2327085
#>  [33,] 0.7010275 0.6099094 0.5209002 0.4370825 0.3607074 0.2931818 0.2351382
#>  [34,] 0.7173341 0.6219777 0.5296200 0.4433385 0.3653188 0.2968617 0.2384715
#>  [35,] 0.7311609 0.6322260 0.5371794 0.4490654 0.3699838 0.3011173 0.2428358
#>  [36,] 0.7422313 0.6405024 0.5435368 0.4543170 0.3748381 0.3061531 0.2484936
#>  [37,] 0.7505235 0.6468901 0.5488645 0.4593403 0.3801898 0.3123269 0.2558414
#>  [38,] 0.7562884 0.6517195 0.5535567 0.4645788 0.3865193 0.3201450 0.2654020
#>  [39,] 0.7600560 0.6555701 0.5582271 0.4706672 0.3944707 0.3302509 0.2778105
#>  [40,] 0.7626291 0.6592615 0.5636977 0.4784177 0.4048362 0.3434087 0.2937957
#>  [41,] 0.7650652 0.6638343 0.5709791 0.4887999 0.4185356 0.3604812 0.3141574
#>  [42,] 0.7686489 0.6705231 0.5812437 0.5029144 0.4365904 0.3824043 0.3397414
#>  [43,] 0.7748550 0.6807213 0.5957929 0.5219625 0.4600947 0.4101602 0.3714136
#>  [44,] 0.7853050 0.6959413 0.6160205 0.5472120 0.4901851 0.4447496 0.4100354
#>  [45,] 0.8017178 0.7177697 0.6433724 0.5799621 0.5280090 0.4871643 0.4564405
#>  [46,] 0.8258581 0.7478210 0.6793061 0.6215075 0.5746948 0.5383635 0.5114167
#>  [47,] 0.8594827 0.7876906 0.7252493 0.6731048 0.6313243 0.5992521 0.5756909
#>  [48,] 0.9042885 0.8389092 0.7825621 0.7359401 0.6989082 0.6706645 0.6499210
#>  [49,] 0.9618634 0.9029005 0.8525013 0.8111019 0.7783663 0.7533521 0.7346919
#>  [50,] 1.0336415 0.9809437 0.9361897 0.8995571 0.8705114 0.8479764 0.8305167
#>  [51,] 1.1208654 1.0741411 1.0345903 1.0021326 0.9760383 0.9551049 0.9378412
#>  [52,] 1.2245549 1.1833923 1.1484866 1.1195012 1.0955159 1.0752106 1.0570505
#>  [53,] 1.3454844 1.3093760 1.2784679 1.2521715 1.2293827 1.2086724 1.1884754
#>  [54,] 1.4841677 1.4525366 1.4249194 1.4004816 1.3779429 1.3557757 1.3323963
#>  [55,] 1.6408498 1.6130784 1.5880168 1.5645942 1.5413639 1.5167099 1.4890425
#>  [56,] 1.8155064 1.7909629 1.7677236 1.7444937 1.7196713 1.6915636 1.6585860
#>  [57,] 2.0078470 1.9859108 1.9637901 1.9399814 1.9127417 1.8803131 1.8411268
#>  [58,] 2.2173232 2.1974061 2.1757532 2.1506713 2.1202925 2.0828070 2.0366709
#>  [59,] 2.4431382 2.4247008 2.4029358 2.3759829 2.3418684 2.2987443 2.2451010
#>  [60,] 2.6842584 2.6668213 2.6444462 2.6151330 2.5768240 2.5276491 2.4661404
#>  [61,] 2.9394255 2.9225743 2.8991777 2.8671274 2.8243073 2.7688424 2.6993158
#>  [62,] 3.2071689 3.1905540 3.1658088 3.1307532 3.0832422 3.0214161 2.9439185
#>  [63,] 3.4858187 3.4691510 3.4428064 3.4045752 3.3523171 3.2842112 3.1989729
#>  [64,] 3.7735203 3.7565636 3.7284339 3.6869382 3.6299799 3.5558049 3.4632143
#>  [65,] 4.0682505 4.0508144 4.0207646 3.9759778 3.9144450 3.8345112 3.7350820
#>  [66,] 4.3678362 4.3497702 4.3177044 4.2696424 4.2037128 4.1183979 4.0127310
#>  [67,] 4.6699752 4.6511687 4.6170214 4.5657265 4.4956051 4.4053212 4.2940659
#>  [68,] 4.9722579 4.9526478 4.9163835 4.8619142 4.7878142 4.6929793 4.5767957
#>  [69,] 5.2721884 5.2517774 5.2134001 5.1558314 5.0779634 4.9789806 4.8585086
#>  [70,] 5.5672018 5.5460889 5.5056649 5.4451010 5.3636754 5.2609230 5.1367605
#>  [71,] 5.8546745 5.8330980 5.7907927 5.7273948 5.6426384 5.5364746 5.4091695
#>  [72,] 6.1319245 6.1103166 6.0664447 6.0004747 5.9126643 5.8034485 5.6735063
#>  [73,] 6.3961991 6.3752487 6.3303369 6.2622150 6.1717268 6.0598583 5.9277678
#>  [74,] 6.6446497 6.6253685 6.5802256 6.5105991 6.4179735 6.3039468 6.1702229
#>  [75,] 6.8742981 6.8580817 6.8138689 6.7436881 6.6497031 6.5341770 6.3994201
#>  [76,] 7.0819985 7.0706732 7.0289677 6.9595585 6.8653084 6.7491826 6.6141504
#>  [77,] 7.2644080 7.2602527 7.2230914 7.1562173 7.0631852 6.9476790 6.8133635
#>  [78,] 7.4179785 7.4237095 7.3936037 7.3315039 7.2416187 7.1283399 6.9960439
#>  [79,] 7.5389871 7.5576955 7.5376032 7.4829963 7.3986622 7.2896573 7.1610569
#>  [80,] 7.6236198 7.6586555 7.6519017 7.6079427 7.5320292 7.4298013 7.3069870
#>  [81,] 7.6681241 7.7229205 7.7330605 7.7032425 7.6390249 7.5465091 7.4319917
#>  [82,] 7.6690336 7.7468797 7.7775024 7.7654990 7.7165413 7.6370286 7.5337000
#>  [83,] 7.6234628 7.7272322 7.7817117 7.7911611 7.7611397 7.6981432 7.6091855
#>  [84,] 7.5294521 7.6613112 7.7425210 7.7767614 7.7692339 7.7262979 7.6550373
#>  [85,] 7.3863302 7.5474549 7.6574693 7.7192452 7.7373765 7.7178363 7.6675436
#>  [86,]        NA 7.3853829 7.5251988 7.6163644 7.6626336 7.6693410 7.6429904
#>  [87,]        NA        NA 7.3458392 7.4670961 7.5430128 7.5780536 7.5780577
#>  [88,]        NA        NA        NA 7.2720243 7.3778933 7.4423276 7.4702758
#>  [89,]        NA        NA        NA        NA 7.1683883 7.2620529 7.3184864
#>  [90,]        NA        NA        NA        NA        NA 7.0389745 7.1232354
#>  [91,]        NA        NA        NA        NA        NA        NA        NA
#>  [92,]        NA        NA        NA        NA        NA        NA        NA
#>  [93,]        NA        NA        NA        NA        NA        NA        NA
#>  [94,]        NA        NA        NA        NA        NA        NA        NA
#>  [95,]        NA        NA        NA        NA        NA        NA        NA
#>  [96,]        NA        NA        NA        NA        NA        NA        NA
#>  [97,]        NA        NA        NA        NA        NA        NA        NA
#>  [98,]        NA        NA        NA        NA        NA        NA        NA
#>  [99,]        NA        NA        NA        NA        NA        NA        NA
#> [100,]        NA        NA        NA        NA        NA        NA        NA
#>            [,23]     [,24]     [,25]      [,26]      [,27]      [,28]
#>   [1,]        NA        NA        NA         NA         NA         NA
#>   [2,]        NA        NA        NA         NA         NA         NA
#>   [3,]        NA        NA        NA         NA         NA         NA
#>   [4,]        NA        NA        NA         NA         NA         NA
#>   [5,]        NA        NA        NA         NA         NA         NA
#>   [6,]        NA        NA        NA         NA         NA         NA
#>   [7,]        NA        NA        NA         NA 0.22520368 0.20470416
#>   [8,]        NA        NA        NA 0.26175150 0.23941971 0.21638216
#>   [9,]        NA 0.3213188 0.2991681 0.27531552 0.25029990 0.22473275
#>  [10,] 0.3591752 0.3364488 0.3114685 0.28481368 0.25716775 0.22924862
#>  [11,] 0.3725918 0.3469355 0.3190546 0.28968910 0.25964101 0.22970239
#>  [12,] 0.3808407 0.3521950 0.3215313 0.28972199 0.25765197 0.22615006
#>  [13,] 0.3835349 0.3520282 0.3188710 0.28502969 0.25143185 0.21890420
#>  [14,] 0.3806941 0.3466184 0.3113914 0.27603102 0.24146608 0.20848455
#>  [15,] 0.3727186 0.3364872 0.2997004 0.26338421 0.22842981 0.19555457
#>  [16,] 0.3603245 0.3224212 0.2846182 0.24790906 0.21311373 0.18085341
#>  [17,] 0.3444547 0.3053811 0.2670889 0.23050469 0.19634988 0.16513116
#>  [18,] 0.3261781 0.2864056 0.2480932 0.21207192 0.17894516 0.14909347
#>  [19,] 0.3065906 0.2665228 0.2285704 0.19344789 0.16162798 0.13335963
#>  [20,] 0.2867278 0.2466752 0.2093568 0.17535707 0.14501099 0.11843553
#>  [21,] 0.2674960 0.2276643 0.1911439 0.15838072 0.12957054 0.10470148
#>  [22,] 0.2496262 0.2101176 0.1744555 0.14294407 0.11564175 0.09241318
#>  [23,] 0.2336505 0.1944753 0.1596440 0.12931941 0.10342657 0.08171332
#>  [24,] 0.2199001 0.1809960 0.1469020 0.11764168 0.09301195 0.07265080
#>  [25,] 0.2085202 0.1697771 0.1362854 0.10793307 0.08439467 0.06520486
#>  [26,] 0.1994991 0.1607847 0.1277439 0.10013314 0.07750987 0.05931145
#>  [27,] 0.1927052 0.1538906 0.1211564 0.09413124 0.07226058 0.05488965
#>  [28,] 0.1879287 0.1489111 0.1163662 0.08979861 0.06854627 0.05186670
#>  [29,] 0.1849236 0.1456451 0.1132152 0.08701834 0.06628875 0.05020019
#>  [30,] 0.1834484 0.1439093 0.1115746 0.08571150 0.06545443 0.04989686
#>  [31,] 0.1833014 0.1435691 0.1113705 0.08585875 0.06607207 0.05102700
#>  [32,] 0.1843508 0.1445631 0.1126042 0.08751645 0.06824548 0.05373430
#>  [33,] 0.1865580 0.1469220 0.1153665 0.09082713 0.07216078 0.05824035
#>  [34,] 0.1899942 0.1507797 0.1198452 0.09602380 0.07808782 0.06484375
#>  [35,] 0.1948492 0.1563786 0.1263266 0.10342810 0.08637564 0.07391322
#>  [36,] 0.2014331 0.1640678 0.1351900 0.11344228 0.09744191 0.08587492
#>  [37,] 0.2101724 0.1742950 0.1468974 0.12653533 0.11175669 0.10119414
#>  [38,] 0.2215979 0.1875925 0.1619759 0.14322395 0.12982111 0.12035220
#>  [39,] 0.2363296 0.2045585 0.1809974 0.16404935 0.15214238 0.14381969
#>  [40,] 0.2550549 0.2258350 0.2045542 0.18955148 0.17920647 0.17202810
#>  [41,] 0.2785060 0.2520828 0.2332335 0.22024264 0.21145097 0.20534197
#>  [42,] 0.3074348 0.2839570 0.2675925 0.25658262 0.24924029 0.24403437
#>  [43,] 0.3425881 0.3220839 0.3081366 0.29895788 0.29284609 0.28826853
#>  [44,] 0.3846856 0.3670409 0.3553023 0.34766711 0.34243521 0.33808813
#>  [45,] 0.4344017 0.4193427 0.4094468 0.40291495 0.39806731 0.39341846
#>  [46,] 0.4923515 0.4794335 0.4708463 0.46481543 0.45970335 0.45407971
#>  [47,] 0.5590847 0.5476866 0.5397024 0.53340546 0.52722552 0.51981260
#>  [48,] 0.6350835 0.6244122 0.6161578 0.60866794 0.60046754 0.59031537
#>  [49,] 0.7207687 0.7098708 0.7003187 0.69056279 0.67925368 0.66528976
#>  [50,] 0.8165093 0.8042923 0.7922827 0.77906344 0.76344314 0.74449269
#>  [51,] 0.9226355 0.9078980 0.8921691 0.87419526 0.85297622 0.82778912
#>  [52,] 1.0394527 1.0209217 1.0001480 0.97607201 0.94791741 0.91520139
#>  [53,] 1.1672542 1.1436287 1.1164648 1.08492596 1.04849115 1.00694971
#>  [54,] 1.3063285 1.2763269 1.2414560 1.20112793 1.15510548 1.10347946
#>  [55,] 1.4569607 1.4193703 1.3755536 1.32519342 1.26836014 1.20547104
#>  [56,] 1.6194247 1.5731498 1.5192758 1.45777261 1.38903621 1.31382964
#>  [57,] 1.7939653 1.7380718 1.6732020 1.59962264 1.51806614 1.42965361
#>  [58,] 1.9807698 1.9145239 1.8379329 1.75156243 1.65648424 1.55418161
#>  [59,] 2.1799302 2.1028289 2.0140364 1.91441167 1.80535954 1.68872068
#>  [60,] 2.3913980 2.3031893 2.2019830 2.08891713 1.96571454 1.83455880
#>  [61,] 2.6149342 2.5156266 2.4020739 2.27567117 2.13843487 1.99286726
#>  [62,] 2.8500607 2.7399205 2.6143687 2.47502833 2.32417610 2.16459927
#>  [63,] 3.0960166 2.9755536 2.8386185 2.68702700 2.52327506 2.35039226
#>  [64,] 3.3517253 3.2216677 3.0742109 2.91132339 2.73567327 2.55048166
#>  [65,] 3.6157796 3.4770386 3.3201342 3.14714524 2.96086001 2.76463412
#>  [66,] 3.8864469 3.7400744 3.5749668 3.39327133 3.19784188 2.99210696
#>  [67,] 4.1616994 4.0088400 3.8368958 3.64804185 3.44514402 3.23163961
#>  [68,] 4.4392697 4.2811108 4.1037656 3.90940177 3.70084575 3.48148024
#>  [69,] 4.7167286 4.5544529 4.3731580 4.17497670 3.96265088 3.73944819
#>  [70,] 4.9915822 4.8263244 4.6424959 4.44217719 4.22798877 4.00302932
#>  [71,] 5.2613776 5.0941911 4.9091654 4.70832370 4.49413937 4.26949766
#>  [72,] 5.5238077 5.3556437 5.1706435 4.97078114 4.75837129 4.53605341
#>  [73,] 5.7768022 5.6085045 5.4246176 5.22708946 5.01807954 4.79996417
#>  [74,] 6.0185916 5.8509090 5.6690836 5.47507496 5.27090771 5.05869444
#>  [75,] 6.2477321 6.0813488 5.9024061 5.71292754 5.51483916 5.31000781
#>  [76,] 6.4630836 6.2986667 6.1233321 5.93923091 5.74824367 5.55202778
#>  [77,] 6.6637368 6.5019977 6.3309473 6.15293735 5.96986956 5.78324641
#>  [78,] 6.8488928 6.6906570 6.5245776 6.35328408 6.17877733 6.00247550
#>  [79,] 7.0177044 6.8639842 6.7036398 6.53965620 6.37421770 6.20874183
#>  [80,] 7.1690997 7.0211584 6.8674576 6.71140885 6.55546519 6.40113595
#>  [81,] 7.3016099 7.1610099 7.0150648 6.86766943 6.72162635 6.57863192
#>  [82,] 7.4132321 7.2818559 7.1450224 7.00714656 6.87144813 6.73990226
#>  [83,] 7.5013567 7.3813915 7.2552837 7.12797688 7.00315647 6.88315676
#>  [84,] 7.5627880 7.4566663 7.3431347 7.22764055 7.11435577 7.00603547
#>  [85,] 7.5938763 7.5041693 7.4052389 7.30297279 7.20201722 7.10558318
#>  [86,] 7.5907699 7.5200344 7.4377995 7.35028993 7.26257577 7.17832632
#>  [87,] 7.5497778 7.5003644 7.4368441 7.36563585 7.29214421 7.22046161
#>  [88,] 7.4678136 7.4416510 7.3986131 7.34513808 7.28683727 7.22815219
#>  [89,] 7.3428715 7.3412491 7.3200201 7.28544444 7.24318130 7.19791004
#>  [90,] 7.1744686 7.1978445 7.1991269 7.18419227 7.15856717 7.12702691
#>  [91,] 6.9639732 7.0118417 7.0355668 7.04044659 7.03168832 7.01400093
#>  [92,]        NA 6.7855905 6.8308360 6.85503336 6.86289493 6.85889502
#>  [93,]        NA        NA        NA 6.63069308 6.65439209 6.66355892
#>  [94,]        NA        NA        NA         NA 6.41021824 6.43165234
#>  [95,]        NA        NA        NA         NA         NA         NA
#>  [96,]        NA        NA        NA         NA         NA         NA
#>  [97,]        NA        NA        NA         NA         NA         NA
#>  [98,]        NA        NA        NA         NA         NA         NA
#>  [99,]        NA        NA        NA         NA         NA         NA
#> [100,]        NA        NA        NA         NA         NA         NA
#>             [,29]      [,30]      [,31]      [,32]      [,33]       [,34]
#>   [1,]         NA         NA         NA         NA         NA          NA
#>   [2,]         NA         NA         NA         NA         NA          NA
#>   [3,]         NA         NA         NA         NA         NA          NA
#>   [4,]         NA         NA         NA         NA         NA 0.076066258
#>   [5,]         NA         NA         NA 0.11040497 0.09565634 0.081890217
#>   [6,] 0.17199583 0.15354821 0.13545962 0.11806533 0.10165672 0.086464694
#>   [7,] 0.18389029 0.16320374 0.14307295 0.12388063 0.10594104 0.089487318
#>   [8,] 0.19316795 0.17030332 0.14827042 0.12747728 0.10823966 0.090773986
#>   [9,] 0.19923838 0.17440310 0.15073670 0.12864757 0.10843104 0.090268901
#>  [10,] 0.20174733 0.17528019 0.15035600 0.12735854 0.10654242 0.088039744
#>  [11,] 0.20059711 0.17293923 0.14720848 0.12374133 0.10273493 0.084260630
#>  [12,] 0.19593726 0.16759429 0.14154667 0.11806505 0.09727698 0.079186643
#>  [13,] 0.18813089 0.15963171 0.13375770 0.11070039 0.09051079 0.073124125
#>  [14,] 0.17770388 0.14956087 0.12431754 0.10207872 0.08281689 0.066400667
#>  [15,] 0.16528538 0.13796024 0.11374377 0.09265176 0.07458061 0.059338029
#>  [16,] 0.15154733 0.12542536 0.10255189 0.08285598 0.06616383 0.052230272
#>  [17,] 0.13714965 0.11252362 0.09121918 0.07308452 0.05788383 0.045328324
#>  [18,] 0.12269553 0.09975936 0.08015837 0.06366803 0.04999992 0.038831264
#>  [19,] 0.10869965 0.08755083 0.06970178 0.05486457 0.04270782 0.032883864
#>  [20,] 0.09556985 0.07621890 0.06009550 0.04685784 0.03614066 0.027579406
#>  [21,] 0.08360157 0.06598641 0.05150222 0.03976226 0.03037533 0.022966556
#>  [22,] 0.07298303 0.05698618 0.04401090 0.03363328 0.02544270 0.019059027
#>  [23,] 0.06380886 0.04927552 0.03765115 0.02848109 0.02134029 0.015846873
#>  [24,] 0.05609943 0.04285481 0.03241058 0.02428631 0.01804609 0.013308478
#>  [25,] 0.04982351 0.03768820 0.02825332 0.02101625 0.01553260 0.011422533
#>  [26,] 0.04492208 0.03372482 0.02513850 0.01864089 0.01378048 0.010179492
#>  [27,] 0.04133169 0.03091904 0.02303777 0.01714775 0.01279110 0.009592164
#>  [28,] 0.03900606 0.02924907 0.02195109 0.01655526 0.01259783 0.009705142
#>  [29,] 0.03793508 0.02873296 0.02192017 0.01692409 0.01327546 0.010602755
#>  [30,] 0.03816038 0.02944158 0.02303929 0.01836602 0.01494764 0.012415160
#>  [31,] 0.03978710 0.03150808 0.02546276 0.02104993 0.01779152 0.015322038
#>  [32,] 0.04299116 0.03513311 0.02940861 0.02520417 0.02203918 0.019553291
#>  [33,] 0.04802173 0.04058553 0.03515787 0.03111479 0.02797515 0.025386040
#>  [34,] 0.05519816 0.04819784 0.04304882 0.03911898 0.03592925 0.033137294
#>  [35,] 0.06490142 0.05835608 0.05346581 0.04959321 0.04626452 0.043151810
#>  [36,] 0.07755956 0.07148400 0.06682260 0.06293604 0.05935981 0.055785012
#>  [37,] 0.09362782 0.08802195 0.08354034 0.07954578 0.07558760 0.071381273
#>  [38,] 0.11356396 0.10840109 0.10402123 0.09979397 0.09528777 0.090248480
#>  [39,] 0.13780030 0.13301461 0.12861932 0.12399628 0.11873905 0.112630419
#>  [40,] 0.16671443 0.16218792 0.15761060 0.15238294 0.14613021 0.138679147
#>  [41,] 0.20060101 0.19615048 0.19116516 0.18507150 0.17753379 0.168430016
#>  [42,] 0.23964772 0.23501220 0.22932436 0.22204502 0.21288545 0.201782321
#>  [43,] 0.28391804 0.27874760 0.27198621 0.26313874 0.25197193 0.238488549
#>  [44,] 0.33334379 0.32719033 0.31890184 0.30803810 0.29443042 0.278154866
#>  [45,] 0.38772951 0.38004043 0.36968499 0.35629018 0.33976140 0.320254813
#>  [46,] 0.44676997 0.43688531 0.42383598 0.40732967 0.38735588 0.364157170
#>  [47,] 0.51008086 0.49723472 0.48077977 0.46051923 0.43653700 0.409167714
#>  [48,] 0.57724141 0.56056801 0.53991679 0.51520252 0.48661406 0.454583227
#>  [49,] 0.64784657 0.62639111 0.60068353 0.57076702 0.53694630 0.499754803
#>  [50,] 0.72156467 0.69429921 0.66261864 0.62671234 0.58701185 0.544156326
#>  [51,] 0.79819622 0.76404007 0.72542968 0.68271884 0.63647710 0.587453163
#>  [52,] 0.87772831 0.83557263 0.78905465 0.73871105 0.68526069 0.629565685
#>  [53,] 0.96037944 0.90911526 0.85371289 0.79491014 0.73358668 0.670722279
#>  [54,] 1.04662988 0.98517875 0.91994004 0.85187043 0.78202196 0.711496988
#>  [55,] 1.13723334 1.06457967 0.98860306 0.91049572 0.83149373 0.752827895
#>  [56,] 1.23320715 1.14843140 1.06089228 0.97203273 0.88328436 0.796013544
#>  [57,] 1.33579975 1.23811137 1.13828927 1.03804020 0.93900242 0.842686200
#>  [58,] 1.44643565 1.33520509 1.22251101 1.11033425 1.00053012 0.894762247
#>  [59,] 1.56664006 1.44142888 1.31543229 1.19091199 1.06994932 0.954371536
#>  [60,] 1.69794704 1.55853538 1.41899037 1.28185691 1.14944932 1.023768875
#>  [61,] 1.84179636 1.68820686 1.53507677 1.38523124 1.24122134 1.105232032
#>  [62,] 1.99942570 1.83194306 1.66542283 1.50296108 1.34734522 1.200951590
#>  [63,] 2.17176560 1.99095075 1.81148587 1.63672134 1.46967493 1.312918684
#>  [64,] 2.35934515 2.16604287 1.97434381 1.78782767 1.60972975 1.442817049
#>  [65,] 2.56221612 2.35755515 2.15460569 1.95714267 1.76859793 1.591925925
#>  [66,] 2.77990290 2.56528717 2.35234517 2.14500333 1.94685961 1.761040053
#>  [67,] 3.01138387 2.78847401 2.56706311 2.35117551 2.14453462 1.950412313
#>  [68,] 3.25510806 3.02579247 2.79768335 2.57483987 2.36105958 2.159723357
#>  [69,] 3.50904811 3.27540330 3.04258367 2.81461155 2.59529681 2.388080885
#>  [70,] 3.77078731 3.53502804 3.29966104 3.06859320 2.84557516 2.634049002
#>  [71,] 4.03763489 3.80205535 3.56642690 3.33445781 3.10976000 2.895705491
#>  [72,] 4.30676042 4.07366844 3.84012501 3.60955498 3.38534649 3.170721981
#>  [73,] 4.57533470 4.34698205 4.11786110 3.89103061 3.66956764 3.456459264
#>  [74,] 4.84066273 4.61917498 4.39673147 4.17594834 3.95950599 3.750067652
#>  [75,] 5.10029342 4.88760356 4.67393622 4.46139908 4.25219648 4.048580922
#>  [76,] 5.35209168 5.14988150 4.94686338 4.74458563 4.54470815 4.348992230
#>  [77,] 5.59426159 5.40391497 5.21313241 5.02287109 4.83419393 4.648301971
#>  [78,] 5.82531448 5.64788569 5.47058981 5.29378385 5.11790140 4.943530886
#>  [79,] 6.04398205 5.88018156 5.71725566 5.55497742 5.39314288 5.231696740
#>  [80,] 6.24908277 6.09928160 5.95122676 5.80415029 5.65722937 5.509759156
#>  [81,] 6.43935735 6.30360975 6.17054988 6.03893826 5.90738027 5.774543862
#>  [82,] 6.61329594 6.49137878 6.37308496 6.25679794 6.14062663 6.022663693
#>  [83,] 6.76898473 6.66045042 6.55638314 6.45490515 6.35373057 6.250457965
#>  [84,] 6.90400078 6.80823950 6.71760599 6.63009321 6.54314471 6.453973196
#>  [85,] 7.01538215 6.93168806 6.85351055 6.77885438 6.70503351 6.629005801
#>  [86,] 7.09969369 7.02732888 6.96051872 6.89742160 6.83537218 6.771221036
#>  [87,] 7.15319858 7.09144848 7.03487982 6.98193806 6.93012919 6.876352583
#>  [88,] 7.17213245 7.12034642 7.07292294 7.02870995 6.98552612 6.940474847
#>  [89,] 7.15306113 7.11067338 7.07138142 7.03452433 6.99835563 6.960327013
#>  [90,] 7.09328789 7.05981580 7.02775866 6.99700127 6.96632600 6.933656155
#>  [91,] 6.99126145 6.96628210 6.94069251 6.91493898 6.88839134 6.859538097
#>  [92,] 6.84692603 6.83003606 6.81026747 6.78860384 6.76502138 6.738630747
#>  [93,] 6.66195006 6.65271882 6.63822094 6.61991570 6.59836419 6.573315915
#>  [94,] 6.43977393 6.43770425 6.42799287 6.41248270 6.39226093 6.367692335
#>  [95,] 6.18543115 6.18994416 6.18457912 6.17145019 6.15208182 6.127394156
#>  [96,]         NA         NA         NA 5.90314604 5.88436954 5.859225171
#>  [97,]         NA         NA         NA         NA         NA 5.570619291
#>  [98,]         NA         NA         NA         NA         NA          NA
#>  [99,]         NA         NA         NA         NA         NA          NA
#> [100,]         NA         NA         NA         NA         NA          NA
#>              [,35]       [,36]       [,37]       [,38]       [,39]       [,40]
#>   [1,]          NA          NA          NA          NA          NA          NA
#>   [2,]          NA          NA          NA          NA          NA          NA
#>   [3,]          NA          NA 0.041971392 0.034681721 0.028326460 0.022868918
#>   [4,] 0.064733452 0.054441122 0.045245898 0.037161893 0.030165511 0.024202294
#>   [5,] 0.069266126 0.057887384 0.047801773 0.039006602 0.031456696 0.025073933
#>   [6,] 0.072651366 0.060309101 0.049465336 0.040091470 0.032114085 0.025426975
#>   [7,] 0.074668032 0.061551083 0.050133091 0.040352092 0.032101706 0.025245227
#>   [8,] 0.075199611 0.061548060 0.049776859 0.039785678 0.031432897 0.024551153
#>   [9,] 0.074237854 0.060323899 0.048440175 0.038445879 0.030164485 0.023400025
#>  [10,] 0.071874486 0.057981516 0.046227644 0.036432434 0.028387249 0.021871509
#>  [11,] 0.068283702 0.054686072 0.043289558 0.033877622 0.026214371 0.020060080
#>  [12,] 0.063698859 0.050644389 0.039804286 0.030931598 0.023769511 0.018065544
#>  [13,] 0.058386883 0.046083511 0.035960747 0.027748382 0.021175860 0.015984661
#>  [14,] 0.052623573 0.041230853 0.031942820 0.024473901 0.018547165 0.013904561
#>  [15,] 0.046672220 0.036297735 0.027916974 0.021236924 0.015981264 0.011898275
#>  [16,] 0.040767155 0.031467353 0.024023744 0.018143250 0.013556301 0.010022407
#>  [17,] 0.035102909 0.026887516 0.020373167 0.015273075 0.011329439 0.008316736
#>  [18,] 0.029828983 0.022667940 0.017043806 0.012681164 0.009337704 0.006805408
#>  [19,] 0.025049610 0.018881444 0.014084783 0.010399255 0.007600468 0.005499287
#>  [20,] 0.020827594 0.015568218 0.011520056 0.008440089 0.006123057 0.004399081
#>  [21,] 0.017191142 0.012742245 0.009354214 0.006802460 0.004901046 0.003498901
#>  [22,] 0.014142656 0.010399062 0.007579149 0.005476826 0.003924876 0.002789991
#>  [23,] 0.011668580 0.008524164 0.006181098 0.004451107 0.003184553 0.002264483
#>  [24,] 0.009749608 0.007101557 0.005147704 0.003716443 0.002674287 0.001919093
#>  [25,] 0.008370747 0.006122115 0.004474886 0.003272783 0.002397001 0.001758723
#>  [26,] 0.007530888 0.005591519 0.004173373 0.003134233 0.002368676 0.001799970
#>  [27,] 0.007251659 0.005537612 0.004274797 0.003334072 0.002622466 0.002074490
#>  [28,] 0.007585313 0.006016996 0.004837190 0.003929333 0.003212501 0.002632131
#>  [29,] 0.008621396 0.007120612 0.005949661 0.005004712 0.004217149 0.003543659
#>  [30,] 0.010491792 0.008977938 0.007735889 0.006675483 0.005741449 0.004902778
#>  [31,] 0.013373640 0.011759290 0.010355952 0.009088957 0.007918283 0.006827083
#>  [32,] 0.017489506 0.015675638 0.014005916 0.012423952 0.010907802 0.009457491
#>  [33,] 0.023104115 0.020975259 0.018914554 0.016887680 0.014894565 0.012955682
#>  [34,] 0.030517036 0.027936638 0.025336627 0.022709544 0.020081922 0.017499125
#>  [35,] 0.040050836 0.036857162 0.033542322 0.030131451 0.026683314 0.023273395
#>  [36,] 0.052034590 0.048037509 0.043802736 0.039394567 0.034910393 0.030461715
#>  [37,] 0.066783045 0.061762008 0.056371692 0.050722772 0.044958220 0.039231933
#>  [38,] 0.084572339 0.078275848 0.071464699 0.064303546 0.056988202 0.049721549
#>  [39,] 0.105613751 0.097760528 0.089236361 0.080267526 0.071109881 0.062021745
#>  [40,] 0.130027591 0.120309552 0.109758100 0.098668403 0.087363081 0.076161803
#>  [41,] 0.157819775 0.145906773 0.132998432 0.119465226 0.105702288 0.092095534
#>  [42,] 0.188863932 0.174410074 0.158808282 0.142509392 0.125985298 0.109691547
#>  [43,] 0.222891895 0.205543049 0.186913819 0.167538569 0.147968182 0.128729182
#>  [44,] 0.259495073 0.238897052 0.216918991 0.194179566 0.171308355 0.148901706
#>  [45,] 0.298138569 0.273945341 0.248319358 0.221961603 0.195577105 0.169827976
#>  [46,] 0.338188948 0.310070154 0.280528003 0.250340693 0.220282210 0.191073166
#>  [47,] 0.378955339 0.346602414 0.312913237 0.278734896 0.244900456 0.212178419
#>  [48,] 0.419742309 0.382872574 0.344846708 0.306569194 0.268918950 0.232698444
#>  [49,] 0.459911641 0.418269909 0.375759441 0.333327713 0.291883193 0.252245313
#>  [50,] 0.498949078 0.452306528 0.405202337 0.358610161 0.313449113 0.270535948
#>  [51,] 0.536531286 0.484681655 0.432907021 0.382188702 0.333435643 0.287440268
#>  [52,] 0.572587884 0.515341324 0.458842529 0.404061140 0.351874092 0.303026633
#>  [53,] 0.607353461 0.544528696 0.483263353 0.424496280 0.369050556 0.317601149
#>  [54,] 0.641404926 0.572820611 0.506744769 0.444067680 0.385537833 0.331737600
#>  [55,] 0.675680470 0.601146838 0.530202077 0.463672614 0.402213879 0.346295200
#>  [56,] 0.711477550 0.630789525 0.554891377 0.484533970 0.420264589 0.362422002
#>  [57,] 0.750428680 0.663361655 0.582390650 0.508183811 0.441169585 0.381542592
#>  [58,] 0.794455267 0.700764606 0.614561137 0.536428443 0.466670694 0.405329579
#>  [59,] 0.845701098 0.745126240 0.653490183 0.571295929 0.498723814 0.435659325
#>  [60,] 0.906448405 0.798722131 0.701417869 0.614968037 0.539435839 0.474553305
#>  [61,] 0.979020532 0.863883576 0.760650692 0.669699556 0.590989254 0.524107401
#>  [62,] 1.065676108 0.942896915 0.833466420 0.737728704 0.655557803 0.586412257
#>  [63,] 1.168500332 1.037899286 0.922014853 0.821183041 0.735217336 0.663468585
#>  [64,] 1.289299346 1.150776389 1.028219680 0.921985725 0.831856452 0.757101867
#>  [65,] 1.429503817 1.283067987 1.153686794 1.041767228 0.947091835 0.868881262
#>  [66,] 1.590087623 1.435886690 1.299624358 1.181787555 1.082193224 1.000047593
#>  [67,] 1.771506956 1.609855103 1.466779454 1.342873655 1.238022561 1.151454952
#>  [68,] 1.973664084 1.805065451 1.655395310 1.525375880 1.414991139 1.323529724
#>  [69,] 2.195898488 2.021064406 1.865191790 1.729146147 1.613037340 1.516249587
#>  [70,] 2.437006092 2.256863981 2.095370094 1.953538750 1.831625869 1.729143361
#>  [71,] 2.695284853 2.510977096 2.344640467 2.197432701 2.069767369 1.961310501
#>  [72,] 2.968602338 2.781473933 2.611269351 2.459272211 2.326055052 2.211456782
#>  [73,] 3.254478311 3.066052703 2.893140060 2.737119633 2.598712725 2.477940462
#>  [74,] 3.550173127 3.362116373 3.187819047 3.028713274 2.885646754 2.758821379
#>  [75,] 3.852771332 3.666845512 3.492618554 3.331521271 3.184493320 3.051904315
#>  [76,] 4.159249726 3.977257298 3.804646298 3.642782634 3.492652337 3.354767944
#>  [77,] 4.466520553 4.290242035 4.120834176 3.959527902 3.807300701 3.664772138
#>  [78,] 4.771443650 4.602571582 4.437940923 4.278574804 4.125380600 3.979039388
#>  [79,] 5.070806163 4.910878721 4.752528194 4.596498794 4.443563026 4.294410673
#>  [80,] 5.361274475 5.211612299 5.060915238 4.909583988 4.758192346 4.607381800
#>  [81,] 5.639329414 5.500979282 5.359123487 5.213766123 5.065223874 4.914032445
#>  [82,] 5.901201724 5.774890561 5.642827996 5.504584717 5.360171954 5.209965790
#>  [83,] 6.142828840 6.028931244 5.907336434 5.777165338 5.638089873 5.490280570
#>  [84,] 6.359855192 6.258377231 6.147617259 6.026253753 5.893603761 5.749598318
#>  [85,] 6.547695690 6.458277016 6.358395714 6.246320623 6.121019548 5.982165614
#>  [86,] 6.701675445 6.623610858 6.534329191 6.431748163 6.314514710 6.182043799
#>  [87,] 6.817248607 6.749528942 6.670262719 6.577099075 6.468415168 6.343387175
#>  [88,] 6.890286668 6.831657294 6.761552078 6.677454472 6.577543863 6.460796575
#>  [89,] 6.917413425 6.866446868 6.804428389 6.728793463 6.637612994 6.529720291
#>  [90,] 6.896352300 6.851529701 6.796366355 6.728375091 6.645619581 6.546861542
#>  [91,] 6.826243719 6.786038478 6.736410909 6.675075866 6.600196282 6.510543505
#>  [92,] 6.707887387 6.670843784 6.625415607 6.569634986 6.501868308 6.420981643
#>  [93,] 6.543867044 6.508667456 6.466151226 6.414765268 6.353173591 6.280419432
#>  [94,] 6.338523578 6.304040141 6.263254140 6.215099969 6.158616357 6.093097012
#>  [95,] 6.097755038 6.063085264 6.022999403 5.976962311 5.924441820 5.865040576
#>  [96,] 5.828638327 5.793128320 5.752901059 5.707962918 5.658238983 5.603680185
#>  [97,] 5.538886226 5.502148638 5.461160074 5.416448343 5.368396671 5.317322119
#>  [98,]          NA          NA 5.155997718 5.110839998 5.063453212 5.014516592
#>  [99,]          NA          NA          NA          NA          NA          NA
#> [100,]          NA          NA          NA          NA          NA          NA
#>              [,41]        [,42]        [,43]        [,44]        [,45]
#>   [1,]          NA           NA           NA           NA           NA
#>   [2,] 0.016993419 0.0134874093 0.0105843270 0.0082133738 0.0063029763
#>   [3,] 0.018251141 0.0144000458 0.0112334141 0.0086652798 0.0066104030
#>   [4,] 0.019194721 0.0150500546 0.0116675652 0.0089446824 0.0067818715
#>   [5,] 0.019757132 0.0153913769 0.0118561666 0.0090320325 0.0068055241
#>   [6,] 0.019902794 0.0154034703 0.0117888844 0.0089235917 0.0066816113
#>   [7,] 0.019628538 0.0150911200 0.0114748100 0.0086302570 0.0064212216
#>   [8,] 0.018960907 0.0144815126 0.0109396088 0.0081749605 0.0060440207
#>   [9,] 0.017950677 0.0136193545 0.0102213352 0.0075891925 0.0055754376
#>  [10,] 0.016665681 0.0125609271 0.0093656277 0.0069092026 0.0050437227
#>  [11,] 0.015183052 0.0113679395 0.0084209379 0.0061723692 0.0044772347
#>  [12,] 0.013581838 0.0101018971 0.0074343173 0.0054141058 0.0039022113
#>  [13,] 0.011936730 0.0088194958 0.0064481061 0.0046655309 0.0033411667
#>  [14,] 0.010313342 0.0075693254 0.0054976920 0.0039519910 0.0028119522
#>  [15,] 0.008765228 0.0063899557 0.0046103481 0.0032924075 0.0023274353
#>  [16,] 0.007332568 0.0053093091 0.0038050381 0.0026993379 0.0018956944
#>  [17,] 0.006042323 0.0043451139 0.0030930051 0.0021795922 0.0015206006
#>  [18,] 0.004909537 0.0035061770 0.0024789304 0.0017352369 0.0012026540
#>  [19,] 0.003939454 0.0027942100 0.0019624566 0.0013648304 0.0009399616
#>  [20,] 0.003130139 0.0022059763 0.0015399040 0.0010647665 0.0007292692
#>  [21,] 0.002475366 0.0017355814 0.0012060585 0.0008306461 0.0005669957
#>  [22,] 0.001967583 0.0013767953 0.0009559598 0.0006586337 0.0004502476
#>  [23,] 0.001600869 0.0011253513 0.0007866660 0.0005467947 0.0003778198
#>  [24,] 0.001373844 0.0009812126 0.0006990003 0.0004964274 0.0003511994
#>  [25,] 0.001292528 0.0009508190 0.0006993015 0.0005134132 0.0003755982
#>  [26,] 0.001373149 0.0010493233 0.0008011893 0.0006095991 0.0004610231
#>  [27,] 0.001644882 0.0013027973 0.0010273308 0.0008041983 0.0006233775
#>  [28,] 0.002152417 0.0017503336 0.0014111421 0.0011251570 0.0008855464
#>  [29,] 0.002958220 0.0024459029 0.0019983068 0.0016103833 0.0012783825
#>  [30,] 0.004144213 0.0034597450 0.0028479196 0.0023086818 0.0018414617
#>  [31,] 0.005812550 0.0048790062 0.0040330113 0.0032801858 0.0026234402
#>  [32,] 0.008085091 0.0068072798 0.0056401641 0.0045960486 0.0036818158
#>  [33,] 0.011101169 0.0093626977 0.0077679184 0.0063371426 0.0050818898
#>  [34,] 0.015013270 0.0126742537 0.0105237039 0.0085915467 0.0068947494
#>  [35,] 0.019980379 0.0168761427 0.0140191103 0.0114506684 0.0091941470
#>  [36,] 0.026158925 0.0221000621 0.0183634575 0.0150039678 0.0120522499
#>  [37,] 0.033691528 0.0284656505 0.0236558112 0.0193324091 0.0155343667
#>  [38,] 0.042694065 0.0360695107 0.0299758282 0.0245009601 0.0196929155
#>  [39,] 0.053241920 0.0449735600 0.0373740603 0.0305506701 0.0245610760
#>  [40,] 0.065356591 0.0551937288 0.0458625899 0.0374910603 0.0301467368
#>  [41,] 0.078994109 0.0666902574 0.0554070632 0.0452937292 0.0364274939
#>  [42,] 0.094036862 0.0793609761 0.0659213097 0.0538881813 0.0433475514
#>  [43,] 0.110290424 0.0930389594 0.0772657480 0.0631609074 0.0508173966
#>  [44,] 0.127486812 0.1074958045 0.0892506660 0.0729586585 0.0587170657
#>  [45,] 0.145295241 0.1224514874 0.1016452200 0.0830966581 0.0669036565
#>  [46,] 0.163340937 0.1375913056 0.1141926257 0.0933721980 0.0752235044
#>  [47,] 0.181231897 0.1525898666 0.1266315491 0.1035836664 0.0835291128
#>  [48,] 0.198592815 0.1671414573 0.1387231696 0.1135546080 0.0917005470
#>  [49,] 0.215104610 0.1809955039 0.1502828422 0.1231619387 0.0996705861
#>  [50,] 0.230547422 0.1939952524 0.1612147656 0.1323669694 0.1074525098
#>  [51,] 0.244844373 0.2061173262 0.1715476218 0.1412474844 0.1151690037
#>  [52,] 0.258103098 0.2175094972 0.1814688299 0.1500287833 0.1230803334
#>  [53,] 0.270651939 0.2285238599 0.1913548699 0.1591113827 0.1316096796
#>  [54,] 0.283067822 0.2397426493 0.2017951158 0.1690929789 0.1413633831
#>  [55,] 0.296193148 0.2519941787 0.2136067559 0.1807823389 0.1531438258
#>  [56,] 0.311139587 0.2663567864 0.2278386962 0.1952029976 0.1679528102
#>  [57,] 0.329277320 0.2841492536 0.2457628074 0.2135850313 0.1869836072
#>  [58,] 0.352209059 0.3069068542 0.2688515099 0.2373437279 0.2116003393
#>  [59,] 0.381729060 0.3363430096 0.2987414462 0.2680447064 0.2433040636
#>  [60,] 0.419768231 0.3742974152 0.3371838836 0.3073559210 0.2836858101
#>  [61,] 0.468327392 0.4226724407 0.3859834513 0.3569879910 0.3343678770
#>  [62,] 0.529401573 0.4833605484 0.4469278299 0.4186253800 0.3969358374
#>  [63,] 0.604899100 0.5581663553 0.5217119735 0.4938520034 0.4728648636
#>  [64,] 0.696559813 0.6487277011 0.6118612824 0.5840757810 0.5634450127
#>  [65,] 0.805877242 0.7564405922 0.7186587330 0.6904573296 0.6697108854
#>  [66,] 0.934029620 0.8823930522 0.8430811918 0.8138482732 0.7923814263
#>  [67,] 1.081824369 1.0273126353 0.9857498878 0.9547444224 0.9318154317
#>  [68,] 1.249659895 1.1915315745 1.1468992068 1.1132582405 1.0879874899
#>  [69,] 1.437507256 1.3749722043 1.3263665750 1.2891135483 1.2604875465
#>  [70,] 1.644912556 1.5771534647 1.5236042581 1.4816633689 1.4485451263
#>  [71,] 1.871018723 1.7972170519 1.7377115347 1.6899293027 1.6510765918
#>  [72,] 2.114603049 2.0339693408 1.9674831251 1.9126580801 1.8667508948
#>  [73,] 2.374124556 2.2859328344 2.2114672476 2.1483882731 2.0940664277
#>  [74,] 2.647773385 2.5513989329 2.4680246037 2.3955179119 2.3314291586
#>  [75,] 2.933513279 2.8284726569 2.7353783397 2.6523623730 2.5772206752
#>  [76,] 3.229108247 3.1150999607 3.0116449795 2.9171917442 2.8298444589
#>  [77,] 3.532125975 3.4090697518 3.2948377861 3.1882382741 3.0877399959
#>  [78,] 3.839913605 3.7079858516 3.5828371461 3.4636676399 3.3493574020
#>  [79,] 4.149546131 4.0092088330 3.8733273504 3.7415125895 3.6130900777
#>  [80,] 4.457753475 4.3097736123 4.1637052152 4.0195737185 3.8771692183
#>  [81,] 4.760838637 4.6062951770 4.4509727053 4.2952990799 4.1395311644
#>  [82,] 5.054605141 4.8948809140 4.7316320954 4.5656610337 4.3976756418
#>  [83,] 5.334316164 5.1710724496 5.0016070355 4.8270540158 4.6485387091
#>  [84,] 5.594708906 5.4298414597 5.2562148816 5.0752394507 4.8884073945
#>  [85,] 5.830085044 5.6656615029 5.4902137304 5.3053627050 5.1129023866
#>  [86,] 6.034490857 5.8726710152 5.6979411218 5.5120610975 5.3170499862
#>  [87,] 6.201989267 6.0449313871 5.8735504873 5.6896715794 5.4954547600
#>  [88,] 6.327011671 6.1767696854 6.0113371808 5.8325327381 5.6425708141
#>  [89,] 6.404762267 6.2631801325 6.1061303395 5.9353601696 5.7530541222
#>  [90,] 6.431634241 6.3002446432 6.1537125688 5.9936596510 5.8221634579
#>  [91,] 6.405588493 6.2855234036 6.1512194404 6.0041318339 5.8461660862
#>  [92,] 6.326443810 6.2183640131 6.0974674928 5.9650179130 5.8226990579
#>  [93,] 6.196033519 6.1000832863 5.9931641439 5.8763393606 5.7510393065
#>  [94,] 6.018197131 5.9339889410 5.8409653571 5.7399962052 5.6322457984
#>  [95,] 5.798594065 5.7252269137 5.6453649468 5.5597055253 5.4691529757
#>  [96,] 5.544346875 5.4804604855 5.4124196129 5.3407814313 5.2662133742
#>  [97,] 5.263539984 5.2074060295 5.1493322575 5.0897758639 5.0292046804
#>  [98,] 4.964614243 4.9142641666 4.8639297858 4.8140127876 4.7648292297
#>  [99,] 4.655707160 4.6090936463 4.5640793424 4.5210554903 4.4802405648
#> [100,]          NA           NA           NA           NA           NA
#>               [,46]        [,47]        [,48]        [,49]        [,50]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,] 0.0047838929 0.0035915130 0.0026673738 1.959982e-03 1.425062e-03
#>   [3,] 0.0049877077 0.0037226799 0.0027488191 2.008289e-03 1.451943e-03
#>   [4,] 0.0050861777 0.0037735293 0.0027699643 2.011990e-03 1.446295e-03
#>   [5,] 0.0050726158 0.0037407158 0.0027295204 1.970978e-03 1.408623e-03
#>   [6,] 0.0049494522 0.0036276505 0.0026311292 1.888694e-03 1.341949e-03
#>   [7,] 0.0047270103 0.0034433996 0.0024824196 1.771343e-03 1.251184e-03
#>   [8,] 0.0044216108 0.0032011416 0.0022937829 1.626949e-03 1.142403e-03
#>   [9,] 0.0040533473 0.0029164442 0.0020770637 1.464372e-03 1.022130e-03
#>  [10,] 0.0036438496 0.0026055952 0.0018443349 1.292427e-03 8.967084e-04
#>  [11,] 0.0032142933 0.0022841657 0.0016068777 1.119170e-03 7.718098e-04
#>  [12,] 0.0027838225 0.0019659165 0.0013744387 9.514037e-04 6.521152e-04
#>  [13,] 0.0023684739 0.0016620938 0.0011547823 7.944050e-04 5.411524e-04
#>  [14,] 0.0019806063 0.0013811041 0.0009535221 6.518504e-04 4.412792e-04
#>  [15,] 0.0016287849 0.0011285168 0.0007741854 5.259058e-04 3.537768e-04
#>  [16,] 0.0013180313 0.0009073211 0.0006184499 4.174317e-04 2.790181e-04
#>  [17,] 0.0010503362 0.0007183580 0.0004864941 3.262588e-04 2.166796e-04
#>  [18,] 0.0008253363 0.0005608518 0.0003774063 2.514951e-04 1.659680e-04
#>  [19,] 0.0006410701 0.0004329846 0.0002896112 1.918388e-04 1.258452e-04
#>  [20,] 0.0004947565 0.0003324722 0.0002212907 1.458789e-04 9.523953e-05
#>  [21,] 0.0003835622 0.0002571255 0.0001707862 1.123805e-04 7.324554e-05
#>  [22,] 0.0003053500 0.0002053930 0.0001369886 9.055968e-05 5.931426e-05
#>  [23,] 0.0002594170 0.0001769004 0.0001197246 8.035786e-05 5.344551e-05
#>  [24,] 0.0002472440 0.0001730013 0.0001201589 8.273024e-05 5.639218e-05
#>  [25,] 0.0002732748 0.0001973604 0.0001412242 9.995941e-05 6.988593e-05
#>  [26,] 0.0003457386 0.0002565767 0.0001880874 1.360005e-04 9.688935e-05
#>  [27,] 0.0004775042 0.0003608398 0.0002686487 1.968543e-04 1.418717e-04
#>  [28,] 0.0006869341 0.0005245924 0.0003940480 2.909512e-04 2.110963e-04
#>  [29,] 0.0009986651 0.0007671426 0.0005791401 4.295139e-04 3.128950e-04
#>  [30,] 0.0014442146 0.0011131441 0.0008428707 6.268506e-04 4.578944e-04
#>  [31,] 0.0020622741 0.0015928373 0.0012084734 9.005143e-04 6.591460e-04
#>  [32,] 0.0028985327 0.0022419252 0.0017033887 1.271257e-03 9.321070e-04
#>  [33,] 0.0040048675 0.0031009567 0.0023588072 1.762701e-03 1.294415e-03
#>  [34,] 0.0054377558 0.0042141041 0.0032087481 2.400664e-03 1.765408e-03
#>  [35,] 0.0072558116 0.0056272562 0.0042886167 3.212092e-03 2.365360e-03
#>  [36,] 0.0095164262 0.0073854161 0.0056332299 4.223598e-03 3.114428e-03
#>  [37,] 0.0122716009 0.0095294737 0.0072743720 5.459656e-03 4.031360e-03
#>  [38,] 0.0155631915 0.0120925349 0.0092380273 6.940574e-03 5.132056e-03
#>  [39,] 0.0194179267 0.0150961033 0.0115415296 8.680429e-03 6.428136e-03
#>  [40,] 0.0238427084 0.0185465294 0.0141909705 1.068526e-02 7.925759e-03
#>  [41,] 0.0288208197 0.0224322492 0.0171792941 1.295186e-02 9.624964e-03
#>  [42,] 0.0343097557 0.0267224043 0.0204855742 1.546758e-02 1.151990e-02
#>  [43,] 0.0402414156 0.0313674727 0.0240760046 1.821161e-02 1.360029e-02
#>  [44,] 0.0465253589 0.0363025132 0.0279071258 2.115817e-02 1.585463e-02
#>  [45,] 0.0530557080 0.0414535426 0.0319317507 2.428206e-02 1.827530e-02
#>  [46,] 0.0597220880 0.0467474143 0.0361079393 2.756682e-02 2.086617e-02
#>  [47,] 0.0664247294 0.0521253532 0.0404112002 3.101586e-02 2.365263e-02
#>  [48,] 0.0730935391 0.0575600315 0.0448498689 3.466634e-02 2.669438e-02
#>  [49,] 0.0797105827 0.0630757568 0.0494833421 3.860578e-02 3.010051e-02
#>  [50,] 0.0863350444 0.0687709985 0.0544425272 4.299074e-02 3.404671e-02
#>  [51,] 0.0931293580 0.0748421233 0.0599515273 4.806672e-02 3.879366e-02
#>  [52,] 0.1003848598 0.0816068635 0.0663492301 5.418820e-02 4.470567e-02
#>  [53,] 0.1085450296 0.0895257274 0.0741091356 6.183702e-02 5.226793e-02
#>  [54,] 0.1182241848 0.0992193187 0.0838554711 7.163752e-02 6.210067e-02
#>  [55,] 0.1302194051 0.1114793801 0.0963734469 8.436609e-02 7.496819e-02
#>  [56,] 0.1455135254 0.1272713768 0.1126114479 1.009530e-01 9.178044e-02
#>  [57,] 0.1652672758 0.1477266154 0.1336730857 1.224744e-01 1.135850e-01
#>  [58,] 0.1907990920 0.1741222936 0.1607973971 1.501328e-01 1.415478e-01
#>  [59,] 0.2235517939 0.2078485303 0.1953261076 1.852244e-01 1.769207e-01
#>  [60,] 0.2650462253 0.2503623260 0.2386577798 2.290932e-01 2.209963e-01
#>  [61,] 0.3168230386 0.3031295283 0.2921898241 2.830739e-01 2.750503e-01
#>  [62,] 0.3803750251 0.3675571600 0.3572506804 3.484231e-01 3.402735e-01
#>  [63,] 0.4570736369 0.4449197940 0.4350258797 4.262452e-01 4.176976e-01
#>  [64,] 0.5480944814 0.5362848854 0.5264830099 5.174177e-01 5.081191e-01
#>  [65,] 0.6543474303 0.6424429270 0.6323016463 6.225196e-01 6.120288e-01
#>  [66,] 0.7764174124 0.7638487945 0.7528148939 7.417738e-01 7.295530e-01
#>  [67,] 0.9145218025 0.9005805421 0.8879691340 8.750072e-01 8.604141e-01
#>  [68,] 1.0684894662 1.0523210679 1.0373077625 1.021636e+00 1.003917e+00
#>  [69,] 1.2377649459 1.2183664618 1.1999830843 1.180679e+00 1.158964e+00
#>  [70,] 1.4214390119 1.3976625089 1.3747981350 1.350807e+00 1.324110e+00
#>  [71,] 1.6183040078 1.5888678987 1.5602771716 1.530416e+00 1.497637e+00
#>  [72,] 1.8269293256 1.7904394302 1.7547601618 1.717735e+00 1.677671e+00
#>  [73,] 2.0457492896 2.0007312409 1.9565131360 1.910940e+00 1.862309e+00
#>  [74,] 2.2731530985 2.2180972296 2.1638431778 2.108289e+00 2.049759e+00
#>  [75,] 2.5075647005 2.4409838318 2.3752045535 2.308233e+00 2.238471e+00
#>  [76,] 2.7474999838 2.6679995754 2.5892814877 2.509521e+00 2.427245e+00
#>  [77,] 2.9915897839 2.8979487645 2.8050337633 2.711250e+00 2.615305e+00
#>  [78,] 3.2385601806 3.1298194465 3.0216939335 2.912879e+00 2.802315e+00
#>  [79,] 3.4871663608 3.3627205549 3.2387095467 3.114174e+00 2.988336e+00
#>  [80,] 3.7360827142 3.5957695416 3.4556302046 3.315097e+00 3.173718e+00
#>  [81,] 3.9837591926 3.8279393620 3.6719469711 3.515640e+00 3.358927e+00
#>  [82,] 4.2282613905 4.0578814541 3.8868997589 3.715619e+00 3.544327e+00
#>  [83,] 4.4671180977 4.2837481833 4.0992756852 3.914449e+00 3.729940e+00
#>  [84,] 4.6972039198 4.5030427899 4.3072266822 4.110930e+00 3.915196e+00
#>  [85,] 4.9146847411 4.7125259091 4.5081365822 4.303076e+00 4.098730e+00
#>  [86,] 5.1150494833 4.9082043483 4.6985654972 4.488018e+00 4.278235e+00
#>  [87,] 5.2932426253 5.0854197020 4.8742921970 4.661993e+00 4.450414e+00
#>  [88,] 5.4438990100 5.2390421706 5.0304637942 4.820452e+00 4.611034e+00
#>  [89,] 5.5616672469 5.3637601263 5.1618477505 4.958271e+00 4.755100e+00
#>  [90,] 5.6415929718 5.4544408821 5.2631661981 5.070058e+00 4.877127e+00
#>  [91,] 5.6795211979 5.5065255240 5.3294795008 5.150517e+00 4.971495e+00
#>  [92,] 5.6724705918 5.5164131864 5.3565774477 5.194849e+00 5.032840e+00
#>  [93,] 5.6189334476 5.4817895729 5.3413343484 5.199128e+00 5.056461e+00
#>  [94,] 5.5190636047 5.4018612505 5.2819891463 5.160625e+00 5.038683e+00
#>  [95,] 5.3747290252 5.2774699312 5.1783223903 5.078049e+00 4.977156e+00
#>  [96,] 5.1894231132 5.1110767654 5.0317159186 4.951684e+00 4.871067e+00
#>  [97,] 4.9680452877 4.9066219000 4.8450949244 4.783408e+00 4.721250e+00
#>  [98,] 4.7165734183 4.6692758612 4.6227624437 4.576622e+00 4.530187e+00
#>  [99,] 4.4416568725 4.4051049909 4.3701414843 4.336065e+00 4.301918e+00
#> [100,]           NA           NA           NA           NA           NA
#>               [,51]        [,52]        [,53]        [,54]        [,55]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,] 1.025372e-03 7.302105e-04 5.147382e-04 3.592117e-04 2.481962e-04
#>   [3,] 1.038888e-03 7.357613e-04 5.158291e-04 3.580369e-04 2.460679e-04
#>   [4,] 1.029010e-03 7.247136e-04 5.052988e-04 3.488316e-04 2.384622e-04
#>   [5,] 9.964998e-04 6.978789e-04 4.838975e-04 3.322356e-04 2.258954e-04
#>   [6,] 9.438801e-04 6.572844e-04 4.532044e-04 3.094476e-04 2.092568e-04
#>   [7,] 8.749436e-04 6.057975e-04 4.153465e-04 2.820172e-04 1.896568e-04
#>   [8,] 7.942117e-04 5.467279e-04 3.727088e-04 2.516382e-04 1.682814e-04
#>   [9,] 7.064155e-04 4.834571e-04 3.276750e-04 2.199680e-04 1.462681e-04
#>  [10,] 6.160548e-04 4.191344e-04 2.824199e-04 1.884893e-04 1.246146e-04
#>  [11,] 5.270693e-04 3.564588e-04 2.387675e-04 1.584183e-04 1.041213e-04
#>  [12,] 4.426328e-04 2.975511e-04 1.981146e-04 1.306612e-04 8.536708e-05
#>  [13,] 3.650650e-04 2.439106e-04 1.614125e-04 1.058099e-04 6.871230e-05
#>  [14,] 2.958436e-04 1.964394e-04 1.291953e-04 8.416874e-05 5.432205e-05
#>  [15,] 2.356899e-04 1.555158e-04 1.016394e-04 6.580145e-05 4.220158e-05
#>  [16,] 1.847028e-04 1.210980e-04 7.864161e-05 5.058825e-05 3.223756e-05
#>  [17,] 1.425175e-04 9.284030e-05 5.990303e-05 3.828544e-05 2.423968e-05
#>  [18,] 1.084699e-04 7.021030e-05 4.501111e-05 2.858214e-05 1.797930e-05
#>  [19,] 8.175545e-05 5.259944e-05 3.351528e-05 2.115126e-05 1.322346e-05
#>  [20,] 6.157594e-05 3.942338e-05 2.499466e-05 1.569452e-05 9.764421e-06
#>  [21,] 4.727626e-05 3.021423e-05 1.911938e-05 1.198278e-05 7.446186e-06
#>  [22,] 3.847491e-05 2.470865e-05 1.570930e-05 9.894873e-06 6.190225e-06
#>  [23,] 3.519649e-05 2.293806e-05 1.479480e-05 9.458477e-06 6.023427e-06
#>  [24,] 3.801466e-05 2.532748e-05 1.668466e-05 1.089693e-05 7.111298e-06
#>  [25,] 4.821260e-05 3.280849e-05 2.204529e-05 1.468541e-05 9.799262e-06
#>  [26,] 6.796499e-05 4.694956e-05 3.199402e-05 2.161871e-05 1.466432e-05
#>  [27,] 1.005398e-04 7.010269e-05 4.820604e-05 3.289122e-05 2.257825e-05
#>  [28,] 1.505113e-04 1.055606e-04 7.303173e-05 5.018725e-05 3.478225e-05
#>  [29,] 2.239661e-04 1.577126e-04 1.096161e-04 7.577721e-05 5.297103e-05
#>  [30,] 3.286783e-04 2.321804e-04 1.620088e-04 1.126121e-04 7.938255e-05
#>  [31,] 4.742168e-04 3.359106e-04 2.352474e-04 1.644063e-04 1.168878e-04
#>  [32,] 6.719476e-04 4.771951e-04 3.353963e-04 2.356955e-04 1.690738e-04
#>  [33,] 9.348900e-04 6.655925e-04 4.695214e-04 3.318596e-04 2.403114e-04
#>  [34,] 1.277391e-03 9.117243e-04 6.455840e-04 4.590972e-04 3.358040e-04
#>  [35,] 1.714598e-03 1.226934e-03 8.722463e-04 6.243501e-04 4.616115e-04
#>  [36,] 2.261733e-03 1.622811e-03 1.158594e-03 8.351813e-04 6.246571e-04
#>  [37,] 2.933197e-03 2.110616e-03 1.513799e-03 1.099627e-03 8.327300e-04
#>  [38,] 3.741599e-03 2.700659e-03 1.946780e-03 1.426067e-03 1.094517e-03
#>  [39,] 4.696823e-03 3.401757e-03 2.465941e-03 1.823175e-03 1.419713e-03
#>  [40,] 5.805326e-03 4.220895e-03 3.079111e-03 2.300062e-03 1.819294e-03
#>  [41,] 7.069913e-03 5.163323e-03 3.793864e-03 2.866728e-03 2.306063e-03
#>  [42,] 8.490270e-03 6.233304e-03 4.618403e-03 3.535033e-03 2.895608e-03
#>  [43,] 1.006459e-02 7.435822e-03 5.563285e-03 4.320359e-03 3.607873e-03
#>  [44,] 1.179265e-02 8.779548e-03 6.644238e-03 5.244249e-03 4.469553e-03
#>  [45,] 1.368067e-02 1.028138e-02 7.886376e-03 6.338260e-03 5.517558e-03
#>  [46,] 1.574825e-02 1.197283e-02 9.330073e-03 7.649319e-03 6.803803e-03
#>  [47,] 1.803763e-02 1.390854e-02 1.103874e-02 9.246785e-03 8.401560e-03
#>  [48,] 2.062532e-02 1.617695e-02 1.310862e-02 1.123140e-02 1.041354e-02
#>  [49,] 2.363604e-02 1.891311e-02 1.568060e-02 1.374613e-02 1.298176e-02
#>  [50,] 2.725855e-02 2.231340e-02 1.895381e-02 1.698872e-02 1.629909e-02
#>  [51,] 3.176277e-02 2.665140e-02 2.320049e-02 2.122554e-02 2.062210e-02
#>  [52,] 3.751716e-02 3.229427e-02 2.878131e-02 2.680600e-02 2.628455e-02
#>  [53,] 4.500498e-02 3.971803e-02 3.615986e-02 3.417629e-02 3.371041e-02
#>  [54,] 5.483767e-02 4.952035e-02 4.591491e-02 4.389105e-02 4.342519e-02
#>  [55,] 6.776343e-02 6.242871e-02 5.874821e-02 5.662119e-02 5.606354e-02
#>  [56,] 8.466859e-02 7.930174e-02 7.548605e-02 7.315546e-02 7.237131e-02
#>  [57,] 1.065698e-01 1.011217e-01 9.707207e-02 9.439403e-02 9.319984e-02
#>  [58,] 1.345950e-01 1.289760e-01 1.245495e-01 1.213317e-01 1.194904e-01
#>  [59,] 1.699516e-01 1.640262e-01 1.590314e-01 1.550293e-01 1.522475e-01
#>  [60,] 2.138819e-01 2.074640e-01 2.016576e-01 1.965725e-01 1.924990e-01
#>  [61,] 2.676057e-01 2.604551e-01 2.535400e-01 2.470184e-01 2.412456e-01
#>  [62,] 3.322531e-01 3.240722e-01 3.156964e-01 3.073314e-01 2.993982e-01
#>  [63,] 4.087896e-01 3.992213e-01 3.889784e-01 3.783119e-01 3.677083e-01
#>  [64,] 4.979410e-01 4.865663e-01 4.739954e-01 4.605221e-01 4.466959e-01
#>  [65,] 6.001220e-01 5.864574e-01 5.710448e-01 5.542159e-01 5.365802e-01
#>  [66,] 7.153770e-01 6.988725e-01 6.800523e-01 6.592801e-01 6.372206e-01
#>  [67,] 8.433412e-01 8.233774e-01 8.005319e-01 7.751940e-01 7.480769e-01
#>  [68,] 9.832268e-01 9.591125e-01 9.315729e-01 9.010156e-01 8.681948e-01
#>  [69,] 1.133841e+00 1.104812e+00 1.071858e+00 1.035400e+00 9.962233e-01
#>  [70,] 1.293640e+00 1.258856e+00 1.219721e+00 1.176656e+00 1.130470e+00
#>  [71,] 1.460814e+00 1.419365e+00 1.373233e+00 1.322836e+00 1.268994e+00
#>  [72,] 1.633403e+00 1.584317e+00 1.530334e+00 1.471865e+00 1.409732e+00
#>  [73,] 1.809437e+00 1.751691e+00 1.688977e+00 1.621692e+00 1.550653e+00
#>  [74,] 1.987085e+00 1.919630e+00 1.847294e+00 1.770462e+00 1.689935e+00
#>  [75,] 2.164793e+00 2.086589e+00 2.003760e+00 1.916681e+00 1.826135e+00
#>  [76,] 2.341415e+00 2.251470e+00 2.157332e+00 2.059370e+00 1.958343e+00
#>  [77,] 2.516287e+00 2.413717e+00 2.307555e+00 2.198174e+00 2.086310e+00
#>  [78,] 2.689262e+00 2.573354e+00 2.454612e+00 2.333424e+00 2.210501e+00
#>  [79,] 2.860671e+00 2.730960e+00 2.599304e+00 2.466120e+00 2.332095e+00
#>  [80,] 3.031221e+00 2.887563e+00 2.742951e+00 2.597837e+00 2.452894e+00
#>  [81,] 3.201817e+00 3.044471e+00 2.887216e+00 2.730555e+00 2.575148e+00
#>  [82,] 3.373339e+00 3.203031e+00 3.033869e+00 2.866410e+00 2.701303e+00
#>  [83,] 3.546374e+00 3.364355e+00 3.184487e+00 3.007388e+00 2.833695e+00
#>  [84,] 3.720952e+00 3.529022e+00 3.340147e+00 3.155000e+00 2.974200e+00
#>  [85,] 3.896298e+00 3.696807e+00 3.501118e+00 3.309949e+00 3.123893e+00
#>  [86,] 4.070651e+00 3.866457e+00 3.666609e+00 3.471850e+00 3.282731e+00
#>  [87,] 4.241163e+00 4.035551e+00 3.834590e+00 3.639015e+00 3.449320e+00
#>  [88,] 4.403920e+00 4.200476e+00 4.001723e+00 3.808355e+00 3.620781e+00
#>  [89,] 4.554062e+00 4.356510e+00 4.163418e+00 3.975396e+00 3.792738e+00
#>  [90,] 4.686033e+00 4.498040e+00 4.314013e+00 4.134434e+00 3.959452e+00
#>  [91,] 4.793912e+00 4.618873e+00 4.447069e+00 4.278812e+00 4.114074e+00
#>  [92,] 4.871810e+00 4.712628e+00 4.555762e+00 4.401306e+00 4.249032e+00
#>  [93,] 4.914285e+00 4.773175e+00 4.633325e+00 4.494579e+00 4.356486e+00
#>  [94,] 4.916753e+00 4.795071e+00 4.673524e+00 4.551681e+00 4.428856e+00
#>  [95,] 4.875840e+00 4.773973e+00 4.671115e+00 4.566551e+00 4.459357e+00
#>  [96,] 4.789666e+00 4.706985e+00 4.622255e+00 4.534483e+00 4.442517e+00
#>  [97,] 4.658039e+00 4.592930e+00 4.524847e+00 4.452538e+00 4.374645e+00
#>  [98,] 4.482537e+00 4.432517e+00 4.378780e+00 4.319851e+00 4.254202e+00
#>  [99,] 4.266498e+00 4.228400e+00 4.186062e+00 4.137836e+00 4.082065e+00
#> [100,]           NA           NA           NA           NA           NA
#>               [,56]        [,57]        [,58]        [,59]        [,60]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,] 1.698154e-04 1.150680e-04 7.723069e-05 5.135105e-05 3.383023e-05
#>   [3,] 1.674714e-04 1.128857e-04 7.537125e-05 4.985401e-05 3.267266e-05
#>   [4,] 1.614396e-04 1.082527e-04 7.190475e-05 4.731744e-05 3.085221e-05
#>   [5,] 1.521198e-04 1.014683e-04 6.704887e-05 4.389549e-05 2.847535e-05
#>   [6,] 1.401582e-04 9.299333e-05 6.112617e-05 3.981016e-05 2.569230e-05
#>   [7,] 1.263383e-04 8.337214e-05 5.450961e-05 3.531336e-05 2.267087e-05
#>   [8,] 1.114789e-04 7.316292e-05 4.757473e-05 3.065456e-05 1.957470e-05
#>   [9,] 9.635107e-05 6.288158e-05 4.066254e-05 2.605644e-05 1.654748e-05
#>  [10,] 8.161762e-05 5.296308e-05 3.405493e-05 2.169943e-05 1.370328e-05
#>  [11,] 6.779821e-05 4.374030e-05 2.796224e-05 1.771464e-05 1.112265e-05
#>  [12,] 5.525686e-05 3.543836e-05 2.252130e-05 1.418368e-05 8.853300e-06
#>  [13,] 4.420781e-05 2.818113e-05 1.780135e-05 1.114363e-05 6.913987e-06
#>  [14,] 3.473432e-05 2.200579e-05 1.381505e-05 8.595166e-06 5.300347e-06
#>  [15,] 2.681499e-05 1.688195e-05 1.053205e-05 6.512018e-06 3.991488e-06
#>  [16,] 2.035300e-05 1.273206e-05 7.893079e-06 4.850623e-06 2.956575e-06
#>  [17,] 1.520473e-05 9.450840e-06 5.823088e-06 3.559034e-06 2.160964e-06
#>  [18,] 1.120576e-05 6.922741e-06 4.242919e-06 2.584862e-06 1.571875e-06
#>  [19,] 8.193436e-06 5.036819e-06 3.079367e-06 1.882441e-06 1.164019e-06
#>  [20,] 6.026227e-06 3.699722e-06 2.274310e-06 1.419942e-06 9.260078e-07
#>  [21,] 4.601320e-06 2.847859e-06 1.794007e-06 1.187613e-06 8.689124e-07
#>  [22,] 3.872252e-06 2.460471e-06 1.640182e-06 1.208856e-06 1.038930e-06
#>  [23,] 3.869025e-06 2.575716e-06 1.864995e-06 1.556440e-06 1.536876e-06
#>  [24,] 4.723303e-06 3.312221e-06 2.592477e-06 2.376830e-06 2.548179e-06
#>  [25,] 6.701323e-06 4.898827e-06 4.049523e-06 3.926419e-06 4.388154e-06
#>  [26,] 1.024695e-05 7.715388e-06 6.610066e-06 6.624333e-06 7.568659e-06
#>  [27,] 1.603685e-05 1.234758e-05 1.085652e-05 1.112738e-05 1.289353e-05
#>  [28,] 2.504919e-05 1.965848e-05 1.766293e-05 1.843346e-05 2.159147e-05
#>  [29,] 3.864601e-05 3.087942e-05 2.830442e-05 3.002040e-05 3.549581e-05
#>  [30,] 5.866868e-05 4.772192e-05 4.459724e-05 4.802693e-05 5.728087e-05
#>  [31,] 8.754437e-05 7.251166e-05 6.907301e-05 7.548208e-05 9.076361e-05
#>  [32,] 1.284003e-04 1.083444e-04 1.051895e-04 1.165873e-04 1.412768e-04
#>  [33,] 1.851821e-04 1.592625e-04 1.575784e-04 1.770527e-04 2.161159e-04
#>  [34,] 2.627725e-04 2.304500e-04 2.323281e-04 2.644855e-04 3.250553e-04
#>  [35,] 3.671092e-04 3.284441e-04 3.372976e-04 3.888220e-04 4.809225e-04
#>  [36,] 5.053036e-04 4.613612e-04 4.824550e-04 5.627924e-04 7.002086e-04
#>  [37,] 6.857698e-04 6.391413e-04 6.802357e-04 8.024001e-04 1.003686e-03
#>  [38,] 9.183860e-04 8.738188e-04 9.459148e-04 1.127398e-03 1.416994e-03
#>  [39,] 1.214724e-03 1.179842e-03 1.298000e-03 1.561743e-03 1.971157e-03
#>  [40,] 1.588406e-03 1.574483e-03 1.758661e-03 2.134028e-03 2.702999e-03
#>  [41,] 2.055681e-03 2.078390e-03 2.354233e-03 2.877893e-03 3.655427e-03
#>  [42,] 2.636332e-03 2.716398e-03 3.115862e-03 3.832466e-03 4.877609e-03
#>  [43,] 3.355081e-03 3.518710e-03 4.080405e-03 5.042899e-03 6.425076e-03
#>  [44,] 4.243693e-03 4.522631e-03 5.291728e-03 6.561141e-03 8.359865e-03
#>  [45,] 5.343984e-03 5.775069e-03 6.802593e-03 8.447123e-03 1.075088e-02
#>  [46,] 6.712010e-03 7.336032e-03 8.677384e-03 1.077058e-02 1.367466e-02
#>  [47,] 8.423648e-03 9.283371e-03 1.099591e-02 1.361380e-02 1.721692e-02
#>  [48,] 1.058177e-02 1.171899e-02 1.385855e-02 1.707554e-02 2.147514e-02
#>  [49,] 1.332514e-02 1.477665e-02 1.739286e-02 2.127638e-02 2.656243e-02
#>  [50,] 1.683885e-02 1.863135e-02 2.176181e-02 2.636566e-02 3.261308e-02
#>  [51,] 2.136622e-02 2.351013e-02 2.717345e-02 3.252994e-02 3.978971e-02
#>  [52,] 2.722134e-02 2.970370e-02 3.389163e-02 4.000271e-02 4.829195e-02
#>  [53,] 3.480147e-02 3.757818e-02 4.224699e-02 4.907477e-02 5.836613e-02
#>  [54,] 4.459788e-02 4.758565e-02 5.264729e-02 6.010427e-02 7.031520e-02
#>  [55,] 5.720359e-02 6.027193e-02 6.558543e-02 7.352509e-02 8.450747e-02
#>  [56,] 7.331585e-02 7.627974e-02 8.164335e-02 8.985171e-02 1.013828e-01
#>  [57,] 9.373147e-02 9.634523e-02 1.014900e-01 1.096788e-01 1.214538e-01
#>  [58,] 1.193327e-01 1.212856e-01 1.258709e-01 1.336731e-01 1.453008e-01
#>  [59,] 1.510625e-01 1.519766e-01 1.555883e-01 1.625566e-01 1.735578e-01
#>  [60,] 1.898871e-01 1.893179e-01 1.914699e-01 1.970782e-01 2.068884e-01
#>  [61,] 2.367476e-01 2.341874e-01 2.343256e-01 2.379752e-01 2.459509e-01
#>  [62,] 2.925003e-01 2.873845e-01 2.848952e-01 2.859236e-01 2.913533e-01
#>  [63,] 3.578492e-01 3.495658e-01 3.437863e-01 3.414802e-01 3.435990e-01
#>  [64,] 4.332758e-01 4.211764e-01 4.114092e-01 4.050206e-01 4.030288e-01
#>  [65,] 5.189710e-01 5.023844e-01 4.879129e-01 4.766777e-01 4.697614e-01
#>  [66,] 6.147773e-01 5.930235e-01 5.731291e-01 5.562871e-01 5.436414e-01
#>  [67,] 7.201483e-01 6.925530e-01 6.665331e-01 6.433484e-01 6.242011e-01
#>  [68,] 8.341340e-01 8.000423e-01 7.672269e-01 7.370086e-01 7.106432e-01
#>  [69,] 9.553976e-01 9.141867e-01 8.739544e-01 8.360752e-01 8.018526e-01
#>  [70,] 1.082269e+00 1.033360e+00 9.851515e-01 9.390638e-01 8.964417e-01
#>  [71,] 1.212837e+00 1.155702e+00 1.099033e+00 1.044284e+00 9.928316e-01
#>  [72,] 1.345075e+00 1.279249e+00 1.213718e+00 1.149957e+00 1.089369e+00
#>  [73,] 1.476998e+00 1.402084e+00 1.327380e+00 1.254371e+00 1.184470e+00
#>  [74,] 1.606838e+00 1.522515e+00 1.438425e+00 1.356044e+00 1.276787e+00
#>  [75,] 1.733219e+00 1.639250e+00 1.545660e+00 1.453903e+00 1.365378e+00
#>  [76,] 1.855316e+00 1.751559e+00 1.648462e+00 1.547440e+00 1.449860e+00
#>  [77,] 1.972980e+00 1.859402e+00 1.746903e+00 1.636840e+00 1.530531e+00
#>  [78,] 2.086810e+00 1.963499e+00 1.841819e+00 1.723051e+00 1.608444e+00
#>  [79,] 2.198143e+00 2.065331e+00 1.934817e+00 1.807787e+00 1.685402e+00
#>  [80,] 2.308975e+00 2.167056e+00 2.028188e+00 1.893445e+00 1.763880e+00
#>  [81,] 2.421781e+00 2.271334e+00 2.124737e+00 1.982934e+00 1.846852e+00
#>  [82,] 2.539268e+00 2.381079e+00 2.227531e+00 2.079427e+00 1.937548e+00
#>  [83,] 2.664057e+00 2.499132e+00 2.339576e+00 2.186033e+00 2.039128e+00
#>  [84,] 2.798323e+00 2.627904e+00 2.463449e+00 2.305436e+00 2.154325e+00
#>  [85,] 2.943440e+00 2.769001e+00 2.600922e+00 2.439514e+00 2.285062e+00
#>  [86,] 3.099649e+00 2.922880e+00 2.752611e+00 2.588979e+00 2.432101e+00
#>  [87,] 3.265794e+00 3.088571e+00 2.917679e+00 2.753085e+00 2.594740e+00
#>  [88,] 3.439167e+00 3.263502e+00 3.093652e+00 2.929422e+00 2.770610e+00
#>  [89,] 3.615474e+00 3.443439e+00 3.276342e+00 3.113838e+00 2.955587e+00
#>  [90,] 3.788942e+00 3.622581e+00 3.459930e+00 3.300504e+00 3.143849e+00
#>  [91,] 3.952561e+00 3.793790e+00 3.637177e+00 3.482119e+00 3.328069e+00
#>  [92,] 4.098461e+00 3.948952e+00 3.799787e+00 3.650261e+00 3.499761e+00
#>  [93,] 4.218377e+00 4.079451e+00 3.938872e+00 3.795854e+00 3.649743e+00
#>  [94,] 4.304186e+00 4.176722e+00 4.045520e+00 3.909735e+00 3.768695e+00
#>  [95,] 4.348483e+00 4.232841e+00 4.111399e+00 3.983272e+00 3.847792e+00
#>  [96,] 4.345133e+00 4.241121e+00 4.129382e+00 4.009009e+00 3.879356e+00
#>  [97,] 4.289792e+00 4.196672e+00 4.094137e+00 3.981278e+00 3.857488e+00
#>  [98,] 4.180335e+00 4.096874e+00 4.002645e+00 3.896755e+00 3.778648e+00
#>  [99,] 4.017172e+00 3.941741e+00 3.854599e+00 3.754886e+00 3.642106e+00
#> [100,]           NA           NA           NA           NA           NA
#>               [,61]        [,62]        [,63]        [,64]        [,65]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,] 2.121908e-05 1.365843e-05 8.715463e-06 5.514312e-06           NA
#>   [4,] 1.993485e-05 1.276634e-05 8.104345e-06 5.100897e-06 3.183775e-06
#>   [5,] 1.830606e-05 1.166425e-05 7.367473e-06 4.613713e-06 2.865038e-06
#>   [6,] 1.643265e-05 1.041750e-05 6.546831e-06 4.079197e-06 2.520374e-06
#>   [7,] 1.442486e-05 9.097530e-06 5.688021e-06 3.526032e-06 2.167531e-06
#>   [8,] 1.238873e-05 7.772168e-06 4.833899e-06 2.980936e-06 1.822939e-06
#>   [9,] 1.041584e-05 6.499102e-06 4.020359e-06 2.465969e-06 1.499984e-06
#>  [10,] 8.577417e-06 5.322259e-06 3.274147e-06 1.997211e-06 1.208208e-06
#>  [11,] 6.922262e-06 4.270750e-06 2.612373e-06 1.584562e-06 9.532572e-07
#>  [12,] 5.477635e-06 3.359777e-06 2.043282e-06 1.232368e-06 7.373685e-07
#>  [13,] 4.252239e-06 2.592814e-06 1.567843e-06 9.405752e-07 5.602210e-07
#>  [14,] 3.240343e-06 1.964518e-06 1.181816e-06 7.062189e-07 4.200643e-07
#>  [15,] 2.426350e-06 1.463924e-06 8.780398e-07 5.251699e-07 3.151554e-07
#>  [16,] 1.789358e-06 1.077710e-06 6.489397e-07 3.942399e-07 2.457258e-07
#>  [17,] 1.307553e-06 7.936033e-07 4.894587e-07 3.140137e-07 2.169823e-07
#>  [18,] 9.626453e-07 6.042874e-07 4.009594e-07 2.931326e-07 2.440635e-07
#>  [19,] 7.449131e-07 5.125842e-07 3.970932e-07 3.552857e-07 3.605099e-07
#>  [20,] 6.599010e-07 5.392119e-07 5.132601e-07 5.509328e-07 6.327467e-07
#>  [21,] 7.383972e-07 7.351254e-07 8.221690e-07 9.768850e-07 1.184435e-06
#>  [22,] 1.052072e-06 1.201410e-06 1.459227e-06 1.808403e-06 2.236448e-06
#>  [23,] 1.738149e-06 2.120983e-06 2.663125e-06 3.350528e-06 4.170763e-06
#>  [24,] 3.037745e-06 3.807992e-06 4.839076e-06 6.117981e-06 7.629817e-06
#>  [25,] 5.354017e-06 6.782785e-06 8.654707e-06 1.095617e-05 1.366678e-05
#>  [26,] 9.338035e-06 1.188262e-05 1.518151e-05 1.921943e-05 2.396661e-05
#>  [27,] 1.601207e-05 2.042065e-05 2.609771e-05 3.302637e-05 4.116242e-05
#>  [28,] 2.694174e-05 3.440782e-05 4.397129e-05 5.561554e-05 6.927537e-05
#>  [29,] 4.446948e-05 5.685402e-05 7.264344e-05 9.182673e-05 1.143094e-04
#>  [30,] 7.202230e-05 9.216470e-05 1.177332e-04 1.487334e-04 1.850315e-04
#>  [31,] 1.145051e-04 1.466478e-04 1.872813e-04 2.364484e-04 2.939633e-04
#>  [32,] 1.787881e-04 2.291407e-04 2.925454e-04 3.691163e-04 4.586023e-04
#>  [33,] 2.742896e-04 3.517597e-04 4.489476e-04 5.660943e-04 7.028684e-04
#>  [34,] 4.136494e-04 5.307611e-04 6.771602e-04 8.532994e-04 1.058752e-03
#>  [35,] 6.134723e-04 7.874892e-04 1.004294e-03 1.264677e-03 1.568102e-03
#>  [36,] 8.951121e-04 1.149365e-03 1.465129e-03 1.843709e-03 2.284450e-03
#>  [37,] 1.285449e-03 1.650851e-03 2.103294e-03 2.644849e-03 3.274732e-03
#>  [38,] 1.817601e-03 2.334306e-03 2.972292e-03 3.734728e-03 4.620697e-03
#>  [39,] 2.531506e-03 3.250634e-03 4.136219e-03 5.192956e-03 6.419804e-03
#>  [40,] 3.474300e-03 4.459621e-03 5.670038e-03 7.112323e-03 8.785320e-03
#>  [41,] 4.700447e-03 6.029860e-03 7.659269e-03 9.598203e-03 1.184540e-02
#>  [42,] 6.271583e-03 8.038206e-03 1.019898e-02 1.276701e-02 1.574093e-02
#>  [43,] 8.256104e-03 1.056874e-02 1.339203e-02 1.674358e-02 2.062194e-02
#>  [44,] 1.072856e-02 1.371132e-02 1.734658e-02 2.165756e-02 2.664270e-02
#>  [45,] 1.376905e-02 1.755978e-02 2.217304e-02 2.763884e-02 3.395543e-02
#>  [46,] 1.746278e-02 2.221019e-02 2.798071e-02 3.481240e-02 4.270320e-02
#>  [47,] 2.190024e-02 2.775938e-02 3.487447e-02 4.329296e-02 5.301227e-02
#>  [48,] 2.717820e-02 3.430419e-02 4.295214e-02 5.318015e-02 6.498485e-02
#>  [49,] 3.340201e-02 4.194204e-02 5.230296e-02 6.455478e-02 7.869290e-02
#>  [50,] 4.068958e-02 5.077307e-02 6.300789e-02 7.747702e-02 9.417409e-02
#>  [51,] 4.917711e-02 6.090444e-02 7.514218e-02 9.198719e-02 1.114307e-01
#>  [52,] 5.902666e-02 7.245664e-02 8.878052e-02 1.081097e-01 1.304321e-01
#>  [53,] 7.043517e-02 8.557195e-02 1.040048e-01 1.258600e-01 1.511215e-01
#>  [54,] 8.364430e-02 1.004242e-01 1.209140e-01 1.452551e-01 1.734263e-01
#>  [55,] 9.894978e-02 1.172289e-01 1.396355e-01 1.663256e-01 1.972722e-01
#>  [56,] 1.167089e-01 1.362525e-01 1.603358e-01 1.891291e-01 2.225988e-01
#>  [57,] 1.373442e-01 1.578183e-01 1.832298e-01 2.137626e-01 2.493762e-01
#>  [58,] 1.613410e-01 1.823078e-01 2.085857e-01 2.403717e-01 2.776182e-01
#>  [59,] 1.892373e-01 2.101543e-01 2.367233e-01 2.691537e-01 3.073918e-01
#>  [60,] 2.216036e-01 2.418277e-01 2.680039e-01 3.003539e-01 3.388193e-01
#>  [61,] 2.590133e-01 2.778094e-01 3.028107e-01 3.342512e-01 3.720702e-01
#>  [62,] 3.020013e-01 3.185568e-01 3.415185e-01 3.711341e-01 4.073442e-01
#>  [63,] 3.510150e-01 3.644582e-01 3.844546e-01 4.112671e-01 4.448426e-01
#>  [64,] 4.063595e-01 4.157827e-01 4.318522e-01 4.548489e-01 4.847324e-01
#>  [65,] 4.681416e-01 4.726276e-01 4.838020e-01 5.019677e-01 5.271043e-01
#>  [66,] 5.362197e-01 5.348703e-01 5.402062e-01 5.525574e-01 5.719322e-01
#>  [67,] 6.101665e-01 6.021317e-01 6.007429e-01 6.063626e-01 6.190376e-01
#>  [68,] 6.892512e-01 6.737585e-01 6.648472e-01 6.629188e-01 6.680682e-01
#>  [69,] 7.724497e-01 7.488306e-01 7.317166e-01 7.215543e-01 7.184966e-01
#>  [70,] 8.584864e-01 8.261999e-01 8.003451e-01 7.814197e-01 7.696434e-01
#>  [71,] 9.459119e-01 9.045628e-01 8.695903e-01 8.415480e-01 8.207291e-01
#>  [72,] 1.033214e+00 9.825652e-01 9.382711e-01 9.009439e-01 8.709546e-01
#>  [73,] 1.118958e+00 1.058935e+00 1.005292e+00 9.586989e-01 9.196054e-01
#>  [74,] 1.201944e+00 1.132635e+00 1.069786e+00 1.014123e+00 9.661713e-01
#>  [75,] 1.281372e+00 1.203014e+00 1.131259e+00 1.066881e+00 1.010472e+00
#>  [76,] 1.356988e+00 1.269953e+00 1.189726e+00 1.117115e+00 1.052768e+00
#>  [77,] 1.429207e+00 1.333977e+00 1.245812e+00 1.165542e+00 1.093853e+00
#>  [78,] 1.499173e+00 1.396311e+00 1.300811e+00 1.213502e+00 1.135091e+00
#>  [79,] 1.568762e+00 1.458881e+00 1.356674e+00 1.262950e+00 1.178411e+00
#>  [80,] 1.640496e+00 1.524229e+00 1.415932e+00 1.316371e+00 1.226222e+00
#>  [81,] 1.717379e+00 1.595348e+00 1.481531e+00 1.376631e+00 1.281272e+00
#>  [82,] 1.802649e+00 1.675444e+00 1.556603e+00 1.446747e+00 1.346432e+00
#>  [83,] 1.899467e+00 1.767630e+00 1.644172e+00 1.529614e+00 1.424432e+00
#>  [84,] 2.010561e+00 1.874581e+00 1.746814e+00 1.627677e+00 1.517558e+00
#>  [85,] 2.137850e+00 1.998166e+00 1.866314e+00 1.742603e+00 1.627340e+00
#>  [86,] 2.282097e+00 2.139114e+00 2.003334e+00 1.874970e+00 1.754254e+00
#>  [87,] 2.442613e+00 2.296720e+00 2.157135e+00 2.023993e+00 1.897474e+00
#>  [88,] 2.617050e+00 2.468644e+00 2.325382e+00 2.187344e+00 2.054687e+00
#>  [89,] 2.801310e+00 2.650820e+00 2.504053e+00 2.361063e+00 2.222016e+00
#>  [90,] 2.989595e+00 2.837502e+00 2.687478e+00 2.539591e+00 2.394050e+00
#>  [91,] 3.174598e+00 3.021440e+00 2.868516e+00 2.715938e+00 2.563995e+00
#>  [92,] 3.347830e+00 3.194207e+00 3.038858e+00 2.881974e+00 2.723958e+00
#>  [93,] 3.500078e+00 3.346638e+00 3.189462e+00 3.028850e+00 2.865344e+00
#>  [94,] 3.621964e+00 3.469383e+00 3.311090e+00 3.147514e+00 2.979355e+00
#>  [95,] 3.704569e+00 3.553526e+00 3.394915e+00 3.229309e+00 3.057577e+00
#>  [96,] 3.740095e+00 3.591244e+00 3.433181e+00 3.266626e+00 3.092611e+00
#>  [97,] 3.722511e+00 3.576467e+00 3.419857e+00 3.253544e+00 3.078716e+00
#>  [98,] 3.648146e+00 3.505471e+00 3.351240e+00 3.186445e+00           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,66]        [,67]        [,68]        [,69]        [,70]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,] 1.971105e-06 1.210799e-06           NA           NA           NA
#>   [5,] 1.764597e-06 1.078193e-06 6.537343e-07 3.934597e-07           NA
#>   [6,] 1.544473e-06 9.388761e-07 5.663034e-07 3.390152e-07 2.014911e-07
#>   [7,] 1.321513e-06 7.992562e-07 4.796223e-07 2.856375e-07 1.688704e-07
#>   [8,] 1.105674e-06 6.652662e-07 3.971597e-07 2.353078e-07 1.383965e-07
#>   [9,] 9.049685e-07 5.416376e-07 3.216668e-07 1.895997e-07 1.109535e-07
#>  [10,] 7.249882e-07 4.316069e-07 2.549987e-07 1.495709e-07 8.714716e-08
#>  [11,] 5.689154e-07 3.369598e-07 1.981696e-07 1.158236e-07 6.736899e-08
#>  [12,] 4.379015e-07 2.583314e-07 1.516034e-07 8.872522e-08 5.200173e-08
#>  [13,] 3.317186e-07 1.957337e-07 1.155911e-07 6.883385e-08 4.183566e-08
#>  [14,] 2.496746e-07 1.493620e-07 9.105868e-08 5.767160e-08 3.887402e-08
#>  [15,] 1.919129e-07 1.208733e-07 8.090143e-08 5.916141e-08 4.789365e-08
#>  [16,] 1.614209e-07 1.155598e-07 9.240092e-08 8.233173e-08 7.945226e-08
#>  [17,] 1.673908e-07 1.462039e-07 1.416617e-07 1.463794e-07 1.555811e-07
#>  [18,] 2.310711e-07 2.399882e-07 2.616884e-07 2.899660e-07 3.202919e-07
#>  [19,] 3.960088e-07 4.507391e-07 5.167884e-07 5.878533e-07 6.584245e-07
#>  [20,] 7.457238e-07 8.801465e-07 1.027590e-06 1.179844e-06 1.328479e-06
#>  [21,] 1.433510e-06 1.713586e-06 2.013303e-06 2.319698e-06 2.618147e-06
#>  [22,] 2.731367e-06 3.278935e-06 3.861107e-06 4.455457e-06 5.035563e-06
#>  [23,] 5.108161e-06 6.140463e-06 7.236892e-06 8.357670e-06 9.455001e-06
#>  [24,] 9.351044e-06 1.124461e-05 1.325713e-05 1.531835e-05 1.734303e-05
#>  [25,] 1.674892e-05 2.014005e-05 2.374823e-05 2.745123e-05 3.109982e-05
#>  [26,] 2.936205e-05 3.530093e-05 4.162724e-05 4.813229e-05 5.456003e-05
#>  [27,] 5.040743e-05 6.058836e-05 7.144518e-05 8.262837e-05 9.370740e-05
#>  [28,] 8.479420e-05 1.018911e-04 1.201407e-04 1.389687e-04 1.576655e-04
#>  [29,] 1.398464e-04 1.679895e-04 1.980556e-04 2.291190e-04 2.600316e-04
#>  [30,] 2.262498e-04 2.716863e-04 3.202633e-04 3.705151e-04 4.206195e-04
#>  [31,] 3.592546e-04 4.312404e-04 5.082503e-04 5.880053e-04 6.676640e-04
#>  [32,] 5.601516e-04 6.721250e-04 7.919773e-04 9.162251e-04 1.040516e-03
#>  [33,] 8.580199e-04 1.029105e-03 1.212309e-03 1.402397e-03 1.592816e-03
#>  [34,] 1.291711e-03 1.548590e-03 1.823762e-03 2.109490e-03 2.396067e-03
#>  [35,] 1.911994e-03 2.291168e-03 2.697458e-03 3.119606e-03 3.543471e-03
#>  [36,] 2.783734e-03 3.334175e-03 3.924099e-03 4.537384e-03 5.153751e-03
#>  [37,] 3.987924e-03 4.774062e-03 5.616703e-03 6.493108e-03 7.374646e-03
#>  [38,] 5.623333e-03 6.728291e-03 7.912752e-03 9.145123e-03 1.038559e-02
#>  [39,] 7.807479e-03 9.336403e-03 1.097536e-02 1.268109e-02 1.439905e-02
#>  [40,] 1.067663e-02 1.275989e-02 1.499298e-02 1.731754e-02 1.965990e-02
#>  [41,] 1.438450e-02 1.718046e-02 2.017726e-02 2.329722e-02 2.644230e-02
#>  [42,] 1.909939e-02 2.279643e-02 2.675853e-02 3.088374e-02 3.504339e-02
#>  [43,] 2.499955e-02 2.981690e-02 3.497878e-02 4.035319e-02 4.577359e-02
#>  [44,] 3.226679e-02 3.845377e-02 4.508192e-02 5.198263e-02 5.894325e-02
#>  [45,] 4.107837e-02 4.891157e-02 5.730148e-02 6.603553e-02 7.484584e-02
#>  [46,] 5.159760e-02 6.137575e-02 7.184632e-02 8.274484e-02 9.373827e-02
#>  [47,] 6.396381e-02 7.599983e-02 8.888499e-02 1.022944e-01 1.158195e-01
#>  [48,] 7.828235e-02 9.289270e-02 1.085300e-01 1.248002e-01 1.412084e-01
#>  [49,] 9.461582e-02 1.121070e-01 1.308232e-01 1.502928e-01 1.699237e-01
#>  [50,] 1.129776e-01 1.336300e-01 1.557245e-01 1.787030e-01 2.018670e-01
#>  [51,] 1.333288e-01 1.573786e-01 1.831039e-01 2.098528e-01 2.368110e-01
#>  [52,] 1.555792e-01 1.831991e-01 2.127409e-01 2.434525e-01 2.743965e-01
#>  [53,] 1.795938e-01 2.108731e-01 2.443295e-01 2.791062e-01 3.141376e-01
#>  [54,] 2.052037e-01 2.401291e-01 2.774913e-01 3.163259e-01 3.554373e-01
#>  [55,] 2.322218e-01 2.706606e-01 3.117953e-01 3.545543e-01 3.976123e-01
#>  [56,] 2.604615e-01 3.021480e-01 3.467843e-01 3.931942e-01 4.399280e-01
#>  [57,] 2.897574e-01 3.342836e-01 3.820040e-01 4.316442e-01 4.816383e-01
#>  [58,] 3.199839e-01 3.667965e-01 4.170349e-01 4.693358e-01 5.220305e-01
#>  [59,] 3.510709e-01 3.994745e-01 4.515203e-01 5.057698e-01 5.604681e-01
#>  [60,] 3.830120e-01 4.321795e-01 4.851902e-01 5.405469e-01 5.964297e-01
#>  [61,] 4.158644e-01 4.648547e-01 5.178754e-01 5.733900e-01 6.295385e-01
#>  [62,] 4.497374e-01 4.975203e-01 5.495103e-01 6.041545e-01 6.595796e-01
#>  [63,] 4.847708e-01 5.302582e-01 5.801244e-01 6.328246e-01 6.865023e-01
#>  [64,] 5.211039e-01 5.631854e-01 6.098199e-01 6.594971e-01 7.104071e-01
#>  [65,] 5.588369e-01 5.964198e-01 6.387413e-01 6.843521e-01 7.315192e-01
#>  [66,] 5.979924e-01 6.300423e-01 6.670379e-01 7.076166e-01 7.501505e-01
#>  [67,] 6.384797e-01 6.640612e-01 6.948267e-01 7.295244e-01 7.666572e-01
#>  [68,] 6.800712e-01 6.983844e-01 7.221607e-01 7.502801e-01 7.813972e-01
#>  [69,] 7.223958e-01 7.328080e-01 7.490108e-01 7.700327e-01 7.946951e-01
#>  [70,] 7.649555e-01 7.670245e-01 7.752648e-01 7.888647e-01 8.068215e-01
#>  [71,] 8.071688e-01 8.006558e-01 8.007495e-01 8.068027e-01 8.179897e-01
#>  [72,] 8.484393e-01 8.333110e-01 8.252754e-01 8.238483e-01 8.283746e-01
#>  [73,] 8.882489e-01 8.646656e-01 8.487030e-01 8.400311e-01 8.381514e-01
#>  [74,] 9.262650e-01 8.945564e-01 8.710241e-01 8.554767e-01 8.475513e-01
#>  [75,] 9.624533e-01 9.230817e-01 8.924497e-01 8.704829e-01 8.569282e-01
#>  [76,] 9.971806e-01 9.506935e-01 9.134924e-01 8.855938e-01 8.668244e-01
#>  [77,] 1.031293e+00 9.782686e-01 9.350309e-01 9.016588e-01 8.780277e-01
#>  [78,] 1.066157e+00 1.007143e+00 9.583427e-01 9.198658e-01 8.916062e-01
#>  [79,] 1.103642e+00 1.039103e+00 9.850952e-01 9.417361e-01 9.089108e-01
#>  [80,] 1.146053e+00 1.076310e+00 1.017286e+00 9.690762e-01 9.315387e-01
#>  [81,] 1.195985e+00 1.121184e+00 1.057128e+00 1.003879e+00 9.612527e-01
#>  [82,] 1.256133e+00 1.176213e+00 1.106890e+00 1.048180e+00 9.998562e-01
#>  [83,] 1.329034e+00 1.243729e+00 1.168682e+00 1.103870e+00 1.049030e+00
#>  [84,] 1.416796e+00 1.325644e+00 1.244225e+00 1.172484e+00 1.110140e+00
#>  [85,] 1.520798e+00 1.423185e+00 1.334596e+00 1.254967e+00 1.184028e+00
#>  [86,] 1.641414e+00 1.536630e+00 1.439995e+00 1.351462e+00 1.270808e+00
#>  [87,] 1.777779e+00 1.665091e+00 1.559530e+00 1.461106e+00 1.369677e+00
#>  [88,] 1.927616e+00 1.806349e+00 1.691071e+00 1.581886e+00 1.478778e+00
#>  [89,] 2.087159e+00 1.956781e+00 1.831170e+00 1.710563e+00 1.595107e+00
#>  [90,] 2.251179e+00 2.111377e+00 1.975071e+00 1.842669e+00 1.714515e+00
#>  [91,] 2.413125e+00 2.263871e+00 2.116832e+00 1.972616e+00 1.831792e+00
#>  [92,] 2.565392e+00 2.406989e+00 2.249549e+00 2.093900e+00 1.940854e+00
#>  [93,] 2.699692e+00 2.532804e+00 2.365691e+00 2.199416e+00 2.035041e+00
#>  [94,] 2.807546e+00 2.633196e+00 2.457541e+00 2.281878e+00 2.107514e+00
#>  [95,] 2.880837e+00 2.700402e+00 2.517723e+00 2.334325e+00 2.151747e+00
#>  [96,] 2.912437e+00 2.727611e+00 2.539785e+00 2.350691e+00           NA
#>  [97,] 2.896839e+00 2.709594e+00           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,71]        [,72]        [,73]        [,74]        [,75]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,] 1.189396e-07 6.976540e-08           NA           NA           NA
#>   [7,] 9.914159e-08 5.782230e-08 3.351920e-08 1.932711e-08           NA
#>   [8,] 8.082949e-08 4.689650e-08 2.704303e-08 1.551054e-08 8.859453e-09
#>   [9,] 6.449018e-08 3.725033e-08 2.139809e-08 1.223779e-08 6.980832e-09
#>  [10,] 5.047836e-08 2.910212e-08 1.672992e-08 9.615770e-09 5.548508e-09
#>  [11,] 3.908412e-08 2.269655e-08 1.326410e-08 7.860864e-09 4.771066e-09
#>  [12,] 3.073175e-08 1.850196e-08 1.150328e-08 7.494668e-09 5.171756e-09
#>  [13,] 2.640039e-08 1.764000e-08 1.266494e-08 9.784662e-09 8.024349e-09
#>  [14,] 2.847204e-08 2.277590e-08 1.960476e-08 1.768552e-08 1.629317e-08
#>  [15,] 4.241902e-08 3.991977e-08 3.870614e-08 3.778138e-08 3.658636e-08
#>  [16,] 8.010177e-08 8.197926e-08 8.363158e-08 8.416343e-08 8.307562e-08
#>  [17,] 1.660555e-07 1.755660e-07 1.825401e-07 1.859199e-07 1.850992e-07
#>  [18,] 3.491350e-07 3.736422e-07 3.915372e-07 4.011391e-07 4.014269e-07
#>  [19,] 7.234486e-07 7.783027e-07 8.189628e-07 8.422641e-07 8.461704e-07
#>  [20,] 1.464873e-06 1.580582e-06 1.667914e-06 1.720593e-06 1.734387e-06
#>  [21,] 2.892883e-06 3.127953e-06 3.308479e-06 3.422030e-06 3.459915e-06
#>  [22,] 5.572236e-06 6.035464e-06 6.396855e-06 6.632263e-06 6.724291e-06
#>  [23,] 1.047544e-05 1.136351e-05 1.206616e-05 1.253762e-05 1.274406e-05
#>  [24,] 1.923512e-05 2.089420e-05 2.222344e-05 2.313821e-05 2.357459e-05
#>  [25,] 3.452498e-05 3.754894e-05 3.999891e-05 4.172230e-05 4.260153e-05
#>  [26,] 6.061921e-05 6.600186e-05 7.040662e-05 7.356470e-05 7.526545e-05
#>  [27,] 1.041906e-04 1.135557e-04 1.212884e-04 1.269259e-04 1.301000e-04
#>  [28,] 1.754174e-04 1.913567e-04 2.046241e-04 2.144401e-04 2.201763e-04
#>  [29,] 2.894735e-04 3.160311e-04 3.382978e-04 3.549881e-04 3.650533e-04
#>  [30,] 4.684749e-04 5.118228e-04 5.484052e-04 5.761453e-04 5.933305e-04
#>  [31,] 7.439418e-04 8.132966e-04 8.721733e-04 9.172814e-04 9.458827e-04
#>  [32,] 1.159807e-03 1.268642e-03 1.361528e-03 1.433350e-03 1.479816e-03
#>  [33,] 1.775953e-03 1.943558e-03 2.087288e-03 2.199342e-03 2.273123e-03
#>  [34,] 2.672202e-03 2.925623e-03 3.143886e-03 3.315304e-03 3.429924e-03
#>  [35,] 3.952572e-03 4.328965e-03 4.654402e-03 4.911678e-03 5.086052e-03
#>  [36,] 5.749533e-03 6.298914e-03 6.775578e-03 7.154628e-03 7.414614e-03
#>  [37,] 8.227861e-03 9.016203e-03 9.702333e-03 1.025082e-02 1.063098e-02
#>  [38,] 1.158758e-02 1.270015e-02 1.367116e-02 1.445100e-02 1.499653e-02
#>  [39,] 1.606537e-02 1.761015e-02 1.896168e-02 2.005161e-02 2.082026e-02
#>  [40,] 2.193380e-02 2.404469e-02 2.589551e-02 2.739351e-02 2.845746e-02
#>  [41,] 2.949763e-02 3.233725e-02 3.483170e-02 3.685704e-02 3.830445e-02
#>  [42,] 3.908670e-02 4.284826e-02 4.615791e-02 4.885254e-02 5.078858e-02
#>  [43,] 5.104484e-02 5.595276e-02 6.027694e-02 6.380585e-02 6.635296e-02
#>  [44,] 6.571469e-02 7.202352e-02 7.758827e-02 8.213858e-02 8.543569e-02
#>  [45,] 8.341871e-02 9.140992e-02 9.846500e-02 1.042433e-01 1.084439e-01
#>  [46,] 1.044369e-01 1.144131e-01 1.232269e-01 1.304550e-01 1.357232e-01
#>  [47,] 1.289823e-01 1.412591e-01 1.521107e-01 1.610188e-01 1.675251e-01
#>  [48,] 1.571764e-01 1.720710e-01 1.852404e-01 1.960589e-01 2.039727e-01
#>  [49,] 1.890257e-01 2.068430e-01 2.225989e-01 2.355476e-01 2.450299e-01
#>  [50,] 2.244023e-01 2.454192e-01 2.640042e-01 2.792808e-01 2.904749e-01
#>  [51,] 2.630310e-01 2.874787e-01 3.090939e-01 3.268607e-01 3.398829e-01
#>  [52,] 3.044845e-01 3.325302e-01 3.573194e-01 3.776903e-01 3.926200e-01
#>  [53,] 3.481893e-01 3.799183e-01 4.079522e-01 4.309805e-01 4.478517e-01
#>  [54,] 3.934428e-01 4.288421e-01 4.601045e-01 4.857720e-01 5.045664e-01
#>  [55,] 4.394413e-01 4.783863e-01 5.127635e-01 5.409725e-01 5.616144e-01
#>  [56,] 4.853183e-01 5.275643e-01 5.648380e-01 5.954069e-01 6.177617e-01
#>  [57,] 5.301912e-01 5.753692e-01 6.152148e-01 6.478785e-01 6.717544e-01
#>  [58,] 5.732118e-01 6.208312e-01 6.628218e-01 6.972363e-01 7.223907e-01
#>  [59,] 6.136165e-01 6.630751e-01 7.066914e-01 7.424444e-01 7.685931e-01
#>  [60,] 6.507731e-01 7.013730e-01 7.460197e-01 7.826455e-01 8.094759e-01
#>  [61,] 6.842168e-01 7.351877e-01 7.802151e-01 8.172141e-01 8.444015e-01
#>  [62,] 7.136746e-01 7.642018e-01 8.089323e-01 8.457936e-01 8.730186e-01
#>  [63,] 7.390718e-01 7.883295e-01 8.320864e-01 8.683124e-01 8.952791e-01
#>  [64,] 7.605230e-01 8.077087e-01 8.498472e-01 8.849778e-01 9.114303e-01
#>  [65,] 7.783060e-01 8.226759e-01 8.626124e-01 8.962472e-01 9.219838e-01
#>  [66,] 7.928229e-01 8.337242e-01 8.709626e-01 9.027797e-01 9.276616e-01
#>  [67,] 8.045530e-01 8.414519e-01 8.756040e-01 9.053719e-01 9.293264e-01
#>  [68,] 8.140038e-01 8.465051e-01 8.773039e-01 9.048866e-01 9.279033e-01
#>  [69,] 8.216665e-01 8.495252e-01 8.768281e-01 9.021804e-01 9.242992e-01
#>  [70,] 8.279845e-01 8.511046e-01 8.748865e-01 8.980409e-01 9.193326e-01
#>  [71,] 8.333375e-01 8.517601e-01 8.720952e-01 8.931388e-01 9.136787e-01
#>  [72,] 8.380470e-01 8.519258e-01 8.689592e-01 8.880026e-01 9.078387e-01
#>  [73,] 8.424030e-01 8.519684e-01 8.658785e-01 8.830182e-01 9.021361e-01
#>  [74,] 8.467084e-01 8.522230e-01 8.631772e-01 8.784546e-01 8.967419e-01
#>  [75,] 8.513368e-01 8.530442e-01 8.611512e-01 8.745107e-01 8.917244e-01
#>  [76,] 8.567939e-01 8.548653e-01 8.601279e-01 8.713785e-01 8.871182e-01
#>  [77,] 8.637737e-01 8.582568e-01 8.605289e-01 8.693134e-01 8.830035e-01
#>  [78,] 8.731976e-01 8.639719e-01 8.629252e-01 8.686988e-01 8.795825e-01
#>  [79,] 8.862268e-01 8.729705e-01 8.680732e-01 8.700966e-01 8.772430e-01
#>  [80,] 9.042396e-01 8.864115e-01 8.769232e-01 8.742705e-01 8.765958e-01
#>  [81,] 9.287684e-01 9.056085e-01 8.905923e-01 8.821751e-01 8.784767e-01
#>  [82,] 9.613960e-01 9.319450e-01 9.102979e-01 8.949043e-01 8.839067e-01
#>  [83,] 1.003613e+00 9.667521e-01 9.372516e-01 9.135981e-01 8.940071e-01
#>  [84,] 1.056644e+00 1.011153e+00 9.725186e-01 9.393124e-01 9.098743e-01
#>  [85,] 1.121262e+00 1.065887e+00 1.016851e+00 9.728571e-01 9.324201e-01
#>  [86,] 1.197588e+00 1.131125e+00 1.070508e+00 1.014620e+00 9.621916e-01
#>  [87,] 1.284917e+00 1.206295e+00 1.133084e+00 1.064388e+00 9.991895e-01
#>  [88,] 1.381574e+00 1.289936e+00 1.203357e+00 1.121193e+00 1.042704e+00
#>  [89,] 1.484825e+00 1.379602e+00 1.279182e+00 1.183195e+00 1.091195e+00
#>  [90,] 1.590858e+00 1.471832e+00 1.357452e+00 1.247636e+00 1.142232e+00
#>  [91,] 1.694856e+00 1.562208e+00 1.434145e+00 1.310873e+00 1.192526e+00
#>  [92,] 1.791167e+00 1.645510e+00 1.504463e+00 1.368509e+00 1.238057e+00
#>  [93,] 1.873582e+00 1.715981e+00 1.563085e+00 1.415644e+00 1.274315e+00
#>  [94,] 1.935720e+00 1.767690e+00 1.604526e+00 1.447217e+00           NA
#>  [95,] 1.971494e+00 1.794996e+00           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,76]        [,77]        [,78]        [,79]        [,80]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,]           NA           NA           NA           NA           NA
#>   [8,]           NA           NA           NA           NA           NA
#>   [9,] 3.987407e-09 2.306383e-09           NA           NA           NA
#>  [10,] 3.236234e-09 1.935260e-09 1.231603e-09           NA           NA
#>  [11,] 2.999921e-09 1.980758e-09 1.403959e-09 1.123803e-09 1.120938e-09
#>  [12,] 3.786440e-09 2.920494e-09 2.354277e-09 1.996429e-09 1.858296e-09
#>  [13,] 6.835632e-09 5.925219e-09 5.155618e-09 4.492277e-09 3.986187e-09
#>  [14,] 1.503698e-08 1.373361e-08 1.233222e-08 1.087307e-08 9.473181e-09
#>  [15,] 3.484912e-08 3.249389e-08 2.958320e-08 2.628046e-08 2.283092e-08
#>  [16,] 8.017220e-08 7.550012e-08 6.930110e-08 6.196787e-08 5.400746e-08
#>  [17,] 1.798930e-07 1.705084e-07 1.574999e-07 1.417032e-07 1.241584e-07
#>  [18,] 3.920976e-07 3.735805e-07 3.469901e-07 3.140139e-07 2.767532e-07
#>  [19,] 8.299809e-07 7.944245e-07 7.416083e-07 6.748226e-07 5.982255e-07
#>  [20,] 1.707599e-06 1.641311e-06 1.539347e-06 1.407935e-06 1.255107e-06
#>  [21,] 3.418192e-06 3.298235e-06 3.106742e-06 2.855177e-06 2.558676e-06
#>  [22,] 6.664275e-06 6.453478e-06 6.103261e-06 5.634167e-06 5.074011e-06
#>  [23,] 1.266735e-05 1.230749e-05 1.168311e-05 1.083011e-05 9.798347e-06
#>  [24,] 2.349628e-05 2.289923e-05 2.181305e-05 2.029889e-05 1.844406e-05
#>  [25,] 4.256662e-05 4.160372e-05 3.975826e-05 3.713204e-05 3.387434e-05
#>  [26,] 7.537842e-05 7.386881e-05 7.080387e-05 6.634911e-05 6.075430e-05
#>  [27,] 1.305750e-04 1.282748e-04 1.232949e-04 1.158987e-04 1.064952e-04
#>  [28,] 2.214186e-04 2.180136e-04 2.100919e-04 1.980630e-04 1.825831e-04
#>  [29,] 3.677850e-04 3.628930e-04 3.505460e-04 3.313682e-04 3.063918e-04
#>  [30,] 5.987791e-04 5.919670e-04 5.730977e-04 5.431043e-04 5.035791e-04
#>  [31,] 9.560512e-04 9.468771e-04 9.185831e-04 8.725365e-04 8.111496e-04
#>  [32,] 1.497858e-03 1.485949e-03 1.444294e-03 1.374857e-03 1.281232e-03
#>  [33,] 2.303846e-03 2.289023e-03 2.228770e-03 2.125864e-03 1.985559e-03
#>  [34,] 3.480435e-03 3.462900e-03 3.377217e-03 3.227243e-03 3.020543e-03
#>  [35,] 5.166571e-03 5.147154e-03 5.027289e-03 4.812243e-03 4.512737e-03
#>  [36,] 7.539439e-03 7.519929e-03 7.354868e-03 7.051336e-03 6.624292e-03
#>  [37,] 1.081960e-02 1.080314e-02 1.057926e-02 1.015733e-02 9.557918e-03
#>  [38,] 1.527483e-02 1.526637e-02 1.496708e-02 1.438920e-02 1.356063e-02
#>  [39,] 2.122179e-02 2.122855e-02 2.083399e-02 2.005387e-02 1.892551e-02
#>  [40,] 2.902461e-02 2.905656e-02 2.854328e-02 2.750485e-02 2.599049e-02
#>  [41,] 3.908944e-02 3.915966e-02 3.850041e-02 3.713695e-02 3.513340e-02
#>  [42,] 5.185410e-02 5.197907e-02 5.114261e-02 4.937619e-02 4.676234e-02
#>  [43,] 6.777233e-02 6.797191e-02 6.692294e-02 6.466430e-02 6.130091e-02
#>  [44,] 8.729231e-02 8.758947e-02 8.628872e-02 8.343763e-02 7.916808e-02
#>  [45,] 1.108298e-01 1.112501e-01 1.096545e-01 1.061009e-01 1.007531e-01
#>  [46,] 1.387369e-01 1.393073e-01 1.373705e-01 1.329964e-01 1.263863e-01
#>  [47,] 1.712680e-01 1.720158e-01 1.696889e-01 1.643713e-01 1.563075e-01
#>  [48,] 2.085453e-01 2.094963e-01 2.067290e-01 2.003437e-01 1.906342e-01
#>  [49,] 2.505263e-01 2.517030e-01 2.484452e-01 2.408719e-01 2.293327e-01
#>  [50,] 2.969774e-01 2.983975e-01 2.946014e-01 2.857301e-01 2.721944e-01
#>  [51,] 3.474564e-01 3.491309e-01 3.447541e-01 3.344918e-01 3.188218e-01
#>  [52,] 4.013065e-01 4.032391e-01 3.982481e-01 3.865272e-01 3.686259e-01
#>  [53,] 4.576659e-01 4.598527e-01 4.542272e-01 4.410141e-01 4.208380e-01
#>  [54,] 5.154922e-01 5.179227e-01 5.116608e-01 4.969649e-01 4.745361e-01
#>  [55,] 5.736039e-01 5.762634e-01 5.693873e-01 5.532694e-01 5.286870e-01
#>  [56,] 6.307364e-01 6.336094e-01 6.261711e-01 6.087515e-01 5.822005e-01
#>  [57,] 6.856086e-01 6.886839e-01 6.807713e-01 6.622358e-01 6.339932e-01
#>  [58,] 7.369974e-01 7.402742e-01 7.320163e-01 7.126203e-01 6.830571e-01
#>  [59,] 7.838130e-01 7.873074e-01 7.788781e-01 7.589475e-01 7.285259e-01
#>  [60,] 8.251676e-01 8.289192e-01 8.205399e-01 8.004679e-01 7.697331e-01
#>  [61,] 8.604329e-01 8.645106e-01 8.564494e-01 8.366894e-01 8.062549e-01
#>  [62,] 8.892782e-01 8.937848e-01 8.863524e-01 8.674054e-01 8.379325e-01
#>  [63,] 9.116865e-01 9.167595e-01 9.103018e-01 8.926990e-01 8.648705e-01
#>  [64,] 9.279439e-01 9.337540e-01 9.286393e-01 9.129201e-01 8.874083e-01
#>  [65,] 9.386048e-01 9.453492e-01 9.419516e-01 9.286364e-01 9.060681e-01
#>  [66,] 9.444330e-01 9.523244e-01 9.510027e-01 9.405630e-01 9.214817e-01
#>  [67,] 9.463270e-01 9.555773e-01 9.566498e-01 9.494758e-01 9.343041e-01
#>  [68,] 9.452341e-01 9.560340e-01 9.597512e-01 9.561194e-01 9.451242e-01
#>  [69,] 9.420654e-01 9.545593e-01 9.610754e-01 9.611180e-01 9.543802e-01
#>  [70,] 9.376192e-01 9.518784e-01 9.612229e-01 9.649016e-01 9.622943e-01
#>  [71,] 9.325220e-01 9.485172e-01 9.605701e-01 9.676564e-01 9.688325e-01
#>  [72,] 9.271965e-01 9.447708e-01 9.592432e-01 9.693070e-01 9.736992e-01
#>  [73,] 9.218575e-01 9.407045e-01 9.571256e-01 9.695354e-01 9.763686e-01
#>  [74,] 9.165400e-01 9.361877e-01 9.539019e-01 9.678352e-01 9.761524e-01
#>  [75,] 9.111552e-01 9.309579e-01 9.491321e-01 9.635986e-01 9.722983e-01
#>  [76,] 9.055679e-01 9.247089e-01 9.423506e-01 9.562257e-01 9.641092e-01
#>  [77,] 8.996854e-01 9.171903e-01 9.331768e-01 9.452440e-01 9.510693e-01
#>  [78,] 8.935469e-01 9.083078e-01 9.214236e-01 9.304239e-01 9.329613e-01
#>  [79,] 8.873982e-01 8.982082e-01 9.071901e-01 9.118728e-01 9.099592e-01
#>  [80,] 8.817410e-01 8.873361e-01 8.909209e-01 8.900939e-01 8.826797e-01
#>  [81,] 8.773444e-01 8.764509e-01 8.734237e-01 8.659982e-01 8.521837e-01
#>  [82,] 8.752117e-01 8.665951e-01 8.558340e-01 8.408603e-01 8.199190e-01
#>  [83,] 8.764999e-01 8.590124e-01 8.395268e-01 8.162192e-01 7.876070e-01
#>  [84,] 8.823938e-01 8.550175e-01 8.259773e-01 7.937276e-01 7.570783e-01
#>  [85,] 8.939437e-01 8.558270e-01 8.165831e-01 7.749634e-01 7.300735e-01
#>  [86,] 9.118804e-01 8.623669e-01 8.124629e-01 7.612204e-01 7.080285e-01
#>  [87,] 9.364262e-01 8.750766e-01 8.142550e-01 7.533031e-01 6.918689e-01
#>  [88,] 9.671247e-01 8.937335e-01 8.219384e-01 7.513492e-01 6.818391e-01
#>  [89,] 1.002713e+00 9.173227e-01 8.347050e-01 7.547084e-01 6.773929e-01
#>  [90,] 1.041062e+00 9.439772e-01 8.509051e-01 7.618985e-01 6.771653e-01
#>  [91,] 1.079203e+00 9.710084e-01 8.680859e-01           NA           NA
#>  [92,] 1.113458e+00 9.950410e-01           NA           NA           NA
#>  [93,]           NA           NA           NA           NA           NA
#>  [94,]           NA           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,81]        [,82]        [,83]        [,84]        [,85]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,]           NA           NA           NA           NA           NA
#>   [8,]           NA           NA           NA           NA           NA
#>   [9,]           NA           NA           NA           NA           NA
#>  [10,]           NA           NA           NA           NA           NA
#>  [11,]           NA           NA           NA           NA           NA
#>  [12,] 2.072054e-09           NA           NA           NA           NA
#>  [13,] 3.794076e-09 4.253794e-09           NA           NA           NA
#>  [14,] 8.344438e-09 7.863787e-09 8.737396e-09           NA           NA
#>  [15,] 1.957010e-08 1.698200e-08 1.585195e-08 1.759511e-08           NA
#>  [16,] 4.602512e-08 3.875646e-08 3.319707e-08 3.091600e-08 3.470292e-08
#>  [17,] 1.060404e-07 8.863638e-08 7.342578e-08 6.236014e-08 5.850167e-08
#>  [18,] 2.375480e-07 1.988411e-07 1.631545e-07 1.332936e-07 1.129524e-07
#>  [19,] 5.164651e-07 4.343195e-07 3.564636e-07 2.875076e-07 2.325113e-07
#>  [20,] 1.089950e-06 9.218111e-07 7.596585e-07 6.117734e-07 4.860501e-07
#>  [21,] 2.234616e-06 1.901028e-06 1.575173e-06 1.272558e-06 1.006768e-06
#>  [22,] 4.455241e-06 3.811931e-06 3.176902e-06 2.579456e-06 2.044258e-06
#>  [23,] 8.646970e-06 7.438905e-06 6.235375e-06 5.091269e-06 4.052194e-06
#>  [24,] 1.635381e-05 1.414166e-05 1.191931e-05 9.787839e-06 7.831306e-06
#>  [25,] 3.016827e-05 2.621384e-05 2.221028e-05 1.833981e-05 1.475523e-05
#>  [26,] 5.433083e-05 4.742329e-05 4.037894e-05 3.351910e-05 2.711619e-05
#>  [27,] 9.560257e-05 8.380162e-05 7.168428e-05 5.980454e-05 4.863777e-05
#>  [28,] 1.644971e-04 1.447631e-04 1.243686e-04 1.042478e-04 8.521202e-05
#>  [29,] 2.769667e-04 2.446420e-04 2.110301e-04 1.776731e-04 1.459257e-04
#>  [30,] 4.566383e-04 4.047367e-04 3.504551e-04 2.962859e-04 2.444432e-04
#>  [31,] 7.376782e-04 6.559395e-04 5.699837e-04 4.837586e-04 4.008075e-04
#>  [32,] 1.168337e-03 1.041999e-03 9.084550e-04 7.738375e-04 6.437025e-04
#>  [33,] 1.815161e-03 1.623410e-03 1.419733e-03 1.213478e-03 1.013187e-03
#>  [34,] 2.767787e-03 2.481853e-03 2.176745e-03 1.866450e-03 1.563854e-03
#>  [35,] 4.144098e-03 3.724992e-03 3.275865e-03 2.817272e-03 2.368304e-03
#>  [36,] 6.095416e-03 5.491324e-03 4.841366e-03 4.175240e-03 3.520717e-03
#>  [37,] 8.811229e-03 7.954618e-03 7.029535e-03 6.078172e-03 5.140227e-03
#>  [38,] 1.252281e-02 1.132736e-02 1.003191e-02 8.695418e-03 7.373682e-03
#>  [39,] 1.750495e-02 1.586249e-02 1.407699e-02 1.222954e-02 1.039728e-02
#>  [40,] 2.407496e-02 2.185259e-02 1.942968e-02 1.691603e-02 1.441657e-02
#>  [41,] 3.258812e-02 2.962586e-02 2.638783e-02 2.302043e-02 1.966414e-02
#>  [42,] 4.342870e-02 3.953801e-02 3.527510e-02 3.083227e-02 2.639470e-02
#>  [43,] 5.699627e-02 5.195974e-02 4.642984e-02 4.065546e-02 3.487701e-02
#>  [44,] 7.368682e-02 6.725956e-02 6.018980e-02 5.279503e-02 4.538269e-02
#>  [45,] 9.386934e-02 8.578233e-02 7.687295e-02 6.754042e-02 5.817209e-02
#>  [46,] 1.178585e-01 1.078244e-01 9.675527e-02 8.514613e-02 7.347789e-02
#>  [47,] 1.458853e-01 1.336065e-01 1.200467e-01 1.058109e-01 9.148742e-02
#>  [48,] 1.780675e-01 1.632473e-01 1.468674e-01 1.296568e-01 1.123252e-01
#>  [49,] 2.143823e-01 1.967387e-01 1.772262e-01 1.567113e-01 1.360375e-01
#>  [50,] 2.546459e-01 2.339268e-01 2.110038e-01 1.868922e-01 1.625803e-01
#>  [51,] 2.984997e-01 2.745010e-01 2.479436e-01 2.200009e-01 1.918135e-01
#>  [52,] 3.454097e-01 3.179931e-01 2.876518e-01 2.557223e-01 2.235018e-01
#>  [53,] 3.946775e-01 3.637894e-01 3.296086e-01 2.936356e-01 2.573237e-01
#>  [54,] 4.454668e-01 4.111544e-01 3.731903e-01 3.332340e-01 2.928885e-01
#>  [55,] 4.968427e-01 4.592684e-01 4.177028e-01 3.739536e-01 3.297610e-01
#>  [56,] 5.478230e-01 5.072738e-01 4.624234e-01 4.152096e-01 3.674909e-01
#>  [57,] 5.974379e-01 5.543295e-01 5.066478e-01 4.564359e-01 4.056445e-01
#>  [58,] 6.447926e-01 5.996661e-01 5.497381e-01 4.971242e-01 4.438353e-01
#>  [59,] 6.891270e-01 6.426389e-01 5.911660e-01 5.368584e-01 4.817488e-01
#>  [60,] 7.298671e-01 6.827697e-01 6.305468e-01 5.753386e-01 5.191573e-01
#>  [61,] 7.666604e-01 7.197747e-01 6.676578e-01 6.123916e-01 5.559223e-01
#>  [62,] 7.993914e-01 7.535722e-01 7.024386e-01 6.479637e-01 5.919817e-01
#>  [63,] 8.281730e-01 7.842684e-01 7.349713e-01 6.820960e-01 6.273209e-01
#>  [64,] 8.533140e-01 8.121197e-01 7.654400e-01 7.148828e-01 6.619316e-01
#>  [65,] 8.752633e-01 8.374764e-01 7.940740e-01 7.464162e-01 6.957597e-01
#>  [66,] 8.945371e-01 8.607103e-01 8.210793e-01 7.767235e-01 7.286510e-01
#>  [67,] 9.116343e-01 8.821361e-01 8.465673e-01 8.057052e-01 7.603001e-01
#>  [68,] 9.269525e-01 9.019345e-01 8.704889e-01 8.330824e-01 7.902122e-01
#>  [69,] 9.407122e-01 9.200888e-01 8.925841e-01 8.583616e-01 8.176850e-01
#>  [70,] 9.529021e-01 9.363428e-01 9.123566e-01 8.808270e-01 8.418176e-01
#>  [71,] 9.632521e-01 9.501901e-01 9.290797e-01 8.995626e-01 8.615494e-01
#>  [72,] 9.712424e-01 9.608987e-01 9.418370e-01 9.135090e-01 8.757304e-01
#>  [73,] 9.761489e-01 9.675715e-01 9.495971e-01 9.215511e-01 8.832185e-01
#>  [74,] 9.771250e-01 9.692404e-01 9.513188e-01 9.226296e-01 8.829948e-01
#>  [75,] 9.733105e-01 9.649844e-01 9.460747e-01 9.158680e-01 8.742879e-01
#>  [76,] 9.639582e-01 9.540605e-01 9.331821e-01 9.006977e-01 8.566904e-01
#>  [77,] 9.485633e-01 9.360311e-01 9.123245e-01 8.769693e-01 8.302539e-01
#>  [78,] 9.269781e-01 9.108721e-01 8.836472e-01 8.450315e-01 7.955482e-01
#>  [79,] 8.994974e-01 8.790453e-01 8.478132e-01 8.057659e-01 7.536727e-01
#>  [80,] 8.668982e-01 8.415224e-01 8.060064e-01 7.605680e-01 7.062144e-01
#>  [81,] 8.304257e-01 7.997513e-01 7.598772e-01 7.112710e-01 6.551506e-01
#>  [82,] 7.917199e-01 7.555639e-01 7.114307e-01 6.600149e-01 6.027030e-01
#>  [83,] 7.526846e-01 7.110289e-01 6.628637e-01 6.090726e-01 5.511552e-01
#>  [84,] 7.153109e-01 6.682623e-01 6.163666e-01 5.606462e-01 5.026519e-01
#>  [85,] 6.814682e-01 6.292141e-01 5.739094e-01 5.166585e-01 4.589998e-01
#>  [86,] 6.526879e-01 5.954529e-01 5.370342e-01 4.785595e-01           NA
#>  [87,] 6.299616e-01 5.679761e-01 5.066815e-01           NA           NA
#>  [88,] 6.135831e-01 5.470676e-01           NA           NA           NA
#>  [89,] 6.030552e-01           NA           NA           NA           NA
#>  [90,]           NA           NA           NA           NA           NA
#>  [91,]           NA           NA           NA           NA           NA
#>  [92,]           NA           NA           NA           NA           NA
#>  [93,]           NA           NA           NA           NA           NA
#>  [94,]           NA           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,86]        [,87]        [,88]        [,89]        [,90]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,]           NA           NA           NA           NA           NA
#>   [8,]           NA           NA           NA           NA           NA
#>   [9,]           NA           NA           NA           NA           NA
#>  [10,]           NA           NA           NA           NA           NA
#>  [11,]           NA           NA           NA           NA           NA
#>  [12,]           NA           NA           NA           NA           NA
#>  [13,]           NA           NA           NA           NA           NA
#>  [14,]           NA           NA           NA           NA           NA
#>  [15,]           NA           NA           NA           NA           NA
#>  [16,]           NA           NA           NA           NA           NA
#>  [17,] 6.728925e-08           NA           NA           NA           NA
#>  [18,] 1.080080e-07 1.289742e-07           NA           NA           NA
#>  [19,] 1.982872e-07 1.959937e-07 2.458231e-07           NA           NA
#>  [20,] 3.912484e-07 3.397410e-07 3.526111e-07 4.684402e-07           NA
#>  [21,] 7.905294e-07 6.385976e-07 5.733788e-07 6.347042e-07 8.959259e-07
#>  [22,] 1.591915e-06 1.241923e-06 1.018950e-06 9.639291e-07 1.152268e-06
#>  [23,] 3.153987e-06 2.425507e-06 1.895704e-06 1.606513e-06 1.633922e-06
#>  [24,] 6.114165e-06 4.683363e-06 3.576323e-06 2.836265e-06 2.537250e-06
#>  [25,] 1.157323e-05 8.874794e-06 6.714058e-06 5.136944e-06 4.211781e-06
#>  [26,] 2.137959e-05 1.645253e-05 1.242135e-05 9.338673e-06 7.261848e-06
#>  [27,] 3.855353e-05 2.980547e-05 2.254019e-05 1.682607e-05 1.270302e-05
#>  [28,] 6.790052e-05 5.275745e-05 4.003822e-05 2.984558e-05 2.219508e-05
#>  [29,] 1.168700e-04 9.126976e-05 6.957067e-05 5.194474e-05 3.837777e-05
#>  [30,] 1.967186e-04 1.543987e-04 1.182513e-04 8.857944e-05 6.533894e-05
#>  [31,] 3.240335e-04 2.555569e-04 1.966748e-04 1.479254e-04 1.092453e-04
#>  [32,] 5.226563e-04 4.141160e-04 3.202250e-04 2.419245e-04 1.791634e-04
#>  [33,] 8.260201e-04 6.573663e-04 5.106863e-04 3.875847e-04 2.880888e-04
#>  [34,] 1.279868e-03 1.022812e-03 7.981464e-04 6.085293e-04 4.541867e-04
#>  [35,] 1.945262e-03 1.560734e-03 1.223140e-03 9.367622e-04 7.022227e-04
#>  [36,] 2.901706e-03 2.336875e-03 1.838926e-03 1.414571e-03 1.065133e-03
#>  [37,] 4.250138e-03 3.435056e-03 2.713747e-03 2.096450e-03 1.585643e-03
#>  [38,] 6.115430e-03 4.959425e-03 3.932820e-03 3.050859e-03 2.317809e-03
#>  [39,] 8.647988e-03 7.035990e-03 5.599816e-03 4.361619e-03 3.328319e-03
#>  [40,] 1.202397e-02 9.813063e-03 7.837475e-03 6.128675e-03 4.697364e-03
#>  [41,] 1.644363e-02 1.346019e-02 1.078705e-02 8.467986e-03 6.518878e-03
#>  [42,] 2.212742e-02 1.816522e-02 1.460632e-02 1.151031e-02 8.899983e-03
#>  [43,] 2.930949e-02 2.412931e-02 1.946588e-02 1.539869e-02 1.195949e-02
#>  [44,] 3.822855e-02 3.155973e-02 2.554379e-02 2.028470e-02 1.582540e-02
#>  [45,] 4.911627e-02 4.066068e-02 3.301855e-02 2.632331e-02 2.063152e-02
#>  [46,] 6.218379e-02 5.162253e-02 4.206092e-02 3.366695e-02 2.651328e-02
#>  [47,] 7.760717e-02 6.461029e-02 5.282497e-02 4.245888e-02 3.360316e-02
#>  [48,] 9.551309e-02 7.975212e-02 6.543934e-02 5.282673e-02 4.202602e-02
#>  [49,] 1.159661e-01 9.712937e-02 7.999950e-02 6.487673e-02 5.189497e-02
#>  [50,] 1.389593e-01 1.167690e-01 9.656196e-02 7.868932e-02 6.330805e-02
#>  [51,] 1.644092e-01 1.386400e-01 1.151415e-01 9.431686e-02 7.634625e-02
#>  [52,] 1.921572e-01 1.626542e-01 1.357114e-01 1.117836e-01 9.107288e-02
#>  [53,] 2.219770e-01 1.886723e-01 1.582082e-01 1.310882e-01 1.075343e-01
#>  [54,] 2.535886e-01 2.165146e-01 1.825387e-01 1.522079e-01 1.257615e-01
#>  [55,] 2.866776e-01 2.459752e-01 2.085897e-01 1.751042e-01 1.457717e-01
#>  [56,] 3.209186e-01 2.768395e-01 2.362391e-01 1.997281e-01 1.675692e-01
#>  [57,] 3.559991e-01 3.088997e-01 2.653652e-01 2.260233e-01 1.911435e-01
#>  [58,] 3.916409e-01 3.419687e-01 2.958525e-01 2.539263e-01 2.164647e-01
#>  [59,] 4.276160e-01 3.758876e-01 3.275924e-01 2.833611e-01 2.434736e-01
#>  [60,] 4.637534e-01 4.105250e-01 3.604765e-01 3.142279e-01 2.720682e-01
#>  [61,] 4.999339e-01 4.457659e-01 3.943815e-01 3.463855e-01 3.020847e-01
#>  [62,] 5.360725e-01 4.814910e-01 4.291461e-01 3.796285e-01 3.332757e-01
#>  [63,] 5.720879e-01 5.175458e-01 4.645424e-01 4.136607e-01 3.652886e-01
#>  [64,] 6.078623e-01 5.537037e-01 5.002428e-01 4.480688e-01 3.976452e-01
#>  [65,] 6.431955e-01 5.896273e-01 5.357900e-01 4.823005e-01 4.297286e-01
#>  [66,] 6.777595e-01 6.248330e-01 5.705725e-01 5.156513e-01 4.607808e-01
#>  [67,] 7.110601e-01 6.586663e-01 6.038133e-01 5.472656e-01 4.899139e-01
#>  [68,] 7.424141e-01 6.902942e-01 6.345763e-01 5.761553e-01 5.161397e-01
#>  [69,] 7.709478e-01 7.187190e-01 6.617939e-01 6.012387e-01 5.384159e-01
#>  [70,] 7.956219e-01 7.428180e-01 6.843184e-01 6.214005e-01 5.557106e-01
#>  [71,] 8.152852e-01 7.614088e-01 7.009951e-01 6.355686e-01 5.670796e-01
#>  [72,] 8.287558e-01 7.733371e-01 7.107539e-01 6.428040e-01 5.717501e-01
#>  [73,] 8.349235e-01 7.775814e-01 7.127100e-01 6.423950e-01 5.692047e-01
#>  [74,] 8.328659e-01 7.733632e-01 7.062653e-01 6.339455e-01 5.592537e-01
#>  [75,] 8.219640e-01 7.602520e-01 6.911986e-01 6.174466e-01 5.420874e-01
#>  [76,] 8.020061e-01 7.382515e-01 6.677306e-01 5.933214e-01 5.182996e-01
#>  [77,] 7.732635e-01 7.078532e-01 6.365565e-01 5.624343e-01 4.888763e-01
#>  [78,] 7.365268e-01 6.700498e-01 5.988345e-01 5.260589e-01 4.551458e-01
#>  [79,] 6.930934e-01 6.262990e-01 5.561300e-01 4.858050e-01 4.186938e-01
#>  [80,] 6.447032e-01 5.784393e-01 5.103154e-01 4.435079e-01 3.812475e-01
#>  [81,] 5.934231e-01 5.285618e-01 4.634332e-01 4.010891e-01           NA
#>  [82,] 5.414907e-01 4.788471e-01 4.175345e-01           NA           NA
#>  [83,] 4.911293e-01 4.313857e-01           NA           NA           NA
#>  [84,] 4.443545e-01           NA           NA           NA           NA
#>  [85,]           NA           NA           NA           NA           NA
#>  [86,]           NA           NA           NA           NA           NA
#>  [87,]           NA           NA           NA           NA           NA
#>  [88,]           NA           NA           NA           NA           NA
#>  [89,]           NA           NA           NA           NA           NA
#>  [90,]           NA           NA           NA           NA           NA
#>  [91,]           NA           NA           NA           NA           NA
#>  [92,]           NA           NA           NA           NA           NA
#>  [93,]           NA           NA           NA           NA           NA
#>  [94,]           NA           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,91]        [,92]        [,93]        [,94]        [,95]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,]           NA           NA           NA           NA           NA
#>   [8,]           NA           NA           NA           NA           NA
#>   [9,]           NA           NA           NA           NA           NA
#>  [10,]           NA           NA           NA           NA           NA
#>  [11,]           NA           NA           NA           NA           NA
#>  [12,]           NA           NA           NA           NA           NA
#>  [13,]           NA           NA           NA           NA           NA
#>  [14,]           NA           NA           NA           NA           NA
#>  [15,]           NA           NA           NA           NA           NA
#>  [16,]           NA           NA           NA           NA           NA
#>  [17,]           NA           NA           NA           NA           NA
#>  [18,]           NA           NA           NA           NA           NA
#>  [19,]           NA           NA           NA           NA           NA
#>  [20,]           NA           NA           NA           NA           NA
#>  [21,]           NA           NA           NA           NA           NA
#>  [22,]           NA           NA           NA           NA           NA
#>  [23,] 2.120834e-06           NA           NA           NA           NA
#>  [24,] 2.822659e-06 3.962485e-06           NA           NA           NA
#>  [25,] 4.075575e-06 5.001515e-06           NA           NA           NA
#>  [26,] 6.310272e-06 6.746873e-06 9.091768e-06           NA           NA
#>  [27,] 1.025548e-05 9.713457e-06 1.158969e-05 1.686275e-05           NA
#>  [28,] 1.711064e-05 1.475342e-05 1.559109e-05 2.061803e-05           NA
#>  [29,] 2.879717e-05 2.324044e-05 2.206951e-05 2.624055e-05 3.763994e-05
#>  [30,] 4.831185e-05 3.733168e-05 3.256108e-05 3.482947e-05 4.604107e-05
#>  [31,] 8.020779e-05 6.032798e-05 4.943039e-05 4.808000e-05 5.808623e-05
#>  [32,] 1.312265e-04 9.715262e-05 7.622824e-05 6.854849e-05 7.565010e-05
#>  [33,] 2.110992e-04 1.549658e-04 1.181572e-04 1.000023e-04 1.014979e-04
#>  [34,] 3.335247e-04 2.439247e-04 1.826562e-04 1.478665e-04 1.396263e-04
#>  [35,] 5.173137e-04 3.780887e-04 2.801096e-04 2.197760e-04 1.956927e-04
#>  [36,] 7.876676e-04 5.764500e-04 4.246720e-04 3.262326e-04 2.775382e-04
#>  [37,] 1.177531e-03 8.640547e-04 6.351914e-04 4.813610e-04 3.958045e-04
#>  [38,] 1.728928e-03 1.273153e-03 9.361909e-04 7.037422e-04 5.646377e-04
#>  [39,] 2.494166e-03 1.844297e-03 1.358860e-03 1.017295e-03 8.024612e-04
#>  [40,] 3.536765e-03 2.627292e-03 1.941988e-03 1.452162e-03 1.132795e-03
#>  [41,] 4.931969e-03 3.681892e-03 2.732764e-03 2.045552e-03 1.585088e-03
#>  [42,] 6.766706e-03 5.078134e-03 3.787371e-03 2.842482e-03 2.195518e-03
#>  [43,] 9.138882e-03 6.896240e-03 5.171308e-03 3.896367e-03 3.007728e-03
#>  [44,] 1.215597e-02 9.226030e-03 6.959392e-03 5.269408e-03 4.073438e-03
#>  [45,] 1.593293e-02 1.216584e-02 9.235418e-03 7.032750e-03 5.452895e-03
#>  [46,] 2.058953e-02 1.582104e-02 1.209149e-02 9.266367e-03 7.215109e-03
#>  [47,] 2.624734e-02 2.030216e-02 1.562704e-02 1.205867e-02 9.437816e-03
#>  [48,] 3.302658e-02 2.572290e-02 1.994761e-02 1.550581e-02 1.220710e-02
#>  [49,] 4.104317e-02 3.219807e-02 2.516342e-02 1.971063e-02 1.561659e-02
#>  [50,] 5.040622e-02 3.984160e-02 3.138767e-02 2.478118e-02 1.976613e-02
#>  [51,] 6.121617e-02 4.876465e-02 3.873463e-02 3.082876e-02 2.475970e-02
#>  [52,] 7.356348e-02 5.907376e-02 4.731728e-02 3.796511e-02 3.070254e-02
#>  [53,] 8.752789e-02 7.086875e-02 5.724419e-02 4.629876e-02 3.769711e-02
#>  [54,] 1.031776e-01 8.424004e-02 6.861550e-02 5.593011e-02 4.583786e-02
#>  [55,] 1.205676e-01 9.926471e-02 8.151738e-02 6.694497e-02 5.520453e-02
#>  [56,] 1.397371e-01 1.160009e-01 9.601469e-02 7.940650e-02 6.585402e-02
#>  [57,] 1.607038e-01 1.344799e-01 1.121416e-01 9.334539e-02 7.781103e-02
#>  [58,] 1.834556e-01 1.546955e-01 1.298903e-01 1.087486e-01 9.105768e-02
#>  [59,] 2.079382e-01 1.765908e-01 1.491975e-01 1.255471e-01 1.055231e-01
#>  [60,] 2.340405e-01 2.000428e-01 1.699304e-01 1.436038e-01 1.210736e-01
#>  [61,] 2.615755e-01 2.248461e-01 1.918732e-01 1.627029e-01 1.375052e-01
#>  [62,] 2.902622e-01 2.506974e-01 2.147148e-01 1.825418e-01 1.545394e-01
#>  [63,] 3.197075e-01 2.771828e-01 2.380422e-01 2.027288e-01 1.718243e-01
#>  [64,] 3.493933e-01 3.037720e-01 2.613394e-01 2.227873e-01 1.889425e-01
#>  [65,] 3.786720e-01 3.298201e-01 2.839963e-01 2.421680e-01 2.054256e-01
#>  [66,] 4.067723e-01 3.545818e-01 3.053270e-01 2.602713e-01 2.207777e-01
#>  [67,] 4.328202e-01 3.772379e-01 3.246007e-01 2.764788e-01 2.345051e-01
#>  [68,] 4.558750e-01 3.969356e-01 3.410832e-01 2.901928e-01 2.461520e-01
#>  [69,] 4.749803e-01 4.128410e-01 3.540866e-01 3.008815e-01 2.553391e-01
#>  [70,] 4.892295e-01 4.242012e-01 3.630259e-01 3.081271e-01 2.618012e-01
#>  [71,] 4.978383e-01 4.304096e-01 3.674745e-01 3.116701e-01 2.654198e-01
#>  [72,] 5.002204e-01 4.310704e-01 3.672150e-01 3.114460e-01 2.662462e-01
#>  [73,] 4.960574e-01 4.260526e-01 3.622779e-01 3.076084e-01           NA
#>  [74,] 4.853539e-01 4.155277e-01 3.529619e-01 3.005350e-01           NA
#>  [75,] 4.684702e-01 3.999842e-01 3.398323e-01           NA           NA
#>  [76,] 4.461261e-01 3.802135e-01           NA           NA           NA
#>  [77,] 4.193716e-01 3.572676e-01           NA           NA           NA
#>  [78,] 3.895243e-01           NA           NA           NA           NA
#>  [79,]           NA           NA           NA           NA           NA
#>  [80,]           NA           NA           NA           NA           NA
#>  [81,]           NA           NA           NA           NA           NA
#>  [82,]           NA           NA           NA           NA           NA
#>  [83,]           NA           NA           NA           NA           NA
#>  [84,]           NA           NA           NA           NA           NA
#>  [85,]           NA           NA           NA           NA           NA
#>  [86,]           NA           NA           NA           NA           NA
#>  [87,]           NA           NA           NA           NA           NA
#>  [88,]           NA           NA           NA           NA           NA
#>  [89,]           NA           NA           NA           NA           NA
#>  [90,]           NA           NA           NA           NA           NA
#>  [91,]           NA           NA           NA           NA           NA
#>  [92,]           NA           NA           NA           NA           NA
#>  [93,]           NA           NA           NA           NA           NA
#>  [94,]           NA           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,96]        [,97]        [,98]       [,99] [,100]
#>   [1,]           NA           NA           NA          NA     NA
#>   [2,]           NA           NA           NA          NA     NA
#>   [3,]           NA           NA           NA          NA     NA
#>   [4,]           NA           NA           NA          NA     NA
#>   [5,]           NA           NA           NA          NA     NA
#>   [6,]           NA           NA           NA          NA     NA
#>   [7,]           NA           NA           NA          NA     NA
#>   [8,]           NA           NA           NA          NA     NA
#>   [9,]           NA           NA           NA          NA     NA
#>  [10,]           NA           NA           NA          NA     NA
#>  [11,]           NA           NA           NA          NA     NA
#>  [12,]           NA           NA           NA          NA     NA
#>  [13,]           NA           NA           NA          NA     NA
#>  [14,]           NA           NA           NA          NA     NA
#>  [15,]           NA           NA           NA          NA     NA
#>  [16,]           NA           NA           NA          NA     NA
#>  [17,]           NA           NA           NA          NA     NA
#>  [18,]           NA           NA           NA          NA     NA
#>  [19,]           NA           NA           NA          NA     NA
#>  [20,]           NA           NA           NA          NA     NA
#>  [21,]           NA           NA           NA          NA     NA
#>  [22,]           NA           NA           NA          NA     NA
#>  [23,]           NA           NA           NA          NA     NA
#>  [24,]           NA           NA           NA          NA     NA
#>  [25,]           NA           NA           NA          NA     NA
#>  [26,]           NA           NA           NA          NA     NA
#>  [27,]           NA           NA           NA          NA     NA
#>  [28,]           NA           NA           NA          NA     NA
#>  [29,]           NA           NA           NA          NA     NA
#>  [30,]           NA           NA           NA          NA     NA
#>  [31,]           NA           NA           NA          NA     NA
#>  [32,] 0.0001012196           NA           NA          NA     NA
#>  [33,] 0.0001261827           NA           NA          NA     NA
#>  [34,] 0.0001610223 0.0002192753           NA          NA     NA
#>  [35,] 0.0002100519 0.0002700020           NA          NA     NA
#>  [36,] 0.0002792679 0.0003380648           NA          NA     NA
#>  [37,] 0.0003768535 0.0004300352 0.0005699109          NA     NA
#>  [38,] 0.0005137696 0.0005547270 0.0007020211          NA     NA
#>  [39,] 0.0007044264 0.0007237753 0.0008743134          NA     NA
#>  [40,] 0.0009674222 0.0009522902 0.0010996534          NA     NA
#>  [41,] 0.0013263269 0.0012595741 0.0013944927 0.001762569     NA
#>  [42,] 0.0018104840 0.0016698787 0.0017795625 0.002171606     NA
#>  [43,] 0.0024557908 0.0022131724 0.0022805922 0.002690140     NA
#>  [44,] 0.0033054154 0.0029258753 0.0029290143 0.003346404     NA
#>  [45,] 0.0044103951 0.0038515070 0.0037626049 0.004174334     NA
#>  [46,] 0.0058300543 0.0050411810 0.0048259912 0.005214066     NA
#>  [47,] 0.0076321650 0.0065538590 0.0061709454 0.006512245     NA
#>  [48,] 0.0098927580 0.0084562655 0.0078563627 0.008122060     NA
#>  [49,] 0.0126954704 0.0108223419 0.0099478136 0.010102901     NA
#>  [50,] 0.0161302963 0.0137321076 0.0125165473 0.012519539     NA
#>  [51,] 0.0202915850 0.0172697856 0.0156378273 0.015440729     NA
#>  [52,] 0.0252751231 0.0215210575 0.0193884957 0.018937174     NA
#>  [53,] 0.0311741442 0.0265693382 0.0238436986 0.023078795     NA
#>  [54,] 0.0380741487 0.0324910181 0.0290727683 0.027931353     NA
#>  [55,] 0.0460464955 0.0393497078 0.0351343470 0.033552512     NA
#>  [56,] 0.0551408526 0.0471896501 0.0420709518 0.039987563     NA
#>  [57,] 0.0653767736 0.0560286261 0.0499033201 0.047265102     NA
#>  [58,] 0.0767348836 0.0658508642 0.0586250146 0.055393085     NA
#>  [59,] 0.0891484048 0.0766006486 0.0681978995 0.064355745     NA
#>  [60,] 0.1024959831 0.0881774826 0.0785491875 0.074111899     NA
#>  [61,] 0.1165969644 0.1004337531 0.0895707805          NA     NA
#>  [62,] 0.1312103508 0.1131758365 0.1011215510          NA     NA
#>  [63,] 0.1460386020 0.1261694367 0.1130330205          NA     NA
#>  [64,] 0.1607371919 0.1391496412 0.1251185717          NA     NA
#>  [65,] 0.1749303681 0.1518357166           NA          NA     NA
#>  [66,] 0.1882329030 0.1639500617           NA          NA     NA
#>  [67,] 0.2002768181 0.1752400618           NA          NA     NA
#>  [68,] 0.2107411921           NA           NA          NA     NA
#>  [69,] 0.2193823497           NA           NA          NA     NA
#>  [70,]           NA           NA           NA          NA     NA
#>  [71,]           NA           NA           NA          NA     NA
#>  [72,]           NA           NA           NA          NA     NA
#>  [73,]           NA           NA           NA          NA     NA
#>  [74,]           NA           NA           NA          NA     NA
#>  [75,]           NA           NA           NA          NA     NA
#>  [76,]           NA           NA           NA          NA     NA
#>  [77,]           NA           NA           NA          NA     NA
#>  [78,]           NA           NA           NA          NA     NA
#>  [79,]           NA           NA           NA          NA     NA
#>  [80,]           NA           NA           NA          NA     NA
#>  [81,]           NA           NA           NA          NA     NA
#>  [82,]           NA           NA           NA          NA     NA
#>  [83,]           NA           NA           NA          NA     NA
#>  [84,]           NA           NA           NA          NA     NA
#>  [85,]           NA           NA           NA          NA     NA
#>  [86,]           NA           NA           NA          NA     NA
#>  [87,]           NA           NA           NA          NA     NA
#>  [88,]           NA           NA           NA          NA     NA
#>  [89,]           NA           NA           NA          NA     NA
#>  [90,]           NA           NA           NA          NA     NA
#>  [91,]           NA           NA           NA          NA     NA
#>  [92,]           NA           NA           NA          NA     NA
#>  [93,]           NA           NA           NA          NA     NA
#>  [94,]           NA           NA           NA          NA     NA
#>  [95,]           NA           NA           NA          NA     NA
#>  [96,]           NA           NA           NA          NA     NA
#>  [97,]           NA           NA           NA          NA     NA
#>  [98,]           NA           NA           NA          NA     NA
#>  [99,]           NA           NA           NA          NA     NA
#> [100,]           NA           NA           NA          NA     NA
#> 
#> $kernel
#> [1] "poussin"
#> 
#> $halfwidth
#> [1] 30
#> 
#> attr(,"class")
#> [1] "list"        "sph_density"

# Kamb's method
density(x = test, n = 100, sigma = 3)
#> $x
#>   [1] -1.00000000 -0.97979798 -0.95959596 -0.93939394 -0.91919192 -0.89898990
#>   [7] -0.87878788 -0.85858586 -0.83838384 -0.81818182 -0.79797980 -0.77777778
#>  [13] -0.75757576 -0.73737374 -0.71717172 -0.69696970 -0.67676768 -0.65656566
#>  [19] -0.63636364 -0.61616162 -0.59595960 -0.57575758 -0.55555556 -0.53535354
#>  [25] -0.51515152 -0.49494949 -0.47474747 -0.45454545 -0.43434343 -0.41414141
#>  [31] -0.39393939 -0.37373737 -0.35353535 -0.33333333 -0.31313131 -0.29292929
#>  [37] -0.27272727 -0.25252525 -0.23232323 -0.21212121 -0.19191919 -0.17171717
#>  [43] -0.15151515 -0.13131313 -0.11111111 -0.09090909 -0.07070707 -0.05050505
#>  [49] -0.03030303 -0.01010101  0.01010101  0.03030303  0.05050505  0.07070707
#>  [55]  0.09090909  0.11111111  0.13131313  0.15151515  0.17171717  0.19191919
#>  [61]  0.21212121  0.23232323  0.25252525  0.27272727  0.29292929  0.31313131
#>  [67]  0.33333333  0.35353535  0.37373737  0.39393939  0.41414141  0.43434343
#>  [73]  0.45454545  0.47474747  0.49494949  0.51515152  0.53535354  0.55555556
#>  [79]  0.57575758  0.59595960  0.61616162  0.63636364  0.65656566  0.67676768
#>  [85]  0.69696970  0.71717172  0.73737374  0.75757576  0.77777778  0.79797980
#>  [91]  0.81818182  0.83838384  0.85858586  0.87878788  0.89898990  0.91919192
#>  [97]  0.93939394  0.95959596  0.97979798  1.00000000
#> 
#> $y
#>   [1] -1.00000000 -0.97979798 -0.95959596 -0.93939394 -0.91919192 -0.89898990
#>   [7] -0.87878788 -0.85858586 -0.83838384 -0.81818182 -0.79797980 -0.77777778
#>  [13] -0.75757576 -0.73737374 -0.71717172 -0.69696970 -0.67676768 -0.65656566
#>  [19] -0.63636364 -0.61616162 -0.59595960 -0.57575758 -0.55555556 -0.53535354
#>  [25] -0.51515152 -0.49494949 -0.47474747 -0.45454545 -0.43434343 -0.41414141
#>  [31] -0.39393939 -0.37373737 -0.35353535 -0.33333333 -0.31313131 -0.29292929
#>  [37] -0.27272727 -0.25252525 -0.23232323 -0.21212121 -0.19191919 -0.17171717
#>  [43] -0.15151515 -0.13131313 -0.11111111 -0.09090909 -0.07070707 -0.05050505
#>  [49] -0.03030303 -0.01010101  0.01010101  0.03030303  0.05050505  0.07070707
#>  [55]  0.09090909  0.11111111  0.13131313  0.15151515  0.17171717  0.19191919
#>  [61]  0.21212121  0.23232323  0.25252525  0.27272727  0.29292929  0.31313131
#>  [67]  0.33333333  0.35353535  0.37373737  0.39393939  0.41414141  0.43434343
#>  [73]  0.45454545  0.47474747  0.49494949  0.51515152  0.53535354  0.55555556
#>  [79]  0.57575758  0.59595960  0.61616162  0.63636364  0.65656566  0.67676768
#>  [85]  0.69696970  0.71717172  0.73737374  0.75757576  0.77777778  0.79797980
#>  [91]  0.81818182  0.83838384  0.85858586  0.87878788  0.89898990  0.91919192
#>  [97]  0.93939394  0.95959596  0.97979798  1.00000000
#> 
#> $density
#>        [,1]     [,2]     [,3]      [,4]      [,5]      [,6]      [,7]      [,8]
#>   [1,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [2,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [3,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [4,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [5,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [6,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [7,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [8,]   NA       NA       NA        NA        NA        NA        NA        NA
#>   [9,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [10,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [11,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [12,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [13,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [14,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [15,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [16,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [17,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [18,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [19,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [20,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [21,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [22,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [23,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [24,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [25,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [26,]   NA       NA       NA        NA        NA        NA        NA  2.222964
#>  [27,]   NA       NA       NA        NA        NA        NA  2.303466  2.290630
#>  [28,]   NA       NA       NA        NA        NA        NA  2.374543  2.361861
#>  [29,]   NA       NA       NA        NA        NA  2.450810  2.449154  2.436394
#>  [30,]   NA       NA       NA        NA        NA  2.527686  2.526997  2.513874
#>  [31,]   NA       NA       NA        NA        NA  2.607692  2.607699  2.593890
#>  [32,]   NA       NA       NA        NA  2.677512  2.690474  2.690857  2.676021
#>  [33,]   NA       NA       NA        NA  2.761347  2.775679  2.776087  2.759888
#>  [34,]   NA       NA       NA  2.820042  2.847650  2.863002  2.863079  2.845204
#>  [35,]   NA       NA       NA  2.906700  2.936228  2.952236  2.951642  2.931819
#>  [36,]   NA       NA       NA  2.995913  3.027009  3.043318  3.041747  3.019765
#>  [37,]   NA       NA 3.042701  3.087761  3.120080  3.136367  3.133571  3.109293
#>  [38,]   NA       NA 3.135340  3.182492  3.215721  3.231721  3.227524  3.200898
#>  [39,]   NA       NA 3.231572  3.280550  3.314433  3.329954  3.324269  3.295341
#>  [40,]   NA       NA 3.331989  3.382586  3.416948  3.431889  3.424731  3.393648
#>  [41,]   NA 3.371147 3.437369  3.489468  3.524232  3.538603  3.530092  3.497112
#>  [42,]   NA 3.479825 3.548680  3.602271  3.637478  3.651405  3.641782  3.607266
#>  [43,]   NA 3.595461 3.667058  3.722262  3.758083  3.771821  3.761443  3.725862
#>  [44,]   NA 3.719194 3.793785  3.850867  3.887614  3.901551  3.890898  3.854825
#>  [45,]   NA 3.852258 3.930252  3.989631  4.027768  4.042430  4.032102  3.996211
#>  [46,]   NA 3.995935 4.077911  4.140174  4.180319  4.196372  4.187087  4.152147
#>  [47,]   NA 4.151510 4.238227  4.304133  4.347062  4.365310  4.357903  4.324769
#>  [48,]   NA 4.320214 4.412617  4.483100  4.529749  4.551134  4.546550  4.516162
#>  [49,]   NA 4.503169 4.602391  4.678562  4.730023  4.755621  4.754914  4.728293
#>  [50,]   NA 4.701330 4.808691  4.891833  4.949355  4.980374  4.984701  4.962942
#>  [51,]   NA 4.915424 5.032426  5.123995  5.188977  5.226752  5.237373  5.221642
#>  [52,]   NA 5.145895 5.274220  5.375835  5.449823  5.495812  5.514083  5.505619
#>  [53,]   NA 5.392855 5.534350  5.647788  5.732470  5.788252  5.815625  5.815739
#>  [54,]   NA 5.656039 5.812708  5.939894  6.037091  6.104360  6.142383  6.152457
#>  [55,]   NA 5.934764 6.108753  6.251750  6.363409  6.443972  6.494285  6.515777
#>  [56,]   NA 6.227905 6.421483  6.582479  6.710667  6.806437  6.870776  6.905221
#>  [57,]   NA 6.533870 6.749414  6.930706  7.077599  7.190593  7.270784  7.319799
#>  [58,]   NA 6.850597 7.090563  7.294543  7.462415  7.594745  7.692709  7.757995
#>  [59,]   NA 7.175547 7.442448  7.671581  7.862791  8.016662  8.134408  8.217756
#>  [60,]   NA 7.505726 7.802100  8.058902  8.275878  8.453573  8.593200  8.696491
#>  [61,]   NA       NA 8.166077  8.453088  8.698308  8.902181  9.065868  9.191073
#>  [62,]   NA       NA 8.530497  8.850250  9.126217  9.358676  9.548678  9.697859
#>  [63,]   NA       NA 8.891080  9.246063  9.555281  9.818766 10.037401 10.212705
#>  [64,]   NA       NA 9.243204  9.635816  9.980752 10.277715 10.527346 10.730995
#>  [65,]   NA       NA       NA 10.014471 10.397515 10.730383 11.013400 11.247679
#>  [66,]   NA       NA       NA 10.376729 10.800149 11.171291 11.490075 11.757315
#>  [67,]   NA       NA       NA 10.717121 11.183004 11.594680 11.951574 12.254118
#>  [68,]   NA       NA       NA        NA 11.540287 11.994595 12.391854 12.732027
#>  [69,]   NA       NA       NA        NA 11.866161 12.364974 12.804711 13.184774
#>  [70,]   NA       NA       NA        NA        NA 12.699752 13.183874 13.605967
#>  [71,]   NA       NA       NA        NA        NA 12.992977 13.523109 13.989188
#>  [72,]   NA       NA       NA        NA        NA 13.238940 13.816344 14.328098
#>  [73,]   NA       NA       NA        NA        NA        NA 14.057796 14.616569
#>  [74,]   NA       NA       NA        NA        NA        NA 14.242123 14.848810
#>  [75,]   NA       NA       NA        NA        NA        NA        NA 15.019527
#>  [76,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [77,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [78,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [79,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [80,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [81,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [82,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [83,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [84,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [85,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [86,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [87,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [88,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [89,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [90,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [91,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [92,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [93,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [94,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [95,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [96,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [97,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [98,]   NA       NA       NA        NA        NA        NA        NA        NA
#>  [99,]   NA       NA       NA        NA        NA        NA        NA        NA
#> [100,]   NA       NA       NA        NA        NA        NA        NA        NA
#>             [,9]     [,10]     [,11]     [,12]     [,13]     [,14]     [,15]
#>   [1,]        NA        NA        NA        NA        NA        NA        NA
#>   [2,]        NA        NA        NA        NA        NA        NA        NA
#>   [3,]        NA        NA        NA        NA        NA        NA        NA
#>   [4,]        NA        NA        NA        NA        NA        NA        NA
#>   [5,]        NA        NA        NA        NA        NA        NA        NA
#>   [6,]        NA        NA        NA        NA        NA        NA        NA
#>   [7,]        NA        NA        NA        NA        NA        NA        NA
#>   [8,]        NA        NA        NA        NA        NA        NA        NA
#>   [9,]        NA        NA        NA        NA        NA        NA        NA
#>  [10,]        NA        NA        NA        NA        NA        NA        NA
#>  [11,]        NA        NA        NA        NA        NA        NA        NA
#>  [12,]        NA        NA        NA        NA        NA        NA        NA
#>  [13,]        NA        NA        NA        NA        NA        NA        NA
#>  [14,]        NA        NA        NA        NA        NA        NA        NA
#>  [15,]        NA        NA        NA        NA        NA        NA        NA
#>  [16,]        NA        NA        NA        NA        NA        NA        NA
#>  [17,]        NA        NA        NA        NA        NA        NA  1.531771
#>  [18,]        NA        NA        NA        NA        NA  1.612719  1.560912
#>  [19,]        NA        NA        NA        NA  1.694516  1.645670  1.589431
#>  [20,]        NA        NA        NA  1.776866  1.731826  1.678871  1.617872
#>  [21,]        NA        NA  1.859263  1.818912  1.770225  1.712836  1.646758
#>  [22,]        NA        NA  1.906210  1.862814  1.810173  1.748027  1.676566
#>  [23,]        NA  1.992770  1.955677  1.908960  1.852046  1.784828  1.707704
#>  [24,]  2.077451  2.047600  2.007960  1.957620  1.896116  1.823526  1.740491
#>  [25,]  2.137189  2.105683  2.063221  2.008945  1.942541  1.864309  1.775149
#>  [26,]  2.200473  2.167070  2.121486  2.062960  1.991369  1.907257  1.811806
#>  [27,]  2.267252  2.231671  2.182652  2.119577  2.042541  1.952360  1.850506
#>  [28,]  2.337337  2.299271  2.246509  2.178611  2.095918  1.999535  1.891227
#>  [29,]  2.410427  2.369561  2.312765  2.239809  2.151304  2.048650  1.933909
#>  [30,]  2.486143  2.442169  2.381080  2.302886  2.208480  2.099562  1.978489
#>  [31,]  2.564070  2.516704  2.451113  2.367564  2.267245  2.152156  2.024936
#>  [32,]  2.643802  2.592800  2.522558  2.433616  2.327458  2.206379  2.073289
#>  [33,]  2.724991  2.670167  2.595199  2.500910  2.389080  2.262288  2.123695
#>  [34,]  2.807399  2.748634  2.668949  2.569453  2.452214  2.320079  2.176439
#>  [35,]  2.890940  2.828196  2.743895  2.639427  2.517138  2.380122  2.231976
#>  [36,]  2.975723  2.909052  2.820329  2.711222  2.584336  2.442988  2.290953
#>  [37,]  3.062087  2.991634  2.898783  2.785463  2.654518  2.509464  2.354220
#>  [38,]  3.150621  3.076631  2.980038  2.863020  2.728632  2.580560  2.422838
#>  [39,]  3.242186  3.164998  3.065139  2.945015  2.807868  2.657516  2.498078
#>  [40,]  3.337908  3.257956  3.155391  3.032821  2.893645  2.741785  2.581407
#>  [41,]  3.439177  3.356981  3.252340  3.128039  2.987601  2.835019  2.674473
#>  [42,]  3.547625  3.463785  3.357759  3.232480  3.091566  2.939044  2.779077
#>  [43,]  3.665092  3.580277  3.473605  3.348128  3.207525  3.055825  2.897144
#>  [44,]  3.793587  3.708528  3.601984  3.477100  3.337581  3.187430  3.030683
#>  [45,]  3.935241  3.850717  3.745100  3.621596  3.483909  3.335983  3.181749
#>  [46,]  4.092248  4.009079  3.905202  3.783852  3.648706  3.503622  3.352399
#>  [47,]  4.266806  4.185846  4.084524  3.966082  3.834139  3.692445  3.544648
#>  [48,]  4.461056  4.383182  4.285228  4.170419  4.042293  3.904467  3.760421
#>  [49,]  4.677012  4.603124  4.509345  4.398862  4.275113  4.141564  4.001512
#>  [50,]  4.916501  4.847516  4.758713  4.653220  4.534358  4.405430  4.269537
#>  [51,]  5.181102  5.117955  5.034922  4.935057  4.821550  4.697528  4.565893
#>  [52,]  5.472085  5.415733  5.339264  5.245644  5.137924  5.019051  4.891722
#>  [53,]  5.790363  5.741787  5.672679  5.585913  5.484390  5.370879  5.247871
#>  [54,]  6.136443  6.096655  6.035722  5.956417  5.861496  5.753546  5.634861
#>  [55,]  6.510384  6.480437  6.428517  6.357298  6.269392  6.167209  6.052857
#>  [56,]  6.911771  6.892765  6.850735  6.788257  6.707804  6.611622  6.501644
#>  [57,]  7.339684  7.332779  7.301567  7.248530  7.176014  7.086114  6.980604
#>  [58,]  7.792685  7.799111  7.779709  7.736877  7.672844  7.589574  7.488701
#>  [59,]  8.268804  8.289872  8.283352  8.251566  8.196644  8.120437  8.024466
#>  [60,]  8.765542  8.802655  8.810179  8.790373  8.745287  8.676683  8.585993
#>  [61,]  9.279869  9.334531  9.357367  9.350584  9.316173  9.255832  9.170932
#>  [62,]  9.808244  9.882065  9.921596  9.929001  9.906231  9.854948  9.776495
#>  [63,] 10.346622 10.441331 10.499063 10.521954 10.511934 10.470654 10.399461
#>  [64,] 10.890490 11.007932 11.085505 11.125322 11.129311 11.099140 11.036189
#>  [65,] 11.434890 11.577028 11.676218 11.734553 11.753973 11.736185 11.682637
#>  [66,] 11.974462 12.143372 12.266092 12.344691 12.381131 12.377180 12.334381
#>  [67,] 12.503486 12.701348 12.849645 12.950412 13.005634 13.017157 12.986642
#>  [68,] 13.015940 13.245019 13.421064 13.546054 13.621994 13.650816 13.634316
#>  [69,] 13.505557 13.768180 13.974253 14.125666 14.224430 14.272560 14.272002
#>  [70,] 13.965905 14.264426 14.502888 14.683051 14.806905 14.876536 14.894042
#>  [71,] 14.390468 14.727221 15.000480 15.211822 15.363174 15.456672 15.494553
#>  [72,] 14.772742 15.149984 15.460452 15.705467 15.886842 16.006724 16.067470
#>  [73,] 15.106351 15.526191 15.876218 16.157417 16.371419 16.520330 16.606588
#>  [74,] 15.385171 15.849487 16.241290 16.561137 16.810396 16.991064 17.105609
#>  [75,] 15.603468 16.113811 16.549387 16.910222 17.197329 17.412514 17.558205
#>  [76,] 15.756053 16.313543 16.794566 17.198513 17.525938 17.778360 17.958083
#>  [77,] 15.838447 16.443658 16.971370 17.420230 17.790223 18.082476 18.299068
#>  [78,]        NA 16.499893 17.074985 17.570120 17.984601 18.319048 18.575209
#>  [79,]        NA        NA 17.101413 17.643621 18.104055 18.482713 18.780892
#>  [80,]        NA        NA 17.047640 17.637034 18.144305 18.568717 18.910995
#>  [81,]        NA        NA        NA 17.547700 18.101985 18.573086 18.961039
#>  [82,]        NA        NA        NA        NA 17.974818 18.492808 18.927378
#>  [83,]        NA        NA        NA        NA        NA 18.326019 18.807380
#>  [84,]        NA        NA        NA        NA        NA        NA 18.599615
#>  [85,]        NA        NA        NA        NA        NA        NA        NA
#>  [86,]        NA        NA        NA        NA        NA        NA        NA
#>  [87,]        NA        NA        NA        NA        NA        NA        NA
#>  [88,]        NA        NA        NA        NA        NA        NA        NA
#>  [89,]        NA        NA        NA        NA        NA        NA        NA
#>  [90,]        NA        NA        NA        NA        NA        NA        NA
#>  [91,]        NA        NA        NA        NA        NA        NA        NA
#>  [92,]        NA        NA        NA        NA        NA        NA        NA
#>  [93,]        NA        NA        NA        NA        NA        NA        NA
#>  [94,]        NA        NA        NA        NA        NA        NA        NA
#>  [95,]        NA        NA        NA        NA        NA        NA        NA
#>  [96,]        NA        NA        NA        NA        NA        NA        NA
#>  [97,]        NA        NA        NA        NA        NA        NA        NA
#>  [98,]        NA        NA        NA        NA        NA        NA        NA
#>  [99,]        NA        NA        NA        NA        NA        NA        NA
#> [100,]        NA        NA        NA        NA        NA        NA        NA
#>            [,16]     [,17]     [,18]     [,19]     [,20]     [,21]     [,22]
#>   [1,]        NA        NA        NA        NA        NA        NA        NA
#>   [2,]        NA        NA        NA        NA        NA        NA        NA
#>   [3,]        NA        NA        NA        NA        NA        NA        NA
#>   [4,]        NA        NA        NA        NA        NA        NA        NA
#>   [5,]        NA        NA        NA        NA        NA        NA        NA
#>   [6,]        NA        NA        NA        NA        NA        NA        NA
#>   [7,]        NA        NA        NA        NA        NA        NA        NA
#>   [8,]        NA        NA        NA        NA        NA        NA        NA
#>   [9,]        NA        NA        NA        NA        NA        NA        NA
#>  [10,]        NA        NA        NA        NA        NA        NA        NA
#>  [11,]        NA        NA        NA        NA        NA  1.063636  1.008871
#>  [12,]        NA        NA        NA        NA  1.140046  1.084264  1.025346
#>  [13,]        NA        NA        NA  1.216995  1.160586  1.100475  1.037254
#>  [14,]        NA        NA  1.294523  1.237923  1.177026  1.112403  1.044779
#>  [15,]        NA  1.372741  1.316436  1.255219  1.189618  1.120348  1.048276
#>  [16,]  1.451787  1.396329  1.335327  1.269244  1.198765  1.124762  1.048248
#>  [17,]  1.477786  1.417621  1.351644  1.280483  1.204995  1.126220  1.045311
#>  [18,]  1.502301  1.437126  1.365925  1.289512  1.208929  1.125381  1.040159
#>  [19,]  1.525875  1.455409  1.378768  1.296968  1.211241  1.122953  1.033524
#>  [20,]  1.549065  1.473057  1.390797  1.303512  1.212624  1.119654  1.026139
#>  [21,]  1.572418  1.490648  1.402625  1.309791  1.213753  1.116179  1.018707
#>  [22,]  1.596441  1.508723  1.414828  1.316412  1.215259  1.113173  1.011880
#>  [23,]  1.621572  1.527758  1.427917  1.323916  1.217707  1.111216  1.006242
#>  [24,]  1.648169  1.548149  1.442326  1.332769  1.221587  1.110814  1.002307
#>  [25,]  1.676497  1.570206  1.458405  1.343357  1.227313  1.112400  1.000517
#>  [26,]  1.706734  1.594155  1.476427  1.355992  1.235230  1.116343  1.001260
#>  [27,]  1.738980  1.620153  1.496600  1.370928  1.245630  1.122966  1.004880
#>  [28,]  1.773277  1.648306  1.519088  1.388381  1.258771  1.132565  1.011700
#>  [29,]  1.809639  1.678695  1.544037  1.408553  1.274907  1.145430  1.022045
#>  [30,]  1.848080  1.711410  1.571605  1.431663  1.294307  1.161876  1.036261
#>  [31,]  1.888653  1.746581  1.601993  1.457974  1.317287  1.182260  1.054742
#>  [32,]  1.931484  1.784414  1.635475  1.487822  1.344232  1.207010  1.077943
#>  [33,]  1.976802  1.825216  1.672427  1.521637  1.375619  1.236636  1.106400
#>  [34,]  2.024977  1.869425  1.713349  1.559967  1.412032  1.271746  1.140738
#>  [35,]  2.076537  1.917635  1.758881  1.603492  1.454175  1.313059  1.181675
#>  [36,]  2.132192  1.970605  1.809820  1.653029  1.502877  1.361402  1.230028
#>  [37,]  2.192842  2.029269  1.867122  1.709542  1.559094  1.417712  1.286706
#>  [38,]  2.259582  2.094742  1.931902  1.774134  1.623903  1.483031  1.352704
#>  [39,]  2.333698  2.168305  2.005426  1.848038  1.698495  1.558493  1.429089
#>  [40,]  2.416652  2.251403  2.089098  1.932608  1.784157  1.645310  1.516994
#>  [41,]  2.510070  2.345616  2.184444  2.029296  1.882260  1.744761  1.617595
#>  [42,]  2.615708  2.452642  2.293085  2.139635  1.994235  1.858169  1.732102
#>  [43,]  2.735431  2.574267  2.416712  2.265213  2.121556  1.986884  1.861740
#>  [44,]  2.871172  2.712332  2.557063  2.407647  2.265716  2.132270  2.007734
#>  [45,]  3.024897  2.868700  2.715884  2.568561  2.428205  2.295680  2.171302
#>  [46,]  3.198569  3.045223  2.894906  2.749555  2.610489  2.478443  2.353635
#>  [47,]  3.394099  3.243701  3.095808  2.952182  2.813991  2.681850  2.555892
#>  [48,]  3.613315  3.465850  3.320190  3.177921  3.040067  2.907135  2.779189
#>  [49,]  3.857914  3.713266  3.569540  3.428152  3.289990  3.155465  3.024590
#>  [50,]  4.129427  3.987391  3.845207  3.704132  3.564927  3.427923  3.293100
#>  [51,]  4.429181  4.289476  4.148372  4.006971  3.865923  3.725494  3.585650
#>  [52,]  4.758263  4.620556  4.480017  4.337607  4.193879  4.049050  3.903092
#>  [53,]  5.117487  4.981414  4.840903  4.696785  4.549531  4.399329  4.246177
#>  [54,]  5.507363  5.372557  5.231540  5.085028  4.933428  4.776919  4.615538
#>  [55,]  5.928070  5.794186  5.652161  5.502616  5.345910  5.182228  5.011672
#>  [56,]  6.379432  6.246172  6.102701  5.949559  5.787078  5.615467  5.434906
#>  [57,]  6.860894  6.728038  6.582770  6.425575  6.256772  6.076612  5.885372
#>  [58,]  7.371505  7.238931  7.091635  6.930063  6.754542  6.565383  6.362973
#>  [59,]  7.909905  7.777615  7.628196  7.462079  7.279621  7.081207  6.867348
#>  [60,]  8.474314  8.342450  8.190973  8.020323  7.830904  7.623192  7.397836
#>  [61,]  9.062526  8.931388  8.778094  8.603114  8.406921  8.190099  7.953444
#>  [62,]  9.671909  9.541971  9.387286  9.208382  9.005825  8.780321  8.532820
#>  [63,] 10.299411 10.171326 10.015871  9.833662  9.625376  9.391859  9.134227
#>  [64,] 10.941571 10.816180 10.660777 10.476093 10.262940 10.022322  9.755527
#>  [65,] 11.594530 11.472868 11.318540 11.132423 10.915490 10.668916 10.394175
#>  [66,] 12.254056 12.137353 11.985326 11.799027 11.579614 11.328455 11.047217
#>  [67,] 12.915564 12.805250 12.656949 12.471921 12.251537 11.997375 11.711309
#>  [68,] 13.574148 13.471850 13.328900 13.146794 12.927143 12.671757 12.382729
#>  [69,] 14.224609 14.132154 13.996373 13.819032 13.602005 13.347356 13.057412
#>  [70,] 14.861488 14.780902 14.654303 14.483753 14.271416 14.019632 13.730977
#>  [71,] 15.479098 15.412604 15.297392 15.135840 14.930427 14.683788 14.398769
#>  [72,] 16.071566 16.021578 15.920142 15.769969 15.573873 15.334804 15.055892
#>  [73,] 16.632861 16.601979 16.516889 16.380646 16.196410 15.967468 15.697246
#>  [74,] 17.156843 17.147833 17.081829 16.962227 16.792542 16.576404 16.317555
#>  [75,] 17.637305 17.653079 17.609053 17.508952 17.356642 17.156101 16.911395
#>  [76,] 18.068031 18.111608 18.092579 18.014967 17.882976 17.700927 17.473213
#>  [77,] 18.442859 18.517321 18.526394 18.474360 18.365730 18.205154 17.997346
#>  [78,] 18.755773 18.864193 18.904508 18.881199 18.799040 18.662980 18.478039
#>  [79,] 19.001000 19.146361 19.221024 19.229589 19.177034 19.068563 18.909471
#>  [80,] 19.173141 19.358234 19.470228 19.513747 19.493893 19.416064 19.285791
#>  [81,] 19.267317 19.494629 19.646710 19.728100 19.743933 19.699723 19.601176
#>  [82,] 19.279347 19.550926 19.745504 19.867418 19.921720 19.913951 19.849915
#>  [83,] 19.205929 19.523254 19.762264 19.926966 20.022212 20.053458 20.026521
#>  [84,] 19.044837 19.408681 19.693453 19.902694 20.040931 20.113418 20.125878
#>  [85,] 18.795107 19.205420 19.536548 19.791440 19.974166 20.089655 20.143424
#>  [86,]        NA 18.913009 19.290240 19.591135 19.819183 19.978860 20.075358
#>  [87,]        NA        NA 18.954619 19.301011 19.574439 19.778807 19.918859
#>  [88,]        NA        NA        NA 18.921772 19.239781 19.488565 19.672308
#>  [89,]        NA        NA        NA        NA 18.816592 19.108680 19.335492
#>  [90,]        NA        NA        NA        NA        NA 18.641299 18.909753
#>  [91,]        NA        NA        NA        NA        NA        NA        NA
#>  [92,]        NA        NA        NA        NA        NA        NA        NA
#>  [93,]        NA        NA        NA        NA        NA        NA        NA
#>  [94,]        NA        NA        NA        NA        NA        NA        NA
#>  [95,]        NA        NA        NA        NA        NA        NA        NA
#>  [96,]        NA        NA        NA        NA        NA        NA        NA
#>  [97,]        NA        NA        NA        NA        NA        NA        NA
#>  [98,]        NA        NA        NA        NA        NA        NA        NA
#>  [99,]        NA        NA        NA        NA        NA        NA        NA
#> [100,]        NA        NA        NA        NA        NA        NA        NA
#>             [,23]      [,24]      [,25]      [,26]      [,27]      [,28]
#>   [1,]         NA         NA         NA         NA         NA         NA
#>   [2,]         NA         NA         NA         NA         NA         NA
#>   [3,]         NA         NA         NA         NA         NA         NA
#>   [4,]         NA         NA         NA         NA         NA         NA
#>   [5,]         NA         NA         NA         NA         NA         NA
#>   [6,]         NA         NA         NA         NA         NA         NA
#>   [7,]         NA         NA         NA         NA  0.6706787  0.6221995
#>   [8,]         NA         NA         NA  0.7382616  0.6867505  0.6351324
#>   [9,]         NA  0.8610974  0.8077958  0.7534366  0.6986088  0.6439146
#>  [10,]  0.9344333  0.8789550  0.8219674  0.7641030  0.7060219  0.6483833
#>  [11,]  0.9515093  0.8921460  0.8314506  0.7701379  0.7089349  0.6485494
#>  [12,]  0.9638923  0.9006028  0.8362422  0.7716039  0.7074735  0.6445946
#>  [13,]  0.9716411  0.9044459  0.8365254  0.7687437  0.7019320  0.6368558
#>  [14,]  0.9749979  0.9039763  0.8326563  0.7619604  0.6927510  0.6257997
#>  [15,]  0.9743721  0.8996541  0.8251379  0.7517896  0.6804872  0.6119922
#>  [16,]  0.9703126  0.8920670  0.8145865  0.7388648  0.6657789  0.5960649
#>  [17,]  0.9634723  0.8818938  0.8016946  0.7238804  0.6493109  0.5786824
#>  [18,]  0.9545690  0.8698649  0.7871939  0.7075570  0.6317824  0.5605136
#>  [19,]  0.9443476  0.8567267  0.7718205  0.6906104  0.6138794  0.5422067
#>  [20,]  0.9335454  0.8432095  0.7562875  0.6737267  0.5962531  0.5243728
#>  [21,]  0.9228641  0.8300032  0.7412628  0.6575443  0.5795063  0.5075741
#>  [22,]  0.9129504  0.8177403  0.7273572  0.6426450  0.5641865  0.4923202
#>  [23,]  0.9043847  0.8069883  0.7151179  0.6295503  0.5507854  0.4790701
#>  [24,]  0.8976780  0.7982495  0.7050317  0.6187263  0.5397446  0.4682385
#>  [25,]  0.8932779  0.7919673  0.6975325  0.6105927  0.5314657  0.4602066
#>  [26,]  0.8915797  0.7885396  0.6930147  0.6055357  0.5263237  0.4553352
#>  [27,]  0.8929428  0.7883342  0.6918490  0.6039242  0.5246813  0.4539777
#>  [28,]  0.8977109  0.7917083  0.6944001  0.6061253  0.5269040  0.4564946
#>  [29,]  0.9062322  0.7990274  0.7010445  0.6125210  0.5333742  0.4632648
#>  [30,]  0.9188805  0.8106838  0.7121863  0.6235212  0.5445031  0.4746960
#>  [31,]  0.9360736  0.8271127  0.7282712  0.6395760  0.5607392  0.4912309
#>  [32,]  0.9582894  0.8488056  0.7497967  0.6611828  0.5825746  0.5133512
#>  [33,]  0.9860779  0.8763191  0.7773190  0.6888906  0.6105459  0.5415768
#>  [34,]  1.0200692  0.9102803  0.8114550  0.7233006  0.6452332  0.5764629
#>  [35,]  1.0609760  0.9513874  0.8528815  0.7650621  0.6872544  0.6185926
#>  [36,]  1.1095934  1.0004066  0.9023297  0.8148667  0.7372578  0.6685686
#>  [37,]  1.1667931  1.0581654  0.9605774  0.8734389  0.7959120  0.7270026
#>  [38,]  1.2335151  1.1255434  1.0284393  0.9415255  0.8638950  0.7945039
#>  [39,]  1.3107567  1.2034607  1.1067553  1.0198848  0.9418836  0.8716697
#>  [40,]  1.3995597  1.2928661  1.1963793  1.1092756  1.0305434  0.9590756
#>  [41,]  1.5009967  1.3947251  1.2981687  1.2104489  1.1305217  1.0572701
#>  [42,]  1.6161586  1.5100087  1.4129756  1.3241403  1.2424428  1.1667723
#>  [43,]  1.7461415  1.6396842  1.5416404  1.4510677  1.3669074  1.2880733
#>  [44,]  1.8920367  1.7847081  1.6849885  1.5919302  1.5044958  1.4216430
#>  [45,]  2.0549212  1.9460220  1.8438299  1.7474129  1.6557757  1.5679411
#>  [46,]  2.2358516  2.1245500  2.0189621  1.9181932  1.8213130  1.7274320
#>  [47,]  2.4358585  2.3211993  2.2111747  2.1049509  2.0016865  1.9006027
#>  [48,]  2.6559429  2.5368614  2.4212563  2.3083797  2.1975031  2.0879830
#>  [49,]  2.8970728  2.7724138  2.6500014  2.5291982  2.4094143  2.2901658
#>  [50,]  3.1601788  3.0287211  2.8982156  2.7681608  2.6381305  2.5078247
#>  [51,]  3.4461492  3.3066340  3.1667194  3.0260646  2.8844321  2.7417292
#>  [52,]  3.7558205  3.6069841  3.4563464  3.3037518  3.1491747  2.9927530
#>  [53,]  4.0899662  3.9305747  3.7679373  3.6021055  3.4332883  3.2618750
#>  [54,]  4.4492789  4.2781657  4.1023259  3.9220386  3.7377671  3.5501710
#>  [55,]  4.8343492  4.6504524  4.4603187  4.2644731  4.0636498  3.8587953
#>  [56,]  5.2456375  5.0480367  4.8426662  4.6303111  4.4119906  4.1889506
#>  [57,]  5.6834424  5.4713938  5.2500268  5.0203975  4.7838200  4.5418487
#>  [58,]  6.1478643  5.9208325  5.6829246  5.4354745  5.1800971  4.9186599
#>  [59,]  6.6387661  6.3964515  6.1417014  5.8761302  5.6016544  5.3204553
#>  [60,]  7.1557339  6.8980947  6.6264667  6.3427430  6.0491382  5.7481425
#>  [61,]  7.6980373  7.4253057  7.1370464  6.8354249  6.5229458  6.2023986
#>  [62,]  8.2645944  7.9772858  7.6729338  7.3539662  7.0231644  6.6836028
#>  [63,]  8.8539412  8.5528568  8.2332456  7.8977841  7.5495131  7.1917727
#>  [64,]  9.4642094  9.1504314  8.8166856  8.4658795  8.1012927  7.7265071
#>  [65,] 10.0931124  9.7679937  9.4215176  9.0568033  8.6773446  8.2869384
#>  [66,] 10.7379425 10.4030897 10.0455504  9.6686343  9.2760228  8.8716973
#>  [67,] 11.3955781 11.0528300 10.6861347 10.2989703  9.8951780  9.4788913
#>  [68,] 12.0625010 11.7139037 11.3401727 10.9449330 10.5321575 10.1060981
#>  [69,] 12.7348230 12.3826026 12.0041392 11.6031851 11.1838174 10.7503731
#>  [70,] 13.4083189 13.0548528 12.6741119 12.2699584 11.8465479 11.4082710
#>  [71,] 14.0784640 13.7262532 13.3458093 12.9410902 12.5163082 12.0758775
#>  [72,] 14.7404725 14.3921158 14.0146323 13.6120661 13.1886678 12.7488501
#>  [73,] 15.3893352 15.0475052 14.6757062 14.2780629 13.8588518 13.4224630
#>  [74,] 16.0198523 15.6872752 15.3239201 14.9339921 14.5217857 14.0916538
#>  [75,] 16.6266615 16.3061002 15.9539622 15.5745374 15.1721367 14.7510677
#>  [76,] 17.2042602 16.8984995 16.5603476 16.1941875 15.8043507 15.3950976
#>  [77,] 17.7470233 17.4588571 17.1374411 16.7872624 16.4126823 16.0179194
#>  [78,] 18.2492197 17.9814385 17.6794754 17.3479347 16.9912207 16.6135213
#>  [79,] 18.7050331 18.4604084 18.1805692 17.8702497 17.5339128 17.1757321
#>  [80,] 19.1085917 18.8898565 18.6347510 18.3481492 18.0345891 17.6982497
#>  [81,] 19.4540153 19.2638376 19.0359946 18.7755054 18.4869980 18.1746780
#>  [82,] 19.7354867 19.5764332 19.3782744 19.1461722 18.8848554 18.5985771
#>  [83,] 19.9473523 19.8218420 19.6556472 19.4540610 19.2219178 18.9635352
#>  [84,] 20.0842576 19.9945030 19.8623658 19.6932473 19.4920828 19.2632663
#>  [85,] 20.1413161 20.0892542 19.9930277 19.8581105 19.6895235 19.4917407
#>  [86,] 20.1143086 20.1015230 20.0427569 19.9435079 19.8088557 19.6433468
#>  [87,] 19.9999037 20.0275418 20.0074133 19.9449782 19.8453344 19.7130830
#>  [88,] 19.7958839 19.8645758 19.8838188 19.8589627 19.7950721 19.6967711
#>  [89,] 19.5013585 19.6111435 19.6699818 19.6830324 19.6552636 19.5912798
#>  [90,] 19.1169406 19.2672101 19.3653015 19.4160976 19.4243998 19.3947389
#>  [91,] 18.6448632 18.8343283 18.9707265 19.0585801 19.1024478 19.1067254
#>  [92,]         NA 18.3157034 18.4888456 18.6125229 18.6909756 18.7283975
#>  [93,]         NA         NA         NA 18.0816173 18.1931978 18.2625556
#>  [94,]         NA         NA         NA         NA 17.6139279 17.7136126
#>  [95,]         NA         NA         NA         NA         NA         NA
#>  [96,]         NA         NA         NA         NA         NA         NA
#>  [97,]         NA         NA         NA         NA         NA         NA
#>  [98,]         NA         NA         NA         NA         NA         NA
#>  [99,]         NA         NA         NA         NA         NA         NA
#> [100,]         NA         NA         NA         NA         NA         NA
#>             [,29]      [,30]      [,31]      [,32]      [,33]      [,34]
#>   [1,]         NA         NA         NA         NA         NA         NA
#>   [2,]         NA         NA         NA         NA         NA         NA
#>   [3,]         NA         NA         NA         NA         NA         NA
#>   [4,]         NA         NA         NA         NA         NA  0.3353434
#>   [5,]         NA         NA         NA  0.4193484  0.3804693  0.3432705
#>   [6,]  0.5601377  0.5153104  0.4713807  0.4287404  0.3877394  0.3486770
#>   [7,]  0.5739283  0.5263467  0.4799110  0.4350362  0.3920848  0.3513570
#>   [8,]  0.5839496  0.5337249  0.4849426  0.4380328  0.3933603  0.3512170
#>   [9,]  0.5899448  0.5372557  0.4863500  0.4376620  0.3915476  0.3482802
#>  [10,]  0.5918182  0.5369059  0.4841553  0.4339924  0.3867530  0.3426809
#>  [11,]  0.5896408  0.5327982  0.4785235  0.4272215  0.3791962  0.3346525
#>  [12,]  0.5836416  0.5251988  0.4697473  0.4176583  0.3691933  0.3245094
#>  [13,]  0.5741890  0.5144967  0.4582255  0.4057015  0.3571345  0.3126265
#>  [14,]  0.5617645  0.5011768  0.4444364  0.3918145  0.3434610  0.2994175
#>  [15,]  0.5469317  0.4857903  0.4289104  0.3764993  0.3286417  0.2853149
#>  [16,]  0.5303051  0.4689260  0.4122033  0.3602739  0.3131528  0.2707514
#>  [17,]  0.5125205  0.4511833  0.3948727  0.3436510  0.2974607  0.2561465
#>  [18,]  0.4942085  0.4331496  0.3774596  0.3271228  0.2820086  0.2418955
#>  [19,]  0.4759748  0.4153838  0.3604739  0.3111501  0.2672088  0.2283642
#>  [20,]  0.4583854  0.3984049  0.3443868  0.2961565  0.2534391  0.2158865
#>  [21,]  0.4419592  0.3826871  0.3296276  0.2825277  0.2410429  0.2047665
#>  [22,]  0.4271664  0.3686599  0.3165856  0.2706139  0.2303338  0.1952830
#>  [23,]  0.4144311  0.3567126  0.3056159  0.2607369  0.2216014  0.1876958
#>  [24,]  0.4041399  0.3472031  0.2970475  0.2531979  0.2151205  0.1822541
#>  [25,]  0.3966522  0.3404679  0.2911940  0.2482875  0.2111593  0.1792048
#>  [26,]  0.3923122  0.3368338  0.2883639  0.2462958  0.2099890  0.1788001
#>  [27,]  0.3914623  0.3366297  0.2888715  0.2475211  0.2118914  0.1813049
#>  [28,]  0.3944544  0.3401970  0.2930455  0.2522780  0.2171656  0.1870018
#>  [29,]  0.4016608  0.3478984  0.3012364  0.2609028  0.2261323  0.1961942
#>  [30,]  0.4134818  0.3601235  0.3138207  0.2737566  0.2391350  0.2092069
#>  [31,]  0.4303504  0.3772923  0.3312025  0.2912253  0.2565395  0.2263842
#>  [32,]  0.4527341  0.3998548  0.3538116  0.3137165  0.2787299  0.2480855
#>  [33,]  0.4811325  0.4282874  0.3820991  0.3416542  0.3061021  0.2746782
#>  [34,]  0.5160724  0.4630866  0.4165296  0.3754705  0.3390555  0.3065290
#>  [35,]  0.5581003  0.5047604  0.4575724  0.4155961  0.3779827  0.3439939
#>  [36,]  0.6077720  0.5538180  0.5056903  0.4624487  0.4232586  0.3874077
#>  [37,]  0.6656423  0.6107582  0.5613284  0.5164228  0.4752303  0.4370734
#>  [38,]  0.7322535  0.6760591  0.6249041  0.5778791  0.5342068  0.4932540
#>  [39,]  0.8081261  0.7501686  0.6967980  0.6471370  0.6004525  0.5561656
#>  [40,]  0.8937505  0.8334978  0.7773485  0.7244696  0.6741836  0.6259754
#>  [41,]  0.9895827  0.9264175  0.8668499  0.8101037  0.7555684  0.7028027
#>  [42,]  1.0960439  1.0292603  0.9655554  0.9042236  0.8447330  0.7867266
#>  [43,]  1.2135250  1.1423262  1.0736855  1.0069816  0.9417735  0.8777979
#>  [44,]  1.3423951  1.2658950  1.1914422  1.1185140  1.0467723  0.9760578
#>  [45,]  1.4830166  1.4002430  1.3190276  1.2389613  1.1598214  1.0815617
#>  [46,]  1.6357627  1.5456638  1.4566681  1.3684952  1.2810494  1.1944076
#>  [47,]  1.8010395  1.7024938  1.6046420  1.5073469  1.4106528  1.3147680
#>  [48,]  1.9793097  1.8711387  1.7633080  1.6558395  1.5489286  1.4429238
#>  [49,]  2.1711158  2.0520999  1.9331355  1.8144184  1.6963071  1.5792981
#>  [50,]  2.3771025  2.2459995  2.1147310  1.9836811  1.8533826  1.7244878
#>  [51,]  2.5980334  2.4536007  2.3088611  2.1644014  2.0209391  1.8792898
#>  [52,]  2.8348034  2.6758214  2.5164681  2.3575465  2.1999692  2.0447211
#>  [53,]  3.0884412  2.9137394  2.7386773  2.5642863  2.3916833  2.2220291
#>  [54,]  3.3601026  3.1685871  2.9767925  2.7859897  2.5975084  2.4126906
#>  [55,]  3.6510531  3.4417350  3.2322806  3.0242102  2.8190736  2.6183989
#>  [56,]  3.9626381  3.7346618  3.5067424  3.2806573  3.0581825  2.8410362
#>  [57,]  4.2962422  4.0489136  3.8018714  3.5571555  3.3167725  3.0826341
#>  [58,]  4.6532375  4.3860509  4.1193999  3.8555898  3.5968606  3.3453195
#>  [59,]  5.0349228  4.7475858  4.4610348  4.1778411  3.9004782  3.6312495
#>  [60,]  5.4424564  5.1349117  4.8283857  4.5257123  4.2295965  3.9425368
#>  [61,]  5.8767842  5.5492282  5.2228863  4.9008479  4.5860449  4.2811676
#>  [62,]  6.3385680  5.9914649  5.6457146  5.3046518  4.9714267  4.6489162
#>  [63,]  6.8281154  6.4622062  6.0977144  5.7382049  5.3870344  5.0472583
#>  [64,]  7.3453168  6.9616230  6.5793212  6.2021873  5.8337690  5.4772886
#>  [65,]  7.8895914  7.4894129  7.0904976  6.6968091  6.3120666  5.9396444
#>  [66,]  8.4598452  8.0447512  7.6306789  7.2217513  6.8218356  6.4344397
#>  [67,]  9.0544432  8.6262581  8.1987337  7.7761207  7.3624070  6.9612112
#>  [68,]  9.6711966  9.2319789  8.7929390  8.3584201  7.9324991  7.5188798
#>  [69,] 10.3073654  9.8593815  9.4109718  8.9665341  8.5301993  8.1057267
#>  [70,] 10.9596747 10.5053678 10.0499159  9.5977305  9.1529599  8.7193859
#>  [71,] 11.6243441 11.1662991 10.7062818 10.2486768  9.7976102  9.3568512
#>  [72,] 12.2971257 11.8380311 11.3760397 10.9154679 10.4603799 10.0144956
#>  [73,] 12.9733486 12.5159574 12.0546595 11.5936640 11.1369340 10.6881028
#>  [74,] 13.6479661 13.1950557 12.7371564 12.2783342 11.8224135 11.3729047
#>  [75,] 14.3156022 13.8699359 13.4181395 12.9641039 12.5114815 12.0636249
#>  [76,] 14.9705947 14.5348857 14.0918579 13.6452022 13.1983696 12.7545249
#>  [77,] 15.6070343 15.1839128 14.7522463 14.3155081 13.8769256 13.4394498
#>  [78,] 16.2187988 15.8107834 15.3929669 14.9685957 14.5406592 14.1118757
#>  [79,] 16.7995858 16.4090591 16.0074503 15.5977784 15.1827889 14.7649571
#>  [80,] 17.3429456 16.9721352 16.5889378 16.1961547 15.7962917 15.3915782
#>  [81,] 17.8423211 17.4932841 17.1305302 16.7566619 16.3739584 15.9844116
#>  [82,] 18.2911010 17.9657123 17.6252479 17.2721394 16.9084625 16.5359887
#>  [83,] 18.6826918 18.3826343 18.0661089 17.7354108 17.3924444 17.0387872
#>  [84,] 19.0106156 18.7373720 18.4462297 18.1393881 17.8186191 17.4853417
#>  [85,] 19.2686379 19.0234819 18.7589542 18.4772021 18.1799095 17.8683790
#>  [86,] 19.4509263 19.2349126 18.9980113 18.7423619 18.4696076 18.1809818
#>  [87,] 19.5522391 19.3661909 19.1577003 18.9289405 18.6815618 18.4167777
#>  [88,] 19.5681347 19.4126293 19.2330969 19.0317811 18.8103842 18.5701489
#>  [89,] 19.4951932 19.3705448 19.2202713 19.0467150 18.8516692 18.6364518
#>  [90,] 19.3312299 19.2374730 19.1165017 18.9707753 18.8022087 18.6122346
#>  [91,] 19.0754850 19.0123583 18.9204657 18.8023894 18.6601863 18.4954345
#>  [92,] 18.7287640 18.6956998 18.6323894 18.5415316 18.4253328 18.2855365
#>  [93,] 18.2935099 18.2896307 18.2541331 18.1898128 18.0990208 17.9836735
#>  [94,] 17.7737879 17.7979150 17.7891961 17.7504933 17.6842842 17.5926524
#>  [95,] 17.1751734 17.2258479 17.2426287 17.2284036 17.1857467 17.1168906
#>  [96,]         NA         NA         NA 16.6297701 16.6094571 16.5622609
#>  [97,]         NA         NA         NA         NA         NA 15.9358465
#>  [98,]         NA         NA         NA         NA         NA         NA
#>  [99,]         NA         NA         NA         NA         NA         NA
#> [100,]         NA         NA         NA         NA         NA         NA
#>             [,35]      [,36]      [,37]       [,38]       [,39]       [,40]
#>   [1,]         NA         NA         NA          NA          NA          NA
#>   [2,]         NA         NA         NA          NA          NA          NA
#>   [3,]         NA         NA  0.2354502  0.20920025  0.18491921  0.16262942
#>   [4,]  0.3018361  0.2702050  0.2405924  0.21309349  0.18775816  0.16459408
#>   [5,]  0.3079933  0.2748268  0.2439065  0.21531513  0.18908606  0.16520767
#>   [6,]  0.3117950  0.2772750  0.2452387  0.21575032  0.18882104  0.16441553
#>   [7,]  0.3130869  0.2774407  0.2445188  0.21436041  0.18694966  0.16222355
#>   [8,]  0.3118198  0.2753110  0.2417627  0.21118324  0.18352541  0.15869547
#>   [9,]  0.3080497  0.2709667  0.2370685  0.20632776  0.17866253  0.15394632
#>  [10,]  0.3019306  0.2645736  0.2306070  0.19996421  0.17252628  0.14813305
#>  [11,]  0.2937012  0.2563688  0.2226083  0.19231147  0.16532116  0.14144381
#>  [12,]  0.2836674  0.2466446  0.2133468  0.18362300  0.15727829  0.13408674
#>  [13,]  0.2721835  0.2357303  0.2031247  0.17417283  0.14864319  0.12627948
#>  [14,]  0.2596322  0.2239756  0.1922576  0.16424268  0.13966482  0.11823992
#>  [15,]  0.2464071  0.2117349  0.1810612  0.15411106  0.13058659  0.11017895
#>  [16,]  0.2328975  0.1993547  0.1698410  0.14404486  0.12163966  0.10229519
#>  [17,]  0.2194768  0.1871643  0.1588849  0.13429377  0.11303883  0.09477202
#>  [18,]  0.2064945  0.1754701  0.1484593  0.12508737  0.10498070  0.08777665
#>  [19,]  0.1942722  0.1645526  0.1388071  0.11663492  0.09764415  0.08146107
#>  [20,]  0.1831032  0.1546676  0.1301501  0.10912717  0.09119256  0.07596446
#>  [21,]  0.1732549  0.1460489  0.1226914  0.10274010  0.08577749  0.07141675
#>  [22,]  0.1649738  0.1389135  0.1166213  0.09763971  0.08154326  0.06794294
#>  [23,]  0.1584920  0.1334679  0.1121228  0.09398762  0.07863204  0.06566762
#>  [24,]  0.1540348  0.1299150  0.1093780  0.09194671  0.07718889  0.06471943
#>  [25,]  0.1518283  0.1284612  0.1085744  0.09168642  0.07736637  0.06523507
#>  [26,]  0.1521063  0.1293219  0.1099098  0.09338732  0.07932839  0.06736243
#>  [27,]  0.1551162  0.1327270  0.1135964  0.09724434  0.08325276  0.07126273
#>  [28,]  0.1611233  0.1389242  0.1198636  0.10346858  0.08933253  0.07711126
#>  [29,]  0.1704129  0.1481795  0.1289583  0.11228740  0.09777558  0.08509682
#>  [30,]  0.1832897  0.1607772  0.1411435  0.12394254  0.10880261  0.09541950
#>  [31,]  0.2000758  0.1770161  0.1566949  0.13868656  0.12264346  0.10828718
#>  [32,]  0.2211051  0.1972048  0.1758954  0.15677740  0.13953193  0.12391051
#>  [33,]  0.2467163  0.2216536  0.1990281  0.17847159  0.15969926  0.14249696
#>  [34,]  0.2772445  0.2506668  0.2263677  0.20401633  0.18336685  0.16424412
#>  [35,]  0.3130107  0.2845327  0.2581720  0.23364110  0.21073856  0.18933275
#>  [36,]  0.3543121  0.3235140  0.2946724  0.26754948  0.24199329  0.21792024
#>  [37,]  0.4014122  0.3678388  0.3360662  0.30591181  0.27727858  0.25013512
#>  [38,]  0.4545330  0.4176937  0.3825098  0.34885975  0.31670603  0.28607331
#>  [39,]  0.5138494  0.4732191  0.4341155  0.39648349  0.36034932  0.32579697
#>  [40,]  0.5794876  0.5345083  0.4909512  0.44883241  0.40824562  0.36933653
#>  [41,]  0.6515277  0.6016109  0.5530445  0.50592002  0.46040105  0.41669662
#>  [42,]  0.7300117  0.6745418  0.6203925  0.56773370  0.51680073  0.46786628
#>  [43,]  0.8149565  0.7532949  0.6929758  0.63424948  0.57742365  0.52283380
#>  [44,]  0.9063740  0.8378633  0.7707787  0.70545201  0.64226235  0.58160597
#>  [45,]  1.0042945  0.9282637  0.8538142  0.78135919  0.71134722  0.64423169
#>  [46,]  1.1087969  1.0245661  0.9421531  0.86205099  0.78477442  0.71082901
#>  [47,]  1.2200403  1.1269261  1.0359563  0.94770107  0.86273670  0.78161469
#>  [48,]  1.3382988  1.2356195  1.1355086  1.03860996  0.94555544  0.85693500
#>  [49,]  1.4639958  1.3510765  1.2412529  1.13523795  1.03371240  0.93729603
#>  [50,]  1.5977354  1.4739131  1.3538209  1.23823559  1.12787913  1.02339182
#>  [51,]  1.7403299  1.6049586  1.4740603  1.34846984  1.22894215  1.11612816
#>  [52,]  1.8928199  1.7452761  1.6030550  1.46704360  1.33802158  1.21664036
#>  [53,]  2.0564852  1.8961730  1.7421359  1.59530657  1.45648160  1.32630282
#>  [54,]  2.2328445  2.0592021  1.8928814  1.73485583  1.58593074  1.44672907
#>  [55,]  2.4236432  2.2361490  2.0571065  1.88752456  1.72821081  1.57976068
#>  [56,]  2.6308268  2.4290070  2.2368372  2.05535814  1.88537361  1.72744438
#>  [57,]  2.8565015  2.6399383  2.4342737  2.24057730  2.05964494  1.89199702
#>  [58,]  3.1028818  2.8712224  2.6517392  2.44552870  2.25337646  2.07575864
#>  [59,]  3.3722252  3.1251923  2.8916172  2.67262389  2.46898620  2.28113455
#>  [60,]  3.6667584  3.4041607  3.1562800  2.92426846  2.70888940  2.51052803
#>  [61,]  3.9885951  3.7103393  3.4480079  3.20278351  2.97542187  2.76626575
#>  [62,]  4.3396501  4.0457527  3.7689046  3.51032243  3.27075855  3.05051843
#>  [63,]  4.7215522  4.4121516  4.1208113  3.84878593  3.59683035  3.36521988
#>  [64,]  5.1355606  4.8109284  4.5052222  4.21973876  3.95524248  3.71198745
#>  [65,]  5.5824860  5.2430378  4.9232053  4.62433141  4.34719757  4.09204708
#>  [66,]  6.0626228  5.7089274  5.3753323  5.06322985  4.77342647  4.50616598
#>  [67,]  6.5756924  6.2084787  5.8616186  5.53655602  5.23412955  4.95459547
#>  [68,]  7.1208007  6.7409628  6.3814776  6.04384096  5.72893024  5.43702584
#>  [69,]  7.6964112  7.3050098  6.9336881  6.58399200  6.25684227  5.95255460
#>  [70,]  8.3003331  7.8985946  7.5163779  7.15527422  6.81625077  6.49966817
#>  [71,]  8.9297243  8.5190360  8.1270202  7.75530575  7.40490682  7.07623676
#>  [72,]  9.5811075  9.1630095  8.7624435  8.38106552  8.01993404  7.67952064
#>  [73,] 10.2503973  9.8265710  9.4188524  9.02891143  8.65784517  8.30618610
#>  [74,] 10.9329350 10.5051882 10.0918564  9.69460652  9.31456622  8.95232828
#>  [75,] 11.6235292 11.1937787 10.7765039 10.37335068  9.98546564  9.61349828
#>  [76,] 12.3164999 11.8867506 11.4673209 11.05981554 10.66538624 10.28473246
#>  [77,] 13.0057227 12.5780454 12.1583506 11.74818114 11.34867832 10.96058191
#>  [78,] 13.6846756 13.2611822 12.8431948 12.43217385 12.02923350 11.63514188
#>  [79,] 14.3464862 13.9293043 13.5150579 13.10510646 12.70052015 12.30208182
#>  [80,] 14.9839839 14.5752296 14.1667950 13.75992261 13.35562271 12.95467840
#>  [81,] 15.5897587 15.1915097 14.7909686 14.38924941 13.98728866 13.58585543
#>  [82,] 16.1562337 15.7705012 15.3799180 14.98546288 14.58798812 14.18823559
#>  [83,] 16.6757542 16.3044553 15.9258468 15.54077159 15.14999137 14.75420992
#>  [84,] 17.1406990 16.7856298 16.4209335 16.04732355 15.66546992 15.27603058
#>  [85,] 17.5436190 17.2064273 16.8574686 16.49734029 16.12662517 15.74593175
#>  [86,] 17.8774015 17.5595612 17.2280203 16.88328011 16.52584710 16.15628135
#>  [87,] 18.1354620 17.8382484 17.5256269 17.19802938 16.85590242 16.49976373
#>  [88,] 18.3119551 18.0364225 17.7440116 17.43511717 17.11014759 16.76958936
#>  [89,] 18.4019973 18.1489586 17.8778100 17.58894445 17.28275880 16.95972396
#>  [90,] 18.4018868 18.1718972 17.9227971 17.65501516 17.36896622 17.06512520
#>  [91,] 18.3093051 18.1026501 17.8760988 17.63015327 17.36527710 17.08197163
#>  [92,] 18.1234797 17.9401692 17.7363684 17.51268752 17.26966963 17.00786617
#>  [93,] 17.8452916 17.6850613 17.5039096 17.30258526 17.08173879 16.84199539
#>  [94,] 17.4773075 17.3396297 17.1807297 17.00151808 16.80277695 16.58522690
#>  [95,] 17.0237267 16.9078311 16.7705082 16.61284561 16.43577484 16.24013025
#>  [96,] 16.4902347 16.3951408 16.2784757 16.14150987 15.98533475 15.81091191
#>  [97,] 15.8837685 15.8083286 15.7112030 15.59384041 15.45749474 15.30326208
#>  [98,]         NA         NA 15.0763122 14.97728024 14.85947240 14.72411990
#>  [99,]         NA         NA         NA          NA          NA          NA
#> [100,]         NA         NA         NA          NA          NA          NA
#>              [,41]       [,42]       [,43]       [,44]       [,45]       [,46]
#>   [1,]          NA          NA          NA          NA          NA          NA
#>   [2,]  0.13995427  0.12226900  0.10631718  0.09202454  0.07930074  0.06804371
#>   [3,]  0.14231798  0.12394115  0.10742919  0.09269150  0.07962172  0.06810254
#>   [4,]  0.14357139  0.12462810  0.10767582  0.09260567  0.07929392  0.06760724
#>   [5,]  0.14362929  0.12426764  0.10701347  0.09173815  0.07829977  0.06654873
#>   [6,]  0.14245883  0.12284390  0.10543905  0.09009507  0.07665170  0.06494336
#>   [7,]  0.14008008  0.12038674  0.10298855  0.08771564  0.07438988  0.06283060
#>   [8,]  0.13656254  0.11696777  0.09973291  0.08466804  0.07157826  0.06026925
#>   [9,]  0.13201849  0.11269393  0.09577190  0.08104376  0.06829947  0.05733294
#>  [10,]  0.12659426  0.10769946  0.09122693  0.07695119  0.06464919  0.05410522
#>  [11,]  0.12046056  0.10213735  0.08623354  0.07250916  0.06073058  0.05067487
#>  [12,]  0.11380274  0.09617087  0.08093419  0.06784086  0.05664926  0.04713170
#>  [13,]  0.10681178  0.08996611  0.07547204  0.06306866  0.05250902  0.04356313
#>  [14,]  0.09967672  0.08368566  0.06998581  0.05831004  0.04840866  0.04005164
#>  [15,]  0.09257873  0.07748397  0.06460620  0.05367481  0.04443978  0.03667320
#>  [16,]  0.08568717  0.07150436  0.05945367  0.04926353  0.04068582  0.03349659
#>  [17,]  0.07915749  0.06587774  0.05463772  0.04516723  0.03722199  0.03058361
#>  [18,]  0.07313097  0.06072272  0.05025734  0.04146807  0.03411610  0.02798993
#>  [19,]  0.06773599  0.05614715  0.04640265  0.03824092  0.03143009  0.02576653
#>  [20,]  0.06309052  0.05225052  0.04315715  0.03555559  0.02922202  0.02396154
#>  [21,]  0.05930549  0.04912712  0.04060068  0.03347937  0.02754840  0.02262223
#>  [22,]  0.05648870  0.04686959  0.03881250  0.03207985  0.02646662  0.02179715
#>  [23,]  0.05474893  0.04557249  0.03787449  0.03142757  0.02603724  0.02153808
#>  [24,]  0.05419975  0.04533564  0.03787394  0.03159854  0.02632611  0.02190184
#>  [25,]  0.05496301  0.04626705  0.03890608  0.03267625  0.02740605  0.02295163
#>  [26,]  0.05717137  0.04848502  0.04107578  0.03475311  0.02935804  0.02475808
#>  [27,]  0.06097003  0.05211946  0.04449852  0.03793116  0.03227173  0.02739956
#>  [28,]  0.06651712  0.05731205  0.04930044  0.04232201  0.03624534  0.03096212
#>  [29,]  0.07398289  0.06421536  0.05561736  0.04804588  0.04138476  0.03553863
#>  [30,]  0.08354762  0.07299073  0.06359286  0.05522987  0.04780197  0.04122745
#>  [31,]  0.09539811  0.08380510  0.07337535  0.06400532  0.05561282  0.04813054
#>  [32,]  0.10972318  0.09682688  0.08511439  0.07450461  0.06493424  0.05635112
#>  [33,]  0.12670816  0.11222101  0.09895638  0.08685746  0.07588112  0.06599112
#>  [34,]  0.14652888  0.13014367  0.11503994  0.10118700  0.08856311  0.07714860
#>  [35,]  0.16934554  0.15073697  0.13349142  0.11760606  0.10308157  0.08991540
#>  [36,]  0.19529703  0.17412409  0.15442092  0.13621396  0.11952720  0.10437546
#>  [37,]  0.22449633  0.20040562  0.17791938  0.15709445  0.13797860  0.12060400
#>  [38,]  0.25702763  0.22965740  0.20405726  0.18031505  0.15850234  0.13866821
#>  [39,]  0.29294586  0.26193088  0.23288548  0.20592854  0.18115490  0.15862960
#>  [40,]  0.33227941  0.29725617  0.26443898  0.23397696  0.20598700  0.18054855
#>  [41,]  0.37503631  0.33564867  0.29874348  0.26449845  0.23305052  0.20449128
#>  [42,]  0.42121461  0.37711937  0.33582573  0.29753740  0.26240841  0.23053954
#>  [43,]  0.47081695  0.42168907  0.37572738  0.33315782  0.29414765  0.25880294
#>  [44,]  0.52386932  0.46940661  0.41852244  0.37146007  0.32839506  0.28943405
#>  [45,]  0.58044384  0.52037057  0.46433795  0.41260043  0.36533586  0.32264579
#>  [46,]  0.64068462  0.57475403  0.51337745  0.45681321  0.40523437  0.35873077
#>  [47,]  0.70483608  0.63283129  0.56594613  0.50443432  0.44845598  0.39808176
#>  [48,]  0.77327215  0.69500552  0.62247680  0.55592549  0.49548968  0.44121244
#>  [49,]  0.84652508  0.76183583  0.68355515  0.61189775  0.54696967  0.48877727
#>  [50,]  0.92531193  0.83406211  0.74994282  0.67313263  0.60369483  0.54158924
#>  [51,]  1.01055706  0.91262592  0.82259665  0.74059979  0.66664458  0.60063403
#>  [52,]  1.10340858  0.99868561  0.90268238  0.81546921  0.73698968  0.66707934
#>  [53,]  1.20524711  1.09362404  0.99158122  0.89911654  0.81609628  0.74227781
#>  [54,]  1.31768520  1.19904735  1.09088786  0.99312032  0.90552233  0.82776244
#>  [55,]  1.44255619  1.31677357  1.20239875  1.09924984  1.00700491  0.92523354
#>  [56,]  1.58189167  1.44881029  1.32808984  1.21944288  1.12243799  1.03653634
#>  [57,]  1.73788717  1.59732106  1.47008366  1.35577327  1.25384036  1.16362932
#>  [58,]  1.91285647  1.76458083  1.63060567  1.51040824  1.40331387  1.30854321
#>  [59,]  2.10917526  1.95292111  1.81193100  1.68555651  1.57299282  1.47333160
#>  [60,]  2.32921576  2.16466655  2.01632285  1.88340848  1.76498582  1.66001454
#>  [61,]  2.57527424  2.40206464  2.24596440  2.10607036  1.98131215  1.87051683
#>  [62,]  2.84949412  2.66721127  2.50288694  2.35549480  2.22383478  2.10660353
#>  [63,]  3.15378737  2.96197486  2.78889668  2.63341053  2.49419289  2.36981536
#>  [64,]  3.48975754  3.28792204  3.10550356  2.94125427  2.79373697  2.66140682
#>  [65,]  3.85862722  3.64624815  3.45385476  3.28010766  3.12346915  2.98229020
#>  [66,]  4.26117321  4.03771517  3.83467606  3.65064210  3.48399190  3.33298799
#>  [67,]  4.69767159  4.46259979  4.24822317  4.05307391  3.87546711  3.71359626
#>  [68,]  5.16785473  4.92065316  4.69424499  4.48713144  4.29758748  4.12376043
#>  [69,]  5.67088138  5.41107373  5.17195977  4.95203516  4.74956100  4.56266443
#>  [70,]  6.20532003  5.93249304  5.68004417  5.44649068  5.23010832  5.02903287
#>  [71,]  6.76914491  6.48297391  6.21663447  5.96869364  5.73747204  5.52114509
#>  [72,]  7.35974316  7.06001934  6.77933803  6.51634456  6.26943557  6.03685855
#>  [73,]  7.97393091  7.66058964  7.36525250  7.08667094  6.82334874  6.57363854
#>  [74,]  8.60797558  8.28112521  7.97098978  7.67645314  7.39615643  7.12859010
#>  [75,]  9.25762181  8.91757179  8.59270143  8.28205078  7.98442653  7.69848821
#>  [76,]  9.91811826  9.56540555  9.22610262  8.89942616  8.58437358  8.27980211
#>  [77,] 10.58424385 10.21965617  9.86649257  9.52416252  9.19187527  8.86871065
#>  [78,] 11.25033246 10.87492697 10.50877013 10.15147543  9.80248008  9.46110659
#>  [79,] 11.91029705 11.52541277 11.14744533 10.77621796 10.41140620 10.05258949
#>  [80,] 12.55765552 12.16491777 11.77664880 11.39288144 11.01353352 10.63844903
#>  [81,] 13.18556214 12.78687753 12.39014335 11.99559597 11.60339272 11.21364254
#>  [82,] 13.78684991 13.38439029 12.98134309 12.57813636 12.17515734 11.77277270
#>  [83,] 14.35408975 13.95026423 13.54334699 13.13394069 12.72264623 12.31007321
#>  [84,] 14.87967286 14.47708698 14.06899381 13.65614888 13.23934445 12.81941107
#>  [85,] 15.35592121 14.95732361 14.55094517 14.13766892 13.71845100 13.29431439
#>  [86,] 15.77522998 15.38344705 14.98180161 14.57127646 14.15296004 13.72803375
#>  [87,] 16.13024228 15.74810249 15.35425432 14.94975149 14.53578047 14.11364303
#>  [88,] 16.41405332 16.04430375 15.66127135 15.26605216 14.85989535 14.44418253
#>  [89,] 16.62043708 16.26565551 15.89631326 15.51352190 15.11855840 14.71284315
#>  [90,] 16.74408417 16.40659084 16.05356885 15.68612144 15.30552078 14.91318614
#>  [91,] 16.78083612 16.46261012 16.12819751 15.77867349 15.41527653 15.03938814
#>  [92,] 16.72789876 16.43050418 16.11656178 15.78710406 15.44331194 15.08649748
#>  [93,] 16.58401590 16.30854309 16.01643170 15.70866241 15.38634092 15.05068455
#>  [94,] 16.34958538 16.09661248 15.82714256 15.54210111 15.24250780 14.92946750
#>  [95,] 16.02670233 15.79628139 15.54968935 15.28779876 15.01153953 14.72189468
#>  [96,] 15.61911913 15.41079018 15.18674530 14.94781142 14.69483199 14.42866721
#>  [97,] 15.13211828 14.94495293 14.74259716 14.52584380 14.29545943 14.05218881
#>  [98,] 14.57230288 14.40497709 14.22299767 14.02713789 13.81810253 13.59653554
#>  [99,] 13.94731853 13.79821147 13.63494357 13.45828488 13.26889735 13.06734499
#> [100,]          NA          NA          NA          NA          NA          NA
#>              [,47]       [,48]       [,49]        [,50]        [,51]
#>   [1,]          NA          NA          NA           NA           NA
#>   [2,]  0.05814374  0.04948713  0.04195933  0.035447634  0.029843265
#>   [3,]  0.05801016  0.04921811  0.04160057  0.035035033  0.029404399
#>   [4,]  0.05740739  0.04855520  0.04091390  0.034351732  0.028743926
#>   [5,]  0.05633251  0.04749975  0.03990344  0.033403478  0.027868389
#>   [6,]  0.05480398  0.04607093  0.03858812  0.032208240  0.026794358
#>   [7,]  0.05285935  0.04430360  0.03699959  0.030794297  0.025546708
#>   [8,]  0.05055178  0.04224511  0.03517950  0.029197843  0.024156554
#>   [9,]  0.04794608  0.03995190  0.03317651  0.027460422  0.022659069
#>  [10,]  0.04511453  0.03748589  0.03104324  0.025626416  0.021091406
#>  [11,]  0.04213286  0.03491124  0.02883360  0.023740818  0.019490871
#>  [12,]  0.03907691  0.03229148  0.02660049  0.021847388  0.017893459
#>  [13,]  0.03601976  0.02968734  0.02439405  0.019987296  0.016332790
#>  [14,]  0.03302984  0.02715524  0.02226054  0.018198260  0.014839474
#>  [15,]  0.03016976  0.02474648  0.02024176  0.016514173  0.013440886
#>  [16,]  0.02749591  0.02250701  0.01837500  0.014965173  0.012161291
#>  [17,]  0.02505877  0.02047792  0.01669351  0.013578083  0.011022282
#>  [18,]  0.02290384  0.01869620  0.01522728  0.012377151  0.010043451
#>  [19,]  0.02107292  0.01719599  0.01400413  0.011385003  0.009243229
#>  [20,]  0.01960572  0.01600999  0.01305092  0.010623728  0.008639820
#>  [21,]  0.01854169  0.01517101  0.01239493  0.010116014  0.008252183
#>  [22,]  0.01792176  0.01471350  0.01206513  0.009886268  0.008100981
#>  [23,]  0.01779006  0.01467500  0.01209340  0.009961646  0.008209466
#>  [24,]  0.01819542  0.01509735  0.01251563  0.010372953  0.008604247
#>  [25,]  0.01919252  0.01602774  0.01337249  0.011155344  0.009315901
#>  [26,]  0.02084268  0.01751930  0.01471001  0.012348811  0.010379413
#>  [27,]  0.02321420  0.01963140  0.01657982  0.013998412  0.011834410
#>  [28,]  0.02638218  0.02242952  0.01903906  0.016154245  0.013725200
#>  [29,]  0.03042788  0.02598470  0.02214999  0.018871166  0.016100613
#>  [30,]  0.03543756  0.03037264  0.02597926  0.022208279  0.019013681
#>  [31,]  0.04150092  0.03567242  0.03059694  0.026228258  0.022521201
#>  [32,]  0.04870921  0.04196504  0.03607547  0.030996570  0.026683254
#>  [33,]  0.05715321  0.04933186  0.04248847  0.036580730  0.031562789
#>  [34,]  0.06692120  0.05785313  0.04990979  0.043049714  0.037225394
#>  [35,]  0.07809730  0.06760686  0.05841282  0.050473729  0.043739412
#>  [36,]  0.09076032  0.07866821  0.06807044  0.058924536  0.051176593
#>  [37,]  0.10498361  0.09110992  0.07895577  0.068476556  0.059613470
#>  [38,]  0.12083619  0.10500375  0.09114403  0.079209005  0.069133687
#>  [39,]  0.13838547  0.12042356  0.10471581  0.091209294  0.079831465
#>  [40,]  0.15770201  0.13745016  0.11976196  0.104577907  0.091816411
#>  [41,]  0.17886641  0.15617813  0.13639029  0.119434933  0.105219818
#>  [42,]  0.20197873  0.17672490  0.15473430  0.135928368  0.120202536
#>  [43,]  0.22717028  0.19924199  0.17496379  0.154244187  0.136964440
#>  [44,]  0.25461789  0.22392839  0.19729749  0.174618109  0.155755378
#>  [45,]  0.28456019  0.25104586  0.22201727  0.197348811  0.176887413
#>  [46,]  0.31731561  0.28093562  0.24948360  0.222812220  0.200747965
#>  [47,]  0.35330140  0.31403587  0.28015169  0.251476315  0.227813373
#>  [48,]  0.39305267  0.35089929  0.31458751  0.283915763  0.258662204
#>  [49,]  0.43724056  0.39220962  0.35348284  0.320825494  0.293987498
#>  [50,]  0.48668835  0.43879609  0.39766815  0.363032247  0.334607031
#>  [51,]  0.54238398  0.49164450  0.44812236  0.411502993  0.381470564
#>  [52,]  0.60548798  0.55190379  0.50597811  0.467349103  0.435663018
#>  [53,]  0.67733526  0.62088675  0.57252148  0.531825173  0.498402527
#>  [54,]  0.75942964  0.70006376  0.64918504  0.606321485  0.571032410
#>  [55,]  0.85343035  0.79104880  0.73753348  0.692349303  0.655006304
#>  [56,]  0.96112953  0.89557698  0.83924108  0.791518464  0.751865925
#>  [57,]  1.08442089  1.01547341  0.95606104  0.905507089  0.863211312
#>  [58,]  1.22525946  1.15261380  1.08978672  1.036023690  0.990663840
#>  [59,]  1.38561342  1.30887736  1.24220577  1.184762453  1.135822756
#>  [60,]  1.56740922  1.48609349  1.41504835  1.353353003  1.300216560
#>  [61,]  1.77247189  1.68598403  1.60993126  1.543306496  1.485251038
#>  [62,]  2.00246293  1.91010350  1.82830049  1.755960359  1.692156269
#>  [63,]  2.25881846  2.15977990  2.07137462  1.992424378  1.921935293
#>  [64,]  2.54269049  2.43605911  2.34009232  2.253531052  2.175317353
#>  [65,]  2.85489444  2.73965583  2.63506657  2.539793201  2.452718686
#>  [66,]  3.19586543  3.07091373  2.95654868  2.851371550  2.754213603
#>  [67,]  3.56562587  3.42977731  3.30440418  3.188054619  3.079518170
#>  [68,]  3.96376585  3.81577675  3.67810222  3.549252463  3.427988031
#>  [69,]  4.38943705  4.22802680  4.07671920  3.934004890  3.798630977
#>  [70,]  4.84136002  4.66523905  4.49895609  4.341003620  4.190133638
#>  [71,]  5.31784316  5.12574613  4.94316775  4.768626564  4.600900432
#>  [72,]  5.81681110  5.60753511  5.40740140  5.214981195  5.029101540
#>  [73,]  6.33583878  6.10828631  5.88944017  5.677952770  5.472725514
#>  [74,]  6.87218721  6.62541309  6.38684705  6.155252353  5.929631177
#>  [75,]  7.42283630  7.15609765  6.89700391  6.644459030  6.397592891
#>  [76,]  7.98451037  7.69731820  7.41714040  7.143050771  6.874333283
#>  [77,]  8.55369287  8.24586330  7.94434840  7.648418991  7.357538067
#>  [78,]  9.12662762  8.79833060  8.47557846  8.157863112  7.844848834
#>  [79,]  9.69930619  9.35110892  9.00761705  8.668563267  8.333831582
#>  [80,] 10.26744263  9.90034482  9.53704530  9.177531683  8.821921150
#>  [81,] 10.82643949 10.44189729 10.06018276  9.681545909  9.306344532
#>  [82,] 11.37135105 10.97128657 10.57302207 10.177069919  9.784028995
#>  [83,] 11.89685180 11.48364536 11.07116312 10.660171629 10.251503706
#>  [84,] 12.39721935 11.97368211 11.54975679 11.126447497 10.704805878
#>  [85,] 12.86634155 12.43566690 12.00346951 11.570966090 11.139403992
#>  [86,] 13.29775680 12.86345003 12.42647980 11.988242694 11.550151065
#>  [87,] 13.68473477 13.25052165 12.81251643 12.372255952 11.931280158
#>  [88,] 14.02040173 13.59011834 13.15494546 12.716515176 12.276452149
#>  [89,] 14.29791097 13.87537841 13.44690965 13.014183429 12.578862441
#>  [90,] 14.51065399 14.09954337 13.68151930 13.258257011 12.831408818
#>  [91,] 14.65250380 14.25619827 13.85208851 13.441796952 13.026917571
#>  [92,] 14.71807713 14.33953884 13.95240626 13.558203035 13.158419697
#>  [93,] 14.70299917 14.34464964 13.97702715 13.601516158 13.219463890
#>  [94,] 14.60415191 14.26777476 13.92156358 13.566731100 13.204448762
#>  [95,] 14.41988728 14.10656132 13.78295930 13.450099234 13.108953584
#>  [96,] 14.15018673 13.86025671 13.55972401 13.249399841 12.930045191
#>  [97,] 13.79675296 13.52984280 13.25211032 12.964159478 12.666538749
#>  [98,] 13.36302329 13.11809436 12.86221780 12.595801430 12.319191894
#>  [99,] 12.85410126 12.62955465 12.39401350 12.147711572 11.890815374
#> [100,]          NA          NA          NA           NA           NA
#>               [,52]        [,53]        [,54]        [,55]        [,56]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]  0.025043001  0.020950319  0.017476133  0.014539176  0.012066098
#>   [3,]  0.024598478  0.020515032  0.017060371  0.014149594  0.011706544
#>   [4,]  0.023974085  0.019935041  0.016529282  0.013669025  0.011276006
#>   [5,]  0.023176557  0.019216857  0.015888887  0.013102843  0.010779144
#>   [6,]  0.022220814  0.018373651  0.015150608  0.012460799  0.010224157
#>   [7,]  0.021128445  0.017423927  0.014330127  0.011756042  0.009621957
#>   [8,]  0.019925932  0.016390016  0.013446112  0.011004047  0.008985277
#>   [9,]  0.018642814  0.015296543  0.012518943  0.010221574  0.008327814
#>  [10,]  0.017309979  0.014169019  0.011569570  0.009425733  0.007663475
#>  [11,]  0.015958177  0.013032650  0.010618550  0.008633217  0.007005769
#>  [12,]  0.014616854  0.011911411  0.009685322  0.007859739  0.006367374
#>  [13,]  0.013313335  0.010827420  0.008787739  0.007119684  0.005759882
#>  [14,]  0.012072363  0.009800619  0.007941843  0.006425960  0.005193712
#>  [15,]  0.010915976  0.008848718  0.007161871  0.005790048  0.004678183
#>  [16,]  0.009863675  0.007987387  0.006460452  0.005222198  0.004221722
#>  [17,]  0.008932837  0.007230649  0.005848977  0.004731773  0.003832172
#>  [18,]  0.008139323  0.006591417  0.005338075  0.004327683  0.003517195
#>  [19,]  0.007498212  0.006082141  0.004938187  0.004018887  0.003284725
#>  [20,]  0.007024610  0.005715513  0.004660183  0.003814950  0.003143469
#>  [21,]  0.006734496  0.005505197  0.004515999  0.003726604  0.003103424
#>  [22,]  0.006645537  0.005466534  0.004519265  0.003766320  0.003176402
#>  [23,]  0.006777848  0.005617215  0.004685899  0.003948849  0.003376550
#>  [24,]  0.007154663  0.005977870  0.005034651  0.004291739  0.003720848
#>  [25,]  0.007802882  0.006572575  0.005587585  0.004815808  0.004229593
#>  [26,]  0.008753477  0.007429247  0.006370476  0.005545560  0.004926845
#>  [27,]  0.010041752  0.008579934  0.007413138  0.006509557  0.005840856
#>  [28,]  0.011707446  0.010060986  0.008749672  0.007740744  0.007004463
#>  [29,]  0.013794696  0.011913135  0.010418647  0.009276727  0.008455471
#>  [30,]  0.016351886  0.014181495  0.012463244  0.011160046  0.010237036
#>  [31,]  0.019431425  0.016915536  0.014931390  0.013438451  0.012398064
#>  [32,]  0.023089529  0.020169074  0.017875940  0.016165239  0.014993672
#>  [33,]  0.027386079  0.024000377  0.021354969  0.019399696  0.018085756
#>  [34,]  0.032384689  0.028472467  0.025432264  0.023207727  0.021743709
#>  [35,]  0.038153109  0.033653743  0.030178110  0.027662760  0.026045384
#>  [36,]  0.044764134  0.039619076  0.035670507  0.032847011  0.031078368
#>  [37,]  0.052297171  0.046451510  0.041996927  0.038853244  0.036941668
#>  [38,]  0.060840686  0.054244742  0.049256768  0.045787126  0.043747915
#>  [39,]  0.070495671  0.063106527  0.057564630  0.053770309  0.051626181
#>  [40,]  0.081380321  0.073163165  0.067054543  0.062944339  0.060725507
#>  [41,]  0.093636048  0.084565171  0.077885245  0.073475485  0.071219225
#>  [42,]  0.107434894  0.097494192  0.090246560  0.085560532  0.083310114
#>  [43,]  0.122988361  0.112171185  0.104366892  0.099433550  0.097236402
#>  [44,]  0.140557564  0.128865755  0.120521736  0.115373564  0.113278565
#>  [45,]  0.160464500  0.147906475  0.139043056  0.133712977  0.131766779
#>  [46,]  0.183104100  0.169691878  0.160329235  0.154846501  0.153088826
#>  [47,]  0.208956603  0.194701690  0.184855216  0.179240220  0.177698114
#>  [48,]  0.238599614  0.223507726  0.213182288  0.207440332  0.206121395
#>  [49,]  0.272719127  0.256783758  0.245966889  0.240080951  0.238965638
#>  [50,]  0.312118605  0.295313529  0.283967653  0.277890277  0.276923398
#>  [51,]  0.357725179  0.339996027  0.328049866  0.321694344  0.320775968
#>  [52,]  0.410591956  0.391847049  0.379186425  0.372417510  0.371393515
#>  [53,]  0.471895439  0.451996130  0.438454421  0.431078836  0.429731420
#>  [54,]  0.542927150  0.521677965  0.507026519  0.498783597  0.496822067
#>  [55,]  0.625078721  0.602217627  0.586156465  0.576709245  0.573761479
#>  [56,]  0.719819974  0.695009100  0.677158259  0.666085429  0.661690362
#>  [57,]  0.828669828  0.801487015  0.781378892  0.768167913  0.761769443
#>  [58,]  0.953160323  0.923091845  0.900164883  0.884206672  0.875149316
#>  [59,]  1.094794537  1.061229319  1.034823370  1.015408841  1.002935485
#>  [60,]  1.254999652  1.217225317  1.186578974  1.162897733  1.146149721
#>  [61,]  1.435077003  1.392278022  1.356528186  1.327669606  1.305689393
#>  [62,]  1.636151389  1.587409591  1.545593491  1.510550359  1.482286861
#>  [63,]  1.859122310  1.803419993  1.754479840  1.712154694  1.676471414
#>  [64,]  2.104620047  2.040845884  1.983636303  1.932850557  1.888536506
#>  [65,]  2.372969536  2.299927468  2.233225836  2.172731713  2.118515066
#>  [66,]  2.664164786  2.580586079  2.503105845  2.431601137  2.366165556
#>  [67,]  2.977856121  2.882414751  2.792821832  2.708967462  2.630970935
#>  [68,]  3.313351816  3.204683335  3.101615639  3.004055976  2.912152042
#>  [69,]  3.669634661  3.546358673  3.428448797  3.315834684  3.208695857
#>  [70,]  4.045392828  3.906139174  3.772040290  3.643054681  3.519397899
#>  [71,]  4.439063055  4.282501728  4.130916613  3.984302727  3.842916617
#>  [72,]  4.848882814  4.673757534  4.503470641  4.338062438  4.177836156
#>  [73,]  5.272946894  5.078112120  4.888024431  4.702779167  4.522732524
#>  [74,]  5.709262800  5.493723746  5.282890035  5.076922496  4.876236995
#>  [75,]  6.155798793  5.918753781  5.686421646  5.459039525  5.237089805
#>  [76,]  6.610518284  6.351402437  6.097052248  5.847791896  5.604176959
#>  [77,]  7.071394850  6.789923818  6.513308408  6.241969959  5.976543325
#>  [78,]  7.536403362  7.232615382  6.933797997  6.640478606  6.353376379
#>  [79,]  8.003484602  7.677778853  7.357167563  7.042291207  6.733956782
#>  [80,]  8.470483202  8.123652119  7.782028601  7.446370669  7.117574616
#>  [81,]  8.935061665  8.568314625  8.206855020  7.851559698  7.503413187
#>  [82,]  9.394596287  9.009571982  8.629857422  8.256445786  7.890405822
#>  [83,]  9.846063790  9.444828684  9.048843118  8.659209863  8.277074578
#>  [84,] 10.285929998  9.870960540  9.461073719  9.057470637  8.661363046
#>  [85,] 10.710053705 10.284200458  9.863134404  9.448139084  9.040477990
#>  [86,] 11.113619544 10.680052215 10.250830148  9.827298973  9.410756193
#>  [87,] 11.491113171 11.053246488 10.619124127 10.190129436  9.767573199
#>  [88,] 11.836350119 11.397751792 10.962132058 10.530884326 10.105309541
#>  [89,] 12.142566470 11.706849825 11.273183276 10.842940336 10.417387444
#>  [90,] 12.402575123 11.973280498 11.544955150 11.118921718 10.696386945
#>  [91,] 12.608986236 12.189456638 11.769682239 11.350904244 10.934245187
#>  [92,] 12.754484951 12.347742739 11.939435689 11.530695028 11.122536552
#>  [93,] 12.832154039 12.440786303 12.046462385 11.650178624 11.252824861
#>  [94,] 12.835824332 12.461885145 12.083567685 11.701713701 11.317072458
#>  [95,] 12.760432045 12.405369612 12.044520663 11.678559245 11.308085164
#>  [96,] 12.602359742 12.266975692 11.924457103 11.575304922 11.219967267
#>  [97,] 12.359736963 12.044183481 11.720253348 11.388277456 11.048557252
#>  [98,] 12.032677645 11.736495873 11.430843735 11.115893821 10.791813358
#>  [99,] 11.623434374 11.345634620 11.057456021 10.758933081 10.450118449
#> [100,]           NA           NA           NA           NA           NA
#>               [,57]        [,58]        [,59]       [,60]       [,61]
#>   [1,]           NA           NA           NA          NA          NA
#>   [2,]  0.009991331  0.008256780  0.006811387 0.005610620          NA
#>   [3,]  0.009663535  0.007960924  0.006546560 0.005375179 0.004407753
#>   [4,]  0.009281069  0.007623596  0.006250859 0.005117305 0.004183841
#>   [5,]  0.008847861  0.007248026  0.005926865 0.004839000 0.003945659
#>   [6,]  0.008370711  0.006839770  0.005579054 0.004543814 0.003695979
#>   [7,]  0.007858585  0.006406127  0.005213311 0.004236449 0.003438523
#>   [8,]  0.007321883  0.005955531  0.004836436 0.003922354 0.003177636
#>   [9,]  0.006771737  0.005496989  0.004455684 0.003607359 0.002917998
#>  [10,]  0.006219407  0.005039589  0.004078381 0.003297371 0.002664386
#>  [11,]  0.005675800  0.004592133  0.003711641 0.002998162 0.002421519
#>  [12,]  0.005151145  0.004162889  0.003362179 0.002715240 0.002193976
#>  [13,]  0.004654805  0.003759468  0.003036248 0.002453818 0.001986195
#>  [14,]  0.004195246  0.003388826  0.002739661 0.002218868 0.001802555
#>  [15,]  0.003780128  0.003057375  0.002477921 0.002015264 0.001647527
#>  [16,]  0.003416509  0.002771185  0.002256424 0.001847990 0.001525897
#>  [17,]  0.003111138  0.002536267  0.002080742 0.001722419 0.001443045
#>  [18,]  0.002870830  0.002358927  0.001956955 0.001644652 0.001405294
#>  [19,]  0.002702882  0.002246159  0.001892043 0.001621903 0.001420309
#>  [20,]  0.002615539  0.002206093  0.001894325 0.001662947 0.001497555
#>  [21,]  0.002618478  0.002248459  0.001973921 0.001778596 0.001648804
#>  [22,]  0.002723314  0.002385092  0.002143268 0.001982236 0.001888709
#>  [23,]  0.002944103  0.002630440  0.002417649 0.002290396 0.002235418
#>  [24,]  0.003297854  0.003002094  0.002815760 0.002723360 0.002711256
#>  [25,]  0.003805028  0.003521329  0.003360297 0.003305824 0.003343445
#>  [26,]  0.004490031  0.004213647  0.004078571 0.004067572 0.004164882
#>  [27,]  0.005381701  0.005109330  0.005003129 0.005044203 0.005214947
#>  [28,]  0.006513781  0.006244002  0.006172411 0.006277862 0.006540341
#>  [29,]  0.007925397  0.007659195  0.007631401 0.007818000 0.008195948
#>  [30,]  0.009661542  0.009402928  0.009432311 0.009722143 0.010245688
#>  [31,]  0.011773583  0.011530317  0.011635262 0.012056654 0.012763360
#>  [32,]  0.014319831  0.014104220  0.014309006 0.014897502 0.015833451
#>  [33,]  0.017366184  0.017195943  0.017531663 0.018331027 0.019551905
#>  [34,]  0.020986912  0.020886047  0.021391523 0.022454701 0.024026826
#>  [35,]  0.025265628  0.025265289  0.025987920 0.027377906 0.029379131
#>  [36,]  0.030296514  0.030435753  0.031432223 0.033222743 0.035743139
#>  [37,]  0.036185885  0.036512232  0.037848991 0.040124909 0.043267127
#>  [38,]  0.043054169  0.043623941  0.045377343 0.048234680 0.052113875
#>  [39,]  0.051038403  0.051916609  0.054172613 0.057718056 0.062461238
#>  [40,]  0.060295318  0.061555068  0.064408353 0.068758129 0.074502820
#>  [41,]  0.071005086  0.072726359  0.076278754 0.081556735 0.088448792
#>  [42,]  0.083375784  0.085643451  0.090001534 0.096336458 0.104526939
#>  [43,]  0.097648590  0.100549557  0.105821333 0.113343030 0.122984004
#>  [44,]  0.114103656  0.117723056  0.124013615 0.132848163 0.144087379
#>  [45,]  0.133066578  0.137482925  0.144889032 0.155152786 0.168127166
#>  [46,]  0.154915252  0.160194549  0.168798142 0.180590637 0.195418601
#>  [47,]  0.180086870  0.186275658  0.196136294 0.209532076 0.226304762
#>  [48,]  0.209084639  0.216202090  0.227348417 0.242387900 0.261159414
#>  [49,]  0.242483766  0.250512915  0.262933340 0.279612872 0.300389755
#>  [50,]  0.280936110  0.289814436  0.303447174 0.321708555 0.344438748
#>  [51,]  0.325172827  0.334782417  0.349505228 0.369224973 0.393786610
#>  [52,]  0.376004282  0.386161895  0.401781823 0.422760549 0.448950974
#>  [53,]  0.434316490  0.444763865  0.461007369 0.482959719 0.510485182
#>  [54,]  0.501063371  0.511458173  0.527962073 0.550507624 0.578974123
#>  [55,]  0.577254235  0.587162052  0.603465729 0.626121346 0.655027132
#>  [56,]  0.663936077  0.672823889  0.688363169 0.710537286 0.739267491
#>  [57,]  0.762170549  0.769402063  0.783505219 0.804494461 0.832318324
#>  [58,]  0.873005805  0.877839035  0.889725272 0.908713812 0.934784878
#>  [59,]  0.997443851  0.999031238  1.007811972 1.023873942 1.047233539
#>  [60,]  1.136404469  1.133795800  1.138478968 1.150584104 1.170168307
#>  [61,]  1.290687292  1.282835567  1.282333075 1.289355733 1.304005860
#>  [62,]  1.460934047  1.446704347  1.439842700 1.440574186 1.449050769
#>  [63,]  1.647593366  1.625774695  1.611308690 1.604472761 1.605472770
#>  [64,]  1.850890826  1.820210790  1.796840076 1.781111322 1.773288273
#>  [65,]  2.070806949  2.029949051  1.996337239 1.970361947 1.952348401
#>  [66,]  2.307065736  2.254688994  2.209484918 2.171903910 2.142335762
#>  [67,]  2.559135892  2.493896426  2.435757093 2.385229952 2.342771804
#>  [68,]  2.826246185  2.746820387  2.674435098 2.609665155 2.553036033
#>  [69,]  3.107415404  3.012524277  2.924639387 2.844398823 2.772397467
#>  [70,]  3.401496157  3.289930415  3.185374214 3.088528623 3.000057608
#>  [71,]  3.707230351  3.577875878  3.455583081 3.341114912 3.235202914
#>  [72,]  4.023312752  3.875176032  3.734211422 3.601241755 3.477063369
#>  [73,]  4.348457600  4.180690746  4.020271554 3.868079776 3.724972416
#>  [74,]  4.681462094  4.493387108  4.312903774 4.140944792 3.978422335
#>  [75,]  5.021259741  4.812391622  4.611426611 4.419345354 4.237108350
#>  [76,]  5.366956264  5.137024561  4.915368941 4.703011978 4.500954390
#>  [77,]  5.717841177  5.466809497  5.224476989 4.991901167 4.770113738
#>  [78,]  6.073369171  5.801452102  5.538690303 5.286168353 5.044938795
#>  [79,]  6.433107404  6.140784183  5.858082605 5.586105671 5.325915948
#>  [80,]  6.796647298  6.484671454  6.182765963 5.892043004 5.613564004
#>  [81,]  7.163482654  6.832886746  6.512759915 6.204213862 5.908297727
#>  [82,]  7.532859391  7.184953871  6.847830669 6.522591179 6.210261493
#>  [83,]  7.903605824  7.539971020  7.187309226 6.846701770 6.519141719
#>  [84,]  8.273955738  7.896425999  7.529900696 7.175431674 6.833970155
#>  [85,]  8.641379226  8.252018395  7.873499975 7.506837518 7.152933098
#>  [86,]  9.002438033  8.603505691  8.215030937 7.837981113 7.473203628
#>  [87,]  9.352682639  8.946590953  8.550327060 8.164805299 7.790814927
#>  [88,]  9.686607371  9.275868962  8.874070718 8.482068553 8.100592244
#>  [89,]  9.997677399  9.584845299  9.179806202 8.783353749 8.396159126
#>  [90,] 10.278437501  9.866039080  9.460037788 9.061162885 8.670030039
#>  [91,] 10.520707337 10.111174934  9.706419141 9.307104607 8.913796625
#>  [92,] 10.715861838 10.311463629  9.910034167 9.512175241 9.118408804
#>  [93,] 10.855188700 10.457964048 10.061762643 9.667127216 9.274545067
#>  [94,] 10.930308287 10.542012294 10.152716854 9.762911517 9.373059015
#>  [95,] 10.933635038 10.555697131 10.174728606 9.791173770 9.405481970
#>  [96,] 10.858854121 10.492355235 10.120859891 9.744777074 9.364554719
#>  [97,] 10.701383109 10.347055199  9.985905471 9.618319349 9.244755803
#>  [98,] 10.458786199 10.117036457  9.766852398 9.408609244 9.042789568
#>  [99,] 10.131108337  9.802068625  9.463260318 9.115063024          NA
#> [100,]           NA           NA           NA          NA          NA
#>              [,62]       [,63]        [,64]        [,65]        [,66]
#>   [1,]          NA          NA           NA           NA           NA
#>   [2,]          NA          NA           NA           NA           NA
#>   [3,] 0.003610844 0.002955969 0.0024189988           NA           NA
#>   [4,] 0.003417112 0.002788823 0.0022750979 0.0018558856 0.0015144279
#>   [5,] 0.003213901 0.002615893 0.0021282338 0.0017313448 0.0014089169
#>   [6,] 0.003003336 0.002438770 0.0019795669 0.0016067890 0.0013047115
#>   [7,] 0.002788335 0.002259723 0.0018308458 0.0014835546 0.0012028263
#>   [8,] 0.002572352 0.002081491 0.0016842440 0.0013633721 0.0011046489
#>   [9,] 0.002359147 0.001907107 0.0015422251 0.0012482669 0.0010118712
#>  [10,] 0.002152606 0.001739765 0.0014074516 0.0011404996 0.0009264568
#>  [11,] 0.001956634 0.001582748 0.0012827444 0.0010425548 0.0008506538
#>  [12,] 0.001775108 0.001439419 0.0011711003 0.0009571824 0.0007870576
#>  [13,] 0.001611908 0.001313275 0.0010757696 0.0008874958 0.0007387293
#>  [14,] 0.001471020 0.001208064 0.0010003954 0.0008371313 0.0007093740
#>  [15,] 0.001356698 0.001127975 0.0009492158 0.0008104694 0.0007035834
#>  [16,] 0.001273700 0.001077880 0.0009273314 0.0008129245 0.0007271489
#>  [17,] 0.001227584 0.001063654 0.0009410413 0.0008513062 0.0007874530
#>  [18,] 0.001225070 0.001092550 0.0009982501 0.0009342594 0.0008939451
#>  [19,] 0.001274451 0.001173650 0.0011089517 0.0010727892 0.0010587134
#>  [20,] 0.001386089 0.001318386 0.0012857950 0.0012808786 0.0012971594
#>  [21,] 0.001572956 0.001541133 0.0015447373 0.0015762050 0.0016287843
#>  [22,] 0.001851252 0.001859892 0.0019057879 0.0019809618 0.0020780947
#>  [23,] 0.002241088 0.002297037 0.0023938465 0.0025227874 0.0026756292
#>  [24,] 0.002767235 0.002880155 0.0030396339 0.0032358006 0.0034591065
#>  [25,] 0.003459938 0.003642954 0.0038807108 0.0041617367 0.0044746851
#>  [26,] 0.004355785 0.004626244 0.0049625730 0.0053511693 0.0057783206
#>  [27,] 0.005498624 0.005878965 0.0063398066 0.0068647984 0.0074371933
#>  [28,] 0.006940509 0.007459252 0.0080772773 0.0087747717 0.0095311688
#>  [29,] 0.008742663 0.009435509 0.0102513197 0.0111659987 0.0121542431
#>  [30,] 0.010976428 0.011887453 0.0129508864 0.0141374057 0.0154159075
#>  [31,] 0.013724180 0.014907102 0.0162786063 0.0178030695 0.0194423611
#>  [32,] 0.017080174 0.018599658 0.0203516974 0.0222931600 0.0243774833
#>  [33,] 0.021151301 0.023084236 0.0253026738 0.0277546158 0.0303834749
#>  [34,] 0.026057724 0.028494415 0.0312797889 0.0343514759 0.0376410710
#>  [35,] 0.031933365 0.034978551 0.0384471583 0.0422647922 0.0463492327
#>  [36,] 0.038926257 0.042699843 0.0469845163 0.0516920603 0.0567242350
#>  [37,] 0.047198727 0.051836121 0.0570865760 0.0628461191 0.0689980855
#>  [38,] 0.056927455 0.062579371 0.0689619802 0.0759534972 0.0834162371
#>  [39,] 0.068303429 0.075135019 0.0828318626 0.0912522116 0.1002345950
#>  [40,] 0.081531852 0.089721012 0.0989280612 0.1089890649 0.1197158587
#>  [41,] 0.096832064 0.106566785 0.1174910653 0.1294165240 0.1421252943
#>  [42,] 0.114437565 0.125912199 0.1387678042 0.1527893086 0.1677260802
#>  [43,] 0.134596236 0.148006559 0.1630094152 0.1793608531 0.1967744226
#>  [44,] 0.157570823 0.173107842 0.1904691469 0.2093798388 0.2295146785
#>  [45,] 0.183639765 0.201482238 0.2214005605 0.2430870112 0.2661747574
#>  [46,] 0.213098411 0.233404099 0.2560561798 0.2807124972 0.3069620817
#>  [47,] 0.246260587 0.269156351 0.2946867140 0.3224738178 0.3520603805
#>  [48,] 0.283460458 0.309031361 0.3375409217 0.3685747476 0.4016275482
#>  [49,] 0.325054518 0.353332174 0.3848661147 0.4192051015 0.4557947378
#>  [50,] 0.371423449 0.402373950 0.4369092079 0.4745414385 0.5146667620
#>  [51,] 0.422973515 0.456485328 0.4939181183 0.5347485643 0.5783237613
#>  [52,] 0.480137056 0.516009344 0.5561432134 0.5999815938 0.6468239668
#>  [53,] 0.543371579 0.581303471 0.6238384070 0.6703882249 0.7202072533
#>  [54,] 0.613156935 0.652738263 0.6972614360 0.7461107786 0.7984990610
#>  [55,] 0.689990039 0.730694113 0.7766728135 0.8272874996 0.8817141722
#>  [56,] 0.774376741 0.815555668 0.8623329779 0.9140526060 0.9698597924
#>  [57,] 0.866820523 0.907703556 0.9544972482 1.0065346293 1.0629374031
#>  [58,] 0.967807995 1.007503312 1.0534083581 1.1048527203 1.1609429537
#>  [59,] 1.077791420 1.115291612 1.1592865830 1.2091108037 1.2638651334
#>  [60,] 1.197168868 1.231360292 1.2723177777 1.3193897401 1.3716817155
#>  [61,] 1.326263003 1.355939003 1.3926399988 1.4357379905 1.4843542775
#>  [62,] 1.465299888 1.489177704 1.5203297554 1.5581616327 1.6018219447
#>  [63,] 1.614389569 1.631130591 1.6553892783 1.6866149235 1.7239951467
#>  [64,] 1.773510459 1.781743312 1.7977364798 1.8209928880 1.8507506724
#>  [65,] 1.942499662 1.940845440 1.9471994252 1.9611275874 1.9819295017
#>  [66,] 2.121051318 2.108150174 2.1035171252 2.1067897326 2.1173389420
#>  [67,] 2.308724740 2.283262915 2.2663482205 2.2576971195 2.2567604513
#>  [68,] 2.504963543 2.465699887 2.4352886563 2.4135309334 2.3999641596
#>  [69,] 2.709126142 2.654917154 2.6098987152 2.5739603076 2.5467304992
#>  [70,] 2.920526933 2.850349401 2.7897388208 2.7386746245 2.6968785303
#>  [71,] 3.138486201 3.051456623 2.9744123912 2.9074219805 2.8502995503
#>  [72,] 3.362385498 3.257775599 3.1636127896 3.0800510712 3.0069934787
#>  [73,] 3.591723887 3.468971764 3.3571702091 3.2565525954 3.1671044094
#>  [74,] 3.826169338 3.684885976 3.5550932677 3.4370952608 3.3309507575
#>  [75,] 4.065598755 3.905569899 3.7575993296 3.6220507442 3.4990447179
#>  [76,] 4.310119756 4.131303413 3.9651272476 3.8120016409 3.6720954483
#>  [77,] 4.560067636 4.362587683 4.1783264732 4.0077266753 3.8509905954
#>  [78,] 4.815971901 4.600108506 4.3980173843 4.2101583018 4.0367515950
#>  [79,] 5.078488475 4.844666200 4.6251192811 4.4203093565 4.2304596244
#>  [80,] 5.348296105 5.097070626 4.8605447676 4.6391675919 4.4331511521
#>  [81,] 5.625958491 5.358002905 5.1050620686 4.8675596484 4.6456846236
#>  [82,] 5.911757100 5.627848686 5.3591300590 5.1059891198 4.8685827931
#>  [83,] 6.205503177 5.906511337 5.6227141699 5.3544566373 5.1018583371
#>  [84,] 6.506340890 6.193216756 5.8950945873 5.6122730418 5.3448334200
#>  [85,] 6.812556455 6.486324384 6.1746809731 5.8778794499 5.5959665199
#>  [86,] 7.121410188 6.783161079 6.4588499917 6.1486900310 5.8527017930
#>  [87,] 7.429009392 7.079895519 6.7438229401 6.4209743364 6.1113572835
#>  [88,] 7.730239608 7.371470458 7.0246005305 6.6897958340 6.3670681506
#>  [89,] 8.018769896 7.651608460 7.2949702198 6.9490217500 6.6137996510
#>  [90,] 8.287144449 7.912903429 7.5475983828 7.1914163632 6.8444418026
#>  [91,] 8.526968087 8.147005683 7.7742151354 7.4088255703 7.0509934956
#>  [92,] 8.729187213 8.344902442 7.9658939130 7.5924549836 7.2248384278
#>  [93,] 8.884461002 8.497288865 8.1134212434 7.7332372751 7.3571088208
#>  [94,] 8.983610251 8.595017429 8.2077448573 7.8222772430 7.4391257073
#>  [95,] 9.018123977 8.629606000 8.2404807761 7.8513555431 7.4628970472
#>  [96,] 8.980696860 8.593777802 8.2044527461 7.8134646564 7.4216474697
#>  [97,] 8.865764658 8.482000253 8.0942309145 7.7033440028 7.3103466279
#>  [98,] 8.670000205 8.290984811 7.9066315679           NA           NA
#>  [99,]          NA          NA           NA           NA           NA
#> [100,]          NA          NA           NA           NA           NA
#>               [,67]        [,68]        [,69]        [,70]        [,71]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,] 0.0012367804           NA           NA           NA           NA
#>   [5,] 0.0011474233 0.0009356919 0.0007645338           NA           NA
#>   [6,] 0.0010603332 0.0008629471 0.0007037715 0.0005756346 0.0004727072
#>   [7,] 0.0009762760 0.0007937330 0.0006468772 0.0005289305 0.0004343976
#>   [8,] 0.0008963780 0.0007289789 0.0005946335 0.0004869876 0.0004009010
#>   [9,] 0.0008220813 0.0006699432 0.0005481660 0.0004508366 0.0003731813
#>  [10,] 0.0007551347 0.0006182237 0.0005089700 0.0004219054 0.0003526231
#>  [11,] 0.0006976275 0.0005758099 0.0004789785 0.0004021007 0.0003411259
#>  [12,] 0.0006520716 0.0005451828 0.0004606781 0.0003939382 0.0003412465
#>  [13,] 0.0006215389 0.0005294696 0.0004572804 0.0004007295 0.0003564001
#>  [14,] 0.0006098584 0.0005326602 0.0004729572 0.0004268346 0.0003911293
#>  [15,] 0.0006218807 0.0005598938 0.0005131487 0.0004779920 0.0004514541
#>  [16,] 0.0006638171 0.0006178243 0.0005849562 0.0005617380 0.0005453165
#>  [17,] 0.0007436623 0.0007150768 0.0006976326 0.0006879297 0.0006831357
#>  [18,] 0.0008717103 0.0008628053 0.0008631820 0.0008693878 0.0008784903
#>  [19,] 0.0010611760 0.0010753656 0.0010970859 0.0011226734 0.0011489460
#>  [20,] 0.0013289306 0.0013711150 0.0014191673 0.0014690172 0.0015170446
#>  [21,] 0.0016963630 0.0017733507 0.0018546073 0.0019354125 0.0020114723
#>  [22,] 0.0021903735 0.0023113957 0.0024351232 0.0025558844 0.0026684152
#>  [23,] 0.0028445047 0.0030218348 0.0032003126 0.0033729398 0.0035331117
#>  [24,] 0.0037002056 0.0039499012 0.0041991607 0.0044391949 0.0046615946
#>  [25,] 0.0048082232 0.0051510006 0.0054917001 0.0058191673 0.0061226119
#>  [26,] 0.0062300990 0.0066923525 0.0071507964 0.0075912050 0.0079996925
#>  [27,] 0.0080397430 0.0086547129 0.0092640216 0.0098495080 0.0103933117
#>  [28,] 0.0103250390 0.0111341285 0.0119355579 0.0127061796 0.0134230848
#>  [29,] 0.0131894246 0.0142436553 0.0152880552 0.0162932231 0.0172298979
#>  [30,] 0.0167533716 0.0181149561 0.0194643486 0.0207643756 0.0219778566
#>  [31,] 0.0211556787 0.0228996767 0.0246289177 0.0262966525 0.0278559116
#>  [32,] 0.0265544755 0.0287704817 0.0309689564 0.0330914511 0.0350789974
#>  [33,] 0.0331278274 0.0359216236 0.0386949064 0.0413750510 0.0438885030
#>  [34,] 0.0410738255 0.0445689086 0.0480403006 0.0513983381 0.0545518818
#>  [35,] 0.0506100503 0.0549489277 0.0592607628 0.0634355794 0.0673612123
#>  [36,] 0.0619723053 0.0673174321 0.0726320250 0.0777820898 0.0826305306
#>  [37,] 0.0754125399 0.0819467522 0.0884468453 0.0947506597 0.1006917873
#>  [38,] 0.0911959107 0.0991221989 0.1070107500 0.1146666526 0.1218893286
#>  [39,] 0.1095969728 0.1191374288 0.1286365768 0.1378617435 0.1465728642
#>  [40,] 0.1308950432 0.1422888177 0.1536378619 0.1646663428 0.1750889694
#>  [41,] 0.1553688389 0.1688689526 0.1823211938 0.1954008381 0.2077712645
#>  [42,] 0.1832905530 0.1991594285 0.2149777394 0.2303658832 0.2449295228
#>  [43,] 0.2149195970 0.2334232099 0.2518742390 0.2698320635 0.2868380702
#>  [44,] 0.2504962928 0.2718968871 0.2932438460 0.3140293617 0.3337239483
#>  [45,] 0.2902358410 0.3147832145 0.3392772575 0.3631369311 0.3857554030
#>  [46,] 0.3343229175 0.3622443518 0.3901146316 0.4172737398 0.4430313345
#>  [47,] 0.3829072495 0.4143962407 0.4458388006 0.4764906781 0.5055723749
#>  [48,] 0.4361004898 0.4713045230 0.5064702753 0.5407647062 0.5733142538
#>  [49,] 0.4939746460 0.5329823444 0.5719644712 0.6099955604 0.6461040492
#>  [50,] 0.5565622250 0.5993902907 0.6422114882 0.6840054286 0.7236998129
#>  [51,] 0.6238581280 0.6704385682 0.7170386284 0.7625418513 0.8057738901
#>  [52,] 0.6958231889 0.7459913818 0.7962156646 0.8452839143 0.8919200477
#>  [53,] 0.7723890944 0.8258732904 0.8794626761 0.9318515795 0.9816642842
#>  [54,] 0.8534642824 0.9098771494 0.9664600676 1.0218177749 1.0744789389
#>  [55,] 0.9389402930 0.9977730960 1.0568602065 1.1147226491 1.1697994733
#>  [56,] 1.0286979744 1.0893179290 1.1502999692 1.2100892187 1.2670430848
#>  [57,] 1.1226129312 1.1842641795 1.2464134022 1.3074395134 1.3656281583
#>  [58,] 1.2205596636 1.2823682004 1.3448436920 1.4063102848 1.4649934861
#>  [59,] 1.3224139919 1.3833967094 1.4452537225 1.5062673905 1.5646162099
#>  [60,] 1.4280535785 1.4871314193 1.5473346641 1.6069181143 1.6640275626
#>  [61,] 1.5373566569 1.5933716570 1.6508122946 1.7079209228 1.7628257147
#>  [62,] 1.6501994031 1.7019352011 1.7554510694 1.8089924659 1.8606853413
#>  [63,] 1.7664527333 1.8126579070 1.8610563035 1.9099119912 1.9573638907
#>  [64,] 1.8859796128 1.9253930125 1.9674751717 2.0105236952 2.0527049173
#>  [65,] 2.0086341847 2.0400112639 2.0745975057 2.1107378512 2.1466391929
#>  [66,] 2.1342641106 2.1564031283 2.1823575440 2.2105317695 2.2391845746
#>  [67,] 2.2627174193 2.2744843169 2.2907377990 2.3099517164 2.3304457381
#>  [68,] 2.3938548531 2.3942055984 2.3997760317 2.4091168113 2.4206148453
#>  [69,] 2.5275681639 2.5155674180 2.5095759309 2.5082256030 2.5099739688
#>  [70,] 2.6638040640 2.6386391660 2.6203215018 2.6075655078 2.5988996542
#>  [71,] 2.8025926126 2.7635820917 2.7322943949 2.7075245943 2.6878693688
#>  [72,] 2.9440777891 2.8906738997 2.8458925184 2.8086043789 2.7774688268
#>  [73,] 3.0885469720 3.0203320931 2.9616473618 2.9114314293 2.8683983604
#>  [74,] 3.2364551155 3.1531322468 3.0802366155 3.0167647667 2.9614757218
#>  [75,] 3.3884387389 3.2898167372 3.2024880304 3.1254954227 3.0576320671
#>  [76,] 3.5453145351 3.4312891388 3.3293701338 3.2386341580 3.1578974925
#>  [77,] 3.7080575832 3.5785896452 3.4619655183 3.3572833957 3.2633724796
#>  [78,] 3.8777549028 3.7328475506 3.6014230215 3.4825899422 3.3751820314
#>  [79,] 4.0555314439 3.8952080870 3.7488862672 3.6156761009 3.4944101993
#>  [80,] 4.2424475558 4.0667327342 3.9053977244 3.7575483350 3.6220141103
#>  [81,] 4.4393694341 4.2482744296 4.0717796003 3.9089846427 3.7587184616
#>  [82,] 4.6468168689 4.4403317732 4.2484953922 4.0704041621 3.9048936574
#>  [83,] 4.8647956006 4.6428891574 4.4354986134 4.2417250642 4.0604231726
#>  [84,] 5.0926244921 4.8552525265 4.6320778488 4.4222193272 4.2245681519
#>  [85,] 5.3287702764 5.0758929214 4.8367096694 4.6103752650 4.3958394767
#>  [86,] 5.5707045548 5.3023118423 5.0469327590 4.8037804927 4.5718893205
#>  [87,] 5.8147987533 5.5309434965 5.2592576713 4.9990390909 4.7494353287
#>  [88,] 6.0562726783 5.7571090022 5.4691267007 5.1917368835 4.9242308018
#>  [89,] 6.2892109843 5.9750364129 5.6709372750 5.3764677907 5.0910934233
#>  [90,] 6.5066592171 6.1779579291 5.8581399384 5.5469320341 5.2440030424
#>  [91,] 6.7008071060 6.3582918612 6.0234183622 5.6961135074 5.3762757039
#>  [92,] 6.8632615625 6.5079118543 6.1589539343 5.8165388913 5.4808165131
#>  [93,] 6.9854055583 6.6184997437 6.2567714690 5.9006151923 5.5504481207
#>  [94,] 7.0588319745 6.6819714096 6.3091556505 5.9410355286 5.5783047977
#>  [95,] 7.0758339851 6.6909574882 6.3091203298 5.9312354944 5.5582745845
#>  [96,] 7.0299260174 6.6393132174 6.2509051729           NA           NA
#>  [97,] 6.9163623886           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,72]        [,73]        [,74]        [,75]        [,76]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,] 0.0003902797           NA           NA           NA           NA
#>   [7,] 0.0003588491 0.0002987429 0.0002512797           NA           NA
#>   [8,] 0.0003322404 0.0002777089 0.0002347088 0.0002012320           NA
#>   [9,] 0.0003113697 0.0002623547 0.0002237428 0.0001936932 0.0001708395
#>  [10,] 0.0002975939 0.0002540171 0.0002197009 0.0001929689 0.0001725891
#>  [11,] 0.0002928148 0.0002546028 0.0002244901 0.0002009578 0.0001829035
#>  [12,] 0.0002996330 0.0002667504 0.0002407756 0.0002203345 0.0002044461
#>  [13,] 0.0003215609 0.0002940547 0.0002722126 0.0002547875 0.0002409070
#>  [14,] 0.0003633066 0.0003413631 0.0003237530 0.0003093328 0.0002973215
#>  [15,] 0.0004311422 0.0004151594 0.0004020431 0.0003907213 0.0003804825
#>  [16,] 0.0005333719 0.0005240524 0.0005159272 0.0005079554 0.0004994655
#>  [17,] 0.0006809158 0.0006793856 0.0006770804 0.0006729372 0.0006662866
#>  [18,] 0.0008880296 0.0008959897 0.0009007870 0.0009012685 0.0008967173
#>  [19,] 0.0011731783 0.0011930970 0.0012068906 0.0012132274 0.0012112781
#>  [20,] 0.0015600823 0.0015954385 0.0016209333 0.0016349414 0.0016364354
#>  [21,] 0.0020789536 0.0021345410 0.0021755053 0.0021997779 0.0022060212
#>  [22,] 0.0027679338 0.0028502384 0.0029118182 0.0029499677 0.0029628915
#>  [23,] 0.0036747398 0.0037924026 0.0038815098 0.0039384679 0.0039608320
#>  [24,] 0.0048585150 0.0050228916 0.0051486748 0.0052310614 0.0052667072
#>  [25,] 0.0063918684 0.0066176971 0.0067921069 0.0069086742 0.0069628337
#>  [26,] 0.0083630704 0.0086692567 0.0089077123 0.0090698724 0.0091495400
#>  [27,] 0.0108783522 0.0112888761 0.0116110385 0.0118334790 0.0119478489
#>  [28,] 0.0140642341 0.0146091799 0.0150398323 0.0153412208 0.0155021927
#>  [29,] 0.0180697825 0.0187864836 0.0193565139 0.0197602872 0.0199830366
#>  [30,] 0.0230686666 0.0240029511 0.0247504221 0.0252856496 0.0255892570
#>  [31,] 0.0292608635 0.0304683715 0.0314396565 0.0321419588 0.0325500824
#>  [32,] 0.0368738300 0.0384213640 0.0396723126 0.0405848081 0.0411263795
#>  [33,] 0.0461629470 0.0481298002 0.0497268869 0.0509011252 0.0516110397
#>  [34,] 0.0574110256 0.0598902171 0.0619116109 0.0634084448 0.0643282057
#>  [35,] 0.0709266679 0.0740259992 0.0765624790 0.0784528097 0.0796310811
#>  [36,] 0.0870412880 0.0908841177 0.0940397439 0.0964050680 0.0978980778
#>  [37,] 0.1061046307 0.1108302530 0.1147226947 0.1176553683 0.1195270984
#>  [38,] 0.1284786760 0.1342421780 0.1390025873 0.1426057169 0.1449278117
#>  [39,] 0.1545298885 0.1615013560 0.1672736758 0.1716605436 0.1745118658
#>  [40,] 0.1846198586 0.1929828047 0.1999224007 0.2052153329 0.2086810986
#>  [41,] 0.2190944924 0.2290433910 0.2373149064 0.2436435040 0.2478139352
#>  [42,] 0.2582720207 0.2700088492 0.2797832017 0.2872818674 0.2922503145
#>  [43,] 0.3024302246 0.3161599500 0.3276104161 0.3364151357 0.3422756426
#>  [44,] 0.3517933917 0.3677183767 0.3810157457 0.3912601152 0.3981044227
#>  [45,] 0.4065196238 0.4248329780 0.4401398068 0.4519503328 0.4598643478
#>  [46,] 0.4666891933 0.4875671587 0.5050312057 0.5185219540 0.5275817477
#>  [47,] 0.5322946897 0.5558882110 0.5756351927 0.5909019060 0.6011693404
#>  [48,] 0.6032336906 0.6296593941 0.6517852609 0.6688991179 0.6804172365
#>  [49,] 0.6793046318 0.7086355008 0.7331984913 0.7521997245 0.7649880794
#>  [50,] 0.7602064328 0.7924625313 0.8194753148 0.8403669457 0.8544170589
#>  [51,] 0.8455422582 0.8806819030 0.9101041593 0.9328461408 0.9481173199
#>  [52,] 0.9348275697 0.9727393862 1.0044711998 1.0289752705 1.0453910027
#>  [53,] 1.0275023607 1.0679986700 1.1018751184 1.1280006737 1.1454458182
#>  [54,] 1.1229471843 1.1657591554 1.2015464575 1.2290977210 1.2474166936
#>  [55,] 1.2205023097 1.2652772722 1.3026708170 1.3313955528 1.3503916572
#>  [56,] 1.3194890978 1.3657903380 1.4044148477 1.4340047917 1.4534407957
#>  [57,] 1.4192324999 1.4665417665 1.5059537558 1.5360468583 1.5556468394
#>  [58,] 1.5190834806 1.5668063016 1.6064988778 1.6366833512 1.6561357566
#>  [59,] 1.6184401623 1.6659139283 1.7053238490 1.7351439009 1.7541056752
#>  [60,] 1.7167665972 1.7632712084 1.8017879705 1.8307509847 1.8488525294
#>  [61,] 1.8136082886 1.8583789972 1.8953555892 1.9229404025 1.9397910486
#>  [62,] 1.9086038988 1.9508458177 1.9856106318 2.0112764490 2.0264700507
#>  [63,] 2.0014929549 2.0403965618 2.0722658469 2.0954612512 2.1085814599
#>  [64,] 2.0921197765 2.1268766226 2.1551667711 2.1753382304 2.1859629822
#>  [65,] 2.1804342344 2.2102519925 2.2342909005 2.2508901496 2.2585949101
#>  [66,] 2.2664902634 2.2906062164 2.3097429587 2.3222326572 2.3265920090
#>  [67,] 2.3504432445 2.3681353468 2.3817474506 2.3896045857 2.3901918296
#>  [68,] 2.4325473934 2.4431421219 2.4506398318 2.4533564501 2.4497410100
#>  [69,] 2.5131541186 2.5160304872 2.5168575736 2.5139385862 2.5056811639
#>  [70,] 2.5927119379 2.5873012598 2.5809321333 2.5718901447 2.5585357494
#>  [71,] 2.6717679723 2.6575492252 2.6434823797 2.6278297183 2.6088989009
#>  [72,] 2.7509703325 2.7274612915 2.7052093811 2.6824477677 2.6574265892
#>  [73,] 2.8310699246 2.7978145641 2.7668917250 2.7365002637 2.7048297283
#>  [74,] 2.9129194369 2.8694724439 2.8293797624 2.7908021814 2.7518680338
#>  [75,] 2.9974666200 2.9433761810 2.8935864794 2.8462187469 2.7993426641
#>  [76,] 3.0857385569 3.0205288557 2.9604721778 2.9036517684 2.8480850537
#>  [77,] 3.1788135358 3.1019685998 3.0310199205 2.9640180780 2.8989389724
#>  [78,] 3.2777774686 3.1887281062 3.1061988317 3.0282171663 2.9527328281
#>  [79,] 3.3836625974 3.2817781591 3.1869129277 3.0970855744 3.0102396384
#>  [80,] 3.4973675050 3.3819540658 3.2739341813 3.1713365527 3.0721229678
#>  [81,] 3.6195591655 3.4898654593 3.3678200115 3.2514848876 3.1388684604
#>  [82,] 3.7505598389 3.6057918983 3.4688172430 3.3377585860 3.2107023419
#>  [83,] 3.8902239098 3.7295688837 3.5767567036 3.4300011792 3.2875003161
#>  [84,] 4.0378121065 3.8604711825 3.6909448542 3.5275706133 3.3686924798
#>  [85,] 4.1918727124 3.9971024988 3.8100609821 3.6292428341 3.4531720457
#>  [86,] 4.3501411674 4.1373023256 3.9320703095 3.7331300287 3.5392175445
#>  [87,] 4.5094706228 4.2780820323 4.0541646413 3.8366248064 3.6244395419
#>  [88,] 4.6658063337 4.4156026451 4.1727426548 3.9363821428 3.7057634815
#>  [89,] 4.8142160607 4.5452061698 4.2834414108 4.0283504395 3.7794598168
#>  [90,] 4.9489867480 4.6615105084 4.3812289459 4.1078613782 3.8412309150
#>  [91,] 5.0637945525 4.7585749275 4.4605647665 4.1697852219 3.8863611686
#>  [92,] 5.1519508000 4.8301386009 4.5156306659 4.2087538064 3.9099322807
#>  [93,] 5.2067207024 4.8699290463 4.5406285795 4.2194477264           NA
#>  [94,] 5.2217048853 4.8720304892 4.5301353891           NA           NA
#>  [95,] 5.1912662768           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,77]        [,78]        [,79]        [,80]        [,81]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,]           NA           NA           NA           NA           NA
#>   [8,]           NA           NA           NA           NA           NA
#>   [9,] 0.0001542337           NA           NA           NA           NA
#>  [10,] 0.0001577234 0.0001478955           NA           NA           NA
#>  [11,] 0.0001695970 0.0001606528 0.0001560190 0.0001559824           NA
#>  [12,] 0.0001924835 0.0001841518 0.0001794801 0.0001788302 0.0001829198
#>  [13,] 0.0002300409 0.0002219833 0.0002168489 0.0002150833 0.0002174885
#>  [14,] 0.0002872758 0.0002790767 0.0002729294 0.0002693756 0.0002693195
#>  [15,] 0.0003709573 0.0003621107 0.0003542449 0.0003480129 0.0003444453
#>  [16,] 0.0004901452 0.0004800393 0.0004695552 0.0004594780 0.0004509959
#>  [17,] 0.0006568516 0.0006447508 0.0006305078 0.0006150662 0.0005998125
#>  [18,] 0.0008868620 0.0008718872 0.0008524464 0.0008296755 0.0008052130
#>  [19,] 0.0012007378 0.0011818457 0.0011554011 0.0011227765 0.0010859308
#>  [20,] 0.0016250249 0.0016009867 0.0015652854 0.0015195849 0.0014662531
#>  [21,] 0.0021936890 0.0021630709 0.0021153195 0.0020524586 0.0019773770
#>  [22,] 0.0029497937 0.0029109415 0.0028476997 0.0027625370 0.0026590041
#>  [23,] 0.0039474316 0.0038984600 0.0038155213 0.0037016317 0.0035611805
#>  [24,] 0.0052539020 0.0051926939 0.0050849523 0.0049343665 0.0047463822
#>  [25,] 0.0069521197 0.0068763359 0.0067376420 0.0065405496 0.0062918293
#>  [26,] 0.0091432132 0.0090503173 0.0088733227 0.0086177403 0.0082919927
#>  [27,] 0.0119492504 0.0118365506 0.0116125438 0.0112839481 0.0108612336
#>  [28,] 0.0155159973 0.0153807079 0.0150994441 0.0146803729 0.0141364870
#>  [29,] 0.0200155856 0.0198549093 0.0195044366 0.0189740632 0.0182798692
#>  [30,] 0.0256489307 0.0254601602 0.0250266463 0.0243603330 0.0234810550
#>  [31,] 0.0326477040 0.0324283429 0.0318959052 0.0310647468 0.0299592381
#>  [32,] 0.0412756379 0.0410235341 0.0403740779 0.0393444463 0.0379644535
#>  [33,] 0.0518289115 0.0515423961 0.0507554638 0.0494885708 0.0477780206
#>  [34,] 0.0646353520 0.0643133734 0.0633660096 0.0618175048 0.0597118461
#>  [35,] 0.0800521870 0.0796944257 0.0785610613 0.0766806877 0.0741063273
#>  [36,] 0.0984620980 0.0980690447 0.0967214041 0.0944527354 0.0913266119
#>  [37,] 0.1202673660 0.1198403444 0.1182473793 0.1155276662 0.1117570118
#>  [38,] 0.1458819647 0.1454230766 0.1435509312 0.1403110853 0.1357934278
#>  [39,] 0.1757215451 0.1752335178 0.1730455287 0.1692102746 0.1638337340
#>  [40,] 0.2101913718 0.2096772873 0.2071340256 0.2026222512 0.1962661845
#>  [41,] 0.2496724085 0.2491352995 0.2461946594 0.2409199932 0.2334560375
#>  [42,] 0.2945059033 0.2939482042 0.2905655495 0.2844371911 0.2757307448
#>  [43,] 0.3449769851 0.3443998376 0.3405282129 0.3334520367 0.3233642114
#>  [44,] 0.4012979397 0.4007003592 0.3962907793 0.3881707250 0.3765607784
#>  [45,] 0.4635919730 0.4629698956 0.4579717235 0.4487114764 0.4354397201
#>  [46,] 0.5318783770 0.5312236175 0.5255850426 0.5150899914 0.5000211393
#>  [47,] 0.6060600716 0.6053592351 0.5990278596 0.5872073065 0.5702142002
#>  [48,] 0.6859144972 0.6851478951 0.6780714330 0.6648410089 0.6458086241
#>  [49,] 0.7710887599 0.7702293898 0.7623564735 0.7476406896 0.7264702910
#>  [50,] 0.8610997820 0.8601124309 0.8513935109 0.8351283558 0.8117416345
#>  [51,] 0.9553399891 0.9541805164 0.9445688227 0.9267042872 0.9010472816
#>  [52,] 1.0530887660 1.0517036132 1.0411561317 1.0216585223 0.9937050919
#>  [53,] 1.1535295742 1.1518555296 1.1403339245 1.1191878012 1.0889424059
#>  [54,] 1.2557722399 1.2537364631 1.2412078555 1.2184174151 1.1859169372
#>  [55,] 1.3588795463 1.3563998268 1.3428373174 1.3184270314 1.2837413803
#>  [56,] 1.4618969142 1.4588821050 1.4442649093 1.4182792216 1.3815104796
#>  [57,] 1.5638836742 1.5602342013 1.5445472508 1.5170491522 1.4783290508
#>  [58,] 1.6639442463 1.6595525636 1.6427854187 1.6138537336 1.5733393029
#>  [59,] 1.7612574873 1.7560083104 1.7381532308 1.7078784890 1.6657457937
#>  [60,] 1.8551025426 1.8488726754 1.8299217083 1.7984005247 1.7548364844
#>  [61,] 1.9448797713 1.9375373244 1.9174782971 1.8848062457 1.8399986391
#>  [62,] 2.0301256735 2.0215284787 2.0003398224 1.9666028695 1.9207287312
#>  [63,] 2.1105212221 2.1005142680 2.0781586562 2.0434233041 1.9966360371
#>  [64,] 2.1858935449 2.1743052975 2.1507221526 2.1150245387 2.0674401748
#>  [65,] 2.2562114599 2.2428489967 2.2179459960 2.1812802858 2.1329634297
#>  [66,] 2.3215758863 2.3062188466 2.2798626506 2.2421691529 2.1931192255
#>  [67,] 2.3822065629 2.3646000175 2.3366065310 2.2977600415 2.2478984935
#>  [68,] 2.4384267600 2.4182732076 2.3883977742 2.3481967122 2.2973559036
#>  [69,] 2.4906477159 2.4675985288 2.4355265371 2.3936834745 2.3415978987
#>  [70,] 2.5393543486 2.5130011003 2.4783395413 2.4344737304 2.3807742020
#>  [71,] 2.5850933768 2.5549595867 2.5172301419 2.4708626166 2.4150739456
#>  [72,] 2.6284643666 2.5939982787 2.5526325305 2.5031842923 2.4447268257
#>  [73,] 2.6701134496 2.6306825193 2.5850198504 2.5318135540 2.4700087976
#>  [74,] 2.7107286163 2.6656163983 2.6149050943 2.5571705180 2.4912508601
#>  [75,] 2.7510346732 2.6994407863 2.6428427659 2.5797262023 2.5088485630
#>  [76,] 2.7917852748 2.7328290594 2.6694285385 2.6000060817 2.5232691251
#>  [77,] 2.8337490172 2.7664773972 2.6952936559 2.6185882010 2.5350525898
#>  [78,] 2.8776865015 2.8010864279 2.7210906983 2.6360923291 2.5448033875
#>  [79,] 2.9243156300 2.8373313175 2.7474676644 2.6531569930 2.5531690934
#>  [80,] 2.9742632284 2.8758182163 2.7750281463 2.6704021045 2.5608041127
#>  [81,] 3.0280023846 2.9170262712 2.8042767025 2.6883762686 2.5683174742
#>  [82,] 3.0857766272 2.9612361559 2.8355503060 2.7074896907 2.5762058068
#>  [83,] 3.1475141135 3.0084481399 2.8689388537 2.7279357527 2.5847747717
#>  [84,] 3.2127372179 3.0582949631 2.9042000013 2.7496066365 2.5940545488
#>  [85,] 3.2804750959 3.1099569965 2.9406758176 2.7720106008 2.6037171735
#>  [86,] 3.3491887149 3.1620890967 2.9772206726 2.7942004018 2.6130053356
#>  [87,] 3.4167192239 3.2127699396 3.0121511136 2.8147236069 2.6206833767
#>  [88,] 3.4802711169 3.2594851695 3.0432289518 2.8316058927 2.6250213944
#>  [89,] 3.5364411784 3.2991551614 3.0676881350 2.8423776065 2.6238223345
#>  [90,] 3.5813024672 3.3282163726 3.0823140080 2.8441517067           NA
#>  [91,] 3.6105494748 3.3427620121           NA           NA           NA
#>  [92,] 3.6197060323           NA           NA           NA           NA
#>  [93,]           NA           NA           NA           NA           NA
#>  [94,]           NA           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,82]        [,83]        [,84]        [,85]        [,86]
#>   [1,]           NA           NA           NA           NA           NA
#>   [2,]           NA           NA           NA           NA           NA
#>   [3,]           NA           NA           NA           NA           NA
#>   [4,]           NA           NA           NA           NA           NA
#>   [5,]           NA           NA           NA           NA           NA
#>   [6,]           NA           NA           NA           NA           NA
#>   [7,]           NA           NA           NA           NA           NA
#>   [8,]           NA           NA           NA           NA           NA
#>   [9,]           NA           NA           NA           NA           NA
#>  [10,]           NA           NA           NA           NA           NA
#>  [11,]           NA           NA           NA           NA           NA
#>  [12,]           NA           NA           NA           NA           NA
#>  [13,] 0.0002252650           NA           NA           NA           NA
#>  [14,] 0.0002740708 0.0002854048           NA           NA           NA
#>  [15,] 0.0003449919 0.0003515806 0.0003666990           NA           NA
#>  [16,] 0.0004457392 0.0004458372 0.0004539962 0.0004736020           NA
#>  [17,] 0.0005866115 0.0005778570 0.0005765453 0.0005863732 0.0006118668
#>  [18,] 0.0007812277 0.0007604619 0.0007462947 0.0007428329 0.0007550346
#>  [19,] 0.0010474282 0.0010104679 0.0009789338 0.0009574727 0.0009516070
#>  [20,] 0.0014083665 0.0013497228 0.0012948694 0.0012491623 0.0012188609
#>  [21,] 0.0018938142 0.0018063480 0.0017203948 0.0016422390 0.0015791019
#>  [22,] 0.0025416948 0.0024161996 0.0022890676 0.0021677944 0.0020608528
#>  [23,] 0.0033998570 0.0032245601 0.0030433075 0.0028651675 0.0027002361
#>  [24,] 0.0045280866 0.0042880594 0.0040362123 0.0037836455 0.0035425502
#>  [25,] 0.0060003417 0.0056768130 0.0053335829 0.0049843618 0.0046440329
#>  [26,] 0.0079071770 0.0074767434 0.0070161252 0.0065423653 0.0060737861
#>  [27,] 0.0103583002 0.0097920329 0.0091817807 0.0085488140 0.0079158228
#>  [28,] 0.0134851757 0.0127476261 0.0119481100 0.0111132256 0.0102711725
#>  [29,] 0.0174435596 0.0164916732 0.0154546277 0.0143656884 0.0132599587
#>  [30,] 0.0224158189 0.0211977738 0.0198649555 0.0184589123 0.0170233370
#>  [31,] 0.0286128532 0.0270668480 0.0253686321 0.0235699684 0.0217251563
#>  [32,] 0.0362754078 0.0343284346 0.0321823909 0.0299015400 0.0275531803
#>  [33,] 0.0456745441 0.0432411916 0.0405506932 0.0376824912 0.0347196883
#>  [34,] 0.0571110143 0.0540923598 0.0507452927 0.0471675395 0.0434612633
#>  [35,] 0.0709132930 0.0671959501 0.0630636038 0.0586358242 0.0540375705
#>  [36,] 0.0874340274 0.0828894309 0.0778256629 0.0723881706 0.0667289451
#>  [37,] 0.1070447105 0.1015287252 0.0953695035 0.0887428844 0.0818326321
#>  [38,] 0.1301284413 0.1234813890 0.1160448226 0.1080299591 0.0996575730
#>  [39,] 0.1570707208 0.1491179219 0.1402048912 0.1305836531 0.1205176919
#>  [40,] 0.1882483443 0.1788012667 0.1681967616 0.1567334810 0.1447237242
#>  [41,] 0.2240165798 0.2128746779 0.2003499389 0.1867937744 0.1725737235
#>  [42,] 0.2646949665 0.2516482773 0.2369638152 0.2210520848 0.2043424924
#>  [43,] 0.3105522203 0.2953847582 0.2782942948 0.2597568237 0.2402702953
#>  [44,] 0.3617908749 0.3442848335 0.3245401707 0.3031046512 0.2805513132
#>  [45,] 0.4185324165 0.3984731461 0.3758299157 0.3512282248 0.3253223915
#>  [46,] 0.4808037601 0.4579854401 0.4322096352 0.4041849887 0.3746526921
#>  [47,] 0.5485259640 0.5227578367 0.4936329592 0.4619477108 0.4285348830
#>  [48,] 0.6215060614 0.5926190374 0.5599536320 0.5243974575 0.4868784786
#>  [49,] 0.6994328073 0.6672861964 0.6309214778 0.5913196104 0.5495058647
#>  [50,] 0.7818769810 0.7463650485 0.7061822699 0.6624033965 0.6161514156
#>  [51,] 0.8682966574 0.8293546631 0.7852818272 0.7372452035 0.6864639329
#>  [52,] 0.9580475704 0.9156569134 0.8676743955 0.8153557150 0.7600124150
#>  [53,] 1.0503983570 1.0045904361 0.9527350814 0.8961706260 0.8362949259
#>  [54,] 1.1445501161 1.0954085204 1.0397757917 0.9790644244 0.9147500860
#>  [55,] 1.2396593670 1.1873200424 1.1280638431 1.0633664600 0.9947704837
#>  [56,] 1.3348631914 1.2795122858 1.2168421568 1.1483783140 1.0757171274
#>  [57,] 1.4293051085 1.3711742827 1.3053497823 1.2333913376 1.1569339555
#>  [58,] 1.5221601142 1.4615192152 1.3928414247 1.3177031940 1.2377614071
#>  [59,] 1.6126573188 1.5498044461 1.4786047025 1.4006323068 1.3175481502
#>  [60,] 1.7000987703 1.6353479131 1.5619740429 1.4815293124 1.3956602644
#>  [61,] 1.7838733393 1.7175399236 1.6423404311 1.5597849234 1.4714874757
#>  [62,] 1.8634649666 1.7958498065 1.7191566400 1.6348340027 1.5444464154
#>  [63,] 1.9384550862 1.8698273817 1.7919380510 1.7061561059 1.6139812918
#>  [64,] 2.0085196042 1.9390997513 1.8602596855 1.7732732120 1.6795627705
#>  [65,] 2.0734213721 2.0033644371 1.9237505441 1.8357457809 1.7406862159
#>  [66,] 2.1329995819 2.0623803365 1.9820867326 1.8931685942 1.7968706791
#>  [67,] 2.1871578593 2.1159582610 2.0349850896 1.9451679915 1.8476601040
#>  [68,] 2.2358529991 2.1639529304 2.0821990627 1.9914020771 1.8926280988
#>  [69,] 2.2790862107 2.2062581608 2.1235183842 2.0315652022 1.9313872911
#>  [70,] 2.3168984210 2.2428066048 2.1587736564 2.0653975360 1.9636037363
#>  [71,] 2.3493706128 2.2735747873 2.1878462977 2.0926998366 1.9890161305
#>  [72,] 2.3766293965 2.2985933661 2.2106834627 2.1133526931 2.0074587363
#>  [73,] 2.3988570946 2.3179616141 2.2273166189 2.1273385893 2.0188860589
#>  [74,] 2.4163046482 2.3318641606 2.2378815319 2.1347642706 2.0233965063
#>  [75,] 2.4293047533 2.3405871607 2.2426366033 2.1358801647 2.0212516544
#>  [76,] 2.4382819191 2.3445304091 2.2419759406 2.1310931581 2.0128874173
#>  [77,] 2.4437557409 2.3442115985 2.2364333295 2.1209689550 1.9989134982
#>  [78,] 2.4463336940 2.3402590396 2.2266735247 2.1062206288 1.9800980340
#>  [79,] 2.4466902662 2.3333897778 2.2134680188 2.0876808612 1.9573353668
#>  [80,] 2.4455302774 2.3243711884 2.1976537115 2.0662567381 1.9315963548
#>  [81,] 2.4435357762 2.3139657590 2.1800746197 2.0428677707 1.9038624908
#>  [82,] 2.4412978622 2.3028607937 2.1615088427 2.0183699028 1.8750471755
#>  [83,] 2.4392370200 2.2915870301 2.1425852407 1.9934704689 1.8459096183
#>  [84,] 2.4375178666 2.2804324353 2.1236964921 1.9686411553 1.8169687550
#>  [85,] 2.4359663576 2.2693594935 2.1049170875 1.9440377167           NA
#>  [86,] 2.4339991876 2.2579358203 2.0859361332           NA           NA
#>  [87,] 2.4305760747 2.2452886693           NA           NA           NA
#>  [88,] 2.4241855639           NA           NA           NA           NA
#>  [89,]           NA           NA           NA           NA           NA
#>  [90,]           NA           NA           NA           NA           NA
#>  [91,]           NA           NA           NA           NA           NA
#>  [92,]           NA           NA           NA           NA           NA
#>  [93,]           NA           NA           NA           NA           NA
#>  [94,]           NA           NA           NA           NA           NA
#>  [95,]           NA           NA           NA           NA           NA
#>  [96,]           NA           NA           NA           NA           NA
#>  [97,]           NA           NA           NA           NA           NA
#>  [98,]           NA           NA           NA           NA           NA
#>  [99,]           NA           NA           NA           NA           NA
#> [100,]           NA           NA           NA           NA           NA
#>               [,87]       [,88]       [,89]       [,90]       [,91]       [,92]
#>   [1,]           NA          NA          NA          NA          NA          NA
#>   [2,]           NA          NA          NA          NA          NA          NA
#>   [3,]           NA          NA          NA          NA          NA          NA
#>   [4,]           NA          NA          NA          NA          NA          NA
#>   [5,]           NA          NA          NA          NA          NA          NA
#>   [6,]           NA          NA          NA          NA          NA          NA
#>   [7,]           NA          NA          NA          NA          NA          NA
#>   [8,]           NA          NA          NA          NA          NA          NA
#>   [9,]           NA          NA          NA          NA          NA          NA
#>  [10,]           NA          NA          NA          NA          NA          NA
#>  [11,]           NA          NA          NA          NA          NA          NA
#>  [12,]           NA          NA          NA          NA          NA          NA
#>  [13,]           NA          NA          NA          NA          NA          NA
#>  [14,]           NA          NA          NA          NA          NA          NA
#>  [15,]           NA          NA          NA          NA          NA          NA
#>  [16,]           NA          NA          NA          NA          NA          NA
#>  [17,]           NA          NA          NA          NA          NA          NA
#>  [18,] 0.0007888680          NA          NA          NA          NA          NA
#>  [19,] 0.0009678889 0.001014096          NA          NA          NA          NA
#>  [20,] 0.0012112715 0.001234939 0.001299883          NA          NA          NA
#>  [21,] 0.0015392643 0.001532248 0.001569054 0.001662450          NA          NA
#>  [22,] 0.0019777836 0.001929356 0.001927800 0.001987106          NA          NA
#>  [23,] 0.0025596800 0.002455863 0.002402564 0.002415275 0.002511565          NA
#>  [24,] 0.0033261860 0.003148955 0.003026589 0.002976441 0.003017872 0.003172663
#>  [25,] 0.0043285384 0.004054880 0.003841254 0.003707330 0.003674642 0.003767062
#>  [26,] 0.0056297528 0.005230570 0.004897547 0.004653231 0.004521816 0.004529649
#>  [27,] 0.0073065160 0.006745380 0.006257636 0.005869421 0.005608181 0.005503223
#>  [28,] 0.0094511392 0.008682876 0.007996512 0.007422644 0.006992705 0.006739557
#>  [29,] 0.0121734944 0.011142636 0.010203633 0.009392614 0.008745899 0.008300625
#>  [30,] 0.0156028328 0.014241936 0.012984493 0.011873458 0.010951131 0.010259796
#>  [31,] 0.0198893615 0.018117244 0.016462015 0.014975015 0.013705833 0.012702950
#>  [32,] 0.0252054297 0.022925362 0.020777660 0.018823897 0.017122513 0.015729432
#>  [33,] 0.0317461622 0.028844092 0.026092102 0.023564186 0.021329461 0.019452760
#>  [34,] 0.0397293615 0.036072245 0.032585361 0.029357650 0.026471046 0.024000992
#>  [35,] 0.0493945030 0.044828857 0.040456204 0.036383350 0.032707494 0.029516652
#>  [36,] 0.0610006540 0.055351431 0.049920726 0.044836513 0.040214043 0.036156135
#>  [37,] 0.0748231747 0.067893107 0.061209954 0.054926566 0.049179366 0.044088476
#>  [38,] 0.0911491002 0.082718634 0.074566413 0.066874251 0.059803197 0.053493446
#>  [39,] 0.1102711612 0.100099131 0.090239594 0.080907781 0.072293122 0.064558910
#>  [40,] 0.1324804741 0.120305638 0.108480357 0.097258037 0.086860518 0.077477446
#>  [41,] 0.1580580229 0.143601574 0.129534328 0.116152871 0.103715697 0.092442245
#>  [42,] 0.1872651459 0.170234276 0.153634471 0.137810653 0.123062348 0.109642377
#>  [43,] 0.2203333464 0.200425903 0.180993047 0.162433224 0.145091428 0.129257523
#>  [44,] 0.2574538330 0.234364051 0.211793268 0.190198536 0.169974700 0.151452330
#>  [45,] 0.2987672780 0.272192506 0.246180999 0.221253249 0.197858157 0.176370589
#>  [46,] 0.3443543319 0.314002595 0.284256914 0.255705629 0.228855600 0.204129435
#>  [47,] 0.3942274524 0.359825628 0.326069502 0.293619074 0.263042649 0.234813779
#>  [48,] 0.4483245809 0.409626873 0.371609313 0.335006602 0.300451430 0.268471206
#>  [49,] 0.5065051319 0.463301476 0.420804772 0.379826547 0.341066171 0.305107479
#>  [50,] 0.5685486416 0.520672601 0.473519807 0.427979689 0.384819875 0.344682825
#>  [51,] 0.6341562629 0.581491955 0.529553410 0.479307901 0.431592135 0.387109044
#>  [52,] 0.7029551012 0.645442674 0.588641114 0.533594306 0.481208118 0.432247484
#>  [53,] 0.7745051737 0.712144379 0.650458218 0.590564818 0.533438605 0.479907830
#>  [54,] 0.8483085630 0.781160029 0.714624470 0.649890833 0.588000949 0.529847612
#>  [55,] 0.9238201511 0.852004062 0.780709766 0.711192751 0.644560726 0.581772339
#>  [56,] 1.0004591771 0.924151181 0.848240406 0.774043990 0.702733861 0.635336118
#>  [57,] 1.0776207915 0.997045140 0.916705378 0.837975123 0.762089020 0.690142723
#>  [58,] 1.1546867910 1.070106883 0.985562236 0.902477881 0.822150156 0.745747101
#>  [59,] 1.2310348308 1.142741540 1.054242243 0.967008861 0.882399197 0.801657442
#>  [60,] 1.3060456083 1.214343959 1.122154653 1.030992959 0.942279032 0.857338055
#>  [61,] 1.3791078052 1.284302741 1.188690232 1.093826765 1.001197107 0.912213432
#>  [62,] 1.4496209155 1.352003030 1.253224391 1.154882361 1.058530128 0.965673987
#>  [63,] 1.5169964577 1.416828652 1.315120568 1.213512168 1.113630490 1.017084042
#>  [64,] 1.5806584165 1.478164448 1.373734680 1.269055614 1.165835099 1.065792606
#>  [65,] 1.6400440368 1.535399871 1.428421611 1.320848442 1.214477256 1.111147418
#>  [66,] 1.6946062520 1.587934965 1.478544682 1.368235394 1.258902098 1.152512527
#>  [67,] 1.7438190239 1.635189799 1.523488892 1.410586782 1.298485827 1.189289344
#>  [68,] 1.7871866791 1.676618113 1.562678398 1.447319092 1.332658546 1.220940710
#>  [69,] 1.8242579315 1.711725543 1.595598226 1.477919257 1.360930038 1.247017016
#>  [70,] 1.8546446978 1.740092142 1.621819565 1.501971642 1.382917219 1.267182914
#>  [71,] 1.8780450805 1.761398219 1.641027352 1.519186118 1.398371449 1.281242616
#>  [72,] 1.8942690801 1.775451721 1.653048084 1.529425020 1.407203344 1.289161440
#>  [73,] 1.9032647852 1.782214700 1.657875244 1.532726234 1.409502385 1.291080962
#>  [74,] 1.9051420877 1.781825770 1.655689211 1.529319402 1.405548436 1.287325182
#>  [75,] 1.9001904827 1.774615153 1.646868391 1.519632168 1.395812444 1.278395363
#>  [76,] 1.8888873453 1.761108901 1.631988431 1.504283742 1.380944056 1.264951801
#>  [77,] 1.8718933121 1.742019272 1.611806954 1.484063724 1.361744687 1.247781710
#>  [78,] 1.8500320847 1.718219068 1.587232204 1.459895238 1.339125748          NA
#>  [79,] 1.8242531227 1.690699037 1.559275348 1.432782787          NA          NA
#>  [80,] 1.7955772561 1.660509001 1.528987809 1.403746888          NA          NA
#>  [81,] 1.7650271284 1.628685311 1.497386833          NA          NA          NA
#>  [82,] 1.7335464137 1.596169112          NA          NA          NA          NA
#>  [83,] 1.7019137440          NA          NA          NA          NA          NA
#>  [84,]           NA          NA          NA          NA          NA          NA
#>  [85,]           NA          NA          NA          NA          NA          NA
#>  [86,]           NA          NA          NA          NA          NA          NA
#>  [87,]           NA          NA          NA          NA          NA          NA
#>  [88,]           NA          NA          NA          NA          NA          NA
#>  [89,]           NA          NA          NA          NA          NA          NA
#>  [90,]           NA          NA          NA          NA          NA          NA
#>  [91,]           NA          NA          NA          NA          NA          NA
#>  [92,]           NA          NA          NA          NA          NA          NA
#>  [93,]           NA          NA          NA          NA          NA          NA
#>  [94,]           NA          NA          NA          NA          NA          NA
#>  [95,]           NA          NA          NA          NA          NA          NA
#>  [96,]           NA          NA          NA          NA          NA          NA
#>  [97,]           NA          NA          NA          NA          NA          NA
#>  [98,]           NA          NA          NA          NA          NA          NA
#>  [99,]           NA          NA          NA          NA          NA          NA
#> [100,]           NA          NA          NA          NA          NA          NA
#>              [,93]       [,94]       [,95]      [,96]      [,97]      [,98]
#>   [1,]          NA          NA          NA         NA         NA         NA
#>   [2,]          NA          NA          NA         NA         NA         NA
#>   [3,]          NA          NA          NA         NA         NA         NA
#>   [4,]          NA          NA          NA         NA         NA         NA
#>   [5,]          NA          NA          NA         NA         NA         NA
#>   [6,]          NA          NA          NA         NA         NA         NA
#>   [7,]          NA          NA          NA         NA         NA         NA
#>   [8,]          NA          NA          NA         NA         NA         NA
#>   [9,]          NA          NA          NA         NA         NA         NA
#>  [10,]          NA          NA          NA         NA         NA         NA
#>  [11,]          NA          NA          NA         NA         NA         NA
#>  [12,]          NA          NA          NA         NA         NA         NA
#>  [13,]          NA          NA          NA         NA         NA         NA
#>  [14,]          NA          NA          NA         NA         NA         NA
#>  [15,]          NA          NA          NA         NA         NA         NA
#>  [16,]          NA          NA          NA         NA         NA         NA
#>  [17,]          NA          NA          NA         NA         NA         NA
#>  [18,]          NA          NA          NA         NA         NA         NA
#>  [19,]          NA          NA          NA         NA         NA         NA
#>  [20,]          NA          NA          NA         NA         NA         NA
#>  [21,]          NA          NA          NA         NA         NA         NA
#>  [22,]          NA          NA          NA         NA         NA         NA
#>  [23,]          NA          NA          NA         NA         NA         NA
#>  [24,]          NA          NA          NA         NA         NA         NA
#>  [25,]          NA          NA          NA         NA         NA         NA
#>  [26,] 0.004705768          NA          NA         NA         NA         NA
#>  [27,] 0.005586344 0.005892373          NA         NA         NA         NA
#>  [28,] 0.006698208 0.006906504          NA         NA         NA         NA
#>  [29,] 0.008095562 0.008171966 0.008574201         NA         NA         NA
#>  [30,] 0.009842649 0.009744824 0.010014251         NA         NA         NA
#>  [31,] 0.012014777 0.011690883 0.011783118         NA         NA         NA
#>  [32,] 0.014699217 0.014086527 0.013947544 0.01434091         NA         NA
#>  [33,] 0.017995901 0.017019399 0.016584247 0.01675325         NA         NA
#>  [34,] 0.022017841 0.020588860 0.019780400 0.01965970 0.02029562         NA
#>  [35,] 0.026891190 0.024906143 0.023633865 0.02314635 0.02351650         NA
#>  [36,] 0.032754842 0.030094146 0.028253128 0.02730892 0.02733852         NA
#>  [37,] 0.039759529 0.036286773 0.033756855 0.03225246 0.03185487 0.03264423
#>  [38,] 0.048066309 0.043627787 0.040273039 0.03809083 0.03716685 0.03758468
#>  [39,] 0.057844442 0.052269114 0.047937672 0.04494557 0.04338316 0.04333742
#>  [40,] 0.069268600 0.062368579 0.056892929 0.05294452 0.05061872 0.05000593
#>  [41,] 0.082515448 0.074087075 0.067284837 0.06221989 0.05899312 0.05769851
#>  [42,] 0.097759640 0.087585198 0.079260459 0.07290593 0.06862867 0.06652662
#>  [43,] 0.115169299 0.103019382 0.092964605 0.08513609 0.07964801 0.07660283
#>  [44,] 0.134901109 0.120537647 0.108536137 0.09903987 0.09217134 0.08803843
#>  [45,] 0.157095162 0.140275032 0.126103937 0.11473922 0.10631326 0.10094067
#>  [46,] 0.181869714 0.162348861 0.145782628 0.13234466 0.12217931 0.11540962
#>  [47,] 0.209316021 0.186853948 0.167668129 0.15195125 0.13986218 0.13153473
#>  [48,] 0.239493427 0.213857889 0.191833175 0.17363427 0.15943779 0.14939122
#>  [49,] 0.272424828 0.243396538 0.218322868 0.19744499 0.18096117 0.16903620
#>  [50,] 0.308092652 0.275469794 0.247150371 0.22340634 0.20446230 0.19050473
#>  [51,] 0.346435412 0.310037744 0.278292830 0.25150879 0.22994206 0.21380595
#>  [52,] 0.387344878 0.347017260 0.311687592 0.28170636 0.25736824 0.23891927
#>  [53,] 0.430663868 0.386279060 0.347228812 0.31391306 0.28667195 0.26579085
#>  [54,] 0.476184636 0.427645294 0.384764533 0.34799971 0.31774444 0.29433061
#>  [55,] 0.523647831 0.470887693 0.424094354 0.38379138 0.35043455 0.32440982
#>  [56,] 0.572742028 0.515726368 0.464967827 0.42106569 0.38454706 0.35585959
#>  [57,] 0.623103861 0.561829392 0.507083794 0.45955211 0.41984212 0.38847055
#>  [58,] 0.674318886 0.608813350 0.550090886 0.49893261 0.45603608 0.42199380
#>  [59,] 0.725923383 0.656245140 0.593589513 0.53884387 0.49280402 0.45614364
#>  [60,] 0.777407390 0.703645357 0.637135660 0.57888151 0.52978416 0.49060201
#>  [61,] 0.828219398 0.750493658 0.680246866 0.61860648 0.56658453 0.52502504
#>  [62,] 0.877773142 0.796236502 0.722410697 0.65755399 0.60279181 0.55905150
#>  [63,] 0.925456986 0.840297658 0.763095978 0.69524493 0.63798261 0.59231334
#>  [64,] 0.970646309 0.882091717 0.801766872 0.73119997 0.67173681 0.62444769
#>  [65,] 1.012719162 0.921040705 0.837899712 0.76495581 0.70365266         NA
#>  [66,] 1.051075226 0.956593583 0.871002193 0.79608329 0.73336289         NA
#>  [67,] 1.085157763 0.988248121 0.900634212 0.82420627 0.76055115         NA
#>  [68,] 1.114477835 1.015574209 0.926429285 0.84902037         NA         NA
#>  [69,] 1.138639620 1.038237280 0.948115140 0.87030999         NA         NA
#>  [70,] 1.157365195 1.056020138 0.965531779         NA         NA         NA
#>  [71,] 1.170516745 1.068841188 0.978645117         NA         NA         NA
#>  [72,] 1.178113894 1.076766903 0.987554281         NA         NA         NA
#>  [73,] 1.180343738 1.080016412          NA         NA         NA         NA
#>  [74,] 1.177561325 1.078956334          NA         NA         NA         NA
#>  [75,] 1.170278697          NA          NA         NA         NA         NA
#>  [76,]          NA          NA          NA         NA         NA         NA
#>  [77,]          NA          NA          NA         NA         NA         NA
#>  [78,]          NA          NA          NA         NA         NA         NA
#>  [79,]          NA          NA          NA         NA         NA         NA
#>  [80,]          NA          NA          NA         NA         NA         NA
#>  [81,]          NA          NA          NA         NA         NA         NA
#>  [82,]          NA          NA          NA         NA         NA         NA
#>  [83,]          NA          NA          NA         NA         NA         NA
#>  [84,]          NA          NA          NA         NA         NA         NA
#>  [85,]          NA          NA          NA         NA         NA         NA
#>  [86,]          NA          NA          NA         NA         NA         NA
#>  [87,]          NA          NA          NA         NA         NA         NA
#>  [88,]          NA          NA          NA         NA         NA         NA
#>  [89,]          NA          NA          NA         NA         NA         NA
#>  [90,]          NA          NA          NA         NA         NA         NA
#>  [91,]          NA          NA          NA         NA         NA         NA
#>  [92,]          NA          NA          NA         NA         NA         NA
#>  [93,]          NA          NA          NA         NA         NA         NA
#>  [94,]          NA          NA          NA         NA         NA         NA
#>  [95,]          NA          NA          NA         NA         NA         NA
#>  [96,]          NA          NA          NA         NA         NA         NA
#>  [97,]          NA          NA          NA         NA         NA         NA
#>  [98,]          NA          NA          NA         NA         NA         NA
#>  [99,]          NA          NA          NA         NA         NA         NA
#> [100,]          NA          NA          NA         NA         NA         NA
#>             [,99] [,100]
#>   [1,]         NA     NA
#>   [2,]         NA     NA
#>   [3,]         NA     NA
#>   [4,]         NA     NA
#>   [5,]         NA     NA
#>   [6,]         NA     NA
#>   [7,]         NA     NA
#>   [8,]         NA     NA
#>   [9,]         NA     NA
#>  [10,]         NA     NA
#>  [11,]         NA     NA
#>  [12,]         NA     NA
#>  [13,]         NA     NA
#>  [14,]         NA     NA
#>  [15,]         NA     NA
#>  [16,]         NA     NA
#>  [17,]         NA     NA
#>  [18,]         NA     NA
#>  [19,]         NA     NA
#>  [20,]         NA     NA
#>  [21,]         NA     NA
#>  [22,]         NA     NA
#>  [23,]         NA     NA
#>  [24,]         NA     NA
#>  [25,]         NA     NA
#>  [26,]         NA     NA
#>  [27,]         NA     NA
#>  [28,]         NA     NA
#>  [29,]         NA     NA
#>  [30,]         NA     NA
#>  [31,]         NA     NA
#>  [32,]         NA     NA
#>  [33,]         NA     NA
#>  [34,]         NA     NA
#>  [35,]         NA     NA
#>  [36,]         NA     NA
#>  [37,]         NA     NA
#>  [38,]         NA     NA
#>  [39,]         NA     NA
#>  [40,]         NA     NA
#>  [41,] 0.05842171     NA
#>  [42,] 0.06668760     NA
#>  [43,] 0.07609079     NA
#>  [44,] 0.08673435     NA
#>  [45,] 0.09871849     NA
#>  [46,] 0.11213776     NA
#>  [47,] 0.12707799     NA
#>  [48,] 0.14361292     NA
#>  [49,] 0.16180063     NA
#>  [50,] 0.18167995     NA
#>  [51,] 0.20326675     NA
#>  [52,] 0.22655041     NA
#>  [53,] 0.25149056     NA
#>  [54,] 0.27801427     NA
#>  [55,] 0.30601390     NA
#>  [56,] 0.33534575     NA
#>  [57,] 0.36582993     NA
#>  [58,] 0.39725142     NA
#>  [59,] 0.42936273     NA
#>  [60,] 0.46188822     NA
#>  [61,]         NA     NA
#>  [62,]         NA     NA
#>  [63,]         NA     NA
#>  [64,]         NA     NA
#>  [65,]         NA     NA
#>  [66,]         NA     NA
#>  [67,]         NA     NA
#>  [68,]         NA     NA
#>  [69,]         NA     NA
#>  [70,]         NA     NA
#>  [71,]         NA     NA
#>  [72,]         NA     NA
#>  [73,]         NA     NA
#>  [74,]         NA     NA
#>  [75,]         NA     NA
#>  [76,]         NA     NA
#>  [77,]         NA     NA
#>  [78,]         NA     NA
#>  [79,]         NA     NA
#>  [80,]         NA     NA
#>  [81,]         NA     NA
#>  [82,]         NA     NA
#>  [83,]         NA     NA
#>  [84,]         NA     NA
#>  [85,]         NA     NA
#>  [86,]         NA     NA
#>  [87,]         NA     NA
#>  [88,]         NA     NA
#>  [89,]         NA     NA
#>  [90,]         NA     NA
#>  [91,]         NA     NA
#>  [92,]         NA     NA
#>  [93,]         NA     NA
#>  [94,]         NA     NA
#>  [95,]         NA     NA
#>  [96,]         NA     NA
#>  [97,]         NA     NA
#>  [98,]         NA     NA
#>  [99,]         NA     NA
#> [100,]         NA     NA
#> 
#> $kernel
#> [1] "kamb"
#> 
#> $FUN
#> [1] "exponential_kamb"
#> 
#> $sigma
#> [1] 3
#> 
#> attr(,"class")
#> [1] "list"        "sph_density"
```
