# Faults and Paleostress

This tutorial demonstrates the `"Fault"` object. It also shows how you
can extract paleo-stress directions from fault slip data.

## Fault objects

``` r

# load the structr package
library("structr")

# set up some plotting defaults
options(
  structr.upper.hem = FALSE, structr.earea = TRUE,
  structr.guides = FALSE
)
```

A fault is given by the orientation of its plane (dip direction and dip
angle), the orientation of the slip (e.g. measured from striae, given in
azimuth and plunge angles), and the sense of displacement:

``` r

my_fault <- Fault(120, 50, 60, 110, sense = -1)
```

> **Note**
>
> Sense of fault displacement is 1 or -1 for normal or thrust offset,
> respectively.

Rake of the fault, i.e. the angle between fault slip vector and fault
strike, measured clockwise in the fault plane:

``` r

Fault_rake(my_fault)
```

    [1] -72.7706

Define a fault by just knowing the orientation of the fault plane, the
sense, and the rake:

``` r

# 1. Define a plane through dip direction, dip angle
fault_plane <- Plane(c(120, 120, 100), c(60, 60, 50))

# 2. Define a fault through the plane and rake angle:
Fault_from_rake(fault_plane, rake = c(84.7202, -10, 30))
```

    Fault object (n = 3):
         dip_direction dip   azimuth    plunge sense
    [1,]           120  60 109.52858 59.581591     1
    [2,]           120  60 204.96163  8.649165    -1
    [3,]           100  50  30.36057 22.521012     1

Often, measured orientation angles can be (slightly) imprecise and
subject to some random noise. Thus, judging by the measurements, the
slip vector will not lie (perfectly) on the fault plane. The misfit can
be quantified and the measurements corrected so that the line lies
exactly in the plane:

``` r

p <- structr::Pair(120, 60, 110, 58)
```

``` r

misfit_pair(p)
```

    $fvec
    Vector (Vec3) object (n = 1):
             x          y          z
     0.4306074 -0.7432627  0.5119940

    $lvec
    Vector (Vec3) object (n = 1):
             x          y          z
    -0.1752467  0.4876291  0.8552815

    $misfit
    [1] 0.02793105

``` r

correct_pair(p)
```

    Pair object (n = 1):
    dip_direction           dip       azimuth        plunge
        120.08575      59.20326     109.76769      58.79085 

> **Note**
>
> A `"Pair"` object is a container of associated plane and line
> measurements. Basically like a fault without the sense of
> displacement.

## Plotting faults

Fault objects consist of planes (fault plane), lines (e.g. striae), and
the sense of movement. There are two ways how these combined features
can be visualized, namely the Angelier and the Hoeppener plot.

- The **Angelier plot** shows all planes as *great circles* and
  lineations as points (after Angelier, 1984). Fault striae are plotted
  as vectors on top of the lineation pointing in the movement direction
  of the hanging wall. Easy to read in case of homogeneous or small
  datasets.
- The **Hoeppener plot** shows all planes as *poles* while lineations
  are not shown (after Hoeppener, 1955). Instead, fault striae are
  plotted as vectors on top of poles pointing in the movement direction
  of the hanging wall. Useful in case of large or heterogeneous
  datasets.

First we load some example data (here the data from Angelier, 1990)[^1]

``` r

# angelier1990 is an example fault dataset:
data("angelier1990")
fault_data <- angelier1990$TYM

# define some colors for each fault in the dataset (here the fault sense)
fault_cols <- assign_col(fault_data[, 5], pal = viridis::magma, begin = .2, end = .8)

par(mfrow = c(1, 2))
stereoplot(title = "Angelier plot")
angelier(fault_data, col = fault_cols)

stereoplot(title = "Hoeppener plot")
hoeppener(fault_data, col = fault_cols, points = FALSE)
```

![Diagram showing some fault data in equal-area projection using the
Angelier and Hoeppener representation of
fault-slip](paleostress_files/figure-html/faults_plotting-1.png)

## Fault stress analysis

The *Wallace-Bott hypothesis* states that fault slip occurs parallel to
the resolved shear stress (shear traction) on the fault plane. This
allows to reconstruct stress axes using fault-slip data. {structr}
offers several techniques to calculate the orientation of principal
stress axes, the simple P-T method, and fault-slip inversion techniques.

### P-T method

This simple technique calculates the P- and T-axes, the kinematic
(movement) plane (M), and the dihedra separation plane (d).

First we take some example data (here three randomly sampled faults from
the TYM dataset of Angelier, 1990)[^2]

``` r

fault_data_subset <- sample_spherical(fault_data, 3)

print(fault_data_subset)
```

    Fault object (n = 3):
         dip_direction dip  azimuth   plunge sense
    [1,]           141  53 108.4685 48.20984     1
    [2,]           128  59 146.8990 57.58045     1
    [3,]           346  78 280.0306 62.43703     1

``` r

fault_data_subset_PT <- Fault_PT(fault_data_subset)
print(fault_data_subset_PT)
```

    $p
    Line object (n = 3):
           azimuth   plunge
    [1,]  17.54514 72.31849
    [2,] 281.60925 73.96385
    [3,] 194.15357 50.70250

    $t
    Line object (n = 3):
          azimuth    plunge
    [1,] 126.2428  5.835034
    [2,] 135.2532 13.456894
    [3,] 326.0860 28.674715

    $m
    Plane object (n = 3):
         dip_direction      dip
    [1,]      37.99201 73.36909
    [2,]     223.18909 81.43997
    [3,]     250.46243 65.58247

    $d
    Plane object (n = 3):
         dip_direction      dip
    [1,]      288.4685 41.79016
    [2,]      326.8990 32.41955
    [3,]      100.0306 27.56297

Plot the results:

``` r

stereoplot(title = "PT results")
fault_plot(fault_data_subset)
points(fault_data_subset_PT$p, col = "#B63679FF", pch = 16)
points(fault_data_subset_PT$t, col = "#FEC287FF", pch = 18)
lines(fault_data_subset_PT$m, lty = 2, col = "grey40")
lines(fault_data_subset_PT$d, lty = 3, col = "grey80")

legend("right",
  legend = c("P-axis", "T-axis", "M-plane", "Dihedra plane"),
  col = c("#B63679FF", "#FEC287FF", "grey40", "grey80"),
  pch = c(16, 18, NA, NA), lty = c(NA, NA, 2, 3)
)
```

![Diagram showing some fault-slip data and the PT axes in a
stereoplot](paleostress_files/figure-html/faults_pt_plot-1.png)

### Fault slip inversion

Our goal is to find the single uniform stress tensor that most likely
caused the faulting events. With only slip data to constrain the stress
tensor, the isotropic component and the absolute magnitude of the
stresses cannot be determined, unless assumptions about the fracture
criterion are made. Hence, the inversion is for the *reduced* stress
tensor only, i.e. the orientation of the principal stress axes and the
stress ratio. A single fault cannot completely constrain this tensor;
therefore it is necessary to simultaneously solve for a number of
faults, so that a single tensor that best satisfies all of the faults is
found.

> **Note**
>
> This is equivalent to assuming that the stress field is a constant
> tensor within the region being studied for the duration of the
> faulting event.

{structr} provides four numerical solutions to determine the orientation
of the principal stresses from fault slip data.

- *Michael (1984)*: Direct inversion method[^3] which uses bootstrapping
  for confidence intervals of the stress estimates.

- *Angelier (1990)*: Direct inversion method[^4] coupled with the
  iterative optimization after Mostafa (2005)[^5] to find the best fit
  reduced stress tensor.

- *Yamaji & Sato (2006)*: Direct inversion method using the
  5-dimensional parameter space[^6].

- *Hansen (2013)*: Direct inversion using a 9-dimensional parameter
  space, useful when vorticity affects the fault-slip data[^7].

``` r

stereoplot(title = "Test data")
fault_plot(fault_data, col = "grey30")
```

![Diagram showing some fault-slip data in a
stereoplot](paleostress_files/figure-html/slip_inversion1-1.png)

The stress inversion using the Michael method with 10 bootstraps:

``` r

inv_res <- slip_inversion(fault_data, method = "michael", n_iter = 10)

# Average alpha angle
inv_res$misfit$alpha_mean
```

    [1] 12.25499

``` r

# Average resolved shear stress
inv_res$tau_mean
```

    [1] 0.9181072

To check the accuracy of the solution, you can evaluate

- the average angle α between the tangential traction predicted by the
  best stress tensor and the slip vector on each plane (ideally close to
  0),
- the average resolved shear stress on each plane (should be close to
  1), and
- the average “Ratio Upsilon” (RUP) parameter after Angelier (1990),
  ranging from 0 (perfect fit) to 200% (misfit).

To visualize the orientation of the principal stresses and the
confidence region of the axes, you may use the
[`stereoplot()`](https://tobiste.github.io/structr/reference/stereoplot.md)
functions from {structr}:

``` r

cols <- c("#000004FF", "#B63679FF", "#FEC287FF")

stereoplot(title = "Stress inversion")
fault_plot(fault_data, col = "grey75")
stereo_confidence(inv_res$principal_axes_CI$sigma1, col = cols[1])
stereo_confidence(inv_res$principal_axes_CI$sigma2, col = cols[2])
stereo_confidence(inv_res$principal_axes_CI$sigma3, col = cols[3])
text(inv_res$principal_axes,
  label = rownames(inv_res$principal_axes),
  col = cols, adj = -.25
)
legend("topleft",
  col = cols,
  legend = rownames(inv_res$principal_axes), pch = 16
)
```

![Diagram showing principal stress vector results in a
stereoplot](paleostress_files/figure-html/slip_inversion_plot-1.png)

The stress shape ratio after Angelier (1979)[^8]:
$`\Phi = (\sigma_2 - \sigma_3)/(\sigma_1 - \sigma_3)`$

``` r

inv_res$stress_shape$phi
```

    [1] 0.101247

``` r

# 95% confidence interval
inv_res$phi_CI
```

    [1] 0.007497863 0.173223789
    attr(,"conf.level")
    [1] 0.95

The angle α is the angle between the tangential traction predicted by
the best stress tensor and the slip vector. This deviation can be
visualized in the stereoplot:

``` r

alpha <- inv_res$misfit$alpha

stereoplot(
  title = "Deviation",
  sub = bquote(bar(alpha) == .(round(inv_res$misfit$alpha_mean)) * degree)
)

fault_plot(fault_data, col = assign_col(alpha))
legend_col(
  seq(min(alpha), max(alpha), 10),
  title = bquote("Deviation angle" ~ alpha ~ "(" * degree * ")")
)
```

![Diagram showing the deviation between observed and predicted slip of
the best-fit stress tensor in a
stereoplot](paleostress_files/figure-html/slip_inversion_alpha-1.png)

``` r

stress_components <- sigma2shearnorm(inv_res$sigma, fault_data, friction = 0.6)

Mohr_plot(
  sigma1 = inv_res$principal_vals[1],
  sigma2 = inv_res$principal_vals[2],
  sigma3 = inv_res$principal_vals[3],
  unit = NULL, include.zero = FALSE
)
points(stress_components[, "normal"], abs(stress_components[, "shear"]),
  col = assign_col(alpha), pch = 16
)
```

![Diagram showing the Mohr circle, and the normal and shear stresses for
the slip inversion
result](paleostress_files/figure-html/slip_inversion_mohr-1.png)

### Focal mechanism plot

The “beach ball” below shows the mechanism of the fault plane that is
optimally oriented for slip in the inverted stress field, assuming a
friction coefficient of 0.6:

``` r

stereoplot(title = "Focal Mechanism Solution")
stereo_fms(inv_res$sigma, friction = 0.6)
hoeppener(fault_data, col = "grey30")
stereo_confidence(inv_res$principal_axes_CI$sigma1, col = cols[1])
stereo_confidence(inv_res$principal_axes_CI$sigma2, col = cols[2])
stereo_confidence(inv_res$principal_axes_CI$sigma3, col = cols[3])
```

![Focal mechanism diagram derived from the inverted stress tensor, with
the fault data in Hoeppener representation and the principal stress
confidence regions](paleostress_files/figure-html/fms-1.png)

### Maximum horizontal stress

The orientation of the maximum horizontal stress
($`\sigma_\text{Hmax}`$) can be calculated from the orientations of the
principal stress axes ($`\sigma_1`$, $`\sigma_2`$, $`\sigma_3`$) and
their relative magnitudes
$`R = (\sigma_1 - \sigma_2)/(\sigma_1 - \sigma_3)`$[^9]. Note that
$`R = 1 - \Phi`$.

First, we define the orientation of the principal stress axes:

``` r

S1 <- Line(250.89, 70.07)
S3 <- Line(103.01, 17.07)
```

To get $`\sigma_2`$, which is perpendicular to $`\sigma_1`$ and
$`\sigma_3`$, we calculate the cross-product of the two vectors:

``` r

S2 <- crossprod(S3, S1)
```

The azimuth of $`\sigma_\text{Hmax}`$ for a given stress ratio `R = 1`:

``` r

SH(S1, S2, S3, R = 1) # in degrees
```

    [1] 70.89

For several stress ratios:

``` r

R <- seq(0, 1, .1)
cbind(R, SH = SH(S1, S2, S3, R = R))
```

            R       SH
     [1,] 0.0 13.01021
     [2,] 0.1 13.37695
     [3,] 0.2 13.84162
     [4,] 0.3 14.44908
     [5,] 0.4 15.27621
     [6,] 0.5 16.46586
     [7,] 0.6 18.31445
     [8,] 0.7 21.53704
     [9,] 0.8 28.23884
    [10,] 0.9 45.01043
    [11,] 1.0 70.89000

The $`\sigma_\text{Hmax}`$ direction for our slip inversion result from
above:

``` r

inv_shmax <- SH(
  S1 = inv_res$principal_axes[1, ],
  S2 = inv_res$principal_axes[2, ],
  S3 = inv_res$principal_axes[3, ],
  R = inv_res$stress_shape$R
)
print(inv_shmax)
```

    [1] 60.80844

This (or any) direction can be added as compression arrows to a
stereoplot using
[`stereo_shmax()`](https://tobiste.github.io/structr/reference/stereo_shmax.md):

``` r

stereoplot(title = "Stress inversion")
fault_plot(fault_data, col = "grey75")
stereo_confidence(inv_res$principal_axes_CI$sigma1, col = cols[1])
stereo_confidence(inv_res$principal_axes_CI$sigma2, col = cols[2])
stereo_confidence(inv_res$principal_axes_CI$sigma3, col = cols[3])
text(inv_res$principal_axes,
  label = rownames(inv_res$principal_axes),
  col = cols, adj = -.25
)

stereo_shmax(inv_shmax)
```

![Stereoplot showing the principal stress confidence regions and the
maximum horizontal stress direction as compression
arrows](paleostress_files/figure-html/stereo_shmax-1.png)

[^1]: Angelier, J. (1990). Inversion of field data in fault tectonics to
    obtain the regional stress—III. A new rapid direct inversion method
    by analytical means. Geophysical Journal International, 103,
    363–376. <https://doi.org/10.1111/j.1365-246X.1990.tb01777.x>

[^2]: Angelier, J. (1990). Inversion of field data in fault tectonics to
    obtain the regional stress—III. A new rapid direct inversion method
    by analytical means. Geophysical Journal International, 103,
    363–376. <https://doi.org/10.1111/j.1365-246X.1990.tb01777.x>

[^3]: Michael, A. J. (1984). Determination of stress from slip data:
    Faults and folds. Journal of Geophysical Research: Solid Earth,
    89(B13), 11517–11526. <https://doi.org/10.1029/JB089iB13p11517>

[^4]: Angelier, J. (1990). Inversion of field data in fault tectonics to
    obtain the regional stress—III. A new rapid direct inversion method
    by analytical means. Geophysical Journal International, 103,
    363–376. <https://doi.org/10.1111/j.1365-246X.1990.tb01777.x>

[^5]: Mostafa, M. E. (2005). Iterative direct inversion: An exact
    complementary solution for inverting fault-slip data to obtain
    palaeostresses. Computers & Geosciences, 31(8), 1059–1070.
    <https://doi.org/10.1016/j.cageo.2005.02.012>

[^6]: Yamaji, A., & Sato, K. (2006). Distances for the solutions of
    stress tensor inversion in relation to misfit angles that accompany
    the solutions. Geophysical Journal International, 167(2), 933–942.
    <https://doi.org/10.1111/j.1365-246X.2006.03188.x>

[^7]: Hansen, J. A. (2013). Direct inversion of stress, strain or strain
    rate including vorticity: A linear method of homogenous fault-slip
    data inversion independent of adopted hypothesis. Journal of
    Structural Geology, 51, 3–13.
    <https://doi.org/10.1016/j.jsg.2013.03.014>

[^8]: Angelier, J. (1979). Determination of the mean principal
    directions of stresses for a given fault population. Tectonophysics,
    56(3–4), T17–T26. <https://doi.org/10.1016/0040-1951(79)90081-7>

[^9]: Lund, B., & Townend, J. (2007). Calculating horizontal stress
    orientations with full or partial knowledge of the tectonic stress
    tensor. Geophysical Journal International, 170(3), 1328–1335.
    <https://doi.org/10.1111/j.1365-246X.2007.03468.x>
