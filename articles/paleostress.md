# Faults and Paleostress

This tutorial demonstrates the `"Fault"` object. It also shows how you
can extract paleostress directions from fault-slip data, and how the
results of the different inversion methods compare.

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

# dip direction, dip angle, azimuth and plunge of the slip, sense
my_fault <- Fault(120, 60, 110, 58, sense = -1)
```

> **Note**
>
> The sense of displacement is 1 if the hanging wall moved down (normal
> offset), or -1 if it moved up (reverse or thrust offset).

The rake of the fault is the angle between the strike (right-hand rule)
and the slip vector of the hanging wall, measured in the fault plane. It
is positive if the hanging wall moved down, and negative if it moved up:

``` r

Fault_rake(my_fault)
```

    [1] -95.2798

In this convention, 0° is pure sinistral, 90° pure normal, ±180° pure
dextral, and -90° pure reverse slip. Note that the sign is opposite to
the convention used for earthquake focal mechanisms, where the rake of
reverse faults is positive.

[`Fault_sense()`](https://tobiste.github.io/structr/reference/Fault_components.md)
translates the rake into the type of faulting:

``` r

Fault_sense(my_fault)
```

    [1] Reverse
    8 Levels: Sinistral Normal-sinistral Normal Normal-dextral ... Reverse-sinistral

A fault can also be defined by the orientation of the fault plane and
the rake. The sense of displacement then follows from the sign of the
rake:

``` r

# 1. Define the planes by dip direction and dip angle
fault_plane <- Plane(c(120, 120, 100), c(60, 60, 50))

# 2. Define the faults by plane and rake angle:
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

p <- Pair(120, 60, 110, 58)
```

``` r

p_misfit <- misfit_pair(p)

# angle between the measured line and the plane, in degrees
p_misfit$misfit * 180 / pi
```

    [1] 1.600331

[`misfit_pair()`](https://tobiste.github.io/structr/reference/pair_correct.md)
returns the misfit in radians, as well as the corrected pole (`fvec`)
and the corrected line (`lvec`) as vectors. To get the corrected
measurements directly, use
[`correct_pair()`](https://tobiste.github.io/structr/reference/pair_correct.md):

``` r

correct_pair(p)
```

    Pair object (n = 1):
    dip_direction           dip       azimuth        plunge
        120.08575      59.20326     109.76769      58.79085 

> **Note**
>
> A `"Pair"` object is a container of associated plane and line
> measurements, i.e. a fault without the sense of displacement.
> [`correct_pair()`](https://tobiste.github.io/structr/reference/pair_correct.md)
> also works on `"Fault"` objects and keeps their sense.

## Plotting faults

Fault objects consist of planes (fault plane), lines (e.g. striae), and
the sense of movement. There are two ways to visualize these combined
features, namely the Angelier and the Hoeppener plot.

- The **Angelier plot** shows all planes as *great circles* and
  lineations as points (after Angelier, 1984). The slip is plotted as an
  arrow on top of the lineation, pointing in the movement direction of
  the hanging wall. Easy to read in case of homogeneous or small
  datasets.
- The **Hoeppener plot** shows all planes as *poles* while lineations
  are not shown (after Hoeppener, 1955). Instead, the slip is plotted as
  an arrow on top of the pole, pointing in the movement direction of the
  hanging wall. Useful in case of large or heterogeneous datasets.

First we load some example data, here the faults from Tymbaki, Crete
(`TYM`) in Angelier (1990). All 38 faults are normal faults. Therefore,
we color them by the direction of their strike-slip component:

``` r

# angelier1990 is an example fault dataset:
data("angelier1990")
fault_data <- angelier1990$TYM

# define some colors for each fault in the dataset (here the type of faulting)
fault_type <- droplevels(Fault_sense(fault_data, steps = 4))
type_cols <- c("#3B0F70", "#E08214")
fault_cols <- type_cols[fault_type]

par(mfrow = c(1, 2), mar = c(4, 1, 3, 1))
stereoplot(title = "Angelier plot")
angelier(fault_data, col = fault_cols)

stereoplot(title = "Hoeppener plot")
hoeppener(fault_data, col = fault_cols, points = FALSE)
legend("bottom",
  legend = levels(fault_type), col = type_cols, lwd = 2,
  horiz = TRUE, inset = -.12, bty = "n", cex = 0.8
)
```

![Diagram showing some fault data in equal-area projection using the
Angelier and Hoeppener representation of
fault-slip](paleostress_files/figure-html/faults_plotting-1.png)

## Fault stress analysis

The *Wallace-Bott hypothesis* (Bott, 1959) states that fault slip occurs
parallel to the resolved shear stress (shear traction) on the fault
plane. This allows us to reconstruct stress axes from fault-slip data.
{structr} offers the simple P-T method, and several fault-slip inversion
techniques.

### P-T method

This simple technique calculates for each fault the axes of maximum
shortening (P) and extension (T), the kinematic (movement) plane (M),
and the dihedra separation plane (d). The P- and T-axes lie in the
M-plane, at 45° to the fault plane. They are *kinematic* axes of single
faults, and only approximate the directions of $`\sigma_1`$ and
$`\sigma_3`$.

As an example, we take three randomly sampled faults from the `TYM`
dataset:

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
points(fault_data_subset_PT$p, col = "#B63679", pch = 16)
points(fault_data_subset_PT$t, col = "#E08214", pch = 18, cex = 1.3)
lines(fault_data_subset_PT$m, lty = 2, col = "grey40")
lines(fault_data_subset_PT$d, lty = 3, col = "grey60")

legend("bottomright",
  legend = c("P-axis", "T-axis", "M-plane", "Dihedra plane"),
  col = c("#B63679", "#E08214", "grey40", "grey60"),
  pch = c(16, 18, NA, NA), lty = c(NA, NA, 2, 3), bty = "n"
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
stress shape ratio. A single fault cannot completely constrain this
tensor; therefore it is necessary to simultaneously solve for a number
of faults, so that a single tensor that best satisfies all of the faults
is found.

> **Note**
>
> This is equivalent to assuming that the stress field is a constant
> tensor within the region being studied for the duration of the
> faulting event.

{structr} provides five numerical solutions to determine the orientation
of the principal stresses from fault-slip data. They are selected with
the `method` argument of
[`slip_inversion()`](https://tobiste.github.io/structr/reference/slip_inversion.md):

- `"michael"`: Linear inversion after Michael (1984), which assumes that
  the shear stress has a similar magnitude on all faults. Bootstrapping
  gives confidence regions of the stress estimates.

- `"angelier"`: Direct inversion after Angelier (1990), coupled with the
  iterative optimization after Mostafa (2005) to find the best-fit
  reduced stress tensor.

- `"yamaji"`: Direct inversion using the 5-dimensional parameter space
  after Yamaji & Sato (2006).

- `"hansen"`: Direct inversion after Hansen (2013). The default,
  `type = "9d"`, uses a 9-dimensional parameter space that includes
  vorticity. If there is no vorticity, use the 6-dimensional parameter
  space with `type = "6d"`.

- `"wissi"`: Weighted Iterative Sigma-Space Inversion (WISSI; Stephan,
  in prep.). It minimizes the misfit of Angelier (1990) in the parameter
  space of Yamaji & Sato (2006), and iteratively reduces the weight of
  faults with large deviation angles. Like Michael’s method, it assumes
  a similar shear stress on all faults.

Here, we first go through the results of one method. All methods are
[compared below](#comparison-of-the-inversion-methods).

``` r

stereoplot(title = "Test data")
fault_plot(fault_data, col = "grey30")
```

![Diagram showing some fault-slip data in a
stereoplot](paleostress_files/figure-html/slip_inversion1-1.png)

The stress inversion using the Michael method with 1000 bootstrap
replicates:

``` r

inv_res <- slip_inversion(fault_data, method = "michael", n_iter = 1000)

# Average alpha angle
inv_res$misfit$alpha_mean
```

    [1] 12.25499

``` r

# Average resolved shear stress
inv_res$tau_mean
```

    [1] 0.9181072

``` r

# Average RUP, and number of faults in each quality class
inv_res$misfit$rup_mean
```

    [1] 36.99073

``` r

inv_res$misfit$quality_summary
```

          n_good n_acceptable       n_poor
              32            4            2 

To check the accuracy of the solution, you can evaluate

- the average angle α between the tangential traction predicted by the
  best stress tensor and the slip vector on each plane (ideally close to
  0°),
- the average resolved shear stress on the planes (should be close to 1,
  but only for Michael’s method, which assumes this value), and
- the average “Ratio Upsilon” (RUP) parameter after Angelier (1990),
  ranging from 0% (perfect fit) to 200% (slip opposite to the predicted
  direction). The fit of a fault is good if its RUP is up to 50%,
  acceptable up to 75%, and poor otherwise.

> **Note**
>
> The confidence intervals are percentiles of the bootstrap replicates.
> Use at least several hundred replicates (`n_iter`), because the limits
> of a 95% interval cannot be estimated from a few values.

To visualize the orientation of the principal stresses and the
confidence regions of the axes, you may use the
[`stereoplot()`](https://tobiste.github.io/structr/reference/stereoplot.md)
functions from {structr}. As we need the axes several times, we write a
small function for them:

``` r

axes_cols <- c("#000004", "#B63679", "#E08214")
axes_labels <- expression(sigma[1], sigma[2], sigma[3])

plot_axes <- function(res) {
  for (i in 1:3) stereo_confidence(res$principal_axes_CI[[i]], col = axes_cols[i], lwd = 2)
  text(res$principal_axes, labels = axes_labels, col = axes_cols, adj = c(1.3, 1.3), cex = 1.2)
}

stereoplot(title = "Stress inversion")
fault_plot(fault_data, col = "grey75")
plot_axes(inv_res)
legend("topleft", legend = axes_labels, col = axes_cols, pch = 16, bty = "n")
```

![Diagram showing principal stress vector results in a
stereoplot](paleostress_files/figure-html/slip_inversion_plot-1.png)

The subvertical $`\sigma_1`$ is well constrained. The regions of
$`\sigma_2`$ and $`\sigma_3`$, however, extend far along the horizontal
plane. The reason is the stress shape ratio after Angelier (1979):

``` math
\Phi = (\sigma_2 - \sigma_3)/(\sigma_1 - \sigma_3)
```

``` r

inv_res$stress_shape$phi
```

    [1] 0.101247

``` r

# 95% confidence interval
inv_res$phi_CI
```

    [1] 0.0240049 0.2416601
    attr(,"conf.level")
    [1] 0.95

$`\Phi`$ is close to 0, i.e. $`\sigma_2`$ and $`\sigma_3`$ have almost
the same magnitude. If they were equal, every horizontal direction would
be a principal axis, and the directions of $`\sigma_2`$ and $`\sigma_3`$
could not be determined at all.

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
  seq(min(alpha), max(alpha), length.out = 5),
  title = bquote("Deviation angle" ~ alpha ~ "(" * degree * ")")
)
```

![Diagram showing the deviation between observed and predicted slip of
the best-fit stress tensor in a
stereoplot](paleostress_files/figure-html/slip_inversion_alpha-1.png)

The Mohr circle shows the (relative) normal and shear stress on each
fault. The colors are the same as in the plot above:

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

The “beach ball” below shows the two conjugate fault planes that are
optimally oriented for slip in the inverted stress field, assuming a
friction coefficient of 0.6. The sector that contains $`\sigma_3`$ is
filled:

``` r

stereoplot(title = "Focal Mechanism Solution")
stereo_fms(inv_res$sigma, friction = 0.6)
hoeppener(fault_data, col = "grey30")
plot_axes(inv_res)
```

![Focal mechanism diagram derived from the inverted stress tensor, with
the fault data in Hoeppener representation and the principal stress
confidence regions](paleostress_files/figure-html/fms-1.png)

> **Note**
>
> Because of the friction, the two planes are not perpendicular to each
> other, unlike the nodal planes of an earthquake focal mechanism. Use
> `friction = 0` for perpendicular planes at 45° to $`\sigma_1`$.

### Maximum horizontal stress

The orientation of the maximum horizontal stress
($`\sigma_\text{Hmax}`$) can be calculated from the orientations of the
principal stress axes ($`\sigma_1`$, $`\sigma_2`$, $`\sigma_3`$) and
their relative magnitudes
$`R = (\sigma_1 - \sigma_2)/(\sigma_1 - \sigma_3)`$ (Lund & Townend,
2007). Note that $`R = 1 - \Phi`$.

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

The inversion result already contains this direction, and its bootstrap
confidence interval:

``` r

inv_res$SHmax
```

    [1] 60.80844

``` r

inv_res$SHmax_CI
```

    [1]  30.78862 117.55684
    attr(,"conf.level")
    [1] 0.95

The interval is very wide. In a normal faulting regime with
$`\sigma_2 \approx \sigma_3`$, all horizontal stresses are almost equal,
and $`\sigma_\text{Hmax}`$ is poorly constrained.

This (or any) direction can be added as compression arrows to a
stereoplot using
[`stereo_shmax()`](https://tobiste.github.io/structr/reference/stereo_shmax.md):

``` r

stereoplot(title = "Stress inversion")
fault_plot(fault_data, col = "grey75")
plot_axes(inv_res)

stereo_shmax(inv_shmax)
```

![Stereoplot showing the principal stress confidence regions and the
maximum horizontal stress direction as compression
arrows](paleostress_files/figure-html/stereo_shmax-1.png)

## Comparison of the inversion methods

All methods search for the same quantities, but minimize different
misfits. To see how much the choice of the method matters, we apply all
of them to the same faults (`TYM`):

``` r

methods <- list(
  "Michael (1984)" = function(x) slip_inversion(x, method = "michael", n_iter = 0),
  "Angelier (1990)" = function(x) slip_inversion(x, method = "angelier"),
  "Yamaji & Sato (2006)" = function(x) slip_inversion(x, method = "yamaji"),
  "Hansen (2013), 6D" = function(x) slip_inversion(x, method = "hansen", type = "6d"),
  "Hansen (2013), 9D" = function(x) slip_inversion(x, method = "hansen", type = "9d"),
  "WISSI" = function(x) slip_inversion(x, method = "wissi", uncertainty = FALSE)
)

results <- lapply(methods, function(invert) invert(fault_data))
```

The best-fit results in numbers:

``` r

axis_label <- function(res, i) {
  sprintf("%03.0f/%02.0f", res$principal_axes[i, 1], res$principal_axes[i, 2])
}

comparison <- lapply(results, function(res) {
  data.frame(
    sigma1 = axis_label(res, 1),
    sigma2 = axis_label(res, 2),
    sigma3 = axis_label(res, 3),
    phi = round(res$stress_shape$phi, 2),
    regime = res$stress_shape$type,
    SHmax = round(res$SHmax),
    alpha = round(res$misfit$alpha_mean, 1),
    RUP = round(res$misfit$rup_mean),
    wrong_sense = sum(res$misfit$flipped)
  )
})
do.call(rbind, comparison)
```

                         sigma1 sigma2 sigma3  phi regime SHmax alpha RUP
    Michael (1984)       226/84 062/06 332/02 0.10      N    61  12.3  37
    Angelier (1990)      210/86 063/03 333/02 0.06      N    62  12.6  38
    Yamaji & Sato (2006) 166/83 055/03 325/07 0.07      N    51  13.3  40
    Hansen (2013), 6D    168/83 053/03 323/07 0.06      N    47  13.4  40
    Hansen (2013), 9D    036/56 166/23 267/24 0.50      N     6  18.9  90
    WISSI                226/84 057/06 327/01 0.18      N    57  12.3  36
                         wrong_sense
    Michael (1984)                 0
    Angelier (1990)                0
    Yamaji & Sato (2006)           0
    Hansen (2013), 6D              0
    Hansen (2013), 9D             16
    WISSI                          0

The axes are given as azimuth/plunge, `alpha` is the mean deviation
angle (in degrees), `RUP` the mean RUP (in %), and `wrong_sense` the
number of faults that slipped against the predicted direction. The
values of the stress tensors themselves cannot be compared, because each
method scales the tensor differently.

### Principal stress axes

Differences between the methods only matter if they are larger than the
uncertainty of each method. For a fair comparison, we resample the
faults and repeat the inversion for all methods in the same way:

``` r

n_boot <- 100
resampled <- replicate(n_boot,
  sample_spherical(fault_data, nrow(fault_data), replace = TRUE),
  simplify = FALSE
)
boot <- lapply(methods, function(invert) lapply(resampled, invert))
```

The stereoplots show the best-fit axes (large symbols), the axes of the
resampled datasets (small dots), and the direction of
$`\sigma_\text{Hmax}`$ (arrows):

``` r

par(mfrow = c(2, 3), mar = c(4, 1, 4, 1))

for (m in names(methods)) {
  res <- results[[m]]
  stereoplot(title = m)
  mtext(
    bquote(Phi == .(sprintf("%.2f", res$stress_shape$phi)) ~ "|" ~
      bar(alpha) == .(round(res$misfit$alpha_mean)) * degree),
    side = 1, line = 2, cex = .8
  )
  for (i in 3:1) {
    boot_axes <- do.call(rbind, lapply(boot[[m]], function(b) b$principal_axes[i, ]))
    points(boot_axes, col = adjustcolor(axes_cols[i], alpha.f = .35), pch = 16, cex = .6)
  }
  points(res$principal_axes, pch = 21:23, bg = axes_cols, col = "white", cex = 2.2)
  stereo_shmax(res$SHmax)
  if (m == names(methods)[1]) {
    legend("topleft", legend = axes_labels, pch = 21:23, pt.bg = axes_cols, col = "white", pt.cex = 1.8, bty = "n")
  }
}
```

![Six stereoplots, one for each inversion method, showing the best-fit
principal stress axes, the axes of bootstrapped datasets, and the
direction of maximum horizontal
stress](paleostress_files/figure-html/compare_axes-1.png)

### Stress shape, maximum horizontal stress, and misfit

The remaining parameters are compared in one figure. For $`\Phi`$ and
$`\sigma_\text{Hmax}`$, the diamonds are the best-fit values, and the
gray dots are the resampled datasets. For the deviation angle, the dots
are the single faults. It is shown from 0 to 180° here, where angles
above 90° are faults that slipped against the predicted direction.

``` r

plot_strips <- function(values, best = NULL, xlim, at, xlab, labels = FALSE) {
  y <- rev(seq_along(values))
  plot(NA, xlim = xlim, ylim = c(.5, length(y) + .5), axes = FALSE, xlab = xlab, ylab = "")
  abline(v = at, col = "grey92")
  for (i in seq_along(values)) {
    points(values[[i]], jitter(rep(y[i], length(values[[i]])), amount = .2),
      pch = 16, cex = .6, col = adjustcolor("grey30", alpha.f = .35)
    )
  }
  if (!is.null(best)) points(best, y, pch = 23, bg = axes_cols[2], col = "white", cex = 1.8)
  axis(1, at = at, col = "grey60")
  if (labels) axis(2, at = y, labels = names(values), las = 1, tick = FALSE)
}

signed_alpha <- lapply(results, function(res) {
  with(res$misfit, ifelse(flipped, 180 - alpha, alpha))
})

layout(matrix(1:3, 1), widths = c(1.55, 1, 1))
par(mar = c(4.5, 11, 1, 1), xpd = FALSE, cex = .8)
plot_strips(
  lapply(boot, sapply, function(b) b$stress_shape$phi),
  sapply(results, function(res) res$stress_shape$phi),
  xlim = c(0, 1), at = seq(0, 1, .25), xlab = expression(Phi), labels = TRUE
)
par(mar = c(4.5, 1, 1, 1))
plot_strips(
  lapply(boot, sapply, function(b) b$SHmax),
  sapply(results, function(res) res$SHmax),
  xlim = c(0, 180), at = seq(0, 180, 45), xlab = expression(sigma[Hmax] ~ "(" * degree * ")")
)
plot_strips(
  signed_alpha,
  xlim = c(0, 180), at = seq(0, 180, 45), xlab = expression("Deviation angle" ~ alpha ~ "(" * degree * ")")
)
```

![Three strip charts comparing the stress shape ratio, the direction of
maximum horizontal stress, and the deviation angles of the faults
between the six inversion
methods](paleostress_files/figure-html/compare_parameters-1.png)

### What does the comparison tell us?

- **The methods agree on what the data can resolve.** Except for the 9D
  method of Hansen (2013), all methods give a subvertical $`\sigma_1`$,
  a gently plunging, NW to NNW trending $`\sigma_3`$, and a $`\Phi`$
  below 0.2, i.e. normal faulting.
- **They disagree on what the data cannot resolve.** As
  $`\sigma_2 \approx \sigma_3`$, both axes can swap their positions
  between the resampled datasets, and $`\sigma_\text{Hmax}`$ scatters
  widely. Do not interpret $`\sigma_\text{Hmax}`$ without its
  uncertainty.
- **Methods with similar assumptions give similar results.** The WISSI
  method gives almost the same axes as Michael’s method, which makes the
  same assumption about the shear stress. Its $`\Phi`$ is slightly
  larger, mainly because it fixes the size of the tensor, whereas
  Michael’s method fits it to the data. Reducing the weight of poorly
  fitting faults has only a small effect here. $`\sigma_\text{Hmax}`$
  scatters less than for the other methods, except for the 9D method.
  This shows that the result is stable, but not that it is more
  accurate.
- **The 9D method is not suitable for this dataset.** It fits many of
  the slip *lines*, but predicts the wrong sense of slip for 16 of the
  38 faults. The method does not use the sense of slip, except to choose
  between a tensor and its opposite, and the vorticity adds three
  unknowns to the 6D method.
  [`slip_inversion()`](https://tobiste.github.io/structr/reference/slip_inversion.md)
  warns in such cases (the warning is hidden above). Note that the
  resampled datasets scatter only little, so that bootstrapping alone
  does not reveal the problem. Use the 9D method only if you expect
  vorticity, and always check `misfit$flipped`.

> **Tip**
>
> Neither a small misfit nor a small confidence region alone shows that
> a result is reliable. Compare several methods, and check the sense of
> slip. If the methods differ by more than their scatter, the faults may
> be too similar to each other, or may belong to more than one stress
> state.

## References

Angelier, J. (1979). Determination of the mean principal directions of
stresses for a given fault population. Tectonophysics, 56(3–4), T17–T26.
<https://doi.org/10.1016/0040-1951(79)90081-7>

Angelier, J. (1984). Tectonic analysis of fault slip data sets. Journal
of Geophysical Research: Solid Earth, 89(B7), 5835–5848.
<https://doi.org/10.1029/JB089iB07p05835>

Angelier, J. (1990). Inversion of field data in fault tectonics to
obtain the regional stress—III. A new rapid direct inversion method by
analytical means. Geophysical Journal International, 103, 363–376.
<https://doi.org/10.1111/j.1365-246X.1990.tb01777.x>

Bott, M. H. P. (1959). The mechanics of oblique slip faulting.
Geological Magazine, 96, 109–117.

Hansen, J. A. (2013). Direct inversion of stress, strain or strain rate
including vorticity: A linear method of homogenous fault-slip data
inversion independent of adopted hypothesis. Journal of Structural
Geology, 51, 3–13. <https://doi.org/10.1016/j.jsg.2013.03.014>

Hoeppener, R. (1955). Tektonik im Schiefergebirge. Geologische
Rundschau, 44, 26–58. <https://doi.org/10.1007/BF01802903>

Lund, B., & Townend, J. (2007). Calculating horizontal stress
orientations with full or partial knowledge of the tectonic stress
tensor. Geophysical Journal International, 170(3), 1328–1335.
<https://doi.org/10.1111/j.1365-246X.2007.03468.x>

Michael, A. J. (1984). Determination of stress from slip data: Faults
and folds. Journal of Geophysical Research: Solid Earth, 89(B13),
11517–11526. <https://doi.org/10.1029/JB089iB13p11517>

Mostafa, M. E. (2005). Iterative direct inversion: An exact
complementary solution for inverting fault-slip data to obtain
palaeostresses. Computers & Geosciences, 31(8), 1059–1070.
<https://doi.org/10.1016/j.cageo.2005.02.012>

Yamaji, A., & Sato, K. (2006). Distances for the solutions of stress
tensor inversion in relation to misfit angles that accompany the
solutions. Geophysical Journal International, 167(2), 933–942.
<https://doi.org/10.1111/j.1365-246X.2006.03188.x>
