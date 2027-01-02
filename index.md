# structr

**Structural geology in R: from field measurements to stereonets,
statistics, stress, and strain, in one reproducible script.**

[structr](https://tobiste.github.io/structr/) is a free and open-source
R package for orientation, fault-slip, and strain data. It draws the
plots you know from stereonet programs, tests what you see in them, and
keeps every step in code that you can rerun, share, and publish.

![Three stereonets made with structr: density contours of lines with the
confidence region of their mean, principal stress axes inverted from
fault-slip data, and lineations rotating during progressive
deformation](reference/figures/README-overview-1.png)

Three stereonets made with structr: density contours of lines with the
confidence region of their mean, principal stress axes inverted from
fault-slip data, and lineations rotating during progressive deformation

## Why structr?

- **One workflow instead of several programs.** Stereonets, spherical
  statistics, paleostress, finite strain, vorticity, and drill core data
  share the same objects and functions.

- **The data type decides the math.**
  [`Line()`](https://tobiste.github.io/structr/reference/classes.md) and
  [`Plane()`](https://tobiste.github.io/structr/reference/classes.md)
  are axes,
  [`Ray()`](https://tobiste.github.io/structr/reference/classes.md) is a
  direction, and
  [`Pair()`](https://tobiste.github.io/structr/reference/classes.md) and
  [`Fault()`](https://tobiste.github.io/structr/reference/classes.md)
  keep a plane and its lineation together. Means, distances, densities,
  and clusters then respect the symmetry of your data.

- **Uncertainty is part of the result.** You get confidence regions for
  mean directions, hypothesis tests, and bootstrap intervals for stress
  axes and stress ratios, not only a best-fit point.

- **Several methods for the same question.** Compare five fault-slip
  inversions or three density methods on the same data, and see how much
  your interpretation depends on the method.

- **Reproducible and scriptable.** Analyse one outcrop or a hundred with
  the same code, document it with Quarto or R Markdown, and combine it
  with any other R package.

## What can it do?

| Topic | Features | Main functions |
|:---|:---|:---|
| **Data import** | Field data from **StraboSpot** projects, right-hand rule and quadrant notation, rakes, geographical and astronomical coordinates | [`read_strabo_JSON()`](https://tobiste.github.io/structr/reference/strabo.md), [`rhr2dd()`](https://tobiste.github.io/structr/reference/rhr.md), [`Fault_from_rake()`](https://tobiste.github.io/structr/reference/fault-rake.md) |
| **[Oriented drill cores](https://tobiste.github.io/structr/articles/drillcores.html)** | Orientations from the core angles α, β, and γ | [`drillcore_transformation()`](https://tobiste.github.io/structr/reference/drillcore.md) |
| **[Stereonets](https://tobiste.github.io/structr/articles/orientation_plots.html)** | Equal-area and equal-angle projection, upper and lower hemisphere, rotated grids, great and small circles, contours, base R graphics or [ggplot2](https://tobiste.github.io/structr/articles/ggplot.html) | [`stereoplot()`](https://tobiste.github.io/structr/reference/stereoplot.md), [`contour()`](https://tobiste.github.io/structr/reference/stereo_contour.md), [`image()`](https://tobiste.github.io/structr/reference/stereo_contour.md), [`ggstereo()`](https://tobiste.github.io/structr/reference/ggstereo.md) |
| **[Statistics](https://tobiste.github.io/structr/articles/statistics.html)** | Arithmetic, projected, and geodesic mean, confidence regions, tests for uniformity, symmetry, and equal populations | [`sph_mean()`](https://tobiste.github.io/structr/reference/stats.md), [`geodesic_mean()`](https://tobiste.github.io/structr/reference/geodesic-mean.md), [`confidence_ellipse()`](https://tobiste.github.io/structr/reference/confidence_ellipse.md), [`rotational_symmetry_test()`](https://tobiste.github.io/structr/reference/rotational_symmetry_test.md), [`wellner()`](https://tobiste.github.io/structr/reference/wellner.md) |
| **Distributions** | Fitting and random samples for von Mises-Fisher, Watson, Bingham, and Kent distributions, Q-Q plots | [`vmf_MLE()`](https://tobiste.github.io/structr/reference/dist.mle.md), [`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md), [`rkent()`](https://tobiste.github.io/structr/reference/kent.md), [`qqplot()`](https://tobiste.github.io/structr/reference/qqplot.md) |
| **Clusters** | Clusters of lines, planes, and faults, with a given or an automatic number of clusters | [`sph_cluster()`](https://tobiste.github.io/structr/reference/sph_cluster.md), [`sph_cluster_modes()`](https://tobiste.github.io/structr/reference/sph_cluster_modes.md) |
| **[Regression](https://tobiste.github.io/structr/articles/regression.html)** | Best-fit great and small circles | [`regression_greatcircle()`](https://tobiste.github.io/structr/reference/best_fit.md), [`regression_smallcircle()`](https://tobiste.github.io/structr/reference/best_fit.md) |
| **Fabrics** | Orientation tensor, Vollmer, Woodcock, Hsu, and Flinn diagrams | [`ortensor()`](https://tobiste.github.io/structr/reference/ortensor.md), [`vollmer_plot()`](https://tobiste.github.io/structr/reference/vollmer-plot.md), [`woodcock_plot()`](https://tobiste.github.io/structr/reference/woodcock_plot.md), [`hsu_plot()`](https://tobiste.github.io/structr/reference/hsu_plot.md), [`flinn_plot()`](https://tobiste.github.io/structr/reference/flinn_plot.md) |
| **[Faults and paleostress](https://tobiste.github.io/structr/articles/paleostress.html)** | P and T axes, stress inversion after **Michael (1984)**, **Angelier (1990)**, **Yamaji & Sato (2006)**, **Hansen (2013)**, and WISSI, maximum horizontal stress, focal mechanisms | [`slip_inversion()`](https://tobiste.github.io/structr/reference/slip_inversion.md), [`Fault_PT()`](https://tobiste.github.io/structr/reference/Fault_PT.md), [`SH()`](https://tobiste.github.io/structr/reference/SH.md), [`stereo_fms()`](https://tobiste.github.io/structr/reference/stereo_fms.md) |
| **[Stress](https://tobiste.github.io/structr/articles/mohr.html)** | Mohr circles, normal and shear stress, slip and dilatation tendency | [`Mohr_plot()`](https://tobiste.github.io/structr/reference/Mohr_plot.md), [`sigma2shearnorm()`](https://tobiste.github.io/structr/reference/sigma-comp.md), [`slip_tendency()`](https://tobiste.github.io/structr/reference/stress-comp.md) |
| **[Fault offsets](https://tobiste.github.io/structr/articles/fault_offsets.html)** | Displacement tensors and their components | [`displacement_tensor()`](https://tobiste.github.io/structr/reference/fault-tensor.md) |
| **[Strain and vorticity](https://tobiste.github.io/structr/articles/strain.html)** | R_(f)/φ and Elliott plots with contours on the unit hyperboloid, mean strain ellipse, **Rigid Grain Net** | [`Rphi_plot()`](https://tobiste.github.io/structr/reference/Rphi_plot.md), [`elliott_plot()`](https://tobiste.github.io/structr/reference/Rphi_polar_plot.md), [`mean_strain_ellipse()`](https://tobiste.github.io/structr/reference/mean_strain_ellipse.md), [`RGN_plot()`](https://tobiste.github.io/structr/reference/RGN_plot.md) |
| **[Deformation](https://tobiste.github.io/structr/articles/deformation.html)** | Deformation and velocity gradient tensors, progressive deformation of orientation data, flow apophyses | [`defgrad()`](https://tobiste.github.io/structr/reference/defgrad.md), [`velgrad()`](https://tobiste.github.io/structr/reference/gradient.md), [`transform_linear()`](https://tobiste.github.io/structr/reference/vecmath.md), [`flow_apophyses()`](https://tobiste.github.io/structr/reference/vorticity.md) |

## How does it compare?

Established programs are excellent at what they were made for.
[structr](https://tobiste.github.io/structr/) is made for analyses that
go beyond a single plot, or that need to be repeated and documented.

| Software | Made for | How [structr](https://tobiste.github.io/structr/) differs |
|:---|:---|:---|
| [Stereonet](https://www.rickallmendinger.net/programs) | Interactive stereonets with contours, rose diagrams, mean vectors, and Bingham axes | Scripted instead of interactive, with hypothesis tests, distribution fitting, paleostress, and strain analysis in the same package |
| [Orient](https://vollmerf.github.io/orient) and [EllipseFit](https://vollmerf.github.io/ellipsefit) | Two interactive programs, for orientation data and for strain and fabric analysis | Orientation and strain data in one environment, with open source code (MIT license) that you can inspect, change, and share |
| [FaultKin](https://www.rickallmendinger.net/faultkin) and [Win-Tensor](https://www.africamuseum.be/publication_docs/EGU2012-5899_Delvaux_Win-Tensor4.0.pdf) | Interactive kinematic analysis and stress reconstruction from fault-slip data | Five inversion methods with one syntax, plus clustering and averaging of whole faults (plane, slip, and sense) |
| [MTEX](https://mtex-toolbox.github.io/) | Crystallographic textures and EBSD data | Field-scale structures: planes, lines, and faults in geological notation |
| [APSG](https://pypi.org/project/apsg/) | Structural geology in Python | Structural geology in R |

**When to use something else:** To digitize points or to explore a
dataset by mouse, an interactive program is quicker. For EBSD maps and
orientation distribution functions of crystals, use MTEX.

> \[!CAUTION\]
>
> The {structr} package is all about structures in 3D. For analyzing
> orientations in 2D (statistics, rose diagrams, etc.), check out the
> [tectonicr](https://github.com/tobiste/tectonicr) package!

## Installation

You can install the development version of
[structr](https://tobiste.github.io/structr/) from
[GitHub](https://github.com/) with:

``` r

# install.packages("devtools")
devtools::install_github("tobiste/structr")
```

## Documentation

The detailed documentation can be found at
<https://tobiste.github.io/structr/>. New to the package? Start with
[Get started](https://tobiste.github.io/structr/articles/structr.html).
Coming from a stereonet program? See [Orientation
Plots](https://tobiste.github.io/structr/articles/orientation_plots.html).

## Examples

These basic examples show what you can do with
[structr](https://tobiste.github.io/structr/). First, we load the
package:

``` r

library(structr)
```

### Orientation Data

Define your measurements with the type that fits them. Planes are given
as dip direction and dip, lines as azimuth and plunge:

``` r

bedding_plane <- Plane(120, 50)
striae <- Line(110, 48)

# angle between the line and the pole to the plane
angle(striae, bedding_plane)
#> [1] 88.4464

# a fault from its plane and rake
Fault_from_rake(bedding_plane, rake = 80)
#> Fault object (n = 1):
#> dip_direction           dip       azimuth        plunge         sense 
#>     120.00000      50.00000     104.66019      48.97354       1.00000

# bedding and lineation measured in an oriented drill core (azimuth 225, inclination 45)
drillcore_transformation(225, 45, alpha = 60, beta = 320, gamma = 20)
#> Pair object (n = 1):
#> dip_direction           dip       azimuth        plunge 
#>      25.00392      70.02959      71.82534      62.02936
```

### Equal-Area and Stereographic Projection

Plot orientation data in equal-area, lower hemisphere projection:

``` r

# load some example data
data("example_planes")
data("example_lines")

# initialize the stereoplot
stereoplot(
  title = "Lambert equal-area projection",
  sub = "Lower hemisphere",
  ticks = 45, labels = TRUE
)

# add vectors as points
points(example_lines, col = "#B63679", pch = 19, cex = .5)
points(example_planes, col = "#000004", pch = 1, cex = .5)

# add a legend
legend("topright", legend = c("Lines", "Planes"), col = c("#B63679", "#000004"), pch = c(19, 1), cex = 1)
```

![Equal-area projection of the example lines and poles to
planes](reference/figures/README-stereo-1.png)

Equal-area projection of the example lines and poles to planes

### Manipulate projection and grid

By default,
[`stereoplot()`](https://tobiste.github.io/structr/reference/stereoplot.md)
draws an equal-area projection into the lower hemisphere, without grid
lines. You can change this for a single plot with the arguments
`upper.hem`, `earea`, and `guides`, or for all plots with the global
options, e.g. `options(structr.upper.hem = TRUE)`.

> \[!TIP\]
>
> The grid can also be rotated to a specified orientation by setting the
> parameter `center`. In the example below, we fix the grid in the mean
> of the example line data:

``` r

ml <- sph_mean(example_lines)

stereoplot(
  title = "Lambert equal-area projection",
  sub = paste0("Lower hemisphere\nGrid center: ", round(ml[1, 1]), "/", round(ml[1, 2])),
  center = ml
)
points(example_lines, col = "#B63679", pch = 19, cex = .5)
points(example_planes, col = "#000004", pch = 1, cex = .5)
```

![Equal-area projection with the grid rotated into the mean of the
lines](reference/figures/README-stereo_grid-1.png)

Equal-area projection with the grid rotated into the mean of the lines

### Density on a Sphere

Density shown by contour lines. By default, this is a kernel density
estimate with a von Mises-Fisher kernel, in multiples of the uniform
density. Its bandwidth adapts to your data by cross-validation:

``` r

par(mfrow = c(1, 2))
contour(example_planes)
points(example_planes, col = "grey", cex = .5)
title(main = "Planes")

contour(example_lines)
points(example_lines, col = "grey", cex = .5)
title(main = "Lines")
```

![Contour lines of the density of planes and
lines](reference/figures/README-stereo_density_lines-1.png)

Contour lines of the density of planes and lines

or as filled contours:

``` r

par(mfrow = c(1, 2))
image(example_planes)
points(example_planes, col = "grey", cex = .5)
title(main = "Planes")

image(example_lines)
points(example_lines, col = "grey", cex = .5)
title(main = "Lines")
```

![Filled density contours of planes and
lines](reference/figures/README-stereo_density_img-1.png)

Filled density contours of planes and lines

You can also use a de la Vallée Poussin kernel (Schaeben, 1997), or the
classical method of Kamb (1959):

``` r

par(mfrow = c(1, 3), mar = c(1, 1, 3, 1))
image(example_planes)
title(main = "von Mises-Fisher (default)")

image(example_planes, density.params = list(kernel = "poussin"))
title(main = "de la Vallée Poussin")

image(example_planes, density.params = list(kamb = TRUE))
title(main = "Kamb")
```

![Density of the planes with three different
methods](reference/figures/README-stereo_density_kernels-1.png)

Density of the planes with three different methods

### Spherical Statistics

Calculate the arithmetic mean, the geodesic mean, the confidence region
of the mean, and the eigenvectors, and plot them in the equal-area
projection:

``` r

planes_mean <- sph_mean(example_planes)
planes_geomean <- geodesic_mean(example_planes)
planes_eig <- ot_eigen(example_planes)$vectors

par(mfrow = c(1, 2), xpd = NA)
stereoplot(title = "Planes", guides = FALSE)
points(example_planes, col = "lightgrey", pch = 1, cex = .5)
lines(planes_eig, col = c("#FB8861FF", "#FEC287FF", "#FCFDBFFF"), lty = 1:3)
points(planes_mean, col = "#B63679", pch = 19, cex = 1)
points(planes_geomean, col = "#E65164FF", pch = 19, cex = 1)
points(planes_eig, col = c("#FB8861FF", "#FEC287FF", "#FCFDBFFF"), pch = 19, cex = 1)
legend(
  0, -1.1,
  xjust = .5,
  legend = c("Arithmetic mean", "Geodesic mean", "Eigen 1", "Eigen 2", "Eigen 3"),
  col = c("#B63679", "#E65164FF", "#FB8861FF", "#FEC287FF", "#FCFDBFFF"),
  pch = 19, lty = c(NA, NA, 1, 2, 3),
  cex = .75
)

lines_mean <- sph_mean(example_lines)
lines_delta <- delta(example_lines)
lines_confangle <- confidence_ellipse(example_lines)

stereoplot(title = "Lines", guides = FALSE)
lines(lines_mean, ang = lines_delta, col = "#FB88614C", border = "#FB8861FF", fill = TRUE)
points(example_lines, col = "lightgrey", pch = 1, cex = .5)
points(lines_mean, col = "#B63679", pch = 19, cex = 1)
stereo_confidence(lines_confangle, col = "#E651644C", border = "#E65164FF", fill = TRUE)
legend(
  0, -1.1,
  xjust = .5,
  legend = c("Arithmetic mean", "95% confidence region", "63% data cone"),
  col = c("#B63679", "#E65164FF", "#FB8861FF"),
  pch = c(19, NA, NA), lty = c(NA, 1, 1), cex = .75
)
```

![Stereonets with means, eigenvectors, the confidence region, and the
63% data cone](reference/figures/README-stats-1.png)

Stereonets with means, eigenvectors, the confidence region, and the 63%
data cone

### Hypothesis Tests

Is the fabric a cluster or a girdle?
[`rotational_symmetry_test()`](https://tobiste.github.io/structr/reference/rotational_symmetry_test.md)
tests both against the data (Bachmann et al., 2010):

``` r

rotational_symmetry_test(example_planes)
#> $bipolar
#> 
#>  Test of bipolar symmetry (large-sample)
#> 
#> statistic = 73.655, df = 2, p-value < 2.2e-16
#> critical value (95% confidence level) = 5.9915
#> null hypothesis rejected at the 95% confidence level: yes
#> further statistics:
#>    lambda1    lambda2    lambda3 
#> 0.62975929 0.28812045 0.08212026 
#> source: Bachmann et al. (2010) 
#> 
#> 
#> $girdle
#> 
#>  Test of girdle symmetry (large-sample)
#> 
#> statistic = 54.541, df = 2, p-value = 1.434e-12
#> critical value (95% confidence level) = 5.9915
#> null hypothesis rejected at the 95% confidence level: yes
#> further statistics:
#>    lambda1    lambda2    lambda3 
#> 0.62975929 0.28812045 0.08212026 
#> source: Bachmann et al. (2010)
```

Both are rejected here: the poles to the planes form neither a
rotationally symmetric cluster nor a rotationally symmetric girdle.

### Orientation Tensor and Fabric Plots

The shape of the orientation tensor of the example planes and lines can
be visualized in a Vollmer and a Hsu diagram:

``` r

par(mfrow = c(1, 2), xpd = NA)
vollmer_plot(example_planes, col = "#000004", pch = 16)
vollmer_plot(example_lines, col = "#B63679FF", pch = 16, add = TRUE)

hsu_plot(example_planes, col = "#000004", pch = 16)
hsu_plot(example_lines, col = "#B63679FF", pch = 16, add = TRUE)

legend(
  2.5, -.25,
  xjust = .5, horiz = TRUE, xpd = NA,
  legend = c("Planes", "Lines"), col = c("#000004", "#B63679FF"), pch = 16
)
```

![Vollmer and Hsu diagrams of the example planes and
lines](reference/figures/README-stereo_ortensor-1.png)

Vollmer and Hsu diagrams of the example planes and lines

### Best-fit Great- and Small-Circles (Geodesic Regression)

Find the best-fit great or small circle for a set of vectors with
geodesic regression:

``` r

set.seed(20250411)
data("gray_example")
cleavage <- gray_example[1:8, ]
bedding <- gray_example[9:16, ]

cleavage_gc <- regression_greatcircle(cleavage)
bedding_gc <- regression_greatcircle(bedding)

cleavage_sc <- regression_smallcircle(cleavage)
bedding_sc <- regression_smallcircle(bedding)

par(mfrow = c(1, 2), xpd = NA)
stereoplot(title = "Best great circle", guides = FALSE)
lines(cleavage_gc$vec, col = "#000004FF")
lines(bedding_gc$vec, col = "#B63679")
points(cleavage, col = "#1D1147")
points(bedding, col = "#E65164", pch = 4)

legend(
  0, -1.1,
  xjust = .5,
  col = c("#000004FF", "#B63679"),
  lty = c(1, 1), legend = c("Cleavage great circle", "Bedding great circle"), bg = "white"
)

stereoplot(title = "Best small circle", guides = FALSE)
lines(cleavage_sc$vec, cleavage_sc$cone, col = "#000004FF")
lines(bedding_sc$vec, bedding_sc$cone, col = "#B63679")
points(cleavage, col = "#1D1147")
points(bedding, col = "#E65164", pch = 4)

legend(0, -1.1,
  xjust = .5,
  col = c("#000004FF", "#B63679"), lty = c(1, 1), legend = c("Cleavage small circle", "Bedding small circle"), bg = "white"
)
```

![Best-fit great and small circles of cleavage and
bedding](reference/figures/README-bestfit-1.png)

Best-fit great and small circles of cleavage and bedding

### Fault Plots

Graphical representation of fault-slip data using the Angelier plot
(slip vector on fault plane great circle) and the Hoeppener plot (fault
slip vector projected on pole to fault plane):

``` r

data("angelier1990")
faults <- angelier1990$TYM

par(mfrow = c(1, 2))
stereoplot(title = "Angelier plot", guides = FALSE)
angelier(faults, col = "grey20")

stereoplot(title = "Hoeppener plot", guides = FALSE)
hoeppener(faults, points = FALSE, col = "grey20")
```

![Angelier plot and Hoeppener plot of the same
faults](reference/figures/README-stereo_faults-1.png)

Angelier plot and Hoeppener plot of the same faults

### Clusters and Means of Faults

Because a fault is a single object, its plane, slip direction, and sense
are averaged and clustered together. Here,
[`sph_cluster()`](https://tobiste.github.io/structr/reference/sph_cluster.md)
finds two sets in the 80 faults of the example data `simongomez`, and
[`geodesic_mean()`](https://tobiste.github.io/structr/reference/geodesic-mean.md)
gives the mean fault of each set:

``` r

data("simongomez")
fault_sets <- sph_cluster(simongomez, k = 2)$cluster

# the two sets separate the sinistral from the dextral faults
table(sense = Fault_sense(simongomez), set = fault_sets)
#>                    set
#> sense                1  2
#>   Sinistral         54  0
#>   Normal-sinistral   1  0
#>   Normal             4  2
#>   Normal-dextral     0  6
#>   Dextral            0 13
#>   Reverse-dextral    0  0
#>   Reverse            0  0
#>   Reverse-sinistral  0  0

set_cols <- c("#000004", "#B63679")
par(mfrow = c(1, 2))
for (i in 1:2) {
  faults_i <- simongomez[fault_sets == i, ]
  stereoplot(title = paste("Set", i), guides = FALSE)
  stereo_pair(faults_i, col = "grey80", cex = .5, lwd = .5)
  stereo_pair(geodesic_mean(faults_i), col = set_cols[i], lwd = 2, cex = 1.5)
}
```

![Two sets of faults with their mean
faults](reference/figures/README-fault_clusters-1.png)

Two sets of faults with their mean faults

### Fault-Slip Inversion

[structr](https://tobiste.github.io/structr/) calculates the reduced
stress tensor from fault-slip data with the inversion methods after
Michael (1984), Angelier (1990), Yamaji & Sato (2006), Hansen (2013),
and WISSI. The reduced tensor gives the orientation and the relative
magnitudes of the principal stresses.

Here, we use the method after Michael (1984) and calculate 95%
confidence intervals from 1000 bootstrap replicates:

``` r

set.seed(20250411)
faults_stress <- slip_inversion(faults, n_iter = 1000, method = "michael")
```

Now we can plot the principal stress axes with their confidence regions.
The stress ratio is *R* = (σ₁ − σ₂)/(σ₁ − σ₃):

``` r

cols <- c("#000004FF", "#B63679FF", "#FEC287FF")
R_val <- round(faults_stress$stress_shape$R, 2)
R_CI <- round(faults_stress$R_CI, 2)

stereoplot(
  title = "Principal stress axes",
  sub = paste0("Stress ratio R = ", R_val, " | ", "95% CI: [", R_CI[1], ", ", R_CI[2], "]"),
  guides = FALSE
)
angelier(faults, col = "grey80")
stereo_confidence(faults_stress$principal_axes_CI$sigma1, col = cols[1])
stereo_confidence(faults_stress$principal_axes_CI$sigma2, col = cols[2])
stereo_confidence(faults_stress$principal_axes_CI$sigma3, col = cols[3])
text(faults_stress$principal_axes,
  label = rownames(faults_stress$principal_axes),
  col = cols, adj = -.25
)
```

![Principal stress axes with confidence
regions](reference/figures/README-stereo_inversion_plot-1.png)

Principal stress axes with confidence regions

The deviation angle (α) between the predicted and the measured slip
shows how well the stress tensor explains each fault:

``` r

alpha <- faults_stress$misfit$alpha
alpha_mean <- round(faults_stress$misfit$alpha_mean)
alpha_CI <- round(faults_stress$alpha_CI)

stereoplot(
  title = "Misfit of the stress inversion",
  sub = bquote("Average deviation" ~ bar(alpha) == .(alpha_mean) * degree ~ "| 95% CI: [" * .(alpha_CI[1]) * degree * "," ~ .(alpha_CI[2]) * degree * "]"),
  guides = FALSE
)
angelier(faults, col = assign_col(alpha))
legend_col(
  seq(min(alpha), max(alpha), 10),
  title = bquote("Deviation angle" ~ alpha ~ "(" * degree * ")")
)
```

![Faults colored by the deviation
angle](reference/figures/README-stereo_inversion_deviation-1.png)

Faults colored by the deviation angle

The azimuth of the maximum horizontal stress (in degrees) for the slip
inversion result is:

``` r

SH(
  S1 = faults_stress$principal_axes[1, ],
  S2 = faults_stress$principal_axes[2, ],
  S3 = faults_stress$principal_axes[3, ],
  R = faults_stress$stress_shape$R
)
#> [1] 60.80844

# or simply call
# faults_stress$SHmax
# faults_stress$SHmax_CI # confidence interval
```

How much does the result depend on the method? Run three of the
inversions on the same faults:

``` r

methods <- c("Michael (1984)" = "michael", "Angelier (1990)" = "angelier", "Yamaji & Sato (2006)" = "yamaji")

comparison <- sapply(methods, function(m) {
  res <- slip_inversion(faults, method = m)
  c(
    R = res$stress_shape$R,
    SHmax = res$SHmax,
    "mean misfit (deg)" = res$misfit$alpha_mean
  )
})
round(t(comparison), 2)
#>                         R SHmax mean misfit (deg)
#> Michael (1984)       0.90 60.81             12.25
#> Angelier (1990)      0.94 61.67             12.55
#> Yamaji & Sato (2006) 0.93 50.83             13.30
```

The [paleostress
article](https://tobiste.github.io/structr/articles/paleostress.html)
compares all methods in detail.

### Mohr Circle

The Mohr circle for the slip inversion result can be visualized:

``` r

Mohr_plot(
  sigma1 = faults_stress$principal_vals[1],
  sigma2 = faults_stress$principal_vals[2],
  sigma3 = faults_stress$principal_vals[3],
  unit = NULL, include.zero = FALSE
)

# Calculate shear and normal components of the stress for each fault
stress_components <- sigma2shearnorm(faults_stress$sigma, faults)

# Add to Mohr circle:
points(stress_components[, "normal"], abs(stress_components[, "shear"]),
  col = assign_col(alpha), pch = 16
)
```

![Mohr circle with the stress on each
fault](reference/figures/README-stereo_inversion_mohr-1.png)

Mohr circle with the stress on each fault

### Strain Analysis

#### 2D Strain

Aspect ratio of finite strain ellipses vs orientation of their long axis
(R_(f)/φ):

``` r

data(ramsay)

par(mfrow = c(1, 2))
Rphi_plot(r = ramsay[, 1], phi = ramsay[, 2])
elliott_plot(ramsay[, 1], ramsay[, 2], proj = "eqd")
```

![Rf/phi plot and Elliott plot with density
contours](reference/figures/README-strain-1.png)

Rf/phi plot and Elliott plot with density contours

#### 3D Strain

Finite strain ellipsoids plotted in Flinn diagram and Hsu diagram:

``` r

data("holst")
R_XY <- holst[, "R_XY"]
R_YZ <- holst[, "R_YZ"]

par(mfrow = c(1, 2))
flinn_plot(cbind(R_XY, R_YZ), log = TRUE, col = "#B63679", pch = 16)
hsu_plot(cbind(R_XY, R_YZ), col = "#B63679", pch = 16)
```

![Flinn and Hsu diagrams of finite strain
ellipsoids](reference/figures/README-strain3D-1.png)

Flinn and Hsu diagrams of finite strain ellipsoids

### Vorticity Analysis

Shape factor of rigid porphyroclasts vs orientation of their long axis
with respect to the foliation, plotted in the **Rigid Grain Net**. The
grey band is the estimated mean kinematic vorticity number (W_(m)):

``` r

data(shebandowan)
set.seed(20250411)

# Color code porphyroclasts by size of clast (area in log-scale):
RGN_plot(shebandowan$r, shebandowan$phi, col = assign_col(log(shebandowan$area)), pch = 16, guides = TRUE)
```

![Rigid Grain Net with porphyroclasts colored by
size](reference/figures/README-rgn-1.png)

Rigid Grain Net with porphyroclasts colored by size

### Deformation and Velocity Gradient Tensors

Define a deformation gradient tensor and deform some orientation data
over the time `t`, in time steps of `i`:

``` r

# Define deformation time and time step
t <- 10
i <- 2

# Define deformation tensor:
D1 <- defgrad_from_generalshear(k = 2.5, gamma = 0.9)

# Generate some random lineation
xl <- rvmf(100, mu = Line(0, 90), k = 100)

# Generate the velocity gradient tensor for deformation accumulating over time
L <- velgrad(D1, time = t)

# Extract deformation increments
D1_steps <- defgrad(L, time = t, steps = i)

# Transform the lineation for each deformation increment
xl_steps <- lapply(D1_steps, function(i) {
  transform_linear(xl, i)
})

# instantaneous stretching axes
axes_ISA <- instantaneous_stretching_axes(L)

# flow apophyses
flow_apophyses <- flow_apophyses(L)

increments <- seq(0, t, i)

stereoplot(guides = FALSE)
stereo_path(xl_steps, type = "l")
stereo_path(xl_steps, type = "p", col = assign_col(increments), pch = 16, cex = .4)

lines(flow_apophyses, col = c("grey30", "grey70"), lty = c(1, 2))
points(axes_ISA, pch = 15, col = "#B63679FF")
text(axes_ISA, labels = c("ISA-1", "ISA-2", "ISA-3"), col = "#B63679FF", pos = 3, font = 2)

# legend
legend(0, -1.1,
  xjust = 0.5,
  legend = c("Flow apophysis 1", "Flow apophysis 2"),
  col = c("grey30", "grey70"),
  lty = c(1, 2)
)

legend_col(increments, title = "Time")
```

![Stereonet with the paths of lineations during progressive
deformation](reference/figures/README-defgrad1-1.png)

Stereonet with the paths of lineations during progressive deformation

Show how the orientation tensor changes during progressive deformation:

``` r

par(mfrow = c(1, 2))
vollmer_plot(xl_steps, type = "b", col = assign_col(increments), pch = 16)
hsu_plot(xl_steps, type = "b", col = assign_col(increments), pch = 16)
```

![Vollmer and Hsu diagrams with the path of the orientation
tensor](reference/figures/README-defgrad2-1.png)

Vollmer and Hsu diagrams with the path of the orientation tensor

## Citation

If you use [structr](https://tobiste.github.io/structr/) in a
publication, please cite the package. `citation("structr")` gives the
reference for your installed version.

## Author

Tobias Stephan (<tstephan@lakeheadu.ca>)

## Feedback, issues, and contributions

I welcome feedback, suggestions, issues, and contributions! If you have
found a bug, please file it
[here](https://github.com/tobiste/structr/issues) with minimal code to
reproduce the issue.

## License

MIT License. You can use, change, and share
[structr](https://tobiste.github.io/structr/) freely, also commercially.
