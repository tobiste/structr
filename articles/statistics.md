# Statistics on the Sphere

This tutorial describes how to analyze spherical orientation data using
the [structr](https://tobiste.github.io/structr/) package. The first
part covers the basic tools: mean orientations, dispersion measures,
orientation tensors, distributions, hypothesis tests, and clusters. The
second part combines them in three [worked examples](#worked-examples).

Load the package:

``` r

library(structr)
```

To start, we import some example planes and lines, and convert them to
spherical objects:

``` r

data(example_planes_df)
data(example_lines_df)

planes <- Plane(example_planes_df$dipdir, example_planes_df$dip)
lines <- Line(example_lines_df$trend, example_lines_df$plunge)
```

## Which Method for Which Data?

The first question is whether your data are directed or not:

- **Directed data** (vectors) have a sense: $`\mathbf{x}`$ and
  $`-\mathbf{x}`$ are different observations. Examples are paleomagnetic
  directions or slip directions. Use `"Ray"` objects.
- **Axial data** (axes) have no sense: $`\mathbf{x}`$ and
  $`-\mathbf{x}`$ are the same observation. Examples are lineations,
  fold axes, and the poles to planes. Use `"Line"` and `"Plane"`
  objects.

Axes need models that give $`\mathbf{x}`$ and $`-\mathbf{x}`$ the same
probability[^1]. This determines which methods you can use:

|  | Directed data (`Ray`) | Axial data (`Line`, `Plane`) |
|----|----|----|
| Mean | [`sph_mean()`](https://tobiste.github.io/structr/reference/stats.md), [`geodesic_mean()`](https://tobiste.github.io/structr/reference/geodesic-mean.md) | [`projected_mean()`](https://tobiste.github.io/structr/reference/projected_mean.md), [`geodesic_mean()`](https://tobiste.github.io/structr/reference/geodesic-mean.md) |
| Rotationally symmetric | von Mises-Fisher: [`fisher_MLE()`](https://tobiste.github.io/structr/reference/fisher_MLE.md) | Watson: [`watson_MLE()`](https://tobiste.github.io/structr/reference/watson_MLE.md) |
| Elliptical | Kent: [`kent_MLE()`](https://tobiste.github.io/structr/reference/dist.mle.md) | Bingham: [`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md) |
| Test of uniformity | [`rayleigh_test3()`](https://tobiste.github.io/structr/reference/rayleigh_test3.md) | [`bingham_test()`](https://tobiste.github.io/structr/reference/bingham_test.md) |
| Test of symmetry | [`fisher_kent_test()`](https://tobiste.github.io/structr/reference/fisher_kent_test.md) | [`watson_symmetry_test()`](https://tobiste.github.io/structr/reference/watson_symmetry_test.md) |
| Confidence region | [`fisher_statistics()`](https://tobiste.github.io/structr/reference/fisher_statistics.md), [`confidence_ellipse()`](https://tobiste.github.io/structr/reference/confidence_ellipse.md) | [`watson_inference()`](https://tobiste.github.io/structr/reference/watson_inference.md), [`bingham_ellipse()`](https://tobiste.github.io/structr/reference/bingham_ellipse.md), [`confidence_ellipse()`](https://tobiste.github.io/structr/reference/confidence_ellipse.md) |
| Two samples | [`fisher_ftest()`](https://tobiste.github.io/structr/reference/fisher_ftest.md), [`wellner()`](https://tobiste.github.io/structr/reference/wellner.md) | [`wellner()`](https://tobiste.github.io/structr/reference/wellner.md) |

### Look at the Data First

Every method below assumes a certain pattern. A mean is misleading if
the data have several clusters[^2], so always plot the data before you
calculate anything. Density contours show clusters and girdles that are
hard to see in the points alone:

``` r

par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
contourf(lines, col.params = list(direction = -1, begin = 0.1))
points(lines, col = "black", pch = 16, cex = .4)
title(main = "Lines")

contourf(planes, col.params = list(direction = -1, begin = 0.1))
points(planes, col = "black", pch = 16, cex = .4)
title(main = "Poles to planes")
```

![Two equal-area projections with Kamb density contours. The lines form
one cluster, the poles to the planes form a
girdle.](statistics_files/figure-html/density-1.png)

The lines form a single cluster in the ENE. (The points in the WSW
belong to it, because a line continues on the other side of the net.)
The poles to the planes have two maxima along a great circle (a girdle).
This is typical for folded layers, where the maxima are the two limbs.

## Mean and Dispersion

There are three common estimators of the mean: the arithmetic, the
projected, and the geodesic mean.

### Arithmetic Mean and Variance

The arithmetic mean orientation of spherical data is calculated by
summing up all orientation vectors and normalizing the resulting
vector[^3]. This involves the resultant vector of a set of $`n`$ unit
vectors $`\mathbf{x}_1, \ldots, \mathbf{x}_n`$, given by
$`\mathbf{r} = \sum_{i=1}^{n} \mathbf{x}_i`$, and the resultant length
$`R = \|\mathbf{r}\| = \sqrt{r_x^2 + r_y^2 + r_z^2}`$.

The mean direction is the resultant vector normalized by its length
``` math
\hat{\boldsymbol{\mu}} = \frac{\mathbf{r}}{R}
```
while the mean resultant length $`\bar{R} = R/n`$ (between 0 and 1)
measures how tightly the vectors cluster around it. The spherical
variance is $`1 - \bar{R}`$.

These estimators are made for **directed data** whose distribution is
unimodal and rotationally symmetric, such as the *von Mises-Fisher
distribution*. The sum of **axial data** depends on the arbitrary sign
of each axis. For `"Line"` and `"Plane"` objects,
[`sph_mean()`](https://tobiste.github.io/structr/reference/stats.md)
therefore chooses the signs that give the longest resultant. This works
well if the axes form one cluster. Otherwise, use the [projected
mean](#projected-mean).

We can also give each measurement a weight. Here, we use the quality
reported for the measurements, where 1 is the best and 5 the worst
quality. Measurements without a reported quality get the lowest weight:

``` r

line_weightings <- 5 / example_lines_df$quality
line_weightings[is.na(line_weightings)] <- 1
```

The (weighted) arithmetic mean orientation is:

``` r

lines_mean <- sph_mean(lines, w = line_weightings)
lines_mean
#> Line object (n = 1):
#>  azimuth   plunge 
#> 69.89534 14.47621
```

… and the (weighted) spherical variance

``` r

lines_variance <- sph_var(lines, w = line_weightings)
```

There are two cones around the mean, and they answer different
questions. The 63% cone
([`delta()`](https://tobiste.github.io/structr/reference/stats.md))
describes the **spread of the data**: about 63% of the measurements are
inside. The 95% confidence cone
([`sph_confidence_angle()`](https://tobiste.github.io/structr/reference/stats.md))
describes the **uncertainty of the mean**. Only the latter shrinks when
you collect more data:

``` r

lines_delta <- delta(lines, w = line_weightings)
lines_confangle <- sph_confidence_angle(lines, w = line_weightings)
```

Taken together, this prints as

``` r

c(
  "Variance" = lines_variance,
  "63% cone" = lines_delta,
  "Confidence angle" = lines_confangle
)
#>         Variance         63% cone Confidence angle 
#>       0.05786115      19.58609164       3.86517311
```

[`summary()`](https://rdrr.io/r/base/summary.html) returns the same
statistics in one call:

``` r

summary(lines, w = line_weightings)
#>         azimuth          plunge        variance        63% cone confidence cone 
#>     69.89534242     14.47620679      0.05786115     19.58609164      3.86517311
```

Plotting a summary of the stats on an equal-area projection:

``` r

stereoplot()
points(lines, col = "grey", pch = 16, cex = .5)
points(lines_mean, col = "#B63679", pch = 19, cex = 1)
lines(lines_mean, ang = lines_confangle, col = "#B63679", lwd = 2)
lines(lines_mean, ang = lines_delta, col = "#FB8861FF", lwd = 2, lty = 2)
legend("topright", legend = c("Mean line", "95% confidence cone", "63% data cone"), col = c("#B63679", "#B63679", "#FB8861FF"), pch = c(19, NA, NA), lty = c(NA, 1, 2), cex = .75)
```

![Equal-area projection of the example lines with their mean, the small
95% confidence cone, and the larger 63% data
cone](statistics_files/figure-html/stat_plot-1.png)

### Projected Mean

The eigenvector with the largest eigenvalue of the [orientation
tensor](#orientation-tensor) is parallel to the highest concentration of
a population. This vector is also called the **projected mean**. It is
the same for $`\mathbf{x}`$ and $`-\mathbf{x}`$, and hence the natural
mean of axial data[^4]:

``` r

projected_mean(lines)
#> Line object (n = 1):
#>  azimuth   plunge 
#> 69.09796 14.82125
```

> The projected mean is the mean of the axial *Watson* and *Bingham
> distributions*. It does not need rotational symmetry. For the directed
> *Kent distribution*, the mean direction is the arithmetic mean
> instead.

### Geodesic Mean and Variance

The *Fréchet* (geodesic *L*²) *mean* and *variance* are based on the
angles between a vector and all data vectors. The Fréchet variance about
a vector $`\mathbf{y}`$ is half the mean of the squared angles $`d`$ (in
radians):

``` math
\Psi(\mathbf{y}) = \frac{1}{2n} \sum_{i=1}^{n} d(\mathbf{y}, \mathbf{x}_i)^2
```

The Fréchet mean is the vector that minimizes this variance[^5].

This can be visualized using
[`variance_plot()`](https://tobiste.github.io/structr/reference/variance_plot.md).
It shows the angular distances between all lines and a given line, here
120/50:

``` r

variance_plot(lines, Line(120, 50))
```

![Diagram showing the distances of a set of vectors to a specified
vector](statistics_files/figure-html/variance-1.png)

To find the Fréchet mean vector, the algorithm iteratively searches for
the vector that minimizes the distances to all other vectors:

``` r

# Mean
geodesic_mean(lines)
#> Line object (n = 1):
#>  azimuth   plunge 
#> 69.64061 14.87921

# Variance
geodesic_var(lines)
#> [1] 0.06118261
```

The variance about the mean is much smaller than the one about 120/50 in
the plot above.

> The Fréchet mean and variance do not assume a specific distribution.
> They are also defined for `"Pair"` and `"Fault"` objects.

### Comparison

``` r

plot_means <- function(x, main) {
  stereoplot()
  points(x, col = "grey", pch = 16, cex = .5)
  points(sph_mean(x), col = "#1D1147FF", pch = 1, cex = 1.5, lwd = 2)
  points(geodesic_mean(x), col = "#B63679FF", pch = 4, cex = 1.5, lwd = 2)
  points(projected_mean(x), col = "#FB8861FF", pch = 3, cex = 1.5, lwd = 2)
  title(main = main)
}

par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
plot_means(lines, "Lines")
plot_means(planes, "Poles to planes")
legend("bottomright",
  legend = c("Arithmetic", "Geodesic", "Projected"),
  col = c("#1D1147FF", "#B63679FF", "#FB8861FF"),
  pch = c(1, 4, 3), pt.lwd = 2, cex = .75, bg = "white"
)
```

![Equal area projections showing the different estimators of the mean.
They coincide for the lines, and differ slightly for the
planes.](statistics_files/figure-html/mean_plot-1.png)

The three means are almost identical for the clustered lines. They
differ by a few degrees for the planes, because the poles are spread
along a girdle:

``` r

angle(projected_mean(lines), geodesic_mean(lines))
#> [1] 0.5272484
angle(projected_mean(planes), geodesic_mean(planes))
#> [1] 5.679843
```

If the means disagree, the data are usually not a single, symmetric
cluster. Then, one mean is not a good summary, and the orientation
tensor tells you more.

## Orientation Tensor

### Eigenvectors

The orientation tensor[^6] is the mean of the outer products of the
orientation vectors with themselves, i.e. a symmetric $`3 \times 3`$
matrix of the averaged products of their direction cosines,
$`\mathbf{T} = \frac{1}{n} \sum_{i=1}^{n} \mathbf{x}_i \mathbf{x}_i^\top`$.
The **eigenvectors** of this tensor describe the orientation of the most
dense, intermediate and least dense orientation. For girdle-distributed
vectors (e.g. the poles to folded planes), the third eigenvector is the
pole to the girdle, that is the fold axis.

The orientation tensor is calculated by
[`ortensor()`](https://tobiste.github.io/structr/reference/ortensor.md):

``` r

ortensor(planes)
#> Orientation tensor
#>            [,1]        [,2]        [,3]
#> [1,]  0.5634412 -0.11043381 -0.12507927
#> [2,] -0.1104338  0.13269479 -0.04040902
#> [3,] -0.1250793 -0.04040902  0.30386403
```

The eigenvalues and eigenvectors of the orientation tensor can be
computed through
[`ot_eigen()`](https://tobiste.github.io/structr/reference/ot_eigen.md).
The eigenvalues add up to 1:

``` r

planes_eigen <- ot_eigen(planes)
print(planes_eigen)
#> eigen() decomposition
#> $values
#> [1] 0.62975929 0.28812045 0.08212026
#> 
#> $vectors
#> Line object (n = 3):
#>        azimuth   plunge
#> [1,] 169.08091 19.46169
#> [2,] 300.98901 62.11934
#> [3,]  72.03016 19.15562
```

To visualize them, use the elements `vectors` and `values`. The great
circle about the third eigenvector is the best-fit girdle:

``` r

eigen_cols <- c("#000004", "#B63679FF", "#FB8861FF")

stereoplot()
points(planes, col = "grey", pch = 16, cex = .7)
lines(planes_eigen$vectors[3, ], col = eigen_cols[3], lwd = 2)
points(planes_eigen$vectors, col = eigen_cols, pch = 16, cex = 1.5)
legend("topright",
  legend = paste0("Eigen-", 1:3, " (", round(planes_eigen$values, 2), ")"),
  col = eigen_cols, pch = 16, cex = .75
)
```

![Equal-area projection of the poles to the planes, the three
eigenvectors, and the great circle perpendicular to the third
one](statistics_files/figure-html/oteigen_plot-1.png)

### Fabric Shape

The eigenvalues tell whether the data form a cluster
($`\lambda_1 \gg \lambda_2 \approx \lambda_3`$), a girdle
($`\lambda_1 \approx \lambda_2 \gg \lambda_3`$), or are random
($`\lambda_1 \approx \lambda_2 \approx \lambda_3`$).
[`vollmer()`](https://tobiste.github.io/structr/reference/vollmer.md)
expresses this by the point (P), girdle (G), and random (R) index, which
add up to 1[^7]:

``` r

rbind(
  lines = vollmer(lines),
  planes = vollmer(planes)
)[, c("P", "G", "R")]
#>                P          G         R
#> lines  0.8230815 0.05036683 0.1265517
#> planes 0.3416388 0.41200039 0.2463608
```

The fabric plots of Vollmer and Woodcock help to compare several
samples. We add two simulated samples as a reference:

``` r

fabrics <- list(
  Lines = lines,
  Planes = planes,
  Girdle = rwatson(100, mu = Line(70, 20), k = -20),
  Uniform = runif.spherical(100, "Line")
)
fabric_cols <- c("#1D1147FF", "#B63679FF", "#FB8861FF", "grey50")

par(mfrow = c(1, 2))
for (i in seq_along(fabrics)) {
  vollmer_plot(fabrics[[i]], add = i > 1, col = fabric_cols[i], pch = 16, cex = 1.5)
}
legend("topright", legend = names(fabrics), col = fabric_cols, pch = 16, cex = .75)

for (i in seq_along(fabrics)) {
  woodcock_plot(fabrics[[i]], add = i > 1, max = 4, col = fabric_cols[i], pch = 16, cex = 1.5)
}
```

![Vollmer diagram and Woodcock diagram of the example lines, the example
planes, a simulated girdle, and a simulated uniform
sample](statistics_files/figure-html/fabric_plot-1.png)

More shape parameters are returned by
[`shape_params()`](https://tobiste.github.io/structr/reference/strain_shape.md):

``` r

shape_params(planes)[c("Woodcock", "Lisle_intensity", "Lode")]
#> $Woodcock
#>  strength     shape 
#> 2.0371530 0.6229787 
#> 
#> $Lisle_intensity
#> [1] 1.147654
#> 
#> $Lode
#> [1] 0.2323021
```

### Principal Geodesic Analysis

The spread of a cluster is often different in different directions.
[`prcomp()`](https://rdrr.io/r/stats/prcomp.html) finds the directions
of the largest and the smallest spread in the plane that touches the
sphere at the mean. This is only appropriate if the data are tightly
concentrated about the mean[^8]:

``` r

lines_pca <- prcomp(lines, n = 20)

# spread (standard deviation) in the two principal directions, in degrees
lines_pca$magnitudes * 180 / pi
#> [1] 15.80295 12.32753
```

``` r

stereoplot()
points(lines, col = "grey", pch = 16, cex = .7)
stereo_lines(lines_pca$curves[[1]], col = "#B63679FF", lwd = 2)
stereo_lines(lines_pca$curves[[2]], col = "#FB8861FF", lwd = 2)
points(geodesic_mean(lines), pch = 16)
legend("topright",
  legend = c("1st component", "2nd component"),
  col = c("#B63679FF", "#FB8861FF"), lwd = 2, cex = .75
)
```

![Equal-area projection of the example lines with the two principal
geodesics through the
mean](statistics_files/figure-html/prcomp_plot-1.png)

## Distributions

### Density, Probability, Quantiles, and Random Samples

The common spherical distributions follow the naming scheme of base R:
`d` for the density, `p` for the probability, `q` for the quantile, and
`r` for random samples.

| Distribution | Data | Contours | Functions |
|----|----|----|----|
| Uniform | both | none | [`dunif.spherical()`](https://tobiste.github.io/structr/reference/uniform-spherical.md), `punif.`, `qunif.`, `runif.` |
| von Mises-Fisher | directed | circular | [`dvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md), [`pvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md), [`qvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md), [`rvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md) |
| Kent | directed | elliptic | [`dkent()`](https://tobiste.github.io/structr/reference/kent.md), [`pkent()`](https://tobiste.github.io/structr/reference/kent.md), [`qkent()`](https://tobiste.github.io/structr/reference/kent.md), [`rkent()`](https://tobiste.github.io/structr/reference/kent.md) |
| Watson | axial | circular | [`dwatson()`](https://tobiste.github.io/structr/reference/watson.md), [`pwatson()`](https://tobiste.github.io/structr/reference/watson.md), [`qwatson()`](https://tobiste.github.io/structr/reference/watson.md), [`rwatson()`](https://tobiste.github.io/structr/reference/watson.md) |
| Bingham | axial | elliptic | [`dbingham()`](https://tobiste.github.io/structr/reference/rbing.md), [`pbingham()`](https://tobiste.github.io/structr/reference/rbing.md), [`qbingham()`](https://tobiste.github.io/structr/reference/rbing.md), [`rbingham()`](https://tobiste.github.io/structr/reference/rbing.md) |
| Fisher-Bingham | directed | various | [`dfb()`](https://tobiste.github.io/structr/reference/fisher-bingham.md), [`rfb()`](https://tobiste.github.io/structr/reference/fisher-bingham.md) |

On the sphere, the probabilities and quantiles refer to the **angle from
the mean**. For example,
[`qvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md)
gives the radius of the cone that contains a given fraction of the
population. How wide does the data spread for different concentrations
$`\kappa`$?

``` r

kappas <- c(5, 10, 20, 50, 100)
data.frame(
  kappa = kappas,
  half_of_data = sapply(kappas, function(k) qvmf(0.5, Ray(0, 90), k = k)),
  cone_95 = sapply(kappas, function(k) qvmf(0.95, Ray(0, 90), k = k))
) |> round(1)
#>   kappa half_of_data cone_95
#> 1     5         30.5    66.4
#> 2    10         21.5    45.5
#> 3    20         15.1    31.8
#> 4    50          9.6    19.9
#> 5   100          6.7    14.1
```

Random samples let you check how a method behaves if the truth is known.
Here, we compare a sample with the theoretical cone:

``` r

mu <- Ray(120, 50)
x <- rvmf(1000, mu = mu, k = 20)
mean(angle(x, mu) <= qvmf(0.95, mu, k = 20))
#> [1] 0.937
```

### Maximum Likelihood Estimation

The reverse task is to estimate the parameters of a distribution from
the data. Maximum likelihood estimation (MLE) is implemented for the
*von Mises-Fisher*, *Watson*, *Kent*, and *Bingham* distributions:

``` r

x1 <- rvmf(100, mu = Ray(120, 50), k = 5)
r1 <- fisher_MLE(x1)

x2 <- rwatson(100, mu = Line(120, 50), k = 5)
r2 <- watson_MLE(x2)

x3 <- rkent(100, mu = Ray(120, 50), k = 10, b = 4)
r3 <- kent_MLE(x3)

x4 <- rbingham_eig(100, c(0, 5, 20), "Line")
r4 <- bingham_MLE(x4)

# estimated concentration, the true values are 5, 5, and 10
c(Fisher = r1$kappaHat, Watson = r2$kappaHat, r3$param["kappa"])
#>   Fisher   Watson    kappa 
#> 4.570226 5.127714 9.874223
```

``` r

par(mfrow = c(2, 2), mar = c(1, 1, 3, 1))
plot(x1, col = "grey")
points(r1$muHat, col = "#B63679FF", pch = 16, cex = 1.5)
title(main = "von Mises-Fisher", line = 2)

plot(x2, col = "grey")
points(r2$muHat, col = "#B63679FF", pch = 16, cex = 1.5)
title(main = "Watson", line = 2)

plot(x3, col = "grey")
points(Line(r3$G), col = eigen_cols, pch = c(16, 17, 15), cex = 1.5)
title(main = "Kent", line = 2)

plot(x4, col = "grey")
points(r4$vectors, col = eigen_cols, pch = c(16, 17, 15), cex = 1.5)
title(main = "Bingham", line = 2)
```

![Four equal-area projections showing random samples from the von
Mises-Fisher, Watson, Kent and Bingham distributions and their maximum
likelihood estimates](statistics_files/figure-html/mle_plot-1.png)

The Kent and the Bingham distribution are described by three
perpendicular axes: the mean (circle), and the major (triangle) and
minor axis (square) of the elliptical contours.

> **Note**
>
> [structr](https://tobiste.github.io/structr/) defines the Bingham
> density as proportional to
> $`\exp(-\mathbf{x}^\top \mathbf{A} \mathbf{x})`$. Hence, the data
> concentrate about the eigenvector of $`\mathbf{A}`$ with the
> **smallest** eigenvalue. Many textbooks use the opposite sign[^9].

## Hypothesis Testing

All tests print the statistic, the $`p`$-value or critical value, and
the decision at the chosen confidence level (`level = 0.95` by default).
You can extract the elements by name, e.g. `$statistic` or `$p_value`.

### Is There a Preferred Orientation?

Before we interpret a mean, we should check that the data are not just
uniformly distributed. The Rayleigh test rejects uniformity if the
resultant length is too large[^10]. Here, we use 26 paleomagnetic
directions[^11]:

``` r

data(fisher_B2)
pmag <- Ray(fisher_B2[, "dec"], fisher_B2[, "inc"])

rayleigh_test3(Vec3(pmag))
#> 
#>  Rayleigh Test
#> 
#> statistic = 76.629, df = 3, p-value < 2.2e-16
#> critical value (95% confidence level) = 7.8147
#> null hypothesis rejected at the 95% confidence level: yes
#> further statistics:
#>          R       Rbar   modified 
#> 25.7705037  0.9911732 97.7401507 
#> source: Mardia & Jupp (2000), eq. 10.4.4-10.4.6
```

For **axes**, use the Bingham test, which is based on the orientation
tensor:

``` r

bingham_test(ortensor(lines), n = nrow(lines))
#> 
#>  Bingham Test
#> 
#> statistic = 293.51, df = 5, p-value < 2.2e-16
#> critical value (95% confidence level) = 11.07
#> null hypothesis rejected at the 95% confidence level: yes
#> further statistics:
#>  modified 
#> -703.6408 
#> source: Mardia & Jupp (2000), eq. 10.7.1-10.7.3
```

(The `modified` statistic is a correction for values close to the
critical value. Ignore it if the statistic is far above.)

Both reject uniformity. The choice matters, because the Rayleigh test
cannot see data that point in two opposite directions: the vectors
cancel each other out. We demonstrate this with a strong lineation whose
sense is random:

``` r

lineation <- rwatson(100, mu = Line(120, 30), k = 10)
random_sense <- sample(c(-1, 1), size = 100, replace = TRUE)
bipolar <- as.Vec3(random_sense * unclass(Vec3(lineation)))

c(
  Rayleigh = rayleigh_test3(bipolar)$p_value,
  Bingham = bingham_test(ortensor(bipolar), n = 100)$p_value
)
#>     Rayleigh      Bingham 
#> 9.375767e-01 2.336866e-74
```

### Which Distribution Fits?

A parametric confidence region is only as good as the assumed
distribution. For directed data, we can follow a scheme by Kent[^12]:
first test for uniformity (as above), then test whether the contours are
circular (von Mises-Fisher) or elliptical (Kent):

``` r

fisher_kent_test(pmag)
#> 
#>  Fisher vs Kent
#> 
#> statistic = 0.92892, df = 2, p-value = 0.6285
#> critical value (95% confidence level) = 5.9915
#> null hypothesis rejected at the 95% confidence level: no
#> further statistics:
#>        kappa           r2 
#> 113.29158437   0.00329275 
#> source: Kent (1982), eq. 5.5
```

The circular model is not rejected.
[`fisher_goodness_of_fit()`](https://tobiste.github.io/structr/reference/fisher_goodness_of_fit.md)
checks the von Mises-Fisher distribution in more detail. It tests the
angles from the mean (colatitude), the azimuths about the mean
(longitude), and both together. A test is significant if the statistic
is greater than the critical value:

``` r

pmag_gof <- fisher_goodness_of_fit(pmag)
sapply(pmag_gof, function(i) c(statistic = i$statistic, critical = i$critical))
#>           colatitude longitude two.variable
#> statistic  0.5618694 0.7798287    0.5456942
#> critical   1.0940000 1.2070000    0.8950000
```

[`sph_qqplot()`](https://tobiste.github.io/structr/reference/sph_qqplot.md)
shows the same three samples as quantile-quantile plots. If the model
fits, the points follow the line. Single points far from the line are
possible outliers:

``` r

sph_qqplot(pmag, col = "#B63679FF")
```

![Three quantile-quantile plots of the paleomagnetic data. The points
follow the lines.](statistics_files/figure-html/qqplot-1.png)

For axes,
[`watson_symmetry_test()`](https://tobiste.github.io/structr/reference/watson_symmetry_test.md)
checks whether a Bingham distribution is rotationally symmetric. It
needs the eigenvalues of the orientation tensor and the concentrations
relative to the first axis. We get the latter from
[`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md):

``` r

watson_test <- function(x) {
  a <- bingham_MLE(x)$values
  watson_symmetry_test(ot_eigen(x)$values, k = a[1] - a, n = nrow(x))
}

sapply(watson_test(lines), function(i) c(statistic = i$statistic, p_value = i$p_value))
#>              bipolar       girdle
#> statistic 4.62043537 2.812762e+02
#> p_value   0.09923965 8.349226e-62
sapply(watson_test(planes), function(i) c(statistic = i$statistic, p_value = i$p_value))
#>                bipolar       girdle
#> statistic 1.012693e+02 5.896408e+01
#> p_value   1.022496e-22 1.570769e-13
```

For the lines, the symmetric cluster (bipolar) is not rejected, and
hence the Watson distribution is a reasonable model. For the planes,
both the symmetric cluster and the symmetric girdle are rejected. They
need the Bingham distribution.

> **Note**
>
> A test that does not reject a model does not prove it. Small samples
> rarely reject anything.

### Confidence Region of the Mean

Could a lineation trending 002° and plunging 10° be the mean of the
population our lineations were drawn from? And what about 066/15?

``` r

line_NULL <- Line(2, 10)
line_NULL2 <- Line(66, 15)
```

#### Parametric

Parametric testing means that we assume a specific distribution of the
data. As we have seen, the Watson distribution is a reasonable model for
the lines.
[`watson_inference()`](https://tobiste.github.io/structr/reference/watson_inference.md)
returns a function that gives the $`p`$-value for any hypothetical mean:

``` r

lines_watson <- watson_inference(lines, alpha = 0.05)
lines_watson$pvalue(line_NULL)
#> [1] 4.992017e-72
lines_watson$pvalue(line_NULL2)
#> [1] 0.1841205
```

As the first $`p`$-value is smaller than 0.05, we reject the hypothesis
that 002/10 is the population mean at the 5% significance level. We
cannot reject 066/15.

For directed data from a von Mises-Fisher distribution, use
[`fisher_statistics()`](https://tobiste.github.io/structr/reference/fisher_statistics.md).
It returns the mean, the concentration, and the radius `alpha` of the
confidence cone:

``` r

pmag_fisher <- fisher_statistics(pmag)
c(k = pmag_fisher$k, alpha95 = pmag_fisher$alpha)
#>          k    alpha95 
#> 108.934216   2.728518
```

If the contours are elliptical,
[`bingham_ellipse()`](https://tobiste.github.io/structr/reference/bingham_ellipse.md)
gives an elliptical region from the orientation tensor. `gamma` contains
the two semi-angles:

``` r

bingham_region <- function(x, ...) {
  e <- ot_eigen(x)
  bingham_ellipse(
    lambda = e$values, nu = e$vectors,
    cross_moments = axial_cross_moments(x, e$vectors), n = nrow(x), ...
  )
}

planes_bingham <- bingham_region(planes)
planes_bingham$gamma
#> [1] 9.028139 3.794581
```

#### Non-Parametric

Non-parametric testing does not require assumptions on the distribution
of the data. This is commonly achieved using bootstrapping and
permutation techniques. Bootstrapping draws many samples from the data
with replacement, and calculates the mean of each. The 95% confidence
region contains 95% of these means[^13]:

``` r

cenp <- confidence_ellipse(lines, n_iter = 10000, alpha = 0.05)
```

To visualize the confidence region of our lines and the bootstrapped
means:

``` r

plot(lines, col = "grey")
points(cenp$boot[1:500, ], col = "#FB886180", pch = 16, cex = .3)
stereo_confidence(cenp, col = "#B63679FF", lwd = 2)
points(line_NULL, col = "#000004", pch = 2, cex = .8)
points(line_NULL2, col = "#000004", pch = 0, cex = .8)
legend("topright",
  legend = c("95% confidence region", "Bootstrapped means", "002/10", "066/15"),
  col = c("#B63679FF", "#FB8861FF", "#000004", "#000004"),
  lty = c(1, NA, NA, NA), pch = c(NA, 16, 2, 0), cex = .75
)
```

![Equal-area projection of the example lines, the bootstrapped means,
the confidence region, and the two hypothetical
means](statistics_files/figure-html/test2-1.png)

The $`p`$-values for our hypotheses:

``` r

cenp$pvalue.FUN(line_NULL)
#> [1] 0
cenp$pvalue.FUN(line_NULL2)
#> [1] 0.1817
```

A $`p`$-value of 0 means that none of the 10,000 bootstrapped means is
farther away, i.e. $`p < 0.0001`$.

How do the methods compare? The semi-angles of the 95% confidence
regions of the lines are:

``` r

rbind(
  "Fisher cone" = rep(fisher_statistics(lines)$alpha, 2),
  "Large-sample cone" = rep(sph_confidence_angle(lines), 2),
  "Bingham ellipse" = sort(bingham_region(lines)$gamma),
  "Bootstrap" = cenp$angles
) |>
  `colnames<-`(c("minor", "major")) |>
  round(1)
#>                   minor major
#> Fisher cone         3.9   3.9
#> Large-sample cone   3.8   3.8
#> Bingham ellipse     3.2   4.1
#> Bootstrap           3.3   4.1
```

They agree within a degree, because the sample is large and
concentrated. For small samples, bootstrapped regions tend to be too
small[^14].

### Do Two Samples Differ?

#### Directed Data

[`fisher_ftest()`](https://tobiste.github.io/structr/reference/fisher_ftest.md)
tests whether two samples from von Mises-Fisher distributions have the
same mean. It assumes that both have a similar concentration.

A common application is the reversal test in paleomagnetism: after a
field reversal, the directions should be exactly opposite. We simulate a
normal and a reversed site, turn the reversed directions around using
[`antipode()`](https://tobiste.github.io/structr/reference/antipode.md),
and compare them:

``` r

normal <- rvmf(25, mu = Ray(350, 55), k = 30)
reversed <- rvmf(20, mu = antipode(Ray(350, 55)), k = 30)

fisher_ftest(normal, antipode(reversed))
#> 
#>  Fisher F-test for a common mean direction
#> 
#> statistic = 0.36024, df = 2, df = 86, p-value = 0.6986
#> critical value (95% confidence level) = 3.1026
#> null hypothesis rejected at the 95% confidence level: no
#> further statistics:
#>       Rx       Ry        R 
#> 24.29727 19.66811 43.95671 
#> source: Fisher, Lewis & Embleton (1987), sec. 7.2.2
```

The test does not reject a common mean, which is the truth here.

#### Axial Data and Non-Parametric Test

**Wellner’s T-statistic**[^15] measures how different two sets of
vectors or axes are. For axes, it compares their orientation tensors. T
is 0 if these are equal, and grows with their difference.

The $`p`$-value is estimated using *permutations*: the observations are
randomly reassigned to the two samples many times. The $`p`$-value is
the fraction of permutations whose T is at least as large as the
observed one. The null hypothesis is that the two **populations** are
identical, not merely that their means coincide:

``` r

cluster_a <- rwatson(50, mu = Line(70, 15), k = 20)
cluster_b <- rwatson(50, mu = Line(70, 15), k = 5)

wellner(cluster_a, cluster_b, n_perm = 1000)
#> 
#>  Wellner permutation test
#> 
#> statistic = 14.561, p-value = 0.001998
#> critical value (95% confidence level) = 4.7416
#> null hypothesis rejected at the 95% confidence level: yes
#> further statistics:
#>       n_perm   df_uniform    p_uniform 
#> 1.000000e+03 5.000000e+00 1.241011e-02 
#> source: Wellner (1979), Ann. Statist. 7, 929-943
```

Both samples have the same mean, but the test still rejects the null
hypothesis because their concentrations are different. The [second
example](#example-2-do-two-domains-have-the-same-lineation) shows how to
deal with this.

### How Many Measurements Do I Need?

The uncertainty of the mean decreases with $`1/\sqrt{n}`$, so you need
four times as many measurements to halve it. A small simulation helps to
plan fieldwork:

``` r

n <- c(5, 10, 15, 20, 30, 50, 75, 100)
k <- c(5, 20, 50)

alpha95 <- sapply(k, function(ki) {
  sapply(n, function(ni) {
    median(replicate(100, fisher_statistics(rvmf(ni, mu = Ray(0, 90), k = ki))$alpha))
  })
})

matplot(n, alpha95,
  type = "b", pch = 16, lty = 1, col = eigen_cols,
  xlab = "Number of measurements", ylab = "95% confidence cone (degrees)", ylim = c(0, 40)
)
abline(h = 5, lty = 2, col = "grey")
legend("topright", legend = paste("k =", k), col = eigen_cols, pch = 16, lty = 1)
```

![Line plot of the radius of the 95% confidence cone against the sample
size for three
concentrations](statistics_files/figure-html/sample_size-1.png)

Concentrated data ($`\kappa = 50`$) give a confidence cone of 5° (dashed
line) with about 15 to 20 measurements. For dispersed data
($`\kappa = 5`$), even 100 measurements are not enough.

## Cluster Vectors

To find *k* clusters of orientational data, the
[`sph_cluster()`](https://tobiste.github.io/structr/reference/sph_cluster.md)
function can be used:

``` r

# generate some random vectors:
x1 <- rvmf(100, mu = Ray(90, 0), k = 20)
x2 <- rvmf(100, mu = Ray(0, 0), k = 20)
x3 <- rvmf(100, mu = Ray(0, 90), k = 20)
x123 <- rbind(x1, x2, x3)

# cluster the vectors:
cl <- sph_cluster(x123, k = 3)

# visualize the result:
plot(x123, col = assign_col_d(cl$cluster))

legend_col_d(assign_col_d(unique(cl$cluster)), title = "Cluster")
```

![Stereoplot showing the cluster result of an example
dataset](statistics_files/figure-html/cluster-1.png)

As we know the true groups here, we can check the result:

``` r

table(truth = rep(1:3, each = 100), cluster = cl$cluster)
#>      cluster
#> truth   1   2   3
#>     1 100   0   0
#>     2   0  98   2
#>     3   0   0 100
```

In practice, we do not know the number of clusters. The average
silhouette width compares the distances within the clusters to the
distances between them. The best *k* has the highest value:

``` r

distances <- sph_dist(x123)
sapply(c("2" = 2, "3" = 3, "4" = 4, "5" = 5), function(k) {
  cl_k <- sph_cluster(x123, k = k)
  mean(cluster::silhouette(cl_k$cluster, distances)[, "sil_width"])
})
#>         2         3         4         5 
#> 0.4879682 0.7024365 0.5564490 0.4360579
```

The silhouette is not defined for a single cluster. So check first
whether there is more than one, for example in a contour plot.

## Worked Examples

### Example 1: Is the Lineation Parallel to the Fold Axis?

The planes and the lines are from the same folded metasedimentary
sequence. If the lineation formed parallel to the fold axis, its mean
should coincide with the pole to the girdle of the planes.

First, we need the fold axis and its confidence region. This is the
third eigenvector of the planes (`which = 3`):

``` r

fold_axis <- bingham_region(planes, which = 3)
Line(fold_axis$mu)
#> Line object (n = 1):
#>  azimuth   plunge 
#> 72.03016 19.15562
fold_axis$gamma
#> [1] 3.794581 6.477939
```

Then, we compare it with the confidence region of the lines from above:

``` r

stereoplot()
points(planes, col = "grey80", pch = 16, cex = .5)
points(lines, col = "#FB886180", pch = 16, cex = .5)
lines(Line(fold_axis$mu), col = "grey50")
stereo_confidence(bingham_confidence(fold_axis), col = "#1D1147FF", lwd = 2)
stereo_confidence(cenp, col = "#B63679FF", lwd = 2)
legend("topright",
  legend = c("Poles to planes", "Lines", "Fold axis (95%)", "Mean lineation (95%)"),
  col = c("grey80", "#FB8861FF", "#1D1147FF", "#B63679FF"),
  pch = c(16, 16, NA, NA), lty = c(NA, NA, 1, 1), cex = .75
)
```

![Equal-area projection of the lines and the poles to planes, with the
confidence regions of the mean lineation and the fold
axis](statistics_files/figure-html/ex1_plot-1.png)

``` r

angle(Line(fold_axis$mu), projected_mean(lines))
#> [1] 5.161946
```

The two axes are only a few degrees apart, and their confidence regions
overlap. So the data are compatible with a lineation (sub)parallel to
the fold axis.

### Example 2: Do Two Domains Have the Same Lineation?

`strabo_prj` contains foliations and lineations from two geological
units: the metasedimentary rocks of the Quetico Subprovince, and the
rocks of the Shebandowan Greenstone Belt. The unit is given by the tags
of each outcrop (“spot”):

``` r

data(strabo_prj)
spot_id <- strabo_prj$data$spot_id
spots <- strabo_prj$spots[match(spot_id, strabo_prj$spots$spot_id), ]
is_quetico <- spots[["tag:Meta-Sedimentary rock, Quetico"]]

quetico <- which(is_quetico)
shebandowan <- which(!is_quetico)

# number of measurements, and number of outcrops
c(length(quetico), length(shebandowan))
#> [1]  99 223
c(length(unique(spot_id[quetico])), length(unique(spot_id[shebandowan])))
#> [1] 26 66
```

There are many more measurements than outcrops. Measurements from the
same outcrop are similar, but the tests assume that all observations are
independent[^16]. Otherwise, the confidence regions are too small and
the $`p`$-values too low. A simple solution is to use the mean of each
outcrop:

``` r

outcrop_means <- function(i) {
  by_outcrop <- split(i, spot_id[i])
  means <- lapply(by_outcrop, function(j) projected_mean(strabo_prj$linear[j, ]))
  do.call(rbind, means)
}

lin_quetico <- outcrop_means(quetico)
lin_shebandowan <- outcrop_means(shebandowan)
```

Now, we test whether the two populations are identical. For comparison,
we also use all measurements:

``` r

by_measurement <- wellner(
  strabo_prj$linear[quetico, ], strabo_prj$linear[shebandowan, ],
  n_perm = 5000
)
by_outcrop <- wellner(lin_quetico, lin_shebandowan, n_perm = 5000)

c(measurements = by_measurement$p_value, outcrops = by_outcrop$p_value)
#> measurements     outcrops 
#>   0.00019996   0.03519296
```

Ignoring the dependence makes the evidence look much stronger than it
is. With one mean per outcrop, the $`p`$-value is only slightly below
0.05.

The test does not tell what the difference is. So we look at the means
and the shapes of the two samples:

``` r

region_q <- confidence_ellipse(lin_quetico)
region_s <- confidence_ellipse(lin_shebandowan)

angle(region_q$center, region_s$center)
#> [1] 6.713078

rbind(
  Quetico = vollmer(lin_quetico),
  Shebandowan = vollmer(lin_shebandowan)
)[, c("P", "G", "R")]
#>                     P          G          R
#> Quetico     0.8205423 0.08825660 0.09120112
#> Shebandowan 0.5929838 0.05553073 0.35148548
```

``` r

par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
plot(lin_quetico, col = "grey50", cex = .7)
stereo_confidence(region_q, col = "#1D1147FF", lwd = 2)
stereo_confidence(region_s, col = "#FB8861FF", lwd = 2)
title(main = "Quetico")

plot(lin_shebandowan, col = "grey50", cex = .7)
stereo_confidence(region_q, col = "#1D1147FF", lwd = 2)
stereo_confidence(region_s, col = "#FB8861FF", lwd = 2)
title(main = "Shebandowan")
legend("bottomright",
  legend = c("Mean Quetico", "Mean Shebandowan"),
  col = c("#1D1147FF", "#FB8861FF"), lwd = 2, cex = .75, bg = "white"
)
```

![Equal-area projections of the outcrop means of the lineations in the
Quetico and the Shebandowan unit, with the confidence regions of both
means](statistics_files/figure-html/ex2_plot-1.png)

The mean directions are only about 7° apart, and their confidence
regions overlap. But the random index R is much higher for the
Shebandowan unit. Thus, the lineations of both domains have a similar
direction, and the difference is mainly that they are more scattered in
the Shebandowan unit.

### Example 3: Mean and Clusters of Faults

A fault consists of a plane and a slip direction within this plane. If
we average the planes and the slip directions separately, the two means
are generally no longer perpendicular, and the mean slip is not in the
mean plane. `"Pair"` and `"Fault"` objects keep both together, as each
of them is a rotation[^17].

We first look for groups in the 80 faults of `simongomez`. The distances
between faults include the difference in the plane *and* in the slip
direction:

``` r

data(simongomez)
fault_distances <- sph_dist(simongomez)
sapply(c("2" = 2, "3" = 3, "4" = 4, "5" = 5), function(k) {
  cl_k <- sph_cluster(simongomez, k = k)
  mean(cluster::silhouette(cl_k$cluster, fault_distances)[, "sil_width"])
})
#>         2         3         4         5 
#> 0.6971524 0.5908411 0.5875457 0.5736726
```

Two clusters have the highest silhouette width. Which faults are in
these clusters?

``` r

fault_cl <- sph_cluster(simongomez, k = 2)
table(sense = Fault_sense(simongomez), cluster = fault_cl$cluster)
#>                    cluster
#> sense                1  2
#>   Sinistral         54  0
#>   Normal-sinistral   1  0
#>   Normal             4  2
#>   Normal-dextral     0  6
#>   Dextral            0 13
#>   Reverse-dextral    0  0
#>   Reverse            0  0
#>   Reverse-sinistral  0  0
```

The first cluster contains the sinistral, and the second the dextral
faults, although we did not use the names of the fault types. The
geodesic mean gives a typical fault for each cluster:

``` r

set_1 <- simongomez[fault_cl$cluster == 1, ]
set_2 <- simongomez[fault_cl$cluster == 2, ]

mean_1 <- geodesic_mean(set_1)
mean_2 <- geodesic_mean(set_2)
rbind(mean_1, mean_2)
#> Fault object (n = 2):
#>      dip_direction      dip   azimuth    plunge sense
#> [1,]      286.3960 84.11046  15.64195  7.270663    -1
#> [2,]      253.2899 80.50244 341.20261 12.282199     1
```

Compare the angle between the mean pole and the mean slip of the second
cluster, for separate means and for the mean of the faults:

``` r

c(
  separate = angle(projected_mean(Plane(set_2)), projected_mean(Line(set_2))),
  fault = angle(Plane(mean_2), Line(mean_2))
)
#> separate    fault 
#> 84.33009 90.00000
```

``` r

par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
stereoplot()
stereo_pair(set_1, col = "grey80", cex = .5, lwd = .5)
stereo_pair(mean_1, col = "#1D1147FF", lwd = 2, cex = 1.5)
title(main = "Cluster 1")

stereoplot()
stereo_pair(set_2, col = "grey80", cex = .5, lwd = .5)
stereo_pair(mean_2, col = "#B63679FF", lwd = 2, cex = 1.5)
title(main = "Cluster 2")
```

![Equal-area projections of the sinistral and dextral fault clusters
with their mean faults](statistics_files/figure-html/ex3_plot-1.png)

## See Also

- [Regression on the
  Sphere](https://tobiste.github.io/structr/articles/regression.md):
  best-fit great and small circles
- [Faults and
  Paleostress](https://tobiste.github.io/structr/articles/paleostress.md):
  stress inversion and its confidence regions

[^1]: Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory
    of directional statistics, 1975-1988. International Statistical
    Review, 57(3), 261–294, p. 265. <https://doi.org/10.2307/1403799>

[^2]: Davis, J. R., & Titus, S. J. (2017). Modern methods of analysis
    for three-dimensional orientational data. Journal of Structural
    Geology, 96, 65–89, pp. 74–75.
    <https://doi.org/10.1016/j.jsg.2017.01.002>

[^3]: Mardia, K. V., & Jupp, P. E. (2000). Directional Statistics.
    Chichester, UK: Wiley. <https://doi.org/10.1002/9780470316979>

[^4]: Bachmann, F., Hielscher, R., Jupp, P. E., Pantleon, W., Schaeben,
    H., & Wegert, E. (2010). Inferential statistics of electron
    backscatter diffraction data from within individual crystalline
    grains. Journal of Applied Crystallography, 43(6), 1338–1355,
    pp. 1339–1340. <https://doi.org/10.1107/S002188981003027X>

[^5]: Davis & Titus (2017), p. 74.

[^6]: Scheidegger, A. E. (1964). The tectonic stress and tectonic motion
    direction in Europe and Western Asia as calculated from earthquake
    fault plane solutions. Bulletin of the Seismological Society of
    America, 54(5A), 1519–1528. <https://doi.org/10.1785/BSSA05405A1519>

[^7]: Vollmer, F. W. (1990). An application of eigenvalue methods to
    structural domain analysis. Geological Society of America Bulletin,
    102(6), 786–791.

[^8]: Davis & Titus (2017), pp. 75–76.

[^9]: For example Jupp & Mardia (1989), eq. 2.8, p. 265.

[^10]: Jupp & Mardia (1989), p. 269.

[^11]: Data set B2 in Fisher, N. I., Lewis, T., & Embleton, B. J. J.
    (1987). Statistical Analysis of Spherical Data. Cambridge University
    Press. <https://doi.org/10.1017/CBO9780511623059>

[^12]: Kent, J. T. (1982). The Fisher-Bingham distribution on the
    sphere. Journal of the Royal Statistical Society B, 44(1), 71–80,
    p. 76. <https://www.jstor.org/stable/2984712>

[^13]: Davis & Titus (2017), pp. 78–79.

[^14]: Davis & Titus (2017), p. 79, tested this for rotations.

[^15]: Wellner, J. A. (1979). Permutation Tests for Directional Data.
    The Annals of Statistics, 7(5), 929–943.
    <https://doi.org/10.1214/aos/1176344779>

[^16]: Davis & Titus (2017), p. 79.

[^17]: Davis & Titus (2017), pp. 65–68.
