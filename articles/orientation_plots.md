# Orientation Plots

This tutorial shows how to create various orientation plots using the
{structr} package, including stereographic and equal-area projections,
fabric plots, density plots, and fault plots. The [last
section](#which-plot-for-which-question) helps you to choose among them.

``` r

library(structr)
```

Import and convert to spherical objects:

``` r

data(example_planes_df)
data(example_lines_df)

planes <- Plane(example_planes_df$dipdir, example_planes_df$dip)
lines <- Line(example_lines_df$trend, example_lines_df$plunge)
```

## Equal-area projection

Lambert equal area, lower hemisphere projection is the default plotting
setting.

``` r

stereoplot(guides = TRUE)
points(lines, col = "#B63679", pch = 19, cex = .5)
points(planes, col = "#000004", pch = 1, cex = .5)

legend("topright", legend = c("Lines", "Planes"), col = c("#B63679", "#000004"), pch = c(19, 1), cex = 1)
title(main = "Example data", sub = "Lambert equal area, lower hemisphere projection")
```

![Diagram showing the equal-area Lambert projection of some example
data](orientation_plots_files/figure-html/stereo_earea-1.png)

> **Tip**
>
> Points can be added using the
> [`points()`](https://rdrr.io/r/graphics/points.html) function.

## Stereographic projection

To change to equal angle stereographic, upper hemisphere projection,
just set the `earea` argument to `FALSE`, and the `upper.hem` argument
to `TRUE`:

``` r

stereoplot(earea = FALSE, guides = TRUE)
points(lines, col = "#B63679", pch = 19, cex = .5, earea = FALSE, upper.hem = TRUE)
points(planes, col = "#000004", pch = 1, cex = .5, earea = FALSE, upper.hem = TRUE)

legend("topright", legend = c("Lines", "Planes"), col = c("#B63679", "#000004"), pch = c(19, 1), cex = 1)
title(main = "Example data", sub = "Equal angle stereographic, upper hemisphere projection")
```

![Diagram showing the equal-angle stereographic projection of some
example data](orientation_plots_files/figure-html/stereo_eangle-1.png)

> **Tip**
>
> Global plotting settings can be defined using
> [`options()`](https://rdrr.io/r/base/options.html). This is useful
> when you want to create several plots using the same plotting
> parameters. For example, to turn off guides:

``` r

options(structr.guides = FALSE)
```

### Which projection?

No projection of a sphere keeps both areas and shapes. The small circles
below all have a radius of 10°:

``` r

centers <- Line(c(0, rep(c(0, 90, 180, 270), times = 2)), c(90, rep(c(55, 20), each = 4)))

par(mfrow = c(1, 2), mar = c(2, 1, 3, 1))
for (earea in c(TRUE, FALSE)) {
  stereoplot(earea = earea, guides = TRUE)
  lines(centers, ang = 10, earea = earea, col = "#B6367980", border = "#B63679", fill = TRUE)
  title(main = if (earea) "Equal area" else "Equal angle")
}
```

![Small circles with a radius of 10 degrees in the equal-area
projection, where they become ellipses of the same area, and in the
equal-angle projection, where they stay circles but grow towards the
edge](orientation_plots_files/figure-html/projections-1.png)

- The **equal-area** projection keeps the areas. Use it whenever the
  *density* of the points matters, i.e. for fabrics and contours.
- The **equal-angle** projection keeps the angles, so circles stay
  circles. Use it for geometric constructions. Points near the edge look
  sparser than they are.

> **Important**
>
> [`contour()`](https://tobiste.github.io/structr/reference/stereo_contour.md),
> [`contourf()`](https://tobiste.github.io/structr/reference/stereo_contour.md),
> and
> [`image()`](https://tobiste.github.io/structr/reference/stereo_contour.md)
> always use the equal-area projection. Do not add them to an
> equal-angle plot.

### Customize the net

Ticks, labels, and the spacing of the grid are arguments of
[`stereoplot()`](https://tobiste.github.io/structr/reference/stereoplot.md).
[`rotate_stereogrid()`](https://tobiste.github.io/structr/reference/rotate_stereogrid.md)
centers the grid on any vector, for example on a fold axis. Then, the
angles to this vector can be read from the grid:

``` r

par(mfrow = c(1, 2), mar = c(2, 1, 3, 1))
stereoplot(guides = TRUE, d = 15, ticks = 30, labels = TRUE, origin.text = "")
points(lines, col = "#B63679", pch = 19, cex = .5)

stereoplot()
rotate_stereogrid(sph_mean(lines), d = 10, col = "grey80")
points(lines, col = "#B63679", pch = 19, cex = .5)
title(main = "Grid around the mean")
```

![Two equal-area nets: one with azimuth labels every 30 degrees, and one
whose grid is centered on the mean of the example
lines](orientation_plots_files/figure-html/net-1.png)

### Great and small circles

Great and small circles can be added using the
[`lines()`](https://tobiste.github.io/structr/reference/lines.md)
function.

Adding great circles for the first 10 vectors in planes:

``` r

stereoplot()
lines(planes[1:10, ], col = "lightgrey", lty = 1)
points(planes[1:10, ], col = "#000004", pch = 1, cex = .5)
```

![Diagram showing great
circles](orientation_plots_files/figure-html/stereo_greatcircle-1.png)

To plot a small circle with, e.g., a 10° radius, you need to specify the
`ang` argument in
[`lines()`](https://tobiste.github.io/structr/reference/lines.md):

``` r

stereoplot()
lines(lines[1:5, ], ang = 10, col = "#B6367980", border = "#B63679", fill = TRUE)
points(lines[1:5, ], col = "#B63679", pch = 19, cex = .5)
```

![Diagram showing small
circles](orientation_plots_files/figure-html/stereo_smallcircle-1.png)

### Lines and rays

A `"Line"` is an axis without a direction, and hence always has a point
in the lower hemisphere. A `"Ray"` has a direction, such as the slip of
a fault or a paleomagnetic vector, and can point upwards.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows rays that
leave through the other hemisphere as open symbols:

``` r

data(simongomez)
slip <- Ray(simongomez)

par(mfrow = c(1, 2), mar = c(2, 1, 3, 1))
plot(slip, col = "#B63679", cex = .8)
title(main = "Lower hemisphere")
plot(slip, col = "#B63679", cex = .8, upper.hem = TRUE)
title(main = "Upper hemisphere")
```

![The slip directions of an example fault dataset in the lower and the
upper hemisphere. Filled points lie in the plotted hemisphere, open
points in the opposite
one.](orientation_plots_files/figure-html/rays-1.png)

## Pair Objects (Linear Element on a Plane)

**Pair** objects contain plane and line measurements, such as stretching
lineations on foliation planes, or intersection lineations on bedding
planes etc.

``` r

data(strabo_prj)
my_pairs <- structr::Pair(strabo_prj$planar, strabo_prj$linear)

spot_cols <- assign_col_d(strabo_prj$data$spot_id)

plot(my_pairs, col = spot_cols)
title("Pairs")
```

![Diagram showing plane-line pairs from a StraboSpot project, colored by
spot](orientation_plots_files/figure-html/pair-1.png)

### Dip-Pitch-Plunge Ternary diagram

The *Dip-Pitch-Plunge Diagram* is a ternary fabric orientation diagram
after Balé and Brun (1989)[^1] using the pitch and plunge of stretching
lineation (X) and the dip of the foliation plane (XY). This can be used
to show three-dimensional geometries of fabrics (useful for
transpression).

``` r

balebrun_plot(my_pairs, col = spot_cols, pch = 16)
```

![Ternary dip-pitch-plunge diagram of the plane-line pairs after Balé
and Brun 1989](orientation_plots_files/figure-html/bale-1.png)

## Fabric plots

The **Eigenvalues** of the orientation tensor describe the shape of the
distribution of these vectors, that is how clustered, cylindrical or
random these vectors are distributed.

A Fabric plot visualizes the shape of the distribution by plotting the
eigenvalues of the orientation tensor. Three different diagrams are
provided by {structr}, namely the triangular *Vollmer plot*[^2], the
logarithmic biplot (*Woodcock plot*)[^3], and the Lode parameter vs.
natural octahedral strain diagram (*Hsu plot*)[^4].

### Vollmer plot

[`vollmer_plot()`](https://tobiste.github.io/structr/reference/vollmer-plot.md)
creates a triangular plot showing the shape of the orientation
distribution (after Vollmer, 1990).

``` r

vollmer_plot(planes, col = "#000004", pch = 1, cex = 2, guides = TRUE)
vollmer_plot(lines, add = TRUE, col = "#B63679", pch = 19, cex = 2)
legend("topright", legend = c("Lines", "Planes"), col = c("#B63679", "#000004"), pch = c(19, 1), cex = 1)
```

![Diagram showing eigen-vector analysis of some example data plotted in
a triangular plot after Vollmer
1990](orientation_plots_files/figure-html/vollmer-1.png)

### Woodcock plot

[`woodcock_plot()`](https://tobiste.github.io/structr/reference/woodcock_plot.md)
creates a logarithmic biplot showing the shape of the orientation
distribution (after Woodcock, 1977).

``` r

woodcock_plot(planes, col = "#000004", pch = 1, cex = 2, guides = TRUE)
woodcock_plot(lines, add = TRUE, col = "#B63679", pch = 19, cex = 2)
legend("topright", legend = c("Lines", "Planes"), col = c("#B63679", "#000004"), pch = c(19, 1), cex = 1)
```

![Diagram showing eigen-vector analysis of some example data plotted in
a logarithmic biplot after Woodcock
1977](orientation_plots_files/figure-html/woodcock-1.png)

### Hsu plot

[`hsu_plot()`](https://tobiste.github.io/structr/reference/hsu_plot.md)
creates a Lode parameter[^5] vs. natural octahedral strain[^6] diagram
showing the shape of the orientation distribution (after Hsu, 1966).

``` r

hsu_plot(planes, col = "#000004", pch = 1, cex = 2, guides = TRUE)
hsu_plot(lines, add = TRUE, col = "#B63679", pch = 19, cex = 2)
legend("topright", legend = c("Lines", "Planes"), col = c("#B63679", "#000004"), pch = c(19, 1), cex = 1)
```

![Diagram showing eigen-vector analysis of some example data plotted in
a Hsu plot](orientation_plots_files/figure-html/hsu-1.png)

### How certain is the fabric shape?

A single point in a fabric plot hides how much the shape depends on the
sample. To see this, resample the data with replacement (bootstrap) and
plot the fabric of each sample:

``` r

boot_fabric <- function(x, n_iter = 300) {
  t(replicate(n_iter, {
    i <- sample(nrow(x), replace = TRUE)
    vollmer(x[i, ])[c("P", "G", "R")]
  }))
}

vollmer_plot(boot_fabric(planes), col = "#00000433", pch = 16, cex = .6, guides = TRUE)
vollmer_plot(boot_fabric(lines), add = TRUE, col = "#B6367933", pch = 16, cex = .6)
vollmer_plot(planes, add = TRUE, col = "#000004", pch = 1, cex = 2, lwd = 2)
vollmer_plot(lines, add = TRUE, col = "#B63679", pch = 1, cex = 2, lwd = 2)
legend("topright", legend = c("Lines", "Planes"), col = c("#B63679", "#000004"), pch = 16)
```

![Vollmer diagram with clouds of 300 bootstrapped fabrics for the lines
and for the planes. The two clouds do not
overlap.](orientation_plots_files/figure-html/fabric_boot-1.png)

The two clouds do not overlap, so the lines and the planes clearly have
different fabrics. The same trick works for the other diagrams.

> **Tip**
>
> The fabric diagrams also work for strain ellipsoids. For these, there
> is also the Flinn diagram
> ([`flinn_plot()`](https://tobiste.github.io/structr/reference/flinn_plot.md)),
> see
> [`vignette("strain")`](https://tobiste.github.io/structr/articles/strain.md).

## Density plots

Density contours can be added to an existing projection plot using the
`contour` functions. By default, the density is estimated with a von
Mises-Fisher kernel, whose bandwidth is chosen from the data. The units
are multiples of the uniform density. The counting method of
**Kamb**[^7] and others are also available, see
[below](#density-methods). Weighted densities can be controlled by the
`weights` argument and are useful when the orientation measurements have
different accuracies.

``` r

example_planes_df$quality <- ifelse(is.na(example_planes_df$quality), 6, example_planes_df$quality) # replacing NA values with 6
plane_weightings <- 6 / example_planes_df$quality

stereoplot()
points(planes, col = "grey", pch = 16, cex = .5)
contour(planes, add = TRUE, density.params = list(weights = plane_weightings))
```

![Diagram showing the density distribution of some example data plotted
in an equal-area
projection](orientation_plots_files/figure-html/dens_contour-1.png)

[`contour()`](https://tobiste.github.io/structr/reference/stereo_contour.md)
adds contour lines, while
[`contourf()`](https://tobiste.github.io/structr/reference/stereo_contour.md)
adds filled contours and
[`image()`](https://tobiste.github.io/structr/reference/stereo_contour.md)
adds a density image (i.e. a dense grid of colored rectangles). See
[`?contour`](https://tobiste.github.io/structr/reference/stereo_contour.md),
[`?contourf`](https://tobiste.github.io/structr/reference/stereo_contour.md),
and
[`?image`](https://tobiste.github.io/structr/reference/stereo_contour.md)
for more information.

``` r

stereoplot()
points(planes, col = "grey", pch = 16, cex = .5)
contourf(planes, add = TRUE, density.params = list(weights = plane_weightings))
```

![Diagram showing the filled density distribution of some example data
plotted in an equal-area
projection](orientation_plots_files/figure-html/dens_filled-1.png)

### Comparison of the density methods

There are two families of methods:

- **Counting methods** count the measurements around each grid point. In
  the *Schmidt* method, the counting circle has a fixed size of 1% of
  the hemisphere. In the *Kamb* method, the size depends on the number
  of measurements $`n`$ and on a smoothing factor $`k`$ (`sigma`, 3 by
  default): the expected count of a uniform distribution is $`k`$ times
  its standard deviation[^8]. Measurements near the center of the circle
  can get a higher weight, which gives smoother contours[^9].
- **Kernel density estimates** put a small probability distribution (the
  kernel) on each measurement and average them. The usual kernel on the
  sphere is the von Mises-Fisher distribution[^10]. {structr} also has
  the de la Vallée Poussin kernel[^11].

| Method | `density.params = list(...)` | Smoothing | Density of a uniform distribution |
|----|----|----|----|
| Schmidt, 1% circle | `FUN = schmidt_count` | fixed | 1 |
| Kamb, all counts equal | `FUN = kamb_count` | `sigma` | `sigma` |
| Kamb, linear weights | `FUN = linear_inverse_kamb` | `sigma` | `sigma` |
| Kamb, squared weights | `FUN = square_inverse_kamb` | `sigma` | `sigma` |
| Kamb, exponential weights | `FUN = exponential_kamb` | `sigma` | `sigma` |
| von Mises-Fisher kernel (the default) | `kernel = "vmf"` | `vmf_hw` | 1 |
| de la Vallée Poussin kernel | `kernel = "poussin"` | `halfwidth` | 1 |

The counting methods are used as soon as `FUN` or `sigma` is given.

The **units differ**: Kamb densities are in standard deviations, the
others are multiples of the uniform density. The same number therefore
does not mean the same density. To compare the methods, divide the Kamb
densities by `sigma`. Then, 1 is the density of a uniform distribution
for all methods.

#### Weight of a measurement

What distinguishes the methods is how the weight of a measurement
decreases with its angular distance from the grid point:

``` r

counting <- list(
  "Schmidt (1% circle)" = schmidt_count,
  "Kamb, equal" = kamb_count,
  "Kamb, linear" = linear_inverse_kamb,
  "Kamb, squared" = square_inverse_kamb,
  "Kamb, exponential" = exponential_kamb
)
counting_cols <- c("grey50", viridis::magma(4, end = .8))

distance <- seq(0, 50, by = .1)
plot(range(distance), c(0, 1),
  type = "n", las = 1,
  xlab = "Angular distance (degrees)", ylab = "Relative weight",
  main = paste("n =", nrow(planes), "and sigma = 3")
)
for (i in seq_along(counting)) {
  w <- counting[[i]](cos(distance * pi / 180), sigma = 3, n = nrow(planes))$count
  lines(distance, w / max(w), col = counting_cols[i], lwd = 2, lty = if (i == 1) 2 else 1)
}
legend("topright", legend = names(counting), col = counting_cols, lwd = 2, lty = c(2, 1, 1, 1, 1), bty = "n")
```

![Line plot of the relative weight against the angular distance. The
weight of the Schmidt and the simple Kamb method drops abruptly from 1
to 0 at 8 and 17 degrees. The other Kamb methods decrease
gradually.](orientation_plots_files/figure-html/dens_weights-1.png)

The abrupt edge of the two simple counting circles makes the contours
jagged. The exponential weights are equivalent to a von Mises-Fisher
kernel whose bandwidth follows from $`n`$ and `sigma`.

#### The same data with each method

First, we calculate the densities in multiples of the uniform density:

``` r

sigma <- 3
methods <- c(
  lapply(counting, function(f) list(FUN = f, sigma = sigma)),
  list("de la Vallée Poussin kernel" = list(kernel = "poussin"))
)

densities <- lapply(methods, function(p) {
  d <- do.call(density, c(list(x = planes), p))
  is_kamb <- !is.null(p$FUN) && !identical(p$FUN, schmidt_count)
  if (is_kamb) d$density <- d$density / sigma
  d
})
```

Then, we plot all of them with the same contour levels. White areas are
less dense than a uniform distribution:

``` r

dens_levels <- c(1, 1.5, 2, 3, 4, 5, 6, 1000)
dens_cols <- viridis::viridis(length(dens_levels) - 1, direction = -1)
dens_labels <- c("1–1.5", "1.5–2", "2–3", "3–4", "4–5", "5–6", "> 6")

plot_density <- function(d, main, x = planes) {
  contourf(d, levels = dens_levels, col = dens_cols)
  points(x, pch = 16, cex = .3)
  title(main = main)
}
density_key <- function() {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center",
    legend = dens_labels, fill = dens_cols, horiz = TRUE, bty = "n",
    title = "Multiples of the uniform density"
  )
}

layout(rbind(matrix(1:6, 2, byrow = TRUE), 7), heights = c(1, 1, .25))
par(mar = c(1, 1, 3, 1))
for (i in names(densities)) plot_density(densities[[i]], main = i)
density_key()
```

![Six equal-area projections of the same poles to planes, one for each
density method, with the same colors. All show two maxima along a
girdle. The Schmidt method is patchy, the simple Kamb method is jagged,
and the other four are smooth and
similar.](orientation_plots_files/figure-html/dens_compare-1.png)

|                             | Mean | Maximum | Empty area (%) |
|:----------------------------|-----:|--------:|---------------:|
| Schmidt (1% circle)         |    1 |     9.0 |             51 |
| Kamb, equal                 |    1 |     6.0 |             23 |
| Kamb, linear                |    1 |     5.7 |             19 |
| Kamb, squared               |    1 |     5.7 |             17 |
| Kamb, exponential           |    1 |     5.6 |             12 |
| de la Vallée Poussin kernel |    1 |     5.9 |             15 |

Densities in multiples of the uniform density. {.table .caption-top}

- The mean is 1 for each method, which confirms that the scales are the
  same.
- All methods find the two maxima along the girdle. This is a feature of
  the data, and not of the method.
- The *Schmidt* method has the highest maximum and the most empty areas.
  Its circle is too small for this number of measurements, and does not
  adapt to it.
- The weighted Kamb methods and the kernel are hard to tell apart. The
  choice of the kernel matters little, but the **amount of smoothing**
  matters a lot, as the next section shows.

> **Note**
>
> Report the method, the smoothing, the number of measurements, and the
> units of the contours in the figure caption. Otherwise, the contours
> cannot be compared with those of other studies.

#### Smoothing

The smoothing is set by `sigma` for the Kamb methods, and by the
`halfwidth` for the de la Vallée Poussin kernel, which is the full width
of the kernel at half of its maximum[^12]:

``` r

layout(rbind(matrix(1:6, 2, byrow = TRUE), 7), heights = c(1, 1, .25))
par(mar = c(1, 1, 3, 1))
for (k in c(1, 3, 9)) {
  d <- density(planes, sigma = k)
  d$density <- d$density / k
  plot_density(d, main = paste("Kamb, sigma =", k))
}
for (b in c(8, 20, 60)) {
  d <- density(planes, kernel = "poussin", halfwidth = b)
  plot_density(d, main = paste0("Poussin, halfwidth = ", b, "°"))
}
density_key()
```

![Six equal-area projections of the same poles to planes. From left to
right, the smoothing increases, for the Kamb method in the upper row and
for the de la Vallée Poussin kernel in the lower row. Little smoothing
gives many small maxima, and strong smoothing merges them into
one.](orientation_plots_files/figure-html/dens_smoothing-1.png)

With too little smoothing (left), we see the noise of the individual
measurements. With too much (right), the two limbs merge into one
maximum across the edge of the net. The data can also choose the
halfwidth, either by cross-validation (`"cross"`, the default), or with
a rule of thumb (`"rot"`):

``` r

sapply(c("cross", "rot"), function(m) {
  c(
    lines = density(lines, kernel = "poussin", vmf_optimal = m)$halfwidth,
    planes = density(planes, kernel = "poussin", vmf_optimal = m)$halfwidth
  )
})
#>           cross      rot
#> lines  18.29611 15.79840
#> planes 17.97894 28.02995
```

The rule of thumb assumes a single cluster. Both methods are close for
the lines, but the rule of thumb smooths the two limbs of the planes
much more than the cross-validation.

### Is a maximum real?

Even random orientations have maxima. To find out which density can be
reached by chance, we simulate uniform datasets of the same size and
keep the highest density of each:

``` r

max_density <- function(x) max(density(x, n = 64, sigma = 3)$density, na.rm = TRUE) / 3

random_max <- replicate(200, max_density(runif.spherical(nrow(planes), "Plane")))
threshold <- unname(quantile(random_max, .95))
threshold
#> [1] 2.519563
```

Only 5% of the random datasets reach this density anywhere (in multiples
of the uniform density). It is drawn as a thick red line:

``` r

random_planes <- runif.spherical(nrow(planes), "Plane")

layout(rbind(1:2, 3), heights = c(1, .25))
par(mar = c(1, 1, 3, 1))
for (x in list(planes, random_planes)) {
  d <- density(x, sigma = 3)
  d$density <- d$density / 3
  plot_density(d, main = if (identical(x, planes)) "Example planes" else "Random planes", x = x)
  contour(d, add = TRUE, levels = threshold, col = "red", lwd = 3, drawlabels = FALSE)
}
density_key()
```

![Equal-area projections of the planes and of a random dataset of the
same size, with the same colors. The random dataset has several weak
maxima, but only the maxima of the planes are above the
threshold.](orientation_plots_files/figure-html/dens_noise_plot-1.png)

See
[`vignette("statistics")`](https://tobiste.github.io/structr/articles/statistics.md)
for formal tests of uniformity.

### Contours that enclose a share of the data

Density values are hard to explain to readers. “Half of the distribution
lies inside this line” is easier. In the equal-area projection, all grid
cells have the same area. The level is thus found by adding up the
cells, starting with the densest one:

``` r

share_levels <- function(d, share) {
  z <- sort(d$density, decreasing = TRUE) # removes the NA outside the net
  vapply(share, function(p) z[which(cumsum(z) >= p * sum(z))[1]], numeric(1))
}

par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
for (x in list(lines, planes)) {
  d <- density(x, kernel = "poussin")
  stereoplot(title = if (is.Line(x)) "Lines" else "Poles to planes")
  points(x, col = "grey60", pch = 16, cex = .5)
  contour(d,
    add = TRUE, levels = share_levels(d, c(.9, .5)), labels = c("90%", "50%"),
    col = c("#FB8861", "#B63679"), lwd = 2
  )
}
```

![Equal-area projections of the lines and the poles to planes with the
contours that enclose 50 and 90 percent of the estimated
density](orientation_plots_files/figure-html/dens_hdr-1.png)

> **Note**
>
> These contours describe the spread of the *data*. They are not
> confidence regions of the mean, which are much smaller (see
> [`stereo_confidence()`](https://tobiste.github.io/structr/reference/stereo_confidence.md)).

### What do the weights change?

Densities from the same grid can be subtracted. This shows where the
quality of the measurements changes the picture. Use the same
`halfwidth` for both:

``` r

unweighted <- density(planes, kernel = "poussin", halfwidth = 25)
weighted <- density(planes, kernel = "poussin", halfwidth = 25, weights = plane_weightings)

difference <- weighted
difference$density <- weighted$density - unweighted$density
diff_levels <- seq(-1.05, 1.05, by = .1) * max(abs(difference$density), na.rm = TRUE)

layout(rbind(1:3, c(4, 4, 5)), heights = c(1, .3))
par(mar = c(1, 1, 3, 1))
plot_density(unweighted, main = "Unweighted")
plot_density(weighted, main = "Weighted")
image(difference, levels = diff_levels, col = hcl.colors(length(diff_levels) - 1, "Blue-Red 3"))
title(main = "Weighted - unweighted")
density_key()
plot.new()
legend("center",
  legend = c("lower", "equal", "higher"), fill = hcl.colors(3, "Blue-Red 3"),
  horiz = TRUE, bty = "n", title = "Weighted density is"
)
```

![Equal-area projections of the unweighted density, the weighted
density, and their difference in a diverging blue-red color
scale](orientation_plots_files/figure-html/dens_difference-1.png)

The good measurements are concentrated in the NNW maximum, which becomes
stronger, while the SSE maximum becomes weaker.

### Densities of directed data

For `"Line"` and `"Plane"` objects, a measurement counts at both ends of
the axis. `"Ray"` objects are directed, and the two hemispheres have
different densities. Set `axial = TRUE` to ignore the direction. For the
slip directions of the faults from above:

``` r

ray_params <- list(kernel = "poussin", halfwidth = 30)
ray_density <- list(
  "Rays, lower hemisphere" = do.call(density, c(list(slip), ray_params)),
  "Rays, upper hemisphere" = do.call(density, c(list(slip, upper.hem = TRUE), ray_params)),
  "Axes (axial = TRUE)" = do.call(density, c(list(slip, axial = TRUE), ray_params))
)

layout(rbind(1:3, 4), heights = c(1, .3))
par(mar = c(1, 1, 3, 1))
for (i in names(ray_density)) {
  contourf(ray_density[[i]], levels = dens_levels, col = dens_cols)
  title(main = i)
}
density_key()
```

![Densities of the fault slip directions in the lower hemisphere, in the
upper hemisphere, and as axes without
direction](orientation_plots_files/figure-html/dens_rays-1.png)

### Find the maxima

[`sph_cluster_modes()`](https://tobiste.github.io/structr/reference/sph_cluster_modes.md)
lets each measurement climb uphill to the nearest maximum of the
density[^13]. This gives the orientation of each maximum, the
measurements that belong to it, and the density at each measurement. The
latter is a simple alternative to contours:

``` r

modes <- sph_cluster_modes(planes)

par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
by_density <- order(modes$density) # the densest points on top
stereoplot(title = "Colored by density")
points(planes[by_density, ], col = assign_col(modes$density[by_density]), pch = 16)

stereoplot(title = "Colored by maximum")
points(planes, col = assign_col_d(modes$cluster), pch = 16, cex = .7)
points(modes$centers, pch = 21, bg = "white", cex = 2.5)
text(modes$centers, labels = seq_along(modes$size), cex = .8, font = 2)
```

![Equal-area projections of the poles to planes, on the left colored by
the density, on the right colored by the maximum they belong to. The
maxima are marked by
numbers.](orientation_plots_files/figure-html/dens_modes-1.png)

``` r

data.frame(round(unclass(modes$centers)), n = modes$size, density = round(modes$centers_density, 1))
#>   dip_direction dip   n density
#> 1           346  62 152     4.7
#> 2           149  52  47     3.0
#> 3            78  88   1     0.1
```

The first two maxima are the two limbs. The third one is a single
outlier: its density is below 1, i.e. lower than in a uniform
distribution. Compare the density with the `threshold` from above before
you interpret a maximum.

## Synopsis

Let’s create a publication ready synoptical plot for the line and plane
orientation data, showing the density distribution, eigenvectors/mean
values, and fabric strength.

``` r

# Minimum eigenvector of plane's orientation tensor:
planes_eigen <- ot_eigen(planes)$vectors
planes_eigen3 <- planes_eigen[3, ]

# Mean and SD of lines
lines_mean <- sph_mean(lines)
lines_sd <- sph_sd(lines)

# Fabric strength
fabric_p <- vollmer(planes)["D"]
fabric_l <- vollmer(lines)["D"]
```

The final plot:

``` r

# two plots side by side
par(mfrow = c(1, 2))

# Planes
stereoplot()
points(planes, col = "grey", pch = 16, cex = .5)
contour(planes, add = TRUE, density.params = list(weights = plane_weightings))
points(planes_eigen3, col = "black", pch = 16)
lines(planes_eigen3, col = "black", pch = 16)
title(
  main = "Planes",
  sub = paste0(
    "N: ", nrow(planes), " | Fabric strength: ", round(fabric_p, 2),
    "\nLambert equal area, lower hemisphere projection"
  )
)

# Lines
stereoplot()
points(lines, col = "grey", pch = 16, cex = .5)
contour(lines, add = TRUE)
points(lines_mean, col = "black", pch = 16)
lines(lines_mean, ang = lines_sd, col = "black")
title(
  main = "Lines",
  sub = paste0(
    "N: ", nrow(lines), " | Fabric strength: ", round(fabric_l, 2),
    "\nLambert equal area, lower hemisphere projection"
  )
)
```

![Diagram showing the density distribution, eigenvectors and mean
values](orientation_plots_files/figure-html/synops-1.png)

## Fault plots

Fault objects consist of planes (fault plane), lines (e.g. striae), and
the sense of movement. There are two ways how these combined features
can be visualized, namely the Angelier and the Hoeppener plot.

### Angelier plot

The **Angelier plot** shows all planes as *great circles* and lineations
as points (after Angelier, 1984)[^14]. Fault striae are plotted as
vectors on top of the lineation pointing in the movement direction of
the hanging wall. Easy to read in case of homogeneous or small datasets.

``` r

f <- Fault(
  c("a" = 120, "b" = 125, "c" = 100),
  c(60, 62, 50),
  c(110, 25, 30),
  c(58, 9, 23),
  c(1, -1, 1)
)

stereoplot(title = "Angelier plot")
angelier(f, col = viridis::magma(nrow(f), end = .9))
```

![Diagram showing example fault data plotted in an equal-area
projection](orientation_plots_files/figure-html/faults1-1.png)

### Hoeppener plot

The **Hoeppener plot** shows all planes as *poles* while lineations are
not shown (after Hoeppener, 1955)[^15]. Instead, fault striae are
plotted as vectors on top of poles pointing in the movement direction of
the hanging wall. Useful in case of large or heterogeneous datasets.

``` r

stereoplot(title = "Hoeppener plot")
hoeppener(f, col = viridis::magma(nrow(f), end = .9), points = FALSE)
```

![Diagram showing example fault data plotted in an equal-area
projection](orientation_plots_files/figure-html/faults2-1.png)

The `points` argument disables plotting the points at the start of the
arrows.

> **Note**
>
> [`fault_plot()`](https://tobiste.github.io/structr/reference/fault-plot.md)
> is a wrapper function that allows to switch between Angelier and
> Hoeppener plot using the `type` argument. See
> [`?fault_plot`](https://tobiste.github.io/structr/reference/fault-plot.md)
> for details.

### Large fault datasets

With 80 faults, the great circles of the Angelier plot hide each other,
while the Hoeppener plot stays readable. Here, the faults are colored by
the plunge of their slip: low for strike-slip, and high for dip-slip
faults:

``` r

plunge <- cut(Line(simongomez)[, "plunge"],
  breaks = c(0, 30, 60, 90), labels = c("0–30", "30–60", "60–90"), include.lowest = TRUE
)
plunge_key <- c("0–30" = "#000004", "30–60" = "#B63679", "60–90" = "#FB8861")
plunge_cols <- plunge_key[as.character(plunge)]

layout(rbind(1:2, 3), heights = c(1, .18))
par(mar = c(1, 1, 3, 1))
stereoplot(title = "Angelier plot")
angelier(simongomez, col = plunge_cols, cex = .6)
stereoplot(title = "Hoeppener plot")
hoeppener(simongomez, col = plunge_cols, points = FALSE)

par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", legend = names(plunge_key), fill = plunge_key, horiz = TRUE, bty = "n", title = "Plunge of the slip (degrees)")
```

![Angelier plot and Hoeppener plot of 80 faults, colored by the plunge
of the slip in three
classes](orientation_plots_files/figure-html/faults_large-1.png)

### Density of the P and T axes

A third option is to contour the axes of shortening (P) and extension
(T) of all faults. Clear and separate maxima indicate that the faults
have similar kinematics:

``` r

pt <- Fault_PT(simongomez)

layout(rbind(1:2, 3), heights = c(1, .18))
par(mar = c(1, 1, 3, 1))
for (i in c("p", "t")) {
  d <- density(pt[[i]], kernel = "poussin", halfwidth = 30)
  plot_density(d, main = paste(toupper(i), "axes"), x = pt[[i]])
}
density_key()
```

![Equal-area projections with the density of the P axes and of the T
axes of 80 faults](orientation_plots_files/figure-html/faults_pt-1.png)

Both the P and the T axes are mostly subhorizontal, as expected for
strike-slip faults. The P axes have more than one maximum, so the faults
may not belong to a single, homogeneous population.

[`vignette("paleostress")`](https://tobiste.github.io/structr/articles/paleostress.md)
shows how to calculate the stress from faults.

## Assign plotting parameters based on data

{structr} offers some convenience functions to help you map certain
plotting parameters such as color, size, and symbol based on vector
values:

- [`assign_col()`](https://tobiste.github.io/structr/reference/assign-color.md)
  for color

- [`assign_cex()`](https://tobiste.github.io/structr/reference/assign-cex.md)
  for marker size (character expansion)

- [`assign_pch()`](https://tobiste.github.io/structr/reference/assign-pch.md)
  for marker symbols (plotting character)

The following example assigns the `col` (color), the `cex` (size), and
the `pch` (symbol) based on three different properties:

``` r

# define three random properties
prop_continuous1 <- runif(nrow(planes))
prop_continuous2 <- runif(nrow(planes))
prop_discrete <- sort(letters[sample(1:3, size = nrow(planes), replace = TRUE)])

stereoplot()
points(planes,
  col = assign_col(prop_continuous1),
  cex = assign_cex(prop_continuous2, area = TRUE),
  pch = assign_pch(prop_discrete)
)

# Add legends
legend_cex(prop_continuous2, area = TRUE, title = "A continuous property", position = "bottomleft", cex = .8)
legend_pch(prop_discrete, title = "A discrete property", position = "topleft", cex = .8)
legend_col(pretty(prop_continuous1), title = "Another continuous property")
```

![Diagram showing planes with color, size and symbol mapped to three
properties](orientation_plots_files/figure-html/assign-1.png)

The legend for these plotting parameters can be created using the
`legend_*` functions.

The `assign_*` functions work on continuous values; for discrete values
use the `assign_*_d` variants, and for binned mapping use
`assign_*_binned`. See `?assign_cex()` for more information.

## Which plot for which question?

| Question | Plot |
|----|----|
| What do my data look like? | [`plot()`](https://rdrr.io/r/graphics/plot.default.html), [`points()`](https://rdrr.io/r/graphics/points.html), [`lines()`](https://tobiste.github.io/structr/reference/lines.md) |
| Where are the concentrations? | [`contour()`](https://tobiste.github.io/structr/reference/stereo_contour.md), [`contourf()`](https://tobiste.github.io/structr/reference/stereo_contour.md), [`image()`](https://tobiste.github.io/structr/reference/stereo_contour.md) |
| How many maxima are there, and where? | [`sph_cluster_modes()`](https://tobiste.github.io/structr/reference/sph_cluster_modes.md) |
| Cluster, girdle, or random? | [`vollmer_plot()`](https://tobiste.github.io/structr/reference/vollmer-plot.md), [`woodcock_plot()`](https://tobiste.github.io/structr/reference/woodcock_plot.md), [`hsu_plot()`](https://tobiste.github.io/structr/reference/hsu_plot.md) |
| How are lineation and foliation related? | [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a `"Pair"`, [`balebrun_plot()`](https://tobiste.github.io/structr/reference/balebrun_plot.md) |
| How did the faults move? | [`angelier()`](https://tobiste.github.io/structr/reference/fault-plot.md) (few faults), [`hoeppener()`](https://tobiste.github.io/structr/reference/fault-plot.md) (many faults) |
| How far are the data from the mean? | [`variance_plot()`](https://tobiste.github.io/structr/reference/variance_plot.md), see [`vignette("statistics")`](https://tobiste.github.io/structr/articles/statistics.md) |
| How certain is the mean? | [`stereo_confidence()`](https://tobiste.github.io/structr/reference/stereo_confidence.md), see [`vignette("statistics")`](https://tobiste.github.io/structr/articles/statistics.md) |
| Do my data follow a Fisher distribution? | [`qqplot()`](https://tobiste.github.io/structr/reference/qqplot.md), see [`vignette("statistics")`](https://tobiste.github.io/structr/articles/statistics.md) |
| How do orientations rotate during deformation? | [`stereo_path()`](https://tobiste.github.io/structr/reference/stereo_path.md), see [`vignette("deformation")`](https://tobiste.github.io/structr/articles/deformation.md) |

For the same plots with {ggplot2}, see
[`vignette("ggplot")`](https://tobiste.github.io/structr/articles/ggplot.md).

[^1]: Balé, P., & Brun, J.-P. (1989). Late Precambrian thrust and wrench
    zones in northern Brittany (France). Journal of Structural Geology,
    11(4), 391–405. <https://doi.org/10.1016/0191-8141(89)90017-5>

[^2]: Vollmer, F. W. (1990). An application of eigenvalue methods to
    structural domain analysis. Geological Society of America Bulletin,
    102, 786–791.

[^3]: Woodcock, N. H. (1977). Specification of fabric shapes using an
    eigenvalue method. Geological Society of America Bulletin, 88,
    1231–1236.

[^4]: Hsu, T. C. (1966). The characteristics of coaxial and non-coaxial
    strain paths. Journal of Strain Analysis, 1(3), 216–222.
    <https://doi.org/10.1243/03093247V013216>

[^5]: Lode, W. (1926). Versuche über den Einfluß der mittleren
    Hauptspannung auf das Fließen der Metalle Eisen, Kupfer und Nickel.
    Zeitschrift für Physik, 36(11–12), 913–939.
    <https://doi.org/10.1007/BF01400222>

[^6]: Nádai, A. (1950). Theory of flow and fracture of solids.
    McGraw-Hill.

[^7]: Kamb, W. B. (1959). Ice Petrofabric Observations from Blue
    Glacier, Washington, in Relation to Theory and Experiment. Journal
    of Geophysical Research, 64(11), 1891–1909.
    <https://doi.org/10.1029/JZ064i011p01891>

[^8]: Kamb (1959). See also Davis, J. R., & Titus, S. J. (2017). Modern
    methods of analysis for three-dimensional orientational data.
    Journal of Structural Geology, 96, 65–89, p. 73.
    <https://doi.org/10.1016/j.jsg.2017.01.002>

[^9]: Vollmer, F. W. (1995). C program for automatic contouring of
    spherical orientation data using a modified Kamb method. Computers &
    Geosciences, 21(1), 31–49.

[^10]: Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory
    of directional statistics, 1975-1988. International Statistical
    Review, 57(3), 261–294, p. 281. <https://doi.org/10.2307/1403799>

[^11]: Schaeben, H. (1997). A simple standard orientation density
    function: The hyperspherical de la Vallée Poussin kernel. Physica
    Status Solidi (B), 200(2), 367–376.

[^12]: Schaeben (1997), p. 371. Note that MTEX calls half of this angle
    the halfwidth.

[^13]: Schaeben, H. (1984). A new cluster algorithm for orientation
    data. Mathematical Geology, 16(2), 139–153.

[^14]: Angelier, J. (1984). Tectonic analysis of fault slip data sets.
    Journal of Geophysical Research, 89(B7), 5835–5848.

[^15]: Hoeppener, R. (1955). Tektonik im Schiefergebirge. Geologische
    Rundschau, 44, 26–58. <https://doi.org/10.1007/BF01802903>
