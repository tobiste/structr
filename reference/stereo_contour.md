# Plot Spherical Densities in a Spherical Projection

Kamb counts and densities on the sphere. `contour` plots the contour
lines, `contourf` displays a contour plot with the areas between the
contours filled, and `image` creates a dense grid of colored rectangles.

## Usage

``` r
# S3 method for class 'spherical'
contour(
  x,
  add = FALSE,
  nlevels = 10L,
  levels = NULL,
  density.params = list(),
  col.palette = viridis::viridis,
  col = NULL,
  col.params = list(),
  axial = NULL,
  upper.hem = NULL,
  radius = NULL,
  ...
)

# S3 method for class 'sph_density'
contour(
  x,
  add = FALSE,
  nlevels = 10L,
  levels = NULL,
  density.params = list(),
  col.palette = viridis::viridis,
  col = NULL,
  col.params = list(),
  axial = NULL,
  upper.hem = NULL,
  radius = NULL,
  ...
)

contourf(
  x,
  add = FALSE,
  nlevels = 10L,
  levels = NULL,
  density.params = list(),
  col.palette = viridis::viridis,
  col = NULL,
  col.params = list(),
  axial = NULL,
  upper.hem = NULL,
  radius = NULL,
  ...
)

# S3 method for class 'spherical'
image(
  x,
  add = FALSE,
  nlevels = 10L,
  levels = NULL,
  density.params = list(),
  col.palette = viridis::viridis,
  col = NULL,
  col.params = list(),
  axial = NULL,
  upper.hem = NULL,
  radius = NULL,
  ...
)

# S3 method for class 'sph_density'
image(
  x,
  add = FALSE,
  nlevels = 10L,
  levels = NULL,
  density.params = list(),
  col.palette = viridis::viridis,
  col = NULL,
  col.params = list(),
  axial = NULL,
  upper.hem = NULL,
  radius = NULL,
  ...
)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"` or
  `'sph_density'` (for plotting only).

- add:

  logical. Whether the contours should be added to an existing plot.

- nlevels:

  integer. Approximate number of contour levels for plotting

- levels:

  numeric. Contour levels. Overrides `nlevels`.

- density.params:

  list. Optional arguments passed to
  [`density.spherical()`](https://tobiste.github.io/structr/reference/density.md),
  such as `FUN`, `n`, `sigma`, `weights`, `kamb`, `kernel`, and
  `halfwidth`

- col.palette:

  a color palette function to be used to assign colors in the plot.

- col:

  colour(s) for the contour lines drawn. If `NULL`, lines are color
  based on `col.palette`.

- col.params:

  list. Arguments passed to `col.palette`

- axial:

  logical. Whether `x` are axes (`TRUE`), so that a direction and its
  opposite are the same, or directed data (`FALSE`). If `NULL` (the
  default), `"Ray"` and `"Vec3"` objects are directed, and all other
  objects are axes. The density of directed data is only given for the
  lower (or upper) hemisphere, as set by `upper.hem`.

- upper.hem:

  logical. Whether the projection is shown for upper hemisphere (`TRUE`)
  or lower hemisphere (`FALSE`). Defaults to
  `getOption("structr.upper.hem")`.

- radius:

  numeric. Radius of circle. Defaults to `getOption("structr.radius")`.

- ...:

  optional parameters passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html) or
  [`graphics::contour()`](https://rdrr.io/r/graphics/contour.html).

## Value

invisibly, an object of class `"sph_density"`, see
[`density.spherical()`](https://tobiste.github.io/structr/reference/density.md)

## Note

Densities are plotted in the equal-area projection!

## See also

[`density.spherical()`](https://tobiste.github.io/structr/reference/density.md)
and
[`exponential_kamb()`](https://tobiste.github.io/structr/reference/density-funs.md)
for the methods, their units, and references

Other stereo-plot:
[`arrows`](https://tobiste.github.io/structr/reference/arrows.md),
[`fault-plot`](https://tobiste.github.io/structr/reference/fault-plot.md),
[`lines`](https://tobiste.github.io/structr/reference/lines.md),
[`plot-spherical`](https://tobiste.github.io/structr/reference/plot-spherical.md),
[`points.spherical()`](https://tobiste.github.io/structr/reference/points.spherical.md),
[`stereo_cones`](https://tobiste.github.io/structr/reference/stereo_cones.md),
[`stereo_confidence()`](https://tobiste.github.io/structr/reference/stereo_confidence.md),
[`stereo_lines()`](https://tobiste.github.io/structr/reference/stereo_lines.md),
[`stereo_point()`](https://tobiste.github.io/structr/reference/stereo_point.md),
[`stereo_segment()`](https://tobiste.github.io/structr/reference/stereo_segment.md),
[`stereoplot()`](https://tobiste.github.io/structr/reference/stereoplot.md),
[`stereoplot_guides()`](https://tobiste.github.io/structr/reference/stereoplot_guides.md),
[`stereoplot_ticks()`](https://tobiste.github.io/structr/reference/stereoplot_ticks.md),
[`text.spherical()`](https://tobiste.github.io/structr/reference/text.spherical.md)

Other density:
[`density`](https://tobiste.github.io/structr/reference/density.md),
[`density-funs`](https://tobiste.github.io/structr/reference/density-funs.md)

## Examples

``` r
set.seed(20250411)
x <- rfb(100, mu = Line(120, 10), k = 5, A = diag(c(-1, 0, 1)))
contour(x)


# Rays are directed: densities of the lower and the upper hemisphere
r <- Ray(c(120, 125, 130, 300), c(20, 30, 25, -40))
contour(r); points(r)

contour(r, upper.hem = TRUE); points(r)

contour(r, axial = TRUE); points(r) # treat them as axes


x_density <- density(x)
contourf(x_density,
  col.params = list(direction = -1, begin = .05, end = .95, alpha = .75)
)
stereo_point(x, col = "black", pch = 21)


image(x)
stereo_point(x, col = "lightgrey", pch = 21)


# de la Vallée Poussin kernel, in multiples of the uniform density
contourf(x, density.params = list(kernel = "poussin", halfwidth = 30))

# without `halfwidth`, it is found by cross-validation
d <- contour(x, density.params = list(kernel = "poussin")); points(x, cex = 0.5)

d$halfwidth
#> [1] 39.10282


# complete example:
par(mfrow = c(1, 2))
wp <- 6 / ifelse(is.na(example_planes_df$quality), 6, example_planes_df$quality)
my_planes <- Plane(example_planes_df$dipdir, example_planes_df$dip)
fabric_p <- vollmer(my_planes)["D"]
my_planes_eig <- ot_eigen(my_planes)

stereoplot(guides = TRUE, col = "grey96")
points(my_planes, col = "grey", pch = 16, cex = .5)
contour(my_planes, add = TRUE, density.params = list(weights = wp))
points(my_planes_eig$vectors[3, ], col = "black", pch = 16)
lines(my_planes_eig$vectors[3, ], ang = 90, col = "black", pch = 16)
title(
  main = "Planes",
  sub = paste0(
    "N: ", nrow(my_planes), " | Fabric strength: ", round(fabric_p, 2),
    "\nLambert equal area, lower hemisphere projection"
  )
)

my_lines <- Line(example_lines_df$trend, example_lines_df$plunge)
wl <- 6 / ifelse(is.na(example_lines_df$quality), 6, example_lines_df$quality)
fabric_l <- vollmer(my_lines)["D"]

stereoplot(guides = TRUE, col = "grey96")
points(my_lines, col = "grey", pch = 16, cex = .5)
contour(my_lines, add = TRUE, density.params = list(weights = wl))
points(sph_mean(my_lines, w = wl), col = "black", pch = 16)
title(
  main = "Lines",
  sub = paste0(
    "N: ", nrow(my_lines), " | Fabric strength: ", round(fabric_l, 2),
    "\nLambert equal area, lower hemisphere projection"
  )
)
```
