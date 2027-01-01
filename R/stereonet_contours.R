#' Plot Spherical Densities in a Spherical Projection
#'
#' Kamb counts and densities on the sphere. `contour` plots the contour lines,
#' `contourf` displays a contour plot with the areas between the contours filled,
#' and `image` creates a dense grid of colored rectangles.
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"` or `'sph_density'` (for plotting only).
#' @inheritParams density.spherical
#' @param density.params list. Optional arguments passed to [density.spherical()],
#' such as `FUN`, `n`, `sigma`, `weights`, `kamb`, `kernel`, and `halfwidth`
#' @param nlevels integer. Approximate number of contour levels for plotting
#' @param levels numeric. Contour levels. Overrides `nlevels`.
#' @param add logical. Whether the contours should be added to an existing plot.
#' @param col colour(s) for the contour lines drawn. If `NULL`, lines are color based on `col.palette`.
#' @param col.palette a color palette function to be used to assign colors in the plot.
#' @param col.params list. Arguments passed to `col.palette`
#' @param ... optional parameters passed to [graphics::image()] or [graphics::contour()].
#'
#' @name stereo_contour
#' @aliases contour image density-plot density_plot
#'
#' @note Densities are plotted in the equal-area projection!
#'
#' @family stereo-plot
#' @family density
#'
#' @importFrom graphics image.default .filled.contour contour
#'
#' @seealso [density.spherical()] and [exponential_kamb()] for the methods, their
#' units, and references
#'
#' @returns invisibly, an object of class `"sph_density"`, see [density.spherical()]
#'
#' @examples
#' set.seed(20250411)
#' x <- rfb(100, mu = Line(120, 10), k = 5, A = diag(c(-1, 0, 1)))
#' contour(x)
#'
#' # Rays are directed: densities of the lower and the upper hemisphere
#' r <- Ray(c(120, 125, 130, 300), c(20, 30, 25, -40))
#' contour(r); points(r)
#' contour(r, upper.hem = TRUE); points(r)
#' contour(r, axial = TRUE); points(r) # treat them as axes
#'
#' x_density <- density(x)
#' contourf(x_density,
#'   col.params = list(direction = -1, begin = .05, end = .95, alpha = .75)
#' )
#' stereo_point(x, col = "black", pch = 21)
#'
#' image(x)
#' stereo_point(x, col = "lightgrey", pch = 21)
#'
#' # de la Vallée Poussin kernel, in multiples of the uniform density
#' contourf(x, density.params = list(kernel = "poussin", halfwidth = 30))
#' # without `halfwidth`, it is found by cross-validation
#' d <- contour(x, density.params = list(kernel = "poussin")); points(x, cex = 0.5)
#' d$halfwidth
#'
#'
#' # complete example:
#' par(mfrow = c(1, 2))
#' wp <- 6 / ifelse(is.na(example_planes_df$quality), 6, example_planes_df$quality)
#' my_planes <- Plane(example_planes_df$dipdir, example_planes_df$dip)
#' fabric_p <- vollmer(my_planes)["D"]
#' my_planes_eig <- ot_eigen(my_planes)
#'
#' stereoplot(guides = TRUE, col = "grey96")
#' points(my_planes, col = "grey", pch = 16, cex = .5)
#' contour(my_planes, add = TRUE, density.params = list(weights = wp))
#' points(my_planes_eig$vectors[3, ], col = "black", pch = 16)
#' lines(my_planes_eig$vectors[3, ], ang = 90, col = "black", pch = 16)
#' title(
#'   main = "Planes",
#'   sub = paste0(
#'     "N: ", nrow(my_planes), " | Fabric strength: ", round(fabric_p, 2),
#'     "\nLambert equal area, lower hemisphere projection"
#'   )
#' )
#'
#' my_lines <- Line(example_lines_df$trend, example_lines_df$plunge)
#' wl <- 6 / ifelse(is.na(example_lines_df$quality), 6, example_lines_df$quality)
#' fabric_l <- vollmer(my_lines)["D"]
#'
#' stereoplot(guides = TRUE, col = "grey96")
#' points(my_lines, col = "grey", pch = 16, cex = .5)
#' contour(my_lines, add = TRUE, density.params = list(weights = wl))
#' points(sph_mean(my_lines, w = wl), col = "black", pch = 16)
#' title(
#'   main = "Lines",
#'   sub = paste0(
#'     "N: ", nrow(my_lines), " | Fabric strength: ", round(fabric_l, 2),
#'     "\nLambert equal area, lower hemisphere projection"
#'   )
#' )
NULL

#' @keywords internal
#' @rdname stereo_contour
#' @param type character. Type of plot: `'contour'` for contour lines,
#' `'contour_filled'` for filled contours, or `'image'` for a raster image.
#' @noRd
#' @importFrom viridis viridis
stereo_density <- function(x,
                           type = c("contour", "contour_filled", "image"),
                           nlevels = 10L, levels = NULL,
                           density.params = list(),
                           axial = NULL, upper.hem = NULL, radius = NULL,
                           col.palette = viridis::viridis, col = NULL, add = FALSE,
                           col.params = list(),
                           ...) {
  type <- match.arg(type)
  
  # base graphics would silently ignore these
  misplaced <- intersect(...names(), setdiff(names(formals(density_calc)), "x"))
  if (length(misplaced) > 0) {
    stop("use `density.params = list(...)` for: ", paste(misplaced, collapse = ", "))
  }
  
  if (inherits(x, "sph_density")) {
    d <- x
  } else {
    # values in `density.params` have priority
    params <- list(axial = axial, upper.hem = upper.hem, radius = radius)
    params <- params[setdiff(names(params), names(density.params))]
    d <- do.call(density.spherical, c(list(x = x), params, density.params))
  }
  radius <- max(d$x) # of the calculated grid
  
  if (add && isFALSE(getOption("structr.earea"))) {
    warning("Densities are in the equal-area projection, but `structr.earea` is FALSE")
  }
  if (!add) stereoplot(earea = TRUE, guides = FALSE, border.col = NA, radius = radius)
  
  # the same levels for all types
  if (is.null(levels)) levels <- pretty(range(d$density, na.rm = TRUE), nlevels)
  
  # one color for each line, or for each interval between two levels
  if (is.null(col)) {
    n_col <- if (type == "contour") length(levels) else length(levels) - 1
    col <- do.call(col.palette, c(list(n = n_col), col.params))
  }
  
  switch(type,
         contour = graphics::contour(
           x = d$x, y = d$y, z = d$density,
           levels = levels, col = col, add = TRUE, ...
         ),
         contour_filled = graphics::.filled.contour(
           x = d$x, y = d$y, z = d$density,
           levels = as.double(levels), col = col
         ),
         image = graphics::image.default(
           x = d$x, y = d$y, z = d$density,
           breaks = levels, col = col, add = TRUE, ...
         )
  )
  
  if (!add) stereoplot_frame(radius = radius)
  
  invisible(d)
}

#' @rdname stereo_contour
#' @exportS3Method graphics::contour
contour.spherical <- function(x, add = FALSE,
                              nlevels = 10L, levels = NULL,
                              density.params = list(),
                              col.palette = viridis::viridis, col = NULL,
                              col.params = list(),
                              axial = NULL, upper.hem = NULL, radius = NULL,
                              ...) {
  stereo_density(x,
                 type = "contour",
                 add = add,
                 nlevels = nlevels, levels = levels,
                 density.params = density.params,
                 col.palette = col.palette, col = col,
                 col.params = col.params,
                 axial = axial, upper.hem = upper.hem, radius = radius,
                 ...
  )
}

#' @rdname stereo_contour
#' @exportS3Method graphics::contour
contour.sph_density <- contour.spherical

#' @rdname stereo_contour
#' @export
contourf <- function(x, add = FALSE,
                     nlevels = 10L, levels = NULL,
                     density.params = list(),
                     col.palette = viridis::viridis, col = NULL,
                     col.params = list(),
                     axial = NULL, upper.hem = NULL, radius = NULL,
                     ...) {
  stereo_density(x,
                 type = "contour_filled",
                 add = add,
                 nlevels = nlevels, levels = levels,
                 density.params = density.params,
                 col.palette = col.palette, col = col,
                 col.params = col.params,
                 axial = axial, upper.hem = upper.hem, radius = radius,
                 ...
  )
}

#' @rdname stereo_contour
#' @exportS3Method graphics::image
image.spherical <- function(x, add = FALSE,
                            nlevels = 10L, levels = NULL,
                            density.params = list(),
                            col.palette = viridis::viridis, col = NULL,
                            col.params = list(),
                            axial = NULL, upper.hem = NULL, radius = NULL,
                            ...) {
  stereo_density(x,
                 type = "image",
                 add = add,
                 nlevels = nlevels, levels = levels,
                 density.params = density.params,
                 col.palette = col.palette, col = col,
                 col.params = col.params,
                 axial = axial, upper.hem = upper.hem, radius = radius,
                 ...
  )
}

#' @rdname stereo_contour
#' @exportS3Method graphics::image
image.sph_density <- image.spherical
