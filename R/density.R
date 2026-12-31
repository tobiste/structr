# Replaces the whole file R/density.R of structr.

# Equal-area projection to azimuth and inclination in radians
#' @keywords internal
.schmdit2spherical <- function(x, y, r = 1) {
  tq <- sqrt(x^2 + y^2)
  
  # Recover inclination in radians
  inc_rad <- 2 * (pi / 4 - asin(tq / (r * sqrt(2))))
  
  # Recover azimuth in radians
  az_rad <- atan2(x, y) %% (2 * pi)
  
  # Return as matrix with named columns
  cbind(az_rad = az_rad, inc_rad = inc_rad)
}

#' @keywords internal
.schmidt2cart <- function(x, y, r = 1) {
  res <- rad2deg(.schmdit2spherical(x, y, r))
  unclass(Vec3(Line(res[, 1], res[, 2])))
}


# Regular n x n grid in the equal-area projection with the radius r. The corners
# outside the net are NaN. Also used in R/stress_inversion.R.
#' @keywords internal
blank_grid_regular <- function(n, r = 1) {
  x_grid <- seq(-r, r, length.out = n)
  grid_schmidt <- as.matrix(expand.grid(x_grid, x_grid))
  grid_cart <- .schmidt2cart(grid_schmidt[, 1], grid_schmidt[, 2], r)
  
  list(grid = grid_cart, density = rep(0, times = n^2))
}


#' Point density at counting stations
#'
#' @param grid m x 3 matrix, unit vectors of the counting stations
#' @param xyz n x 3 matrix, unit vectors of the data (axes)
#' @param FUN,sigma see [density_calc()]
#' @param weights numeric vector of length n
#' @param axial see [density_calc()]
#'
#' @details The weights are scaled so that they sum up to the effective sample
#' size \eqn{n_e = (\sum w)^2 / \sum w^2}, which is n for equal weights. The
#' expected value and the standard deviation in `FUN` are then also valid for
#' weighted data.
#'
#' @returns numeric vector of length m
#' @keywords internal
count_points <- function(grid, xyz, FUN, sigma, weights, axial = TRUE) {
  n_eff <- sum(weights)^2 / sum(weights^2)
  w <- weights * n_eff / sum(weights)
  
  .by_block(nrow(grid), nrow(xyz), function(i) {
    cos_dist <- tcrossprod(grid[i, , drop = FALSE], xyz)
    if (axial) cos_dist <- abs(cos_dist)
    cos_dist <- pmin(cos_dist, 1) # rounding errors
    ds <- FUN(cos_dist, sigma, n = n_eff, axial = axial)
    drop(ds$count %*% w) / ds$units
  })
}

# Apply `f` to blocks of the rows 1:m, so that a block x n matrix stays small
.by_block <- function(m, n, f, max_cells = 5e6) {
  size <- max(1, floor(max_cells / n))
  blocks <- split(seq_len(m), ceiling(seq_len(m) / size))
  unlist(lapply(blocks, f), use.names = FALSE)
}


#' Density estimation
#'
#' The methods of density estimation in a stereonet.
#'
#' @param cos_dist numeric vector or matrix. Cosines of the angles between
#' counting stations and data (absolute values for axes)
#' @param sigma numeric. Smoothing factor \eqn{k}: the expected count of a
#' uniform distribution, in standard deviations. `3` in Kamb (1959).
#' @param n numeric. (Effective) sample size
#' @param axial logical. `TRUE` for axes (reference area is the hemisphere),
#' `FALSE` for directed data (reference area is the sphere)
#'
#' @details
#' For the Kamb methods, the density is the (weighted) count in units of its
#' standard deviation \eqn{s} under a uniform distribution. The counting circle
#' is chosen so that the expected count is \eqn{k s} (Davis & Titus 2017,
#' Section 3.5). Thus, **a uniform distribution has the density `sigma`**,
#' not 0. Higher values are denser than uniform.
#'
#' `exponential_kamb()`: exponential smoothing. Identical to a von Mises-Fisher
#' kernel with the concentration \eqn{2 (1 + n / k^2)} for axes and
#' \eqn{1 + n / k^2} for directed data.
#'
#' `linear_inverse_kamb()`, `square_inverse_kamb()`: weights decrease from the
#' center to the edge of the counting circle, linearly or squared.
#'
#' `kamb_count()`: no smoothing. The area of the counting circle is the
#' fraction \eqn{k^2 / (n + k^2)} of the hemisphere (of the sphere for directed
#' data).
#'
#' `schmidt_count()`: counts within 1% of this area. Units are
#' multiples of the uniform density, i.e. percent of the data per 1% area.
#'
#' @references
#' Davis, J. R., & Titus, S. J. (2017). Modern methods of analysis for
#' three-dimensional orientational data. Journal of Structural Geology, 96,
#' 65-89. \doi{10.1016/j.jsg.2017.01.002}
#'
#' Kamb, W. B. (1959). Ice petrofabric observations from Blue Glacier,
#' Washington, in relation to theory and experiment. Journal of Geophysical
#' Research, 64(11), 1891-1909. \doi{10.1029/JZ064i011p01891}
#'
#' Vollmer, F. W. (1995). C program for automatic contouring of spherical
#' orientation data using a modified Kamb method. Computers & Geosciences,
#' 21(1), 31-49.
#'
#' @source The Kamb and Schmidt functions are modified after the Python package
#' `mplstereonet` by J. Kington.
#'
#' @returns list
#' @name density-funs
#' @family density
NULL

#' @rdname density-funs
#' @export
exponential_kamb <- function(cos_dist, sigma = 3, n = length(cos_dist), axial = TRUE) {
  a <- if (axial) 1 else 2 # range of cos_dist
  f <- 2 / a * (1 + n / sigma^2)
  list(count = exp(f * (cos_dist - 1)), units = sqrt(n * (a * f / 2 - 1)) / (a * f))
}

#' @rdname density-funs
#' @export
linear_inverse_kamb <- function(cos_dist, sigma = 3, n = length(cos_dist), axial = TRUE) {
  .inverse_kamb(cos_dist, sigma, n, axial, power = 1)
}

#' @rdname density-funs
#' @export
square_inverse_kamb <- function(cos_dist, sigma = 3, n = length(cos_dist), axial = TRUE) {
  .inverse_kamb(cos_dist, sigma, n, axial, power = 2)
}

#' @rdname density-funs
#' @export
kamb_count <- function(cos_dist, sigma = 3, n = length(cos_dist), axial = TRUE) {
  .inverse_kamb(cos_dist, sigma, n, axial, power = 0)
}

#' @rdname density-funs
#' @export
schmidt_count <- function(cos_dist, sigma = NULL, n = length(cos_dist), axial = TRUE) {
  area <- 0.01
  depth <- if (axial) area else 2 * area # of the spherical cap
  list(count = (cos_dist >= 1 - depth) * 1, units = n * area)
}

# Weight (p + 1) * depth^p inside a circle with the area fraction a, 0 outside.
# `depth` increases from 0 at the edge to 1 at the center. For a uniform distribution, the weight has the mean a
# and the mean square a * m2. `a` follows from n * a = sigma * units.
.inverse_kamb <- function(cos_dist, sigma, n, axial, power) {
  m2 <- (power + 1)^2 / (2 * power + 1)
  a <- min(1, m2 * sigma^2 / (n + sigma^2))
  cap <- if (axial) a else 2 * a # height of the spherical cap
  depth <- 1 - (1 - cos_dist) / cap
  list(
    count = (depth >= 0) * (power + 1) * pmax(depth, 0)^power,
    units = sqrt(n * (a * m2 - a^2))
  )
}


# Von Mises-Fisher kernel density estimate ------------------------------------

# Density in multiples of the uniform density
# grid: m x 3, xyz: n x 3 unit vectors, hw: bandwidth in radians
.vmf_density <- function(grid, xyz, hw, weights, axial = TRUE) {
  w <- weights / sum(weights)
  .by_block(nrow(grid), nrow(xyz), function(i) {
    drop(.vmf_kernel(tcrossprod(grid[i, , drop = FALSE], xyz), 1 / hw^2, axial) %*% w)
  })
}

# exp(k * (d - 1)) instead of exp(k * d) avoids an overflow for large k
.vmf_kernel <- function(d, k, axial = TRUE) {
  const <- k / (1 - exp(-2 * k))
  if (axial) {
    const * (exp(k * (d - 1)) + exp(-k * (d + 1)))
  } else {
    2 * const * exp(k * (d - 1))
  }
}

# Bandwidth in radians, by likelihood cross-validation or the rule of thumb of
# García-Portugués (2013), which assumes a single von Mises-Fisher cluster
.vmf_bandwidth <- function(xyz, method = c("cross", "rot"),
                           weights = rep(1, nrow(xyz)), axial = TRUE,
                           low = 0.05, up = 1) {
  method <- match.arg(method)
  
  if (method == "cross") {
    d <- tcrossprod(xyz)
    w <- weights / sum(weights)
    loglik <- function(log_h) {
      K <- .vmf_kernel(d, exp(-2 * log_h), axial)
      diag(K) <- 0
      sum(w * log(drop(K %*% w) / (1 - w)))
    }
    # grid first, as there can be several maxima
    lh <- seq(log(low), log(up), length.out = 25)
    i <- which.max(vapply(lh, loglik, numeric(1)))
    return(exp(stats::optimize(loglik, lh[c(max(i - 1, 1), min(i + 1, 25))], maximum = TRUE)$maximum))
  }
  
  if (axial) { # turn all axes to the same side
    axis <- eigen(crossprod(xyz), symmetric = TRUE)$vectors[, 1]
    xyz <- ifelse(drop(xyz %*% axis) < 0, -1, 1) * xyz
  }
  k <- .vmf.mle(xyz)$kappa
  # numerator and denominator multiplied by exp(-2 * k)
  sinh_k2 <- ((1 - exp(-2 * k)) / 2)^2
  sinh_2k <- (1 - exp(-4 * k)) / 2
  cosh_2k <- (1 + exp(-4 * k)) / 2
  (8 * sinh_k2 / (k * nrow(xyz) * ((1 + 4 * k^2) * sinh_2k - 2 * k * cosh_2k)))^(1 / 6)
}

# Only for geom_contour_stereo() and geom_contourf_stereo(). Delete it with them.
# u: output of .full_hem(), i.e. each axis and its antipode; hw in degrees
#' @keywords internal
vmf_kerncontour <- function(u, hw = NULL, kernel_method = c("cross", "rot"), ngrid = 100, ...) {
  # the first column is inclination + 90
  to_xyz <- function(u) unname(.euclid(cbind(u[, 1] - 90, u[, 2])))
  x <- to_xyz(u[seq_len(nrow(u) / 2), , drop = FALSE]) # without the antipodes
  
  hw <- if (is.null(hw)) {
    .vmf_bandwidth(x, match.arg(kernel_method))
  } else {
    hw * pi / 180
  }
  
  lat <- seq(0, 180, length.out = ngrid)
  long <- seq(0, 360, length.out = ngrid)
  y <- to_xyz(as.matrix(expand.grid(lat = lat, long = long)))
  den <- .vmf_density(y, x, hw, rep(1, nrow(x)))
  
  # multiples of the uniform density
  list(lat = lat, long = long, h = hw, den = matrix(den, ngrid, ngrid))
}


#' Spherical Density Estimation
#'
#' Density of axes or directed data on a regular grid in the equal-area projection.
#'
#' @inheritParams sph_mean
#' @param kamb logical. Whether to use Kamb's method (`TRUE`, the default) or a
#' von Mises-Fisher kernel density estimate (`FALSE`).
#' @param FUN Only for `kamb = TRUE`. One of [exponential_kamb()] (the default),
#' [linear_inverse_kamb()], [square_inverse_kamb()], [kamb_count()], and
#' [schmidt_count()].
#' @param n integer. Number of grid points in each direction.
#' @param sigma numeric. Only for `kamb = TRUE`. Smoothing factor: the expected
#' count of a uniform distribution, in standard deviations. Higher values give
#' a larger counting circle, and thus more smoothing.
#' @param vmf_hw numeric. Only for `kamb = FALSE`. Kernel bandwidth in degrees.
#' @param vmf_optimal character. How to find the bandwidth if `vmf_hw` is `NULL`:
#' by cross-validation (`"cross"`) or with a rule of thumb for a single cluster
#' (`"rot"`).
#' @param weights (optional) numeric vector of length of `nrow(x)`. Only their
#' relative size matters.
#' @param axial logical. Whether `x` are axes (`TRUE`), so that a direction and
#' its opposite are the same, or directed data (`FALSE`). If `NULL` (the default),
#' `"Ray"` and `"Vec3"` objects are directed, and all other objects are axes.
#' The density of directed data is only given for the lower (or upper)
#' hemisphere, as set by `upper.hem`.
#' @inheritParams plot.Line
#' @inheritParams stereoplot
#' @param ... arguments passed to [density_calc()]
#'
#' @name density
#' @aliases density.spherical density_spherical
#' @family density
#'
#' @returns Object of class `"sph_density"`: a list with the grid coordinates `x`
#' and `y` and the matrix `density` (`NA` outside the net). For the units, see
#' [exponential_kamb()]. For `kamb = FALSE`, the units are multiples of the
#' uniform density.
#'
#' @references
#' Davis, J. R., & Titus, S. J. (2017). Modern methods of analysis for
#' three-dimensional orientational data. Journal of Structural Geology, 96,
#' 65-89. \doi{10.1016/j.jsg.2017.01.002}
#'
#' García-Portugués, E. (2013). Exact risk improvement of bandwidth selectors
#' for kernel density estimation with directional data. Electronic Journal of
#' Statistics, 7, 1655-1685. \doi{10.1214/13-EJS821}
#'
#' Hall, P., Watson, G. S., & Cabrera, J. (1987). Kernel density estimation with
#' spherical data. Biometrika, 74(4), 751-762. \doi{10.1093/biomet/74.4.751}
#'
#' Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
#' directional statistics, 1975-1988. International Statistical Review, 57(3),
#' 261-294.
#'
#' @examples
#' set.seed(20250411)
#' test <- rfb(100, mu = Line(120, 10), k = 5, A = diag(c(-1, 0, 1)))
#' density(x = test, n = 100, sigma = 3, weights = runif(100))
#' density(x = test, n = 100, kamb = FALSE)
NULL

#' @rdname density
#' @exportS3Method stats::density
density.spherical <- function(x, ...) density_calc(x, ...)

#' @rdname density
#' @export
density_calc <- function(x,
                         FUN = exponential_kamb,
                         n = 128L, sigma = 3,
                         weights = NULL, upper.hem = NULL, radius = NULL,
                         kamb = TRUE, vmf_hw = NULL, vmf_optimal = c("cross", "rot"),
                         axial = NULL) {
  axial <- axial %||% !(is.Ray(x) || is.Vec3(x))
  r <- radius %||% getOption("structr.radius")
  upper.hem <- upper.hem %||% getOption("structr.upper.hem")
  
  # data
  if (axial) {
    x <- Line(x)
  } else if (is.Fault(x)) {
    x <- Ray(x)
  } else if (!is.Ray(x) && !is.Vec3(x)) {
    stop("lines and planes have no direction: use `Ray(x)` for `axial = FALSE`")
  }
  xyz <- unclass(Vec3(x))
  xyz <- xyz / sqrt(rowSums(xyz^2))
  if (is.null(weights)) weights <- rep(1, nrow(xyz))
  stopifnot(length(weights) == nrow(xyz), all(weights >= 0, na.rm = TRUE))
  ok <- stats::complete.cases(xyz, weights) & weights > 0
  if (!any(ok)) stop("`x` has no complete observations")
  xyz <- unname(xyz[ok, , drop = FALSE])
  weights <- as.numeric(weights[ok])
  if (upper.hem) xyz[, 3] <- -xyz[, 3] # for axes, the same as azimuth + 180
  
  # counting stations inside the net
  grid_pts <- seq(-r, r, length.out = n)
  xy <- as.matrix(expand.grid(grid_pts, grid_pts))
  inside <- rowSums(xy^2) <= r^2 * (1 + 1e-12)
  grid <- unname(.schmidt2cart(xy[inside, 1], xy[inside, 2], r))
  
  density_matrix <- matrix(NA_real_, n, n)
  density_matrix[inside] <- if (kamb) {
    count_points(grid, xyz, FUN, sigma, weights, axial)
  } else {
    hw <- if (is.null(vmf_hw)) {
      .vmf_bandwidth(xyz, match.arg(vmf_optimal), weights, axial)
    } else {
      vmf_hw * pi / 180
    }
    .vmf_density(grid, xyz, hw, weights, axial)
  }
  
  structure(
    list(x = grid_pts, y = grid_pts, density = density_matrix),
    class = c("list", "sph_density")
  )
}
