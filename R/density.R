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
.by_block <- function(m, n, f, max_cells = 1e6) {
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


# Kernel density estimates -----------------------------------------------------

# Density in multiples of the uniform density
# grid: m x 3, xyz: n x 3 unit vectors, k: concentration of the kernel
.kernel_density <- function(grid, xyz, k, weights, axial = TRUE, kernel = .vmf_kernel) {
  w <- weights / sum(weights)
  .by_block(nrow(grid), nrow(xyz), function(i) {
    drop(kernel(tcrossprod(grid[i, , drop = FALSE], xyz), k, axial) %*% w)
  })
}

# exp(k * (d - 1)) instead of exp(k * d) avoids an overflow for large k.
# For axes, the kernel at the other end of the axis is at most k * exp(-k). It is
# left out if this is below 1e-16 times the uniform density (k > 50).
.vmf_kernel <- function(d, k, axial = TRUE) {
  const <- k / (1 - exp(-2 * k))
  if (!axial) return(2 * const * exp(k * (d - 1)))
  
  near <- exp(k * (abs(d) - 1))
  if (k > 50) return(const * near)
  const * (near + exp(-2 * k) / near) # = exp(-k * (abs(d) + 1))
}

# De la Vallée Poussin kernel on the sphere, Schaeben (1997), eq. 24:
# (k + 1) * cos(angle / 2)^(2 * k), where cos(angle / 2)^2 = (1 + d) / 2.
# For axes, the mean of the kernels at both ends of the axis. The one at the far
# end is at most (k + 1) / 2^(k + 1), and left out if this is below 1e-16 (k > 60).
# abs() avoids negative numbers by rounding errors.
.poussin_kernel <- function(d, k, axial = TRUE) {
  if (!axial) return((k + 1) * (abs(1 + d) / 2)^k)
  
  d <- abs(d)
  near <- ((1 + d) / 2)^k
  if (k > 60) return((k + 1) / 2 * near)
  (k + 1) / 2 * (near + (abs(1 - d) / 2)^k)
}

# Schaeben (1997), eqs. 22 and 23. `halfwidth` in radians is the full width of
# the kernel at half of its maximum
.poussin_halfwidth <- function(k) 4 * acos(0.5^(1 / (2 * k)))
.poussin_kappa <- function(halfwidth) log(0.5) / (2 * log(cos(halfwidth / 4)))

# Bandwidth in radians, by likelihood cross-validation or the rule of thumb of
# García-Portugués (2013), which assumes a single von Mises-Fisher cluster.
# `kernel` is a function of the cosines, 1 / bandwidth^2, and `axial`
.vmf_bandwidth <- function(xyz, method = c("cross", "rot"),
                           weights = rep(1, nrow(xyz)), axial = TRUE,
                           low = 0.05, up = 1, kernel = .vmf_kernel) {
  method <- match.arg(method)
  n <- nrow(xyz)
  if (n == 1) return(1 / sqrt(2 * (1 + 1 / 9))) # as exponential_kamb()
  
  if (method == "cross") {
    # the time and the memory increase with n^2
    scale <- 1
    if (n > 2000) {
      rows <- round(seq(1, n, length.out = 1000))
      weights <- weights[rows] # first, as the default depends on `xyz`
      xyz <- xyz[rows, ]
      scale <- (1000 / n)^(1 / 6)
    }
    d <- tcrossprod(xyz)
    w <- weights / sum(weights)
    loglik <- function(log_h) {
      K <- kernel(d, exp(-2 * log_h), axial)
      diag(K) <- 0
      # the density at isolated points can be 0 for a small bandwidth
      sum(w * log(pmax(drop(K %*% w) / (1 - w), .Machine$double.xmin)))
    }
    # grid first, as there can be several maxima
    lh <- seq(log(low), log(up), length.out = 13)
    i <- which.max(vapply(lh, loglik, numeric(1)))
    return(scale * exp(stats::optimize(loglik, lh[c(max(i - 1, 1), min(i + 1, 13))], maximum = TRUE)$maximum))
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
  den <- .kernel_density(y, x, 1 / hw^2, rep(1, nrow(x)))
  
  # multiples of the uniform density
  list(lat = lat, long = long, h = hw, den = matrix(den, ngrid, ngrid))
}


#' Spherical Density Estimation
#'
#' Density of axes or directed data on a regular grid in the equal-area projection.
#'
#' @inheritParams sph_mean
#' @param kamb logical. Whether to use a counting method, i.e. Kamb or Schmidt
#' (`TRUE`), or a kernel density estimate (`FALSE`). If `NULL` (the default), it is
#' `TRUE` if `FUN` or `sigma` is given, and `FALSE` otherwise.
#' @param kernel character. The kernel of the density estimate: `"vmf"` for von
#' Mises-Fisher (the default), or `"poussin"` for de la Vallée Poussin (Schaeben
#' 1997).
#' @param halfwidth numeric. Only for `kernel = "poussin"`. Full width of the
#' kernel at half of its maximum, in degrees (\eqn{b} in Schaeben 1997). If `NULL`
#' (the default), it is found with the method in `vmf_optimal`.
#' @param FUN Counting method. One of [exponential_kamb()] (the default for `kamb = TRUE`),
#' [linear_inverse_kamb()], [square_inverse_kamb()], [kamb_count()], and
#' [schmidt_count()].
#' @param n integer. Number of grid points in each direction.
#' @param sigma numeric. Only for Kamb's methods. Smoothing factor: the expected
#' count of a uniform distribution, in standard deviations. Higher values give
#' a larger counting circle, and thus more smoothing.
#' @param vmf_hw numeric. Only for `kernel = "vmf"`. Kernel bandwidth in degrees,
#' i.e. \eqn{1 / \sqrt{\kappa}} in radians.
#' @param vmf_optimal character. Only for kernel density estimates. How to find
#' the bandwidth if `vmf_hw` or `halfwidth` is `NULL`:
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
#' @details
#' By default, the density is a kernel density estimate with the von Mises-Fisher
#' kernel and a bandwidth found by cross-validation. The counting methods are used
#' if `FUN` or `sigma` is given, or with `kamb = TRUE`.
#'
#' All methods sum up a function of the angle \eqn{\eta} between a grid point and
#' each of the \eqn{n} observations. For axes, \eqn{\eta \le 90^\circ} is the angle
#' to the closer end of the axis. The methods differ in the shape of the function,
#' its width, and the units. The width has by far the largest effect. For weighted
#' data, the counts are weighted, and \eqn{n} is the effective sample size.
#'
#' ## Schmidt counting
#' `FUN = schmidt_count` counts the observations within a circle with 1% of the
#' area of the hemisphere (of the sphere for directed data):
#' \deqn{\frac{1}{0.01 n} \sum_{i=1}^{n} I(\cos \eta_i \ge 1 - 0.01)}
#' where \eqn{I} is 1 if the condition is true, and 0 otherwise (0.02 instead of
#' 0.01 in the condition for directed data). The units are multiples of the
#' uniform density, i.e. percent of the observations per 1% area. The circle does
#' not depend on \eqn{n}, so that small samples give isolated spots. The density
#' has steps, as observations are either inside or outside (Schaeben 1984, p. 148).
#'
#' ## Kamb's method
#' The area of the counting circle depends on \eqn{n}. Under a uniform
#' distribution, the count in a circle with the area fraction \eqn{p} has the
#' expected value \eqn{n p} and the standard deviation
#' \eqn{s = \sqrt{n p (1 - p)}}. Kamb (1959) chooses the area so that
#' \eqn{n p = k s}, where \eqn{k} is `sigma`:
#' \deqn{p = \frac{k^2}{n + k^2}}
#' (Davis & Titus 2017, Section 3.5). The density is the count divided by
#' \eqn{s}. Hence, a uniform distribution has the density \eqn{k}, not 0 or 1.
#' `FUN = kamb_count` is this method without smoothing. `linear_inverse_kamb` and
#' `square_inverse_kamb` give less weight to observations close to the edge of the
#' circle.
#'
#' `FUN = exponential_kamb` (the default for `kamb = TRUE`) has no circle, but the weights
#' \deqn{\exp(f (\cos \eta - 1)), \quad f = 2 (1 + n / k^2)}
#' (\eqn{f = 1 + n / k^2} for directed data). This is a von Mises-Fisher kernel
#' with the concentration \eqn{\kappa = f}: the density divided by `sigma` is the
#' von Mises-Fisher density for `vmf_hw` = \eqn{1 / \sqrt{f}} (in degrees). For axes,
#' it only counts the closer end, which makes a difference for very small
#' samples.
#'
#' The width of Kamb's methods only depends on \eqn{n} and `sigma`, not on how
#' clustered the data are. They smooth small samples strongly, which blunts and
#' widens clusters, and large samples weakly.
#'
#' ## Von Mises-Fisher kernel
#' `kernel = "vmf"` is the mean of von Mises-Fisher densities centered at the
#' observations (e.g. Schaeben 1984, p. 148; Jupp & Mardia 1989, Section 10). In
#' multiples of the uniform density, the kernel is
#' \deqn{\frac{\kappa}{\sinh \kappa} \exp(\kappa \cos \eta)}
#' For axes, it is the mean of the kernels at both ends of the axis:
#' \deqn{\frac{\kappa}{\sinh \kappa} \cosh(\kappa \cos \eta)}
#' The concentration \eqn{\kappa} follows from the bandwidth \eqn{h} (`vmf_hw`, in
#' radians):
#' \deqn{\kappa = 1 / h^2}
#' For small \eqn{h}, the kernel is close to a normal distribution with the
#' standard deviation \eqn{h} in each direction.
#'
#' ## De la Vallée Poussin kernel
#' `kernel = "poussin"`, in multiples of the uniform density, is
#' \deqn{(\kappa + 1) \cos^{2 \kappa}(\eta / 2)}
#' (Schaeben 1997, eq. 24). For axes, it is the mean of the kernels at both ends
#' of the axis. The concentration \eqn{\kappa} follows from the halfwidth
#' \eqn{b} (eq. 23):
#' \deqn{\kappa = \frac{\ln(1/2)}{2 \ln \cos(b / 4)}}
#' The shape is close to that of a von Mises-Fisher kernel with the concentration
#' \eqn{\kappa / 2}, but it drops to 0 at the opposite direction. This relation
#' is used for `vmf_optimal = "rot"`. Note that MTEX calls \eqn{b / 2} the
#' halfwidth.
#'
#' ## Bandwidth of the kernels
#' `vmf_optimal = "cross"` maximizes the likelihood of each observation under the
#' density of all others. It adapts to clusters and girdles. As its time increases
#' with \eqn{n^2}, samples of more than 2000 observations use 1000 evenly spaced
#' rows, and the bandwidth is multiplied by \eqn{(1000 / n)^{1/6}}, the rate at
#' which the optimal bandwidth decreases (García-Portugués 2013). `"rot"` is fast, but assumes a single cluster. It
#' smooths girdles and several clusters too much. A single observation gets the
#' bandwidth of Kamb's method, as nothing can be estimated from it.
#'
#' @name density
#' @aliases density.spherical density_spherical
#' @family density
#'
#' @returns Object of class `"sph_density"`: a list with the grid coordinates `x`
#' and `y` and the matrix `density` (`NA` outside the net). The units are
#' multiples of the uniform density, except for Kamb's methods, see
#' [exponential_kamb()]. For `kernel = "poussin"`, the list also contains the
#' `halfwidth` in degrees.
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
#' Kamb, W. B. (1959). Ice Petrofabric Observations from Blue Glacier, Washington, 
#' in Relation to Theory and Experiment. Journal of Geophysical Research, 54(11).
#'
#' Schaeben, H. (1997). A simple standard orientation density function: The
#' hyperspherical de la Vallée Poussin kernel. Physica Status Solidi (B),
#' 200(2), 367-376.
#' \doi{10.1002/1521-3951(199704)200:2<367::AID-PSSB367>3.0.CO;2-I}
#' 
#' Vollmer, F. W. (1995). C program for automatic contouring of spherical 
#' orientation data using a modified Kamb method. Computers & Geosciences, 21(1), 
#' 31–49. \doi{10.1016/0098-3004(94)00058-3}
#'
#' @examples
#' set.seed(20250411)
#' test <- rfb(100, mu = Line(120, 10), k = 5, A = diag(c(-1, 0, 1)))
#'
#' # Von Mises-Fisher Kernel density with weights
#' density(x = test, n = 100, weights = runif(100))
#'
#' # Von Mises-Fisher Kernel density with a fixed bandwidth
#' density(x = test, n = 100, vmf_hw = 10)
#'
#' # De la Vallée Poussin Kernel density with a fixed halfwidth
#' density(x = test, n = 100, kernel = "poussin", halfwidth = 30)
#'
#' # Kamb's method
#' density(x = test, n = 100, sigma = 3)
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
                         kamb = NULL, vmf_hw = NULL, vmf_optimal = c("cross", "rot"),
                         axial = NULL, kernel = NULL, halfwidth = NULL) {
  counting <- !missing(FUN) || !missing(sigma)
  bandwidth <- !is.null(kernel) || !is.null(vmf_hw) || !is.null(halfwidth)
  if (is.null(kamb)) {
    if (counting && bandwidth) {
      stop("`FUN` and `sigma` can't be combined with `kernel`, `vmf_hw`, or `halfwidth`")
    }
    kamb <- counting
  }
  if (kamb && !is.null(kernel)) stop("`kernel` needs `kamb = FALSE`")
  poussin <- !kamb && match.arg(kernel, c("vmf", "poussin")) == "poussin"
  if (!is.null(halfwidth)) {
    if (!poussin) stop("`halfwidth` needs `kernel = \"poussin\"`")
    stopifnot(is.numeric(halfwidth), length(halfwidth) == 1, halfwidth > 0, halfwidth < 360)
  }
  if (poussin && !is.null(vmf_hw)) {
    stop("use `halfwidth` instead of `vmf_hw` for `kernel = \"poussin\"`")
  }
  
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
  } else if (poussin) {
    kappa <- if (is.null(halfwidth)) {
      # a concentration of 2 / h^2 has the width of a von Mises-Fisher kernel with 1 / h^2
      kernel_h <- function(d, k, axial) .poussin_kernel(d, 2 * k, axial)
      2 / .vmf_bandwidth(xyz, match.arg(vmf_optimal), weights, axial, kernel = kernel_h)^2
    } else {
      .poussin_kappa(halfwidth * pi / 180)
    }
    .kernel_density(grid, xyz, kappa, weights, axial, .poussin_kernel)
  } else {
    hw <- if (is.null(vmf_hw)) {
      .vmf_bandwidth(xyz, match.arg(vmf_optimal), weights, axial)
    } else {
      vmf_hw * pi / 180
    }
    .kernel_density(grid, xyz, 1 / hw^2, weights, axial)
  }
  
  res <- list(x = grid_pts, y = grid_pts, density = density_matrix)
  if (poussin) {
    res$kernel <- "poussin"
    res$halfwidth <- .poussin_halfwidth(kappa) * 180 / pi
  }
  if (!kamb && match.arg(kernel, c("vmf", "poussin")) == "vmf") {
    res$kernel <- "vmf"
    res$halfwidth <- hw / pi * 180
  }
  if (kamb) {
    res$kernel <- "kamb"
    res$FUN <- deparse(substitute(FUN))
    res$sigma <- sigma
  }
  structure(res, class = c("list", "sph_density"))
}
