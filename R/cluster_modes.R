## Needs vector_math.R (.is_axis, .same_class), confidence.R (.unit_vectors),
## geodesic_mean.R (pair2rot, rot2pair, symmetry_group) and
## ortensor.R (.rot_to_quat, .quat_to_rot).

# Exported functions -----------------------------------------------------------

#' Cluster Spherical Data by the Modes of their Density
#'
#' Mode clustering after Schaeben (1984): the density of the data is estimated with a
#' von Mises-Fisher kernel, and each observation climbs along the steepest ascent
#' to a mode (local maximum) of the density. Observations that reach the same mode are a
#' cluster. The number of clusters is a result, and not an argument.
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or `"Fault"`,
#' where the rows are the observations and the columns are the coordinates.
#' @param hw numeric. Kernel bandwidth in degrees, a single number for `sph_cluster_modes()`, and the
#' bandwidths to be compared for `count_modes()`. Smaller values give more clusters. For pairs and faults, this is a
#' rotation angle. If `NULL` (the default), 1.5 times the bandwidth with the best cross-validated likelihood
#' (never more than one radian). `count_modes()` then uses 0.5 to 4 times the cross-validated bandwidth.
#' @param threshold numeric between 0 and 1. Density below which observations are not classified,
#' as a fraction of the highest density. Clusters that are connected above this
#' density are joined. `0` (the default) classifies all observations and joins nothing.
#' @param group Symmetry group of the pairs or faults, see [symmetry_group()]. The default is the same as in [sph_dist()].
#'
#' @details
#' The bandwidth \eqn{h} (in radians) is the concentration \eqn{\rho = 1/h^2} in Schaeben (1984), e.g. \eqn{\rho = 10} is a
#' bandwidth of 18&deg;. The result depends strongly on it. Schaeben (1984, p. 144) recommends trying
#' several values: a number of clusters that stays the same over a wide range is a natural
#' classification. `count_modes()` gives the number for each bandwidth.
#' The cross-validated bandwidth itself is best for the density, but it gives too many
#' modes. The factor 1.5 comes from simulations and is not from the paper.
#'
#' `threshold` is \eqn{d^*} in Schaeben (1984, p. 145-146), who used 0.5 and 0.66. Use it
#'
#' * for girdles: they usually have several modes, which are joined if the density along the girdle stays above the threshold.
#' * for scattered observations between the clusters, which become `NA`.
#'
#' As it is relative to the highest density, a high threshold removes weak clusters next to a strong one.
#'
#' Lines and planes are axes, rays and vectors are directed. Pairs and faults are clustered as rotations,
#' i.e. unit quaternions, including their symmetry.
#'
#' Instead of the line search of Schaeben (1984, p. 149), each step goes to the normalized gradient of the
#' density. This is a rotation about the same axis, and the density never decreases, because the kernel is a convex function of the coordinates.
#'
#' @returns `sph_cluster_modes()` returns a list with
#' \describe{
#' \item{`cluster`}{integer. The cluster of each observation, `NA` if not classified. Cluster 1 has the highest density.}
#' \item{`size`}{number of observations in each cluster}
#' \item{`centers`}{the (highest) mode of each cluster, same class as `x`}
#' \item{`centers_density`}{density of these modes, in multiples of the uniform density}
#' \item{`density`}{density at each observation, in multiples of the uniform density}
#' \item{`hw`}{the bandwidth in degrees}
#' \item{`threshold`}{the threshold, as a fraction of the highest density}
#' }
#' `count_modes()` returns a data.frame with the bandwidth `hw` and the number of `modes` (before any are joined).
#'
#' @references
#' Schaeben, H. (1984). A new cluster algorithm for orientation data.
#' Mathematical Geology, 16(2), 139-153.
#'
#' @seealso [sph_cluster()] for methods with a given number of clusters, [density()] for the density
#' @name sph_cluster_modes
#'
#' @examples
#' set.seed(20250411)
#' x1 <- rvmf(100, mu = Line(90, 0), k = 20)
#' x2 <- rvmf(100, mu = Line(0, 0), k = 20)
#' x3 <- rvmf(100, mu = Line(0, 90), k = 20)
#' x123 <- Line(rbind(x1, x2, x3)) # rvmf() gives rays
#'
#' cl <- sph_cluster_modes(x123)
#' cl$centers
#' plot(x123, col = assign_col_d(cl$cluster))
#'
#' # Which number of clusters is stable?
#' m <- count_modes(x123)
#' plot(modes ~ hw, m, type = "b", log = "xy")
#'
#' # Without the scattered observations
#' sph_cluster_modes(x123, threshold = 0.2)$size
#'
#' sph_cluster_modes(simongomez)$centers
NULL

#' @rdname sph_cluster_modes
#' @export
sph_cluster_modes <- function(x, hw = NULL, threshold = 0, group = NULL) {
  stopifnot(
    is.null(hw) || (is.numeric(hw) && length(hw) == 1 && is.finite(hw) && hw > 0),
    is.numeric(threshold), length(threshold) == 1, threshold >= 0, threshold <= 1
  )
  s <- .mode_sample(x, group)
  h <- if (is.null(hw)) min(1.5 * .mode_bandwidth(s), 1) else hw * pi / 180 / s$angle
  
  m <- .find_modes(s, h)
  cluster <- m$cluster
  f <- .mode_density(s$v, s, h)
  if (threshold > 0) {
    level <- threshold * m$density[1]
    cluster[f < level] <- NA
    joined <- .join_modes(s, h, cluster, length(m$density), level)
    cluster <- joined[cluster]
  }
  
  # consecutive numbers, still in the order of the density
  id <- sort(unique(cluster))
  cluster <- match(cluster, id)
  
  all_obs <- function(y) replace(rep(y[NA_integer_], length(s$ok)), s$ok, y)
  list(
    cluster = all_obs(cluster),
    size = tabulate(cluster, nbins = length(id)),
    centers = .mode_class(m$modes[id, , drop = FALSE], x),
    centers_density = m$density[id],
    density = all_obs(f),
    hw = h * s$angle * 180 / pi,
    threshold = threshold
  )
}

#' @rdname sph_cluster_modes
#' @export
count_modes <- function(x, hw = NULL, group = NULL) {
  s <- .mode_sample(x, group)
  if (is.null(hw)) {
    h <- .mode_bandwidth(s) * exp(seq(log(0.5), log(4), length.out = 25))
    hw <- pmin(h, 1) * s$angle * 180 / pi
  }
  stopifnot(is.numeric(hw), length(hw) > 0, is.finite(hw), hw > 0)
  hw <- sort(unique(hw))
  
  modes <- vapply(hw * pi / 180 / s$angle, function(h) length(.find_modes(s, h)$density), integer(1))
  data.frame(hw = hw, modes = modes)
}

# The bandwidth (degrees) in the middle of the widest range (on a log scale) with k modes
#' @keywords internal
.hw_for_k <- function(x, k, group = NULL) {
  m <- count_modes(x, group = group)
  runs <- rle(m$modes)
  last <- cumsum(runs$lengths)
  first <- last - runs$lengths + 1
  lh <- log(m$hw)
  width <- ifelse(runs$values == k, lh[last] - lh[first], -1)
  i <- which.max(width)
  if (width[i] < 0) {
    stop("No bandwidth gives ", k, " modes, see `count_modes()`. Choose another `k` or set `hw`", call. = FALSE)
  }
  exp((lh[first[i]] + lh[last[i]]) / 2)
}

# Internal functions -----------------------------------------------------------

# The sample as unit vectors in 3 dimensions, or unit quaternions in 4 dimensions.
#   v      n x p matrix
#   sym    orthogonal p x p matrices, all `v %*% t(s)` are equivalent to `v`
#   z      all equivalent vectors, one block of n rows for each matrix in `sym`
#   axial  whether v and -v are the same
#   angle  1, or 2 for quaternions, as their angle is half the rotation angle
#   ok     rows of `x` without missing values
#' @keywords internal
.mode_sample <- function(x, group = NULL) {
  ok <- stats::complete.cases(unclass(x))
  if (!any(ok)) stop("`x` has no complete observations", call. = FALSE)
  x <- x[ok, ]
  
  if (is.Pair(x)) {
    if (is.null(group)) group <- if (is.Fault(x)) "ray_in_plane" else "line_in_plane"
    v <- t(vapply(pair2rot(x), function(r) .rot_to_quat(unclass(r)), numeric(4)))
    sym <- lapply(symmetry_group(group), function(g) .quat_left(.rot_to_quat(g)))
    axial <- TRUE
  } else {
    stopifnot(is.spherical(x))
    v <- .unit_vectors(x)
    sym <- list(diag(3))
    axial <- .is_axis(x)
  }
  v <- unname(v)
  list(
    v = v, sym = sym, z = do.call(rbind, lapply(sym, function(g) tcrossprod(v, g))),
    axial = axial, angle = if (is.Pair(x)) 2 else 1, ok = ok
  )
}

# Matrix L with L %*% p = q * p (quaternion product)
#' @keywords internal
.quat_left <- function(q) {
  matrix(c(
    q[1], q[2], q[3], q[4],
    -q[2], q[1], q[4], -q[3],
    -q[3], -q[4], q[1], q[2],
    -q[4], q[3], -q[2], q[1]
  ), 4, 4)
}

# Unit vectors or quaternions as an object of the class of `x`
#' @keywords internal
.mode_class <- function(v, x) {
  if (!is.Pair(x)) return(.same_class(v, x))
  rs <- lapply(seq_len(nrow(v)), function(i) rot2pair(as.Rotation(.quat_to_rot(v[i, ])), fault = is.Fault(x)))
  do.call(rbind, rs)
}

# von Mises-Fisher kernel in p dimensions, in multiples of the uniform density
# and its derivative with respect to d (without the constant factor)
#' @keywords internal
.mode_kernel <- function(d, k, axial, deriv = FALSE) {
  if (!axial) return(exp(k * (d - 1)))
  (exp(k * (d - 1)) + (if (deriv) -1 else 1) * exp(-k * (d + 1))) / 2
}

#' @keywords internal
.mode_const <- function(k, p) {
  nu <- p / 2 - 1
  exp(nu * log(k / 2) - lgamma(nu + 1)) / besselI(k, nu, expon.scaled = TRUE)
}

# Density at the rows of `y`
#' @keywords internal
.mode_density <- function(y, s, h) {
  K <- .mode_kernel(tcrossprod(y, s$z), 1 / h^2, s$axial)
  .mode_const(1 / h^2, ncol(y)) * rowMeans(K)
}

# Bandwidth in radians by likelihood cross-validation (for vectors, as in density())
#' @keywords internal
.mode_bandwidth <- function(s, low = 0.05, up = 1) {
  n <- nrow(s$v)
  if (n < 3) stop("At least 3 observations are needed to find the bandwidth. Set `hw`", call. = FALSE)
  d <- lapply(s$sym, function(g) tcrossprod(s$v, tcrossprod(s$v, g)))
  
  loglik <- function(log_h) {
    k <- exp(-2 * log_h)
    K <- Reduce(`+`, lapply(d, .mode_kernel, k = k, axial = s$axial)) / length(d)
    diag(K) <- 0
    mean(log(pmax(rowSums(K) / (n - 1), 1e-300))) + log(.mode_const(k, ncol(s$v)))
  }
  # grid first, as there can be several maxima
  lh <- seq(log(low), log(up), length.out = 25)
  i <- which.max(vapply(lh, loglik, numeric(1)))
  exp(stats::optimize(loglik, lh[c(max(i - 1, 1), min(i + 1, 25))], maximum = TRUE)$maximum)
}

# Move each row of `s$v` uphill until the steps are smaller than `tol` (radians)
#' @keywords internal
.climb <- function(s, h, tol = 1e-6, max_iter = 5000L) {
  y <- s$v
  active <- seq_len(nrow(y))
  for (i in seq_len(max_iter)) {
    old <- y[active, , drop = FALSE]
    new <- .mode_kernel(tcrossprod(old, s$z), 1 / h^2, s$axial, deriv = TRUE) %*% s$z
    new <- new / sqrt(rowSums(new^2))
    y[active, ] <- new
    active <- active[sqrt(rowSums((new - old)^2)) > tol]
    if (length(active) == 0) return(y)
  }
  warning(length(active), " observations did not reach a mode", call. = FALSE)
  y
}

# Modes in the order of their density, and the mode of each observation
#' @keywords internal
.find_modes <- function(s, h) {
  y <- .climb(s, h)
  f <- .mode_density(y, s, h)
  
  modes <- y[0, , drop = FALSE]
  density <- numeric()
  cluster <- integer(nrow(y))
  for (i in order(-f)) {
    j <- 0L
    for (m in seq_along(density)) {
      if (.same_mode(y[i, ], modes[m, ], f[i], s, h)) {
        j <- m
        break
      }
    }
    if (j == 0L) {
      modes <- rbind(modes, y[i, ])
      density <- c(density, f[i])
      j <- length(density)
    }
    cluster[i] <- j
  }
  list(modes = modes, density = density, cluster = cluster)
}

# Is the end point `y` with the density `f` on the same hilltop as `mode`, i.e. is it
# closer than the bandwidth, and is there no dip in between?
#' @keywords internal
.same_mode <- function(y, mode, f, s, h) {
  target <- .nearest_copy(y, mode, s)
  d <- sum(y * target)
  if (d > 1 - 1e-9) return(TRUE)
  if (d < cos(min(h, pi / 4))) return(FALSE)
  min(.mode_density(.path(y, target), s, h)) >= f * (1 - 1e-4)
}

# The vector equivalent to `b` that is closest to `a`
#' @keywords internal
.nearest_copy <- function(a, b, s) {
  copies <- vapply(s$sym, function(g) drop(g %*% b), numeric(length(b)))
  if (s$axial) copies <- cbind(copies, -copies)
  copies[, which.max(crossprod(a, copies))]
}

# Points on the great circle between two unit vectors
#' @keywords internal
.path <- function(a, b, n = 12L) {
  t <- seq(0, 1, length.out = n)
  p <- outer(1 - t, a) + outer(t, b)
  p / sqrt(rowSums(p^2))
}

# Join the modes that are connected above the density `level`: between the closest
# observations of two clusters, the density never falls below the level.
# Returns the (lowest) number of the joined mode for each of the K modes.
#' @keywords internal
.join_modes <- function(s, h, cluster, K, level, max_pairs = 50L) {
  id <- seq_len(K)
  found <- sort(unique(cluster))
  for (a in found) {
    for (b in found[found > a]) {
      if (id[a] == id[b]) next
      i <- which(cluster == a)
      j <- which(cluster == b)
      d <- lapply(s$sym, function(g) tcrossprod(s$v[i, , drop = FALSE], tcrossprod(s$v[j, , drop = FALSE], g)))
      d <- do.call(pmax, if (s$axial) lapply(d, abs) else d)
      closest <- order(d, decreasing = TRUE)[seq_len(min(max_pairs, length(d)))]
      pairs <- arrayInd(closest, c(length(i), length(j)))
      
      for (p in seq_len(nrow(pairs))) {
        from <- s$v[i[pairs[p, 1]], ]
        to <- .nearest_copy(from, s$v[j[pairs[p, 2]], ], s)
        if (min(.mode_density(.path(from, to), s, h)) >= level) {
          id[id == id[a] | id == id[b]] <- min(id[a], id[b])
          break
        }
      }
    }
  }
  id
}
