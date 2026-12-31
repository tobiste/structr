# Unit vectors of any spherical object (or a numeric vector) as a plain n x 3 matrix
#' @keywords internal
.unit_vectors <- function(x) {
  v <- if (is.spherical(x)) unclass(Vec3(x)) else matrix(x, ncol = 3)
  v <- unname(v)
  v / sqrt(rowSums(v^2))
}

# Two unit vectors (rows) that form a right-handed system with the unit vector `center`
#' @keywords internal
.tangent_axes <- function(center) {
  u <- svd(center, nu = 3)$u[, 2]
  rbind(u, cross(center, u), deparse.level = 0)
}

# Coordinates (radians) of the unit vectors `v` in the tangent plane at `center`
#' @keywords internal
.to_tangent <- function(v, center, axes) {
  w <- v %*% t(axes)
  s <- sqrt(rowSums(w^2))
  angle <- atan2(s, drop(v %*% center))
  # the direction towards the antipode of `center` is arbitrary
  w[s == 0, 1] <- 1
  w * angle / ifelse(s == 0, 1, s)
}

# Ellipse on the sphere with semi-axes `radii` (radians) along the two rows of
# `axes`, as `n` vectors in order. The first and the last vector are identical.
#' @keywords internal
.sphere_ellipse <- function(center, axes, radii, n) {
  theta <- seq(0, 2 * pi, length.out = n)
  w <- cbind(radii[1] * cos(theta), radii[2] * sin(theta))
  rho <- sqrt(rowSums(w^2))
  sinc <- ifelse(rho == 0, 1, sin(rho) / rho)
  as.Vec3(outer(cos(rho), center) + sinc * w %*% axes)
}

# Projected mean of the unit vectors `v`, each counted `w` times
#' @keywords internal
.boot_mean <- function(v, axial, w = rep(1, nrow(v))) {
  if (axial) {
    eigen(base::crossprod(v, w * v), symmetric = TRUE)$vectors[, 1]
  } else {
    m <- colSums(w * v)
    m / sqrt(sum(m^2))
  }
}


#' Bootstrapped confidence ellipse
#'
#' Bootstrapped projected mean with percentile confidence region and hypothesis tests
#'
#' @details The data are resampled with replacement `n_iter` times. The region
#' is centered on the projected mean of `x` and contains \eqn{1 - \alpha} of the
#' bootstrapped means, based on their Mahalanobis distance in the tangent space
#' at the center (Davis and Titus, 2017, Sections 5.3 and 5.5).
#'
#' @note The user should check that the bootstrapped means (`boot`) form a tight
#' ellipsoidal cluster, before taking such a region seriously. The regions tend to
#' be too small for small samples (Davis and Titus, 2017, Section 5.6).
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`
#' @param n_iter integer. Number of bootstrap iterations (`10000` by default).
#' @param alpha numeric. Level of significance \eqn{\alpha} (`0.05` by default).
#' @param res integer. Number of vectors along the boundary of the
#' (1 - `alpha`) * 100% percentile region. No boundary is returned if `0`.
#' @param isotropic logical. If `TRUE`, forces the inverse covariance to the identity matrix and hence the region to be circular.
#' @param axial logical. Whether `x` are axes (`TRUE`) or directed vectors
#' (`FALSE`). By default, only `"Ray"` objects are directed.
#' @param bootstrap logical. Set to `FALSE` if `x` already contains bootstrapped
#' estimates, e.g. the principal stress axes of resampled fault data. Then `x`
#' is not resampled and the region contains \eqn{1 - \alpha} of `x`.
#'
#' @returns object of class `"confidence_region"`, a list with
#' \describe{
#' \item{`center`}{Projected mean of `x`, in the class of `x`}
#' \item{`cov_inv`}{Inverse covariance matrix in the tangent space, which is the identity if `isotropic` is `TRUE`}
#' \item{`rotation`}{Rotation matrix. The rows are the center and the two axes of the tangent space.}
#' \item{`quantiles`}{Quantiles of the Mahalanobis distance of the bootstrapped means}
#' \item{`pvalue`}{p-value of each bootstrapped mean, i.e. the fraction of bootstrapped means that are farther from `center`}
#' \item{`pvalue.FUN`}{Function that gives the p-value for the null-hypothesis that the given vector (spherical object) is the mean}
#' \item{`angles`}{Semi-axes of the confidence ellipse, in ascending order (in radians if `x` is a `"Vec3"` object, in degrees if otherwise.)}
#' \item{`ellipse`}{Confidence ellipse given as `"Vec3"` object with `res` vectors. For planes, these are the poles.}
#' \item{`boot`}{Bootstrapped means as `"Vec3"` object}
#' }
#' @export
#'
#' @family confidence
#'
#' @references Davis, J. R., & Titus, S. J. (2017). Modern methods of analysis
#' for three-dimensional orientational data. Journal of Structural Geology,
#' 96, 65–89. \doi{10.1016/j.jsg.2017.01.002}
#' @source modified after `geologyGeometry` (J.R. Davis): http://www.joshuadavis.us/software/
#'
#' @examples
#' set.seed(20250411)
#' ce <- confidence_ellipse(example_lines, n_iter = 1000)
#'
#' # Do the bootstrapped means form an ellipsoidal cluster?
#' plot(example_lines, col = "grey")
#' points(ce$boot, pch = 16, cex = 0.3)
#' stereo_confidence(ce, col = "red")
#'
#' # Hypothesis testing (reject if p-value < alpha):
#' ce$pvalue.FUN(Line(90, 0))
confidence_ellipse <- function(x, n_iter = 10000L, alpha = 0.05, res = 512L, isotropic = FALSE,
                               axial = !is.Ray(x), bootstrap = TRUE) {
  stopifnot(
    is.Vec3(x) | is.Line(x) | is.Ray(x) | is.Plane(x),
    alpha > 0, alpha < 1
  )
  
  v <- .unit_vectors(x)
  v <- v[stats::complete.cases(v), , drop = FALSE]
  n <- nrow(v)
  if (n < 3) stop("At least 3 observations are needed")
  
  center <- .boot_mean(v, axial)
  boot <- if (bootstrap) {
    t(replicate(n_iter, .boot_mean(v, axial, tabulate(sample.int(n, replace = TRUE), n))))
  } else {
    v
  }
  
  # axes are represented by the vector that is closer to the center
  align <- function(u) {
    if (axial) u * ifelse(drop(u %*% center) < 0, -1, 1) else u
  }
  boot <- align(boot)
  
  axes <- .tangent_axes(center)
  w <- .to_tangent(boot, center, axes)
  cov_inv <- if (isotropic) diag(2) else solve(base::crossprod(w) / nrow(w))
  
  # Mahalanobis distance from the center
  distance <- function(w) sqrt(rowSums((w %*% cov_inv) * w))
  d <- distance(w)
  cdf <- stats::ecdf(d)
  pvalue.FUN <- function(u) {
    1 - cdf(distance(.to_tangent(align(.unit_vectors(u)), center, axes)))
  }
  
  eig <- eigen(cov_inv, symmetric = TRUE)
  radii <- stats::quantile(d, 1 - alpha, names = FALSE) / sqrt(eig$values)
  
  probs <- c(q000 = 0, q025 = 0.25, q050 = 0.5, q075 = 0.75, q095 = 0.95, q099 = 0.99, q100 = 1)
  
  structure(
    list(
      center = Spherical(as.Vec3(center), class(x)[1]),
      cov_inv = cov_inv,
      rotation = as.Rotation(rbind(center, axes, deparse.level = 0)),
      quantiles = stats::setNames(stats::quantile(d, probs, names = FALSE), names(probs)),
      pvalue = 1 - cdf(d),
      pvalue.FUN = pvalue.FUN,
      angles = if (is.Vec3(x)) radii else rad2deg(radii),
      ellipse = if (res > 0) .sphere_ellipse(center, t(eig$vectors) %*% axes, radii, res),
      boot = as.Vec3(boot)
    ),
    class = "confidence_region"
  )
}


#' Confidence region for Fisher statistics
#'
#' Circle of angular radius \eqn{\alpha} around the mean vector \eqn{\mu}.
#'
#' @param mu Mean vector. Object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"` with one row.
#' @param alpha numeric. Angular radius, e.g. from [sph_confidence_angle()]. In
#' radians if `mu` is a `"Vec3"` object, in degrees if otherwise.
#' @param n integer. Number of points along the boundary of the region
#'
#' @returns object of class `"confidence_region"`, a list with the `center` and
#' the boundary (`ellipse`) as `"Vec3"` object. For planes, the latter are the poles.
#' @export
#'
#' @family confidence
#'
#' @examples
#' set.seed(20250411)
#' x <- rvmf(n = 100, Line(120, 55), k = 10)
#' mu <- sph_mean(x)
#' alpha <- sph_confidence_angle(x)
#'
#' r1 <- fisher_confidence(mu, alpha = alpha)
#'
#' plot(x, col = "grey")
#' stereo_confidence(r1, col = "red")
fisher_confidence <- function(mu, alpha, n = 512L) {
  stopifnot(is.spherical(mu), nrow(mu) == 1L, length(alpha) == 1L)
  if (!is.Vec3(mu)) alpha <- deg2rad(alpha)
  center <- drop(.unit_vectors(mu))
  
  structure(
    list(
      center = mu,
      ellipse = .sphere_ellipse(center, .tangent_axes(center), c(alpha, alpha), n)
    ),
    class = "confidence_region"
  )
}

#' Confidence region for Bingham statistics
#'
#' Bingham confidence ellipse
#'
#' @param stats Output of [bingham_statistics()] or [bingham_ellipse()]
#' @inheritParams fisher_confidence
#'
#' @family confidence
#'
#' @export
#'
#' @inherit fisher_confidence return
#'
#' @examples
#' set.seed(20250411)
#' a <- cov(iris[, 1:3])
#' x <- rbingham(100, a, "Line")
#' plot(x, col = "grey")
#' stereo_confidence(bingham_confidence(bingham_statistics(x)), col = "red")
#'
#' stereoplot()
#' points(example_planes, col = "grey", pch = 16)
#' stereo_confidence(bingham_confidence(bingham_statistics(example_planes)), col = "red")
bingham_confidence <- function(stats, n = 512L) {
  # `gamma` of bingham_ellipse() is always in degrees, `a95` of
  # bingham_statistics() is in radians for "Vec3" objects
  radii <- if (!is.null(stats[["gamma"]])) {
    deg2rad(stats[["gamma"]])
  } else if (is.Vec3(stats$mu)) {
    stats[["a95"]]
  } else {
    deg2rad(stats[["a95"]])
  }
  stopifnot(length(radii) == 2L)
  
  structure(
    list(
      center = stats$mu,
      ellipse = .sphere_ellipse(drop(.unit_vectors(stats$mu)), .unit_vectors(stats$axes), radii, n)
    ),
    class = "confidence_region"
  )
}

#' Axial Cross Moments
#'
#' @details For the unit vectors \eqn{\mathbf{x}_k} and the Eigenvectors \eqn{\mathbf{\nu}_i}, the moments are \deqn{
#' m_{ij} = \frac{1}{n} \sum_{k=1}^{n}
#' \left( \mathbf{x}_k \cdot \mathbf{\nu}_i \right)^2
#' \left( \mathbf{x}_k \cdot \mathbf{\nu}_j \right)^2 , \qquad i, j = 1, 2, 3
#' }
#'
#' @inheritParams sph_mean
#' @param nu Three Eigenvectors \eqn{\nu} (object of class `Spherical`). See [ot_eigen()] for details
#'
#' @returns 3 x 3 matrix
#' @export
#'
#' @examples
#' x <- example_planes
#' axial_cross_moments(x, ot_eigen(x)$vectors)
axial_cross_moments <- function(x, nu) {
  P2 <- (.unit_vectors(x) %*% t(.unit_vectors(nu)))^2 # n x 3
  base::crossprod(P2) / nrow(P2)
}

#' Confidence ellipse of an Eigenvector of the orientation tensor
#'
#' @details Large-sample (central limit theorem) approximation: the angle of the
#' sample eigenvector \eqn{\nu_i} toward \eqn{\nu_j} is approximately normal with
#' variance \eqn{m_{ij} / (n (\lambda_i - \lambda_j)^2)}, with
#' \eqn{m_{ij} = \text{mean}((x \cdot \nu_i)^2 (x \cdot \nu_j)^2)}.
#' The semi-angles of the region are
#' \deqn{\arcsin\left(\sqrt{\frac{\chi^2_2(\text{level}) \, m_{ij}}{n (\lambda_i - \lambda_j)^2}}\right),}
#' and 90&deg; for equal eigenvalues.
#'
#' The axes of the ellipse are the other two eigenvectors. This is exact (for large
#' samples) if the distribution is symmetric about the planes of the eigenvectors,
#' such as the Bingham distribution, and an approximation for skewed data.
#'
#' For rotationally symmetric data, the region is the cone of Fisher et al.
#' (1987, eq. 6.11-6.13). Under the Bingham model with concentrations
#' \eqn{\kappa_i}, \eqn{m_{ij} / (\lambda_i - \lambda_j)^2} tends to
#' \eqn{1 / (2 \Delta_{ij})} with
#' \eqn{\Delta_{ij} = (\kappa_i - \kappa_j)(\lambda_i - \lambda_j)}, which gives the
#' semi-axes \eqn{\sqrt{\chi^2_2(\text{level}) / (2 n \Delta_{ij})}}
#' of Bingham (1974, eq. 7.24).
#'
#' @param lambda numeric. Eigenvalues of the orientation tensor (scaled to trace 1), descending. See [ot_eigen()] for details
#' @param nu Corresponding Eigenvectors. Object of class `Spherical`. See [ot_eigen()] for details
#' @param cross_moments 3x3 matrix (see [axial_cross_moments()])
#' @param n integer. Sample size
#' @param level numeric. Confidence level (\eqn{1-\alpha}). Default is `0.95`
#' @param which integer. Index of the Eigenvector the ellipse is centered on.
#' One of `1` (the default), `2` or `3`.
#'
#' @family confidence
#'
#' @source modified after the python package `apsg` (v.2.0.6) by O. Lexa
#'
#' @references
#' Bingham, C. (1974). An antipodally symmetric distribution on the sphere. Annals of Statistics, 2, 1201–1225.
#'
#' Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987).
#' Statistical Analysis of Spherical Data. Cambridge: Cambridge University Press.
#'
#' @export
#'
#' @returns list with the center `mu`, the confidence `level`, the `axes` of the ellipse,
#' and the corresponding semi-angles `gamma` (in degrees). See [bingham_confidence()] to plot it.
#'
#' @examples
#' x <- example_planes
#' t <- ot_eigen(x)
#' m <- axial_cross_moments(x, t$vectors)
#' r4 <- bingham_ellipse(lambda = t$values, nu = t$vectors, cross_moments = m, n = nrow(x))
#' print(r4)
#'
#' stereoplot()
#' points(x, col = "grey", pch = 16)
#' stereo_confidence(bingham_confidence(r4), col = "red")
bingham_ellipse <- function(lambda, nu, cross_moments, n, level = 0.95, which = 1L) {
  nu <- Vec3(nu)
  stopifnot(
    length(lambda) == 3L, nrow(nu) == 3L, all(dim(cross_moments) == 3L),
    length(which) == 1L, which %in% 1:3
  )
  
  other <- setdiff(1:3, which)
  variance <- cross_moments[which, other] / (n * (lambda[which] - lambda[other])^2)
  arg <- sqrt(stats::qchisq(level, df = 2) * variance)
  arg[lambda[which] == lambda[other]] <- 1 # equal eigenvalues
  
  list(
    mu = nu[which, ],
    level = level,
    axes = nu[other, ],
    gamma = rad2deg(asin(pmin(arg, 1)))
  )
}
