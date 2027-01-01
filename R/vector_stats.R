## Needs vector_math.R (.as_rows, .is_vector, .is_axis, .same_class, vsum) and
## confidence.R (.unit_vectors).

# Resultant --------------------------------------------------------------------

#' (Mean) Resultant of a Set of Vectors
#'
#' The vectors are taken as they are, i.e. they are neither normalized nor
#' treated as axes.
#'
#' @param x numeric. Can be three element vector or a three column array
#' @param w numerical vector of weights, one for each row of `x`.
#' @param mean logical. Whether the mean resultant (`TRUE`) or resultant
#' (`FALSE`, the default) is returned.
#' @returns matrix with one row
#' @noRd
#' @examples
#' x <- rvmf(100, mu = Line(120, 50), k = 5) |> Vec3()
#' vresultant(x, mean = FALSE)
#' vresultant(x, mean = TRUE)
vresultant <- function(x, w = NULL, mean = FALSE, na.rm = TRUE) {
  x <- .as_rows(x)
  w <- if (is.null(w)) rep(1, nrow(x)) else as.numeric(w)
  stopifnot(length(w) == nrow(x))
  
  if (isTRUE(na.rm)) {
    ok <- stats::complete.cases(x, w)
    x <- x[ok, , drop = FALSE]
    w <- w[ok]
  }
  
  R <- vsum(x * w)
  if (mean) R / sum(w) else R
}

# Everything that the estimators below need:
#   v     unit vectors (n x 3 matrix), axes point to the side of the mean
#   p     weights with the sum 1
#   n     effective sample size, the number of vectors if all weights are equal
#   Rbar  mean resultant length
#   mu    mean direction (unit vector)
#' @keywords internal
.vec_stats <- function(x, w = NULL, na.rm = TRUE) {
  stopifnot(.is_vector(x))
  v <- .unit_vectors(x)
  w <- if (is.null(w)) rep(1, nrow(v)) else as.numeric(w)
  if (length(w) != nrow(v)) stop("`w` must have one element for each observation", call. = FALSE)
  if (any(w < 0, na.rm = TRUE)) stop("`w` must not be negative", call. = FALSE)
  
  if (isTRUE(na.rm)) {
    ok <- stats::complete.cases(v, w)
    v <- v[ok, , drop = FALSE]
    w <- w[ok]
  }
  if (isTRUE(sum(w) == 0)) stop("There are no observations, or all weights are zero", call. = FALSE)
  
  p <- w / sum(w)
  if (.is_axis(x)) v <- .align_signs(v, p)
  
  xbar <- colSums(p * v)
  Rbar <- sqrt(sum(xbar^2))
  if (isTRUE(Rbar > 1 - 1e-14)) Rbar <- 1 # identical vectors, except for rounding errors
  
  list(v = v, p = p, n = 1 / sum(p^2), Rbar = Rbar, mu = xbar / Rbar)
}

# x and -x are the same axis. Choose the signs that give the longest resultant,
# i.e. all axes are less than 90 degrees from their mean.
#' @keywords internal
.align_signs <- function(v, p, max_starts = 20L) {
  if (anyNA(v) || anyNA(p)) return(v)
  
  # signs relative to `u`, repeated with the resultant as the new `u`
  align <- function(u) {
    s <- 0
    for (i in 1:100) {
      s_new <- ifelse(drop(v %*% u) < -1e-12, -1, 1)
      if (identical(s_new, s)) break
      s <- s_new
      u <- colSums(p * s * v)
    }
    list(v = s * v, u = u, R = sqrt(sum(u^2)))
  }
  
  # start with the given signs, and with the principal axis
  best <- align(colSums(p * v))
  principal <- align(eigen(base::crossprod(v, p * v), symmetric = TRUE)$vectors[, 1])
  if (principal$R > best$R + 1e-12) best <- principal
  
  # If all axes are less than 45 degrees from the mean, there is no better solution.
  # Otherwise, also start with some of the axes
  if (min(best$v %*% best$u) < best$R * sqrt(0.5)) {
    starts <- unique(round(seq(1, nrow(v), length.out = min(nrow(v), max_starts))))
    for (i in starts) {
      other <- align(v[i, ])
      if (other$R > best$R + 1e-12) best <- other
    }
  }
  best$v
}

# Mean resultant length
#' @keywords internal
mrl <- function(x, w = NULL, na.rm = TRUE) .vec_stats(x, w, na.rm)$Rbar

# Angle in radians to the unit used for the class of `x`
#' @keywords internal
.angle_unit <- function(angle, x) if (is.Vec3(x)) angle else rad2deg(angle)

# Radius of a cone that covers everything, in radians
#' @keywords internal
.max_cone <- function(x) if (.is_axis(x)) pi / 2 else pi

# Standard error in radians, `s` is the output of .vec_stats()
#' @keywords internal
.std_error <- function(s) {
  if (isTRUE(s$n < 25 - 1e-6)) {
    warning("The standard error might not be a good estimator for n < 25", call. = FALSE)
  }
  d <- max(1 - sum(s$p * drop(s$v %*% s$mu)^2), 0)
  sqrt(d / (s$n * s$Rbar^2))
}

# Estimators -------------------------------------------------------------------

#' Statistical Estimators of the Distribution of a Set of Vectors
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
#'  rows are the observations and the columns are the coordinates.
#' @param w numeric. Optional weights, one for each observation. Only their ratios
#' matter, i.e. `w` and `10 * w` give the same result.
#' @param alpha numeric. Significance level for the confidence angle (default is 0.05 for a 95% confidence angle).
#' @param na.rm logical. Whether observations with `NA` values (also in `w`) should be removed before the computation proceeds.
#'
#' @seealso [projected_mean()] for projected mean, [geodesic_mean_line()] and [geodesic_mean_pair()] for the geodesic mean of lines and pairs, respectively,
#' or [geodesic_mean()] and [geodesic_var()] as a convenience wrapper for all spherical data types.
#'
#' @name stats
#' @details
#'  These statistical estimators are based on the mean resultant vector of a set of \eqn{n} unit vectors \eqn{x_1, \ldots, x_n}
#'  \deqn{\bar{\mathbf{x}} = \frac{1}{n} \sum_{i=1}^{n} \mathbf{x}_i}
#'  and its length, the mean resultant length
#'  \deqn{\bar{R} = ||\bar{\mathbf{x}}|| = \sqrt{\bar{x}^2 + \bar{y}^2 + \bar{z}^2}}
#'
#'  `"Vec3"` objects are normalized to unit length. To weight them by their length, use `w = vector_length(x)`.
#'
#' **Lines and planes** are axes, i.e. \eqn{\mathbf{x}} and \eqn{-\mathbf{x}} are the same observation. The signs are chosen so that
#' the resultant is as long as possible. Hence, almost horizontal lines that plunge in opposite directions do not cancel out.
#' For axes, \eqn{\bar{R}} is never less than 0.5, and the estimators are only meaningful if the data are concentrated about one axis.
#' Otherwise, use [projected_mean()], [bingham_statistics()] or [bingham_ellipse()]. To treat lines as
#' directed, convert them using [Ray()] or [Vec3()].
#'
#' **Weights:** the mean resultant is \eqn{\sum w_i \mathbf{x}_i / \sum w_i}, and \eqn{n} is the effective
#' sample size \eqn{(\sum w_i)^2 / \sum w_i^2}, which is the number of observations if all weights are equal.
#'
#' `sph_mean` returns the spherical mean of a set of vectors
#' (object of class of `x`), that is the maximum likelihood estimate of the mean direction of a von Mises-Fisher distribution:
#' \deqn{\mu = \frac{\bar{\mathbf{x}}}{\bar{R}}}
#'
#' `sph_var` returns the spherical variance (numeric).
#' \deqn{S = 1 - \bar{R}}
#'
#' `sph_sd` returns the spherical standard deviation (numeric) given as the half
#' apical angle of a cone about the mean vector. In radians if `x` is a `"Vec3"` object, and in degrees otherwise.
#'   \deqn{s = \sqrt{\log(1 / \bar{R}^2)}}
#'
#' `delta` returns the half apical angle of the cone containing ~63% of the data
#' (in radians if `x` is a `"Vec3"` object, and in degrees otherwise). For concentrated data, it approaches the angular standard
#' deviation (`"csd"`) of [fisher_statistics()].
#' \deqn{\delta = \arccos(\bar{R})}
#'
#' `rdegree` returns the degree of preferred orientation. It ranges from 0 (uniform distribution) to 1 (identical) for lines and planes.
#' For rays and vectors, it is negative if \eqn{\bar{R} < 0.5}.
#' \deqn{r = \frac{2 R - n}{n} = 2 \bar{R} - 1}
#' where \eqn{R = n \bar{R}} is the resultant length.
#'
#' `sd_error` returns the spherical standard error (numeric), in radians if `x` is a `"Vec3"` object, and in degrees otherwise.
#' A warning is given if \eqn{n < 25}, because the value might not be a good estimator.
#' \deqn{\text{SDE} = \sqrt{\frac{1 - \frac{1}{n} \sum_{i=1}^{n} (\mu \cdot \mathbf{x}_i)^2}{n \bar{R}^2}}}
#'
#' `sph_confidence_angle` returns the half-apical angle \eqn{q} of the \eqn{100(1-\alpha)\%} confidence cone about the
#' mean \eqn{\mu} (in radians if `x` is a `"Vec3"` object, and in degrees otherwise). It assumes a large sample from a distribution that is
#' symmetric about its mean direction.
#' \deqn{q = \arcsin(\sqrt{-\log(\alpha)} \cdot \text{SDE})}
#' If the data are so dispersed that \eqn{q} does not exist, the cone covers everything: 90&deg; for lines and planes, and 180&deg; for rays and vectors.
#'
#' `estimate_k` returns the estimated concentration of the von Mises-Fisher distribution \eqn{\hat{\kappa}}, using the approximation by Banerjee et al. (2005).
#'  \deqn{\hat{\kappa} = \frac{\bar{R}(p - \bar{R}^2)}{1 - \bar{R}^2}}
#'  where \eqn{p} is the dimension of the data (3 for spherical data).
#'
#' @references
#' Banerjee, A., Dhillon, I. S., Ghosh, J., & Sra, S. (2005). Clustering on the unit hypersphere using von Mises-Fisher distributions.
#' Journal of Machine Learning Research, 6, 1345–1382.
#'
#' Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). Statistical Analysis of Spherical Data. Cambridge University Press.
#'
#' Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of directional statistics, 1975-1988.
#' International Statistical Review, 57(3), 261–294.
#'
#' Mardia, K. V., & Jupp, P. E. (1999). Directional Statistics. John Wiley & Sons Ltd. ISBN 978-0-471-95333-3.
#'
#' @examples
#' set.seed(20250411)
#' x <- rvmf(100, mu = Line(120, 50), k = 5)
#' sph_mean(x)
#' sph_sd(x)
#' sph_var(x)
#' delta(x)
#' rdegree(x)
#' sd_error(x)
#' sph_confidence_angle(x)
#' estimate_k(x)
#'
#' # weights:
#' x2 <- Line(c(0, 0), c(0, 90))
#' sph_mean(x2)
#' sph_mean(x2, w = c(1, 2))
#' sph_var(x2)
#' sph_var(x2, w = c(1, 2))
#'
#' # lines are axes, rays are directed:
#' sph_mean(Line(c(0, 180), c(5, 5)))
#' sph_mean(Ray(c(0, 180), c(5, 5)))
NULL

#' @rdname stats
#' @export
sph_mean <- function(x, w = NULL, na.rm = TRUE) {
  s <- .vec_stats(x, w, na.rm)
  if (isTRUE(s$Rbar < 1e-12)) {
    warning("The vectors cancel each other out, their mean direction is undefined", call. = FALSE)
    s$mu[] <- NA_real_
  }
  .same_class(s$mu, x)
}

#' @rdname stats
#' @export
sph_sd <- function(x, w = NULL, na.rm = TRUE) {
  .angle_unit(sqrt(-2 * log(mrl(x, w, na.rm))), x)
}

#' @rdname stats
#' @export
sph_var <- function(x, w = NULL, na.rm = TRUE) {
  1 - mrl(x, w, na.rm)
}

#' @rdname stats
#' @export
sph_confidence_angle <- function(x, w = NULL, alpha = 0.05, na.rm = TRUE) {
  stopifnot(alpha > 0, alpha < 1)
  sin_q <- sqrt(-log(alpha)) * .std_error(.vec_stats(x, w, na.rm))
  .angle_unit(if (isTRUE(sin_q >= 1)) .max_cone(x) else asin(sin_q), x)
}

#' @rdname stats
#' @export
rdegree <- function(x, w = NULL, na.rm = TRUE) {
  2 * mrl(x, w, na.rm) - 1
}

#' @rdname stats
#' @export
sd_error <- function(x, w = NULL, na.rm = TRUE) {
  .angle_unit(.std_error(.vec_stats(x, w, na.rm)), x)
}

#' @rdname stats
#' @export
delta <- function(x, w = NULL, na.rm = TRUE) {
  .angle_unit(acos(mrl(x, w, na.rm)), x)
}

#' @rdname stats
#' @param p integer. Number of parameters in the data space (2 for circle, 3 for a sphere)
#' @export
estimate_k <- function(x, w = NULL, na.rm = TRUE, p = 3L) {
  Rbar <- mrl(x, w, na.rm)
  Rbar * (p - Rbar^2) / (1 - Rbar^2)
}


#' Fisher's Statistics
#'
#' Estimates concentration parameter, angular standard deviation, and
#' confidence limit.
#'
#' @inheritParams sph_mean
#' @param conf.level numeric. Level of confidence.
#'
#' @details With the resultant length \eqn{R} of \eqn{n} unit vectors:
#' \deqn{k = \frac{n - 1}{n - R}, \quad
#' \cos \alpha = 1 - \frac{n - R}{R} \left( \left( \frac{1}{1 - \text{conf.level}} \right)^{\frac{1}{n - 1}} - 1 \right)}
#' Lines and planes, and weights are treated as explained in [sph_mean()].
#'
#' @returns list, with
#' \describe{
#' \item{`"mu"`}{Mean vector}
#' \item{`"k"`}{estimated concentration parameter \eqn{\kappa} for the von Mises-Fisher
#' distribution. `Inf` if all vectors are identical.}
#' \item{`"csd"`}{estimated angular standard deviation enclosing 63% of the orientation data (\eqn{81^\circ / \sqrt{k}}).}
#' \item{`"csd_2s"`}{estimated angle enclosing 95% of the orientation data (\eqn{140^\circ / \sqrt{k}}).}
#' \item{`"alpha"`}{Confidence limit for given `conf.level`. If the data are too dispersed, the cone covers everything:
#' 90&deg; for lines and planes, and 180&deg; for rays and vectors.}
#' }
#' All angles are in radians if `x` is a `"Vec3"` object, and in degrees otherwise.
#'
#' @export
#'
#' @examples
#' set.seed(20250411)
#' x <- rvmf(100, mu = Line(120, 50), k = 5)
#' fisher_statistics(x)
fisher_statistics <- function(x, w = NULL, conf.level = 0.95, na.rm = TRUE) {
  stopifnot(conf.level > 0, conf.level < 1)
  s <- .vec_stats(x, w, na.rm)
  n <- s$n
  Rbar <- s$Rbar
  
  k <- (n - 1) / (n * (1 - Rbar)) # Fisher's kappa approximation
  cos_a <- 1 - (1 - Rbar) / Rbar * ((1 - conf.level)^(-1 / (n - 1)) - 1)
  alpha <- min(acos(max(cos_a, -1)), .max_cone(x))
  
  list(
    mu = sph_mean(x, w, na.rm),
    k = k,
    csd = .angle_unit(deg2rad(81) / sqrt(k), x), # 63%
    csd_2s = .angle_unit(deg2rad(140) / sqrt(k), x), # 95%
    alpha = .angle_unit(alpha, x)
  )
}


#' Statistics of a Bingham Distribution
#'
#' @inheritParams sph_mean
#'
#' @details The concentrations and confidence angles follow from the eigenvalues
#' \eqn{\lambda_1 \ge \lambda_2 \ge \lambda_3} of the orientation tensor (scaled to trace 1):
#' \deqn{k_\text{max} = \frac{1 + \lambda_1}{2 \lambda_3}, \quad
#' k_\text{min} = \frac{1 + \lambda_1}{2 \lambda_2}, \quad
#' \alpha_{95} = \frac{140^\circ}{\sqrt{k n}}}
#' The confidence angles hold for concentrated data only and are too small for
#' dispersed data. Use [bingham_ellipse()] for the latter. If there are weights, \eqn{n} is the effective
#' sample size, see [sph_mean()].
#'
#' @return list
#' \describe{
#'  \item{`"mu"`}{Maximum concentration vector}
#'  \item{`"axes"`}{Axes of the Bingham ellipse: the intermediate and the minimum concentration vector}
#'  \item{`"k"`}{two-element vector containing the estimates for the maximum (\eqn{k_\text{max}}) and minimum concentration (\eqn{k_\text{min}}).}
#'  \item{`"a95"`}{two-element vector containing the semi-angles of the 95% confidence ellipse along `axes`, i.e.
#'  the maximum and the minimum. In radians when `x` is an object of class `"Vec3"`, otherwise in degrees.}
#'  \item{`"beta"`}{The shape factor of the distribution given by the ratio \eqn{\frac{k_\text{min}}{k_\text{max}}}.}
#'  }
#'
#' @export
#'
#' @seealso [inertia_tensor.spherical()], [bingham_confidence()]
#'
#' @source Borradaile, G. (2003). Spherical-Orientation Data. In: Statistics of
#' Earth Science Data. Springer, Berlin, Heidelberg. https://doi.org/10.1007/978-3-662-05223-5_10
#'
#' @examples
#' set.seed(1234)
#' x <- rfb(100, mu = Line(120, 50), k = 15, A = diag(c(-5, 0, 5)))
#' bingham_statistics(x)
bingham_statistics <- function(x, w = NULL, na.rm = TRUE) {
  s <- .vec_stats(x, w, na.rm)
  
  eig <- eigen(base::crossprod(s$v, s$p * s$v), symmetric = TRUE)
  lambda <- ifelse(eig$values < 1e-14, 0, eig$values) # rounding errors
  k <- (1 + lambda[1]) / (2 * lambda[2:3]) # min, max
  a95 <- deg2rad(140) / sqrt(k * s$n) # max, min
  
  mu <- as.Vec3(eig$vectors[, 1])
  axes <- as.Vec3(t(eig$vectors[, 2:3]))
  if (!is.Vec3(x)) {
    mu <- Line(mu)
    axes <- Line(axes)
  }
  
  list(mu = mu, axes = axes, k = rev(k), a95 = .angle_unit(a95, x), beta = k[1] / k[2])
}


# Clusters ---------------------------------------------------------------------

#' Cluster Spherical Data
#'
#' Finds `k` groups of clusters using the angular distance matrix
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or `"Fault"`,
#' where the rows are the observations and the columns are the coordinates.
#' @param k integer. Number of desired clusters. Optional for `method = "modes"`, which otherwise finds the number itself.
#' @param method character. Clustering method to be applied. Currently implemented are
#' \describe{
#'  \item{`"hclust"`}{Hierarchical Clustering using [stats::hclust()], the default)}
#'  \item{`"kmeans"`}{K-Means Clustering using [stats::kmeans()])}
#'  \item{`"pam"`}{Partitioning Around Medoids using [cluster::pam()]}
#'  \item{`"agnes"`}{Agglomerative hierarchical clustering using [cluster::agnes()]}
#'  \item{`"diana"`}{Divisive hierarchical clustering using [cluster::diana()]}
#'  \item{`"clara"`}{Clustering Large Applications using [cluster::clara()]}
#'  \item{`"fanny"`}{Fuzzy Analysis Clustering using [cluster::fanny()]}
#'  \item{`"modes"`}{Modes of the density after Schaeben (1984) using [sph_cluster_modes()]. If `k` is given, the
#'  bandwidth is in the middle of the widest range that gives `k` modes.}
#' }
#' @param ... optional arguments passed to cluster algorithm.
#'
#' @details `"kmeans"` and `"clara"` need coordinates instead of distances. They use the unit vectors
#' \eqn{\mathbf{x}} for rays and vectors, and the products \eqn{\mathbf{x} \mathbf{x}^\mathsf{T}} for lines and planes
#' (which are the same for \eqn{\mathbf{x}} and \eqn{-\mathbf{x}}). For pairs and faults, the coordinates are the
#' distances to all other observations.
#'
#' @importFrom cluster diana agnes pam clara fanny
#' @importFrom stats kmeans hclust
#'
#' @seealso [sph_dist()], [sph_cluster_modes()]
#'
#' @returns output of applied cluster function. The element `cluster` gives the cluster of each observation.
#' @export
#'
#' @examples
#' set.seed(20250411)
#' x1 <- rvmf(100, mu = Line(90, 0), k = 20)
#' x2 <- rvmf(100, mu = Line(0, 0), k = 20)
#' x3 <- rvmf(100, mu = Line(0, 90), k = 20)
#' x123 <- rbind(x1, x2, x3)
#' cl <- sph_cluster(x123, k = 3)
#' plot(x123, col = cl$cluster)
#'
#' # find the number of clusters
#' sph_cluster(x123, method = "modes")$size
#'
#' sph_cluster(simongomez, k = 3)
sph_cluster <- function(x, k = NULL, method = c("hclust", "kmeans", "diana", "agnes", "pam", "clara", "fanny", "modes"), ...) {
  method <- match.arg(method)
  if (method == "modes") {
    args <- list(...)
    if (!is.null(k)) {
      if (!is.null(args$hw)) stop("Use either `k` or `hw`", call. = FALSE)
      args$hw <- .hw_for_k(x, k, args$group)
    }
    return(do.call(sph_cluster_modes, c(list(x), args)))
  }
  if (is.null(k)) stop("`k` is missing. Only `method = \"modes\"` finds the number of clusters", call. = FALSE)
  
  res <- switch(method,
                hclust = v_hcut(sph_dist(x), k = k, FUN = stats::hclust, ...),
                diana = v_hcut(sph_dist(x), k = k, FUN = cluster::diana, ...),
                agnes = v_hcut(sph_dist(x), k = k, FUN = cluster::agnes, ...),
                kmeans = stats::kmeans(.cluster_coords(x), centers = k, ...),
                pam = cluster::pam(sph_dist(x), k = k, ...),
                clara = cluster::clara(.cluster_coords(x), k = k, ...),
                fanny = cluster::fanny(sph_dist(x), k = k, ...)
  )
  # the name used by the cluster package
  if (is.null(res[["cluster"]])) res$cluster <- res[["clustering"]]
  res
}

#' @keywords internal
v_hcut <- function(x, k, FUN = stats::hclust, ...) {
  hc <- FUN(x, ...)
  hc$cluster <- stats::cutree(hc, k = k)
  hc$nbclust <- k
  hc$size <- tabulate(hc$cluster, nbins = k)
  class(hc) <- c(class(hc), "hcut")
  hc
}

# Coordinates whose Euclidean distance increases with the angular distance
#' @keywords internal
.cluster_coords <- function(x) {
  if (is.Pair(x)) return(as.matrix(sph_dist(x)))
  
  v <- .unit_vectors(x)
  rownames(v) <- rownames(x)
  if (.is_axis(x)) v[, rep(1:3, each = 3), drop = FALSE] * v[, rep(1:3, 3), drop = FALSE] else v
}

# Distances --------------------------------------------------------------------

#' Angular Distance Matrix for Orientation Vectors
#'
#' This function computes and returns the matrix of the angles between the rows of a data matrix.
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or `"Fault"`,
#' where the rows are the observations and the columns are the coordinates.
#' @param axial logical. Whether \eqn{\mathbf{x}} and \eqn{-\mathbf{x}} are the same, i.e. distances are
#' never more than 90&deg;. By default, `TRUE` for lines and planes, and `FALSE` for rays and vectors, as in [angle()].
#' @param group Symmetry group of the pairs or faults, see [symmetry_group()]. The distance is the
#' smallest one between equivalent orientations. By default, `"line_in_plane"` for pairs (four equivalent rotations)
#' and `"ray_in_plane"` for faults (two equivalent rotations), as in [geodesic_mean_pair()]. Use `"trivial"` to ignore the symmetry.
#' @param ... optional parameters passed to [stats::as.dist()], i.e. `diag` and `upper`
#'
#' @returns object of class [stats::dist()]. The distances are in radians for all classes of `x`.
#'
#' @name sph-dist
#'
#' @importFrom stats as.dist
#'
#' @examples
#' set.seed(20250411)
#' sph_dist(rvmf(10, mu = Line(90, 0), k = 20))
#'
#' # faults, with and without their symmetry
#' sph_dist(simongomez[1:5, ])
#' sph_dist(simongomez[1:5, ], group = "trivial")
NULL

#' @rdname sph-dist
#' @export
sph_dist <- function(x, ...) UseMethod("sph_dist")

#' @rdname sph-dist
#' @export
sph_dist.default <- function(x, axial = .is_axis(x), ...) {
  v <- .unit_vectors(x)
  rownames(v) <- rownames(x)
  
  # angle from the length of the chord, also accurate for small angles
  d <- stats::dist(v, ...)
  d[] <- 2 * asin(pmin(as.vector(d) / 2, 1))
  if (axial) d[] <- pmin(as.vector(d), pi - as.vector(d))
  attr(d, "method") <- "angular"
  d
}

#' @rdname sph-dist
#' @export
sph_dist.Pair <- function(x, group = NULL, ...) {
  if (is.null(group)) group <- if (is.Fault(x)) "ray_in_plane" else "line_in_plane"
  rs <- pair2rot(x)
  
  # trace(t(g r) q) is the sum of the products of all elements of g r and q
  elements <- function(g) t(vapply(rs, function(r) c(g %*% unclass(r)), numeric(9)))
  Q <- elements(diag(3))
  tr <- lapply(symmetry_group(group), function(g) tcrossprod(elements(g), Q))
  tr <- do.call(pmax, tr)
  
  d <- acos(pmax(pmin((tr - 1) / 2, 1), -1))
  dimnames(d) <- list(rownames(x), rownames(x))
  stats::as.dist(d, ...)
}

# Summary ----------------------------------------------------------------------

#' Summary Statistics
#'
#' Calculates the arithmetic mean, variance, 63% cone, and the confidence cone around the mean.
#'
#' @param object object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
#'  rows are the observations and the columns are the coordinates.
#' @inheritParams sph_mean
#' @param ... not used
#'
#' @returns named vector
#' @seealso [sph_mean()], [sph_var()], [delta()], and [sph_confidence_angle()]
#' @exportS3Method base::summary
#' @importFrom stats setNames
#'
#' @examples
#' set.seed(20250411)
#' summary(rvmf(100, mu = Ray(90, 20), k = 20))
summary.spherical <- function(object, w = NULL, alpha = 0.05, na.rm = TRUE, ...) {
  m <- sph_mean(object, w, na.rm)
  stats::setNames(
    c(m, sph_var(object, w, na.rm), delta(object, w, na.rm), sph_confidence_angle(object, w, alpha, na.rm)),
    c(colnames(m), "variance", "63% cone", "confidence cone")
  )
}
