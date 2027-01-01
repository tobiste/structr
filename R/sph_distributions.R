# Internal helpers -------------------------------------------------------------

# Unit vector of a single direction
#' @keywords internal
.dist_mean <- function(mu) {
  m <- .unit_vectors(mu)
  if (nrow(m) != 1L || anyNA(m)) {
    stop("`mu` must be a single vector of non-zero length", call. = FALSE)
  }
  drop(m)
}

#' @keywords internal
.check_scalar <- function(x, name, lower = -Inf) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < lower) {
    stop("`", name, "` must be a single finite number",
         if (is.finite(lower)) paste(" >=", lower),
         call. = FALSE
    )
  }
}

# Undirected data: the default of the `axial` arguments
#' @keywords internal
.dist_axial <- function(x, axial) {
  if (is.null(axial)) is.Line(x) || is.Plane(x) else isTRUE(axial)
}

# Random vectors of directed distributions: planes for a plane, rays for lines and rays
#' @keywords internal
.directed_class <- function(mu) {
  if (is.Plane(mu)) "Plane" else if (is.Line(mu) || is.Ray(mu)) "Ray" else "Vec3"
}

# 1 - cos(angle) between the unit vectors `v` (rows) and `m`, without cancellation
#' @keywords internal
.versine <- function(v, m) {
  ((v[, 1] - m[1])^2 + (v[, 2] - m[2])^2 + (v[, 3] - m[3])^2) / 2
}

# log((exp(a) + exp(b)) / 2)
#' @keywords internal
.log_mean_exp <- function(a, b) pmax(a, b) + log1p(exp(-abs(a - b))) - log(2)

# Log-density of a directed distribution; for axes the mean over both ends
#' @keywords internal
.directed_density <- function(x, f, axial, log) {
  v <- .unit_vectors(x)
  d <- if (.dist_axial(x, axial)) .log_mean_exp(f(v), f(-v)) else f(v)
  if (log) d else exp(d)
}

# Angles in radians: `q` is either a spherical object or numeric angles in the unit of `class`
#' @keywords internal
.dist_angle <- function(q, m, class, axial) {
  if (is.spherical(q)) {
    h <- .versine(.unit_vectors(q), m)
    if (axial) h <- pmin(h, 2 - h)
    2 * asin(sqrt(pmin(h / 2, 1)))
  } else if (class == "Vec3") {
    as.numeric(q)
  } else {
    deg2rad(as.numeric(q))
  }
}

# Object class that defines the unit of the angles
#' @keywords internal
.angle_class <- function(mu) if (is.spherical(mu)) class(mu)[1] else "Vec3"

#' @keywords internal
.p_out <- function(p, lower.tail, log.p) {
  p <- pmin(pmax(p, 0), 1)
  if (!lower.tail) p <- 1 - p
  if (log.p) log(p) else p
}

#' @keywords internal
.p_in <- function(p, lower.tail, log.p) {
  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p
  bad <- !is.na(p) & (p < 0 | p > 1)
  if (any(bad)) warning("NaNs produced: probabilities must be between 0 and 1", call. = FALSE)
  p[bad] <- NaN
  p
}

# Log of the integral of exp(gamma'x - lambda1 x1^2 - lambda2 x2^2 - lambda3 x3^2)
# over the unit sphere: numerical inversion of the Laplace transform (Kume & Wood
# 2005) with the trapezoidal rule on a parabola through the saddle point.
#' @importFrom stats uniroot
#' @keywords internal
.log_fb_const <- function(gamma, lambda) {
  shift <- min(lambda)
  l <- lambda - shift
  g2 <- gamma^2
  
  slope <- function(d) sum(1 / (2 * (l + d)) + g2 / (4 * (l + d)^2)) - 1
  upper <- (1.5 + sqrt(2.25 + sum(g2))) / 2
  d <- if (slope(0.5) <= 0) {
    0.5
  } else if (slope(upper) >= 0) {
    upper
  } else {
    stats::uniroot(slope, c(0.5, upper), tol = 1e-10 * upper)$root
  }
  
  h <- 0.05 / sqrt(d)
  u <- h * (0:240)
  z <- d * (1 + 1i * u)^2
  log_f <- z
  for (i in seq_along(l)) log_f <- log_f + g2[i] / (4 * (l[i] + z)) - log(l[i] + z) / 2
  
  saddle <- Re(log_f[1])
  f <- Re((1 + 1i * u) * exp(log_f - saddle))
  integral <- 2 * h * (sum(f) - f[1] / 2)
  log(2 * sqrt(pi) * d * integral) + saddle - shift
}

# log(exp(-x) * I0(x)) for x >= 0
#' @keywords internal
.log_i0 <- function(x) {
  large <- x > 1e4
  res <- 1 / (8 * x) - log(2 * pi * x) / 2
  res[!large] <- log(besselI(x[!large], 0, expon.scaled = TRUE))
  res
}

# Distribution of the angle theta (radians) from an axis or direction, given the
# log-density `log_f(theta)` averaged over the azimuth (up to a constant).
# Gauss-Legendre quadrature on panels that are narrow at both ends.
#' @keywords internal
.angle_dist <- function(log_f, axial_model = FALSE, fold = FALSE, n_panels = 300L) {
  if (axial_model) {
    max_angle <- pi / 2
    f <- log_f
  } else if (fold) {
    max_angle <- pi / 2
    f <- function(theta) .log_mean_exp(log_f(theta), log_f(pi - theta))
  } else {
    max_angle <- pi
    f <- log_f
  }
  
  gl <- pracma::gaussLegendre(10, 0, 1)
  edges <- max_angle * (1 - cos(pi * (0:n_panels) / n_panels)) / 2
  lower <- edges[-length(edges)]
  width <- diff(edges)
  
  theta <- lower + outer(width, gl$x)
  value <- f(c(theta))
  scale <- max(value)
  
  # integral over [from, from + width], for vectors
  integrate_panel <- function(from, width) {
    theta <- from + outer(width, gl$x)
    y <- exp(f(c(theta)) - scale) * sin(theta)
    drop(matrix(y, nrow = length(from)) %*% gl$w) * width
  }
  
  cum <- c(0, cumsum(integrate_panel(lower, width)))
  list(edges = edges, cum = cum, max_angle = max_angle, integrate_panel = integrate_panel)
}

#' @keywords internal
.p_angle <- function(theta, dist) {
  res <- theta
  ok <- !is.na(theta)
  th <- pmin(pmax(theta[ok], 0), dist$max_angle)
  i <- findInterval(th, dist$edges, all.inside = TRUE)
  from <- dist$edges[i]
  total <- dist$cum[length(dist$cum)]
  res[ok] <- (dist$cum[i] + dist$integrate_panel(from, th - from)) / total
  res
}

#' @keywords internal
.q_angle <- function(p, dist) {
  res <- p
  ok <- !is.na(p)
  target <- p[ok] * dist$cum[length(dist$cum)]
  i <- findInterval(target, dist$cum, all.inside = TRUE)
  from <- dist$edges[i]
  lo <- numeric(length(i))
  hi <- dist$edges[i + 1L] - from
  for (step in 1:50) { # bisection within the panel
    mid <- (lo + hi) / 2
    below <- dist$cum[i] + dist$integrate_panel(from, mid) < target
    lo[below] <- mid[below]
    hi[!below] <- mid[!below]
  }
  res[ok] <- from + (lo + hi) / 2
  res[ok][p[ok] == 0] <- 0
  res[ok][p[ok] == 1] <- dist$max_angle
  res
}

# Shared by all p* and q* functions
#' @keywords internal
.p_dist <- function(q, m, class, dist, lower.tail, log.p) {
  .dist_angle(q, m, class, axial = dist$max_angle < 2) |>
    .p_angle(dist) |>
    .p_out(lower.tail, log.p)
}

#' @keywords internal
.q_dist <- function(p, class, dist, lower.tail, log.p) {
  theta <- .q_angle(.p_in(p, lower.tail, log.p), dist)
  if (class == "Vec3") theta else rad2deg(theta)
}

# von Mises-Fisher distribution ------------------------------------------------

#' von Mises-Fisher Distribution
#'
#' Density, distribution function, quantile function and random generation for
#' the spherical normal distribution with mean direction `mu` and concentration
#' parameter `k` (\eqn{\kappa}). Sometimes called the *Fisher distribution*,
#' or the *von Mises-Arnold-Fisher* distribution.
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
#' rows are the observations and the columns are the coordinates.
#' @param q angles from `mu` (numeric, in radians if `mu` is a `"Vec3"`, otherwise
#' in degrees), or an object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`,
#' whose angles from `mu` are used.
#' @param p numeric. Vector of probabilities.
#' @param n integer. Number of random samples to be generated.
#' @param mu Mean direction. Object of class `"Vec3"`, `"Line"`, `"Ray"`, or
#' `"Plane"` with a single row.
#' @param k numeric. The concentration parameter (\eqn{\kappa \ge 0}). The
#' distribution is uniform for `k = 0`.
#' @param method character. Algorithm to generate random vectors from a Fisher distribution.
#' Either `"fisher"` (the default) for the Fisher, Lewis and Willcox (1981) algorithm,
#' `"geologyGeometry"` to pick the `rayFisher()` algorithm from the *geologyGeometry*
#' code compilation, or `"rotasym"` to pick the [rotasym::r_vMF()] algorithm from
#' the *rotasym* package after Wood (1994).
#' @param axial logical. Whether the data are axes, i.e. a vector and its opposite
#' are the same observation. By default (`NULL`), `TRUE` if `x` or `q` is a `"Line"`
#' or a `"Plane"`, and `FALSE` otherwise.
#' @param log,log.p logical. If `TRUE`, densities or probabilities are given as logarithms.
#' @param lower.tail logical. If `TRUE` (the default), probabilities are
#' \eqn{P(\Theta \le q)}, otherwise \eqn{P(\Theta > q)}.
#'
#' @details
#' The density with respect to the surface area of the unit sphere is
#' \deqn{f(x) = \frac{\kappa}{4 \pi \sinh \kappa} \exp(\kappa \mu^T x)}
#' All densities in this package integrate to 1 over the *whole* sphere, also for
#' axes. The uniform distribution has the density \eqn{1 / (4 \pi)}.
#'
#' There is no natural order of the points on a sphere. The distribution function
#' `pvmf()` and the quantile function `qvmf()` therefore describe the angle
#' \eqn{\Theta} between a random vector and `mu`:
#' \deqn{P(\Theta \le \theta) = \frac{1 - \exp(-\kappa (1 - \cos \theta))}{1 - \exp(-2 \kappa)}}
#' Hence `qvmf(0.95, mu, k)` is the radius of the cone around `mu` that contains
#' 95% of the vectors. This is not the confidence cone of the mean direction.
#'
#' For axes, `dvmf()` is the mean of the densities of the two ends, and the
#' angle is at most 90 degrees.
#'
#' @returns
#' `dvmf()` and `pvmf()` give numeric vectors. `qvmf()` gives angles in radians
#' if `mu` is a `"Vec3"`, and in degrees otherwise. `rvmf()` gives an object of
#' class `"Vec3"` or `"Plane"` if `mu` has this class, and `"Ray"` otherwise,
#' because the vectors are directed.
#'
#' @source Adapted from [rotasym::r_vMF()], and `geologyGeometry` by Davis, J.R.
#'
#' @references
#' Fisher, N. I., Lewis, T., & Willcox, M. E. (1981). Tests of discordancy
#' for samples from Fisher's distribution on the sphere. Appl. Statist. 30, 230--237.
#' \doi{10.2307/2346346}
#'
#' Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
#' directional statistics, 1975-1988. Int. Stat. Rev. 57, 261--294.
#'
#' Wood, A. T. A. (1994). Simulation of the von Mises Fisher distribution. Commun. Stat.
#' Simulat., 23(1), 157--164. \doi{10.1080/03610919408813161}
#'
#' @name vonmises-fisher
#' @family spherical distributions
#'
#' @examples
#' set.seed(20250411)
#' mu <- Ray(120, 50)
#' x <- rvmf(100, mu = mu, k = 5)
#' contour(x)
#' points(x)
#'
#' dx <- dvmf(x, mu = mu, k = 5)
#' head(dx)
#' plot(x, col = assign_col(dx))
#'
#' # cone around the mean that contains half of the vectors
#' qvmf(0.5, mu = mu, k = 5)
#' mean(pvmf(x, mu = mu, k = 5) <= 0.5)
NULL

#' @rdname vonmises-fisher
#' @export
dvmf <- function(x, mu = Vec3(1, 0, 0), k = 5, axial = NULL, log = FALSE) {
  .check_scalar(k, "k", 0)
  m <- .dist_mean(mu)
  log_const <- if (k > 0) log(k) - log(2 * pi) - log(-expm1(-2 * k)) else -log(4 * pi)
  .directed_density(x, function(v) log_const - k * .versine(v, m), axial, log)
}

#' @rdname vonmises-fisher
#' @export
pvmf <- function(q, mu = Vec3(1, 0, 0), k = 5, axial = NULL, lower.tail = TRUE, log.p = FALSE) {
  .check_scalar(k, "k", 0)
  axial <- .dist_axial(q, axial)
  theta <- .dist_angle(q, .dist_mean(mu), .angle_class(mu), axial)
  theta <- pmin(pmax(theta, 0), if (axial) pi / 2 else pi)
  h <- 2 * sin(theta / 2)^2 # 1 - cos(theta)
  
  p <- if (k == 0) {
    if (axial) h else h / 2
  } else if (axial) { # 1 - sinh(k cos(theta)) / sinh(k)
    (expm1(-k * h) - exp(k * h - 2 * k) + exp(-2 * k)) / expm1(-2 * k)
  } else {
    expm1(-k * h) / expm1(-2 * k)
  }
  .p_out(p, lower.tail, log.p)
}

#' @rdname vonmises-fisher
#' @export
qvmf <- function(p, mu = Vec3(1, 0, 0), k = 5, axial = FALSE, lower.tail = TRUE, log.p = FALSE) {
  .check_scalar(k, "k", 0)
  .dist_mean(mu)
  p <- .p_in(p, lower.tail, log.p)
  
  h <- if (k == 0) {
    if (axial) p else 2 * p
  } else if (axial) {
    s <- -(1 - p) * expm1(-2 * k)
    -log((s + sqrt(s^2 + 4 * exp(-2 * k))) / 2) / k
  } else {
    -log1p(p * expm1(-2 * k)) / k
  }
  theta <- 2 * asin(sqrt(pmin(pmax(h / 2, 0), 1)))
  if (.angle_class(mu) == "Vec3") theta else rad2deg(theta)
}

#' @rdname vonmises-fisher
#' @export
rvmf <- function(n = 100, mu = Vec3(1, 0, 0), k = 5, method = c("fisher", "geologyGeometry", "rotasym")) {
  method <- match.arg(method)
  .check_scalar(k, "k", 0)
  m <- .dist_mean(mu)
  
  v <- if (method == "rotasym") {
    rotasym::r_vMF(n, m, k)
  } else if (method == "geologyGeometry" && k > 0) {
    do.call(rbind, rayFisher(mu = m, kappa = k, n = n))
  } else {
    # h = 1 - cos(theta) has a truncated exponential distribution
    h <- if (k > 0) {
      -log1p(stats::runif(n) * expm1(-2 * k)) / k
    } else {
      2 * stats::runif(n)
    }
    phi <- 2 * pi * stats::runif(n)
    sin_theta <- sqrt(pmax(h * (2 - h), 0))
    centre <- vec3_to_polar(Vec3(m[1], m[2], m[3]))
    cbind(sin_theta * cos(phi), sin_theta * sin(phi), 1 - h) %*%
      (roty3(centre$colatitude) %*% rotz3(centre$longitude))
  }
  
  Spherical(as.Vec3(v), .directed_class(mu))
}

# Uniform distribution ---------------------------------------------------------

#' Uniform Distribution on the Sphere
#'
#' Density, distribution function, quantile function and random generation for
#' uniformly distributed vectors on the sphere.
#'
#' @inheritParams vonmises-fisher
#' @param mu Reference direction from which the angles are measured. Object of class
#' `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"` with a single row.
#' @param class character. Coordinate class of the output vectors.
#' @param method character. The algorithm for generating uniformly distributed
#' vectors. Either `"fisher"` (the default) for normalized vectors of three normal random
#' numbers (Fisher, Lewis and Embleton, 1987), `"geologyGeometry"` for generating random
#' points in Cartesian coordinates (as in the `geologyGeometry` code compilation),
#' or `"rotasym"` for [rotasym::r_unif_sphere()].
#'
#' @details
#' The density is \eqn{1 / (4 \pi)} everywhere. The angle between a random
#' vector and any fixed direction has the distribution function
#' \eqn{(1 - \cos \theta) / 2}, and \eqn{1 - \cos \theta} for axes.
#'
#' @returns `runif.spherical()` gives an object of the class specified by the
#' `class` argument. The other functions give numeric vectors, see [vonmises-fisher].
#'
#' @source Adapted from [rotasym::r_unif_sphere()] and `rayUniform()` from
#' `geologyGeometry` by Davis, J.R.
#'
#' @references Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). Statistical analysis of spherical data.
#'
#' @name uniform-spherical
#' @family spherical distributions
#'
#' @examples
#' set.seed(20250411)
#' x1 <- runif.spherical(n = 100, "Ray", method = "fisher")
#' contour(x1)
#'
#' x2 <- runif.spherical(n = 100, "Ray", method = "rotasym")
#' contour(x2)
#'
#' x3 <- runif.spherical(n = 100, "Ray", method = "geologyGeometry")
#' contour(x3)
#'
#' # half of all random lines are more than 60 degrees away from any given line
#' qunif.spherical(0.5, mu = Line(120, 50), axial = TRUE)
NULL

#' @rdname uniform-spherical
#' @export
dunif.spherical <- function(x, log = FALSE) dvmf(x, k = 0, log = log)

#' @rdname uniform-spherical
#' @export
punif.spherical <- function(q, mu = Vec3(1, 0, 0), axial = NULL, lower.tail = TRUE, log.p = FALSE) {
  pvmf(q, mu, k = 0, axial = axial, lower.tail = lower.tail, log.p = log.p)
}

#' @rdname uniform-spherical
#' @export
qunif.spherical <- function(p, mu = Vec3(1, 0, 0), axial = FALSE, lower.tail = TRUE, log.p = FALSE) {
  qvmf(p, mu, k = 0, axial = axial, lower.tail = lower.tail, log.p = log.p)
}

#' @rdname uniform-spherical
#' @export
runif.spherical <- function(n = 100, class = c("Vec3", "Ray", "Line", "Plane"), method = c("fisher", "geologyGeometry", "rotasym")) {
  class <- match.arg(class)
  method <- match.arg(method)
  
  v <- switch(method,
              fisher = {
                z <- matrix(stats::rnorm(3 * n), ncol = 3)
                z / sqrt(rowSums(z^2))
              },
              geologyGeometry = do.call(rbind, rayUniform(n)),
              rotasym = matrix(rotasym::r_unif_sphere(n, p = 3), ncol = 3)
  )
  
  Spherical(as.Vec3(v), class)
}

# Fisher-Bingham distribution --------------------------------------------------

# Rotation matrix R of the smallest rotation with R %*% a = b (unit vectors)
#' @keywords internal
.rotation_between <- function(a, b) {
  h <- a + b
  if (sum(h^2) < 1e-20) { # opposite vectors: any axis perpendicular to `a`
    h <- replace(numeric(3), which.min(abs(a)), 1)
    h <- h - a * sum(a * h)
  }
  h <- h / sqrt(sum(h^2))
  (2 * tcrossprod(h) - diag(3)) %*% (2 * tcrossprod(a) - diag(3))
}

#' @keywords internal
.check_symmetric <- function(A) {
  A <- unname(as.matrix(A))
  if (!is.numeric(A) || !identical(dim(A), c(3L, 3L)) || !all(is.finite(A)) ||
      !isSymmetric(A, tol = 1e-6)) {
    stop("`A` must be a symmetric 3x3 matrix", call. = FALSE)
  }
  (A + t(A)) / 2
}

# `A` of the Fisher-Bingham distribution in the coordinates of the data
#' @keywords internal
.fb_matrix <- function(A, m, frame) {
  A <- .check_symmetric(A)
  if (frame == "data") return(A)
  B <- .rotation_between(c(0, 1, 0), m)
  B %*% A %*% t(B)
}

# Log-density of unit vectors
#' @keywords internal
.log_dfb <- function(m, k, A) {
  eig <- eigen(A, symmetric = TRUE)
  log_const <- .log_fb_const(k * drop(m %*% eig$vectors), eig$values)
  function(v) k * drop(v %*% m) - rowSums((v %*% A) * v) - log_const
}

# Rejection sampling with a Bingham envelope (Kent, Ganeiber & Mardia 2018).
# k t <= a t^2 + k^2 / (4 a) with t = m'x; `a` is chosen for the best acceptance rate.
#' @keywords internal
.rfb_vectors <- function(n, m, k, A) {
  if (k == 0) return(Rfast::rbingham(n, A))
  
  envelope <- function(a) A - a * tcrossprod(m)
  log_size <- function(log_a) {
    a <- exp(log_a)
    values <- eigen(envelope(a), symmetric = TRUE, only.values = TRUE)$values
    .log_fb_const(c(0, 0, 0), values) + k^2 / (4 * a)
  }
  range <- log(k / 2) + c(0, 10)
  a <- exp(stats::optimize(log_size, range)$minimum)
  
  res <- matrix(0, 0, 3)
  while ((missing_n <- n - nrow(res)) > 0) {
    x <- Rfast::rbingham(2 * missing_n + 10, envelope(a))
    accept <- log(stats::runif(nrow(x))) <= -a * (drop(x %*% m) - k / (2 * a))^2
    res <- rbind(res, x[accept, , drop = FALSE])
  }
  res[seq_len(n), , drop = FALSE]
}

#' Spherical Fisher-Bingham Distribution
#'
#' Density and random generation for the spherical Fisher-Bingham distribution.
#'
#' @inheritParams vonmises-fisher
#' @param mu Direction of the Fisher part. Object of class `"Vec3"`, `"Line"`, `"Ray"`, or
#' `"Plane"` with a single row. It is the mode of the distribution only if it is
#' an eigenvector of `A` and `k` is large enough.
#' @param k numeric. Concentration parameter of the Fisher part (\eqn{\kappa \ge 0}).
#' @param A symmetric 3x3 matrix of the Bingham part.
#' @param frame character. Coordinate system of `A`. Either `"mean"` (the default) for a
#' system in which `mu` is the *second* axis, or `"data"` for the
#' coordinates of `x` (north, east, down).
#' @param log logical. If `TRUE`, the logarithm of the density is given.
#'
#' @details
#' The density with respect to the surface area of the unit sphere is
#' \deqn{f(x) = C^{-1} \exp(\kappa \mu^T x - x^T A x)}
#' with the minus sign as in [rbing] and [bingham_MLE()]. Jupp and
#' Mardia (1989, eq. 2.2) use \eqn{+x^T A x}, i.e. their matrix is \eqn{-A}.
#' Large *negative* eigenvalues of `A` attract the vectors.
#'
#' For `frame = "mean"`, `A` is turned by the smallest rotation that moves the
#' second axis (east) to `mu`. A diagonal `A = diag(c(a1, a2, a3))` then
#' has `mu` as its second eigenvector, which gives an elliptical distribution
#' around `mu`, elongated along the axis with the smaller one of `a1` and `a3`.
#'
#' The normalizing constant \eqn{C} is computed by numerical inversion
#' of its Laplace transform (Kume and Wood, 2005).
#'
#' There is no distribution or quantile function, because `mu` is in general neither
#' the mean nor the mode, and the distribution is not symmetric around it. See
#' `pkent()` for the elliptical case.
#'
#' @returns `dfb()` gives a numeric vector. `rfb()` gives an object of
#' class `"Vec3"` or `"Plane"` if `mu` has this class, and `"Ray"` otherwise,
#' because the vectors are directed.
#'
#' @references
#' Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
#' directional statistics, 1975-1988. Int. Stat. Rev. 57, 261--294.
#'
#' Kent, J. T., Ganeiber, A. M., & Mardia, K. V. (2018). A new unified approach for the
#' simulation of a wide class of directional distributions. J. Comput. Graph. Stat. 27, 291--301.
#'
#' Kume, A., & Wood, A. T. A. (2005). Saddlepoint approximations for the Bingham and
#' Fisher-Bingham normalising constants. Biometrika 92, 465--476.
#'
#' @name fisher-bingham
#' @family spherical distributions
#' @examples
#' set.seed(20250411)
#' A <- diag(c(-1, 0, 1))
#' x <- rfb(100, mu = Ray(120, 50), k = 5, A = A)
#'
#' contour(x)
#' points(x)
#'
#' head(dfb(x, mu = Ray(120, 50), k = 5, A = A))
NULL

#' @rdname fisher-bingham
#' @export
dfb <- function(x, mu = Vec3(1, 0, 0), k = 5, A, frame = c("mean", "data"), axial = NULL, log = FALSE) {
  frame <- match.arg(frame)
  .check_scalar(k, "k", 0)
  m <- .dist_mean(mu)
  .directed_density(x, .log_dfb(m, k, .fb_matrix(A, m, frame)), axial, log)
}

#' @rdname fisher-bingham
#' @export
rfb <- function(n = 100, mu = Vec3(1, 0, 0), k = 5, A, frame = c("mean", "data")) {
  frame <- match.arg(frame)
  .check_scalar(k, "k", 0)
  m <- .dist_mean(mu)
  v <- .rfb_vectors(n, m, k, .fb_matrix(A, m, frame))
  Spherical(as.Vec3(v), .directed_class(mu))
}

# Kent distribution ------------------------------------------------------------

#' @keywords internal
.check_kent <- function(k, b) {
  .check_scalar(k, "k", 0)
  .check_scalar(b, "b", 0)
  if (b > 0 && 2 * b >= k) {
    warning("The Kent distribution has a single mode at `mu` only for b < k / 2", call. = FALSE)
  }
}

# Matrix A of the equivalent Fisher-Bingham distribution
#' @keywords internal
.kent_matrix <- function(m, b, major) {
  g <- if (is.null(major)) {
    if (sum(m[1:2]^2) < 1e-20) c(1, 0, 0) else c(-m[2], m[1], 0)
  } else {
    u <- .dist_mean(major)
    u - m * sum(u * m)
  }
  if (sum(g^2) < 1e-20) stop("`major` must not be parallel to `mu`", call. = FALSE)
  major <- g / sqrt(sum(g^2))
  minor <- c(cross(m, major))
  b * (tcrossprod(minor) - tcrossprod(major))
}

#' @keywords internal
.kent_angle_dist <- function(k, b, axial) {
  .angle_dist(function(theta) {
    s <- b * sin(theta)^2
    -2 * k * sin(theta / 2)^2 + s + .log_i0(s)
  }, fold = axial)
}

#' Kent Distribution
#'
#' Density, distribution function, quantile function and random generation for
#' the spherical Kent distribution, the analogue of a bivariate normal distribution
#' with elliptical contours.
#'
#' @inheritParams vonmises-fisher
#' @param k numeric. The concentration parameter (\eqn{\kappa \ge 0}).
#' @param b numeric. \eqn{\beta \ge 0} (ellipticity). The distribution has a single
#' mode at `mu` if \eqn{2 \beta < \kappa}, otherwise there is a warning. `b = 0`
#' gives the von Mises-Fisher distribution.
#' @param major Direction of the major axis of the elliptical contours. Object of
#' class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"` with a single row. Only the component
#' perpendicular to `mu` is used. By default (`NULL`), the major axis is
#' horizontal (north if `mu` is vertical).
#'
#' @details
#' The density with respect to the surface area of the unit sphere is (Kent, 1982, eq. 1.1)
#' \deqn{f(x) = C^{-1} \exp(\kappa \gamma_1^T x + \beta ((\gamma_2^T x)^2 - (\gamma_3^T x)^2))}
#' where \eqn{\gamma_1} is `mu`, and \eqn{\gamma_2} and \eqn{\gamma_3} are the
#' major and the minor axis.
#'
#' As for `pvmf()`, `pkent()` and `qkent()` describe the angle between a
#' random vector and `mu`, in any direction from `mu`. They do not depend on the major axis, and
#' the cone with the radius `qkent(0.95, ...)` is not an elliptical contour of the
#' density. Both are computed by numerical integration.
#'
#' @returns `dkent()` and `pkent()` give numeric vectors. `qkent()` gives angles in radians
#' if `mu` is a `"Vec3"`, and in degrees otherwise. `rkent()` gives an object of
#' class `"Vec3"` or `"Plane"` if `mu` has this class, and `"Ray"` otherwise,
#' because the vectors are directed.
#'
#' @references
#' Kent, J. T. (1982). The Fisher-Bingham distribution on the sphere. J. R. Stat.
#' Soc. B 44, 71--80.
#'
#' @seealso [kent_MLE()] to estimate the parameters, [fisher-bingham] for the random generation.
#'
#' @name kent
#' @family spherical distributions
#' @examples
#' set.seed(20250411)
#' mu <- Ray(120, 50)
#' r <- rkent(100, mu = mu, k = 20, b = 8)
#'
#' contour(r)
#' points(r)
#'
#' head(dkent(r, mu = mu, k = 20, b = 8))
#'
#' # radius of the cone that contains 95% of the vectors
#' qkent(0.95, mu = mu, k = 20, b = 8)
NULL

#' @rdname kent
#' @export
dkent <- function(x, mu = Vec3(1, 0, 0), k = 5, b, major = NULL, axial = NULL, log = FALSE) {
  .check_kent(k, b)
  m <- .dist_mean(mu)
  .directed_density(x, .log_dfb(m, k, .kent_matrix(m, b, major)), axial, log)
}

#' @rdname kent
#' @export
pkent <- function(q, mu = Vec3(1, 0, 0), k = 5, b, axial = NULL, lower.tail = TRUE, log.p = FALSE) {
  .check_kent(k, b)
  dist <- .kent_angle_dist(k, b, .dist_axial(q, axial))
  .p_dist(q, .dist_mean(mu), .angle_class(mu), dist, lower.tail, log.p)
}

#' @rdname kent
#' @export
qkent <- function(p, mu = Vec3(1, 0, 0), k = 5, b, axial = FALSE, lower.tail = TRUE, log.p = FALSE) {
  .check_kent(k, b)
  .dist_mean(mu)
  .q_dist(p, .angle_class(mu), .kent_angle_dist(k, b, axial), lower.tail, log.p)
}

#' @rdname kent
#' @export
rkent <- function(n = 100, mu = Vec3(1, 0, 0), k = 5, b, major = NULL) {
  .check_kent(k, b)
  m <- .dist_mean(mu)
  v <- .rfb_vectors(n, m, k, .kent_matrix(m, b, major))
  Spherical(as.Vec3(v), .directed_class(mu))
}

# Bingham distribution ---------------------------------------------------------

# `A` as matrix, also from the diagonal elements
#' @keywords internal
.bingham_matrix <- function(A) {
  if (is.null(dim(A)) && length(A) %in% 2:3) A <- diag(c(A, 0)[1:3])
  .check_symmetric(A)
}

# Eigenvalues relative to the smallest one, in increasing order, and the mode
#' @keywords internal
.bingham_eigen <- function(A) {
  eig <- eigen(.bingham_matrix(A), symmetric = TRUE)
  list(values = rev(eig$values) - eig$values[3], mode = eig$vectors[, 3])
}

#' @keywords internal
.bingham_angle_dist <- function(values) {
  .angle_dist(function(theta) {
    s <- sin(theta)^2
    -s * values[2] + .log_i0(s * (values[3] - values[2]) / 2)
  }, axial_model = TRUE)
}

#' Bingham Distribution
#'
#' Density, distribution function, quantile function and random generation for
#' the Bingham distribution of axes with any given symmetric matrix A.
#'
#' @inheritParams vonmises-fisher
#' @param q angles from the mode (numeric, in radians if `.class` is `"Vec3"`, otherwise
#' in degrees), or an object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`,
#' whose angles from the mode are used.
#' @param A symmetric 3x3 matrix, or a vector of its diagonal elements, as `eigenvalues`.
#' @param eigenvalues numeric, three-element vector. Eigenvalues of the diagonal
#' symmetric matrix of the Bingham distribution, in the order of the coordinate axes (north,
#' east, down). A missing third value is 0.
#' @param .class character. Class of the random vectors, or the class that
#' defines the unit of the angles (radians for `"Vec3"`, degrees otherwise).
#'
#' @details
#' The density with respect to the surface area of the unit sphere is
#' \deqn{f(x) = C^{-1} \exp(-x^T A x)}
#' with the same sign of `A` as in [bingham_MLE()]. Jupp and Mardia (1989, eq. 2.8)
#' use \eqn{+x^T A x}, i.e. their matrix is \eqn{-A}. The axes cluster around the eigenvector
#' with the *smallest* eigenvalue, which is the mode, and avoid the eigenvector with the
#' largest eigenvalue. Adding the same number to all eigenvalues changes nothing.
#'
#' `pbingham()` and `qbingham()` describe the angle (at most 90 degrees)
#' between a random axis and the mode, in any direction from the mode. They are computed by
#' numerical integration. If the two smallest eigenvalues are equal, the density is
#' the same along a great circle, and the angle is measured from an arbitrary axis on it.
#'
#' @returns `dbingham()` and `pbingham()` give numeric vectors, `qbingham()` gives angles.
#' `rbingham()` and `rbingham_eig()` give a spherical object of class `.class` and length `n`.
#'
#' @name rbing
#' @family spherical distributions
#'
#' @references
#' Fallaize C. J. and Kypraios T. (2016). Exact Bayesian inference for the Bingham distribution.
#' Statistics and Computing, 26(1), 349--360. \url{https://arxiv.org/abs/1401.2894}
#'
#' Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
#' directional statistics, 1975-1988. Int. Stat. Rev. 57, 261--294.
#'
#' @seealso [bingham_MLE()] to estimate the parameters
#'
#' @examples
#' set.seed(20250411)
#' a <- cov(iris[, 1:3])
#' r <- rbingham(100, a, "Line")
#' contour(r)
#' points(r)
#' head(dbingham(r, a))
#'
#' re <- rbingham_eig(100, c(100, 1, 0), "Line")
#' contour(re)
#' points(re)
#'
#' # half of the axes are closer to the mode than this angle (in degrees)
#' qbingham(0.5, c(100, 1, 0), "Line")
NULL

#' @rdname rbing
#' @export
dbingham <- function(x, A, log = FALSE) {
  f <- .log_dfb(c(1, 0, 0), 0, .bingham_matrix(A))
  .directed_density(x, f, axial = FALSE, log)
}

#' @rdname rbing
#' @export
pbingham <- function(q, A, .class = c("Vec3", "Line", "Ray", "Plane"), lower.tail = TRUE, log.p = FALSE) {
  .class <- match.arg(.class)
  eig <- .bingham_eigen(A)
  .p_dist(q, eig$mode, .class, .bingham_angle_dist(eig$values), lower.tail, log.p)
}

#' @rdname rbing
#' @export
qbingham <- function(p, A, .class = c("Vec3", "Line", "Ray", "Plane"), lower.tail = TRUE, log.p = FALSE) {
  .class <- match.arg(.class)
  .q_dist(p, .class, .bingham_angle_dist(.bingham_eigen(A)$values), lower.tail, log.p)
}

#' @rdname rbing
#' @export
rbingham <- function(n = 100, A, .class = c("Vec3", "Line", "Ray", "Plane")) {
  .class <- match.arg(.class)
  Rfast::rbingham(n, .bingham_matrix(A)) |>
    as.Vec3() |>
    Spherical(.class)
}

#' @rdname rbing
#' @export
rbingham_eig <- function(n = 100, eigenvalues, .class = c("Vec3", "Line", "Ray", "Plane")) {
  if (!length(eigenvalues) %in% 2:3) {
    stop("`eigenvalues` must have two or three elements", call. = FALSE)
  }
  rbingham(n, as.vector(eigenvalues), .class)
}

# Watson distribution ----------------------------------------------------------

#' @keywords internal
.watson_angle_dist <- function(k) {
  .angle_dist(function(theta) k * cos(theta)^2, axial_model = TRUE)
}

#' Watson Distribution
#'
#' Density, distribution function, quantile function and random generation for
#' the Watson distribution of axes.
#'
#' @inheritParams vonmises-fisher
#' @param mu Mean axis if `k > 0`, or the pole to the girdle if `k < 0`. Object of
#' class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"` with a single row.
#' @param k numeric. The concentration parameter (\eqn{\kappa}). The axes cluster around `mu`
#' for `k > 0`, and around the great circle perpendicular to `mu` for `k < 0`.
#'
#' @details
#' The density with respect to the surface area of the unit sphere is (Jupp and Mardia, 1989, eq. 2.9)
#' \deqn{f(x) = C^{-1} \exp(\kappa (\mu^T x)^2)}
#' It is the Bingham distribution with \eqn{A = -\kappa \mu \mu^T}, which `rwatson()`
#' uses to generate random axes, see [rbing].
#'
#' `pwatson()` and `qwatson()` describe the angle (at most 90 degrees) between a random axis and
#' `mu`, as in `pvmf()`. They are computed by numerical integration.
#'
#' @returns `dwatson()` and `pwatson()` give numeric vectors. `qwatson()` gives angles in radians
#' if `mu` is a `"Vec3"`, and in degrees otherwise. `rwatson()` gives an object of
#' class `"Vec3"` or `"Plane"` if `mu` has this class, and `"Line"` otherwise,
#' because the vectors are axes.
#'
#' @references
#' Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of
#' directional statistics, 1975-1988. Int. Stat. Rev. 57, 261--294.
#'
#' @seealso [watson_MLE()] to estimate the parameters
#'
#' @name watson
#' @family spherical distributions
#'
#' @examples
#' set.seed(20250411)
#' mu <- Line(120, 50)
#' r <- rwatson(100, mu = mu, k = 10)
#'
#' contour(r)
#' points(r)
#'
#' head(dwatson(r, mu = mu, k = 10))
#'
#' # radius of the cone that contains 95% of the axes
#' qwatson(0.95, mu = mu, k = 10)
NULL

#' @rdname watson
#' @export
dwatson <- function(x, mu = Vec3(1, 0, 0), k = 5, log = FALSE) {
  .check_scalar(k, "k")
  dbingham(x, -k * tcrossprod(.dist_mean(mu)), log = log)
}

#' @rdname watson
#' @export
pwatson <- function(q, mu = Vec3(1, 0, 0), k = 5, lower.tail = TRUE, log.p = FALSE) {
  .check_scalar(k, "k")
  .p_dist(q, .dist_mean(mu), .angle_class(mu), .watson_angle_dist(k), lower.tail, log.p)
}

#' @rdname watson
#' @export
qwatson <- function(p, mu = Vec3(1, 0, 0), k = 5, lower.tail = TRUE, log.p = FALSE) {
  .check_scalar(k, "k")
  .dist_mean(mu)
  .q_dist(p, .angle_class(mu), .watson_angle_dist(k), lower.tail, log.p)
}

#' @rdname watson
#' @export
rwatson <- function(n = 100, mu = Vec3(1, 0, 0), k = 5) {
  .check_scalar(k, "k")
  v <- Rfast::rbingham(n, -k * tcrossprod(.dist_mean(mu)))
  class <- if (is.Plane(mu)) "Plane" else if (is.Line(mu) || is.Ray(mu)) "Line" else "Vec3"
  Spherical(as.Vec3(v), class)
}

# Rotations --------------------------------------------------------------------

#' Random Rotation Matrices
#'
#' Uniformly distributed random sample of rotation matrices in SO(3).
#'
#' @inheritParams vonmises-fisher
#'
#' @details The matrices follow from unit quaternions that are uniformly distributed on the
#' four-dimensional unit sphere. Any vector that is rotated by such a matrix
#' is uniformly distributed on the sphere.
#'
#' @returns list of rotation matrices
#' @export
#'
#' @family spherical distributions
#'
#' @examples
#' set.seed(20250411)
#' # Generate 10 random SO(3) rotation matrices
#' r <- rrot(10)
#'
#' # convert SO(3) matrices to "Pair"
#' rp <- lapply(r, rot2pair) |> lapply(unclass)
#' rp <- do.call(rbind, args = rp) |>
#'   as.Pair()
#'
#' # plot pairs
#' plot(rp)
rrot <- function(n = 100) {
  q <- matrix(stats::rnorm(4 * n), ncol = 4)
  q <- q / sqrt(rowSums(q^2))
  
  lapply(seq_len(n), function(i) {
    w <- q[i, 1]
    v <- q[i, 2:4]
    skew <- matrix(c(0, v[3], -v[2], -v[3], 0, v[1], v[2], -v[1], 0), nrow = 3)
    as.Rotation((2 * w^2 - 1) * diag(3) + 2 * tcrossprod(v) + 2 * w * skew)
  })
}
