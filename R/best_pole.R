## Needs vector_math.R (.is_axis, .is_vector, .same_class), vector_stats.R (.angle_unit, .align_signs),
## confidence.R (.unit_vectors, .tangent_axes), and inference.R (.axis_class).

# Least squares ----------------------------------------------------------------

# Levenberg-Marquardt: minimizes the sum of squares of the vector f(par).
#' @keywords internal
.least_squares <- function(par, f, tol = 1e-8, max_iter = 100L, verbose = FALSE) {
  r <- f(par)
  value <- sum(r^2)
  damping <- 1e-3
  converged <- FALSE
  h <- 1e-5
  
  for (iter in seq_len(max_iter)) {
    J <- vapply(seq_along(par), function(j) {
      dx <- replace(numeric(length(par)), j, h)
      (f(par + dx) - f(par - dx)) / (2 * h)
    }, numeric(length(r)))
    JJ <- base::crossprod(J)
    g <- base::crossprod(J, r)
    D <- diag(pmax(diag(JJ), 1e-8 * max(diag(JJ)), 1e-300), length(par))
    
    repeat {
      step <- -drop(solve(JJ + damping * D, g, tol = 0))
      r_new <- f(par + step)
      value_new <- sum(r_new^2)
      if (value_new <= value * (1 + 1e-14) || damping > 1e12) break
      damping <- damping * 10
    }
    
    size <- sqrt(sum(step^2))
    gain <- value - value_new
    if (gain >= 0) {
      par <- par + step
      r <- r_new
      value <- value_new
      damping <- damping / 10
    }
    if (verbose) cat(sprintf("iter %2d: r = %.8f, |dx| = %.2e\n", iter, value, size))
    if (size < tol || gain <= 1e-14 * value) {
      converged <- TRUE
      break
    }
  }
  list(par = par, value = value, iterations = iter, converged = converged)
}

# Smallest eigenvalue of the Hessian of sum(f(par)^2) / (2 n)
#' @keywords internal
.min_eigenvalue <- function(par, f, n) {
  H <- stats::optimHess(par, function(p) sum(f(p)^2) / (2 * n))
  min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
}

# About n directions on the upper hemisphere (Fibonacci lattice)
#' @keywords internal
.hemisphere_grid <- function(n) {
  z <- (seq_len(n) - 0.5) / n
  lon <- pi * (1 + sqrt(5)) * seq_len(n)
  r <- sqrt(1 - z^2)
  cbind(r * cos(lon), r * sin(lon), z, deparse.level = 0)
}

# Circle fit -------------------------------------------------------------------
#
# Least-squares fit of small and great circles (Gray et al., 1980): the sum of the
# squared angles between the vectors and the circle is minimized. The criterion is the
# one of the paper. It is minimized by the Levenberg-Marquardt method in the plane
# tangent to the circle's axis, starting from several axes, instead of Newton's
# method with a Lagrange multiplier that starts from one axis.

# One circle, or several circles with the same axis.
#   v       unit vectors (n x 3)
#   radius  radius for each row of `v` in radians, NA if it has to be estimated
#   axial   whether v and -v are the same
#
# The circles around u with the radii theta and 180 - theta are the two sides of the
# same double cone for axes. If each axis may choose the closer side, axes that
# scatter about a great circle always seem to fit a small circle of less than 90 degrees better,
# because the sign of their deviations is lost. Hence, the signs are chosen so
# that the axes are on one continuous arc of the best great circle. The closer side is only
# used if the two sides are clearly separated.
#' @keywords internal
.fit_circle <- function(v, radius, axial, tol = 1e-8, max_iter = 100L, verbose = FALSE) {
  free <- is.na(radius)
  if (!any(free)) return(.minimize_circle(v, radius, axial, tol, max_iter, verbose))
  
  # a great circle is also a small circle, i.e. the small circle can not be worse
  great <- .minimize_circle(v, replace(radius, free, pi / 2), axial, tol, max_iter)
  if (!axial) return(.minimize_circle(v, radius, FALSE, tol, max_iter, verbose, great$u))
  
  s <- .arc_signs(v, great$u)
  arc <- .minimize_circle(s * v, radius, FALSE, tol, max_iter, verbose, great$u)
  cone <- .minimize_circle(v, radius, TRUE, tol, max_iter, FALSE, great$u)
  # in simulations of great circles, this limit is exceeded in less than 1 to 2% of the cases
  df <- max(nrow(v) - 3, 1)
  limit <- stats::qt(0.999, df) * sqrt(cone$value / df)
  if (cone$value < arc$value && pi / 2 - cone$theta > limit) cone else arc
}

# Signs of the axes `v` that put them on one arc around `u`, which ends at the largest gap
#' @keywords internal
.arc_signs <- function(v, u) {
  w <- v %*% t(.tangent_axes(u))
  phi <- atan2(w[, 2], w[, 1])
  sorted <- sort(phi %% pi)
  gap <- diff(c(sorted, sorted[1] + pi))
  end <- sorted[which.max(gap)] + max(gap) / 2
  ifelse((phi - end) %% (2 * pi) < pi, 1, -1)
}

#' @keywords internal
.minimize_circle <- function(v, radius, axial, tol, max_iter, verbose = FALSE, u_great = NULL, starts = 8L) {
  n <- nrow(v)
  free <- is.na(radius)
  any_free <- any(free)
  
  # signed angles from the circle with the axis `u` (the closer side for axes)
  residuals <- function(u, theta) {
    r <- replace(radius, free, theta)
    k <- acos(pmax(pmin(drop(v %*% u), 1), -1))
    if (!axial) return(r - k)
    other <- k - (pi - r)
    ifelse(abs(r - k) <= abs(other), r - k, other)
  }
  
  # Starting axes: a grid, the eigenvectors of Gray et al. (1980, eq. 16), and the principal axes
  axes <- rbind(
    u_great, .hemisphere_grid(400),
    t(eigen(stats::cov(v), symmetric = TRUE)$vectors),
    t(eigen(base::crossprod(v), symmetric = TRUE)$vectors)
  )
  if (!axial) axes <- rbind(axes, -axes)
  thetas <- if (any_free) seq(5, 90, 5) * pi / 180 else NA
  k <- acos(pmax(pmin(v %*% t(axes), 1), -1))
  cost <- vapply(thetas, function(theta) {
    r <- replace(radius, free, theta)
    a <- abs(r - k)
    if (axial) a <- pmin(a, abs(pi - r - k))
    colSums(a^2)
  }, numeric(nrow(axes)))
  cost <- matrix(cost, nrow(axes))
  best_theta <- thetas[max.col(-cost, "first")]
  
  run <- function(u0, theta0, verbose = FALSE) {
    E <- .tangent_axes(u0)
    f <- function(p) residuals(.sphere_exp(p[1:2], u0, E), p[3])
    fit <- .least_squares(c(0, 0, if (any_free) theta0), f, tol, max_iter, verbose)
    fit$f <- f
    fit$u <- .sphere_exp(fit$par[1:2], u0, E)
    fit$theta <- if (any_free) fit$par[3] else NA_real_
    fit
  }
  fits <- lapply(order(apply(cost, 1, min))[seq_len(starts)], function(i) run(axes[i, ], best_theta[i]))
  if (!is.null(u_great)) fits <- c(fits, list(run(u_great, pi / 2)))
  best <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]
  if (verbose) run(best$u, best$theta, verbose = TRUE)
  
  # the same circle with a radius of 90 degrees or less
  u <- best$u
  theta <- best$theta
  if (any_free) {
    theta <- abs(theta) %% (2 * pi)
    if (theta > pi) theta <- 2 * pi - theta
    if (theta > pi / 2) {
      theta <- pi - theta
      if (!axial) u <- -u # for axes, the circles around u and -u are the same
    }
  }
  
  list(
    u = u, theta = theta, residuals = residuals(u, theta), value = best$value, n = n,
    iterations = best$iterations, converged = best$converged,
    min_eigenvalue = .min_eigenvalue(best$par, best$f, n)
  )
}

# Unit vector at the tangent vector `w` from the unit vector `u`
#' @keywords internal
.sphere_exp <- function(w, u, E) {
  angle <- sqrt(sum(w^2))
  if (angle == 0) return(u)
  cos(angle) * u + sin(angle) / angle * drop(w %*% E)
}

# Sum of the squared distances from the Frechet mean, which is a circle with the radius 0
#' @keywords internal
.total_squares <- function(v, axial) {
  .fit_circle(v, rep(0, nrow(v)), axial)$value
}

# Unit vectors of the complete observations
#' @keywords internal
.regression_data <- function(x, min_n) {
  stopifnot(.is_vector(x))
  v <- .unit_vectors(x)
  ok <- stats::complete.cases(v)
  if (sum(ok) < min_n) stop("At least ", min_n, " observations are needed", call. = FALSE)
  list(v = v[ok, , drop = FALSE], ok = ok, axial = .is_axis(x))
}

# Gray regression --------------------------------------------------------------

#' Least-Squares Small and Great Circle Fit for Spherical Data
#'
#' Finds the small and great circles that minimize the sum of the squared angular distances between
#' the data and the circle (Gray et al., 1980).
#'
#' @inheritParams sph_mean
#' @param out character. Type of regression. `"small"` for a small-circle fit, `"great"` for the great-circle fit, and `"both"` for small- and great-circle estimates.
#' @param tol numeric. Convergence tolerance (radians). Defaults to `getOption("structr.tol")`.
#' @param max_iter integer. Maximum number of iterations. Default is `100`
#' @param verbose logical. Whether results of the iteration should be printed during the calculation. Default is `FALSE`
#' @param sigma numeric. Known standard deviation of the angular errors (in degrees) for the goodness-of-fit test. Default is `10`
#' @param axial logical. Whether the data are axes, i.e. \eqn{x} and \eqn{-x} are the same. By default, `TRUE` for
#' lines and planes, and `FALSE` for rays and vectors.
#'
#' @details
#' **Axes:** a small circle that crosses the edge of the
#' stereonet continues on the opposite side. Hence, the signs of lines and poles are chosen so that they lie on one continuous
#' arc, and the result does not change if the data are rotated. Gray et al. (1980) fit the
#' direction cosines as they are. To do so, use `axial = FALSE`. Then, lines and poles are
#' vectors that point to the lower hemisphere.
#' The great circle is the same in both cases.
#'
#' The order of the data does not matter. To fit the change of a direction along a profile or through time, see [regression_greatcircle()].
#'
#' ## Goodness-of-fit test
#' \eqn{\chi^2} goodness-of-fit check against an independently known error
#' variance \eqn{\sigma^2}:
#' \deqn{\sum R_i^2 / \sigma^2 \sim \chi^2_{p-q}}
#' where \eqn{p} is the number of data, and \eqn{q} the number of estimated parameters: \eqn{q=2} for a great
#' circle (the axis is a unit vector, i.e. it has two free parameters) and \eqn{q=3} for a small circle.
#' A small p-value indicates that the circle does not explain the data.
#'
#' ## Test whether a small-circle fit is a significant improvement over the
#' corresponding great-circle fit
#'
#' \deqn{V_r = (p-3)  [(r_g - r_c) / r_c] \sim F(1, p-3)} under the paper's
#' normal-residual assumptions, where \eqn{r_g} and \eqn{r_c} are the residual sum of squares of the great and the small circle.
#'
#' @references Gray, N.H., Geiser, P.A., Geiser, J.R. (1980). On the
#' least-squares fit of small and great circles to spherically projected orientation data.
#' Mathematical Geology, 12(3), 173–184.
#'
#' @seealso [regression_smallcircle()], [regression_greatcircle()]
#'
#' @returns list. \describe{
#' \item{`vec`}{the axis of the circle solution. `"Vec3"` or `"Ray"` if `x` has this class, `"Line"` otherwise}
#' \item{`cone`}{Half-apical angle of the small-circle (never more than 90&deg;). Always 90&deg; for a great-circle solution.}
#' \item{`rss`}{Residual sum of squares}
#' \item{`r_squared`}{\eqn{R^2}, the proportion of the Fr&#233;chet variance explained by the circle}
#' \item{`residuals`}{Angle of each observation from the circle}
#' \item{`iterations`, `converged`, `p`}{Diagnostics of the iteration, and the number of observations}
#' \item{`type`}{character. Type of the solution}
#' \item{`statistic`, `df`, `p_value`}{Statistic, degrees of freedom and p-value of the \eqn{\chi^2} goodness-of-fit test}
#' }
#' Angles are in radians if `x` is a `"Vec3"` object, and in degrees otherwise.
#'
#' If `out = "both"`, a list of both solutions (`great` and `small`) and their `comparison`:
#' \describe{
#' \item{`Vr`}{Test statistic \eqn{V_r}}
#' \item{`df1`, `df2`}{Degrees of freedom of the F distribution}
#' \item{`p_value`}{P-value of the comparison test}
#' \item{`interpretation`}{character. Result of the test at the 5% level}
#' }
#' @name regression-gray
#'
#' @examples
#' data("gray_example")
#' cleavage <- gray_example[1:8, ]
#' bedding <- gray_example[9:16, ]
#'
#' # regression:
#' best_clea <- regression_gray(cleavage, out = "both")
#' best_bedd <- regression_gray(bedding, out = "both")
#' best_all <- regression_gray(gray_example, out = "both")
#'
#' # R-squared values:
#' best_clea$great$r_squared
#' best_bedd$great$r_squared
#' best_all$great$r_squared
#'
#' stereoplot()
#' points(cleavage, col = "blue")
#' points(bedding, col = "red", pch = "x")
#'
#' # best for cleavage
#' lines(best_clea$small$vec, best_clea$small$cone, col = "lightblue")
#' lines(best_clea$great$vec, 90, lty = 2, col = "blue")
#'
#' # best for bedding
#' lines(best_bedd$small$vec, best_bedd$small$cone, col = "sienna")
#' lines(best_bedd$great$vec, 90, lty = 2, col = "red")
#'
#' # best for all
#' lines(best_all$small$vec, best_all$small$cone, col = "gray70")
#' lines(best_all$great$vec, 90, lty = 2, col = "gray60")
#'
#' # Compare small and great-circle solution:
#' best_clea$comparison
#' best_bedd$comparison
#' best_all$comparison
NULL

#' @rdname regression-gray
#' @export
regression_gray <- function(x, out = c("great", "small", "both"), sigma = 10, tol = NULL, max_iter = 100, verbose = FALSE, axial = NULL) {
  out <- match.arg(out)
  if (out != "both") return(.gray_circle(x, out, sigma, tol, max_iter, verbose, axial))
  
  great <- .gray_circle(x, "great", sigma, tol, max_iter, verbose, axial)
  small <- .gray_circle(x, "small", sigma, tol, max_iter, verbose, axial)
  list(great = great, small = small, comparison = .gray_compare(small, great))
}

#' @rdname regression-gray
#' @export
regression_smallcircle_gray <- function(x, sigma = 10, tol = NULL, max_iter = 100, verbose = FALSE, axial = NULL) {
  .gray_circle(x, "small", sigma, tol, max_iter, verbose, axial)
}

#' @rdname regression-gray
#' @export
regression_greatcircle_gray <- function(x, sigma = 10, tol = NULL, max_iter = 100, verbose = FALSE, axial = NULL) {
  .gray_circle(x, "great", sigma, tol, max_iter, verbose, axial)
}

#' @importFrom stats pchisq
#' @keywords internal
.gray_circle <- function(x, type, sigma, tol, max_iter, verbose, axial) {
  tol <- tol %||% getOption("structr.tol")
  small <- type == "small"
  q <- if (small) 3 else 2
  
  d <- .regression_data(x, q + 1)
  axial <- axial %||% d$axial
  fit <- .fit_circle(d$v, rep(if (small) NA else pi / 2, nrow(d$v)), axial, tol, max_iter, verbose)
  if (!fit$converged) warning("No convergence. Consider increasing `max_iter`", call. = FALSE)
  
  statistic <- fit$value / deg2rad(sigma)^2
  residuals <- rep(NA_real_, length(d$ok))
  residuals[d$ok] <- .angle_unit(fit$residuals, x)
  
  list(
    vec = .circle_axis(fit$u, x),
    cone = .angle_unit(if (small) fit$theta else pi / 2, x),
    rss = sum(residuals^2, na.rm = TRUE),
    r_squared = 1 - fit$value / .total_squares(d$v, axial),
    residuals = residuals, iterations = fit$iterations, converged = fit$converged,
    p = fit$n, type = type,
    statistic = statistic, df = fit$n - q,
    p_value = stats::pchisq(statistic, fit$n - q, lower.tail = FALSE)
  )
}

# The axis of a circle: a ray for rays, and a line for lines and planes
#' @keywords internal
.circle_axis <- function(u, x) if (is.Ray(x)) .same_class(u, x) else .axis_class(u, x)

# Test whether a small circle is a significant improvement over the great circle
# for the same data (Gray et al., 1980, p. 178)
#' @importFrom stats pf
#' @keywords internal
.gray_compare <- function(small, great, alpha = 0.05) {
  df2 <- small$p - 3
  Vr <- df2 * max(great$rss - small$rss, 0) / small$rss
  p_value <- stats::pf(Vr, 1, df2, lower.tail = FALSE)
  list(
    Vr = Vr, df1 = 1, df2 = df2, p_value = p_value,
    interpretation = if (isTRUE(p_value < alpha)) {
      paste0("small circle is a significant improvement over the great circle (p<", alpha, ")")
    } else {
      paste0("no significant improvement over the great circle (p>=", alpha, ")")
    }
  )
}

# Fit several point sets to circles about one shared center (Gray et al., 1980, Table 2, last row)
#   groups  list of groups, each list(A = matrix of unit vectors, radius = "free") for a small circle
#           with an unknown radius, or list(A = matrix, radius = <angle in radians>) for
#           a fixed radius, e.g. pi / 2 for a great circle. All free groups share one radius.
#   axial   whether the vectors are axes, e.g. poles
#' @keywords internal
fit_concentric_circles <- function(groups, axial = TRUE, tol = 1e-8, max_iter = 100, verbose = FALSE) {
  A <- do.call(rbind, lapply(groups, function(g) unname(as.matrix(g$A))))
  radius <- lapply(groups, function(g) rep(if (identical(g$radius, "free")) NA_real_ else g$radius, nrow(g$A)))
  id <- factor(rep(seq_along(groups), lengths(radius)))
  
  fit <- .fit_circle(A, unlist(radius), axial, tol, max_iter, verbose)
  list(
    x = fit$u, x4 = fit$theta, r = fit$value,
    group_residuals = unname(split(fit$residuals, id)),
    iterations = fit$iterations, converged = fit$converged, groups = groups
  )
}

# Ramsay regression ------------------------------------------------------------

#' Cone or Plane Best Fit of Conically or Cylindrical Disposed Plane Poles
#'
#' Finding the best fit pole of rotation for a given set of points that are
#' assumed to lie on a mutual small or great circle using the algorithm of Ramsay (1967).
#'
#' @param x matrix, where the rows are the observations and the columns are the coordinates of points
#'
#' @details A plane \eqn{z = -(A x + B y + C)} is fitted to the end points of the unit vectors
#' (\eqn{C = 0} for a great circle) by linear least squares. Only the
#' deviations along \eqn{z} are minimized. Thus, the result depends on the coordinate system, and there is no solution
#' for a horizontal axis. [regression_gray()] does not have these limitations.
#'
#' @references Ramsay, J. G. (1967). Folding and Fracturing of Rocks. McGraw-Hill. p. 18-21
#' @returns numeric vector with
#' \describe{
#' \item{`x`,`y`,`z`}{Cartesian coordinates of best fit pole of plane or cone axis,}
#' \item{`e`}{sum of the squared deviations of the vectors from the best fit plane, measured normal to the plane, and}
#' \item{`K`}{(only for cones) half apical angle of best fit cone (in radians), never more than \eqn{\pi/2}.}
#' }
#' @name best_pole
#' @keywords internal
#'
#' @examples
#' \dontrun{
#' # example from Ramsay, 1967, p. 20. Direction angles, a minus sign means a negative cosine
#' x <- rbind(
#'   c(-67, -31, -71),
#'   c(-62, -53, -50),
#'   c(-62, -75, -34),
#'   c(-58, 85, -34),
#'   c(-79, 40, -52),
#'   c(90, 14, -75),
#'   c(80, 10, 90)
#' )
#' x <- ifelse(x < 0, -1, 1) * cos(x * pi / 180)
#'
#' # the same axes as in the book, pointing to the other side
#' regression_cone_ramsay(x) # expect: -c(0.856, -0.157, -0.492), K = 1.56207
#' regression_plane_ramsay(x) # expect: c(0.852, -0.154, -0.502)
#' }
NULL

#' @rdname best_pole
regression_cone_ramsay <- function(x) .ramsay(x, cone = TRUE)

#' @rdname best_pole
regression_plane_ramsay <- function(x) .ramsay(x, cone = FALSE)

#' @keywords internal
.ramsay <- function(x, cone) {
  x <- unname(unclass(as.matrix(x)))
  X <- cbind(x[, 1:2], if (cone) 1)
  fit <- qr(X)
  if (fit$rank < ncol(X)) stop("No solution: there are too few different vectors, or the axis is horizontal", call. = FALSE)
  
  # A x + B y + z = -C, divided by the length of (A, B, 1)
  p <- qr.coef(fit, -x[, 3])
  axis <- c(p[1:2], 1) / sqrt(sum(p[1:2]^2) + 1)
  cos_K <- if (cone) -p[3] * axis[3] else 0
  e <- sum((drop(x %*% axis) - cos_K)^2)
  
  if (!cone) return(c(x = -axis[1], y = -axis[2], z = -axis[3], e = e))
  if (cos_K < 0) {
    axis <- -axis
    cos_K <- -cos_K
  }
  c(x = axis[1], y = axis[2], z = axis[3], e = e, K = acos(min(cos_K, 1)))
}

# Geodesic regression ----------------------------------------------------------

#' Least-Squares Geodesic Regression of Small and Great Circles for Spherical Data
#'
#' Fits a great or small circle to a set of vectors, either to the directions alone, or as
#' a steady rotation that depends on an independent scalar variable.
#'
#' @inheritParams sph_mean
#' @param val A vector of real numbers. Values of the independent scalar variable, e.g. distance or time. Same length as `x`.
#' If `NULL` (the default), the circle is fitted to the directions alone.
#' @param iterations A real number (positive integer). A bound on the number of numerical optimization iterations allowed.
#' @param n_points A real number (positive integer). The number of points along the regression curve requested.
#' @param num_seeds A real number (positive integer). The number of starting solutions that are optimized if there is a `val`.
#' They are the best ones of a regular grid, i.e. the result is not random.
#' @param max_rotation numeric. Bound on the total rotation between the smallest and the largest `val`, in degrees. Default is 360,
#' i.e. one full turn in both directions.
#'
#' @details
#' **Without `val`**, the squared angular distances of the vectors from the circle are minimized, as in [regression_gray()].
#' The order of the vectors does not matter. This is what is needed for fold axes, i.e. for poles to bedding or cleavage.
#'
#' **With `val`**, the vector \eqn{x_i} is predicted at the position \eqn{\exp(M s_i) b} on the circle, where \eqn{s_i} is the value of `val`.
#' The squared angular distances of the vectors from their *predicted positions* are
#' minimized (Davis and Titus, 2017, Section 6.2). Use this only if `val` has a meaning. Row
#' numbers (`val = seq_len(nrow(x))`) assume that the data are equally spaced along the circle and sorted.
#' A fast enough rotation fits any data. Hence `max_rotation`, and the significance should be
#' tested using [perm_rsq()].
#'
#' Lines and planes are axes, rays and vectors are directed.
#'
#' @returns list. \describe{
#' \item{`vec`}{axis of best-fit great- or small-circle. `"Vec3"` or `"Ray"` if `x` has this class, `"Line"` otherwise}
#' \item{`cone`}{half-apical angle of the best-fit circle, never more than 90&deg;, which is a great circle}
#' \item{`convergence`}{An integer code. `0` indicates successful completion.}
#' \item{`min_eigenvalue`}{Positive if successful completion}
#' \item{`r_squared`}{\eqn{R^2 = 1 - E / J} of the regression, where \eqn{E} is half of the mean squared residual and \eqn{J} is the Fr&#233;chet variance}
#' \item{`points`}{A set of Vec3 points for the regression line, or for the entire circle if there is no `val`}
#' \item{`range`}{Rotation about `vec` (right-hand rule) per unit of `val`. `NA` if there is no `val`.}
#' \item{`prediction`}{Function that returns the predicted vectors for given values of `val`. `NULL` if there is no `val`.}
#' }
#' Angles are in radians if `x` is of class `"Vec3"`, and in degrees otherwise.
#' @name best_fit
#' @family geodesic-regression
#'
#' @references Davis, J.R. and Titus, S.J. (2017). Modern methods of analysis
#' for three-dimensional orientational data. Journal of Structural Geology, 96,
#' 65–89. \doi{10.1016/j.jsg.2017.01.002}
#'
#' @examples
#' data("gray_example")
#' cleavage <- gray_example[1:8, ]
#' bedding <- gray_example[9:16, ]
#'
#' bestgc_clea <- regression_greatcircle(cleavage)
#' bestgc_bedd <- regression_greatcircle(bedding)
#'
#' bestsc_clea <- regression_smallcircle(cleavage)
#' bestsc_bedd <- regression_smallcircle(bedding)
#'
#' stereoplot()
#' points(cleavage, col = "blue")
#' points(bedding, col = "red", pch = "x")
#'
#' # best for cleavage
#' lines(bestsc_clea$vec, bestsc_clea$cone, col = "lightblue")
#' points(bestsc_clea$vec, col = "lightblue", pch = 16)
#' lines(bestgc_clea$vec, lty = 2, col = "blue")
#' points(bestgc_clea$vec, col = "blue", pch = 17)
#'
#' # best for bedding
#' lines(bestsc_bedd$vec, bestsc_bedd$cone, col = "sienna")
#' points(bestsc_bedd$vec, col = "sienna", pch = 16)
#' lines(bestgc_bedd$vec, lty = 2, col = "red")
#' points(bestgc_bedd$vec, col = "red", pch = 17)
#'
#' # Lines that rotate by 2 degrees per km along a profile
#' set.seed(20250411)
#' km <- sort(runif(30, 0, 50))
#' l <- Line(20 + 2 * km, rnorm(30, 10, 5))
#' r <- regression_greatcircle(l, val = km)
#' r$range
#' r$r_squared
#' Line(r$prediction(c(0, 25, 50)))
NULL

#' @rdname best_fit
#' @export
regression_greatcircle <- function(x, val = NULL, iterations = 1000L, n_points = 100L, num_seeds = 5L, max_rotation = 360) {
  .circle_regression(x, val, FALSE, num_seeds, iterations, n_points, max_rotation)
}

#' @rdname best_fit
#' @export
regression_smallcircle <- function(x, val = NULL, num_seeds = 5L, iterations = 1000L, n_points = 100L, max_rotation = 360) {
  .circle_regression(x, val, TRUE, num_seeds, iterations, n_points, max_rotation)
}

#' @keywords internal
.circle_regression <- function(x, val, small, num_seeds, iterations, n_points, max_rotation) {
  if (!is.null(val)) {
    val <- as.numeric(val)
    if (length(val) != nrow(x)) stop("`val` must have one element for each observation", call. = FALSE)
    x <- x[!is.na(val), ]
    val <- val[!is.na(val)]
  }
  d <- .regression_data(x, if (small) 4 else 3)
  val <- val[d$ok]
  
  fit <- if (is.null(val)) {
    .fit_circle(d$v, rep(if (small) NA else pi / 2, nrow(d$v)), d$axial, max_iter = iterations)
  } else {
    if (diff(range(val)) == 0) stop("All elements of `val` are the same", call. = FALSE)
    .fit_rotation(d$v, val, small, d$axial, num_seeds, iterations, deg2rad(max_rotation))
  }
  theta <- if (small) fit$theta else pi / 2
  
  # as positions on the circle: vector b at the angle `phi`
  frame <- if (is.null(val)) .tangent_axes(fit$u) else fit$frame
  position <- function(phi) {
    as.Vec3(outer(rep(cos(theta), length(phi)), fit$u) +
              sin(theta) * cbind(cos(phi), sin(phi)) %*% frame)
  }
  
  res <- list(
    vec = .circle_axis(fit$u, x),
    cone = .angle_unit(theta, x),
    convergence = as.integer(!fit$converged),
    min_eigenvalue = fit$min_eigenvalue,
    r_squared = 1 - fit$value / .total_squares(d$v, d$axial),
    range = NA_real_
  )
  if (is.null(val)) {
    phi <- seq(0, 2 * pi, length.out = n_points)
  } else {
    res$range <- .angle_unit(fit$rate, x)
    res$prediction <- function(val) position(fit$rate * (val - fit$center))
    phi <- fit$rate * (seq(min(val), max(val), length.out = n_points) - fit$center)
  }
  if (n_points >= 1) res$points <- position(phi)
  res
}

# Least-squares fit of a steady rotation about a fixed axis.
# In its own coordinates, the circle is q = (sin(theta) cos(w s), sin(theta) sin(w s), cos(theta)),
# where s is `val`, scaled to [-0.5, 0.5]. The prediction is R q.
#' @keywords internal
.fit_rotation <- function(v, val, small, axial, num_seeds, max_iter, max_rotation) {
  n <- nrow(v)
  width <- diff(range(val))
  center <- mean(range(val))
  s <- (val - center) / width
  circle <- function(theta, w) cbind(sin(theta) * cos(w * s), sin(theta) * sin(w * s), cos(theta))
  
  distance <- function(p) {
    a <- rowSums(v * p)
    b <- sqrt(pmax(1 - a^2, 0))
    atan2(b, if (axial) abs(a) else a)
  }
  # rotation that moves the rows of q as close as possible to the rows of v
  best_rotation <- function(v, q) {
    d <- svd(base::crossprod(v, q))
    d$u %*% (c(1, 1, sign(det(d$u) * det(d$v))) * t(d$v))
  }
  
  # Starting solutions: for a given theta and w, the best rotation is known. For axes, the signs are not
  # known. Start with signs that change as little as possible along `val`, and with the ones closest to the mean
  signed <- list(v)
  if (axial) {
    i <- order(s)
    signed <- list(replace(v, cbind(rep(i, 3), rep(1:3, each = n)), .align_axes(v[i, , drop = FALSE])), .align_signs(v, rep(1 / n, n)))
  }
  grid <- expand.grid(
    w = seq(-max_rotation, max_rotation, length.out = 2 * ceiling(max_rotation / (pi / 12)) + 1),
    theta = if (small) c(15, 35, 55, 75, 90) * pi / 180 else pi / 2,
    sign = seq_along(signed)
  )
  starts <- lapply(seq_len(nrow(grid)), function(i) {
    q <- circle(grid$theta[i], grid$w[i])
    y <- signed[[grid$sign[i]]]
    R <- best_rotation(y, q)
    if (axial) {
      for (k in 1:3) {
        flip <- rowSums(y * (q %*% t(R))) < 0
        if (!any(flip)) break
        y[flip, ] <- -y[flip, ]
        R <- best_rotation(y, q)
      }
    }
    list(R = R, theta = grid$theta[i], w = grid$w[i], value = sum(distance(q %*% t(R))^2))
  })
  starts <- starts[order(vapply(starts, `[[`, numeric(1), "value"))]
  # not the same solution twice
  w <- vapply(starts, `[[`, numeric(1), "w")
  theta <- vapply(starts, `[[`, numeric(1), "theta")
  starts <- starts[!duplicated(cbind(round(abs(w), 6), round(theta, 6)))]
  starts <- starts[seq_len(min(num_seeds, length(starts)))]
  
  run <- function(start) {
    # parameters: rotation vector, w, and theta. |w| <= max_rotation
    f <- function(p) {
      R <- rotExp(rotAntisymmetricFromVector(p[1:3])) %*% start$R
      theta <- if (small) p[5] else pi / 2
      pred <- circle(theta, p[4]) %*% t(R)
      a <- rowSums(v * pred)
      if (axial) pred <- pred * ifelse(a < 0, -1, 1)
      # vector along the rotation axis from the prediction to the data, its length is the distance
      axis <- cbind(
        pred[, 2] * v[, 3] - pred[, 3] * v[, 2],
        pred[, 3] * v[, 1] - pred[, 1] * v[, 3],
        pred[, 1] * v[, 2] - pred[, 2] * v[, 1]
      )
      b <- sqrt(rowSums(axis^2))
      dist <- atan2(b, if (axial) abs(a) else a)
      c(axis * ifelse(b < 1e-12, 1, dist / b), 100 * max(abs(p[4]) - max_rotation, 0))
    }
    fit <- .least_squares(c(0, 0, 0, start$w, if (small) start$theta), f, max_iter = max_iter)
    fit$f <- f
    fit$R0 <- start$R
    fit
  }
  fits <- lapply(starts, run)
  best <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]
  
  R <- rotExp(rotAntisymmetricFromVector(best$par[1:3])) %*% best$R0
  u <- R[, 3]
  frame <- t(R[, 1:2])
  w <- best$par[4]
  theta <- if (small) best$par[5] else pi / 2
  
  # the same circle with a radius of 90 degrees or less, and axes that point down
  theta <- theta %% (2 * pi)
  if (theta > pi) {
    theta <- 2 * pi - theta
    frame <- -frame
  }
  turn <- FALSE
  if (theta > pi / 2) {
    theta <- pi - theta
    if (axial) frame <- -frame else turn <- TRUE # axes: the opposite side of the cone
  }
  if (axial && u[3] < 0) {
    frame <- -frame
    turn <- TRUE
  }
  if (turn) { # the same rotation, described about -u
    u <- -u
    frame[2, ] <- -frame[2, ]
    w <- -w
  }
  
  list(
    u = u, theta = theta, frame = frame, rate = w / width, center = center, value = best$value,
    converged = best$converged, min_eigenvalue = .min_eigenvalue(best$par, best$f, n)
  )
}

## Permutation

#' Permutation Tests of Regressions
#'
#' `perm_rsq` retrieves the \eqn{R^2} values from successful `n_perm` permutations
#' of a regression function.
#' `perm_rsq_pvalue` post-processes this vector to count how many of its entries
#' exceed the original \eqn{R^2} value. That fraction is a p-value for the null
#' hypothesis that the regression result is meaningless, i.e. that `x` does not depend on `val`
#' (Davis and Titus, 2017, Section 6.2).
#'
#' @param n_perm A real number (positive integer). The number of permutations to try.
#' @param FUN An R function with the arguments `x` and `val`. Must return a result list with fields `convergence`,
#' `min_eigenvalue`, `r_squared`. Typically [regression_greatcircle()] or [regression_smallcircle()].
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, the vectors of the regression.
#' @param val A real vector. The values of the independent variable, which are permuted. Same length as `x`.
#' @param ... Other arguments passed to `FUN`.
#' @param r_perm vector of permutated \eqn{R^2} values
#' @param r original \eqn{R^2} value, or the result of `FUN` for the original data (with the same `val`)
#'
#' @return `perm_rsq` returns a a real vector. The maximum length is `n_perm`.
#' Often the length is less than `n_perm`, because the regression failed (as
#' signaled by `convergence != 0` or `min_eigenvalue <= 0`).
#'
#' `perm_rsq_pvalue` returns the p-value.
#'
#' @references Davis, J.R. and Titus, S.J. (2017). Modern methods of analysis
#' for three-dimensional orientational data. Journal of Structural Geology, 96,
#' 65–89. \doi{10.1016/j.jsg.2017.01.002}
#'
#' @name perm-rsq
#' @family geodesic-regression
#' @importFrom future.apply future_vapply
#'
#' @examples
#' set.seed(20250411)
#' # Lines along a profile
#' km <- sort(runif(20, 0, 50))
#' l <- Line(20 + 0.5 * km, rnorm(20, 10, 10))
#'
#' # original regression
#' r <- regression_greatcircle(l, val = km)
#'
#' # permutation test
#' pr <- perm_rsq(100, FUN = regression_greatcircle, x = l, val = km)
#'
#' # p-value
#' perm_rsq_pvalue(pr, r)
NULL

#' @rdname perm-rsq
#' @export
perm_rsq <- function(n_perm, FUN, x, val, ...) {
  if (missing(val)) stop("`val` is missing. Without an independent variable, there is nothing to permute", call. = FALSE)
  stopifnot(length(val) == nrow(x))
  args <- list(...)
  
  perms <- future.apply::future_vapply(
    seq_len(n_perm), function(i) {
      regr <- do.call(FUN, c(list(x = x, val = val[sample.int(length(val))]), args))
      c(regr$convergence, regr$min_eigenvalue, regr$r_squared)
    },
    FUN.VALUE = numeric(3),
    future.seed = TRUE
  )
  
  success <- perms[1, ] == 0 & perms[2, ] > 0
  perms[3, success]
}

#' @rdname perm-rsq
#' @export
perm_rsq_pvalue <- function(r_perm, r) {
  if (is.list(r)) r <- r$r_squared
  mean(r_perm > r)
}
