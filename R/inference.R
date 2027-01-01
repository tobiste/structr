## Needs vector_math.R (.is_axis, .same_class), vector_stats.R (.vec_stats, fisher_statistics),
## ortensor.R (.complete_units), confidence.R (.sphere_ellipse, .tangent_axes),
## sph_distributions.R (.log_fb_const), and tests.R (.fisher_kappa_mle).

# Helpers ----------------------------------------------------------------------

# Eigenvalues (descending) and eigenvectors (columns) of the orientation tensor
#' @keywords internal
.axis_stats <- function(x, w = NULL) {
  stopifnot(.is_vector(x))
  obs <- .complete_units(x, w)
  tBar <- unname(base::crossprod(obs$x, obs$w * obs$x)) / sum(obs$w)
  eig <- eigen(tBar, symmetric = TRUE)
  list(
    n = nrow(obs$x), tBar = tBar, vectors = unname(eig$vectors),
    values = ifelse(eig$values < 1e-14, 0, eig$values) # rounding errors
  )
}

# Axes (rows of `v`) as lines, or as vectors if the data are vectors
#' @keywords internal
.axis_class <- function(v, x) {
  v <- as.Vec3(v)
  if (is.Vec3(x)) v else Line(v)
}

# MLE -------------------------------------------------------------------------

#' Maximum likelihood estimation of the Fisher parameters.
#'
#' MLE parameters describing a von Mises-Fisher distribution for isotropic directional vectors.
#'
#' @inheritParams sph_mean
#'
#' @details The MLE of the mean direction is the sample mean direction, and \eqn{\hat{\kappa}} is the
#' solution of
#' \deqn{\coth \hat{\kappa} - 1 / \hat{\kappa} = \bar{R}}
#' (Jupp and Mardia, 1989, Section 3.2; Mardia and Jupp, 2000, p. 198).
#' \eqn{\hat{\kappa}} is biased. The estimate of [fisher_inference()] is less biased, especially for small samples.
#'
#' Lines and planes are axes. Their signs are chosen as explained in [sph_mean()]. This is a good
#' approximation for concentrated data only. Otherwise, use [watson_MLE()] or [bingham_MLE()].
#'
#' @return A list with members
#' \describe{
#' \item{`muHat`}{the mean, identical to [sph_mean()]. Same class as `x`.}
#' \item{`rBar`}{non-negative real number. Mean resultant length.}
#' \item{`kappaHat`}{a non-negative real number. Concentration parameter \eqn{\kappa} of the Fisher distribution. `Inf` if all vectors are identical.}
#' }
#'
#' @references
#' Jupp, P. E., & Mardia, K. V. (1989). A unified view of the theory of directional statistics, 1975-1988.
#' International Statistical Review, 57(3), 261–294.
#'
#' Mardia, K. V., & Jupp, P. E. (2000). Directional Statistics. John Wiley & Sons Ltd.
#'
#' @export
#' @family distribution-MLE
#' @seealso [fisher_inference()] for confidence regions, and [rvmf()] to
#' simulate a distribution. [vmf_MLE()] gives the same estimates and the log-likelihood.
#'
#' @examples
#' set.seed(20250411)
#' x <- rvmf(100, mu = Ray(120, 50), k = 5)
#'
#' fisher_MLE(x)
fisher_MLE <- function(x, w = NULL, na.rm = TRUE) {
  rBar <- mrl(x, w, na.rm)
  list(muHat = sph_mean(x, w, na.rm), rBar = rBar, kappaHat = .fisher_kappa_mle(rBar))
}


#' Maximum likelihood estimation of Spherical Rotational Symmetric Distributions
#'
#' MLE parameters of a von Mises-Fisher or Kent distribution.
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
#'  rows are the observations and the columns are the coordinates.
#'
#' @details Both are distributions of directed vectors. The signs of lines and planes are chosen as explained in
#' [sph_mean()], which is a good approximation for concentrated data only.
#'
#' For the Kent distribution, the axes are the moment estimates (Kent, 1982, Section 4). They are close to
#' the MLE if the distribution is concentrated or not too elliptical (Kent, 1982, p. 75).
#' Given the axes, \eqn{\kappa} and \eqn{\beta} maximize the likelihood, using the exact
#' normalizing constant.
#'
#' @return `vmf_MLE()` returns a list with
#' \describe{
#' \item{`loglik`}{the maximum of the log-likelihood,}
#' \item{`mu`}{the mean direction, same class as `x`, and}
#' \item{`kappa`}{the concentration.}
#' }
#' `kent_MLE()` returns a list with
#' \describe{
#' \item{`G`}{the mean, major, and minor axis (one per row), same class as `x`,}
#' \item{`param`}{the concentration \eqn{\kappa}, the ellipticity \eqn{\beta}, and the angle
#' \eqn{\psi} (radians) of the major axis (Kent, 1982, eq. 4.6),}
#' \item{`logcon`}{the logarithm of the normalizing constant, and}
#' \item{`loglik`}{the maximum of the log-likelihood.}
#' }
#'
#' @references Kent, J. T. (1982). The Fisher-Bingham distribution on the sphere.
#' Journal of the Royal Statistical Society B, 44(1), 71–80.
#'
#' @name dist.mle
#'
#' @family distribution-MLE
#' @seealso [fisher_inference()] for confidence regions, and [rvmf()] and [rkent()] to
#' simulate a distribution. [fisher_MLE()] gives the same estimates for the Fisher distribution.
#'
#' @examples
#' set.seed(20250411)
#' x <- rvmf(100, mu = Ray(120, 50), k = 5)
#' vmf_MLE(x)
#'
#' x2 <- rkent(100, mu = Ray(120, 50), k = 5, b = 1)
#' kent_MLE(x2)
NULL

#' @rdname dist.mle
#' @export
vmf_MLE <- function(x) {
  s <- .vec_stats(x)
  k <- .fisher_kappa_mle(s$Rbar)
  list(
    loglik = s$n * (k * s$Rbar - .log_fb_const(c(0, 0, k), c(0, 0, 0))),
    mu = .same_class(s$mu, x),
    kappa = k
  )
}

#' @rdname dist.mle
#' @export
kent_MLE <- function(x) {
  s <- .vec_stats(x)
  mu <- s$mu
  
  # Kent (1982, p. 74-75): the axes diagonalize the tensor in the plane normal to the mean
  E <- .tangent_axes(mu)
  w <- s$v %*% t(E)
  eig <- eigen(base::crossprod(w) / nrow(w), symmetric = TRUE)
  major <- drop(eig$vectors[, 1] %*% E)
  r1 <- s$Rbar
  r2 <- eig$values[1] - eig$values[2]
  
  fit <- .kent_kappa_beta(r1, r2)
  if (2 * fit$b >= fit$k) {
    warning("2 * beta >= kappa: the fitted Kent distribution has two modes", call. = FALSE)
  }
  
  # angle of the major axis, relative to the columns 2 and 3 of H (Kent, 1982, eq. 4.5)
  colat <- acos(max(min(mu[1], 1), -1))
  lon <- atan2(mu[3], mu[2])
  h2 <- c(-sin(colat), cos(colat) * cos(lon), cos(colat) * sin(lon))
  h3 <- c(0, -sin(lon), cos(lon))
  psi <- atan(sum(major * h3) / sum(major * h2))
  
  G <- rbind(mean = mu, major = major, minor = cross(mu, major))
  nm <- rownames(G)
  G <- .same_class(G, x)
  rownames(G) <- nm
  
  list(
    G = G,
    param = c(kappa = fit$k, beta = fit$b, psi = psi),
    logcon = fit$logcon,
    loglik = s$n * (fit$k * r1 + fit$b * r2 - fit$logcon)
  )
}

# MLE of kappa and beta from the two shape quantities of Kent (1982, eq. 4.7)
#' @keywords internal
.kent_kappa_beta <- function(r1, r2) {
  if (1 - r1 < 1e-12 || 2 - 2 * r1 - r2 < 1e-12) {
    stop("The data are identical or on a great circle. The MLE does not exist", call. = FALSE)
  }
  logcon <- function(p) .log_fb_const(c(p[1], 0, 0), c(0, -p[2], p[2]))
  nll <- function(p) logcon(p) - p[1] * r1 - p[2] * r2
  
  # asymptotic moment estimates (Kent, 1982, p. 75)
  a <- 1 / (2 - 2 * r1 - r2)
  b <- 1 / (2 - 2 * r1 + r2)
  start <- c(a + b, (a - b) / 2)
  fit <- stats::optim(start, nll,
                      method = "L-BFGS-B", lower = 0,
                      control = list(parscale = rep(start[1], 2), factr = 10, maxit = 1000)
  )
  list(k = fit$par[1], b = fit$par[2], logcon = logcon(fit$par))
}


#' Maximum likelihood estimation of the Bingham distribution parameters.
#'
#' MLE parameters of a Bingham distribution for anisotropic axial vectors.
#' The Bingham probability density is proportional to \eqn{\exp{(-x^T A x)}}, not \eqn{\exp{(x^T A x)}}.
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the rows are
#' the observations and the columns are the coordinates. All are treated as axes.
#' @param w optional weights for each observation in `x`. A vector of real
#' numbers (non-negative), of length equal to `x`. They need not sum to 1;
#' the function automatically normalizes them to do so.
#' @param n_steps A real number (positive integer). The maximum number of steps to
#' use in the numerical optimization.
#'
#' @details `A` has the same eigenvectors as the orientation tensor. Its eigenvalues maximize the likelihood, using
#' the exact normalizing constant. The
#' density does not change if a constant is added to all eigenvalues. Here, they sum to zero.
#'
#' @return A list with members
#' \describe{
#' \item{`error`}{integer; increase `n_steps` if `error` != 0,}
#' \item{`minEigenvalue`}{the minimum eigenvalue of the Hessian at the putative optimum; worry if this is not positive,}
#' \item{`A`}{symmetric 3x3 real matrix A,}
#' \item{`values`}{the eigenvalues of A in ascending order; sum to zero, and}
#' \item{`vectors`}{the eigenvectors of A, one in each row. The first one is the mode of the
#' distribution. Object of class `"Vec3"` if `x` is a `"Vec3"` object, and `"Line"` otherwise.}
#' }
#'
#' @export
#' @family distribution-MLE
#' @seealso [bingham_inference()] for confidence regions, and [rbingham()] to
#' simulate a distribution.
#'
#' @examples
#' set.seed(2025041)
#' r <- bingham_MLE(example_planes)
#' print(r)
#'
#' stereoplot()
#' points(example_planes, cex = 0.7)
#' points(r$vectors, col = "red", pch = 16, cex = 1.5)
#'
#' rnd <- rbingham(100, r$A, "Plane")
#' points(rnd, col = "grey", cex = 0.7, pch = 16)
bingham_MLE <- function(x, w = NULL, n_steps = 1000L) {
  s <- .axis_stats(x, w)
  fit <- .bingham_values(s$values, n_steps)
  
  if (fit$error != 0) warning("Error is not zero! Consider increasing n_steps", call. = FALSE)
  if (fit$minEigenvalue < 0) warning("Minimum eigenvalue is negative!", call. = FALSE)
  
  A <- s$vectors %*% (fit$values * t(s$vectors))
  list(
    error = fit$error, minEigenvalue = fit$minEigenvalue, A = (A + t(A)) / 2,
    values = fit$values, vectors = .axis_class(t(s$vectors), x)
  )
}

# Eigenvalues of A (ascending, sum 0) from the eigenvalues of the orientation tensor (descending)
#' @keywords internal
.bingham_values <- function(lambda, n_steps = 1000L) {
  if (lambda[3] < 1e-12) {
    stop("The data are identical or on a great circle. The MLE does not exist", call. = FALSE)
  }
  nll <- function(a) .log_fb_const(c(0, 0, 0), a) + sum(a * lambda)
  
  # concentrations relative to the first axis, starting with the values for concentrated data
  start <- pmax(1 / (2 * lambda[2:3]) - 1.5, 0)
  scale <- pmax(start, 1)
  fit <- stats::optim(start, function(k) nll(c(0, k)),
                      method = "L-BFGS-B", lower = 0,
                      control = list(parscale = scale, factr = 10, maxit = n_steps)
  )
  values <- c(0, sort(fit$par))
  values <- values - mean(values)
  
  H <- stats::optimHess(values[1:2], function(a) nll(c(a, -sum(a))),
                        control = list(ndeps = rep(1e-3 * scale[1], 2))
  )
  list(
    values = values, minEigenvalue = min(eigen(H, symmetric = TRUE, only.values = TRUE)$values),
    # 52 only says that the line search can not improve the result any more
    error = if (fit$convergence == 52) 0L else fit$convergence
  )
}


#' Maximum Likelihood Estimation of the Watson Distribution Parameters.
#'
#' MLE parameters describing a Watson distribution for isotropic axial vectors.
#' From Mardia and Jupp (2000, Section 10.3.2).
#'
#' @inheritParams watson_inference
#'
#' @details The density is proportional to \eqn{\exp(\kappa (\mu^T x)^2)}. \eqn{\hat{\kappa}} is the exact solution of
#' \eqn{E[(\hat{\mu}^T x)^2] = d_3}, where \eqn{d_3} is the largest (bipolar) or the smallest (girdle)
#' eigenvalue of the orientation tensor. If `shape = NULL`, the shape with the larger likelihood is chosen.
#'
#' @return A list with members
#'  \describe{
#'  \item{`muHat`}{a line, the MLE of the mean (identical to [projected_mean()]
#'  if x has a bipolar shape), or the pole of the girdle. Same class as `x`.}
#'  \item{`kappaHat`}{a real number, the MLE of the concentration. Negative for a girdle.}
#'  \item{`shape`}{character, either `'bipolar'` or `'girdle'`,}
#'  \item{`d3`}{a positive real number, the D3 from which `kappaHat` was
#'  computed, and}
#'  \item{`eigenvalues`}{the eigenvalues of the \eqn{\bar{T}} matrix
#'  (orientation tensor), in descending order (see [ot_eigen()]).}
#'  }
#'
#' @references Mardia, K. V., & Jupp, P. E. (2000). Directional Statistics. John Wiley & Sons Ltd.
#'
#' @export
#' @family distribution-MLE
#' @seealso [watson_inference()] for confidence regions, and [rwatson()] to
#' simulate a distribution.
#'
#' @examples
#' r <- watson_MLE(example_lines)
#' print(r)
#'
#' plot(example_lines)
#' points(r$muHat, col = "red", pch = 16, cex = 1.5)
watson_MLE <- function(x, shape = NULL) {
  s <- .axis_stats(x)
  shape <- .watson_shape(s$values, shape)
  i <- if (shape == "bipolar") 1 else 3
  
  list(
    muHat = .same_class(s$vectors[, i], x), kappaHat = .watson_kappa_mle(s$values[i]),
    shape = shape, d3 = s$values[i], eigenvalues = s$values
  )
}

# The shape with the larger likelihood, unless `shape` is given
#' @keywords internal
.watson_shape <- function(lambda, shape = NULL) {
  if (!is.null(shape)) return(match.arg(shape, c("bipolar", "girdle")))
  if (lambda[3] < 1e-12) { # one of the likelihoods is infinite
    return(if (lambda[2] < 1e-12) "bipolar" else "girdle")
  }
  loglik <- function(d) {
    k <- .watson_kappa_mle(d)
    k * d - .log_fb_const(c(0, 0, 0), c(0, 0, -k))
  }
  if (loglik(lambda[1]) >= loglik(lambda[3])) "bipolar" else "girdle"
}

# Solves E[(mu'x)^2] = d for the Watson distribution
#' @keywords internal
.watson_kappa_mle <- function(d) {
  if (d <= 0) return(-Inf)
  if (d >= 1 - 1e-14) return(Inf)
  
  # E[t^2] of the density exp(k t^2) on [0, 1]
  moment <- function(k) {
    if (abs(k) < 1e-3) return(1 / 3 + 4 * k / 45 + 8 * k^2 / 945)
    if (k < 0) {
      z <- sqrt(-k)
      integral <- sqrt(pi) * (stats::pnorm(z * sqrt(2)) - 0.5) / z
      return((1 - exp(k) / integral) / (-2 * k))
    }
    # substitution u = k (1 - t), so that the peak is never missed
    integral <- stats::integrate(function(u) exp(-u * (2 - u / k)), 0, min(k, 40), rel.tol = 1e-11)$value / k
    (1 / integral - 1) / (2 * k)
  }
  
  if (abs(d - 1 / 3) < 1e-10) return(0)
  range <- if (d > 1 / 3) c(0, 2 / (1 - d)) else c(-1 / d, 0)
  stats::uniroot(function(k) moment(k) - d, range, tol = 1e-10 * max(abs(range)))$root
}


# Inference ---------------------------------------------------------------------

#' Confidence Region for the Fisher Distribution Mean.
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the rows are the observations and the columns are the coordinates.
#' @inheritParams watson_inference
#' @return A list with members
#'  \describe{
#'  \item{`muHat`}{the mean vector of the distribution (identical to [sph_mean()]).
#'  A line if `x` are lines or planes (the mean pole), and the same class as `x` otherwise.}
#'  \item{`kappaHat`}{a non-negative real number. The concentration parameter.}
#'  \item{`angle`}{a real number in `[0, pi]`. `angle` is the radius of the
#'  confidence region, measured along the surface of the sphere. In radians if
#'  `x` is a `Vec3` class, in degrees otherwise.}
#'  }
#'
#' @details These are the values of [fisher_statistics()] under other names.
#' Lines and planes are axes, see [sph_mean()]. To treat lines as directed, convert them using [Ray()].
#'
#' Experiments with Fisher-distributed data sets suggest that the sample size n doesn't affect the accuracy much. kappa == 1 is too dispersed, but kappa == 3 is fine.
#'
#' @export
#' @family distribution-inference
#' @seealso [rvmf()] for simulating a von Mises-Fisher distribution, and [fisher_MLE()] to
#' estimate distribution parameters.
#'
#' @source modified after `geologyGeometry` by Davis, J.R.
#'
#' @references Tauxe (2010, p. 214).
#' L. Tauxe 2010. Essentials of Paleomagnetism. xvi + 489 pp. Berkeley: University of California Press.
#'
#' @examples
#' set.seed(20250411)
#' x <- rvmf(100, mu = Ray(120, 50), k = 5)
#' r <- fisher_inference(x)
#' print(r)
#'
#' plot(x)
#' points(r$muHat, col = "red")
#' lines(r$muHat, ang = r$angle, col = "red")
fisher_inference <- function(x, alpha = 0.05) {
  s <- fisher_statistics(x, conf.level = 1 - alpha)
  list(muHat = if (is.Plane(x)) Line(s$mu) else s$mu, kappaHat = s$k, angle = s$alpha)
}


#' Confidence region for the mean of the Bingham distribution.
#'
#' Large-sample confidence region for the mean of a Bingham distribution for anisotropic axial vectors.
#'
#' @inheritParams bingham_MLE
#' @param n_points A real number (non-negative integer). If `n_points` > 0, then
#' this function constructs a curve for the boundary of the confidence region.
#' @param alpha A real number, between 0 and 1. The significance level for the confidence region (`0.05` by default).
#'
#' @details The semi-axis of the region from the mean (axis 1) toward axis \eqn{j} is
#' \deqn{\epsilon_{j} = \sqrt{\frac{\chi^2_{2; \alpha}}{2 n (a_j - a_1) (\lambda_1 - \lambda_j)}}}
#' where \eqn{\lambda} are the eigenvalues of the orientation tensor (trace 1) and \eqn{a} the eigenvalues of \eqn{A} from
#' [bingham_MLE()]. It follows from the second derivative of the log-likelihood
#' with respect to a rotation of the axes. If a semi-axis is larger than 90&deg;, the data do
#' not constrain the mean.
#'
#' @return A list with members `directions`, `scatter`, and `angles`. The first two
#' members are identical to `vectors` and `values` in [ot_eigen()]. `angles`
#' is a pair of real numbers. They describe the confidence region, as two
#' distances from the mean toward the two other principal directions (intermediate, minimum), measured
#' along the unit sphere's surface. In radians if `x` is a `"Vec3"` object, in degrees otherwise. If the inference fails, then the
#' angles are `NA`. If `n_points` > 0, then there is also a member `points`, with
#' `n_points` + 1 lines delineating the confidence region.
#'
#' @export
#' @family distribution-inference
#' @seealso [rbingham()] for simulating a Bingham distribution, and [bingham_MLE()] to
#' estimate distribution parameters. [bingham_ellipse()] does not need a Bingham distribution.
#'
#' @examples
#' r <- bingham_inference(example_planes, n_points = 1e3)
#' r$directions
#'
#' stereoplot()
#' points(example_planes, cex = 0.7)
#' points(r$directions, col = 1:3, pch = 16, cex = 1.5)
#' stereo_lines(r$points, col = "red")
bingham_inference <- function(x, n_points = 0L, alpha = 0.05) {
  stopifnot(alpha > 0, alpha < 1)
  s <- .axis_stats(x)
  a <- .bingham_values(s$values)$values
  
  information <- 2 * s$n * (a[2:3] - a[1]) * (s$values[1] - s$values[2:3])
  radii <- sqrt(stats::qchisq(alpha, 2, lower.tail = FALSE) / information)
  if (any(radii > pi / 2)) {
    warning("The data are too few or too dispersed for a confidence region", call. = FALSE)
    radii[] <- NA_real_
  }
  
  axes <- t(s$vectors)
  res <- list(
    directions = .axis_class(axes, x), scatter = s$values,
    angles = if (is.Vec3(x)) radii else rad2deg(radii)
  )
  if (n_points > 0 && !anyNA(radii)) {
    points <- .sphere_ellipse(axes[1, ], axes[2:3, ], radii, n_points + 1)
    res$points <- .axis_class(points, x)
  }
  res
}


#' One-sample inference about the mean of the Watson distribution.
#'
#' Assumes large concentration --- either kappa >> 0 or kappa << 0. From Mardia and Jupp (2000, Section 10.7.3).
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the rows are the observations and the columns are the coordinates.
#' All are treated as axes.
#' @param alpha A real number, between 0 and 1. The significance level for the confidence region.
#' @param shape `NULL` or character, either 'bipolar' or 'girdle'. If `NULL`, then
#' the shape with the larger likelihood is chosen.
#' @return A list with members `$shape`, `$tBar`, `$rhs`, `$pvalue`.
#'  \describe{
#'  \item{`shape`}{is either 'bipolar' or 'girdle'. If 'bipolar', then the confidence region consists of
#' all lines u such that `u^T %*% $tBar %*% u > $rhs`. If 'girdle', then the
#' confidence region consists of all lines u such that `u^T %*% $tBar %*% u < $rhs`.}
#' \item{`tBar`}{orientation tensor}
#' \item{`rhs`}{the limit for the confidence region, see `shape`}
#' \item{`pvalue`}{is an R function that takes as input one or more lines u0 and produces as output
#' real numbers in `[0, 1]` --- the p-values for the null hypothesis that the
#' Watson mean is u0.}
#' }
#'
#' @export
#' @importFrom stats pf qf
#' @family distribution-inference
#' @seealso [rwatson()] for simulating a Watson distribution, and [watson_MLE()] to
#' estimate distribution parameters.
#'
#' @examples
#' r <- watson_inference(example_lines)
#' print(r)
#'
#' r$pvalue(Line(60, 10))
watson_inference <- function(x, alpha = 0.05, shape = NULL) {
  stopifnot(alpha > 0, alpha < 1)
  s <- .axis_stats(x)
  tBar <- s$tBar
  n <- s$n
  if (n < 3) stop("At least 3 observations are needed", call. = FALSE)
  shape <- .watson_shape(s$values, shape)
  
  # f = scale * |u'Tu - t| has an F distribution with 2 and df2 degrees of freedom
  if (shape == "bipolar") {
    t <- s$values[1]
    df2 <- 2 * (n - 1)
    scale <- (n - 1) / (1 - t)
    side <- -1
  } else {
    t <- s$values[3]
    df2 <- n - 2
    scale <- (n - 2) / (2 * t)
    side <- 1
  }
  
  list(
    shape = shape, tBar = as.ortensor(tBar),
    rhs = t + side * stats::qf(alpha, 2, df2, lower.tail = FALSE) / scale,
    pvalue = function(u0) {
      u <- .unit_vectors(u0)
      f <- side * (rowSums((u %*% tBar) * u) - t) * scale
      stats::pf(f, 2, df2, lower.tail = FALSE)
    }
  )
}
