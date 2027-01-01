## Needs ortensor.R (.complete_obs, .complete_units, .rot_to_quat, .rot_projected_mean),
## geodesic_mean.R (pair2rot, symmetry_group) and tests.R (Test).

#' Tests of rotational symmetry of axes and rotations
#'
#' Tests whether the distribution of axes (lines, planes) is rotationally symmetric about its
#' major or minor principal axis, and whether the distribution of rotations (pairs, faults) about their
#' mean is spherical, prolate or oblate (Bachmann et al., 2010).
#'
#' @param x object of class `"Line"`, `"Plane"`, `"Ray"`, `"Vec3"`, `"Pair"`, or `"Fault"`, where the
#'  rows are the observations and the columns are the coordinates. Rays and vectors are treated as axes.
#'  Rows with missing values are removed.
#' @param method character. `"nonparametric"` (the default) is a large-sample test that does not assume a
#' particular distribution. `"bingham"` assumes a Bingham distribution and uses the maximum likelihood
#' estimates of its concentrations. `"concentrated"` is the approximation of `"bingham"` for highly
#' concentrated data. See details.
#' @param group Symmetry group of pairs or faults, see [symmetry_group()]. `NULL` (the default) is
#' `"line_in_plane"` for pairs, and `"ray_in_plane"` for faults. Ignored for other classes.
#' @inheritParams rayleigh_test3
#'
#' @details
#' Let \eqn{\lambda_1 \ge \dots \ge \lambda_p} be the eigenvalues of the orientation tensor of \eqn{n} axes in
#' \eqn{p} dimensions, and \eqn{a_i} its eigenvectors.
#'
#' **Lines, planes, and vectors** (\eqn{p = 3}):
#' \describe{
#' \item{`bipolar`}{The null hypothesis is symmetry about the major axis \eqn{a_1}, i.e.
#' \eqn{\lambda_2 = \lambda_3} (circular cluster).}
#' \item{`girdle`}{The null hypothesis is symmetry about the minor axis \eqn{a_3}, i.e.
#' \eqn{\lambda_1 = \lambda_2} (uniform girdle).}
#' }
#'
#' **Pairs and faults** are rotations, i.e. axes in \eqn{p = 4} dimensions (unit quaternions \eqn{\pm q}).
#' \eqn{a_1} is the mean rotation, and \eqn{\lambda_2, \lambda_3, \lambda_4} describe
#' the rotations from the mean to the data:
#' \describe{
#' \item{`spherical`}{\eqn{\lambda_2 = \lambda_3 = \lambda_4}: no preferred rotation axis.}
#' \item{`prolate`}{\eqn{\lambda_3 = \lambda_4}: symmetric about a single dominating rotation axis.}
#' \item{`oblate`}{\eqn{\lambda_2 = \lambda_3}: the rotation axes are symmetric about the axis with the least rotation.}
#' }
#' Spherical symmetry includes the other two. Hence, look at `prolate` and `oblate` only if
#' `spherical` is rejected.
#'
#' **Nonparametric statistics** (Bachmann et al., 2010, eqs. 49-51, 101, 104, 107, and 109). Let \eqn{S} be the
#' \eqn{r} axes that are not tested for equality, \eqn{q = p - r} the number of the others, and \eqn{\bar\lambda} the
#' mean of their eigenvalues. Then
#' \deqn{T = n q (q + 2) \frac{\sum_{i \notin S} (\lambda_i - \bar\lambda)^2}{2 \, \frac{1}{n}\sum_k (1 - \sum_{i \in S} (x_k^T a_i)^2)^2}}
#' is asymptotically chi-square distributed with \eqn{(q - 1)(q + 2) / 2} degrees of freedom: 2 if two, and 5 if three
#' eigenvalues are compared.
#'
#' **Bingham statistics** (eqs. 39, 42, 43, 69, and 70):
#' \deqn{T = n \sum_{i \notin S} (\hat\kappa_i - \bar\kappa) (\lambda_i - \bar\lambda)}
#' with the same degrees of freedom. For axes, they are identical to [watson_symmetry_test()].
#' For `method = "concentrated"`, \eqn{\hat\kappa_i \approx -1 / (2 \lambda_i)} (eqs. 44-47), which is valid only for
#' \eqn{\lambda_1 \approx 1}. Hence, there is no such test of a girdle.
#'
#' A rejected null hypothesis proves the absence of the symmetry, but a large p-value does not prove the symmetry.
#' All tests assume independent observations and large samples, and that the eigenvalues that are not compared
#' differ from the others: the tests are meaningless for (almost) uniformly distributed data
#' (test with [bingham_test()] first).
#' In simulations of symmetric Bingham distributions, the nonparametric test rejected 3 to 6% of the samples at the 95% level,
#' for 20 to 200 observations. The Bingham statistics rejected 5 to 15% for 20 observations, and
#' 4 to 6% for 200. They reject true symmetry far too often if the tails of the
#' distribution are heavier than those of a Bingham distribution. The nonparametric test does not.
#'
#' Pairs and faults have equivalent rotations (see `group`). The ones closest to the
#' mean ([projected_mean()]) are used. This cuts the tails of widely scattered data.
#'
#' @references Bachmann, F., Hielscher, R., Jupp, P. E., Pantleon, W., Schaeben, H., & Wegert, E. (2010).
#' Inferential statistics of electron backscatter diffraction data from within individual crystalline grains.
#' Journal of Applied Crystallography, 43(6), 1338–1355.
#'
#' @export
#' @return Named list of objects of class `"Test"`: `bipolar` and `girdle` (axes), or `spherical`,
#' `prolate`, and `oblate` (pairs and faults). The eigenvalues of the orientation tensor are given in `"extra"`, and the
#' Bingham concentrations \eqn{\kappa_i} (largest is 0) if they are used.
#' @family tests
#'
#' @examples
#' set.seed(20250411)
#' # circular cluster
#' rotational_symmetry_test(rwatson(200, mu = Line(120, 50), k = 10))
#'
#' # elongated cluster
#' x <- rbingham_eig(200, c(20, 5, 1), "Line")
#' rotational_symmetry_test(x)$bipolar
#' rotational_symmetry_test(x, method = "bingham")$bipolar
#'
#' # orientation of faults
#' rotational_symmetry_test(simongomez)
rotational_symmetry_test <- function(x, method = c("nonparametric", "bingham", "concentrated"),
                                     level = 0.95, group = NULL) {
  method <- match.arg(method)
  stopifnot(is.spherical(x), level > 0, level < 1)
  
  if (is.Pair(x)) {
    v <- .pair_quaternions(x, group)
    compare <- list(spherical = 2:4, prolate = 3:4, oblate = 2:3)
  } else {
    v <- .complete_units(x)$x
    compare <- list(bipolar = 2:3, girdle = 1:2)
    if (method == "concentrated") compare$girdle <- NULL
  }
  .symmetry_tests(v, compare, method, level)
}

# Tests for unit vectors `v` (rows, any dimension). Each element of `compare` are the
# eigenvalues (in descending order) that are equal under the null hypothesis.
#' @keywords internal
.symmetry_tests <- function(v, compare, method, level) {
  n <- nrow(v)
  p <- ncol(v)
  if (n <= p) stop("More than ", p, " complete observations are needed", call. = FALSE)
  
  e <- eigen(base::crossprod(v) / n, symmetric = TRUE)
  lambda <- e$values
  if (lambda[2] < 1e-14) stop("All observations are identical", call. = FALSE)
  if (method != "nonparametric" && lambda[p] < 1e-14) {
    stop("The smallest eigenvalue is zero. Use `method = \"nonparametric\"`", call. = FALSE)
  }
  
  kappa <- switch(method,
                  bingham = .bingham_kappa(lambda),
                  concentrated = c(0, -1 / (2 * lambda[-1]))
  )
  label <- switch(method,
                  nonparametric = "large-sample",
                  bingham = "Bingham",
                  concentrated = "concentrated Bingham"
  )
  extra <- list(lambda = lambda)
  if (!is.null(kappa)) extra$kappa <- kappa
  
  proj2 <- (v %*% e$vectors)^2
  centered <- function(y) y - mean(y)
  
  lapply(stats::setNames(names(compare), names(compare)), function(nm) {
    j <- compare[[nm]]
    q <- length(j)
    stat <- if (method == "nonparametric") {
      # 1 - sum of the other squared coordinates = sum of these
      q * (q + 2) * n * sum(centered(lambda[j])^2) / (2 * mean(rowSums(proj2[, j])^2))
    } else {
      n * sum(centered(kappa[j]) * centered(lambda[j]))
    }
    df <- (q - 1) * (q + 2) / 2
    
    Test(
      name      = sprintf("Test of %s symmetry (%s)", nm, label),
      statistic = stat,
      p_value   = stats::pchisq(stat, df = df, lower.tail = FALSE),
      df        = df,
      critical  = stats::qchisq(level, df = df),
      level     = level,
      source    = "Bachmann et al. (2010)",
      extra     = extra
    )
  })
}

# Unit quaternions (rows) of pairs or faults, using the equivalent rotations closest to the mean
#' @keywords internal
.pair_quaternions <- function(x, group = NULL) {
  fault <- is.Fault(x)
  if (is.null(group)) group <- if (fault) "ray_in_plane" else "line_in_plane"
  group <- symmetry_group(group)
  
  obs <- .complete_obs(x)
  rs <- pair2rot(if (fault) as.Fault(obs$x) else as.Pair(obs$x))
  center <- .rot_to_quat(.rot_projected_mean(rs, obs$w, group))
  
  t(vapply(rs, function(r) {
    copies <- vapply(group, function(g) .rot_to_quat(g %*% r), numeric(4))
    copies[, which.max(abs(center %*% copies))]
  }, numeric(4)))
}

# Maximum likelihood estimates of the Bingham concentrations, density ~ exp(sum(kappa * x^2)), in any
# dimension, from the eigenvalues (descending) of the orientation tensor. The largest is 0.
# Newton's method for E[x_j^2] = lambda_j (Bachmann et al. 2010, eq. 36).
#' @keywords internal
.bingham_kappa <- function(lambda, max_iter = 100L) {
  a <- (1 / lambda - 1 / lambda[1]) / 2 # a = -kappa; start with the values for concentrated data
  m <- .bingham_moments(a)
  obj <- m$log_const + sum(a * lambda)
  
  for (k in seq_len(max_iter)) {
    grad <- (lambda - m$m2)[-1]
    if (max(abs(grad) / lambda[-1]) < 1e-10) return(-a)
    step <- c(0, solve(m$cov[-1, -1], grad, tol = 0))
    
    # the objective function is convex, so that a shorter step always improves it
    for (s in 2^-(0:30)) {
      a_new <- a - s * step
      m_new <- .bingham_moments(a_new)
      obj_new <- m_new$log_const + sum(a_new * lambda)
      if (is.finite(obj_new) && obj_new <= obj + 1e-12 * max(1, abs(obj))) break
    }
    a <- a_new
    m <- m_new
    obj <- obj_new
  }
  warning("The Bingham concentrations did not converge", call. = FALSE)
  -a
}

# Log of the normalizing constant (up to a constant), mean and covariance matrix of x^2 for the
# density ~ exp(-sum(a * x^2)) on the unit sphere. Same contour integral as in `.log_fb_const()`:
# the moments are the derivatives of the integrand with respect to `a`.
#' @keywords internal
.bingham_moments <- function(a) {
  shift <- min(a)
  l <- a - shift
  p <- length(l)
  slope <- function(d) sum(1 / (2 * (l + d))) - 1
  d <- if (slope(p / 2) > -1e-12) p / 2 else stats::uniroot(slope, c(0.5, p / 2), tol = 1e-10)$root
  
  u <- 0.05 / sqrt(d) * (0:240)
  z <- d * (1 + 1i * u)^2
  g <- 1 / outer(z, l, `+`) # one column for each axis
  log_f <- z + rowSums(log(g)) / 2
  f <- (1 + 1i * u) * exp(log_f - Re(log_f[1]))
  f[1] <- f[1] / 2
  
  const <- sum(Re(f))
  m2 <- colSums(Re(f * g)) / (2 * const)
  m4 <- Re(t(g) %*% (f * g)) * (1 + 2 * diag(p)) / (4 * const)
  list(
    log_const = log(d) / 2 + log(const) + Re(log_f[1]) - shift,
    m2 = m2, cov = m4 - tcrossprod(m2)
  )
}
