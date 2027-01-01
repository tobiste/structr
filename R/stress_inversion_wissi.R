# WISSI: Weighted Iterative Sigma-Space Inversion
#
# Finds the unit stress vector x on the 5-sphere of Yamaji & Sato (2006) that
# minimises the upsilon misfit of Angelier (1990),
#
#   F(x) = sum_i w_i |lambda * s_i - tau_i(x)|^2,   lambda = sqrt(3) / 2,
#
# where s_i is the unit slip vector of the hanging wall, and tau_i the shear
# traction on the fault plane. tau_i is linear in x, so that
#
#   F(x) = x' A x - 2 g' x + const,   |x| = 1
#
# has an exact solution. The weights w_i contain the data quality and, iteratively,
# a robust kernel of the angle between s_i and tau_i (0 to 180 degrees).
#
# Conventions as in stress_inversion.R: x = north, y = east, z = down, compression
# is positive, poles point down.


# Robust kernels ---------------------------------------------------------------

# Huber kernel: gradual downweighting beyond threshold k
.w_huber <- function(alpha_deg, k = 30) {
  ifelse(alpha_deg <= k, 1, k / pmax(alpha_deg, 1e-6))
}

# Tukey bisquare: zero beyond threshold k
.w_tukey <- function(alpha_deg, k = 45) {
  ifelse(alpha_deg >= k, 0, (1 - (alpha_deg / k)^2)^2)
}

# Andrews sine: zero beyond threshold k
.w_andrews <- function(alpha_deg, k = 60) {
  u <- pi * pmax(alpha_deg, 1e-6) / k
  ifelse(alpha_deg >= k, 0, sin(u) / u)
}

# Flag outliers using MAD-based threshold (1.4826: consistent with normal sd)
.flag_outliers_mad <- function(alpha_deg, k = 2.5) {
  med <- stats::median(alpha_deg)
  alpha_deg > med + k * 1.4826 * stats::median(abs(alpha_deg - med))
}


# Core -------------------------------------------------------------------------

# Linear model of the shear tractions: P %*% x for the 5D stress vector x, and the
# slips scaled to lambda. Three rows (north, east, down) for each fault.
.wissi_model <- function(normals, slips) {
  list(
    P = .shear_design(normals, lapply(1:5, function(m) .y6_to_sigma(.B[, m]))),
    target = sqrt(3) / 2 * as.vector(t(slips)),
    s = slips
  )
}

# Best-fit stress vector (5D) for given weights
.wissi_solve <- function(model, w) {
  W <- rep(w, each = 3L)
  .min_on_sphere(
    base::crossprod(model$P * sqrt(W)),
    drop(base::crossprod(model$P, W * model$target))
  )
}

# Unit vector x that minimises x'Ax - 2g'x: x = (A - m I)^-1 g, where m is below the
# smallest eigenvalue of A and follows from |x| = 1
.min_on_sphere <- function(A, g) {
  e <- eigen(A, symmetric = TRUE)
  b <- drop(base::crossprod(e$vectors, g))
  d <- e$values - min(e$values)
  excess <- function(m) sum((b / (d + m))^2) - 1
  
  lower <- max(abs(b[length(b)]), 1e-12)
  upper <- sqrt(sum(b^2))
  m <- if (excess(lower) <= 0) {
    lower
  } else {
    stats::uniroot(excess, c(lower, upper), extendInt = "downX", tol = 1e-12)$root
  }
  x <- b / (d + m)
  drop(e$vectors %*% (x / sqrt(sum(x^2))))
}

# Angle (0 to 180 degrees) between slip and shear traction
.wissi_alpha <- function(model, x) {
  tau <- matrix(model$P %*% x, ncol = 3L, byrow = TRUE)
  cosine <- rowSums(tau * model$s) / pmax(sqrt(rowSums(tau^2)), 1e-12)
  acosd(pmax(-1, pmin(1, cosine)))
}

# WISSI on plain matrices of unit poles and slip vectors
wissi <- function(normals, slips,
                  weights = rep(1, nrow(normals)),
                  robust = TRUE,
                  robust_kernel = c("huber", "tukey", "andrews"),
                  robust_k_deg = 30,
                  max_iter = 200L,
                  tol_deg = 1e-4) {
  robust_kernel <- match.arg(robust_kernel)
  model <- .wissi_model(normals, slips)
  x <- .wissi_solve(model, weights)
  w_robust <- rep(1, nrow(normals))
  n_iter <- 0L
  
  # The Huber kernel comes first, because the result of the other two, which can
  # exclude faults, depends on the starting value
  for (kernel in if (robust) unique(c("huber", robust_kernel))) {
    kernel_fun <- switch(kernel, huber = .w_huber, tukey = .w_tukey, andrews = .w_andrews)
    for (iter in seq_len(max_iter)) {
      w_robust <- kernel_fun(.wissi_alpha(model, x), robust_k_deg)
      if (sum(weights * w_robust > 0) < 4L) {
        stop("Fewer than 4 faults have an angular misfit below `robust_k_deg`.", call. = FALSE)
      }
      x_new <- .wissi_solve(model, weights * w_robust)
      delta <- angular_stress_distance(x, x_new)
      x <- x_new
      n_iter <- n_iter + 1L
      if (delta < tol_deg) break
    }
  }
  
  list(x = x, y = drop(.B %*% x), w_robust = w_robust, n_iter = n_iter, model = model)
}

# Standard errors due to the measurement error of the slip directions
#
# Rotating the slip of fault i within its plane moves it towards b_i = n_i x s_i. To
# first order, this changes g by w_i * lambda * P_i' b_i, and the solution by
#   dx = T (T' (A - m I) T)^-1 T' dg,
# where the columns of T span the directions perpendicular to x, and m = x'(Ax - g).
# Cov(x) is the sum of dx dx' over all faults, times the variance of the angle. The
# standard errors of sigma1 and R follow from their derivatives.
.wissi_uncertainty <- function(fit, normals, w, sigma_alpha_deg = 10) {
  x <- fit$x
  P <- fit$model$P
  W <- rep(w, each = 3L)
  A <- base::crossprod(P * sqrt(W))
  g <- base::crossprod(P, W * fit$model$target)
  m <- sum(x * (A %*% x - g))
  
  b <- as.vector(t(.cross_rows(normals, fit$model$s)))
  dg <- rowsum(P * W * sqrt(3) / 2 * b, rep(seq_along(w), each = 3L))
  basis <- qr.Q(qr(x), complete = TRUE)[, -1]
  H <- base::crossprod(basis, A %*% basis) - m * diag(4)
  dx <- t(basis %*% solve(H, t(dg %*% basis)))
  Cov5 <- deg2rad(sigma_alpha_deg)^2 * base::crossprod(dx)
  
  s <- eigen(.y6_to_sigma(fit$y), symmetric = TRUE)
  l <- s$values
  R <- (l[1] - l[2]) / (l[1] - l[3])
  # sigma1 towards sigma2 and sigma3, and R, with respect to x
  J <- vapply(1:5, function(k) {
    d <- base::crossprod(s$vectors, .y6_to_sigma(.B[, k]) %*% s$vectors)
    c(
      d[2, 1] / (l[1] - l[2]),
      d[3, 1] / (l[1] - l[3]),
      (d[1, 1] - d[2, 2] - R * (d[1, 1] - d[3, 3])) / (l[1] - l[3])
    )
  }, numeric(3L))
  V <- J %*% Cov5 %*% t(J)
  
  list(
    Cov5 = Cov5,
    Cov_y6 = .B %*% Cov5 %*% t(.B),
    sigma1_unc_deg = rad2deg(sqrt(eigen(V[1:2, 1:2], symmetric = TRUE)$values[1])),
    Phi_unc = sqrt(V[3, 3])
  )
}


# Inversion --------------------------------------------------------------------

#' Weighted Iterative Sigma-Space Inversion (WISSI)
#'
#' Robust direct inversion of fault-slip data. It combines the stress space of
#' Yamaji and Sato (2006), the misfit criterion of Angelier (1990), and
#' iterative downweighting of faults that do not fit.
#'
#' @inheritParams slip_inversion
#' @param weights numeric. Optional quality weights of the faults, one for each row of
#'   `x`. Only the ratios between the weights matter. Missing weights are replaced by the mean.
#'   Use [scale_weights()] to construct weights from field quality ranks, measurement
#'   errors, or RUP values of a previous inversion.
#' @param robust logical. If `TRUE` (the default), faults with a large angle between the
#'   slip and the predicted shear traction are downweighted iteratively.
#' @param robust_kernel character. How the weight decreases with the angle \eqn{\alpha}:
#'   \describe{
#'     \item{`"huber"`}{(the default) Full weight up to `robust_k_deg`, then
#'       \eqn{k/\alpha}. No fault is excluded.}
#'     \item{`"tukey"`}{Tukey's bisquare \eqn{(1 - (\alpha/k)^2)^2}. Faults beyond
#'       `robust_k_deg` are excluded.}
#'     \item{`"andrews"`}{Andrews' sine \eqn{\sin(\pi\alpha/k) / (\pi\alpha/k)}. Faults
#'       beyond `robust_k_deg` are excluded.}
#'   }
#' @param robust_k_deg numeric. Threshold angle \eqn{k} of the kernel in degrees (`30` by
#'   default). Use larger values for `"tukey"` and `"andrews"`.
#' @param robust_mad_k numeric. Faults are reported in `outliers_mad` if their angle
#'   exceeds the median by more than `robust_mad_k` robust standard deviations (1.4826 times
#'   the median absolute deviation). This does not affect the inversion.
#' @param max_iter integer. Maximum number of iterations.
#' @param tol_deg numeric. The iteration stops if the angular stress distance between
#'   successive solutions is smaller (in degrees).
#' @param uncertainty logical. Should the analytic standard errors be calculated?
#' @param sigma_alpha_deg numeric. Measurement error (standard deviation) of the slip
#'   directions within the fault planes in degrees. Only used for the standard errors.
#'
#' @details
#' ## Misfit
#' A reduced stress tensor is a unit vector \eqn{x} on the sphere \eqn{S^5} (see
#' [slip_inversion_yamaji_sato()]). *WISSI* finds the vector that minimises
#' \deqn{F(x) = \sum_i w_i |\lambda \hat{s}_i - \tau_i(x)|^2, \quad \lambda = \sqrt{3}/2}
#' where \eqn{\hat{s}_i} is the unit slip vector of the hanging wall and \eqn{\tau_i}
#' the shear traction on the plane of fault \eqn{i}. \eqn{|\lambda \hat{s}_i - \tau_i|} is the
#' \eqn{\upsilon_i} of Angelier (1990). It is large if the shear traction
#' deviates from the slip, has the opposite sense, or is small.
#'
#' As \eqn{\tau_i} is linear in \eqn{x}, the best solution for given weights is exact and does
#' not need a starting value. In contrast to Angelier's parameterisation, it does
#' not depend on the orientation of the coordinate system.
#'
#' ## Weights
#' The weights are \eqn{w_i = \omega_i \kappa(\alpha_i)}, where \eqn{\omega_i} is the quality
#' of the observation, and \eqn{\kappa} the robust kernel of the angle
#' \eqn{\alpha_i} (0 to 180&deg;) between \eqn{\hat{s}_i} and \eqn{\tau_i}. Thus, faults with a wrong sense of slip
#' lose weight, too. The weights and the solution are updated in turns until the solution does not change.
#'
#' ## Assumptions
#' As in the method of Michael (1984), the shear stress is assumed to be similar on all
#' faults. If it is not, the solution is slightly biased, even for perfect data.
#' The sense of slip must be known for most of the faults.
#'
#' ## Standard errors
#' The measurement error `sigma_alpha_deg` is propagated to first order through the
#' inversion, with fixed weights. The standard errors do not contain the
#' bias, or the scatter due to other causes. See
#' [slip_inversion_wissi_boot()] for confidence intervals from the scatter of the data.
#'
#' @return The elements of [slip_inversion()] and:
#' \describe{
#'   \item{`y`}{6D unit y-vector that represents the stress tensor}
#'   \item{`alpha_signed_deg`}{angles between slip and shear traction from 0 to
#'     180&deg;. Above 90&deg;, the recorded sense is opposite to the predicted one.}
#'   \item{`median_alpha`}{median of `alpha_signed_deg`}
#'   \item{`suspected_flipped`}{indices of the faults with `alpha_signed_deg` above 90&deg;}
#'   \item{`outliers_mad`}{indices of the outliers (see `robust_mad_k`)}
#'   \item{`w_robust`}{final weights from the robust kernel}
#'   \item{`wt_combined`}{final weights \eqn{w_i}}
#'   \item{`unc`}{only if `uncertainty = TRUE`: list of the covariance matrices of \eqn{x}
#'     (`Cov5`) and `y` (`Cov_y6`), the standard error of the direction of \eqn{\sigma_1}
#'     where it is largest (`sigma1_unc_deg`, in degrees), and the standard error of the stress
#'     shape ratio (`Phi_unc`)}
#'   \item{`n_iter`}{number of iterations}
#' }
#'
#' @references
#' Angelier, J. (1990). Inversion of field data in fault tectonics to obtain
#' the regional stress—III. A new rapid direct inversion method by analytical
#' means. Geophys. J. Int, 103, 363–376. \doi{10.1111/j.1365-246X.1990.tb01777.x}
#'
#' Michael, A. J. (1984). Determination of stress from slip data: Faults and
#' folds. Journal of Geophysical Research: Solid Earth, 89(B13), 11517–11526.
#' \doi{10.1029/JB089iB13p11517}
#'
#' Yamaji, A., & Sato, K. (2006). Distances for the solutions of stress tensor
#' inversion in relation to misfit angles that accompany the solutions.
#' Geophysical Journal International, 167(2), 933–942.
#' \doi{10.1111/j.1365-246X.2006.03188.x}
#'
#' Stephan (in prep)
#'
#' @family stress-inversion
#' @family wissi
#' @export
#'
#' @examples
#' nx <- length(angelier1990)
#' par(mfrow = c(2, nx / 2))
#'
#' invisible(lapply(seq_len(nx), function(i) {
#'   # inversion
#'   x <- angelier1990[[i]]
#'   res <- slip_inversion_wissi(x)
#'
#'   # some stress shape
#'   phi_val <- round(res$stress_shape$phi, 2)
#'
#'   # misfit
#'   rup_val <- round(res$misfit$rup_mean, 2)
#'
#'   # Plot the faults (color-coded by RUP%) and show the principal stress axes
#'   stereoplot(title = names(angelier1990)[i], guides = FALSE)
#'   stereo_shmax(res$SHmax)
#'   fault_plot(x, col = assign_col(res$misfit$rup))
#'   points(res$principal_axes, col = 2:4, pch = 16, cex = 1.5)
#'   text(res$principal_axes,
#'     label = rownames(res$principal_axes),
#'     col = 2:4, adj = -.25
#'   )
#'   legend("topleft", col = 2:4, legend = rownames(res$principal_axes), pch = 16)
#'   title(sub = bquote(Phi == .(phi_val) ~ "|" ~ bar("RUP") == .(rup_val) * "%"))
#' }))
slip_inversion_wissi <- function(x, weights = NULL,
                                 robust = TRUE,
                                 robust_kernel = c("huber", "tukey", "andrews"),
                                 robust_k_deg = 30,
                                 robust_mad_k = 2.5,
                                 max_iter = 200L,
                                 tol_deg = 1e-4,
                                 uncertainty = TRUE,
                                 sigma_alpha_deg = 10) {
  v <- .fault_vectors(x)
  quality <- .check_weights(weights, nrow(x))
  fit <- wissi(v$n, v$s, quality,
               robust = robust, robust_kernel = robust_kernel, robust_k_deg = robust_k_deg,
               max_iter = max_iter, tol_deg = tol_deg
  )
  w <- quality * fit$w_robust
  alpha <- .wissi_alpha(fit$model, fit$x)
  
  .inversion_result(.y6_to_sigma(fit$y), x,
                    method = "wissi",
                    y = fit$y,
                    alpha_signed_deg = alpha,
                    median_alpha = stats::median(alpha),
                    suspected_flipped = which(alpha > 90),
                    outliers_mad = which(.flag_outliers_mad(alpha, robust_mad_k)),
                    w_robust = fit$w_robust,
                    wt_combined = w,
                    unc = if (uncertainty) .wissi_uncertainty(fit, v$n, w, sigma_alpha_deg),
                    n_iter = fit$n_iter
  )
}


# Bootstrap --------------------------------------------------------------------

#' Bootstrap Uncertainty for a WISSI Result
#'
#' Repeats [slip_inversion_wissi()] with resampled faults to derive confidence
#' intervals and the dispersion of the stress tensors.
#'
#' @inheritParams slip_inversion_wissi
#' @param n_iter integer. Number of bootstrap replicates (`500` by default).
#' @param conf.level numeric. Confidence level of the intervals (`0.95` by default).
#' @param seed integer. Optional seed of the random number generator.
#' @param ... arguments passed to [slip_inversion_wissi()], e.g. `robust_kernel`.
#'
#' @family wissi
#' @export
#'
#' @return A named list with:
#' \describe{
#'   \item{`optimal`}{[slip_inversion_wissi()] result for the full dataset}
#'   \item{`thetas`}{angular stress distances (in degrees) of the replicates from `optimal`}
#'   \item{`dispersion`, `sd`}{mean and standard deviation of `thetas`}
#'   \item{`D_bar`}{mean Orife-Lisle distance from `optimal`}
#'   \item{`DM_bar`}{mean Michael distance from `optimal`}
#'   \item{`principal_axes_CI`, `principal_vals_CI`, `SHmax_CI`, `R_CI`, `phi_CI`, `bott_CI`, `alpha_CI`, `rup_CI`}{confidence
#'     regions and intervals, as in [slip_inversion_michael()]}
#' }
#'
#' @examples
#' set.seed(20250411)
#' res <- slip_inversion_wissi_boot(angelier1990$AVB, n_iter = 100)
#' res$phi_CI
#'
#' stereoplot()
#' angelier(angelier1990$AVB, col = "grey")
#' stereo_confidence(res$principal_axes_CI$sigma1, col = 2)
#' stereo_confidence(res$principal_axes_CI$sigma2, col = 3)
#' stereo_confidence(res$principal_axes_CI$sigma3, col = 4)
#' points(res$optimal$principal_axes, pch = 16:18, cex = 2, col = 2:4)
#' text(res$optimal$principal_axes,
#'   label = rownames(res$optimal$principal_axes), col = 2:4, adj = -.25
#' )
slip_inversion_wissi_boot <- function(x, n_iter = 500L, conf.level = 0.95,
                                      seed = NULL, weights = NULL, ...) {
  if (!is.null(seed)) set.seed(seed)
  v <- .fault_vectors(x)
  quality <- .check_weights(weights, nrow(x))
  best <- slip_inversion_wissi(x, weights = quality, ...)
  
  args <- list(...)
  args <- args[names(args) %in% names(formals(wissi))]
  y <- .boot_inversion(nrow(x), n_iter, function(i) {
    do.call(wissi, c(list(v$n[i, ], v$s[i, ], quality[i]), args))$y
  })
  
  dispersion <- .stress_dispersion(best$y, y)
  names(dispersion)[1] <- "thetas"
  c(
    list(optimal = best), dispersion,
    .inversion_ci(best, lapply(y, .y6_to_sigma), conf.level)
  )
}


# Polyphase --------------------------------------------------------------------

#' Separation of Stress Phases
#'
#' Divides faults that slipped under different stress states into groups, and
#' inverts each group with [slip_inversion_wissi()].
#'
#' @inheritParams slip_inversion_wissi
#' @param k integer. Number of phases. If `NULL` (the default), it is estimated.
#' @param k_max integer. Maximum number of phases to consider if `k` is `NULL`.
#' @param n_start integer. Number of random starts for each number of phases. Small numbers
#'   may miss the best solution.
#' @param seed integer. Optional seed of the random number generator.
#' @param ... arguments passed to [slip_inversion_wissi()] for each phase.
#'
#' @details
#' The algorithm works like k-means clustering, but the centers are stress tensors:
#' each fault is assigned to the tensor with the smallest misfit
#' \eqn{|\lambda \hat{s}_i - \tau_i|}, then the tensor of each group is determined
#' again, until the groups do not change. The best of `n_start` random starts is used. Each phase
#' needs at least 5 faults.
#'
#' The number of phases has the smallest Bayesian information criterion (BIC). It is
#' calculated from a von Mises distribution of the angles between slip and shear
#' traction, with 4 parameters for each tensor. If the values in `bic` differ by less than about 2, the data do
#' not decide between these numbers of phases, and `k` should be chosen from field evidence.
#'
#' A fault can fit several stress states. Therefore, the assignment of single faults is
#' uncertain, even if the number of phases and the tensors are correct. Check the result against field
#' evidence, such as cross-cutting striations.
#'
#' @return A named list with: \describe{
#'   \item{`assignment`}{integer. The phase of each fault. The first phase is the largest one.}
#'   \item{`k_opt`}{number of phases}
#'   \item{`bic`}{BIC for each number of phases. `NA` if there are too few faults.}
#'   \item{`phase_results`}{list of the [slip_inversion_wissi()] results, one for each phase}
#'   }
#'
#' @family wissi
#' @export
#'
#' @examples
#' set.seed(20250411)
#'
#' # Mix normal faults with reverse faults (normal faults with the opposite sense)
#' reverse <- angelier1990$MD1
#' reverse[, 5] <- -reverse[, 5]
#' x <- rbind(angelier1990$TYM, reverse)
#'
#' res <- slip_inversion_wissi_polyphase(x)
#' res$bic
#' res$k_opt
#' table(res$assignment, rep(c("TYM", "MD1 reversed"), c(nrow(angelier1990$TYM), nrow(reverse))))
#'
#' # plot the results in lambert projection:
#' cols <- assign_col_d(seq_len(res$k_opt))
#' stereoplot()
#' angelier(x, col = cols[res$assignment])
#' for (k in seq_len(res$k_opt)) {
#'   points(res$phase_results[[k]]$principal_axes, col = cols[k], pch = 16:18, cex = 2)
#' }
#' legend("topleft", title = "Phases", fill = cols, legend = seq_len(res$k_opt))
#' legend("topright",
#'   title = "Principal axes", pch = 16:18, col = "black",
#'   legend = c("S1", "S2", "S3")
#' )
slip_inversion_wissi_polyphase <- function(x,
                                           weights = NULL,
                                           k = NULL,
                                           k_max = 4L,
                                           n_start = 200L,
                                           seed = NULL, ...) {
  if (!is.null(seed)) set.seed(seed)
  v <- .fault_vectors(x)
  w <- .check_weights(weights, nrow(x))
  model <- .wissi_model(v$n, v$s)
  
  ks <- if (is.null(k)) seq_len(k_max) else k
  fits <- lapply(ks, function(j) .stress_clusters(model, w, j, n_start))
  bic <- stats::setNames(vapply(fits, function(f) if (is.null(f)) NA_real_ else f$bic, 0), ks)
  if (all(is.na(bic))) stop("Each phase needs at least 5 faults.")
  
  assignment <- fits[[which.min(bic)]]$assignment
  k_opt <- max(assignment)
  list(
    assignment = assignment,
    k_opt = k_opt,
    bic = bic,
    phase_results = lapply(seq_len(k_opt), function(j) {
      i <- which(assignment == j)
      slip_inversion_wissi(x[i, ], weights = w[i], ...)
    })
  )
}

# k-means-like clustering with stress vectors as centers. NULL if no start leads to
# k groups of at least `min_n` faults.
.stress_clusters <- function(model, w, k, n_start, min_n = 5L, max_iter = 100L) {
  n <- length(w)
  if (n < k * min_n) {
    return(NULL)
  }
  fit <- function(i) .wissi_solve(model, replace(numeric(n), i, w[i]))
  misfit <- function(x) rowSums(matrix(model$target - model$P %*% x, ncol = 3L, byrow = TRUE)^2)
  
  best <- NULL
  for (start in seq_len(if (k == 1L) 1L else n_start)) {
    groups <- if (k == 1L) list(seq_len(n)) else replicate(k, sample.int(n, min_n), simplify = FALSE)
    assignment <- NULL
    for (iter in seq_len(max_iter)) {
      centers <- lapply(groups, fit)
      cost <- matrix(vapply(centers, misfit, numeric(n)), n)
      old <- assignment
      assignment <- max.col(-cost, ties.method = "first")
      if (identical(assignment, old) || min(tabulate(assignment, k)) < min_n) break
      groups <- lapply(seq_len(k), function(j) which(assignment == j))
    }
    if (min(tabulate(assignment, k)) < min_n) next
    total <- sum(w * cost[cbind(seq_len(n), assignment)])
    if (is.null(best) || total < best$total) {
      best <- list(total = total, assignment = assignment, centers = centers)
    }
  }
  if (is.null(best)) {
    return(NULL)
  }
  
  # von Mises likelihood (approximate concentration) with the share of each phase
  alpha <- deg2rad(vapply(best$centers, function(x) .wissi_alpha(model, x), numeric(n)))
  alpha <- matrix(alpha, n)[cbind(seq_len(n), best$assignment)]
  size <- tabulate(best$assignment, k)
  kappa <- sum(w) / max(sum(w * alpha^2), 1e-12)
  log_lik <- sum(w * (kappa * (cos(alpha) - 1) - log(2 * pi * besselI(kappa, 0, expon.scaled = TRUE)))) +
    sum(size * log(size / n))
  
  list(
    # the first phase is the largest one
    assignment = rank(-size, ties.method = "first")[best$assignment],
    # k tensors, k - 1 shares, and the concentration
    bic = -2 * log_lik + 5 * k * log(n)
  )
}
