#' @title Stress Inversion for Fault-Slip Data
#'
#' @description Convenience function for direct inversion of fault-slip data to
#' derive the reduced stress tensor.
#'
#' @param x `"Fault"` object where the rows are the observations, and the
#'  columns the coordinates. Object must be complete, i.e. no `NA` values.
#'  For Michael's, Angelier's, and Yamaji-Sato's methods, at least 4 rows
#'  of fault measurements are required, while Hansen's method requires at least 7.
#' @param method character. The inversion algorithm, one of `"michael"` (the default)
#' for a bootstrapped linear inversion after Michael (1984), `"angelier"`
#' for an iterative direct inversion after Angelier (1990) and Mostafa (2005),
#' `"yamaji"` for direct inversion using the 5d parameter space after Yamaji and Sato (2006),
#' `"hansen"` for direct inversion using the 9d parameter space after Hansen (2013), and
#' `"wissi"` for the Weighted Iterative Sigma-Space Inversion (WISSI).
#' @param ... arguments passed to [slip_inversion_angelier()],  [slip_inversion_michael()], [slip_inversion_yamaji_sato()],
#'  [slip_inversion_hansen()], or [slip_inversion_wissi()] depending on `method`.
#'
#' @returns a named list with the following components:
#'  \describe{
#'   \item{`sigma`}{`"ellipsoid"` object. Best-fit deviatoric stress tensor (x = north, y = east, z = down; compression is positive)}
#'   \item{`principal_axes`}{`"Line"` objects. Orientation of the principal stress axes (max to min)}
#'   \item{`principal_vals`}{eigenvalues of the stress tensor (\eqn{\sigma_1 \ge \sigma_2 \ge \sigma_3})}
#'   \item{`stress_shape`}{list. Stress shape ratio. See [stress_shape()].}
#'   \item{`tau_mean`}{numeric. Average resolved shear stress on the planes, in the units of `sigma`. Michael's method assumes that it is 1 on each plane.}
#'   \item{`misfit`}{list. Misfit parameters. See [slip_inversion_misfit()].}
#'   \item{`SHmax`}{numeric. Direction of maximum horizontal stress (in degrees)}
#'   \item{`method`}{character. The inversion method used.}
#'  }
#'  The methods scale `sigma` differently. Only the orientation of the principal axes and the
#'  stress shape can be compared.
#'
#' @details
#' All methods warn if more than a quarter of the faults slipped against the
#' shear traction predicted by the result.
#'
#' @family stress-inversion
#'
#' @references
#' Angelier, J. (1990). Inversion of field data in fault tectonics to obtain
#' the regional stress—III. A new rapid direct inversion method by analytical
#' means. Geophys. J. Int, 103, 363–376. \doi{10.1111/j.1365-246X.1990.tb01777.x}
#'
#' Hansen, J. A. (2013). Direct inversion of stress, strain or strain rate
#' including vorticity: A linear method of homogenous fault-slip data inversion
#' independent of adopted hypothesis. Journal of Structural Geology, 51, 3–13.
#' \doi{10.1016/j.jsg.2013.03.014}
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
#' @export
#'
#' @examples
#' set.seed(20250411)
#'
#' # Use Angelier 1990 examples
#' nx <- length(angelier1990)
#'
#' par(mfrow = c(nx / 2, nx / 2), mar = c(4, 1, 4, 1))
#' invisible(lapply(seq_len(nx), function(i) {
#'   x <- angelier1990[[i]]
#'
#'   # Inversion after Michael (1984)
#'   res_michael <- slip_inversion(x, method = "michael", n_iter = 100, res = 100)
#'
#'   # Inversion after Angelier (1990)
#'   res_angelier <- slip_inversion(x, method = "angelier")
#'
#'   res_yamaji <- slip_inversion(x, method = "yamaji")
#'
#'   res_hansen <- slip_inversion(x, method = "hansen", type = "6d")
#'
#'   res_wissi <- slip_inversion(x, method = "wissi")
#'
#'   stereoplot(title = names(angelier1990)[i], guides = FALSE)
#'   fault_plot(x, col = "gray80")
#'   points(res_michael$principal_axes, pch = 1:3, col = 2)
#'   points(res_angelier$principal_axes, pch = 1:3, col = 3)
#'   points(res_yamaji$principal_axes, pch = 1:3, col = 4)
#'   points(res_hansen$principal_axes, pch = 1:3, col = 5)
#'   points(res_wissi$principal_axes, pch = 1:3, col = 6)
#'   legend("topleft",
#'     pch = 1,
#'     legend = c(
#'       "Michael (1984)", "Angelier (1990)", "Yamaji & Sato (2006)",
#'       "Hansen (2013)", "WISSI"
#'     ),
#'     col = 2:6, cex = 0.8
#'   )
#'   legend("bottom",
#'     pch = 1:3,
#'     legend = c("S1", "S2", "S3"),
#'     horiz = TRUE,
#'     cex = 0.8
#'   )
#' }))
#' dev.off()
slip_inversion <- function(x, method = c("michael", "angelier", "hansen", "yamaji", "wissi"), ...) {
  method <- match.arg(method)
  switch(method,
         michael = slip_inversion_michael(x, ...),
         angelier = slip_inversion_angelier(x, ...),
         hansen = slip_inversion_hansen(x, ...),
         yamaji = slip_inversion_yamaji_sato(x, ...),
         wissi = slip_inversion_wissi(x, ...)
  )
}

# Shared helpers ---------------------------------------------------------------
#
# Convention: axes are x = north, y = east, z = down, and compression is positive.
# The pole n points down, i.e. from the hanging wall into the footwall, so that
# the shear traction of sigma %*% n is parallel to the slip of the hanging wall.

# Poles and slip vectors of the hanging wall as plain N x 3 matrices
.fault_vectors <- function(x, min_n = 4L, need_sense = TRUE) {
  stopifnot(is.Pair(x), all(stats::complete.cases(unclass(x))))
  if (nrow(x) < min_n) {
    stop("At least ", min_n, " fault slip measurements are required.", call. = FALSE)
  }
  if (need_sense && !is.Fault(x)) {
    warning(
      "`x` has no sense of slip. All slips are taken as hanging wall down. ",
      "Use a \"Fault\" object if this is not the case.",
      call. = FALSE
    )
  }
  slip <- if (is.Fault(x)) Ray(x) else Line(x)
  list(n = .plain(Vec3(Plane(x))), s = .plain(Vec3(slip)))
}

# The four unknowns need faults of at least four independent orientations
.check_variety <- function(v) {
  d <- svd(.eps5(v$n, v$s), nu = 0, nv = 0)$d
  if (length(d) < 4L || d[4] < 0.01 * d[1]) {
    warning("The faults are too similar to constrain the stress tensor.", call. = FALSE)
  }
}

.plain <- function(x) matrix(as.numeric(unclass(x)), ncol = 3L)

.cross_rows <- function(a, b) {
  cbind(
    a[, 2] * b[, 3] - a[, 3] * b[, 2],
    a[, 3] * b[, 1] - a[, 1] * b[, 3],
    a[, 1] * b[, 2] - a[, 2] * b[, 1]
  )
}

# Shear traction vectors on N planes (N x 3). `sigma` may be asymmetric.
.shear_traction <- function(sigma, normals) {
  n <- .plain(normals)
  n <- n / sqrt(rowSums(n^2))
  traction <- tcrossprod(n, matrix(as.numeric(sigma), 3L))
  traction - rowSums(traction * n) * n
}

# Shear tractions that belong to each of the tensors in the list `basis`, as
# columns of a 3N x K matrix (rows: x, y, z of the first fault, ...)
.shear_design <- function(normals, basis) {
  vapply(basis, function(b) as.vector(t(.shear_traction(b, normals))), numeric(3L * nrow(normals)))
}

.sym3 <- function(xx = 0, yy = 0, zz = 0, xy = 0, xz = 0, yz = 0) {
  matrix(c(xx, xy, xz, xy, yy, yz, xz, yz, zz), 3L)
}

# Weights with mean 1. Missing weights are replaced by the mean.
.check_weights <- function(weights, n) {
  if (is.null(weights)) {
    return(rep(1, n))
  }
  stopifnot(
    is.numeric(weights), length(weights) == n,
    all(weights >= 0, na.rm = TRUE), any(weights > 0, na.rm = TRUE)
  )
  weights[is.na(weights)] <- mean(weights, na.rm = TRUE)
  weights / mean(weights)
}

# 1 or -1, so that `sigma` agrees with the slip sense of most faults
.sense_sign <- function(sigma, n, s) {
  work <- rowSums(.shear_traction(sigma, n) * s)
  if (sum(work < 0) > sum(work > 0)) -1 else 1
}

.SHmax <- function(sigma) {
  axes <- sigma2stress(sigma)$axes
  SH(axes[1, ], axes[2, ], axes[3, ], R = stress_shape(sigma)$R)
}

# The output that all inversion methods have in common. `slip_tensor` is the
# tensor that predicts the slip, if it differs from `sigma` (Hansen's 9D method).
.inversion_result <- function(sigma, x, method, ..., slip_tensor = sigma, flip = FALSE) {
  p <- sigma2stress(sigma)
  misfit <- slip_inversion_misfit(slip_tensor, x)
  
  .check_variety(.fault_vectors(x, min_n = 1L, need_sense = FALSE))
  if (!flip && is.Fault(x) && mean(misfit$flipped, na.rm = TRUE) > 0.25) {
    warning(sprintf(
      "%d of %d faults slipped against the predicted shear traction. The result may be meaningless.",
      sum(misfit$flipped, na.rm = TRUE), nrow(x)
    ), call. = FALSE)
  }
  
  list(
    sigma = as.ellipsoid(matrix(as.numeric(sigma), 3L)),
    principal_axes = p$axes,
    principal_vals = p$vals,
    stress_shape = stress_shape(sigma),
    tau_mean = mean(sqrt(rowSums(.shear_traction(slip_tensor, Vec3(Plane(x)))^2))),
    misfit = misfit,
    SHmax = .SHmax(sigma),
    ...,
    method = method
  )
}

# `n_iter` stress tensors from resampled faults. `fit(i)` inverts the faults `i`.
#' @importFrom future.apply future_lapply
.boot_inversion <- function(n, n_iter, fit) {
  future.apply::future_lapply(seq_len(n_iter), function(b) {
    fit(sample.int(n, replace = TRUE))
  }, future.seed = TRUE)
}

.quantile_ci <- function(x, conf.level) {
  a <- (1 - conf.level) / 2
  structure(
    stats::quantile(x, c(a, 1 - a), na.rm = TRUE, names = FALSE),
    conf.level = conf.level
  )
}

# Confidence interval of a mean
.mean_ci <- function(x, conf.level) {
  x <- x[!is.na(x)]
  n <- length(x)
  half <- stats::qt((1 + conf.level) / 2, n - 1) * stats::sd(x) / sqrt(n)
  structure(mean(x) + c(-half, half), conf.level = conf.level)
}

# Confidence regions from the bootstrapped tensors `boot`
.inversion_ci <- function(best, boot, conf.level, ...) {
  princ <- lapply(boot, sigma2stress)
  axes_ci <- function(i) {
    ax <- do.call(rbind, lapply(princ, function(p) p$axes[i, ]))
    confidence_ellipse(ax, alpha = 1 - conf.level, bootstrap = FALSE, ...)
  }
  
  vals <- vapply(princ, `[[`, numeric(3L), "vals")
  vals_ci <- apply(vals, 1L, .quantile_ci, conf.level = conf.level)
  attr(vals_ci, "conf.level") <- conf.level
  
  R <- (vals[1, ] - vals[2, ]) / (vals[1, ] - vals[3, ])
  
  # SHmax is an axis: use the deviations (-90 to 90) from the best fit
  sh <- vapply(boot, .SHmax, numeric(1L))
  sh_dev <- (sh - best$SHmax + 90) %% 180 - 90
  
  list(
    principal_axes_CI = list(sigma1 = axes_ci(1L), sigma2 = axes_ci(2L), sigma3 = axes_ci(3L)),
    principal_vals_CI = vals_ci,
    SHmax_CI = best$SHmax + .quantile_ci(sh_dev, conf.level),
    R_CI = .quantile_ci(R, conf.level),
    phi_CI = .quantile_ci(1 - R, conf.level),
    bott_CI = .quantile_ci(1 / R, conf.level),
    alpha_CI = .mean_ci(best$misfit$alpha, conf.level),
    rup_CI = .mean_ci(best$misfit$rup, conf.level)
  )
}

# Michael (1984) ---------------------------------------------------------------

#' @title Stress Inversion for Fault-Slip Data after Michael (1984)
#'
#' @description Direct stress inversion (based on Michael, 1984) determines the orientation
#' of the principal stresses from fault slip data.
#' Confidence intervals are estimated by bootstrapping.
#' This inversion is simplified by the assumption that the magnitude of the
#' tangential traction on the various fault planes, at the time of rupture, is similar.
#'
#' @inheritParams slip_inversion
#' @param n_iter integer. Number of bootstrap replicates (100 by default)
#' @param conf.level numeric. Confidence level of the interval (0.95 by default)
#' @param flip logical. Flip if you want to have the negative stress tensor, i.e. sigma 1 and 3 will be flipped.
#' @param ... optional parameters passed to [confidence_ellipse()], e.g. `res`
#'
#' @inherit slip_inversion return
#' @return
#' If `n_iter > 0`, the list also contains bootstrap confidence limits
#' (percentiles of the bootstrap replicates):
#'  \describe{
#'  \item{`principal_axes_CI`}{list containing the confidence ellipses for the 3 principal stress axes. See [confidence_ellipse()] for details.}
#'  \item{`principal_vals_CI`}{2 x 3 matrix containing the lower and upper limits of the principal values}
#'  \item{`SHmax_CI`}{numeric. Confidence interval of the `SHmax` angle in degrees. The limits can be below 0 or above 180.}
#'  \item{`R_CI`,`phi_CI`,`bott_CI`}{Confidence intervals of the stress shape ratios}
#'  \item{`alpha_CI`,`rup_CI`}{Confidence intervals of the mean misfits (from the t-distribution, not bootstrapped)}
#'  }
#'
#' @references Michael, A. J. (1984). Determination of stress from slip data:
#' Faults and folds. Journal of Geophysical Research: Solid Earth, 89(B13), 11517–11526.
#' \doi{10.1029/JB089iB13p11517}
#'
#' @details
#' The goal of slip inversion is to find the single uniform stress tensor that
#' most likely caused the faulting events. With only slip data to constrain the
#' stress tensor the isotropic component can not be determined, unless
#' assumptions about the fracture criterion are made. Hence inversion will be
#' for the deviatoric stress tensor only.
#' A single fault can not completely constrain the deviatoric stress tensor a,
#' therefore it is necessary to simultaneously solve for a number of faults, so
#' that a single a that best satisfies all of the faults is found.
#'
#' @export
#' @family stress-inversion
#'
#' @seealso [Fault_PT()] for a simple P-T stress analysis,
#'  [SH()] and [SH_from_tensor()] to calculate the azimuth of the maximum horizontal stress;
#'  [Mohr_plot()] for graphical representation of the deviatoric stress tensor.
#'
#' @examples
#' set.seed(20250411)
#'
#' # Use Angelier examples:
#' nx <- length(angelier1990)
#' par(mfrow = c(2, nx / 2))
#'
#' invisible(lapply(seq_len(nx), function(i) {
#'   # inversion
#'   x <- angelier1990[[i]]
#'   res <- slip_inversion_michael(x, n_iter = 100, res = 100)
#'
#'   # some stress shape
#'   phi_val <- round(res$phi_CI, 2)
#'
#'   # misfit
#'   rup_val <- round(res$rup_CI, 2)
#'
#'   # Plot the faults (color-coded by RUP%) and show the principal stress axes
#'   stereoplot(guides = FALSE)
#'   stereo_shmax(res$SHmax)
#'   fault_plot(x, col = assign_col(res$misfit$rup))
#'   stereo_confidence(res$principal_axes_CI$sigma1, col = 2)
#'   stereo_confidence(res$principal_axes_CI$sigma2, col = 3)
#'   stereo_confidence(res$principal_axes_CI$sigma3, col = 4)
#'   text(res$principal_axes, label = rownames(res$principal_axes), col = 2:4, adj = -.25)
#'   legend("topleft", col = 2:4, legend = rownames(res$principal_axes), pch = 16)
#'   title(
#'     main = names(angelier1990)[i],
#'     sub = bquote(atop(
#'       varphi ~ "(95% CI)" == "[" * .(phi_val[1]) * "," ~ .(phi_val[2]) * "]",
#'       ~ bar("RUP") ~ "(95% CI)" == "[" * .(rup_val[1]) * "," ~ .(rup_val[2]) * "] %"
#'     ))
#'   )
#' }))
#' dev.off()
slip_inversion_michael <- function(x, n_iter = 100L, conf.level = 0.95, flip = FALSE, ...) {
  tsign <- if (flip) -1 else 1
  v <- .fault_vectors(x)
  
  best <- .inversion_result(tsign * linear_stress_inversion(v$n, v$s), x, method = "michael", flip = flip)
  if (n_iter == 0) {
    return(best)
  }
  
  boot <- .boot_inversion(nrow(x), n_iter, function(i) {
    tsign * linear_stress_inversion(v$n[i, ], v$s[i, ])
  })
  append(best, .inversion_ci(best, boot, conf.level, ...))
}

# Least squares fit of the shear tractions to unit slip vectors (Michael 1984,
# Eq. 8) with s33 = -(s11 + s22) (Eq. 2)
#' @importFrom MASS ginv
linear_stress_inversion <- function(n, s) {
  if (nrow(n) < 4L) stop("At least 4 fault slip measurements are required.")
  
  basis <- list(
    .sym3(xx = 1, zz = -1), .sym3(xy = 1), .sym3(xz = 1),
    .sym3(yy = 1, zz = -1), .sym3(yz = 1)
  )
  coefs <- MASS::ginv(.shear_design(n, basis)) %*% as.vector(t(s))
  as.ellipsoid(Reduce(`+`, Map(`*`, coefs, basis)))
}


# Angelier (1990) --------------------------------------------------------------

#' @title Stress Inversion for Fault-Slip Data after Angelier (1990)
#'
#' @description Direct inversion after the algorithm of Angelier (1990) with
#' iterative refinement after Mostafa (2005)
#'
#' @param x `"Fault"` object where the rows are the observations, and the columns
#' the coordinates. Must have at least 4 fault measurements.
#' @param weights numeric. Weights of the squared misfits of the faults. Must have the
#' same length as `x`. Faults with weight 0 are ignored; missing weights are replaced
#' by the mean weight.
#' @param max_iter integer. Maximum iteration count (default `100`) for Mostafa (2005)
#' optimization. Set to `0` for no optimization.
#' @param tol numeric. Convergence tolerance on max absolute change in TR elements between iterations. Defaults to `getOption("structr.tol")`.
#' @param n_psi integer. Number of psi grid points for each step (default `361`)
#' @inheritParams slip_inversion_michael
#'
#' @details
#' The reduced stress tensor (Eq. 4.87) is parameterised as:
#' \deqn{T_R = \begin{bmatrix}
#'      \cos(\psi) & d & e \\
#'      d & \cos(\psi+2\pi/3) & f \\
#'      e & f & \cos(\psi + 4\pi/3)
#'    \end{bmatrix}
#'    }
#' with two normalisation constraints (Pascal, 2022; Eqs 4.88–4.89):
#'   1. \eqn{T_{11} + T_{22} + T_{33} = 0}            (deviator)
#'   2. \eqn{T_{11}^2 + T_{22}^2 + T_{33}^2 = 3/2}   (fixes \eqn{\lambda = \sqrt{3}/2})
#'
#' The four unknowns are \eqn{\psi}, \eqn{d}, \eqn{e}, \eqn{f}.
#'
#' Minimisation function (Eq. 4.101):
#'   \eqn{F_4 = \sum_i w_i \upsilon_i^2},  where \eqn{\upsilon_i = \lambda * \hat{s}_i - \tau_i}
#'
#' \eqn{dF_4/d(d,e,f)} = 0 yields a 3x3 linear system in (\eqn{d},\eqn{e},\eqn{f}) given \eqn{\psi}.
#' \eqn{dF_4/d\psi = 0} is nonlinear; solved here by grid search over the full
#' range of \eqn{\psi} from 0 to \eqn{2\pi} + Brent refinement.
#'
#' Mostafa (2005) replaces the global \eqn{\lambda} with per-fault \eqn{\lambda_i} equal to
#' the shear traction magnitude on each plane and iterates until convergence.
#'
#' @references
#' Angelier, J. (1990). Inversion of field data in fault tectonics to obtain the
#'  regional stress—III. A new rapid direct inversion method by analytical means.
#'  Geophys. J. Int, 103, 363–376. \doi{10.1111/j.1365-246X.1990.tb01777.x}
#'
#' Pascal, C. (2022). Paleostress Inversion Techniques. Chapter 4, Sections 4.2.3 and 4.2.4.
#'
#' Mostafa, M. E. (2005). Iterative direct inversion: An exact complementary
#' solution for inverting fault-slip data to obtain palaeostresses. Computers
#' & Geosciences, 31(8), 1059–1070. \doi{10.1016/j.cageo.2005.02.012}
#'
#' @family stress-inversion
#'
#' @note The solution can be refined iteratively by weighting the faults using the RUP values.
#' This could be done using [scale_weights()] which scales the RUP values:
#' ```r
#'  # run a first inversion:
#'  first <- slip_inversion_angelier(x)
#'
#'  # then use its misfits as weights:
#'  second <- slip_inversion_angelier(x, weights = scale_weights(first$misfit$rup, error_type = 'rup'))
#'  print(second)
#'  ```
#'
#' @inherit slip_inversion return
#' @return
#' Additionally, `tensor_params` (the four tensor parameters, Eq. 4.87) and `n_iter`
#' (number of Mostafa iterations performed).
#' @export
#'
#' @examples
#' nx <- length(angelier1990)
#' par(mfrow = c(2, nx / 2))
#'
#' invisible(lapply(seq_len(nx), function(i) {
#'   # inversion
#'   x <- angelier1990[[i]]
#'   res <- slip_inversion_angelier(x, max_iter = 0)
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
#'   points(res$principal_axes, col = 1:3, pch = 16, cex = 1.5)
#'   text(res$principal_axes,
#'     label = rownames(res$principal_axes),
#'     col = 1:3, adj = -.25
#'   )
#'   legend("topleft", col = 2:4, legend = rownames(res$principal_axes), pch = 16)
#'   title(sub = bquote(Phi == .(phi_val) ~ "|" ~ bar("RUP") == .(rup_val) * "%"))
#' }))
#' dev.off()
slip_inversion_angelier <- function(x,
                                    weights = NULL,
                                    max_iter = 100L,
                                    tol = NULL,
                                    n_psi = 361L,
                                    flip = FALSE) {
  tol <- tol %||% getOption("structr.tol")
  v <- .fault_vectors(x)
  w <- .check_weights(weights, nrow(x))
  lambda <- sqrt(3) / 2
  
  # Angelier (1990): the same lambda for all faults
  res <- .angelier_step(v$n, v$s, lambda, w, n_psi)
  
  # Mostafa (2005): lambda_i is the shear traction on each plane
  n_iter <- 0L
  while (n_iter < max_iter) {
    n_iter <- n_iter + 1L
    tau <- sqrt(rowSums(.shear_traction(res$TR, v$n)^2))
    tau[tau < 1e-12] <- lambda
    old <- res$TR
    res <- .angelier_step(v$n, v$s, tau, w, n_psi)
    if (max(abs(res$TR - old)) < tol) break
  }
  
  TR <- res$TR
  psi <- res$psi
  if (flip) {
    TR <- -TR
    psi <- psi + pi
  }
  
  .inversion_result(TR, x,
                    method = "angelier",
                    tensor_params = c(psi = psi %% (2 * pi), d = TR[1, 2], e = TR[1, 3], f = TR[2, 3]),
                    n_iter = n_iter,
                    flip = flip
  )
}

# One direct inversion (Angelier 1990) for given `lambda` (one value, or one for
# each fault): the minimum of F4 = sum(w * |lambda * s - tau|^2).
#
# The shear tractions tau are linear in (cos(psi), sin(psi), d, e, f). d, e, and f
# are eliminated by linear least squares, which leaves a quadratic form in
# cos(psi) and sin(psi). Its minimum is searched over the full circle, because
# F4(psi) and F4(psi + pi) belong to different tensors.
#' @importFrom stats optimise
.angelier_step <- function(normals, slips, lambda, w = rep(1, nrow(normals)), n_psi = 361L) {
  r3 <- sqrt(3) / 2
  basis <- list(
    .sym3(xx = 1, yy = -0.5, zz = -0.5), .sym3(yy = -r3, zz = r3),
    .sym3(xy = 1), .sym3(xz = 1), .sym3(yz = 1)
  )
  sw <- rep(sqrt(w), each = 3L)
  P <- .shear_design(normals, basis) * sw
  y <- as.vector(t(lambda * slips)) * sw
  
  def <- qr(P[, 3:5])
  if (def$rank < 3L) stop("The fault planes are too similar to constrain the stress tensor.")
  G <- base::crossprod(qr.resid(def, cbind(y, P[, 1:2])))
  
  F4 <- function(psi) {
    u <- rbind(1, -cos(psi), -sin(psi))
    colSums(u * (G %*% u))
  }
  psi <- seq(0, 2 * pi, length.out = n_psi)
  psi <- psi[which.min(F4(psi))]
  step <- 2 * pi / (n_psi - 1)
  psi <- stats::optimise(F4, psi + c(-step, step), tol = 1e-10)$minimum
  
  coefs <- c(cos(psi), sin(psi))
  coefs <- c(coefs, qr.coef(def, y - drop(P[, 1:2] %*% coefs)))
  list(psi = psi, TR = as.ellipsoid(Reduce(`+`, Map(`*`, coefs, basis))))
}


# PT technique ------------------------------------------------------------------


#' Simple fault analysis
#'
#' The PT-techniques is a graphical solution of the *Wallace-Bott hypothesis*, i.e. fault slip occurs parallel to the maximum shear stress.
#' It calculates PT-axes, kinematic planes (also movement planes), and the dihedra separation plane.
#'
#' @inheritParams slip_inversion
#' @param ptangle numeric. angle between P and T axes in degrees (90&deg; by default).
#'
#' @returns list. `p` and `t` are the P and T axes as `"Line"` objects,
#' `m` and `d` are the M-planes and the dihedra separation planes as `"Plane"` objects
#' @export
#'
#' @family stress-inversion
#'
#' @examples
#' set.seed(20250411)
#'
#' nx <- length(angelier1990)
#' par(mfrow = c(2, nx / 2))
#'
#' invisible(lapply(seq_len(nx), function(i) {
#'   # inversion
#'   x <- angelier1990[[i]]
#'   xpt <- Fault_PT(x)
#'
#'   stereoplot(title = names(angelier1990)[i], guides = FALSE)
#'   angelier(x, col = "grey")
#'   points(xpt$p, pch = 16, cex = 0.6, col = 1)
#'   points(xpt$t, pch = 16, cex = 0.6, col = 2)
#'   stereo_confidence(xpt$p, pch = 16, cex = 1.5, col = 1, params = c(n_iter = 1e3))
#'   stereo_confidence(xpt$t, pch = 16, cex = 1.5, col = 2, params = c(n_iter = 1e3))
#' }))
#'
#' dev.off()
Fault_PT <- function(x, ptangle = 90) {
  stopifnot(is.Fault(x), all(stats::complete.cases(unclass(x))))
  
  x_corr <- misfit_pair(x)
  pole <- x_corr$fvec
  slip <- x_corr$lvec * x[, 5]
  axis <- crossprod(slip, pole)
  half <- rep(deg2rad(ptangle) / 2, nrow(x))
  
  list(
    p = Line(rotate(pole, axis, -half)),
    t = Line(rotate(pole, axis, half)),
    m = Plane(axis),
    d = Plane(crossprod(axis, pole))
  )
}


#' Simple Statistical Fault-Slip Inversion
#'
#' Measurements of fault-slip data are often scattered due to measurement
#' errors and the wavy nature of fault planes and fault striations/slickenlines.
#' The fault scatter is large due to noise, rather than representing the actual
#' geometry of
#' the fault set. The idea of this algorithm is to cluster the fault data set to
#' identify the conjugate set of
#' faults and their the mean orientation Using the Wallace-Bott Hypothesis
#' and Anderson's theory, it then calculates the orientation of the principal stresses,
#' and uses the slip directions to derive a best-fit stress shape parameter R
#' (after Gephart and Forsyth, 1984).
#'
#' @param x object of class `"Fault"`
#' @param cluster_fun function for cluster, must have number of desired cluster
#' as second input outputs and vector `cluster`. The default is [stats::kmeans()]
#' @param n_grid integer. Number to optimize grid search for stress shape parameter R
#'
#' @family stress-inversion
#'
#' @returns list. \describe{
#' \item{`principal_axes`}{principal stress axes as `"Line"` objects}
#' \item{`beta`, `beta_angles`}{mean and individual angles between the slip and the line on the plane that is perpendicular to \eqn{\sigma_2}, in degrees}
#' \item{`theta`}{angles between the planes and \eqn{\sigma_1}, in degrees}
#' \item{`x_split`, `mean_planes`, `cluster`}{the faults of the two clusters, their means, and the cluster of each fault}
#' \item{`R`}{stress shape ratio}
#' }
#' @export
#'
#' @examples
#' set.seed(20250411)
#'
#' nx <- length(angelier1990)
#' par(mfrow = c(2, nx / 2))
#'
#' invisible(lapply(seq_len(nx), function(i) {
#'   x <- angelier1990[[i]]
#'   xres <- slip_inversion_simple(x)
#'
#'   stereoplot(
#'     title = names(angelier1990)[i], guides = FALSE,
#'     sub = paste0(
#'       "beta: ", round(xres$beta, 2),
#'       " deg | R: ", round(xres$R, 2)
#'     )
#'   )
#'   hoeppener(x, col = assign_col(xres$beta_angles))
#'   angelier(xres$mean_planes, pch = 16, col = viridis::magma(2, end = 0.8), cex = 1)
#'   points(xres$principal_axes, pch = 16, col = viridis::rocket(3, end = 0.8), cex = 1)
#'   text(xres$principal_axes,
#'     labels = rownames(xres$principal_axes),
#'     col = viridis::rocket(3, end = 0.8), cex = 1, adj = c(-.25, -.25)
#'   )
#' }))
#'
#' dev.off()
slip_inversion_simple <- function(x, cluster_fun = stats::kmeans, n_grid = 1000L) {
  stopifnot(is.Fault(x))
  v <- .fault_vectors(x, min_n = 2L)
  
  # Distances that are the same if pole and slip are both reversed, because a
  # steep fault can dip to either side: |n_i s_i' - n_j s_j'|
  dist <- sqrt(pmax(2 - 2 * tcrossprod(v$n) * tcrossprod(v$s), 0))
  cluster <- cluster_fun(stats::as.dist(dist), 2)$cluster
  x_split <- split.data.frame(unclass(x), cluster) |> lapply(as.Fault)
  mean_faults <- do.call(rbind, lapply(x_split, geodesic_mean_pair))
  
  m <- .fault_vectors(mean_faults, min_n = 2L)
  unit <- function(u) u / sqrt(sum(u^2))
  
  # sigma2 is the intersection of the two mean planes. The other two axes bisect
  # the poles. sigma1 is the bisector that is closer to the P axes (n + s).
  sigma2 <- unit(.cross_rows(m$n[1, , drop = FALSE], m$n[2, , drop = FALSE]))
  bisectors <- rbind(unit(m$n[1, ] + m$n[2, ]), unit(m$n[1, ] - m$n[2, ]))
  P <- m$n + m$s
  i <- which.max(rowSums(tcrossprod(bisectors, P)^2))
  axes <- rbind(bisectors[i, ], sigma2, bisectors[3L - i, ])
  
  principal_axes <- Line(as.Vec3(axes))
  rownames(principal_axes) <- c("sigma1", "sigma2", "sigma3")
  
  # Angles between the slip and the line on each plane that is normal to sigma2
  pred <- .cross_rows(v$n, axes[rep(2L, nrow(x)), ])
  cosine <- abs(rowSums(pred * v$s)) / sqrt(rowSums(pred^2))
  beta_angles <- acosd(pmin(1, cosine))
  
  # Angles between the planes and sigma1
  theta <- 90 - acosd(pmin(1, abs(drop(v$n %*% axes[1, ]))))
  
  list(
    principal_axes = principal_axes,
    beta = mean(beta_angles),
    theta = theta,
    x_split = x_split,
    mean_planes = mean_faults,
    cluster = cluster,
    beta_angles = beta_angles,
    R = .solve_R(axes, v$n, v$s, n_grid)
  )
}

.solve_R <- function(axes, normals, slips, n_grid = 1000L) {
  misfit <- function(R) {
    tau <- .shear_traction(tcrossprod(axes[1, ]) + (1 - R) * tcrossprod(axes[2, ]), normals)
    cosine <- rowSums(tau * slips) / sqrt(rowSums(tau^2))
    mean(acos(pmax(-1, pmin(1, cosine)))^2, na.rm = TRUE)
  }
  R <- seq(0, 1, length.out = n_grid)
  R <- R[which.min(vapply(R, misfit, numeric(1L)))]
  step <- 1 / (n_grid - 1)
  stats::optimise(misfit, c(max(0, R - step), min(1, R + step)))$minimum
}


# Stress tensor ----------------------------------------------------------------

#' Reduced stress tensor
#'
#' Calculates the reduced stress tensor (without optimization).
#'
#' @param fault `"Fault"` object where the rows are the observations, and the columns the coordinates.
#' @inheritParams slip_inversion
#'
#' @returns `"ellipsoid"` object. 3x3 matrix (i.e. 2nd rank tensor).
#' @export
#'
#' @family stress-tensor
#' @seealso [slip_inversion()]
#'
#' @examples
#' f <- angelier1990$TYM
#' reduced_stress(f)
reduced_stress <- function(fault, method = c("michael", "angelier")) {
  method <- match.arg(method)
  v <- .fault_vectors(fault)
  if (method == "angelier") {
    .angelier_step(v$n, v$s, sqrt(3) / 2)$TR
  } else {
    linear_stress_inversion(v$n, v$s)
  }
}


#' Fault Instability Criterion
#'
#' Calculates the instability criterion \eqn{I} after Vavrycuk (2013, Eq. 3).
#' Instability ranges from 0 (most stable) to 1 (most unstable)
#' The most unstable fault is the optimally oriented fault for shear faulting.
#'
#' @inheritParams reduced_stress
#' @inheritParams slip_inversion_michael
#' @param friction numeric. Coefficient of friction (0.6 by default)
#' @param sigma symmetric 3x3 matrix. The (reduced) stress tensor. Its principal
#' axes and stress shape ratio are used.
#'
#' @details
#' \deqn{I = \frac{\tau - \mu(\sigma - \sigma_1)}{\tau_c - \mu(\sigma_c - \sigma_1)}}
#'
#' where \eqn{\tau_c} and \eqn{\sigma_c} are the shear traction and effective
#' normal traction along the optimally oriented fault, and \eqn{\tau} and \eqn{\sigma}
#' are the shear traction and effective normal traction along the analysed fault plane.
#'
#' @references Vavrycuk, V., Bouchaala, F. & Fischer, T., 2013. High-resolution
#' fault image from accurate locations and focal mechanisms of the 2008 swarm
#' earthquakes in West Bohemia, Czech Republic, Tectonophysics, 590, 189–195.
#'
#' @returns numeric. Instability ranges from 0 (most stable) to 1 (most unstable).
#' The most unstable fault is the optimally oriented fault for shear faulting.
#'
#' @family stress-tensor
#'
#' @export
#'
#' @examples
#' f <- angelier1990$TYM
#' s <- reduced_stress(f)
#'
#' fault_instability_criterion(f, s)
fault_instability_criterion <- function(fault, sigma, friction = 0.6) {
  if (!is.matrix(sigma)) {
    stop("`sigma` must be the stress tensor: the stress ratio alone does not tell the orientation of the faults in the stress field.")
  }
  stress <- sigma2stress(sigma)
  R <- unname((stress$vals[1] - stress$vals[2]) / (stress$vals[1] - stress$vals[3]))
  
  # squared components of the poles along sigma1, sigma2, sigma3, whose reduced
  # magnitudes are 1, 1 - 2R, and -1
  nsq <- tcrossprod(.plain(Vec3(Plane(fault))), .plain(Vec3(stress$axes)))^2
  s <- c(1, 1 - 2 * R, -1)
  sigma_n <- drop(nsq %*% s)
  tau <- sqrt(pmax(0, drop(nsq %*% s^2) - sigma_n^2))
  
  (tau - friction * (sigma_n - 1)) / (friction + sqrt(1 + friction^2))
}


#' Calculate Principal Fault planes from stress vectors and friction
#'
#' @param s1,s3 Principal stress vectors as spherical objects
#' @inheritParams fault_instability_criterion
#'
#' @returns `"Fault"` object
#'
#' @seealso [stereo_fms()] to plot the focal mechanism solution
#'
#' @export
#'
#' @examples
#' s <- reduced_stress(angelier1990$TYM)
#' stress <- sigma2stress(s)
#' pr_TYM <- principal_fault(stress$axes[1, ], stress$axes[3, ])
#'
#' stereoplot()
#' fault_plot(angelier1990$TYM, col = "grey")
#' fault_plot(pr_TYM, col = "red")
#' points(stress$axes, pch = 16)
#'
#' # Focal mechanism plot
#' stereoplot()
#' stereo_fms(s)
#' fault_plot(angelier1990$TYM, col = "grey30", type = "hoeppener")
#' points(stress$axes, col = 2:4, pch = 16)
principal_fault <- function(s1, s3, friction = 0.6) {
  mu <- 0.5 * atan(1 / friction)
  s1 <- .plain(Vec3(s1))
  s3 <- .plain(Vec3(s3))
  
  n <- rbind(sin(mu) * s1 - cos(mu) * s3, sin(mu) * s1 + cos(mu) * s3)
  u <- rbind(cos(mu) * s1 + sin(mu) * s3, cos(mu) * s1 - sin(mu) * s3)
  n[abs(n) < 1e-12] <- 0
  u[abs(u) < 1e-12] <- 0
  # u is the shear traction for n. If n points up, it belongs to the footwall. The
  # hanging wall of a vertical plane is defined by the plane itself.
  plane <- Plane(as.Vec3(n))
  down <- ifelse(rowSums(.plain(Vec3(plane)) * n) < 0, -1, 1)
  Fault(plane, Ray(as.Vec3(u * down)))
}

#' Principal Stresses from Stress Tensor
#'
#' The eigenvector and eigenvalues of a stress tensor give the orientations and
#' relative magnitudes of the principal stress axes.
#'
#' @param sigma symmetric 3x3 matrix. The (reduced) stress tensor.
#'
#' @returns list with the following components
#' \describe{
#' \item{`"sigma_vals"`}{numeric. The relative magnitudes of the principal stress axes.}
#' \item{`"sigma_axes"`}{The principal stress axes as `Line` objects.}
#' }
#' @export
#'
#' @family stress-tensor
#' @seealso [slip_inversion()]
#' @examples
#' f <- angelier1990$TYM
#' s <- reduced_stress(f)
#' sigma2stress(s)
sigma2stress <- function(sigma) {
  eig <- eigen(sigma, symmetric = TRUE)
  sigma_vals <- eig$values
  
  principal_axes <- t(eig$vectors) |>
    as.Vec3() |>
    Line() # sigma1, sigma2, sigma3
  names(sigma_vals) <- rownames(principal_axes) <- c("sigma1", "sigma2", "sigma3")
  
  list(vals = sigma_vals, axes = principal_axes)
}

#' Resolved Shear and Normal Stress
#'
#' `sigma2shearnorm()` calculates normal and shear stress components, while
#' `sigma2tendency()` computes the tendency for slip and dilatency for a given set
#' of faults and a given stress tensor.
#'
#' @inheritParams sigma2stress
#' @inheritParams fault_instability_criterion
#'
#' @returns 2-column numeric array giving the relative normal and shear stress components
#' for each fault in `fault`.
#'
#' @name sigma-comp
#'
#' @family stress-tensor
#' @seealso [slip_inversion()]
#'
#' @examples
#' f <- angelier1990$TYM
#' s <- reduced_stress(f)
#' sigma2shearnorm(s, f)
#'
#' sigma2tendency(s, f)
NULL

#' @rdname sigma-comp
#' @export
sigma2shearnorm <- function(sigma, fault, friction = 0.6) {
  n <- .plain(Vec3(Plane(fault)))
  traction <- tcrossprod(n, matrix(as.numeric(sigma), 3L))
  normal <- rowSums(traction * n)
  shear <- sqrt(rowSums(.shear_traction(sigma, n)^2))
  
  # The shear stress is positive for faults closer to the first principal fault
  axes <- sigma2stress(sigma)$axes
  np <- .plain(Vec3(Plane(principal_fault(axes[1, ], axes[3, ], friction = friction))))
  closeness <- abs(tcrossprod(n, np))
  
  cbind(normal = normal, shear = ifelse(closeness[, 1] > closeness[, 2], shear, -shear))
}

#' @rdname sigma-comp
#' @export
sigma2tendency <- function(sigma, fault, friction = 0.6) {
  p <- sigma2stress(sigma)
  shearnorm <- sigma2shearnorm(sigma, fault, friction = friction)
  sigma_s <- shearnorm[, "shear"]
  sigma_n <- shearnorm[, "normal"]
  slip_tend <- slip_tendency(sigma_s, sigma_n)
  dilat_tend <- dilatation_tendency(p$vals[1], p$vals[3], sigma_n)
  
  cbind(slip_tendency = slip_tend, dilatation_tendency = dilat_tend)
}


#' Shape parameters of the stress ellipsoid
#'
#' Calculates the stress shape (or stress ratio) after Gephart & Forsyth (1984),
#' Angelier (1979), and Bott (1959) from a given stress tensor. The parameter
#' represents the specific shape of the stress ellipsoid, which characterizes
#' a stress state. The Generalized stress shape ratio (\eqn{A_\phi}) after Simpson (1997)
#' distinguishes between the Andersonian fault regimes (normal, strike-slip, reverse)
#' based on the number of principal stresses larger than the vertical stress.
#'
#' @inheritParams sigma2stress
#'
#' @details
#' Stress shape ratio (\eqn{\Phi}) after Angelier (1979):
#'
#' \deqn{\Phi = (\sigma_2 - \sigma_3)/(\sigma_1 - \sigma_3)}
#' Values range between 0 (\eqn{\sigma_2 = \sigma_3}) and 1 (\eqn{\sigma_2 = \sigma_1}).
#' For \eqn{\Phi = 0}, the stress ellipsoids takes a prolate geometry (i.e. \eqn{\sigma_1 > \sigma_2 = \sigma_3}),
#' and for
#' \eqn{\Phi = 1}, it takes a oblate geometry (\eqn{\sigma_1 = \sigma_2}). Intermediate
#' shapes for \eqn{0 < \Phi < 1}, i.e. \eqn{\sigma_1 > \sigma_2 > \sigma_3}.
#'
#' Stress shape (\eqn{R} or \eqn{\phi}) ratio after Gephart & Forsyth (1984):
#' \deqn{R = (\sigma_1 - \sigma_2)/(\sigma_1 - \sigma_3)}
#' Values ranging from 0 to 1, with 0 being \eqn{\sigma_1 = \sigma_2} and 1 being \eqn{\sigma_2 = \sigma_3}.
#'
#' Stress shape ratio (\eqn{R_B}) after Bott (1959):
#' \deqn{R_B = (\sigma_3 - \sigma_1)/(\sigma_2 - \sigma_1) = 1/R}
#' Values range from 1 to \eqn{+\infty}.
#'
#' Generalized stress shape ratio (\eqn{A_\phi}) after Simpson (1997):
#' \deqn{A_\phi = (n + 0.5) + (-1)^n * (\phi - 0.5)}
#' where \eqn{n} equals the number of principal stresses larger than the vertical stress.
#' Values range from 0 to 1 for normal, 1 to 2 for strike-slip, and 2 to 3 for reverse faults.
#'
#' @references
#' Angelier, J., 1979. Determination of the mean principal directions of stresses for a given fault population.
#' Tectonophysics 56, T17–T26.
#'
#' Bott, M.H.P., 1959. The mechanics of oblique slip faulting. Geol. Mag. 96, 109–117.
#'
#' Gephart, J.W., Forsyth, D.W., 1984. An improved method for determining the
#' regional stress tensor using earthquake focal mechanism data: application to
#' the San Fernando earthquake sequence. J. Geophys. Res. Solid Earth 89, 9305–9320.
#'
#' Simpson, R. W. (1997). Quantifying Anderson’s fault types. Journal of
#' Geophysical Research: Solid Earth, 102(B8), 17909–17919. \doi{10.1029/97JB01274}
#'
#' @returns list. Its components are the three stress shape parameters
#' `R` (after Gephart & Forsyth, 1984), `phi` (Angelier, 1979), `bott` (Bott, 1959),
#' `A_phi` (Simpson, 1997), and the fault regime `type` (N (normal), S (strike-slip), T (reverse/thrust)).
#'
#' @family stress-tensor
#' @seealso [slip_inversion()]
#'
#' @export
#' @examples
#' f <- angelier1990$TYM
#' s <- reduced_stress(f)
#' stress_shape(s)
stress_shape <- function(sigma) {
  stress <- sigma2stress(sigma)
  vals <- unname(stress$vals)
  R <- (vals[1] - vals[2]) / (vals[1] - vals[3])
  phi <- 1 - R
  
  # number of principal stresses larger than the (most) vertical one
  n <- which.max(unclass(stress$axes)[, 2]) - 1L
  A_phi <- unname((n + 0.5) + (-1)^n * (phi - 0.5))
  
  list(R = R, phi = phi, bott = 1 / R, A_phi = A_phi, type = c("N", "S", "T")[n + 1L])
}

#' Angelier's Ratio Upsilon (RUP)
#'
#' The per-fault "ratio upsilon" (RUP) parameter after Angelier (1990) as
#' an estimator for the quality-of-fit of fault-slip inversions.
#'
#' The RUP estimator varies from 0%, indicating maximum shear stress parallel to fault
#' slip and with same sense (i.e. perfect fit), to 200%, corresponding to maximum
#' shear stress parallel to fault slip but with opposite sense (i.e. largest misfit).
#' The quality of the fit is good if RUP \eqn{\le} 50%, (potentially) acceptable
#' if 50%<RUP\eqn{\le} 75%, and poor otherwise.
#'
#' @inheritParams sigma2shearnorm
#' @param lambda numeric. The maximum shear stress. \eqn{\sqrt{3}/2} by default.
#'
#' @details
#' Angelier (1990) introduced the *ratio upsilon*, which is the ratio of \eqn{\upsilon_i} to the largest shear stress on a fault \eqn{i}
#' expressed in percentage:
#' \deqn{\text{RUP} = \upsilon_i / \lambda \times 100}
#' where \eqn{\lambda = \frac{\sqrt{3}}{2}} is the maximum shear stress. This holds for
#' principal values with \eqn{\sigma_1^2 + \sigma_2^2 + \sigma_3^2 = 3/2}, so `sigma` is scaled
#' accordingly. The result does not depend on the magnitude of `sigma`.
#'
#'
#' @references
#' Angelier, J. (1990). Inversion of field data in fault tectonics to obtain the
#'  regional stress—III. A new rapid direct inversion method by analytical means.
#'  Geophys. J. Int, 103, 363–376. \doi{10.1111/j.1365-246X.1990.tb01777.x}
#'
#' @returns numeric. The per-fault "ratio upsilon" (RUP) parameter in percent.
#'
#' @family stress-tensor
#' @seealso [slip_inversion()]
#'
#' @export
#'
#' @examples
#' f <- angelier1990$TYM
#' s <- reduced_stress(f)
#' sigma2rup(s, f)
sigma2rup <- function(sigma, fault, lambda = sqrt(3) / 2) {
  v <- .fault_vectors(fault, min_n = 1L)
  .rup(sigma, v$n, v$s, lambda)
}

# RUP (Angelier 1990). The deviator is scaled first (squared principal values sum
# up to 3/2), so that lambda is the largest possible shear stress and the result
# does not depend on the magnitude of `sigma`.
.rup <- function(sigma, normals, slips, lambda = sqrt(3) / 2) {
  sym <- matrix(as.numeric(sigma), 3L)
  sym <- (sym + t(sym)) / 2
  deviator <- sym - diag(3) * sum(diag(sym)) / 3
  tau <- .shear_traction(sigma, normals) * lambda * sqrt(2 / sum(deviator^2))
  100 * sqrt(rowSums((lambda * slips - tau)^2)) / lambda
}


#' Misfit parameters of slip inversion
#'
#' @inheritParams sigma2shearnorm
#' @inheritParams sigma2slip
#'
#' @returns list. \describe{
#' \item{`alpha`}{numeric. Deviation angle between slickenline and shear traction.
#'  Ranging from 0&degree; (perfect fit) to 90&deg; (inconsistent fit).}
#'  \item{`alpha_mean`}{numeric. The mean of `alpha`, the i.e. the mean deviation
#'  of predicted from observed slip.}
#' \item{`rup`}{numeric. "Ratio Upsilon" (RUP) parameter after Angelier (1990),
#' ranging from 0 (perfect fit) to 200% (misfit). See [sigma2rup()].}
#' \item{`quality`}{factor. Ranked misfit classification based on RUP values. See [sigma2rup()].}
#' \item{`rup_mean`}{numeric. The mean RUP.}
#' \item{`quality_summary`}{integer. Counts of faults in the RUP-based quality ranks.}
#' \item{`flipped`}{logical. Are the signs of slip vectors flipped, i.e.,
#' dot product of the slip ray and the predicted shear traction is negative?}
#' }
#'
#' @export
#' @examples
#' f <- angelier1990$TYM
#' s <- reduced_stress(f)
#' slip_inversion_misfit(s, f)
slip_inversion_misfit <- function(sigma, fault, tol = NULL) {
  v <- .fault_vectors(fault, min_n = 1L, need_sense = FALSE)
  cosine <- rowSums(v$s * .plain(.sigma2slip(sigma, v$n, tol)$vec))
  alpha <- acosd(pmin(1, abs(cosine)))
  
  rup <- .rup(sigma, v$n, v$s)
  quality <- cut(rup, c(-Inf, 50, 75, Inf), labels = c("good", "acceptable", "poor"))
  counts <- table(quality)
  
  list(
    alpha = alpha,
    alpha_mean = mean(alpha, na.rm = TRUE),
    rup = rup,
    rup_mean = mean(rup),
    quality = quality,
    quality_summary = stats::setNames(as.integer(counts), paste0("n_", names(counts))),
    flipped = cosine < 0
  )
}

.sigma2slip <- function(sigma, normals, tol = NULL) {
  tol <- tol %||% getOption("structr.tol")
  shear <- .shear_traction(sigma, normals)
  tau_mag <- sqrt(rowSums(shear^2))
  degenerate <- tau_mag < tol
  shear <- shear / tau_mag
  shear[degenerate, ] <- NA_real_
  
  list(vec = as.Vec3(shear), tau_mag = tau_mag, degenerate = degenerate)
}


#' Predict Slip Direction for Given Faults and Stress Tensor
#'
#' Forward problem: given a reduced stress tensor and one or more fault planes,
#' predict the slip direction(s) under the Wallace-Bott hypothesis.
#'
#' @param sigma matrix of object of class `"ellipsoid"`. 3x3 reduced stress tensor
#'  (as returned by `sigma` from [slip_inversion()])
#' @param normals object of class `"Plane"` or `"Vec3"` (poles, pointing into the footwall)
#' @inheritParams slip_inversion_angelier
#'
#' @returns list. \describe{
#' \item{`slip_dirs`}{Predicted slip directions of the hanging wall. `Ray` object for planes, `Vec3` object for vectors}
#' \item{`tau_mag`}{length-N vector of shear traction magnitudes \eqn{|\tau|} (unnormalised)}
#' \item{`degenerate`}{logical. `TRUE` where \eqn{|\tau|} < `tol` (plane is perpendicular to a
#' principal stress axis: slip direction undefined)}
#' }
#' @export
#'
#' @seealso [slip_inversion()]; [stereo_stress_grid()]
#'
#' @examples
#' sigma <- reduced_stress(angelier1990$AVB)
#' normals <- Plane(120, 50)
#' s <- sigma2slip(sigma, normals)
#' print(s)
#'
#' plot(normals)
#' pr <- sigma2stress(sigma)
#' points(pr$axes, col = 2:4, pch = 16)
#' text(pr$axes, label = rownames(pr$axes), col = 2:4, adj = -.25)
#' stereo_arrows(s$slip_dirs, sense = -sign(s$slip_dirs[, 2]))
sigma2slip <- function(sigma, normals, tol = NULL) {
  stopifnot(is.matrix(sigma), is.Plane(normals) || is.Vec3(normals))
  slip <- .sigma2slip(sigma, Vec3(normals), tol)
  
  list(
    slip_dirs = if (is.Plane(normals)) Ray(slip$vec) else slip$vec,
    tau_mag = slip$tau_mag,
    degenerate = slip$degenerate
  )
}


#' Stress Grid
#'
#' Plots the slip directions for a grid of fault plane normals and a given stress
#' tensor in a stereographic/equal-area projection
#'
#' @inheritParams sigma2shearnorm
#' @param n integer. The size of the grid of fault planes. `15` by default.
#' @inheritParams stereoplot
#' @param ... optional arguments passed to [stereo_hoeppener()]
#'
#' @returns object of class `"Fault"`
#' @export
#'
#' @seealso [slip_inversion()]; [sigma2slip()]
#'
#' @examples
#' sigma <- reduced_stress(angelier1990$AVB)
#'
#' dev.off()
#' stereoplot(guides = FALSE)
#' stereo_stress_grid(sigma, type = "hoeppener")
#'
#' pr <- sigma2stress(sigma)
#' points(pr$axes, col = 2:4, pch = 16)
#' text(pr$axes, label = rownames(pr$axes), col = 2:4, adj = -.25)
stereo_stress_grid <- function(sigma, n = 15, radius = NULL, ...) {
  radius <- radius %||% getOption("structr.radius")
  grd <- blank_grid_regular(n, radius)$grid
  grd <- Plane(as.Vec3(grd[grd[, 3] > 0, ]))
  
  slip <- sigma2slip(sigma, grd)
  stereo_hoeppener(grd, slip$slip_dirs, ...)
  invisible(slip)
}
