# WISSI: Weighted Iterative Sigma-Space Inversion
#
# A fault slip stress inversion method combining:
#   - Michael (1984)       : analytic uncertainty framework
#   - Angelier (1990)      : upsilon magnitude-aware misfit criterion
#   - Yamaji & Sato (2006) : 5-sphere sigma-space, angular stress distance
#   - Hansen (2013)        : robust handling of unknown/uncertain slip sense
#
# References
# ---
#   Michael, A.J. (1984). J. Geophys. Res., 89, 11517-11526.
#   Angelier, J. (1990). Geophys. J. Int., 103, 363-376.
#   Mostafa, M.E. (2005). Computers & Geosciences, 31, 1059-1070.
#   Yamaji, A. & Sato, K. (2006). Geophys. J. Int., 167, 933-942.
#   Pascal, C. (2022). Paleostress Inversion Techniques. Elsevier.
#
# Conventions
# ---
#   As in stress_inversion.R: x = north, y = east, z = down, compression positive.
#   normals : N x 3 matrix of unit poles, pointing into the footwall (down).
#   slips   : N x 3 matrix of unit slip vectors of the hanging wall.
#
#   y and -y fulfil the Wallace-Bott condition equally well (sigma1 and sigma3
#   swapped, Phi <-> 1 - Phi). The recorded slip senses decide between them.

# WEIGHTS ----------------------------------------------------------------------

# Huber kernel: linear penalty beyond threshold k degrees
.w_huber <- function(alpha_deg, k = 30) {
  ifelse(alpha_deg <= k, 1, k / pmax(alpha_deg, 1e-6))
}

# Tukey bisquare: hard zeroes beyond threshold (most aggressive outlier rejection)
.w_tukey <- function(alpha_deg, k = 45) {
  ifelse(alpha_deg >= k, 0, (1 - (alpha_deg / k)^2)^2)
}

# Andrews sine: smooth zero beyond threshold
.w_andrews <- function(alpha_deg, k = 60) {
  ifelse(alpha_deg >= k, 0,
         sin(pi * alpha_deg / k) / (pi * alpha_deg / k + 1e-15)
  )
}

# Kernel weight function
.w_robust <- function(alpha_deg, kernel, k) {
  switch(kernel,
         huber = .w_huber(alpha_deg, k),
         tukey = .w_tukey(alpha_deg, k),
         andrews = .w_andrews(alpha_deg, k)
  )
}

# Outlier-resistant initial estimate: minimizes sum(w * |eps' . y|) instead of the
# sum of squares, by iteratively reweighted least squares
.wissi_init_median <- function(normals, slips, weights, max_iter = 50L) {
  eps <- .eps5(normals, slips) %*% t(.B)
  y <- yamaji_sato(normals, slips, weights)
  for (iter in seq_len(max_iter)) {
    y_new <- yamaji_sato(normals, slips, weights / pmax(abs(drop(eps %*% y)), 1e-3))
    converged <- abs(sum(y * y_new)) > 1 - 1e-12
    y <- y_new
    if (converged) break
  }
  y
}


# Flag outliers using MAD-based threshold
#' @importFrom stats median
.flag_outliers_mad <- function(alpha_deg, k = 2.5) {
  med <- stats::median(alpha_deg, na.rm = TRUE)
  mad <- stats::median(abs(alpha_deg - med), na.rm = TRUE)
  # Scale factor 1.4826 makes MAD consistent with normal distribution sigma
  sigma_mad <- 1.4826 * mad
  alpha_deg > (med + k * sigma_mad)
}

# Analytic uncertainty: first-order perturbation of the eigenproblem
#
# A slip measurement that is rotated within the fault plane by a small angle
# changes M5 and thus the solution x5:
#   dx5 = sum_{j != min} v_j (v_j' dM5 x5) / (lam_min - lam_j)
# Cov(x5) is the sum of dx5 dx5' over all faults, times the variance of the angle.
# The uncertainties of sigma1 and Phi follow from their derivatives.
.wissi_uncertainty <- function(normals, slips, weights, sigma_alpha_deg = 10) {
  ep <- .eps5(normals, slips)
  # eps' is linear in the slip, which moves towards b = n x s
  dep <- .eps5(normals, .cross_rows(normals, slips))
  
  eig <- eigen(base::crossprod(ep * sqrt(weights)), symmetric = TRUE)
  lam <- eig$values
  V <- eig$vectors[, 1:4]
  x5 <- eig$vectors[, 5L]
  x5 <- x5 * .sense_sign(.y6_to_sigma(drop(.B %*% x5)), normals, slips)
  
  num <- weights * ((dep %*% V) * drop(ep %*% x5) + (ep %*% V) * drop(dep %*% x5))
  dx <- num %*% (t(V) / (lam[5L] - lam[1:4]))
  Cov5 <- deg2rad(sigma_alpha_deg)^2 * base::crossprod(dx)
  
  # derivatives of sigma1 (towards sigma2 and sigma3) and Phi with respect to x5
  s <- eigen(.y6_to_sigma(drop(.B %*% x5)), symmetric = TRUE)
  l <- s$values
  J <- vapply(1:5, function(m) {
    d <- base::crossprod(s$vectors, .y6_to_sigma(.B[, m]) %*% s$vectors)
    Phi <- (l[1] - l[2]) / (l[1] - l[3])
    c(
      d[2, 1] / (l[1] - l[2]),
      d[3, 1] / (l[1] - l[3]),
      (d[1, 1] - d[2, 2] - Phi * (d[1, 1] - d[3, 3])) / (l[1] - l[3])
    )
  }, numeric(3L))
  V3 <- J %*% Cov5 %*% t(J)
  
  list(
    Cov5 = Cov5,
    Cov_y6 = .B %*% Cov5 %*% t(.B),
    eigval_gap = lam[4L] - lam[5L],
    cov_eigvals = eigen(Cov5, symmetric = TRUE)$values,
    sigma1_unc_deg = rad2deg(sqrt(eigen(V3[1:2, 1:2], symmetric = TRUE)$values[1])),
    Phi_unc = sqrt(V3[3, 3])
  )
}

# WISSI ------------------------------------------------------------------------
# Main user-facing function

#' Weighted Iterative Sigma-Space Inversion (WISSI)
#'
#' @description
#' Combines four classic fault slip inversion algorithms into a single
#' coherent framework operating in the Yamaji-Sato 5-sphere sigma-space.
#' Integrates the linear eigenvector approach of Yamaji & Sato (2006),
#' the magnitude-aware upsilon criterion of Angelier (1990) and Mostafa (2005),
#' the sense annealing strategy inspired by Hansen (2013), and the analytic
#' uncertainty framework of Michael (1984), extended to the curved geometry
#' of the 5-sphere.
#'
#' @inheritParams slip_inversion
#' @param weights Optional length-\code{N} numeric vector of non-negative data
#'   quality weights. \code{NA} values are replaced with the observed mean
#'   before scaling (neutral imputation). The vector is normalised internally
#'   so that \code{mean(weights) = 1}, meaning only the ratios between weights
#'   matter. Use [scale_weights()] to construct weights from field quality
#'   ranks, measurement errors, and prior RUP values. Default: uniform
#'   weights.
#' @param sigma_alpha_deg Estimated angular measurement error of slip
#'   directions in degrees. Used in Stage 4 (analytic uncertainty) to scale
#'   the perturbation covariance matrix. A value of 10 &deg; is a
#'   conservative default for well-measured slickenlines; increase to 20-30
#'   &deg; for less certain measurements. Default: \code{10}.
#' @param gamma_max Maximum sharpness parameter for the sense annealing
#'   schedule (Stage 3). Controls how strongly the final solution commits to
#'   the predicted slip sense. Higher values produce sharper sense
#'   discrimination; set to \code{0} to disable sense annealing entirely,
#'   making the inversion fully sense-agnostic in the style of Hansen (2013).
#'   Default: \code{10}.
#' @param n_anneal Number of annealing steps in the outer sense annealing loop
#'   (Stage 3). The sharpness parameter \code{gamma} increases linearly from
#'   \code{0} to \code{gamma_max} over \code{n_anneal} steps. More steps give
#'   a smoother transition between sense-agnostic and sense-committed
#'   behaviour. Default: \code{8}.
#' @param max_iter Maximum number of inner iterations per annealing step.
#'   Default: \code{50}.
#' @param tol_deg Convergence tolerance in angular stress distance (degrees).
#'   The inner loop terminates when the angular stress distance between
#'   successive iterates falls below this value. Because angular stress
#'   distance approximates the mean misfit angle (Yamaji & Sato 2006, Eq. 37),
#'   this tolerance has a direct physical interpretation. Default: \code{1e-4}.
#' @param run_stage4 Logical. If \code{TRUE}, compute the analytic uncertainty
#'   estimates via eigenvalue perturbation theory (Stage 4) and return them in
#'   the \code{unc} element of the result. Setting to \code{FALSE} skips this
#'   step and is useful for bootstrap resampling where many inversions are
#'   performed. Default: \code{TRUE}.
#' @param robust Logical. If \code{TRUE}, apply iteratively reweighted robust
#'   estimation using the kernel specified by \code{robust_kernel}. Faults
#'   with large angular misfits are progressively downweighted at each
#'   iteration, reducing the influence of outliers on the final tensor.
#'   Default: \code{TRUE}.
#' @param robust_kernel Character string specifying the robust weighting
#'   kernel. One of:
#'   \describe{
#'     \item{\code{"huber"}}{Huber kernel: unit weight below the threshold
#'       \code{robust_k_deg}, declining as \code{k/alpha} above it. Gradual
#'       downweighting; the recommended default for most datasets.}
#'     \item{\code{"tukey"}}{Tukey bisquare kernel: unit weight near zero
#'       misfit, declining smoothly to exactly zero at \code{robust_k_deg}.
#'       Faults beyond the threshold are completely excluded. Use when
#'       genuinely bad measurements are known to be present.}
#'     \item{\code{"andrews"}}{Andrews sine kernel: similar to Tukey but
#'       differentiable at the threshold. Slightly smoother rejection profile.}
#'   }
#'   Default: \code{"huber"}.
#' @param robust_k_deg Threshold angle in degrees for the robust kernel.
#'   Faults with angular misfit below this value receive full (or near-full)
#'   weight; faults above it are progressively downweighted or excluded
#'   depending on the chosen kernel. Should be set relative to the expected
#'   data noise level: \code{30}&deg; is appropriate for typical
#'   slickenline data, \code{20} &deg; for high-quality datasets, and \code{45} &deg; when
#'   significant scatter is expected. Default: \code{30}.
#' @param robust_mad_k Multiplier for the MAD-based outlier flagging applied
#'   after convergence. Faults whose angular misfit exceeds
#'   \code{median(alpha) + robust_mad_k * 1.4826 * MAD(alpha)} are reported
#'   in \code{outliers_mad}. This is a diagnostic flag only and does not
#'   affect the inversion result. Smaller values flag more faults; \code{2.5}
#'   corresponds roughly to the 99th percentile under a normal distribution.
#'   Default: \code{2.5}.
#' @param init_median Logical. If \code{TRUE} and \code{robust = TRUE},
#'   the initial estimate minimises the sum of the absolute values
#'   \eqn{|\epsilon'_i \cdot y|} (median-type estimate, by iteratively
#'   reweighted least squares) instead of the sum of their squares. This is more
#'   resistant to outliers than the eigenvector. Has no effect
#'   when \code{robust = FALSE}. Default: \code{TRUE}.
#'
#' @details
#' ## Algorithm stages
#'
#' *WISSI* proceeds through five sequential stages, each addressing a specific
#' limitation of the classical inversion methods.
#'
#' **Stage 1 — Initialisation.** Constructs the weighted moment matrix
#' \eqn{M_5 = \sum_i \omega_i \epsilon'_i \epsilon'^T_i} in the 5D deviator
#' subspace of the Yamaji-Sato sigma-space and returns its
#' smallest-eigenvalue eigenvector as the initial stress estimate. When
#' \code{robust = TRUE} and \code{init_median = TRUE}, the sum of absolute
#' values \eqn{\sum_i \omega_i |\epsilon'_i \cdot y|} is minimised instead,
#' providing a starting point that is resistant to erroneous fault data.
#'
#' **Stage 2 — Magnitude reweighting.** Translates the Angelier (1990) and
#' Mostafa (2005) upsilon (\eqn{\upsilon_i}) magnitude criterion into the
#' sigma-space eigenproblem by replacing the global \eqn{\lambda = \sqrt{3}/2}
#' with per-fault weights \eqn{\mu_i = |\tau_i| / \lambda_{\max}}.
#' Mechanically degenerate fault planes (those perpendicular to a principal stress
#' axis, which produce near-zero shear traction) are automatically
#' downweighted without requiring any explicit degeneracy test.
#' Convergence is measured by the angular stress distance \eqn{\Theta} between
#' successive iterates, which approximates the mean misfit angle
#' (Yamaji & Sato 2006, Eq. 37) and therefore has a direct physical
#' interpretation.
#'
#' **Stage 3 — Sense annealing.** Replaces the binary majority-vote sense
#' resolution of Yamaji & Sato (2006) with a continuous
#' \eqn{\tanh(\gamma \cdot \hat{\tau}_i \cdot \hat{s}_i)} weighting schedule.
#' At small \eqn{\gamma} (early annealing steps) the method is effectively
#' sense-agnostic, as in Hansen (2013), providing robustness when slip senses
#' are uncertain or partially incorrect. As \eqn{\gamma} increases toward
#' \code{gamma_max}, the method commits progressively to the predicted slip
#' sense, recovering the accuracy of Angelier (1990) for reliable data.
#' The weights use the absolute value of this term, so faults whose recorded
#' sense is opposite to the predicted one keep their weight. Their number is
#' reported in \code{n_flipped_sense}. The recorded senses only decide, by
#' majority, between a tensor and its opposite.
#'
#' **Stage 4 — Analytic uncertainty.** Propagates slip direction measurement
#' noise (\code{sigma_alpha_deg}) through the eigenproblem via first-order
#' perturbation theory, yielding a \eqn{5 \times 5} covariance matrix in
#' sigma-space and approximate standard errors of the orientation of
#' \eqn{\sigma_1} and of \eqn{\Phi}. This extends the
#' analytic covariance framework of Michael (1984) to the geometrically
#' correct curved space of the 5-sphere. The eigenvalue gap
#' \eqn{\lambda_2 - \lambda_1} of \eqn{M_5} serves as a condition number:
#' a small gap indicates that the solution is poorly separated from the next
#' eigenvector and that uncertainty estimates may be unreliable.
#'
#' **Stage 5 (polyphase) — Spectral clustering.** Available via
#' \code{\link{slip_inversion_wissi_polyphase}}. Represents each fault by the pole of its
#' solution great hypercircle on \eqn{S^5}, builds a Gaussian affinity matrix
#' using the angular stress distance \eqn{\Theta}, and applies normalised
#' spectral clustering with automatic phase count selection via the eigengap
#' heuristic. WISSI is then run independently on each identified phase.
#'
#' ## Robust estimation
#'
#' When \code{robust = TRUE}, an additional misfit-based weight
#' \eqn{w_i^{\text{rob}} = \kappa(\alpha_i)} is computed at each iteration
#' and multiplied into the combined weight \eqn{\tilde{\omega}_i = \omega_i
#' \cdot \mu_i \cdot |\phi_i| \cdot w_i^{\text{rob}}}, where \eqn{\alpha_i}
#' is the unsigned angular misfit between the predicted shear traction and the
#' observed slip direction, \eqn{\mu_i} is the magnitude weight from Stage 2,
#' and \eqn{\phi_i} is the sense confidence from Stage 3. The three available
#' kernels \eqn{\kappa} differ in tail behaviour: the Huber kernel applies a
#' gradual \eqn{k/\alpha} decay beyond the threshold and is the recommended
#' default; the Tukey bisquare kernel hard-zeros faults beyond the threshold
#' for aggressive rejection of confirmed bad measurements; the Andrews sine
#' kernel provides a smooth differentiable alternative to Tukey. After
#' convergence, faults are additionally screened using a
#' median-absolute-deviation (MAD) criterion that adapts automatically to the
#' noise level of the specific dataset, reported in \code{outliers_mad}. This
#' flag is purely diagnostic and does not alter the inversion result.
#'
#' @return The elements of [slip_inversion()] and:
#' \describe{
#'   \item{\code{y}}{6D unit y-vector on \eqn{S^5} representing the optimal
#'     stress tensor.}
#'   \item{\code{alpha_deg}}{Per-fault unsigned angular misfit in degrees
#'     (0-90), the standard line metric.}
#'   \item{\code{alpha_signed_deg}}{Per-fault signed angular misfit in degrees
#'     (0-180). Values above 90 indicate that the recorded slip sense is
#'     opposite to the predicted shear traction direction.}
#'   \item{\code{mean_alpha}}{Mean unsigned angular misfit across all faults
#'     (degrees).}
#'   \item{\code{median_alpha}}{Median unsigned angular misfit (degrees). More
#'     robust than the mean in the presence of outliers.}
#'   \item{\code{suspected_flipped}}{Integer vector of row indices where
#'     \code{alpha_signed_deg > 90}, flagging faults whose recorded slip sense
#'     may be incorrect.}
#'   \item{\code{outliers_mad}}{Integer vector of row indices flagged as
#'     outliers by the MAD criterion (only when \code{robust = TRUE}).}
#'   \item{\code{n_flipped_sense}}{Number of faults in \code{suspected_flipped}.}
#'   \item{\code{slips_corrected}}{`"Vec3"` object. Slip vectors, reversed for the
#'     faults in \code{suspected_flipped}.}
#'   \item{\code{mu}}{Per-fault magnitude weights \eqn{\mu_i} from Stage 2.}
#'   \item{\code{phi_sense}}{Per-fault \eqn{\tanh} sense confidence values
#'     from Stage 3. Positive values indicate consistent sense; negative
#'     values indicate the opposite sense.}
#'   \item{\code{w_robust}}{Per-fault robust kernel weights \eqn{w_i^{\text{rob}}}
#'     from the final iteration (only when \code{robust = TRUE}).}
#'   \item{\code{wt_combined}}{Per-fault combined weights
#'     \eqn{\tilde{\omega}_i} used in the final M5 matrix.}
#'   \item{\code{eigenvalue_gap}}{Difference \eqn{\lambda_2 - \lambda_1} of
#'     the final \eqn{M_5} matrix. Larger values indicate a better-conditioned
#'     solution.}
#'   \item{\code{M5_eigvals}}{All five eigenvalues of the final \eqn{M_5}
#'     matrix in decreasing order.}
#'   \item{\code{unc}}{List of analytic uncertainty estimates from Stage 4
#'     (only when \code{run_stage4 = TRUE}), containing \code{Cov5},
#'     \code{Cov_y6}, \code{eigval_gap}, \code{cov_eigvals},
#'     \code{sigma1_unc_deg} (standard error of the \eqn{\sigma_1} direction
#'     where it is largest, in degrees), and \code{Phi_unc} (standard error of
#'     \eqn{\Phi}).}
#'   \item{\code{n_iter_total}}{Total number of inner iterations performed
#'     across all annealing steps.}
#' }
#'
#'
#' @references
#'   Angelier, J. (1990). Inversion of field data in fault tectonics to obtain
#'   the regional stress. III. A new rapid direct inversion method by
#'   analytical means. \emph{Geophys. J. Int.}, 103, 363-376.
#'
#'   Hansen, J. A. (2013). Direct inversion of stress, strain or strain rate
#'   including vorticity: A linear method of homogenous fault-slip data inversion
#'   independent of adopted hypothesis. \emph{J. Struct. Geol.}, 51, 3-13.
#'   \doi{10.1016/j.jsg.2013.03.014}
#'
#'   Michael, A.J. (1984). Determination of stress from slip data: faults and
#'   folds. \emph{J. Geophys. Res.}, 89, 11517-11526.
#'
#'   Mostafa, M. E. (2005). Iterative direct inversion: An exact complementary
#'   solution for inverting fault-slip data to obtain palaeostresses.
#'   \emph{Computers & Geosciences}, 31(8), 1059-1070.
#'   \doi{10.1016/j.cageo.2005.02.012}
#'
#'   Pascal, C. (2022). \emph{Paleostress Inversion Techniques}. Elsevier.
#'
#'   Yamaji, A. & Sato, K. (2006). Distances for the solutions of stress
#'   tensor inversion in relation to misfit angles that accompany the
#'   solutions. \emph{Geophys. J. Int.}, 167, 933-942.
#'
#'   Stephan (in prep)
#'
#' @name slip_inversion_wissi
#'
#' @family stress-inversion
#' @family wissi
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
#'   points(res$principal_axes, col = 1:3, pch = 16, cex = 1.5)
#'   text(res$principal_axes,
#'     label = rownames(res$principal_axes),
#'     col = 1:3, adj = -.25
#'   )
#'   legend("topleft", col = 2:4, legend = rownames(res$principal_axes), pch = 16)
#'   title(sub = bquote(Phi == .(phi_val) ~ "|" ~ bar("RUP") == .(rup_val) * "%"))
#' }))
NULL

# WISSI on plain matrices of unit poles and slip vectors
#' @noRd
wissi <- function(normals,
                  slips,
                  weights = NULL,
                  sigma_alpha_deg = 10,
                  gamma_max = 10,
                  n_anneal = 8L,
                  max_iter = 50L,
                  tol_deg = 1e-4,
                  run_stage4 = TRUE,
                  robust = TRUE,
                  robust_kernel = c("huber", "tukey", "andrews"),
                  robust_k_deg = 30,
                  robust_mad_k = 2.5,
                  init_median = TRUE) {
  robust_kernel <- match.arg(robust_kernel)
  if (nrow(normals) < 4L) stop("At least 4 fault slip measurements are required.")
  N <- nrow(normals)
  wt <- .check_weights(weights, N)
  lambda_max <- sqrt(3) / 2
  
  # Magnitude and cosine of the misfit of the shear traction on each plane
  shear <- function(y) {
    tau <- .shear_traction(.y6_to_sigma(y), normals)
    mag <- sqrt(rowSums(tau^2))
    work <- rowSums(tau * slips)
    cosine <- ifelse(mag < 1e-12, 0, pmax(-1, pmin(1, work / mag)))
    list(mag = mag, work = work, cosine = cosine)
  }
  
  # --- Stage 1: initialisation ---
  y <- if (robust && init_median) {
    .wissi_init_median(normals, slips, wt)
  } else {
    yamaji_sato(normals, slips, wt)
  }
  
  # --- Stages 2 + 3: magnitude, sense, and robust reweighting ---
  w_rob <- rep(1, N)
  n_iter <- 0L
  for (gamma in gamma_max * seq_len(n_anneal) / n_anneal) {
    for (iter in seq_len(max_iter)) {
      tau <- shear(y)
      mu <- pmax(1e-4, tau$mag / lambda_max)
      phi <- tanh(gamma * tau$work)
      if (robust) w_rob <- .w_robust(acosd(abs(tau$cosine)), robust_kernel, robust_k_deg)
      w_all <- wt * mu * pmax(abs(phi), 0.01) * w_rob
      
      # The recorded senses decide between y and -y
      y_new <- yamaji_sato(normals, slips, w_all)
      delta <- angular_stress_distance(y, y_new)
      n_iter <- n_iter + 1L
      y <- y_new
      if (delta < tol_deg) break
    }
  }
  
  # --- Results ---
  tau <- shear(y)
  flipped <- tau$work < 0
  alpha <- acosd(abs(tau$cosine))
  eigvals <- eigen(base::crossprod(.eps5(normals, slips) * sqrt(w_all)), symmetric = TRUE)$values
  
  list(
    sigma = .y6_to_sigma(y),
    y = y,
    alpha_deg = alpha,
    alpha_signed_deg = acosd(tau$cosine),
    mean_alpha = mean(alpha),
    median_alpha = stats::median(alpha),
    suspected_flipped = which(flipped),
    outliers_mad = if (robust) which(.flag_outliers_mad(alpha, k = robust_mad_k)) else integer(),
    n_flipped_sense = sum(flipped),
    slips_corrected = as.Vec3(slips * ifelse(flipped, -1, 1)),
    mu = mu,
    phi_sense = phi,
    w_robust = w_rob,
    wt_combined = w_all,
    eigenvalue_gap = eigvals[4L] - eigvals[5L],
    M5_eigvals = eigvals,
    unc = if (run_stage4) .wissi_uncertainty(normals, slips, w_all, sigma_alpha_deg),
    n_iter_total = n_iter
  )
}

#' @rdname slip_inversion_wissi
#' @export
slip_inversion_wissi <- function(x, weights = NULL,
                                 sigma_alpha_deg = 10,
                                 gamma_max = 10,
                                 n_anneal = 8L,
                                 max_iter = 50L,
                                 tol_deg = 1e-4,
                                 run_stage4 = TRUE,
                                 robust = TRUE,
                                 robust_kernel = c("huber", "tukey", "andrews"),
                                 robust_k_deg = 30,
                                 robust_mad_k = 2.5,
                                 init_median = TRUE) {
  v <- .fault_vectors(x)
  res <- wissi(v$n, v$s,
               weights = weights, sigma_alpha_deg = sigma_alpha_deg,
               gamma_max = gamma_max, n_anneal = n_anneal, max_iter = max_iter,
               tol_deg = tol_deg, run_stage4 = run_stage4,
               robust = robust, robust_kernel = robust_kernel, robust_k_deg = robust_k_deg,
               robust_mad_k = robust_mad_k, init_median = init_median
  )
  append(.inversion_result(res$sigma, x, method = "wissi"), res[names(res) != "sigma"])
}


# POLYPHASE --------------------------------------------------------------------

#' Polyphase Stress Inversion via Spectral Clustering on \eqn{S^5} (Stage 5).
#'
#' Identifies `k` stress phases automatically using the *eigengap heuristic*,
#' then runs `slip_inversion_wissi()` on each phase subset.
#'
#' @inheritParams slip_inversion_wissi
#' @param k_max       Maximum number of phases to consider. Default `4`.
#' @param sigma_K_deg Affinity bandwidth in degrees of angular stress
#'                    distance. Faults within this distance are considered
#'                    similar. Default `30.` Increase to merge nearby phases,
#'                    decrease to split them.
#' @param seed        Optional RNG seed for k-means reproducibility.
#' @param ...         Additional arguments passed to `slip_inversion_wissi()` for each phase.
#'
#' @return A named list with: \describe{
#'   \item{`assignment`}{integer vector of length N (phase label 1..k per fault)}
#'   \item{`k_opt`}{number of phases identified}
#'   \item{`gaps`}{Laplacian eigenvalue gaps (*eigengap* criterion)}
#'   \item{`phase_results`}{list of `k` `slip_inversion_wissi()` results, one per phase}
#'   \item{`D_mat`}{N x N pairwise ASD matrix between fault poles (degrees)}
#'   }
#'
#' @family wissi
#'
#' @export
#'
#' @examples
#' res <- slip_inversion_wissi_polyphase(angelier1990$KAM, sigma_K_deg = 15)
#'
#' # check amount of clusters detected
#' res$k_opt
#'
#'
#' # plot the results in lambert projection:
#' cols <- assign_col_d(seq_len(res$k_opt)) #'
#' par(mfrow = c(1, 2))
#'
#' stereoplot()
#' angelier(angelier1990$KAM, col = assign_col_d(res$assignment))
#' legend("topleft", title = "Phases", fill = cols, legend = 1:3)
#'
#'
#' stereoplot()
#' angelier(angelier1990$KAM, col = "grey")
#' for (k in seq_len(res$k_opt)) {
#'   res_k <- res$phase_results[[k]]
#'   points(res_k$principal_axes, col = cols[k], pch = 16:18, cex = 2)
#' }
#' legend("topright",
#'   title = "Principal axes", pch = 16:18, col = "black",
#'   legend = c("S1", "S2", "S3")
#' )
#'
#' dev.off()
slip_inversion_wissi_polyphase <- function(x,
                                           weights = NULL,
                                           k_max = 4L,
                                           sigma_K_deg = 30,
                                           seed = NULL, ...) {
  if (!is.null(seed)) set.seed(seed)
  v <- .fault_vectors(x)
  N <- nrow(x)
  wt <- .check_weights(weights, N)
  
  # Angles between the poles of the solution great hypercircles (axes in 5D)
  poles <- .eps5(v$n, v$s)
  poles <- poles / sqrt(rowSums(poles^2))
  D_mat <- rad2deg(acos(pmin(abs(tcrossprod(poles)), 1)))
  diag(D_mat) <- 0
  
  # Normalised symmetric Laplacian of the Gaussian affinity matrix
  K <- exp(-D_mat^2 / (2 * sigma_K_deg^2))
  d <- 1 / sqrt(rowSums(K))
  eig <- eigen(diag(N) - d * K * rep(d, each = N), symmetric = TRUE)
  
  # Number of phases: largest gap between the smallest eigenvalues
  gaps <- diff(rev(eig$values)[seq_len(min(k_max + 1L, N))])
  k_opt <- which.max(gaps)
  
  # k-means clustering in the spectral embedding
  U <- eig$vectors[, (N - k_opt + 1L):N, drop = FALSE]
  U <- U / pmax(sqrt(rowSums(U^2)), 1e-10)
  assignment <- stats::kmeans(U, centers = k_opt, nstart = 25L, iter.max = 200L)$cluster
  
  phase_results <- lapply(seq_len(k_opt), function(k) {
    i <- which(assignment == k)
    if (length(i) < 4L) {
      return(list(error = "fewer than 4 faults in phase"))
    }
    slip_inversion_wissi(x[i, ], weights = wt[i], ...)
  })
  
  list(
    assignment = assignment,
    k_opt = k_opt,
    gaps = gaps,
    phase_results = phase_results,
    D_mat = D_mat
  )
}


# BOOTSTRAP UNCERTAINTY   ------------------------------------------------------


#' Bootstrap Uncertainty for a WISSI Result.
#'
#' Yields `n_iter` stress tensors from resampled datasets. The dispersion
#' Theta-bar on \eqn{S^5} approximates the data noise level (Eq. 37: Theta ~ d-bar).
#'
#' @inheritParams slip_inversion_yamaji_sato_boot
#' @param n_iter     Number of bootstrap replicates. Default `500`.
#' @param seed  Optional RNG seed.
#' @param ...   Additional arguments passed to [slip_inversion_wissi()].
#'
#' @family wissi
#' @export
#'
#' @return A named list with:
#' \describe{
#'   \item{`optimal`}{[slip_inversion_wissi()] result for the full dataset}
#'   \item{`thetas`}{length-`n_iter` vector of angular stress distances from optimal}
#'   \item{`dispersion`}{mean Theta (approximates noise level p of data)}
#'   \item{`sd`}{standard deviation of Theta values}
#'   \item{`D_bar`}{mean Orife-Lisle distance from optimal}
#'   \item{`DM_bar`}{mean Michael distance from optimal}
#'   }
#'
#' @examples
#' res <- slip_inversion_wissi_boot(angelier1990$AVB, n_iter = 4)
#'
#' stereoplot()
#' angelier(angelier1990$AVB, col = "grey")
#' lines(res$optimal$principal_axes, res$sd, col = 2:4)
#' points(res$optimal$principal_axes, pch = 16:18, cex = 2, col = 2:4)
#' text(res$optimal$principal_axes,
#'   label = rownames(res$optimal$principal_axes), col = 2:4, adj = -.25
#' )
slip_inversion_wissi_boot <- function(x, n_iter = 500L, seed = NULL, weights = NULL, ...) {
  if (!is.null(seed)) set.seed(seed)
  v <- .fault_vectors(x)
  wt <- .check_weights(weights, nrow(x))
  best <- slip_inversion_wissi(x, weights = wt, ...)
  
  args <- list(...)
  args$run_stage4 <- FALSE
  y <- .boot_inversion(nrow(x), n_iter, function(i) {
    do.call(wissi, c(list(v$n[i, ], v$s[i, ], wt[i]), args))$y
  })
  
  d <- .stress_dispersion(best$y, y)
  names(d)[1] <- "thetas"
  c(list(optimal = best), d)
}
