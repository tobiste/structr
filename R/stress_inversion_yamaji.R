# Fault slip inversion: Yamaji and Sato (2006) method
#
# Reference: Yamaji, A. and Sato, K. (2006). Distances for the solutions of
#   stress tensor inversion in relation to misfit angles that accompany the
#   solutions. Geophys. J. Int., 167, 933-942. doi:10.1111/j.1365-246X.2006.03188.x
#
# Theory summary
# ---
# A reduced stress tensor is represented as a unit 5-vector x on the 5-sphere
# S^5, embedded in the 6D space of symmetric tensors via the y-vector (Eq. 6):
#
#   y = (1/sqrt(2)) * (s11, s22, s33, sqrt(2)*s23, sqrt(2)*s31, sqrt(2)*s12)
#
# with normalisation constraints (Eqs. 11-12):
#   sigmaI  = s11 + s22 + s33 = 0          (deviator)
#   sigmaII = (s11^2+s22^2+s33^2)/2
#             + s23^2+s31^2+s12^2 = 1      (unit norm)
#
# These constraints confine y to the intersection of a hyperplane and the
# 6-sphere, which defines the 5-sphere S^5.
#
# For each fault datum {n, slip}, define the 6-vector eps' (Eq. 8, derived
# from Eq. 4) such that the Wallace-Bott condition becomes:
#
#   eps'_i . y = 0    (shear stress perpendicular to b_i = n_i x slip_i)
#
# The optimal y minimises sum_i (eps'_i . y)^2, i.e. the smallest-eigenvalue
# eigenvector of M = sum_i eps'_i (x) eps'_i.
#
# The computation is carried out in the 5D deviator subspace via an explicit
# orthonormal basis B (6x5), constructed as the complement of the deviator
# null direction h = (1,1,1,0,0,0)/sqrt(3), to avoid degeneracy in the 6x6
# projected matrix.
#
# The sense condition (Eq. 5 / Eq. 10) selects between the two antipodal
# solutions via a majority vote on tau_i . slip_i > 0 (positive work).
#
# Distance metrics (Section 3-4)
# ---
# Angular stress distance Theta (Eq. 19): great-circle distance on S^5,
#   Theta = arccos(y1 . y2), range [0, 180] deg.
#
# Orife-Lisle distance D (Eq. 26): Euclidean chord on S^5,
#   D = 2*sin(Theta/2), range [0, 2].
#
# Michael distance DM (Eq. 34): DM = 1 - cos(Theta), range [0, 2].
#
# Relationship to misfit angles (Eq. 37): d-bar approx Theta, where d-bar is
# the mean angular misfit between predicted and observed slip directions.


# Internal helpers

# 6D y-vector from a 3x3 stress tensor (Eq. 6)
.sigma_to_y6 <- function(sigma) {
  c(
    sigma[1, 1], sigma[2, 2], sigma[3, 3],
    sqrt(2) * sigma[2, 3], sqrt(2) * sigma[3, 1], sqrt(2) * sigma[1, 2]
  ) / sqrt(2)
}

# 3x3 stress tensor from a 6D y-vector (inverse of Eq. 6)
.y6_to_sigma <- function(y) {
  sv <- y * sqrt(2)
  sigma <- matrix(0, 3, 3)
  diag(sigma) <- sv[1:3]
  sigma[2, 3] <- sigma[3, 2] <- sv[4] / sqrt(2)
  sigma[3, 1] <- sigma[1, 3] <- sv[5] / sqrt(2)
  sigma[1, 2] <- sigma[2, 1] <- sv[6] / sqrt(2)
  sigma
}

# 5D datum vectors for the Wallace-Bott constraint (Eq. 8), as rows. For each
# fault, eps' . y is the shear stress along b = n x slip, which must be 0.
.eps5 <- function(normals, slips) {
  b <- .cross_rows(normals, slips)
  n <- normals
  cbind(
    sqrt(2) * b * n,
    b[, 2] * n[, 3] + b[, 3] * n[, 2],
    b[, 1] * n[, 3] + b[, 3] * n[, 1],
    b[, 1] * n[, 2] + b[, 2] * n[, 1]
  ) %*% .B
}

# Sense resolution: choose y or -y such that tau_i . slip_i > 0 for the majority
.resolve_sense <- function(y, normals, slips) {
  y * .sense_sign(.y6_to_sigma(y), normals, slips)
}

yamaji_sato <- function(normals, slips, wt = rep(1, nrow(normals))) {
  # minimizes sum(wt * (eps' . y)^2) for unit y in the 5D deviator subspace
  M5 <- base::crossprod(.eps5(normals, slips) * sqrt(wt))
  y <- drop(.B %*% eigen(M5, symmetric = TRUE)$vectors[, 5L])
  .resolve_sense(y, normals, slips)
}


# Orthonormal basis B for the 5D deviator subspace (complement of h)
# h = (1,1,1,0,0,0)/sqrt(3) is the deviator null direction (Eq. 15)
# B is a 6x5 matrix; computed once at load time
.make_basis_B <- function() {
  h <- c(1, 1, 1, 0, 0, 0) / sqrt(3)
  Q_full <- qr.Q(qr(cbind(h, diag(6)))) # 6x6 orthonormal, first col = h
  Q_full[, 2:6] # 6x5 complement basis
}
.B <- .make_basis_B()


#' Direct inversion For Fault slip in  \eqn{S^5}
#'
#' Stress tensor inversion via the Yamaji and Sato (2006) eigenvector method.
#'
#' @param x object of class `"Pair"` or `"Fault"` with at least 4 rows.
#' @inheritParams slip_inversion_angelier
#'
#' @references
#' Yamaji, A., & Sato, K. (2006). Distances for the solutions of stress tensor
#' inversion in relation to misfit angles that accompany the solutions.
#' Geophysical Journal International, 167(2), 933–942.
#' \doi{10.1111/j.1365-246X.2006.03188.x}
#'
#' @returns Same output as [slip_inversion()] plus
#' \describe{
#' \item{`y`}{6D unit y-vector on \eqn{S^5} representing the tensor}
#' }
#' 
#' @details
#' A reduced stress tensor is represented as a unit 5-vector \eqn{x} on the 5-sphere
#' \eqn{S^5}, embedded in the 6D space of symmetric tensors via the \eqn{y}-vector (Eq. 6):
#'
#'   \deqn{y = (1/\sqrt{2}) \times (s_{11}, s_{22}, s_{33}, \sqrt{2} \times s_{23}, \sqrt{2} \times s_{31}, \sqrt{2} \times s_{12})}
#'
#' with normalisation constraints (Eqs. 11-12):
#' 
#'   \eqn{\sigma_I  = s_{11} + s_{22} + s_{33} = 0}          (deviator)
#'   
#'   \eqn{\sigma_{II} = (s_{11}^2+s_{22}^2+s_{33}^2)/2
#'             + s_{23}^2+s_{31}^2+s_{12}^2 = 1}      (unit norm)
#'
#' These constraints confine \eqn{y} to the intersection of a hyperplane and the
#' 6-sphere, which defines the 5-sphere \eqn{S^5}.
#'
#' For each fault datum \eqn{\{n, \text{slip}\}}, define the 6-vector \eqn{\epsilon'} (Eq. 8, derived
#' from Eq. 4) such that the Wallace-Bott condition becomes:
#'
#'   \eqn{\epsilon'_i \cdot y = 0}    (shear stress perpendicular to \eqn{b_i = n_i \times \text{slip}_i})
#'
#' The optimal \eqn{y} minimises \eqn{\sum_i (\epsilon'_i \cdot y)^2}, i.e. the smallest-eigenvalue
#' eigenvector of \eqn{M = \sum_i \epsilon'_i \otimes \epsilon'_i}.
#'
#' The computation is carried out in the 5D deviator subspace via an explicit
#' orthonormal basis \eqn{B} (\eqn{6 \times 5}), constructed as the complement of the deviator
#' null direction \eqn{h = (1,1,1,0,0,0)/\sqrt{3}}, to avoid degeneracy in the \eqn{6\times 6}
#' projected matrix.
#'
#' The sense condition (Eq. 5 / Eq. 10) selects between the two antipodal
#' solutions via a majority vote on \eqn{\tau_i \cdot \text{slip}_i > 0} (positive work).
#'
#' ## Distance metrics
#' 
#' *Angular stress distance* \eqn{\Theta} (Eq. 19): great-circle distance on \eqn{S^5},
#'   \eqn{\Theta = \arccos(y_1 \cdot y_2)}, range \eqn{[0, 180]} deg.
#'
#' *Orife-Lisle distance* \eqn{D} (Eq. 26): Euclidean chord on \eqn{S^5},
#'   \eqn{D = 2 \sin(\Theta/2)}, range \eqn{[0, 2]}.
#'
#' *Michael distance* \eqn{D_M} (Eq. 34): \eqn{D_M = 1 - \cos(\Theta)}, range \eqn{[0, 2]}.
#'
#' Relationship to misfit angles (Eq. 37): \eqn{\bar{d}} approx \eqn{\Theta}, where \eqn{\bar{d}} is
#' the mean angular misfit between predicted and observed slip directions.
#' 
#' 
#' @export
#'
#' @family stress-inversion
#' @family yamaji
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
#'   res <- slip_inversion_yamaji_sato(x)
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
slip_inversion_yamaji_sato <- function(x, weights = NULL, flip = FALSE) {
  v <- .fault_vectors(x)
  y <- yamaji_sato(v$n, v$s, .check_weights(weights, nrow(x)))
  if (flip) y <- -y
  
  .inversion_result(.y6_to_sigma(y), x, method = "yamaji", y = y, flip = flip)
}

# Angular stress distance Theta (Eq. 19) in degrees: great-circle distance on S^5.
# Range [0, 180]: opposite tensors predict the opposite slip on every fault.
angular_stress_distance <- function(y1, y2) {
  acosd(pmax(-1, pmin(1, sum(y1 * y2))))
}


# Distance metrics (Section 3-4 of Yamaji and Sato 2006)
# All functions accept 6D y-vectors as returned by yamaji_sato().


#' Uncertainties of direct stress inversion after Yamaji and Sato (2006)
#'
#' Bootstrap resampling to evaluate solution precision (Section 6).
#' Yields B stress tensors from resampled datasets. The dispersion of these
#' tensors on \eqn{S^5} approximates the noise level of the data (Eq. 37).
#'
#' @inheritParams slip_inversion_yamaji_sato
#' @inheritParams slip_inversion_michael
#'
#' @returns List identical to [slip_inversion_michael()] and additional list entries:
#' \describe{
#' \item{`theta`}{length-B vector of angular stress distances from optimal}
#' \item{`dispersion`}{ mean angular stress distance (Theta-bar); approximates
#' the noise level p of the data (Fig. 8 of paper)}
#' \item{`sd`}{standard deviation of Theta values}
#' \item{`D_bar`}{mean Orife-Lisle distance from optimal}
#' \item{`DM_bar`}{mean Michael distance from optimal}
#' }
#'
#' @export
#'
#' @family yamaji
#'
#' @examples
#' set.seed(20250411)
#'
#' # Use Angelier examples:
#' nx <- length(angelier1990)
#' par(mfrow = c(2, length(angelier1990) / 2))
#'
#' invisible(lapply(seq_len(nx), function(i) {
#'   # inversion
#'   x <- angelier1990[[i]]
#'   res <- slip_inversion_yamaji_sato_boot(x, n_iter = 100, res = 100)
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
slip_inversion_yamaji_sato_boot <- function(x, weights = NULL,
                                            n_iter = 100L,
                                            conf.level = 0.95, flip = FALSE, ...) {
  best <- slip_inversion_yamaji_sato(x, weights, flip = flip)
  if (n_iter == 0) {
    return(best)
  }
  
  v <- .fault_vectors(x)
  wt <- .check_weights(weights, nrow(x))
  tsign <- if (flip) -1 else 1
  y <- .boot_inversion(nrow(x), n_iter, function(i) {
    tsign * yamaji_sato(v$n[i, ], v$s[i, ], wt[i])
  })
  
  append(
    append(best, .inversion_ci(best, lapply(y, .y6_to_sigma), conf.level, ...)),
    .stress_dispersion(best$y, y)
  )
}

# Distances of the bootstrapped y-vectors from the best fit
.stress_dispersion <- function(y0, y) {
  theta <- vapply(y, angular_stress_distance, numeric(1L), y2 = y0)
  list(
    theta = theta,
    dispersion = mean(theta),
    sd = stats::sd(theta),
    D_bar = mean(2 * sin(deg2rad(theta) / 2)),
    DM_bar = mean(1 - cos(deg2rad(theta)))
  )
}


