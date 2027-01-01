#' 9D Direct Inversion for Fault Slip Including Vorticity
#'
#' Direct inversion of stress, strain or strain rate including vorticity using
#' 9D parameter space using the method by Hansen (2013). It can be applied
#' regardless whether the dynamic or the kinematic hypothesis is adopted;
#' it can handle datasets representing two to seven degrees of freedom; and it
#' is not dependent on the correct assessment of slip sense. The recorded senses
#' only decide, by majority, between the result and its opposite (\eqn{\sigma_1} and \eqn{\sigma_3} swapped).
#' For `"Pair"` objects, the slips are taken as hanging wall down (normal faulting). Use `flip = TRUE`
#' if they are reverse faults.
#' If no vorticity is involved, the inversion can be done by using a 6-dimensional
#' parameter space only (`type = '6d'`).
#'
#' @param x object of class `"Pair"` or `"Fault"` with at least 7 rows.
#' @param flip logical. Flip if you want to have the negative stress tensor, i.e.
#' sigma 1 and 3 will be flipped.
#' @param type character. Inversion method, either `"9d"` (the default) for using the
#' 9-dimensional or `"6d"` for the 6-dimensional parameter space.
#'
#' @returns list. See [slip_inversion()] for output description.
#' If `type = '9d'`, the misfits refer to the slip predicted by the full (asymmetric) tensor `Ti`, and additional outputs are
#' the second moment tensor `M`, the inverted slip tensor `Ti`, and its antisymmetrial part `Ta`,
#' the vorticity axis (`"vorticity_axis"`, a `Vec3` object) and the magnitude of
#' vorticity (`"vorticity_mag"`, a numeric).
#'
#' @details
#' ## Pole to the M-plane
#' \deqn{\mathbf{b} = \mathbf{n} \times \mathbf{v}}
#' where \eqn{\mathbf{n}} is the downward unit normal to the fault plane and \eqn{\mathbf{v}}
#'  is the unit slip vector.
#'
#' ## 9D f-poles
#' \deqn{\mathbf{f}_{nr} = \left[ b_1 n_1, b_1 n_2, b_1 n_3, b_2 n_1, b_2 n_2, b_2 n_3, b_3 n_1, b_3 n_2, b_3 n_3\right]}
#' \deqn{\hat{\mathbf{f}} = \frac{\mathbf{f}_{nr}}{|\mathbf{f}_{nr}|}}
#'
#' ## Second moment tensor
#' \deqn{\hat{M} = \sum_{r = 1}^{N} \hat{\mathbf{f}}  \otimes \hat{\mathbf{f}} }
#'
#' ## Inverted slip tensor
#' The 9D stress vector \eqn{\hat{s}} is the eigenvector of \eqn{\hat{M}}
#' corresponding to the second-lowest eigenvalue, reshaped into the asymmetric
#' inverted slip tensor:
#'
#' \deqn{\hat{\dot{T}} = \begin{pmatrix}
#'    \hat{s}_1 & \hat{s}_2 & \hat{s}_3 \\
#'    \hat{s}_4 & \hat{s}_5 & \hat{s}_6 \\
#'    \hat{s}_7 & \hat{s}_8 & \hat{s}_9 \\
#' \end{pmatrix}
#'  }
#'
#' ## Symmetric and antisymmetric decomposition
#' \deqn{\hat{\dot{T}}_S = \frac{\hat{\dot{T}} + \hat{\dot{T}}^{\top}}{2} }
#'
#' \deqn{\hat{\dot{T}}_A = \frac{\hat{\dot{T}} - \hat{\dot{T}}^{\top}}{2} }
#'
#' ## Principal axes and shape ratio
#'
#' Eigen-decompose \eqn{\hat{\dot{T}}_S}, sort eigenvalues descending \eqn{\lambda_1 \geq \lambda_2 \geq \lambda_3}.
#' The eigenvectors give the principal stress axes \eqn{\mathbf{s}_1}, \eqn{\mathbf{s}_2}, \eqn{\mathbf{s}_3}.
#' The shape ratio is:
#'
#' \deqn{\phi = \frac{\lambda_2 - \lambda_3}{\lambda_1 - \lambda_3}}
#'
#' ## Reduced symmetric tensor
#'
#' \deqn{\mathbf{T}_2 = \mathbf{V}
#' \begin{pmatrix}
#'    1 & 0 & 0 \\
#'    0 & \phi & 0 \\
#'    0 & 0 & 0
#' \end{pmatrix}
#' \mathbf{V}^{\top}
#' }
#'  where \eqn{\mathbf{V} = \left[\mathbf{s}_1\ \mathbf{s}_2\ \mathbf{s}_3\right]} has the
#'  eigenvectors as columns.
#'
#'  ## Normalise the antisymmetric part
#'
#'  The antisymmetric part is scaled like the symmetric part:
#'  \deqn{\hat{T}_A = \frac{\hat{\dot{T}}_A}{\lambda_1 - \lambda_3} }
#'
#'  ## Vorticity axis and magnitude
#'
#'  The axial vector \eqn{\hat{T}_A} is
#'  \deqn{\overrightarrow{\omega} = \begin{pmatrix}
#'    \hat{T}_{A,32} \\
#'    \hat{T}_{A,13} \\
#'    \hat{T}_{A,21}
#'  \end{pmatrix}
#'  }
#'
#'  The unit vorticity axis in geographic coordinates:
#'  \deqn{\mathbf{u}_{xyz} = \frac{\overrightarrow{\omega}}{| \overrightarrow{\omega} |}}
#'
#'  The vorticity magnitude:
#'  \deqn{|\omega| = 2 | \overrightarrow{\omega} |}
#'  It is returned with a negative sign.
#'
#' @references
#' Hansen, J. A. (2013). Direct inversion of stress, strain or strain rate
#' including vorticity: A linear method of homogenous fault-slip data inversion
#' independent of adopted hypothesis. Journal of Structural Geology, 51, 3–13.
#' \doi{10.1016/j.jsg.2013.03.014}
#'
#' @export
#'
#' @family stress-inversion
#' @family hansen
#' @seealso [vorticity_hansen()]
#'
#' @examples
#' # Osmundsen et al. 2010 dataset
#' ## 9D solution
#' res <- slip_inversion_hansen(osmundsen2010)
#'
#' phi_val <- round(res$stress_shape$phi, 2)
#' rup_val <- round(res$misfit$rup_mean, 2)
#' w_val <- round(res$vorticity_mag, 2)
#'
#' stereoplot(title = "9D: Lofoten / Northern Norway\n(Osmundsen et al. 2010)", guides = FALSE)
#' stereo_shmax(res$SHmax)
#' points(Plane(osmundsen2010), col = assign_col(res$misfit$rup), pch = 0, cex = 0.5)
#' points(Line(osmundsen2010), col = assign_col(res$misfit$rup), pch = 16, cex = 0.5)
#' points(res$principal_axes, col = 2:4, pch = 16, cex = 2)
#' text(res$principal_axes, labels = rownames(res$principal_axes), col = 2:4, adj = -.5)
#' points(res$vorticity_axis, col = 5, pch = 17, cex = 2)
#' text(res$vorticity_axis, labels = bquote(omega), col = 5, adj = -.5)
#'
#' title(sub = bquote(Phi == .(phi_val) ~ "|" ~ bar("RUP") == .(rup_val) * "%" ~
#'   "|" ~ omega == .(w_val)))
#'
#' ## 6D inversion
#' res6 <- slip_inversion_hansen(osmundsen2010, type = "6d")
#'
#' phi6_val <- round(res6$stress_shape$phi, 2)
#' rup6_val <- round(res6$misfit$rup_mean, 2)
#'
#' stereoplot(title = "6D: Lofoten / Northern Norway\n(Osmundsen et al. 2010)", guides = FALSE)
#' stereo_shmax(res6$SHmax)
#' points(Plane(osmundsen2010), col = assign_col(res6$misfit$rup), pch = 0, cex = 0.5)
#' points(Line(osmundsen2010), col = assign_col(res6$misfit$rup), pch = 16, cex = 0.5)
#' points(res6$principal_axes, col = 2:4, pch = 16, cex = 2)
#' text(res6$principal_axes, labels = rownames(res6$principal_axes), col = 2:4, adj = -.5)
#'
#' title(sub = bquote(Phi == .(phi6_val) ~ "|" ~ bar("RUP") == .(rup6_val) * "%"))
#'
#' # Angelier 1990 dataset
#' nx <- length(angelier1990)
#' par(mfrow = c(nx / 2, nx / 2))
#'
#' invisible(lapply(seq_len(nx), function(i) {
#'   # inversion
#'   x <- angelier1990[[i]]
#'   res <- slip_inversion_hansen(x, type = "6d")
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
slip_inversion_hansen <- function(x, flip = FALSE, type = c("9d", "6d")) {
  type <- match.arg(type)
  v <- .fault_vectors(x, min_n = 2L, need_sense = FALSE)
  if (nrow(x) < 7L) {
    warning("Fewer than 7 fault-slip measurements: solution may be underdetermined.")
  }
  
  fit <- .hansen(v$n, v$s, type)
  Ti <- if (flip) -fit$Ti else fit$Ti
  sigma <- (Ti + t(Ti)) / 2
  method <- paste0("hansen (", type, ")")
  
  if (type == "6d") {
    return(.inversion_result(sigma, x, method = method, M = fit$M, flip = flip))
  }
  
  w <- .hansen_vorticity(Ti)
  .inversion_result(sigma, x,
                    method = method,
                    vorticity_mag = -2 * sqrt(sum(w^2)),
                    vorticity_axis = as.Vec3(matrix(w, 1L)),
                    M = fit$M,
                    Ti = Ti,
                    Ta = (Ti - t(Ti)) / 2,
                    slip_tensor = Ti,
                    flip = flip
  )
}

# Second moment tensor M (Eq. 21) and inverted slip tensor Ti (Eqs. 16, 20)
.hansen <- function(n, s, type) {
  b <- .cross_rows(n, s) # poles to the M-planes
  
  f <- if (type == "9d") { # Eq. 19
    cbind(b[, 1] * n, b[, 2] * n, b[, 3] * n)
  } else { # Eq. 15
    cbind(
      b * n,
      b[, 1] * n[, 2] + b[, 2] * n[, 1],
      b[, 2] * n[, 3] + b[, 3] * n[, 2],
      b[, 1] * n[, 3] + b[, 3] * n[, 1]
    )
  }
  f <- f / sqrt(rowSums(f^2))
  M <- base::crossprod(f)
  
  # The lowest eigenvalue of M is always 0 and belongs to the isotropic tensor,
  # because b is normal to n. Without it, the second eigenvector is the lowest one
  # that remains. This also holds for perfect data, where both eigenvalues are 0.
  iso <- if (type == "9d") as.vector(diag(3)) else c(1, 1, 1, 0, 0, 0)
  K <- qr.Q(qr(iso), complete = TRUE)[, -1]
  t2 <- drop(K %*% eigen(base::crossprod(K, M %*% K), symmetric = TRUE)$vectors[, ncol(K)])
  
  Ti <- if (type == "9d") {
    matrix(t2, 3L, byrow = TRUE)
  } else {
    .sym3(t2[1], t2[2], t2[3], xy = t2[4], yz = t2[5], xz = t2[6])
  }
  # The sign of an eigenvector is arbitrary: the slip senses decide
  list(M = M, Ti = Ti * .sense_sign(Ti, n, s))
}

# Axial vector of the antisymmetric part, for the reduced tensor with
# sigma1 - sigma3 = 1 (Eqs. 10, 12)
.hansen_vorticity <- function(Ti) {
  vals <- eigen((Ti + t(Ti)) / 2, symmetric = TRUE, only.values = TRUE)$values
  Ta <- (Ti - t(Ti)) / 2 / (vals[1] - vals[3])
  c(Ta[3, 2], Ta[1, 3], Ta[2, 1])
}

#' 9D Direct Inversion for Fault Slip Including Vorticity with Confidence Intervals
#'
#' Fault-slip inversion method after Hansen (2013) with bootstrapped confidence intervals
#'
#' @inheritParams slip_inversion_hansen
#' @inheritParams slip_inversion_michael
#'
#' @returns See [slip_inversion_hansen()] and [slip_inversion_michael()]
#' @export
#' @family hansen
#'
#' @examples
#' set.seed(20250411)
#' res <- slip_inversion_hansen_boot(osmundsen2010, n_iter = 100, res = 100)
#'
#' # some stress shape
#' phi_val <- round(res$phi_CI, 2)
#'
#' # vorticity
#' w_val <- round(res$vorticity_mag_CI, 2)
#'
#' # Plot the faults
#' plot(osmundsen2010, col = "grey", lwd = 0.1, cex = 0.5)
#' stereo_confidence(res$principal_axes_CI$sigma1, col = 2)
#' stereo_confidence(res$principal_axes_CI$sigma2, col = 3)
#' stereo_confidence(res$principal_axes_CI$sigma3, col = 4)
#' stereo_confidence(res$vorticity_axis_CI, col = 5)
#' text(res$principal_axes, label = rownames(res$principal_axes), col = 2:4, adj = -.25)
#' text(res$vorticity_axis, labels = bquote(omega), col = 5, adj = -.5)
#' title(
#'   main = "Lofoten / Northern Norway\n(Osmundsen et al. 2010)",
#'   sub = bquote(atop(
#'     varphi ~ "(95% CI)" == "[" * .(phi_val[1]) * "," ~ .(phi_val[2]) * "]",
#'     ~omega ~ "(95%)" == "[" * .(w_val[1]) * "," ~ .(w_val[2]) * "]"
#'   ))
#' )
#'
#' dev.off()
slip_inversion_hansen_boot <- function(
    x,
    flip = FALSE,
    type = c("9d", "6d"),
    n_iter = 100L,
    conf.level = 0.95,
    ...
) {
  type <- match.arg(type)
  best <- slip_inversion_hansen(x, flip = flip, type = type)
  if (n_iter == 0) {
    return(best)
  }
  
  v <- .fault_vectors(x, min_n = 2L, need_sense = FALSE)
  tsign <- if (flip) -1 else 1
  Ti <- .boot_inversion(nrow(x), n_iter, function(i) {
    tsign * .hansen(v$n[i, ], v$s[i, ], type)$Ti
  })
  
  res <- append(best, .inversion_ci(best, lapply(Ti, function(m) (m + t(m)) / 2), conf.level, ...))
  if (type == "6d") {
    return(res)
  }
  
  w <- t(vapply(Ti, .hansen_vorticity, numeric(3L)))
  append(res, list(
    vorticity_mag_CI = .quantile_ci(-2 * sqrt(rowSums(w^2)), conf.level),
    vorticity_axis_CI = confidence_ellipse(as.Vec3(w), alpha = 1 - conf.level, bootstrap = FALSE, ...)
  ))
}

#' Convert Hansen's vorticity parameter to the kinematic vorticity number.
#'
#' @param omega numeric. Hansen's vorticity magnitude
#' @param phi numeric. Finite strain geometry parameter (see details)
#' @param X,Y,Z numeric. Finite stretching axes.
#' 
#' @returns numeric. The kinematic vorticity number
#'
#' @details The kinematic vorticity number \eqn{W_k} can be derived from Hansen's 
#' vorticity magnitude parameter \eqn{\omega} via
#' \deqn{
#' W_k = \frac{|\omega|}{
#' \sqrt{2} \sqrt{1 + \varphi^2 - (1 + \varphi)^2 / 3}}
#' } 
#' where \eqn{\varphi = \frac{\ln(Y/Z)}{\ln(X/Z)}} is the finite strain geometry
#' with the finite stretching axes \eqn{X \ge Y \ge Z}.
#' 
#' Without quantitative markers you can only classify \eqn{\varphi} qualitatively. 
#' L-tectonites point to \eqn{\varphi \to 0}, S-tectonites to \eqn{\varphi \to 1}, 
#' and L–S tectonites to \eqn{\varphi \approx 0.5}. 
#' In the latter case, the equation reduces to 
#' \eqn{W_k = |\omega|}.
#' 
#' @export
#' 
#' @seealso [slip_inversion_hansen()]
#' 
#' 
#' @examples
#' vorticity_hansen(0.87, phi = c(1, 0.5, 0))
vorticity_hansen <- function(omega, phi = log(Y / Z) / log(X / Z), X = NULL, Y = NULL, Z = NULL) {
  abs(omega) / sqrt(2 * (1 + phi^2 - (1 + phi)^2 / 3))
}
