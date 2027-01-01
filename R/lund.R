#' Direction of maximum horizontal stress from the stress tensor
#'
#' Calculates the direction of maximum horizontal stress using only the
#' directions of the principal stress and \eqn{R = \frac{S1 - S2}{S1 - S3}}.
#' This function implements equations 11 and 10 from Lund and Townend (2007).
#'
#' @param S1,S2,S3 The principal stress orientations.
#' The variables hold the coordinates in the North, East and Down geographical
#' coordinate system, e.g. `S1 = c(s1N,s1E,s1D)`. Given as object of class `"Vec3"` or `"Line"`
#' @param R numeric. Relative magnitude of `S2` with respect to `S1` and `S3`:
#' \eqn{R = \frac{S1 - S2}{S1 - S3}}. Values ranging from 0 to 1, with 0 being
#' `S1==S2` and 1 being `S2==S3`. Equivalent to the stress shape ratio of Gephart & Forsyth (1984).
#' @param tol Tolerance of comparison. Defaults to `getOption("structr.tol")`.
#' @param ortho.tol tolerance angle (in degree) for orthogonality check of the
#' three principal stress vectors.
#'
#' @return The direction of SH from North as numeric angle in degrees (radians if all principal stress axes were given as `"Vec3"` objects).
#' @export
#'
#' @family SH-from-tensor
#' @seealso [slip_inversion()] for stress inversion of fault slip data.
#'
#' @references Lund and Townend, (2007). Calculating horizontal stress
#' orientations with full or partial knowledge of the tectonic stress tensor,
#' Geophys. J. Int., doi:\doi{10.1111/j.1365-246X.2007.03468.x}.
#'
#' @examples
#' # first example from https://www.snsn.se/SH/SHcode/benchmark.out
#' S1 <- Line(250.89, 70.07)
#' S3 <- Line(103.01, 17.07)
#' S2 <- crossprod(S3, S1)
#' SH(S1, S2, S3, R = 1) #  70.89
#'
#' R <- seq(0, 1, .05)
#' cbind(R, SH = SH(S1, S2, S3, R = R))
SH <- function(S1, S2, S3, R, tol = NULL, ortho.tol = 0.005) {
  tol <- tol %||% getOption("structr.tol")
  all_rad <- is.Vec3(S1) && is.Vec3(S2) && is.Vec3(S3)
  
  unit <- function(S) {
    v <- matrix(as.numeric(unclass(Vec3(S))), ncol = 3L)
    v / sqrt(rowSums(v^2))
  }
  S1 <- unit(S1)
  S2 <- unit(S2)
  S3 <- unit(S3)
  stopifnot(nrow(S1) == nrow(S2), nrow(S1) == nrow(S3))
  
  orthogonal <- function(a, b) all(abs(rowSums(a * b)) <= deg2rad(ortho.tol))
  if (!orthogonal(S1, S2)) stop("S1 and S2 are not orthogonal.")
  if (!orthogonal(S1, S3)) stop("S1 and S3 are not orthogonal.")
  if (!orthogonal(S2, S3)) stop("S2 and S3 are not orthogonal.")
  if (!is.numeric(R) || any(R < 0) || any(R > 1)) stop("SH(): R must be between 0 and 1.")
  
  # Numerator and denominator in Eq. 11. The normal stress in the horizontal
  # direction alpha varies with X * cos(2 * alpha) + Y * sin(2 * alpha), which has
  # its maximum at atan2(Y, X) / 2.
  X <- S1[, 1]^2 - S1[, 2]^2 + (1 - R) * (S2[, 1]^2 - S2[, 2]^2)
  Y <- 2 * (S1[, 1] * S1[, 2] + (1 - R) * S2[, 1] * S2[, 2])
  alpha <- (atan2(Y, X) / 2) %% pi
  
  # The horizontal stress is the same in all directions
  alpha[abs(X) < tol & abs(Y) < tol] <- NA_real_
  
  # Radians only if all principal axes were given as Cartesian vectors
  if (all_rad) alpha else rad2deg(alpha)
}

#' Direction of maximum horizontal stress from the stress tensor (full knowledge)
#'
#' @param S 3x3 matrix where the columns are the principal stress axes and the
#' rows are the coordinates.
#'
#' @return numeric angle in degrees. The direction of SH from North.
#' @export
#'
#' @references Lund and Townend, (2007). Calculating horizontal stress
#' orientations with full or partial knowledge of the tectonic stress tensor,
#' Geophys. J. Int., doi:\doi{10.1111/j.1365-246X.2007.03468.x}.
#'
#' @family SH-from-tensor
# #' @seealso [SH()] when only principal axes and their relative magnitudes are known;
#' @seealso [slip_inversion()] for stress inversion of fault slip data.
#'
#' @references Lund and Townend, (2007). Calculating horizontal stress
#' orientations with full or partial knowledge of the tectonic stress tensor,
#' Geophys. J. Int., doi:\doi{10.1111/j.1365-246X.2007.03468.x}.
#'
#' @examples
#' S1 <- c(-0.11163471165673433, -0.32215903156083286, 0.94008044843891103)
#' S2 <- c(0.97015303285724142, 0.16959307992318776, 0.17332420511879815)
#' S3 <- c(-0.21526909669344957, 0.93137089584437482, 0.29361108695489119)
#'
#' S <- cbind(S1, S2, S3) * cbind(rep(3, 3), rep(2, 3), rep(1, 3)) / 3
#' SH_from_tensor(S)
SH_from_tensor <- function(S) {
  mag <- sqrt(colSums(S^2)) # magnitudes of the principal stresses
  SH(
    as.Vec3(t(S[, 1])), as.Vec3(t(S[, 2])), as.Vec3(t(S[, 3])),
    R = (mag[1] - mag[2]) / (mag[1] - mag[3])
  ) |>
    rad2deg() |>
    unname()
}
