#' Orientation Tensor
#'
#' 3D orientation tensor, which characterize data distribution using
#' eigenvalue method. See (Watson 1966, Scheidegger 1964).
#'
#' @inheritParams geodesic_mean
#' @param norm logical. Whether the tensor is divided by the sum of the weights
#' (the default), so that its eigenvalues add up to 1.
#' @param w numeric. Optional non-negative weights, one for each observation.
#' @param shift logical. Only for `"Pair"` objects: Tensor is by default shifted towards positive
#' eigenvalues, so it could be used as Scheidegger orientation tensor for
#' plotting. When original Lisle tensor is needed, set shift to `FALSE`.
#' @param object square matrix
#' @param ... arguments passed to methods
#'
#' @returns
#' `ortensor()` returns an object of class `"ortensor"`
#'
#' `is.ortensor` returns `TRUE` if `x` is an `"ortensor"` object, and `FALSE` otherwise.
#'
#' `as.ortensor` coerces a 3x3 matrix into an `"ortensor"` object.
#'
#' @details Let \eqn{(x_1, y_1, z_1), \ldots, (x_n, y_n, z_n)} be a collection of 
#' unit vectors or axes, and define the *orientation matrix*
#' \deqn{\mathbf{T} = \frac{1}{n} \sum_{i=1}^{n} (x_i, y_i, z_i)^\mathsf{T} (x_i, y_i, z_i)}
#' With weights \eqn{w_i}, each summand is multiplied by \eqn{w_i}, and \eqn{n} is
#' \eqn{\sum w_i}. Observations with missing coordinates or weights are ignored.
#'
#' For `"Pair"` and `"Fault"` objects, the tensor is the difference between the
#' orientation tensors of the lines and of the poles (Lisle 1989). Its eigenvalues
#' range from -1 to 1. The shifted tensor \eqn{(\mathbf{T} + \mathbf{E}) / 3} has
#' non-negative eigenvalues that add up to 1.
#'
#' @name ortensor
#' @family ortensor
#' @seealso [inertia_tensor()]
#'
#' @references
#' Watson, G. S. (1966). The Statistics of Orientation Data. The Journal of
#' Geology, 74(5), 786–797.
#'
#' Scheidegger, A. E. (1964). The tectonic stress and tectonic motion direction
#' in Europe and Western Asia as calculated from earthquake fault plane solutions.
#' Bulletin of the Seismological Society of America, 54(5A), 1519–1528.
#' \doi{10.1785/BSSA05405A1519}
#'
#' Lisle, R. (1989). The Statistical Analysis of Orthogonal Orientation Data.
#' The Journal of Geology, 97(3), 360-364.
#'
#' @examples
#' set.seed(20250411)
#' x <- rfb(100, mu = Line(120, 50), k = 1, A = diag(c(10, 0, 0)))
#' ortensor(x, w = runif(nrow(x)))
#'
#' test <- as.ortensor(diag(3))
#' is.ortensor(test)
#'
#' # Orientation tensor for Pairs
#' ortensor(angelier1990$TYM)
NULL

#' @rdname ortensor
#' @export
is.ortensor <- function(object) inherits(object, "ortensor")

#' @rdname ortensor
#' @export
as.ortensor <- function(object) .as_tensor(object, "ortensor")

# Square matrix with one tensor class. Replaces the class of another tensor, so
# that methods of that class are not called for the result.
.as_tensor <- function(x, class) {
  stopifnot(is.matrix(x), nrow(x) == ncol(x))
  x <- unclass(x)
  structure(x, class = c(class(x), class))
}

#' @exportS3Method base::print
print.ortensor <- function(x, ...) {
  cat("Orientation tensor\n")
  print(unclass(x), ...)
  invisible(x)
}

# Matrix of the complete observations, and their weights
.complete_obs <- function(x, w = NULL) {
  x <- as.matrix(unclass(x))
  w <- if (is.null(w)) rep(1, nrow(x)) else as.numeric(w)
  if (length(w) != nrow(x)) stop("`w` must have one element for each observation", call. = FALSE)
  if (any(w < 0, na.rm = TRUE)) stop("`w` must not be negative", call. = FALSE)
  
  ok <- stats::complete.cases(x, w)
  if (sum(w[ok]) == 0) stop("no complete observations with a positive weight", call. = FALSE)
  list(x = x[ok, , drop = FALSE], w = w[ok])
}

# Unit vectors of the complete observations, and their weights
.complete_units <- function(x, w = NULL) {
  x <- unclass(Vec3(x))
  .complete_obs(x / sqrt(rowSums(x^2)), w)
}

#' @rdname ortensor
#' @export
ortensor <- function(x, ...) UseMethod("ortensor")

#' @rdname ortensor
#' @export
ortensor.default <- function(x, norm = TRUE, w = NULL, ...) {
  obs <- .complete_obs(x, w)
  n <- if (norm) sum(obs$w) else 1
  ot <- crossprod(obs$x, obs$w * obs$x) / n
  as.ortensor(unname(ot))
}

#' @rdname ortensor
#' @export
ortensor.spherical <- function(x, norm = TRUE, w = NULL, ...) {
  obs <- .complete_units(x, w)
  ortensor.default(obs$x, norm, obs$w)
}

#' @rdname ortensor
#' @export
ortensor.Pair <- function(x, norm = TRUE, w = NULL, shift = TRUE, ...) {
  obs <- .complete_obs(x, w) # the same observations for lines and planes
  x <- as.Pair(obs$x[, 1:4, drop = FALSE])
  w <- obs$w
  
  ot <- unclass(ortensor(Line(x), norm, w)) - unclass(ortensor(Plane(x), norm, w))
  if (shift) {
    n <- if (norm) 1 else sum(w)
    ot <- (ot + n * diag(3)) / 3
  }
  as.ortensor(ot)
}

#' Inertia Tensor
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, or a matrix
#' with one observation in each row (not normalized to unit length).
#' @inheritParams ortensor
#'
#' @return 3 x 3 matrix
#' 
#' @details \deqn{\mathbf{I} = n\mathbf{E} - \sum_{i=1}^{n} (x_i, y_i, z_i)^\mathsf{T} (x_i, y_i, z_i)}
#' with the unit vector \eqn{(x_i, y_i, z_i)} as a row vector. With weights,
#' \eqn{n} is the sum of the weights. \eqn{\mathbf{I}/n = \mathbf{E} - \mathbf{T}},
#' where \eqn{\mathbf{T}} is the normalized orientation tensor (Bachmann et al.
#' 2010, Eq. 13). Hence, both tensors have the same eigenvectors.
#' 
#' @name inertia
#' @seealso [ortensor()]
#' 
#' @references
#' Bachmann, F., Hielscher, R., Jupp, P. E., Pantleon, W., Schaeben, H., &
#' Wegert, E. (2010). Inferential statistics of electron backscatter diffraction
#' data from within individual crystalline grains. Journal of Applied
#' Crystallography, 43(6), 1338–1355. \doi{10.1107/S002188981003027X}
#'
#' Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). 
#' Statistical Analysis of Spherical Data. Cambridge: Cambridge University Press.
#'
#' @examples
#' set.seed(20250411)
#' x <- rfb(100, mu = Line(120, 50), k = 1, A = diag(c(10, 0, 0)))
#' inertia_tensor(x)
NULL

#' @rdname inertia
#' @export
inertia_tensor <- function(x, w = NULL) UseMethod("inertia_tensor")

#' @rdname inertia
#' @export
inertia_tensor.default <- function(x, w = NULL) {
  obs <- .complete_obs(x, w)
  scatter <- crossprod(obs$x, obs$w * obs$x)
  unname(sum(obs$w) * diag(ncol(obs$x)) - scatter)
}

#' @rdname inertia
#' @export
inertia_tensor.spherical <- function(x, w = NULL) {
  if (is.Pair(x)) stop("not defined for pairs and faults: use `Line(x)` or `Plane(x)`", call. = FALSE)
  obs <- .complete_units(x, w)
  inertia_tensor.default(obs$x, obs$w)
}

#' Eigenvalues and Eigenvectors of a Set of Vectors or Axes
#'
#' Decomposition of Orientation Tensor into Eigenvectors \eqn{\nu} and Eigenvalues \eqn{\lambda}
#'
#' @param x either an object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`,
#' `"Pair"`, or `"Fault"` where the
#'  rows are the observations and the columns are the coordinates, or an `"ortensor"` object.
#' @param scaled logical. Whether the Eigenvectors should be scaled by the
#' Eigenvalues (only effective if `x` is in Cartesian coordinates).
#' @param ... additional arguments passed to [ortensor()] (ignored if `x` is `"ortensor"` object).
#'
#' @returns list containing
#' \describe{
#' \item{`values`}{Eigenvalues}
#' \item{`vectors`}{Eigenvectors, one in each row: a `"Vec3"` object if `x` is
#' `"Vec3"`, a matrix if `x` is an `"ortensor"`, and a `"Line"` object otherwise
#' (for planes, these are the axes of the poles). The sign of an eigenvector is
#' arbitrary.}
#' }
#' @name ot_eigen
#'
#' @family ortensor
#'
#' @examples
#' set.seed(20250411)
#' mu <- rvmf(n = 1)
#' x <- rfb(100, mu = mu, k = 1, A = diag(c(10, 0, 0)))
#' x_eigen <- ot_eigen(x)
#' x_eigen
#' plot(x, col = "grey")
#' points(mu, col = 4)
#' text(mu, labels = "Mean", col = 4, pos = 4)
#' points(x_eigen$vectors, col = c(1, 2, 3))
#' text(x_eigen$vectors, col = c(1, 2, 3), labels = c("E1", "E2", "E3"), pos = 4)
NULL

#' @rdname ot_eigen
#' @export
ot_eigen <- function(x, scaled = FALSE, ...) UseMethod("ot_eigen")

#' @rdname ot_eigen
#' @export
ot_eigen.spherical <- function(x, scaled = FALSE, ...) {
  res <- ot_eigen.ortensor(ortensor(x, ...), scaled = scaled)
  res$vectors <- Vec3(res$vectors)
  if (!is.Vec3(x)) res$vectors <- Line(res$vectors)
  res
}

#' @rdname ot_eigen
#' @export
ot_eigen.ortensor <- function(x, scaled = FALSE, ...) {
  res <- eigen(unclass(x), symmetric = TRUE)
  res$vectors <- t(res$vectors) # one eigenvector in each row
  if (scaled) res$vectors <- res$vectors * res$values
  if (ncol(x) == 3L) colnames(res$vectors) <- c("x", "y", "z")
  res
}


#' Projected Mean
#'
#' The mean based on the largest eigenvalue of the orientation tensor.
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`,
#' `"Fault"`, or `"ortensor"`
#' @param w numeric. Optional weights, one for each observation.
#' @param group Symmetry group of `x`, as in [geodesic_mean_pair()]. By default,
#' `"line_in_plane"` for `"Pair"` and `"ray_in_plane"` for `"Fault"` objects.
#' @param ... additional arguments passed to [ot_eigen()]. Ignored for `"Pair"`
#' and `"Fault"` objects.
#'
#' @details
#' **Lines and planes:** the eigenvector with the largest eigenvalue of the
#' 3 x 3 orientation tensor, also called *principal axis*. For planes, this is
#' the mean pole, returned as a plane.
#'
#' **Vectors and rays:** the same axis, pointing to the side of the resultant
#' vector. (The sign of an eigenvector is arbitrary.)
#'
#' **Pairs and faults:** each observation is a rotation, given by a unit
#' quaternion \eqn{\mathbf{q}_i}. The mean is the rotation that belongs to the
#' largest eigenvalue of the 4 x 4 tensor
#' \deqn{\mathbf{T} = \frac{1}{n} \sum_{i=1}^{n} \mathbf{q}_i \mathbf{q}_i^\mathsf{T}}
#' (Davis and Titus, 2017, Section 4.3). A pair corresponds to four rotations
#' and a fault to two. The equivalent rotations closest to the mean are found
#' iteratively (Bachmann et al., 2010, Section 2.3), starting from up to 50 of
#' the observations.
#'
#' Faults are described by the pole of the plane and the vorticity vector of the
#' slip, instead of the slip vector (Davis and Titus, 2017, Section 2.3). Thus,
#' steep faults that dip in opposite directions are averaged correctly.
#'
#' @returns object of the same class as `x`. If `x` is an `"ortensor"`, a vector with
#' the Cartesian coordinates.
#'
#' @seealso [ot_eigen()] for eigenvalues of orientation tensor,
#'  [sph_mean()] for arithmetic mean, [geodesic_mean()] for geodesic mean.
#'
#' @references
#' Bachmann, F., Hielscher, R., Jupp, P. E., Pantleon, W., Schaeben, H., &
#' Wegert, E. (2010). Inferential statistics of electron backscatter diffraction
#' data from within individual crystalline grains. Journal of Applied
#' Crystallography, 43(6), 1338–1355. \doi{10.1107/S002188981003027X}
#'
#' Davis, J. R., & Titus, S. J. (2017). Modern methods of analysis for
#' three-dimensional orientational data. Journal of Structural Geology, 96,
#' 65–89. \doi{10.1016/j.jsg.2017.01.002}
#'
#' @export
#'
#' @examples
#' projected_mean(example_lines, w = runif(nrow(example_lines)))
#' projected_mean(Ray(example_lines))
#'
#' # Pairs and faults
#' projected_mean(Pair(strabo_prj$planar, strabo_prj$linear))
#' projected_mean(angelier1990$TYM)
projected_mean <- function(x, ...) UseMethod("projected_mean")

#' @rdname projected_mean
#' @export
projected_mean.default <- function(x, ...) ot_eigen(x, ...)$vectors[1, ]

#' @rdname projected_mean
#' @export
projected_mean.spherical <- function(x, w = NULL, ...) {
  axis <- ot_eigen(Vec3(x), w = w, ...)$vectors[1, ]
  
  if (is.Vec3(x) || is.Ray(x)) { # directed: same side as the resultant
    obs <- .complete_units(x, w)
    resultant <- colSums(obs$w * obs$x)
    if (sum(unclass(axis) * resultant) < 0) axis <- as.Vec3(-unclass(axis))
  }
  Spherical(axis, class(x)[1])
}

#' @rdname projected_mean
#' @export
projected_mean.Pair <- function(x, w = NULL, group = NULL, ...) {
  fault <- is.Fault(x)
  if (is.null(group)) group <- if (fault) "ray_in_plane" else "line_in_plane"
  
  obs <- .complete_obs(x, w)
  x <- if (fault) as.Fault(obs$x) else as.Pair(obs$x)
  
  # `pair2rot()` already uses the vorticity of faults, and `rot2pair()` expects it
  .rot_projected_mean(pair2rot(x), obs$w, symmetry_group(group)) |>
    as.Rotation() |>
    rot2pair(fault = fault)
}

# Projected arithmetic mean of a list of rotation matrices `rs` with weights `w`,
# where all `g %*% r` for `g` in `group` are equivalent. Returns a matrix.
.rot_projected_mean <- function(rs, w, group, max_seeds = 50L, max_iter = 100L) {
  # one n x 4 matrix of quaternions for each element of the group
  copies <- lapply(group, function(g) {
    t(vapply(rs, function(r) .rot_to_quat(g %*% r), numeric(4)))
  })
  n <- length(rs)
  used <- which(w > 0)
  if (length(used) == 0L) stop("all weights are zero")
  seeds <- used[unique(round(seq(1, length(used), length.out = min(length(used), max_seeds))))]
  
  best <- list(value = -Inf, q = NULL)
  for (s in seeds) {
    q <- copies[[1]][s, ]
    choice <- integer(n)
    
    for (k in seq_len(max_iter)) {
      # equivalent rotation closest to the current mean; q and -q are the same
      score <- vapply(copies, function(Q) abs(drop(Q %*% q)), numeric(n))
      new_choice <- max.col(matrix(score, nrow = n), ties.method = "first")
      if (identical(new_choice, choice)) break
      choice <- new_choice
      
      Q <- matrix(0, n, 4)
      for (j in seq_along(copies)) {
        i <- choice == j
        Q[i, ] <- copies[[j]][i, ]
      }
      e <- eigen(crossprod(Q, w * Q) / sum(w), symmetric = TRUE)
      q <- e$vectors[, 1]
    }
    if (e$values[1] > best$value) best <- list(value = e$values[1], q = q)
  }
  .quat_to_rot(best$q)
}

# Unit quaternion (q0, q1, q2, q3) of a rotation matrix. The matrix `K` is
# q %*% t(q), and its column with the largest diagonal element is the most precise.
.rot_to_quat <- function(r) {
  a <- r[3, 2] - r[2, 3]
  b <- r[1, 3] - r[3, 1]
  c <- r[2, 1] - r[1, 2]
  d <- r[1, 2] + r[2, 1]
  e <- r[1, 3] + r[3, 1]
  f <- r[2, 3] + r[3, 2]
  K <- matrix(c(
    1 + r[1, 1] + r[2, 2] + r[3, 3], a, b, c,
    a, 1 + r[1, 1] - r[2, 2] - r[3, 3], d, e,
    b, d, 1 - r[1, 1] + r[2, 2] - r[3, 3], f,
    c, e, f, 1 - r[1, 1] - r[2, 2] + r[3, 3]
  ), 4, 4) / 4
  q <- K[, which.max(diag(K))]
  q / sqrt(sum(q^2))
}

.quat_to_rot <- function(q) {
  v <- q[2:4]
  cross <- matrix(c(0, v[3], -v[2], -v[3], 0, v[1], v[2], -v[1], 0), 3, 3)
  (q[1]^2 - sum(v^2)) * diag(3) + 2 * tcrossprod(v) + 2 * q[1] * cross
}


#' Principal Stretches, Strain and Shape Parameters based on the Orientation Tensor
#'
#' @param x object of class `"ortensor"`, `"ellipsoid"`, `"defgrad"`, or
#'  `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or `"Fault"` where the rows are the
#'  observations and the columns are the coordinates.
#' @param ... optional parameters passed to [ortensor()]
#'
#' @name strain_shape
#'
#' @details
#' The principal stretches are the square roots of the eigenvalues of the tensor.
#' For a deformation gradient (`"defgrad"`), they are those of its strain ellipsoid.
#' Pairs and faults need the shifted tensor (the default, see [ortensor()]).
#'
#' `shape_params()` returns a list with:
#' \describe{
#' \item{`stretch_ratios`}{ratios of the principal stretches}
#' \item{`strain_ratios`}{natural logarithms of the stretch ratios}
#' \item{`Flinn`}{strain symmetry `k` and intensity `d`, see [flinn()]}
#' \item{`Ramsay`}{strain intensity and symmetry (Ramsay, 1983)}
#' \item{`Woodcock`}{Strength \eqn{\ln(S_1/S_3)} and shape
#' \eqn{\ln(S_1/S_2)/\ln(S_2/S_3)} (Woodcock, 1977). \eqn{S_i} are the eigenvalues of
#' the orientation tensor, as in [vollmer()] and [woodcock_plot()], but the
#' principal stretches of an `"ellipsoid"`}
#' \item{`Watterson_intensity`}{strain intensity (Watterson, 1968)}
#' \item{`Lisle_intensity`}{Intensity index (Lisle, 1985), from 0 to 5, calculated
#' from the eigenvalues divided by their sum}
#' \item{`Nadai`}{natural octahedral unit strain and shear (Nadai, 1963)}
#' \item{`Lode`}{Lode parameter (Lode, 1926)}
#' \item{`kind`}{Descriptive type of ellipsoid: `"O"` - isotropic, `"L"` - L-tectonite (Lode parameter below -0.75), `"LLS"` - L > S tectonite (below -0.15), `"LS"` - LS-tectonite, `"SSL"` - S > L tectonite (above 0.15), `"S"` - S-tectonite (above 0.75)}
#' \item{`MAD`}{maximum angular deviation in degrees (Kirschvink, 1980), of the
#' line for clusters, and of the plane for girdles}
#' \item{`Jelinek`}{Jelinek (1981)'s \eqn{P_j} fabric intensity parameter}
#' }
#'
#' @family ortensor
#' @seealso [vollmer()] for Vollmer 1990 shape parameters of the orientation tensor.
#' [ellipsoid()] class
#'
#' @returns `principal_stretch()` and `principal_strain()` return a numeric vector
#' in decreasing order, `shape_params()` a list.
#'
#' @references
#' Flinn, Derek.(1963): "On the statistical analysis of fabric diagrams." Geological Journal 3.2: 247-253.
#'
#' Jelinek, Vit. "Characterization of the magnetic fabric of rocks." Tectonophysics 79.3-4 (1981): T63-T67.
#'
#' Kirschvink, J. (1980): The least-squares line and plane and the analysis of palaeomagnetic data. Geophysical Journal International, 62(3), 699-718.
#'
#' Lisle, Richard J.  (1985): "The use of the orientation tensor for the description and statistical testing of fabrics." Journal of Structural Geology 7.1: 115-117.
#'
#' Lode, Walter (1926): "Versuche über den Einfluß der mittleren Hauptspannung auf das Fließen der Metalle Eisen, Kupfer und Nickel“
#'  (*"Experiments on the influence of the mean principal stress on the flow of the metals iron, copper and nickel"*], Zeitschrift für Physik, vol. 36 (November), pp. 913–939, DOI: 10.1007/BF01400222
#'
#' Mardia, Kantilal Varichand. (1975): "Statistics of directional data." Journal of the Royal Statistical Society Series B: Statistical Methodology 37.3: 349-371.
#'
#' Nadai, A., and Hodge, P. G., Jr. (1963): "Theory of Flow and Fracture of Solids, vol. II." ASME. J. Appl. Mech. December 1963; 30(4): 640. https://doi.org/10.1115/1.3636654
#'
#' Ramsay, John G. (1967): "Folding and fracturing of rocks." Mc Graw Hill Book Company 568.
#'
#' Vollmer, Frederick W. (1990): "An application of eigenvalue methods to structural domain analysis." Geological Society of America Bulletin 102.6: 786-791.
#'
#' Vollmer, Frederick W. (2020): "Representing Progressive Fabric Paths on a Triangular Plot Using a Fabric Density Index and Crystal Axes Eigenvector Barycenters." Geological Society of America Abstracts. Vol. 52.
#'
#' Watterson, Juan. (1968): "Homogeneous deformation of the gneisses of Vesterland, south-west Greenland". No. 78. CA Reitzel.
#'
#' Woodcock, N. H.  (1977): "Specification of fabric shapes using an eigenvalue method." Geological Society of America Bulletin 88.9: 1231-1236.
#'
#' @seealso More details on shape parameters: [lode()], [nadai()],
#' [jelinek()], [flinn()]. Details on eigenvectors from orientation
#' tensors: [ot_eigen()].
#'
#' @examples
#' set.seed(1)
#' mu <- Line(120, 50)
#' x <- rvmf(100, mu = mu, k = 20)
#' principal_stretch(x)
#' principal_strain(x)
#' shape_params(x)
NULL

# Eigenvalues of a tensor in decreasing order. Rounding errors of zero (perfect
# girdles and point maxima) are set to zero.
.tensor_values <- function(x) {
  x <- unname(unclass(x))
  if (!isSymmetric(x)) {
    stop("tensor is not symmetric. Use `as.defgrad()` for a deformation gradient", call. = FALSE)
  }
  values <- eigen(x, symmetric = TRUE, only.values = TRUE)$values
  values[abs(values) < 1e-14 * max(abs(values))] <- 0
  if (any(values < 0)) {
    stop("tensor has negative eigenvalues. Use `shift = TRUE` for pairs and faults", call. = FALSE)
  }
  values
}

#' @rdname strain_shape
#' @export
principal_stretch <- function(x, ...) UseMethod("principal_stretch")

#' @rdname strain_shape
#' @export
principal_stretch.default <- function(x, ...) {
  stats::setNames(sqrt(.tensor_values(x)), c("S1", "S2", "S3"))
}

#' @rdname strain_shape
#' @export
principal_stretch.spherical <- function(x, ...) {
  principal_stretch.default(ortensor(x, ...))
}

#' @rdname strain_shape
#' @export
principal_stretch.defgrad <- function(x, ...) {
  principal_stretch.default(ellipsoid(x))
}

#' @rdname strain_shape
#' @export
principal_strain <- function(x, ...) {
  stats::setNames(log(principal_stretch(x, ...)), c("e1", "e2", "e3"))
}

#' @rdname strain_shape
#' @export
shape_params <- function(x, ...) UseMethod("shape_params")

#' @rdname strain_shape
#' @export
shape_params.default <- function(x, ...) {
  # Woodcock uses the eigenvalues, which are the squared stretches
  .shape_params(x, woodcock_power = 2)
}

#' @rdname strain_shape
#' @export
shape_params.spherical <- function(x, ...) shape_params.default(ortensor(x, ...))

#' @rdname strain_shape
#' @export
shape_params.ellipsoid <- function(x, ...) .shape_params(x, woodcock_power = 1)

#' @rdname strain_shape
#' @export
shape_params.defgrad <- function(x, ...) shape_params.ellipsoid(ellipsoid(x))

.shape_params <- function(x, woodcock_power) {
  values <- .tensor_values(x)
  values <- values / sum(values)
  s <- sqrt(values)
  R <- .axial_ratios(s)
  e <- stats::setNames(log(R), c("e12", "e23", "e13"))
  K <- e[["e12"]] / e[["e23"]]
  eoct <- nadai(s)
  
  MAD <- if (isTRUE(K > 1)) {
    sqrt((values[2] + values[3]) / values[1]) # line
  } else {
    sqrt(values[3] / values[2] + values[3] / values[1]) # plane
  }
  
  list(
    stretch_ratios = R[c("Rxy", "Ryz", "Rxz")],
    strain_ratios = e[c("e12", "e13", "e23")],
    Flinn = flinn(s),
    Ramsay = c(intensity = e[["e12"]]^2 + e[["e23"]]^2, symmetry = K),
    Woodcock = c(strength = woodcock_power * e[["e13"]], shape = K),
    Watterson_intensity = R[["Rxy"]] + R[["Ryz"]] - 1,
    Lisle_intensity = 7.5 * sum((values - 1 / 3)^2),
    Nadai = c(goct = 2 * eoct / sqrt(3), eoct = eoct),
    Lode = lode(s),
    kind = kind(s),
    MAD = rad2deg(atan(MAD)),
    Jelinek = jelinek(s)
  )
}


#' Centering Vectors
#'
#' Rotates the data so that the eigenvectors of their orientation tensor are
#' parallel to the axes of the coordinate system. This helps to inspect the
#' distribution of data that plot near the perimeter of the stereonet.
#'
#' @param x object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
#' `"Fault"`.
#' @param max_vertical logical. If `TRUE` (the default), the eigenvector with the
#' largest eigenvalue (E1) becomes vertical, E2 east-west, and E3 north-south. If
#' `FALSE`, E1 becomes north-south, E2 east-west, and E3 vertical.
#'
#' @returns Object of the same class as `x`
#'
#' @details
#' The result is a pure rotation (never a mirror image) of `x`. For planes, the
#' eigenvectors are those of the poles. For `"Vec3"` and `"Ray"` objects, E1 points
#' to the side of the resultant vector, and thus down if `max_vertical = TRUE`. The
#' sign of E2 is arbitrary.
#'
#' @export
#'
#' @seealso [ot_eigen()]
#'
#' @examples
#' set.seed(1)
#' mu <- Line(120, 10)
#' x <- rkent(100, mu = mu, k = 20, b = 5)
#' x_centered <- center(x)
#'
#' # plot results
#' plot(x, col = "grey", grid.params = list(center = Line(0, 90)))
#' points(x_centered, col = "#B63679", pch = 16)
#' legend("topright", legend = c("original", "centered"), col = c("grey", "#B63679"), pch = 16)
center <- function(x, max_vertical = TRUE) {
  stopifnot(is.spherical(x))
  vectors <- ot_eigen.ortensor(ortensor(x))$vectors
  e1 <- vectors[1, ]
  if (is.Vec3(x) || is.Ray(x)) e1 <- unclass(projected_mean(Vec3(x)))[1, ]
  e2 <- vectors[2, ]
  
  # rows: the vectors that become x (north), y (east), and z (down), right-handed
  r <- if (max_vertical) {
    rbind(vcross(e2, e1), e2, e1)
  } else {
    rbind(e1, e2, vcross(e1, e2))
  }
  
  q <- .rot_to_quat(r)
  s <- sqrt(sum(q[2:4]^2)) # sine of half the rotation angle
  if (s < 1e-12) return(x)
  rotate(x, as.Vec3(q[2:4]), 2 * atan2(s, q[1]))
}
