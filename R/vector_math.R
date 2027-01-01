## Internal functions (v*): input/output are cartesian vectors (3-column matrices,
## a plain vector is one row) and angles in radians. One row is recycled to
## the number of rows of the other argument.

#' Vector Algebra
#'
#' @param x,y objects of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
#'  rows are the observations and the columns are the coordinates. If one of them has
#'  a single row, it is combined with every row of the other.
#' @param A numeric 3x3 matrix. Transformation matrix.
#' @param norm logical. If `TRUE`, the transformed vectors are normalized to unit length.
#' Only relevant for `"Vec3"` objects.
#' @param ... arguments passed to function call
#'
#' @details
#' \describe{
#' \item{`vector_length()`}{the length of a vector: \eqn{||x|| = \sqrt{x_1^2 + x_2^2 + x_3^2}}}
#' \item{`vector_norm()`}{the normalized vector: \eqn{\hat{x} = \frac{x}{||x||}}}
#' \item{`crossprod()`}{the cross-product of two vectors, i.e. the vector perpendicular to the 2 vectors: \deqn{x \times y = (x_2 y_3 - x_3 y_2, x_3 y_1 - x_1 y_3, x_1 y_2 - x_2 y_1)} If `y = NULL`, it is taken to be the same vector as `x`, which gives the zero vector.}
#' \item{`dotprod()`}{the dot product of two vectors: \eqn{x \cdot y = x_1 y_1 + x_2 y_2 + x_3 y_3}}
#' \item{`project()`}{projection of `x` onto `y`: \deqn{proj_y(x) = \frac{x \cdot y}{||y||^2} y}}
#' \item{`reject()`}{rejection of `x` from `y`, i.e. the part of `x` that is perpendicular to `y`: \deqn{x - proj_y(x)}}
#' \item{`transform_linear()`}{Linear transformation of a vector by a 3x3 matrix: \eqn{x' = A x}. The pole \eqn{n} of a `"Plane"`
#' does not deform like a line. It is transformed by \eqn{n' = (A^{-1})^T n}, so that lines within the plane stay within the
#' plane. For rotations, both are the same.}
#' }
#'
#' @returns `crossprod()`, `project()`, `reject()`, and `transform_linear()` return an
#' object of same class as `x`, i.e. one of `"Vec3"`, `"Line"`, `"Ray"` or
#' `"Plane"`. `vector_norm()` returns a `"Vec3"` object. `vector_length()` and
#' `dotprod()` return a real number.
#' @seealso [angle()] for the angle between vectors, [rotate()]
#' @name vecmath
#'
#' @examples
#' vec1 <- Vec3(1, 0, 0)
#' vec2 <- Vec3(1, 0, 1)
#'
#' vector_length(vec2) # length of a vector
#' vector_norm(vec2) # normalized vector
#' crossprod(vec1, vec2) # cross product
#' dotprod(vec1, vec2) # dot product
#' project(vec1, vec2) # projection of a vector
#' reject(vec1, vec2) # rejection of a vector
#' transform_linear(vec1, matrix(runif(9), 3, 3)) # linear transformation
NULL

# Helpers ----------------------------------------------------------------------

# Plain 3-column matrix; a vector becomes one row
#' @keywords internal
.as_rows <- function(x) {
  x <- unclass(x)
  if (is.null(dim(x))) matrix(x, ncol = 3) else x
}

# Both as 3-column matrices with the same number of rows
#' @keywords internal
.recycle_rows <- function(x, y) {
  x <- .as_rows(x)
  y <- .as_rows(y)
  nx <- nrow(x)
  ny <- nrow(y)
  
  if (nx != ny) {
    if (nx == 1L) {
      x <- x[rep(1L, ny), , drop = FALSE]
      rownames(x) <- rownames(y)
    } else if (ny == 1L) {
      y <- y[rep(1L, nx), , drop = FALSE]
    } else {
      stop("x and y must have the same number of rows, or one of them a single row", call. = FALSE)
    }
  }
  list(x = x, y = y)
}

# Vec3, Line, Ray, or Plane (but not Pair or Fault)
#' @keywords internal
.is_vector <- function(x) is.Vec3(x) || is.Line(x) || is.Ray(x) || is.Plane(x)

# Lines and planes have no direction
#' @keywords internal
.is_axis <- function(x) is.Line(x) || is.Plane(x)

# Cartesian vectors `v` as an object of the same class as `x`
#' @keywords internal
.same_class <- function(v, x) Spherical(as.Vec3(v), class(x)[1])

# Length and norm --------------------------------------------------------------

#' @keywords internal
vlength <- function(x) {
  unname(sqrt(rowSums(.as_rows(x)^2)))
}

#' @export
#' @rdname vecmath
vector_length <- function(x) {
  vlength(Vec3(x))
}

#' @keywords internal
vsum <- function(x) {
  matrix(colSums(.as_rows(x)), ncol = 3, dimnames = list(NULL, c("x", "y", "z")))
}

#' @keywords internal
vnorm <- function(x) {
  x / vlength(x)
}

#' @export
#' @rdname vecmath
vector_norm <- function(x) {
  vnorm(Vec3(x))
}

# Scale vectors to the length l
#' @keywords internal
vscale <- function(x, l) {
  l * vnorm(x)
}

# Products ---------------------------------------------------------------------

#' @keywords internal
vcross <- function(x, y) {
  v <- .recycle_rows(x, y)
  x <- v$x
  y <- v$y
  
  matrix(
    c(
      x[, 2] * y[, 3] - x[, 3] * y[, 2],
      x[, 3] * y[, 1] - x[, 1] * y[, 3],
      x[, 1] * y[, 2] - x[, 2] * y[, 1]
    ),
    ncol = 3,
    dimnames = list(rownames(x), c("x", "y", "z"))
  )
}

# One method for all classes: since R 4.4, crossprod() dispatches on both arguments and
# ignores the methods if x and y have different ones, e.g. crossprod(Line, Plane)
#' @rdname vecmath
#' @aliases crossprod.Plane
#' @exportS3Method base::crossprod
crossprod.spherical <- function(x, y = NULL, ...) {
  if (is.null(y)) y <- x
  res <- as.Vec3(vcross(Vec3(x), Vec3(y)))
  if (.is_vector(x)) .same_class(res, x) else res
}

# Also called directly in other files
#' @keywords internal
crossprod.Vec3 <- crossprod.spherical

#' @keywords internal
vdot <- function(x, y) {
  v <- .recycle_rows(x, y)
  unname(rowSums(v$x * v$y))
}

#' @export
#' @rdname vecmath
dotprod <- function(x, y) {
  vdot(Vec3(x), Vec3(y))
}

# Angles -----------------------------------------------------------------------

# atan2() is also accurate for (almost) parallel vectors, acos() is not
#' @keywords internal
vangle <- function(x, y, axial = FALSE) {
  x <- vnorm(.as_rows(x))
  y <- vnorm(.as_rows(y))
  
  d <- vdot(x, y)
  if (isTRUE(axial)) d <- abs(d)
  atan2(vlength(vcross(x, y)), d)
}

#' Angle between vectors
#'
#' The angle between two vectors is \eqn{\theta = \arccos{\frac{x \cdot y}{||x|| \, ||y||}}}.
#'
#' @inheritParams vecmath
#' @param axial logical. Whether the angle is measured between axial
#'   (`Line`, `Plane`) or vectorial (`Ray`, `Vec3`) data. Axial angles are
#'   folded into the range 0–90&deg;, vectorial angles range from 0–180&deg;. For
#'   spherical objects, the default (`NULL`) determines this from the classes
#'   of `x` and `y`: the angle is axial if either is a `Line` or `Plane`.
#' @param ... not used.
#'
#' @return numeric. Angle in degrees if either `x` or `y` is of class `Line`, `Ray`,
#'   or `Plane`, otherwise in radians. For a `Plane`, the angle is measured
#'   to its pole.
#'
#' @name vector-angle
#'
#' @examples
#' angle(Ray(0, 0), Ray(180, 0))
#' angle(Line(0, 0), Line(180, 0))
#'
#' # force vectorial treatment of lines:
#' angle(Line(0, 0), Line(180, 0), axial = FALSE)
NULL

#' @export
#' @rdname vector-angle
angle <- function(x, y, axial, ...) UseMethod("angle")

#' @export
angle.default <- function(x, y, axial = FALSE, ...) vangle(x, y, axial = axial)

#' @export
#' @rdname vector-angle
angle.spherical <- function(x, y, axial = NULL, ...) {
  stopifnot(.is_vector(x), .is_vector(y))
  if (is.null(axial)) axial <- .is_axis(x) || .is_axis(y)
  
  res <- vangle(Vec3(x), Vec3(y), axial = axial)
  if (is.Vec3(x) && is.Vec3(y)) res else rad2deg(res)
}

# Angle between x and y measured along the small circle around `axis`, in radians
#' @keywords internal
angle_smallcircle <- function(x, y, axis) {
  axis <- Vec3(axis)
  vangle(vcross(Vec3(x), axis), vcross(Vec3(y), axis))
}

# Projection and rejection -----------------------------------------------------

# Signed length of the projection of x onto y
#' @keywords internal
vproject_length <- function(x, y) {
  vdot(x, vnorm(y))
}

#' @keywords internal
vproject <- function(x, y) {
  v <- .recycle_rows(x, y)
  vdot(v$x, v$y) / vdot(v$y, v$y) * v$y
}

#' @keywords internal
vreject <- function(x, y) {
  v <- .recycle_rows(x, y)
  v$x - vproject(v$x, v$y)
}

#' @export
#' @rdname vecmath
project <- function(x, y) UseMethod("project")

#' @export
project.default <- function(x, y) vproject(x, y)

#' @export
#' @rdname vecmath
project.spherical <- function(x, y) {
  stopifnot(.is_vector(x), .is_vector(y))
  vproject(Vec3(x), Vec3(y)) |> .same_class(x)
}

#' @export
#' @rdname vecmath
reject <- function(x, y) UseMethod("reject")

#' @export
reject.default <- function(x, y) vreject(x, y)

#' @export
#' @rdname vecmath
reject.spherical <- function(x, y) {
  stopifnot(.is_vector(x), .is_vector(y))
  vreject(Vec3(x), Vec3(y)) |> .same_class(x)
}

# Linear transformation --------------------------------------------------------

#' @keywords internal
vtransform <- function(x, A, norm = FALSE) {
  stopifnot(is.matrix(A), dim(A) == c(3, 3))
  
  xt <- tcrossprod(.as_rows(x), unclass(A)) # x %*% t(A)
  if (norm) vnorm(xt) else xt
}

#' @export
#' @rdname vecmath
transform_linear <- function(x, A, norm = FALSE) {
  stopifnot(.is_vector(x))
  if (is.Plane(x)) A <- t(solve(unclass(A))) # poles
  vtransform(Vec3(x), A, norm) |> .same_class(x)
}

# Rotation ---------------------------------------------------------------------

# Rodrigues' formula. `rotaxis` and `rotangle` have one element or one for each row of x
#' @keywords internal
vrotate <- function(x, rotaxis, rotangle) {
  n <- max(NROW(.as_rows(x)), NROW(.as_rows(rotaxis)), length(rotangle))
  if (!length(rotangle) %in% c(1L, n)) {
    stop("rotangle must have a single element, or one for each row of x or rotaxis", call. = FALSE)
  }
  
  v <- .recycle_rows(x, rotaxis)
  x <- v$x
  if (nrow(x) == 1L && n > 1L) x <- x[rep(1L, n), , drop = FALSE] # one vector, several angles
  
  rotaxis <- vnorm(v$y)
  vax <- vcross(rotaxis, x)
  res <- x + vax * sin(rotangle) + vcross(rotaxis, vax) * 2 * sin(rotangle / 2)^2 # Helmut
  
  # without rotation, the axis can be undefined (zero vector)
  none <- which(rep_len(rotangle, n) == 0)
  res[none, ] <- x[none, ]
  res
}

# Rotate x and y in opposite directions by half of the misfit, so that they are perpendicular
#' @keywords internal
v_orthogonalize <- function(x, y) {
  rotaxis <- vcross(x, y)
  rotangle <- (vangle(x, y) - pi / 2) / 2
  list(vrotate(x, rotaxis, rotangle), vrotate(y, rotaxis, -rotangle))
}

#' Vector Rotation
#'
#' @inheritParams geodesic-mean
#' @param rotaxis Axis of rotation given as object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`
#' (rotation about the pole). Can have any length. Either one axis or one for each row of `x`.
#' @param rotangle numeric. Angle of rotation in radians if `rotaxis` is a `"Vec3"` object, and in
#' degrees if `rotaxis` is a `"Line"`, `"Ray"` or `"Plane"` object (regardless of the class of `x`).
#' Either one angle or one for each row of `x`. If `x` has a single row, it is rotated by every angle.
#' Right-hand-rule convention: rotation is counterclockwise for positive angles.
#'
#' @seealso [defgrad_from_axisangle()]; [transform_linear()]
#'
#' @returns objects of same class as `x`
#' @name rotate
#'
#' @examples
#' vec1 <- Vec3(1, 0, 0)
#' vec2 <- Vec3(0, 0, 1)
#' rotate(vec1, vec2, pi / 2)
#'
#' # rotate a line by several angles
#' rotate(Line(120, 50), Line(10, 30), c(0, 45, 90))
#'
#' # rotate Fault data (sense of motion changes!)
#' rotate(simongomez[1:5, ], Ray(90, 10), 80)
NULL

#' @export
#' @rdname rotate
rotate <- function(x, rotaxis, rotangle) UseMethod("rotate")

#' @export
rotate.default <- function(x, rotaxis, rotangle) vrotate(x, rotaxis, rotangle)

#' @export
#' @rdname rotate
rotate.spherical <- function(x, rotaxis, rotangle) {
  stopifnot(.is_vector(x), .is_vector(rotaxis))
  if (!is.Vec3(rotaxis)) rotangle <- deg2rad(rotangle)
  vrotate(Vec3(x), Vec3(rotaxis), rotangle) |> .same_class(x)
}

#' @rdname rotate
#' @export
rotate.Pair <- function(x, rotaxis, rotangle) {
  n <- max(nrow(x), nrow(rotaxis), length(rotangle))
  if (nrow(x) == 1L && n > 1L) x <- x[rep(1L, n), ]
  
  pole <- rotate(Vec3(Plane(x)), rotaxis, rotangle)
  slip <- rotate(Vec3(Ray(x)), rotaxis, rotangle)
  
  p <- Plane(pole)
  l <- Line(slip)
  
  if (!is.Fault(x)) {
    res <- Pair(p[, 1], p[, 2], l[, 1], l[, 2])
  } else {
    # Slip is the movement of the hanging wall: down (1) or up (-1). If the
    # rotation overturns the plane, the former footwall is the new hanging wall,
    # which moves in the opposite direction.
    overturned <- pole[, 3] < -1e-12
    sense <- ifelse(xor(slip[, 3] < 0, overturned), -1, 1)
    
    # Horizontal slip is neither up nor down: keep the sense, and choose the
    # azimuth so that `Ray()` returns the direction of the movement
    flat <- abs(slip[, 3]) < 1e-12
    if (any(flat)) {
      sense[flat] <- x[flat, 5]
      move <- slip[flat, ] * ifelse(overturned[flat], -1, 1) * sense[flat]
      l[flat, 1] <- atan2d(move[, 2], move[, 1]) %% 360
      l[flat, 2] <- 0
    }
    res <- Fault(p[, 1], p[, 2], l[, 1], l[, 2], sense)
  }
  rownames(res) <- rownames(x)
  res
}

#' Rotate Vector From One Orientation To Another
#'
#' Helper function to rotate a vector from one orientation to an target
#' orientation by finding the rotation axis and angle.
#'
#' @inheritParams geodesic-mean
#' @param a Origin vector orientation, object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`
#' @param b Target vector orientation,  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`.
#'
#' @details The rotation is the shortest one from `a` to `b`. If either is a `"Line"` or `"Plane"`,
#' they are axes and the rotation is never more than 90 degrees, as in [angle()]. For opposite
#' vectors, the rotation axis is not unique, and an arbitrary one is used.
#'
#' @seealso [rotate()]
#'
#' @returns objects of same class as `x`
#' @name rotate-to
#' @keywords internal
#'
#' @examples
#' veca <- Vec3(1, 0, 0)
#' vecb <- Vec3(0, 0, 1)
#' rotate_ab(example_planes[1, ], veca, vecb)
NULL

#' @rdname rotate-to
#' @export
rotate_ab <- function(x, a = x, b) {
  stopifnot(.is_vector(a), .is_vector(b))
  v <- .recycle_rows(vnorm(Vec3(a)), vnorm(Vec3(b)))
  va <- v$x
  vb <- v$y
  
  if (.is_axis(a) || .is_axis(b)) {
    flip <- which(vdot(va, vb) < 0)
    vb[flip, ] <- -vb[flip, ]
  }
  
  rotaxis <- vcross(va, vb)
  parallel <- which(vlength(rotaxis) < 1e-12)
  rotaxis[parallel, ] <- .perpendicular(va[parallel, , drop = FALSE])
  
  rotate(x, as.Vec3(rotaxis), vangle(va, vb))
}

#' @rdname rotate-to
#' @export
rotate_to <- function(x, b) rotate_ab(x, x, b)

# Any vector perpendicular to x: cross product with the most distant coordinate axis
#' @keywords internal
.perpendicular <- function(x) {
  x <- .as_rows(x)
  vcross(x, diag(3)[max.col(-abs(x), ties.method = "first"), , drop = FALSE])
}

#' @keywords internal
rotm_fisher <- function(colat, lon, angle) {
  theta <- deg2rad(colat)
  phi <- deg2rad(lon)
  psi <- deg2rad(angle)
  
  cbind(
    c(
      cos(theta) * cos(phi) * cos(psi) - sin(phi) * sin(psi),
      -cos(theta) * cos(phi) * sin(psi) - sin(phi) * cos(psi),
      sin(theta) * cos(phi)
    ),
    c(
      cos(theta) * sin(phi) * cos(psi) + cos(phi) * sin(psi),
      -cos(theta) * sin(phi) * sin(psi) + cos(phi) * cos(psi),
      sin(theta) * sin(phi)
    ),
    c(
      -sin(theta) * cos(psi),
      sin(theta) * sin(psi),
      cos(theta)
    )
  )
}

# Antipodes --------------------------------------------------------------------

#' Antipode Vector
#'
#' Returns the opposite vector
#'
#' @param x a spherical object
#' @param ... arguments passed to function call
#' @returns object of same class as `x`. Lines, planes, and pairs have no direction and are
#' returned unchanged. The antipode of a `"Fault"` has the opposite slip, i.e. the opposite sense.
#' @name antipode
#' @examples
#' Line(120, 55) |> antipode()
#' Ray(120, 55) |> antipode()
#' Fault(120, 50, 120, 50, sense = 1) |> antipode()
NULL

#' @rdname antipode
#' @export
antipode <- function(x, ...) UseMethod("antipode")

#' @rdname antipode
#' @export
antipode.default <- function(x, ...) -x

#' @rdname antipode
#' @export
antipode.Line <- function(x, ...) x

#' @rdname antipode
#' @export
antipode.Plane <- function(x, ...) x

#' @rdname antipode
#' @export
antipode.Pair <- function(x, ...) x

#' @rdname antipode
#' @export
antipode.Ray <- function(x, ...) {
  x[, 1] <- (x[, 1] + 180) %% 360
  x[, 2] <- -x[, 2]
  x
}

#' @rdname antipode
#' @export
antipode.Fault <- function(x, ...) {
  x[, 5] <- -x[, 5]
  x
}

#' Antipodal Map Sending Upper-Hemisphere Rays to the Lower Hemisphere.
#'
#' Negates any vector that points upward, i.e. with negative `z`-component (`z` is positive
#' down). Used in lower-hemisphere plots.
#'
#' @param v object of class `'Vec3'`, where the
#'  rows are the observations and the columns are the Cartesian coordinates.
#' @return object of class `'Vec3'`
#' @export
#' @keywords internal
#' @examples
#' v <- rbind(Vec3(1, 0, -1), Vec3(1, 0, 1))
#' v_lower(v)
v_lower <- function(v) {
  stopifnot(is.Vec3(v))
  ifelse(v[, 3] < 0, -1, 1) * v
}

# Interpolation ----------------------------------------------------------------

#' Spherical Linear Interpolation (Slerp)
#'
#' Returns the spherical linear interpolation of points between two vectors
#'
#' @param x0,x1 objects of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"` for the first
#' and the last points of the to be interpolated arc. Each must be a single vector.
#' @param t numeric. Interpolation factor(s) (`t = [0, 1]`).
#' @param axial logical. If `TRUE`, `x0` and `x1` are axes and the path is the shorter way
#' between them (never more than 90 degrees). If `FALSE`, the path connects the directed
#' vectors (up to 180 degrees). By default (`NULL`), the path is axial if either is a `"Line"`
#' or `"Plane"`, as in [angle()] and [stereo_segment()].
#' @param ... not used.
#'
#' @note For opposite vectors, the path is not unique. An arbitrary one is returned with a warning.
#'
#' @name slerp
#'
#' @returns object of class `x0` with one row for each `t`
#'
#' @details
#' A Slerp path is the spherical geometry equivalent of a path along a line
#' segment in the plane; a great circle is a spherical geodesic. The Slerp
#' formula is derived from the spherical law of sines. The formula for Slerp between
#' two unit vectors `x0` and `x1` is:
#' \deqn{\text{Slerp}(x_0, x_1; t) = \frac{sin((1 - t) \theta)}{sin(\theta)} x_0 + \frac{sin(t \theta)}{sin(\theta)} x_1}
#' where the angle \eqn{\theta} is the angle between `x0` and `x1`, and `t` is
#' the interpolation factor (ranging from 0 to 1), i.e. the fraction along the
#' geodesic path between `x0` and `x1` for which interpolated vector will be calculated.
#'
#' @seealso [stereo_segment()] for plotting the Slerp path as a line
#'
#' @examples
#' x0 <- Line(120, 7)
#' x1 <- Line(10, 13)
#' t <- seq(0, 1, .05)
#' xslerp <- slerp(x0, x1, t)
#'
#' plot(xslerp, col = assign_col(t))
#' points(rbind(x0, x1))
NULL

#' @rdname slerp
#' @export
slerp <- function(x0, x1, t, ...) UseMethod("slerp")

#' @rdname slerp
#' @export
slerp.default <- function(x0, x1, t, ...) {
  x0 <- .as_rows(x0)
  x1 <- .as_rows(x1)
  stopifnot(nrow(x0) == 1, nrow(x1) == 1, is.numeric(t), t >= 0, t <= 1)
  
  theta <- vangle(x0, x1)
  if (isTRUE(pi - theta < 1e-8)) {
    warning("The path between opposite vectors is not unique")
    return(slerp.default(x0, vnorm(.perpendicular(x0)) * vlength(x0), t = pmin(2 * t, 1)) * (t <= 0.5) +
             slerp.default(vnorm(.perpendicular(x0)) * vlength(x0), x1, t = pmax(2 * t - 1, 0)) * (t > 0.5))
  }
  
  if (isTRUE(theta < 1e-8)) { # (almost) identical vectors
    w0 <- 1 - t
    w1 <- t
  } else {
    w0 <- sin((1 - t) * theta) / sin(theta)
    w1 <- sin(t * theta) / sin(theta)
  }
  w0 %*% x0 + w1 %*% x1
}

#' @rdname slerp
#' @export
slerp.spherical <- function(x0, x1, t, axial = NULL, ...) {
  stopifnot(.is_vector(x0), .is_vector(x1))
  if (is.null(axial)) axial <- .is_axis(x0) || .is_axis(x1)
  
  v0 <- .as_rows(Vec3(x0))
  v1 <- .as_rows(Vec3(x1))
  if (axial && isTRUE(vdot(v0, v1) < 0)) v1 <- -v1
  
  slerp.default(v0, v1, t) |> .same_class(x0)
}

#' @rdname slerp
#' @export
slerp.Pair <- function(x0, x1, t, ...) {
  stop("Not implemented for Pair objects.")
}
