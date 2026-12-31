## input/output is cartesian vector (3-column vectors) and input/output angles in radians

#' Vector Algebra
#'
#' @param x,y objects of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
#'  rows are the observations and the columns are the coordinates.
#' @param A numeric 3x3 matrix. Transformation matrix.
#' @param norm logical. If `TRUE`, the transformed vectors are normalized to unit length.
#' @param ... arguments passed to function call
#'
#' @details
#' \describe{
#' \item{`vector_length()`}{the length of a vector: \eqn{||x|| = \sqrt{x_1^2 + x_2^2 + x_3^2}}}
#' \item{`vector_norm()`}{the normalized vector: \eqn{\hat{x} = \frac{x}{||x||}}}
#' \item{`crossprod()`}{the cross-product of two vectors, i.e. the vector perpendicular to the 2 vectors. If `y = NULL` is taken to be the sam,e vector as `x`: \deqn{x \times y = (x_2 y_3 - x_3 y_2, x_3 y_1 - x_1 y_3, x_1 y_2 - x_2 y_1)}}.
#' \item{`dotprod()`}{the dot product of two vectors: \eqn{x \cdot y = x_1 y_1 + x_2 y_2 + x_3 y_3}}
#' \item{`angle()`}{angle between two vectors:  \eqn{\theta = \arccos{\frac{x \cdot y}{||x|| \, ||y||}}}}
#' \item{`project()`}{projection of one vector onto the other (changes the vector length of second vector, unless their are unit vectors):
#' \deqn{proj_y(x) = \frac{x \cdot y}{||y||^2} y}}
#' \item{`transform_linear()`}{Linear transformation of a vector by a 3x3 matrix: \eqn{x' = A x}}
#' }
#'
#' @returns objects of same class as `x`, i.e. one of `"Vec3"`, `"Line"`, `"Ray"` or
#' `"Plane"`. `vector_length()` and `%*%` return a real number. `angle()`
#' returns a numeric angle (in degrees, unless `x` is class `"Vec3"`).
#' @name vecmath
#'
#' @examples
#' vec1 <- Vec3(1, 0, 0)
#' vec2 <- Vec3(0, 0, 1)
#'
#' vector_length(vec1) # length of a vector
#' crossprod(vec1, vec2) # cross product
#' dotprod(vec1, vec2) # dot product
#' project(vec1, vec2) # projection of a vector
#' transform_linear(vec1, matrix(runif(9), 3, 3)) # linear transformation
NULL

#' @keywords internal
#' @importFrom Rfast rowsums
vlength <- function(x) {
  # res <- sqrt(x[, 1]^2 + x[, 2]^2 + x[, 3]^2) # length of a vector
  res <- sqrt(rowSums(x^2))
  unname(res)
}

#' @export
#' @rdname vecmath
vector_length <- function(x) {
  vlength(Vec3(x))
}

#' @keywords internal
vsum <- function(x) {
  matrix(
    c(sum(x[, 1]), sum(x[, 2]), sum(x[, 3])), # vector sum
    ncol = 3,
    dimnames = list(
      rn = rownames(x),
      cn = c("x", "y", "z")
    )
  )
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


#' @keywords internal
vscale <- function(x, l) {
  l / vnorm(x) * x
}


#' @keywords internal
vcross <- function(x, y) {
  matrix(
    c(
      x[, 2] * y[, 3] - x[, 3] * y[, 2],
      x[, 3] * y[, 1] - x[, 1] * y[, 3],
      x[, 1] * y[, 2] - x[, 2] * y[, 1]
    ),
    ncol = 3,
    dimnames = list(
      rn = rownames(x),
      cn = c("x", "y", "z")
    )
  )
}

#' @rdname vecmath
#' @exportS3Method base::crossprod
crossprod.Vec3 <- function(x, y = NULL, ...) {
  xv <- unclass(x)
  yv <- if (is.null(y)) xv else unclass(Vec3(y))

  as.Vec3(vcross(xv, yv))
}

#' @rdname vecmath
#' @exportS3Method base::crossprod
crossprod.Line <- function(x, y = NULL, ...) crossprod.Vec3(Vec3(x), y, ...) |> Line()

#' @rdname vecmath
#' @exportS3Method base::crossprod
crossprod.Ray <- function(x, y = NULL, ...) crossprod.Vec3(Vec3(x), y, ...) |> Ray()

#' @rdname vecmath
#' @exportS3Method base::crossprod
crossprod.Plane <- function(x, y = NULL, ...) crossprod.Vec3(Vec3(x), y, ...) |> Plane()

#' @keywords internal
vdot <- function(x, y) {
  # equivalent to: x %*% t(y)
  res <- x[, 1] * y[, 1] + x[, 2] * y[, 2] + x[, 3] * y[, 3]
  # res <- sum(t(x) * t(y))
  # res <- rowSums(x * y)
  # res <- Rfast::rowsums(x * y)
  unname(res)
}

#' @keywords internal
#' @export
#' @rdname vecmath
dotprod <- function(x, y) {
  e1 <- Vec3(x) |> unclass()
  e2 <- Vec3(y) |> unclass()

  vdot(e1, e2)
}


#' @keywords internal
vrotate <- function(x, rotaxis, rotangle) {
  rotaxis <- vnorm(rotaxis)
  vax <- vcross(rotaxis, x)
  x + vax * sin(rotangle) + vcross(rotaxis, vax) * 2 * (sin(rotangle / 2))^2 # Helmut
}


#' @keywords internal
vangle <- function(x, y, axial = FALSE) {
  if (is.null(dim(x))) x <- matrix(x, ncol = 3)
  if (is.null(dim(y))) y <- matrix(y, ncol = 3)
  
  nx <- nrow(x)
  ny <- nrow(y)
  if (nx != ny && nx != 1L && ny != 1L) {
    stop("x and y must have the same number of rows, or one of them a single row")
  }
  
  x <- x / sqrt(rowSums(x^2))
  y <- y / sqrt(rowSums(y^2))
  
  d <- vdot(x, y)
  if (isTRUE(axial)) d <- abs(d)
  acos(pmin(pmax(d, -1), 1))
}


#' Angle between vectors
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
angle.matrix <- function(x, y, axial = FALSE, ...) vangle(x, y, axial = axial)

#' @export
#' @rdname vector-angle
angle.spherical <- function(x, y, axial = NULL, ...) {
  is_sph <- function(z) is.Line(z) || is.Plane(z) || is.Ray(z)
  ok <- function(z) is.Vec3(z) || is_sph(z)
  stopifnot(ok(x), ok(y))
  
  if (is.null(axial)) {
    axial <- is.Line(x) || is.Plane(x) || is.Line(y) || is.Plane(y)
  }
  
  res <- vangle(unclass(Vec3(x)), unclass(Vec3(y)), axial = axial)
  
  if (is_sph(x) || is_sph(y)) rad2deg(res) else res
}


angle_smallcircle <- function(x, y, axis) {
  x <- Vec3(x)
  y <- Vec3(y)
  axis <- Vec3(axis)
  gsx <- crossprod(x, axis)
  gsy <- crossprod(y, axis)
  angle(gsx, gsy) # in radians
}

#' @keywords internal
vproject_length <- function(x, y) {
  xn <- vnorm(x)
  yn <- vnorm(y)
  vdot(xn, yn)
}

#' @export
#' @rdname vecmath
project <- function(x, y) UseMethod("project")

#' @export
project.default <- function(x, y) vproject(x, y)


#' @keywords internal
vproject <- function(x, y) {
  vproject_length(x, y) * y
}

#' @export
#' @rdname vecmath
project.spherical <- function(x, y) {
  stopifnot(is.Vec3(x) | is.Line(x) | is.Plane(x) | is.Ray(x))
  xv <- Vec3(x) |> unclass()
  yv <- Vec3(y) |> unclass()
  xy <- vproject(xv, yv) |> Vec3()

  if (is.Line(x)) {
    Line(xy)
  } else if (is.Plane(x)) {
    Plane(xy)
  } else if (is.Ray(x)) {
    Ray(x)
  } else {
    xy
  }
}


#' @keywords internal
vreject <- function(x, y) {
  x - vproject(x, y)
}

#' @export
#' @rdname vecmath
reject <- function(x, y) UseMethod("reject")

#' @export
#' @rdname vecmath
reject.default <- function(x, y) vreject(x, y)


#' @export
#' @method reject spherical
reject.spherical <- function(x, y) {
  stopifnot(is.Vec3(x) | is.Line(x) | is.Plane(x) | is.Ray(x))
  xv <- Vec3(x) |> unclass()
  yv <- Vec3(y) |> unclass()
  xy <- vproject(xv, yv) |> Vec3()
  rej <- xv - xy

  if (is.Line(x)) {
    Line(rej)
  } else if (is.Plane(x)) {
    Plane(rej)
  } else if (is.Ray(x)) {
    Ray(rej)
  } else {
    rej
  }
}

#' @keywords internal
v_orthogonalize <- function(x, y) {
  # Early exit if already orthogonal
  if (abs(vdot(x, y)) < 1e-4) {
    return(list(x, y))
  }

  # Compute orthogonalization:
  r <- vnorm(vcross(x, y)) # rotation axis
  a <- vnorm(x) # first basis
  b <- vcross(r, a) # second basis

  # Project x and y into the rotation coordinate system:
  rv1 <- c(vdot(r, x), vdot(a, x), vdot(b, x))
  rv2 <- c(vdot(r, y), vdot(a, y), vdot(b, y))

  # Compute the correction angle:
  ang <- acos(vdot(rv1, rv2))
  ang_correction <- (pi / 2 - ang) / 2

  # Rotate in opposite directions around r:
  rw1 <- vrotate(rv1, r, -ang_correction)
  rw2 <- vrotate(rv2, r, ang_correction)

  # Transform back to NED:
  w1 <- r * rw1[1] + a * rw1[2] + b * rw1[3]
  w2 <- r * rw2[1] + a * rw2[2] + b * rw2[3]

  list(w1, w2)
}


#' @keywords internal
vtransform <- function(x, A, norm = FALSE) {
  stopifnot(is.matrix(A) & dim(A) == c(3, 3))

  # xt <- x %*% t(A)
  xt <- tcrossprod(x, A)
  # xt <- t(A %*% t(x))
  # xt <- t(vdot(A, x))
  if (norm) xt <- vnorm(xt)
  return(xt)
}

#' @export
#' @rdname vecmath
transform_linear <- function(x, A, norm = FALSE) {
  stopifnot(is.Vec3(x) | is.Line(x) | is.Plane(x) | is.Ray(x))
  x <- Vec3(x) |> unclass()
  xt <- vtransform(x, A, norm) |> Vec3()

  if (is.Line(x)) {
    Line(xt)
  } else if (is.Plane(x)) {
    Plane(xt)
  } else if (is.Ray(x)) {
    Ray(xt)
  } else {
    xt
  }
}

#' @keywords internal
v_antipode <- function(x) {
  -x
}

#' Vector Rotation
#'
#' @inheritParams geodesic-mean
#' @param rotaxis Axis of rotation given as object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`.
#' @param rotangle Angle of rotation in radians for `"Vec3"` objects and in degrees for `"Line"`, `"Ray"` and `"Plane"` objects.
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
#' # rotate Fault data (sense of motion changes!)
#' rotate(simongomez[1:5, ], Ray(90, 10), 80)
NULL

#' @export
#' @rdname rotate
rotate <- function(x, rotaxis, rotangle) UseMethod("rotate")

#' @export
rotate.default <- function(x, rotaxis, rotangle) vrotate(x, rotaxis, rotangle)

rotate_Vec3_helper <- function(x, rotaxis, rotangle) {
  rot <- defgrad_from_axisangle(rotaxis, rotangle)
  transform_linear(x, rot)
}

#' @export
#' @rdname rotate
#' @method rotate Vec3
rotate.Vec3 <- function(x, rotaxis, rotangle) {
  n <- length(rotangle)
  stopifnot(nrow(rotaxis) == n)
  if (n > 1) {
    rot_list <- lapply(seq_len(n), function(i) {
      rotate_Vec3_helper(x[i, ], rotaxis[i, ], rotangle[i])
    })
    do.call(rbind, rot_list)
  } else {
    rotate_Vec3_helper(x, rotaxis, rotangle)
  }
}

#' @export
#' @rdname rotate
#' @method rotate Ray
rotate.Ray <- function(x, rotaxis, rotangle) {
  Vec3(x) |>
    rotate.Vec3(rotaxis, rotangle) |>
    Ray()
}

#' @export
#' @rdname rotate
#' @method rotate Line
rotate.Line <- function(x, rotaxis, rotangle) {
  Vec3(x) |>
    rotate.Vec3(rotaxis, rotangle) |>
    Line()
}

#' @export
#' @rdname rotate
#' @method rotate Plane
rotate.Plane <- function(x, rotaxis, rotangle) {
  Vec3(x) |>
    rotate.Vec3(rotaxis, rotangle) |>
    Plane()
}


#' @rdname rotate
#' @method rotate Pair
#' @export
rotate.Pair <- function(x, rotaxis, rotangle) {
  pole <- rotate.Vec3(Vec3(Plane(x)), rotaxis, rotangle)
  slip <- rotate.Vec3(Vec3(Ray(x)), rotaxis, rotangle)
  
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
  rotaxis <- crossprod(a, b)
  rotangle <- angle(a, b)
  rotate(x, rotaxis, rotangle)
}

#' @rdname rotate-to
#' @export
rotate_to <- function(x, b) {
  a <- x
  rotaxis <- crossprod(a, b)
  rotangle <- angle(a, b)
  rotate(x, rotaxis, rotangle)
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


#' Antipode Vector
#'
#' Returns the opposite vector
#'
#' @param x a spherical object
#' @param ... arguments passed to function call
#' @name antipode
#' @examples
#' Line(120, 55) |> antipode()
#' Ray(120, 55) |> antipode()
NULL

#' @rdname antipode
#' @export
antipode <- function(x, ...) UseMethod("antipode")

#' @rdname antipode
#' @export
antipode.default <- function(x, ...) v_antipode(x)

#' @rdname antipode
#' @export
antipode.Vec3 <- function(x, ...) v_antipode(x)


#' @rdname antipode
#' @export
antipode.Line <- function(x, ...) {
  x
}

#' @rdname antipode
#' @export
antipode.Ray <- function(x, ...) {
  Ray(x[, 1] + 180, -x[, 2])
}

#' @rdname antipode
#' @export
antipode.Plane <- function(x, ...) {
  Plane(x[, 1] + 180, -x[, 2])
}

#' @rdname antipode
#' @export
antipode.Pair <- function(x, ...) {
  x
}

#' @rdname antipode
#' @export
antipode.Fault <- function(x, ...) {
  Fault(
    x[, 1] + 180, -x[, 2],
    x[, 3] + 180, -x[, 4],
    -x[, 5]
  )
}


#' Antipodal Map Sending Upper-Hemisphere Rays to the Lower Hemisphere.
#'
#' Negates any vector with positive `z`-component. Used in lower-hemisphere plots.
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
  f <- ifelse(v[, 3] <= 0, 1, -1)
  f * v
}


#' Spherical Linear Interpolation (Slerp)
#'
#' Returns the spherical linear interpolation of points between two vectors
#'
#' @param x0,x1 objects of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"` for the first
#' and the last points of the to be interpolated arc.
#' @param t numeric. Interpolation factor(s) (`t = [0, 1]`).
#'
#' @note For non-unit vectors the interpolation is not uniform.
#'
#' @name slerp
#'
#' @returns object of class `x0`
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
slerp <- function(x0, x1, t) UseMethod("slerp")

#' @rdname slerp
#' @export
slerp.default <- function(x0, x1, t) {
  stopifnot(is.numeric(t), all(t >= 0 & t <= 1))
  
  theta <- vangle(x0, x1)
  if (theta < 1e-8) return((1 - t) * x0 + t * x1) # (almost) identical vectors
  if (pi - theta < 1e-8) warning("The path between opposite vectors is not defined")
  
  (sin((1 - t) * theta) * x0 + sin(t * theta) * x1) / sin(theta)
}

#' @rdname slerp
#' @export
slerp.Plane <- function(x0, x1, t) {
  slerp.Vec3(Vec3(x0), Vec3(x1), t) |> Plane()
}

#' @rdname slerp
#' @export
slerp.Vec3 <- function(x0, x1, t) {
  stopifnot(is.numeric(t), all(t >= 0), all(t <= 1))
  vx0 <- unclass(x0)
  vx1 <- unclass(x1)

  sapply(t, function(i) {
    slerp.default(vx0, vx1, t = i)
  }) |>
    t() |>
    rbind() |>
    as.Vec3()
}

#' @rdname slerp
#' @export
slerp.Line <- function(x0, x1, t) {
  slerp.Vec3(Vec3(x0), Vec3(x1), t) |> Line()
}

#' @rdname slerp
#' @export
slerp.Ray <- function(x0, x1, t) {
  slerp.Vec3(Vec3(x0), Vec3(x1), t) |> Ray()
}

#' @rdname slerp
#' @export
slerp.Pair <- function(x0, x1, t) {
  stop("Not implemented for Pair objects.")
}
