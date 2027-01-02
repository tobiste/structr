#' @keywords internal
roty3 <- function(deg) {
  theta <- deg2rad(deg)
  c <- cos(theta)
  s <- sin(theta)
  
  matrix(c(
    c, 0, -s,
    0, 1,  0,
    s, 0,  c
  ), nrow = 3, byrow = TRUE)
}

#' @keywords internal
rotz3 <- function(deg) {
  theta <- deg2rad(deg)
  c <- cos(theta)
  s <- sin(theta)
  
  matrix(c(
    c, s, 0,
    -s, c, 0,
    0, 0, 1
  ), nrow = 3, byrow = TRUE)
}


#' @keywords internal
.fix_inc <- function(az, inc) {
  theta <- deg2rad(inc %% 360)
  si <- sin(theta)
  co <- cos(theta)
  cbind(
    az = (az + 180 * (si * co < 0)) %% 360,
    inc = atan2d(abs(si), abs(co))
  )
}


#' Projections of Spherical Data
#'
#' Transformation of spherical coordinates into the equal-angle (Wulff or "stereographic") 
#' or equal-area (Lambert or Schmidt) projection
#'
#' @param az,inc numeric vectors. Azimuth and Inclination in degrees.
#' @param upper.hem logical. Whether the projection is shown for upper
#' hemisphere (`TRUE`) or lower hemisphere (`FALSE`). Defaults to
#'   `getOption("structr.upper.hem")`.
#' @param fix logical. Whether coordinates should always plot in one hemisphere?
#' If `FALSE`, directions pointing into the other hemisphere plot outside of the net.
#' @inheritParams stereoplot
#'
#' @returns two-column matrix with the transformed coordinates
#' 
#' @details
#' In the equations below, \eqn{\theta} is the angle between the vector and the
#' centre of the net, i.e. \eqn{\theta = 90^\circ - \mathrm{inc}}{theta = 90 - inc}
#' for the lower hemisphere and \eqn{\theta = 90^\circ + \mathrm{inc}}{theta = 90 + inc}
#' for the upper hemisphere, \eqn{\phi} is the azimuth measured clockwise from
#' north, and \eqn{r} is the radius of the net (`radius`). A point with the polar
#' coordinates \eqn{(\rho, \psi)}{(rho, psi)} is plotted at
#' \deqn{x = \rho \sin{\psi}, \quad y = \rho \cos{\psi}}{x = rho sin(psi), y = rho cos(psi)}
#'
#' ## Wulff, or "stereographic", projection
#' **Definition** \eqn{\rho = r \tan{\frac{\theta}{2}}}{rho = r tan(theta/2)},
#' \eqn{\psi = \phi}{psi = phi}, \eqn{0 \le \rho \le r}{0 <= rho <= r}, and
#' \eqn{0 \le \psi < 2\pi}{0 <= psi < 2 pi}.
#'
#' **Properties** This is an equal-angle projection: great and small circles project as circular
#' arcs, hence, for example, a contour plot of a unimodal data set which exhibits
#' circular contours following projection onto a Wulff net indicates that the data
#' are isotropic about their preferred direction.
#'
#' ## Lambert, or Schmidt, projection
#' **Definition** \eqn{\rho = r \sqrt{2} \sin{\frac{\theta}{2}}}{rho = r sqrt(2) sin(theta/2)},
#' \eqn{\psi = \phi}{psi = phi}, \eqn{0 \le \rho \le r}{0 <= rho <= r}, and
#' \eqn{0 \le \psi < 2\pi}{0 <= psi < 2 pi}.
#'
#' **Properties** This is an equal-area projection: equal areas on the surface of the sphere map
#' to equal areas on the plane of projection. Hence, densities of points are
#' preserved, an important consideration when using contoured densities.
#'
#' Note that Fisher et al. (1987) define this projection as
#' \eqn{\rho = 2 \sin{\frac{\theta}{2}}}{rho = 2 sin(theta/2)} with
#' \eqn{0 \le \rho \le \sqrt{2}}{0 <= rho <= sqrt(2)}, which corresponds to
#' \eqn{r = \sqrt{2}}{r = sqrt(2)}. Here, the projection is scaled so that both
#' nets have the same radius.
#'
#' 
#' @references
#' Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). *Statistical Analysis
#' of Spherical Data*. Cambridge University Press.
#'
#' @seealso [structr-options]
#'
#' @export
#'
#' @examples
#' stereo_coords(90, 10)
#' stereo_coords(90, 10, earea = TRUE, upper.hem = TRUE)
stereo_coords <- function(az, inc, upper.hem = NULL, earea = NULL, radius = NULL, fix = TRUE) {
  earea <- earea %||% getOption("structr.earea")
  upper.hem <- upper.hem %||% getOption("structr.upper.hem")
  radius <- radius %||% getOption("structr.radius")
  
  # angle from the centre of the net (straight up or straight down)
  theta <- if (upper.hem) 90 + inc else 90 - inc
  if (fix) {
    folded <- .fix_inc(az, theta)
    az <- folded[, "az"]
    theta <- folded[, "inc"]
  }
  
  half <- deg2rad(theta) / 2
  rho <- radius * if (earea) sqrt(2) * sin(half) else tan(half)
  cbind(x = rho * sin(deg2rad(az)), y = rho * cos(deg2rad(az)))
}

# Which rows have a complete orientation? (the sense of a fault may be missing)
#' @keywords internal
.complete_rows <- function(x) {
  x <- unclass(x)
  stats::complete.cases(x[, seq_len(min(ncol(x), 4)), drop = FALSE])
}

# Unit vectors (n x 3 matrix, no class) of any spherical object. Planes and
# pairs are represented by the pole to the plane. Incomplete rows stay in the
# matrix as NA, so that colors, labels etc. still match the rows of `x`. They are
# skipped when plotting.
#' @keywords internal
.stereo_vec <- function(x) {
  stopifnot(is.spherical(x))
  ok <- .complete_rows(x)
  if (is.Pair(x)) x <- Plane(x)
  v <- matrix(NA_real_, nrow(x), 3)
  if (any(ok)) v[ok, ] <- vnorm(unclass(Vec3(x[ok, ])))
  v
}

# Azimuth and plunge of any spherical object (n x 2 matrix, no class), with NA
# in incomplete rows as in .stereo_vec()
#' @keywords internal
.stereo_line <- function(x) {
  stopifnot(is.spherical(x))
  ok <- .complete_rows(x)
  if (is.Pair(x)) x <- Plane(x)
  l <- matrix(NA_real_, nrow(x), 2)
  if (any(ok)) l[ok, ] <- unclass(Line(x[ok, ]))
  l
}

# Projected coordinates of any spherical object (NA for incomplete rows)
#' @keywords internal
.stereo_xy <- function(x, upper.hem = NULL, earea = NULL, radius = NULL) {
  l <- .stereo_line(x)
  stereo_coords(l[, 1], l[, 2], upper.hem = upper.hem, earea = earea, radius = radius)
}

# Cuts a path on the sphere where it crosses the horizontal plane.
#
# v: n x 3 matrix of successive unit vectors; closed: is the path a ring?
# Returns a list of paths, each with `v` (vectors) and `side` (1 for the lower
# and -1 for the upper hemisphere). The crossing points are added, so that all
# pieces end exactly on the primitive circle.
#' @keywords internal
.split_hemispheres <- function(v, closed = FALSE) {
  v <- unname(v)
  n <- nrow(v)
  if (closed && n > 1 && sum((v[1, ] - v[n, ])^2) < 1e-16) {
    v <- v[-n, , drop = FALSE]
    n <- n - 1
  }
  
  s <- sign(v[, 3]) * (abs(v[, 3]) > 1e-12)
  known <- which(s != 0)
  if (length(known) == 0) {
    s[] <- 1
  } else {
    # horizontal vectors belong to the hemisphere of the vector before them
    before <- findInterval(seq_along(s), known)
    before[before == 0] <- if (closed) length(known) else 1
    s <- s[known[before]]
  }
  
  if (closed) {
    cut <- which(s != s[c(seq_len(n)[-1], 1)])
    if (length(cut) == 0) return(list(list(v = v[c(seq_len(n), 1), ], side = s[1])))
    # start the ring right before a crossing
    i <- c(cut[1]:n, seq_len(cut[1]))
    v <- v[i, ]
    s <- s[i]
    n <- n + 1
  }
  
  cut <- which(diff(s) != 0)
  z <- v[, 3]
  crossing <- v[cut, , drop = FALSE] + z[cut] / (z[cut] - z[cut + 1]) *
    (v[cut + 1, , drop = FALSE] - v[cut, , drop = FALSE])
  crossing[, 3] <- 0
  crossing <- crossing / sqrt(rowSums(crossing^2))
  
  first <- c(1, cut + 1)
  last <- c(cut, n)
  k <- length(first)
  pieces <- lapply(seq_len(k), function(i) {
    list(
      v = rbind(
        if (i > 1) crossing[i - 1, ],
        v[first[i]:last[i], , drop = FALSE],
        if (i < k) crossing[i, ]
      ),
      side = s[first[i]]
    )
  })
  
  if (closed) {
    # the first piece is only the start point, which is also the last point
    pieces <- pieces[-1]
    m <- length(pieces)
    pieces[[m]]$v <- rbind(pieces[[m]]$v, crossing[1, ])
  }
  pieces
}

# Projects one piece of .split_hemispheres()
#' @keywords internal
.project_piece <- function(piece, upper.hem, earea, radius) {
  # antipode, if the piece is not in the displayed hemisphere
  v <- piece$v * piece$side * if (upper.hem) -1 else 1
  stereo_coords(
    atan2d(v[, 2], v[, 1]), asind(pmin(pmax(v[, 3], -1), 1)),
    upper.hem = upper.hem, earea = earea, radius = radius, fix = FALSE
  )
}

# Draws a path of unit vectors. Rows with NA interrupt the path.
#' @keywords internal
.draw_path <- function(v, upper.hem = NULL, earea = NULL, radius = NULL, closed = FALSE, ...) {
  upper.hem <- upper.hem %||% getOption("structr.upper.hem")

  # missing vectors interrupt the path
  ok <- stats::complete.cases(v)
  if (!any(ok)) return(invisible(cbind(x = NA_real_, y = NA_real_)))
  runs <- split(which(ok), cumsum(!ok)[ok])
  pieces <- lapply(runs, function(i) .split_hemispheres(v[i, , drop = FALSE], closed && all(ok)))

  crds <- lapply(
    unlist(pieces, recursive = FALSE, use.names = FALSE), .project_piece,
    upper.hem = upper.hem, earea = earea, radius = radius
  )
  # pieces are separated by NA
  crds <- do.call(rbind, lapply(crds, rbind, NA))
  crds <- crds[-nrow(crds), , drop = FALSE]
  graphics::lines(crds[, "x"], crds[, "y"], ...)
  invisible(crds)
}

# Fills a ring of unit vectors. `inside` is a vector within the ring. The ring
# must not be larger than a hemisphere.
#' @keywords internal
.fill_ring <- function(v, inside, upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  upper.hem <- upper.hem %||% getOption("structr.upper.hem")
  pieces <- .split_hemispheres(v, closed = TRUE)
  
  for (p in pieces) {
    if (length(pieces) > 1) {
      # close the piece along the primitive circle, the short way
      ends <- atan2(p$v[c(nrow(p$v), 1), 2], p$v[c(nrow(p$v), 1), 1])
      turn <- (ends[2] - ends[1] + pi) %% (2 * pi) - pi
      if (abs(turn) > pi - 1e-6) {
        # both ways are equally long: take the one on the side of `inside`
        mid <- ends[1] + turn / 2
        if (sum(c(cos(mid), sin(mid)) * inside[1:2]) < 0) turn <- turn - sign(turn) * 2 * pi
      }
      a <- ends[1] + turn * seq(0, 1, length.out = 181)
      p$v <- rbind(p$v, cbind(cos(a), sin(a), 0))
    }
    crds <- .project_piece(p, upper.hem, earea, radius)
    graphics::polygon(crds[, "x"], crds[, "y"], ...)
  }
  invisible(NULL)
}


#' Stereographic Projection of Lines and Planes
#'
#' Visualization of lines, planes in a stereographic projection.
#'
#' @inheritParams geodesic_mean
#' @inheritParams stereo_coords
#' @param col color
#' @param pch plotting character
#' @param lab character. text labels
#' @param text.pos position for labels
#' @param cex character expansion of the points
#' @param ... optional graphical parameters passed to [graphics::points()]
#' @note `"Plane"`, `"Pair"`, and `"Fault"` objects will be displayed as pole to the plane (only).
#'
#' Rows of `x` with missing values are omitted. Arguments with one value for each row,
#' such as `col`, `pch`, or `lab`, still refer to the rows of the original `x`.
#' @importFrom graphics points text
#'
#' @family stereo-plot
#'
#' @return two-column matrix of the stereographic or equal-area coordinates
#'
#' @export
#' @examples
#' stereoplot()
#' stereo_point(Line(c(90, 80), c(10, 75)), lab = c("L1", "L2"))
#' stereo_point(Plane(120, 30), lab = "P", col = "red")
stereo_point <- function(x, col = 1, pch = 20, lab = NULL, text.pos = 4, cex = 1, upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  crds <- .stereo_xy(x, upper.hem, earea, radius)
  
  graphics::points(crds[, "x"], crds[, "y"], pch = pch, col = col, cex = cex, ...)
  if (!is.null(lab)) {
    graphics::text(crds[, "x"], crds[, "y"], labels = lab, pos = text.pos, col = col)
  }
  invisible(crds)
}


#' Stereographic Projection of Pairs
#'
#' Visualization of pairs (planes and lines) in a stereographic projection.
#'
#' @inheritParams slip_inversion
#' @param greatcircles logical. Whether greatcircles are displayed (`TRUE`, the default) or poles to planes (`FALSE`)
#' @param pch,col,lwd,lty plotting parameters for planes and lines
#' @param lab character. text labels of the lines
#' @param cex character expansion of the points
#' @inheritParams stereo_coords
#'
#' @returns two-column matrix of the coordinates of the lines
#' @name stereo-pair
#'
#' @examples
#' faults <- Fault(
#'   c(0, 90, 180, 270),
#'   c(80, 45, 80, 45),
#'   c(0, 170, 180, 315),
#'   c(80, 10, 80, 36),
#'   c(1, -1, 0, 1)
#' )
#' # stereoplot()
#' # stereo_fault(faults, col = 1:4)
#' # stereo_fault(faults, col =1:4, hoeppener = TRUE)
#' # legend("bottomright", c("normal", "thrust", "unknown", "normal"), fill = 1:4)
#'
#' stereoplot()
#' stereo_pair(faults, col = 1:4)
NULL


#' @rdname stereo-pair
#' @export
stereo_pair <- function(x, pch = 16, col = 1, lwd = 1, lty = 1, lab = NULL, cex = 1, greatcircles = TRUE, upper.hem = NULL, earea = NULL, radius = NULL) {
  stopifnot(is.Pair(x))
  x[!.complete_rows(x), ] <- NA # omit the plane and the line
  
  if (greatcircles) {
    stereo_greatcircle(x, lwd = lwd, lty = lty, col = col, upper.hem = upper.hem, earea = earea, radius = radius)
  } else {
    stereo_point(Plane(x), pch = pch, cex = cex, col = col, upper.hem = upper.hem, earea = earea, radius = radius)
  }
  stereo_point(Line(x), pch = pch, cex = cex, col = col, lab = lab, upper.hem = upper.hem, earea = earea, radius = radius)
}


#' Spherical Projection of Cones
#'
#' Visualization of small-circles and great-circles in a stereographic or equal-area projection.
#'
#' @inheritParams stereo_point
#' @inheritParams stereoplot
#' @param d numeric. conical angle in degrees. `x` and `d` are recycled to the same
#' length, e.g. several angles for one `x` give concentric small circles.
#' @param col,lty,lwd color, line type, and line width parameters
#' @param N integer. number of points to calculate
#' @param fill logical. Whether to fill the inner part of the small-circle? `FALSE` by default.
#' @param border Color of the filled small-circle's outline (ignored if `fill=FALSE`)
#' @param ... optional graphical parameters passed to [graphics::lines()] and (if `fill=TRUE`) [graphics::polygon()]
#'
#' @details
#' If `fill=TRUE`, a small circle is filled around its axis. A great circle
#' (`stereo_greatcircle()`) is filled between its arc and the primitive circle
#' in the dip direction of the plane.
#'
#' Rows of `x` with missing values are omitted. Arguments with one value for each row,
#' such as `d` or `col`, still refer to the rows of the original `x`.
#'
#' @importFrom graphics lines polygon
#' @name stereo_cones
#'
#' @seealso [lines.spherical()], [stereo_segment()], [stereo_lines()]
#'
#' @family stereo-plot
#' @examples
#' stereoplot()
#' stereo_point(Line(90, 5), lab = "L")
#' stereo_smallcircle(Line(90, 5), d = 10)
#' stereo_point(Plane(120, 30), lab = "P", col = "red")
#' stereo_greatcircle(Plane(120, 30), col = "red")
#'
#' stereoplot()
#' stereo_point(Line(c(129, 90), c(30, 5)), lab = c("L1", "L2"))
#' stereo_smallcircle(Line(c(129, 90), c(30, 5)),
#'   d = c(10, 5),
#'   col = 1:2, lty = 1:2, lwd = 1:2
#' )
#'
#' # Filled cones:
#' stereoplot()
#' stereo_smallcircle(Line(c(90, 120), c(5, 5)),
#'   d = c(5, 20),
#'   col = c("grey60", "grey40"), border = c("red", "blue"), fill = TRUE
#' )
#' stereo_point(Line(c(90, 120), c(5, 5)), col = c("red", "blue"))
NULL

#' @rdname stereo_cones
#' @export
stereo_smallcircle <- function(x, d = 90, col = par("col"), N = 1000, upper.hem = NULL, earea = NULL, lty = par("lty"), lwd = par("lwd"), fill = FALSE, border = NA, radius = NULL, ...) {
  v <- .stereo_vec(x)
  n <- max(nrow(v), length(d))
  
  # one row and one graphical parameter for each circle
  v <- v[rep_len(seq_len(nrow(v)), n), , drop = FALSE]
  d <- rep_len(d, n)
  col <- rep_len(col, n)
  lty <- rep_len(lty, n)
  lwd <- rep_len(lwd, n)
  border <- rep_len(border, n)
  
  for (i in which(stats::complete.cases(v, d))) {
    if (isTRUE(fill)) {
      .fill_cone(v[i, ], d[i],
                 N = N, upper.hem = upper.hem, earea = earea, radius = radius,
                 col = col[i], border = border[i], lty = lty[i], lwd = lwd[i], ...
      )
    } else {
      .draw_path(.cone_ring(v[i, ], d[i], N),
                 upper.hem = upper.hem, earea = earea, radius = radius, closed = TRUE,
                 col = col[i], lty = lty[i], lwd = lwd[i], ...
      )
    }
  }
  invisible(NULL)
}

# Closed ring of N vectors at the angle d (in degrees) from the unit vector `axis`
#' @keywords internal
.cone_ring <- function(axis, d, N = 1000) {
  phi <- seq(0, 2 * pi, length.out = N)
  ring <- cbind(sind(d) * cos(phi), sind(d) * sin(phi), cosd(d))
  ring %*% roty3(acosd(pmin(pmax(axis[3], -1), 1))) %*% rotz3(atan2d(axis[2], axis[1]))
}

#' @keywords internal
.fill_cone <- function(axis, d, N = 1000, ...) {
  if (d > 90) {
    # the same circle, seen from the opposite direction
    axis <- -axis
    d <- 180 - d
  }
  if (abs(d - 90) > 1e-6) {
    ring <- .cone_ring(axis, d, N)
  } else {
    # Both halves of a great circle plot on the same arc, and the hemisphere on
    # one side of the plane would fill the entire net. Thus, only fill its lower half.
    if (axis[3] < -1 + 1e-12 || axis[3] > 1 - 1e-12) {
      ring <- .cone_ring(axis, 90, N)
    } else {
      strike <- c(-axis[2], axis[1], 0) / sqrt(axis[1]^2 + axis[2]^2)
      down <- c(vcross(t(strike), t(axis)))
      down <- down * if (down[3] < 0) -1 else 1
      phi <- seq(0, pi, length.out = N)
      a <- atan2(axis[2], axis[1]) + pi / 2 + seq(0, -pi, length.out = 181)
      ring <- rbind(
        outer(cos(phi), strike) + outer(sin(phi), down),
        # back along the primitive circle, on the side of the axis
        cbind(cos(a), sin(a), 0)[181:1, ]
      )
    }
  }
  .fill_ring(ring, inside = axis, ...)
}


#' @rdname stereo_cones
#' @export
stereo_greatcircle <- function(x, ...) {
  stopifnot(is.Plane(x) || is.Pair(x))
  # the pole that points upwards, i.e. in the dip direction (matters only for `fill`)
  stereo_smallcircle(as.Vec3(-.stereo_vec(x)), d = 90, ...)
}


#' Great-circle Segment Between Two Vectors
#'
#' Plots the great-circle segment between two vectors
#'
#' @param x,y objects of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`
#' @inheritParams stereo_smallcircle
#' @param n integer. number of points along great-circle for a segment of 90 degrees (100 by default)
#' @param axial logical. If `TRUE`, `x` and `y` are axes and the segment is the shorter
#' way between them (never more than 90 degrees). If `FALSE`, the segment connects the directed
#' vectors (up to 180 degrees). By default (`NULL`), `"Vec3"` and `"Ray"` are directed, while a
#' `"Line"` or `"Plane"` makes the segment axial, as in [angle()].
#'
#' @returns two-column matrix of the stereographic or equal-area coordinates (invisible).
#' `NA` separates the parts of a segment that crosses the primitive circle.
#' @export
#'
#' @family stereo-plot
#'
#' @seealso [slerp()], [stereo_greatcircle], [stereo_lines()]
#'
#' @examples
#' x <- Line(90, 7)
#' y <- Line(10, 13)
#' plot(rbind(x, y))
#' stereo_segment(x, y, col = "red")
#'
#' # For multiple segments use lapply():
#' set.seed(20250411)
#' mu <- Ray(45, 10)
#' x <- rvmf(100, mu = mu) 
#' plot(x)
#' invisible(lapply(seq_len(nrow(x)), FUN = function(i) {
#'   stereo_segment(x[i, ], mu, col = i)
#' }))
#' points(mu, pch = 16, col = "white")
stereo_segment <- function(x, y, upper.hem = NULL, earea = NULL, n = 100L, radius = NULL, axial = NULL, ...) {
  stopifnot(nrow(x) == 1, nrow(y) == 1)
  axial <- axial %||% !(.is_directed(x) && .is_directed(y))
  
  x <- .stereo_vec(x)
  y <- .stereo_vec(y)
  if (anyNA(x) || anyNA(y)) return(invisible(cbind(x = NA_real_, y = NA_real_)))
  if (axial && vdot(x, y) < 0) y <- -y
  
  n <- max(2, ceiling(n * rad2deg(vangle(x, y)) / 90))
  slerp(as.Vec3(x), as.Vec3(y), t = seq(0, 1, length.out = n)) |>
    unclass() |>
    .draw_path(upper.hem = upper.hem, earea = earea, radius = radius, ...)
}

# Vec3 and Ray are directed, all others (incl. the poles of planes) are axes
#' @keywords internal
.is_directed <- function(x) is.Vec3(x) || is.Ray(x)


#' Lines in a Stereoplot
#'
#' Draws simple lines between vector points in stereographic or equal-area projection
#'
#' @inheritParams stereo_smallcircle
#' @param ... optional graphical parameters passed to [graphics::lines()]
#'
#' @returns two-column matrix of the stereographic or equal-area coordinates (invisible).
#' If the line crosses the primitive circle, the crossing points are added and separated by `NA`.
#' Rows with missing values are omitted and interrupt the line.
#' @family stereo-plot
#' @seealso [slerp()], [stereo_greatcircle], [stereo_lines()], [stereo_segment()]
#' @importFrom graphics lines
#'
#' @export
#'
#' @examples
#' plot(example_lines, col = "grey")
#' stereo_lines(example_lines[1:2, ], col = "red")
stereo_lines <- function(x, upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  v <- .stereo_vec(x)
  if (!.is_directed(x)) v <- .align_axes(v)
  .draw_path(v, upper.hem = upper.hem, earea = earea, radius = radius, ...)
}

# Flips the sign of axes, so that successive vectors are never more than 90 degrees apart.
# Rows with NA are ignored.
#' @keywords internal
.align_axes <- function(v) {
  ok <- which(stats::complete.cases(v))
  n <- length(ok)
  if (n < 2) return(v)
  flip <- vdot(v[ok[-n], , drop = FALSE], v[ok[-1], , drop = FALSE]) < 0
  v[ok, ] <- v[ok, ] * cumprod(c(1, ifelse(flip, -1, 1)))
  v
}

#' Stereoplot frame
#'
#' Adds a (primitive) circle with given radius to an existing plot
#'
#' @param n integer. Resolution of circle's line
#' @inheritParams stereoplot
#' @param ... optional arguments passed to [graphics::lines()]
#'
#' @export
#' @seealso [stereoplot()], [stereoplot_ticks()], [stereoplot_guides()]
#'
#' @examples
#' plot(c(-1, 1), c(-1, 1), type = "n", asp = 1)
#' stereoplot_frame(col = "red", lwd = 3)
stereoplot_frame <- function(n = 512L, radius = NULL, ...) {
  radius <- radius %||% getOption("structr.radius")
  phi <- seq(0, 2 * pi, length.out = n + 1)
  graphics::lines(radius * cos(phi), radius * sin(phi), ...)
}


#' Meridional Projections
#'
#' Initialize the plot for meridional equal-angle projections (Wulff or "stereographic") 
#' or equal-area (Schmidt or Lambert) projections.
#'
#' @param earea logical. Projection, either `TRUE` for equal-area (Lambert or Schmidt)
#' projection, or `FALSE` for equal-angle (Wulff or stereographic) projection.
#'  Defaults to `getOption("structr.earea")`.
#' @param guides logical. Whether guides of the projection grid should be added
#' to the plot. Defaults to `getOption("structr.guides")`.
#' @param d integer. Angle distance between guides. Defaults to `getOption("structr.d")`.
#' @param col Color of guide lines. Defaults to `getOption("structr.col")`.
#' @param lwd Width of guide lines. Defaults to `getOption("structr.lwd")`.
#' @param lty Type of guide lines. Defaults to `getOption("structr.lty")`.
#' @param border.col color of primitive circle (frame), center-cross and ticks of the stereo plot.
#' Defaults to `getOption("structr.border.col")`.
#' @param centercross logical. Whether a center cross should be added (`TRUE` by default).
#' Defaults to `getOption("structr.centercross")`.
#' @param ticks integer. Angle between ticks, or `FALSE` for no ticks.
#' Defaults to `getOption("structr.ticks")`.
#' @param title,sub character. Title and subtitle of plot
#' @param origin.text character. Text at the origin of the azimuth, i.e. at the top of the plot. Defaults to `getOption("structr.origin.text")`.
#' @param labels this can either be a logical value specifying whether (numerical)
#' annotations are to be made next to the tick marks, or a character or expression
#' vector of labels to be placed next to the tick points (one for each tick, clockwise from north). Defaults to `getOption("structr.labels")`.
#' @param ladj adjustment for all labels away from origin of projection circle.
#' This essentially an amount that is added to `radius` and the length of the ticks. Defaults to `getOption("structr.ladj")`.
#' @param radius numeric. Radius of circle. Defaults to `getOption("structr.radius")`.
#' @param center object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`
#' specifying the center of the projection grid. If `NULL` (the default), the center
#' is at the origin of the plot (i.e. meridonal). Overwrites `guides`.
#' @param upper.hem logical. Hemisphere in which the grid around `center` is shown.
#' Defaults to `getOption("structr.upper.hem")`.
#'
#' @family stereo-plot
#' @seealso [structr-options]
#'
#' @importFrom graphics plot points title mtext par
#' @export
#' @examples
#' stereoplot(guides = TRUE)
#'
#' stereoplot(ticks = 30, title = "title", sub = "subtitle", border.col = "purple", labels = TRUE)
#'
#' stereoplot(center = Line(120, 50))
stereoplot <- function(earea = NULL, guides = NULL, d = NULL, col = NULL,
                       lwd = NULL, lty = NULL, border.col = NULL, title = NULL,
                       sub = NULL, origin.text = NULL, labels = NULL, ladj = NULL,
                       centercross = NULL, ticks = NULL, radius = NULL, center = NULL,
                       upper.hem = NULL) {
  guides <- guides %||% getOption("structr.guides")
  d <- d %||% getOption("structr.d")
  border.col <- border.col %||% getOption("structr.border.col")
  origin.text <- origin.text %||% getOption("structr.origin.text")
  labels <- labels %||% getOption("structr.labels")
  ladj <- ladj %||% getOption("structr.ladj")
  centercross <- centercross %||% getOption("structr.centercross")
  ticks <- ticks %||% getOption("structr.ticks")
  radius <- radius %||% getOption("structr.radius")
  
  # stays in effect, because labels, legends and arrows are drawn outside of the net
  graphics::par(xpd = NA)
  graphics::plot(radius * c(-1, 1), radius * c(-1, 1),
                 type = "n", asp = 1, axes = FALSE, ann = FALSE
  )
  
  graphics::title(main = title, sub = sub)
  graphics::text(0, 3 * ladj + radius, labels = origin.text, col = border.col, font = 2)
  
  if (guides || !is.null(center)) {
    stereoplot_guides(
      d = d, earea = earea, radius = radius, center = center,
      col = col, lwd = lwd, lty = lty, upper.hem = upper.hem
    )
  }
  
  if (!is.null(ticks) && !isFALSE(ticks)) {
    stereoplot_ticks(angle = ticks, col = border.col, radius = radius, labels = labels, ladj = ladj)
  }
  
  if (centercross) graphics::points(0, 0, pch = 3, col = border.col)
  
  stereoplot_frame(col = border.col, radius = radius)
}

#' Stereoplot Tick Marks
#'
#' Adds stereoplot tick marks to an existing plot
#'
#' @inheritParams stereoplot
#' @param length numeric. Length of ticks as fraction of `radius`
#' @param angle numeric. Division angle in degrees
#' @param rotation numeric. Rotation (positive for counter-clockwise) of tick marks and labels
#' @param cex numeric. Character expansion controls the font size of the labels.
#' @param ... optional arguments passed to [graphics::segments()] and [graphics::text()]
#'
#' @importFrom graphics segments
#' @export
#' @family stereo-plot
#' @examples
#' plot(c(-1, 1), c(-1, 1), type = "n", asp = 1)
#' stereoplot_frame()
#' stereoplot_ticks(length = 0.05, angle = 45, col = "blue", lwd = 2, labels = TRUE)
stereoplot_ticks <- function(length = 0.02, angle = 10, labels = FALSE, ladj = 2 * length, radius = NULL, rotation = 0, cex = 0.8, ...) {
  radius <- radius %||% getOption("structr.radius")
  
  azimuth <- seq(0, 360, by = angle)
  azimuth <- azimuth[azimuth < 360]
  sa <- sind(azimuth - rotation)
  ca <- cosd(azimuth - rotation)
  
  outer <- radius * (1 + length)
  graphics::segments(radius * sa, radius * ca, outer * sa, outer * ca, ...)
  
  if (isTRUE(labels)) labels <- azimuth
  if (!is.null(labels) && !isFALSE(labels)) {
    if (length(labels) != length(azimuth)) {
      stop("`labels` must have one element for each of the ", length(azimuth), " ticks")
    }
    graphics::text((outer + ladj) * sa, (outer + ladj) * ca, labels = labels, cex = cex, ...)
  }
  invisible(NULL)
}


#' Stereoplot Gridlines
#'
#' Adds equal-area or equal-angle projection grid to an existing stereoplot
#'
#' @param d angle spacing between grid lines of the projection, counted from the
#' equator and from the central meridian of the grid
#' @param rotation numeric. Rotation of the grid in degrees (positive for
#' counter-clockwise). Ignored if `center` is given.
#' @inheritParams stereoplot
#' @param center Center position of grid lines. If `NULL` (the default),
#' grid lines are centered on the origin of the stereoplot. Otherwise, this
#' should be a spherical object.
#' @param equator logical. Whether the grid equator should be shown no matter how the grid is constructed via `d`. `TRUE` by default.
#' @param equator_lwd numeric. The line width of the drawn equator grid line. By default, the equator is `1.5` times thicker than `lwd`.
#' @param ... optional arguments passed to [stereo_smallcircle()]
#'
#' @importFrom graphics lines
#'
#' @family stereo-plot
#' @export
#' @examples
#' plot(c(-1, 1), c(-1, 1), type = "n", asp = 1)
#' stereoplot_guides(d = 5, earea = FALSE, col = "green", rotation = 20)
#'
#' plot(c(-1, 1), c(-1, 1), type = "n", asp = 1)
#' stereoplot_guides(d = 15, earea = TRUE, col = "orange", rotation = 90)
#'
#' plot(c(-1, 1), c(-1, 1), type = "n", asp = 1)
#' stereoplot_guides(d = 15, earea = FALSE, center = Line(120, 50), col = "red")
stereoplot_guides <- function(d = 10, earea = NULL, radius = NULL, center = NULL, equator = TRUE, lwd = NULL, equator_lwd = NULL, rotation = 0, col = NULL, lty = NULL, ...) {
  lwd <- lwd %||% getOption("structr.lwd")
  rotate_stereogrid(
    center %||% Line(-rotation, 0),
    d = d, col = col %||% getOption("structr.col"), lwd = lwd,
    equator = equator, equator_lwd = equator_lwd %||% (1.5 * lwd),
    lty = lty %||% getOption("structr.lty"),
    earea = earea, radius = radius, ...
  )
}


# New stereoplot and the objects, drawn by the function `draw`
#' @keywords internal
.plot_spherical <- function(x, draw, upper.hem, earea, grid.params, ...) {
  upper.hem <- upper.hem %||% grid.params$upper.hem %||% getOption("structr.upper.hem")
  earea <- earea %||% grid.params$earea %||% getOption("structr.earea")
  radius <- grid.params$radius %||% getOption("structr.radius")
  grid.params[c("upper.hem", "earea", "radius")] <- list(upper.hem, earea, radius)
  
  do.call(stereoplot, grid.params)
  draw(x, upper.hem = upper.hem, earea = earea, radius = radius, ...)
}

#' Plot Spherical Objects
#'
#' @inheritParams stereo_point
#' @inheritParams stereoplot
#' @param grid.params list. Parameters passed to [stereoplot()]. `radius` is also used for `x`.
#' @param ... parameters passed to [stereo_point()], [stereo_smallcircle()], [stereo_greatcircle()], or [fault_plot()]
#'
#' @details
#' If `x` is a Ray and `pch` is `NULL`, solid symbols show rays pointing into the displayed
#' hemisphere (the lower one by default), while open symbols point into the other hemisphere.
#'
#' Rows of `x` with missing values are omitted. Arguments with one value for each row,
#' such as `col`, `pch`, or `lab`, still refer to the rows of the original `x`.
#'
#' @name plot-spherical
#' @family stereo-plot
#'
#' @examples
#' plot(rvmf(10, mu = Vec3(1, 0, 0))) # Vec
#' plot(Line(c(90, 80), c(10, 75)), lab = c("L1", "L2"))
#' plot(Ray(c(90, 80), c(10, 75), sense = c(1, -1)), lab = c("L1", "L2"))
#' plot(Plane(120, 30), col = "red")
#' plot(Pair(120, 50, 36, 8))
#' plot(Fault(120, 50, 36, 8, -1))
NULL

#' @rdname plot-spherical
#' @exportS3Method graphics::plot
plot.Line <- function(x, upper.hem = NULL, earea = NULL, grid.params = list(), ...) {
  .plot_spherical(x, stereo_point, upper.hem, earea, grid.params, ...)
}

#' @rdname plot-spherical
#' @exportS3Method graphics::plot
plot.Vec3 <- function(x, upper.hem = NULL, earea = NULL, grid.params = list(), ...) {
  .plot_spherical(x, stereo_point, upper.hem, earea, grid.params, ...)
}

#' @rdname plot-spherical
#' @exportS3Method graphics::plot
plot.Ray <- function(x, upper.hem = NULL, earea = NULL, grid.params = list(), pch = NULL, ...) {
  upper.hem <- upper.hem %||% grid.params$upper.hem %||% getOption("structr.upper.hem")
  
  if (is.null(pch)) {
    down <- sind(x[, 2])
    shown <- if (upper.hem) down < 1e-12 else down > -1e-12
    pch <- ifelse(shown, 16, 1)
  }
  .plot_spherical(x, stereo_point, upper.hem, earea, grid.params, pch = pch, ...)
}

#' @rdname plot-spherical
#' @exportS3Method graphics::plot
plot.Plane <- function(x, upper.hem = NULL, earea = NULL, grid.params = list(), ...) {
  .plot_spherical(x, stereo_greatcircle, upper.hem, earea, grid.params, ...)
}

#' @rdname plot-spherical
#' @exportS3Method graphics::plot
plot.Pair <- function(x, upper.hem = NULL, earea = NULL, grid.params = list(), ...) {
  .plot_spherical(x, stereo_pair, upper.hem, earea, grid.params, ...)
}

#' @rdname plot-spherical
#' @exportS3Method graphics::plot
plot.Fault <- function(x, upper.hem = NULL, earea = NULL, grid.params = list(), ...) {
  .plot_spherical(x, fault_plot, upper.hem, earea, grid.params, ...)
}


#' Add Points to a Plot
#'
#' @param ... arguments passed to [graphics::points()]
#' @inheritParams plot.Vec3
#' @param radius numeric. Radius of circle. Defaults to `getOption("structr.radius")`.
#' @inheritParams graphics::text
#' @importFrom graphics points
#'
#' @exportS3Method graphics::points
#' @family stereo-plot
#'
#' @examples
#' stereoplot()
#' points(rvmf(n = 100))
#' points(Plane(120, 30), col = "red", pch = 19)
points.spherical <- function(x, upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  crds <- .stereo_xy(x, upper.hem, earea, radius)
  graphics::points(crds[, "x"], crds[, "y"], ...)
}


#' Add Lines to a Plot
#'
#' @inheritParams plot.Vec3
#' @inheritParams graphics::text
#' @param ang numeric. Conical angle in degrees.
#' @param ... arguments passed to [stereo_smallcircle()]
#' @importFrom graphics lines
#'
#' @name lines
#'
#' @family stereo-plot
#'
#' @examples
#' set.seed(20250411)
#' stereoplot()
#' lines(rvmf(n = 5), ang = runif(5, 0, 90), col = 1:5)
NULL

#' @rdname lines
#' @method lines spherical
#' @export
lines.spherical <- function(x, ang = 90, ...) {
  if (is.Plane(x) || is.Pair(x)) stereo_greatcircle(x, ...) else stereo_smallcircle(x, d = ang, ...)
}

# extra here because {sp} has also a Line method for lines()
#' @rdname lines
#' @method lines Line
#' @export
lines.Line <- function(x, ...) {
  lines.spherical(x, ...)
}

#' Add Text to a Plot
#'
#' @param ... arguments passed to [graphics::text()]
#' @inheritParams plot.Vec3
#' @param radius numeric. Radius of circle. Defaults to `getOption("structr.radius")`.
#' @inheritParams graphics::text
#' @importFrom graphics text
#'
#' @family stereo-plot
#'
#' @exportS3Method graphics::text
#'
#' @examples
#' stereoplot()
#' points(Line(c(90, 80), c(10, 75)), col = 1:2)
#' text(Line(c(90, 80), c(10, 75)), labels = c("L1", "L2"), col = 1:2, pos = 3)
text.spherical <- function(x, labels = seq_len(nrow(x)), upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  crds <- .stereo_xy(x, upper.hem, earea, radius)
  graphics::text(crds[, "x"], crds[, "y"], labels = labels, ...)
}


#' Add Arrows to a Stereoplot
#'
#' A quiver plot displays displacement vectors pointing into the direction of movement.
#'
#' @inheritParams sph_mean
#' @param pole,slip spherical object. The plane normal and a slip vector
#' @param sense numeric. Sense of the line on a fault plane. Either
#' `1` or `-1` for normal or thrust offset, respectively. The `"sense"` is the sign
#' of the fault's rake (see [Fault_from_rake()] for details).
#' @param ... arguments passed to [graphics::arrows()]
#' @inheritParams stereo_point
#' @param length numeric. Length of the edges of the arrow head (in inches).
#' @param angle numeric. Angle from the shaft of the arrow to the edge of the arrow head.
#' @param scale numeric. Scales the length of the vector (as fraction of the radius). `0.1` by default
#'
#' @name arrows
#'
#' @seealso [hoeppener()], [angelier()]
#' @family stereo-plot
#'
#' @importFrom graphics arrows
#' @export
#'
#' @examples
#' set.seed(20250411)
#' stereoplot()
#' p <- rvmf(n = 100)
#' stereo_arrows(p, sense = 1, col = "red")
NULL

#' @rdname arrows
#' @export
stereo_arrows <- function(x, sense, scale = 0.1, angle = 10, length = 0.1, upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  radius <- radius %||% getOption("structr.radius")
  
  # horizontal direction of the movement (`sense = 1`: towards the plunge direction)
  l <- .stereo_line(x)
  dx <- sense * scale * radius * sind(l[, 1])
  dy <- sense * scale * radius * cosd(l[, 1])
  
  crds <- .stereo_xy(x, upper.hem, earea, radius)
  graphics::arrows(crds[, "x"], crds[, "y"], crds[, "x"] + dx, crds[, "y"] + dy, angle = angle, length = length, ...)
}


#' @rdname arrows
#' @export
stereo_hoeppener <- function(pole, slip, scale = 0.1, angle = 10, length = 0.1, upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  upper.hem <- upper.hem %||% getOption("structr.upper.hem")
  
  # pole in the displayed hemisphere
  p0 <- .stereo_vec(pole)
  p0 <- p0 * ifelse(xor(p0[, 3] < 0, upper.hem), -1, 1)
  # the slip vector is not flipped
  p1 <- p0 + scale * .stereo_vec(slip)

  # missing observations
  ok <- stats::complete.cases(p0, p1)
  if (!any(ok)) return(invisible(NULL))
  
  project <- function(v) {
    crds <- matrix(NA_real_, nrow(v), 2)
    r <- Ray(as.Vec3(vnorm(v[ok, , drop = FALSE])))
    crds[ok, ] <- stereo_coords(r[, 1], r[, 2], upper.hem = upper.hem, earea = earea, radius = radius, fix = FALSE)
    crds
  }
  start <- project(p0)
  end <- project(p1)
  
  graphics::arrows(start[, 1], start[, 2], end[, 1], end[, 2], angle = angle, length = length, ...)
}

#' @rdname arrows
#' @exportS3Method graphics::arrows
arrows.spherical <- function(x, sense, ...) {
  stereo_arrows(x, sense, ...)
}

#' Plot Fault Data in a StereoPlot
#'
#' Adds fault plane normals and slip directions to an existing a stereographic/equal-area
#' projection plot.
#'
#' @inheritParams slip_inversion
#' @param type character. One of `"angelier"` (for "*Angelier plot*") or
#' `"hoeppener"` (for "*Hoeppener plot*"). See details.
#' @param lty,lwd,cex,pch,col,bg plotting parameters
#' @param points logical. Whether the lineation points (*Angelier plot*) or poles
#' (*Hoeppener plot*) should be added to the plot
#' @inheritParams stereo_coords
#' @param ... arguments passed to [stereo_arrows()]
#'
#' @returns NULL
#' @name fault-plot
#'
#' @family stereo-plot
#'
#' @details
#' **Angelier plot** shows all planes as *great circles* and lineations as points.
#' Fault striae are plotted as vectors on top of the lineation pointing in the
#' movement direction of the hangingwall. Easy to read in case of homogeneous or
#' small datasets.
#'
#' **Hoeppener plot** shows all planes as *poles* while lineations are not shown.
#' Fault striae are plotted as vectors on top of poles pointing in the movement
#' direction of the hangingwall. Useful in case of large or heterogeneous datasets.
#' Arrows point towards \eqn{\sigma_1}
#'
#' @references
#' Angelier, J. Tectonic analysis of fault slip data sets, J. Geophys. Res. 89 (B7), 5835-5848 (1984)
#'
#' Hoeppener, R. Tektonik im Schiefergebirge. Geol Rundsch 44, 26-58 (1955). https://doi.org/10.1007/BF01802903
#'
#' @examples
#' f <- Fault(
#'   c("a" = 120, "b" = 125, "c" = 100),
#'   c(60, 62, 50),
#'   c(110, 25, 30),
#'   c(58, 9, 23),
#'   c(1, -1, 1)
#' )
#'
#' stereoplot(title = "Angelier plot")
#' angelier(f, col = 1:nrow(f), pch = 16, scale = 0.1)
#'
#' stereoplot(title = "Hoeppener plot")
#' hoeppener(f, col = 1:nrow(f), cex = 1, scale = 0.1, points = FALSE)
#'
#' # or
#' stereoplot()
#' fault_plot(f, type = "hoeppener", col = 1:nrow(f), cex = 1, scale = 0.1, points = FALSE)
NULL

#' @rdname fault-plot
#' @export
fault_plot <- function(x, type = c("angelier", "hoeppener"), ...) {
  type <- match.arg(type)
  if (type == "angelier") angelier(x, ...) else hoeppener(x, ...)
}

#' @rdname fault-plot
#' @export
hoeppener <- function(x, pch = 1, col = "black", cex = 1, bg = NULL, points = TRUE, upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  stopifnot(is.Fault(x))
  x[!.complete_rows(x), ] <- NA # omit the plane and the line
  p <- Plane(x)
  
  stereo_hoeppener(p, slip = Ray(x), col = col, upper.hem = upper.hem, earea = earea, radius = radius, ...)
  if (points) {
    stereo_point(p, pch = pch, cex = cex, col = col, bg = bg, upper.hem = upper.hem, earea = earea, radius = radius)
  }
  invisible(NULL)
}

#' @rdname fault-plot
#' @export
angelier <- function(x, pch = 1, lwd = 1, lty = 1, col = "black", cex = 1, points = TRUE, bg = NULL, upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  stopifnot(is.Fault(x))
  x[!.complete_rows(x), ] <- NA # omit the plane and the line
  l <- Line(x)
  
  stereo_greatcircle(x, lwd = lwd, lty = lty, col = col, upper.hem = upper.hem, earea = earea, radius = radius)
  stereo_arrows(l, x[, "sense"], col = col, upper.hem = upper.hem, earea = earea, radius = radius, ...)
  if (points) {
    stereo_point(l, pch = pch, cex = cex, col = col, bg = bg, upper.hem = upper.hem, earea = earea, radius = radius)
  }
  invisible(NULL)
}


#' Horizontal directions
#'
#' @param azi numeric. Azimuth of maximum horizontal stress in degrees (clockwise from north)
#' @param ... arguments passed to [graphics::segments()] or [graphics::arrows()]
#' @param type character. Either `'line'` or `'arrows'` for a straight line or arrows at the perimeter of the plot.
#' @param shmin logical. Whether the minimum horizontal stress should be indicated too?
#' @inheritParams stereoplot
#' @param arrow.offset numeric. Offset of the arrows from the perimeter.
#' @param arrow.length numeric. Length of the arrows.
#' @param arrow.head numeric. Length of the arrow head.
#'
#' @returns NULL
#' @export
#'
#' @examples
#' stereoplot()
#' stereo_shmax(30, shmin = TRUE)
stereo_shmax <- function(azi, ..., type = c("arrows", "line"), shmin = FALSE, radius = NULL, arrow.offset = 0.02, arrow.length = 0.1, arrow.head = arrow.length) {
  type <- match.arg(type)
  radius <- radius %||% getOption("structr.radius")
  near <- radius + arrow.offset
  far <- near + arrow.length
  
  draw <- function(azi, from, to) {
    azi <- c(azi, azi + 180)
    x <- sind(azi)
    y <- cosd(azi)
    if (type == "line") {
      graphics::segments(0, 0, radius * x, radius * y, ...)
    } else {
      graphics::arrows(from * x, from * y, to * x, to * y, length = arrow.head, ...)
    }
  }
  
  draw(azi, from = far, to = near) # compression
  if (isTRUE(shmin)) draw(azi + 90, from = near, to = far)
  invisible(NULL)
}


#' Variance Plot
#'
#' Shows the greatcircle of the shortest distance between a set of vectors to a
#' specified vector in a stereoplot.
#' The greatcircles are color-coded by the angular distance. The angles are the
#' ones used by [geodesic_var()]: `"Ray"` is directed, all others are axes
#' (angles up to 90 degrees).
#'
#' @inheritParams geodesic_mean
#' @param y The vector from which the variance should be visualized (only one vector allowed).
#' When `NULL`, then the mean vector of `x` is used (the default).
#' @param .mean character. The type of mean to be used if `y` is `NULL`.
#' One of `"geodesic"` (the default), `"arithmetic"` or `"projected"`.
#' @param ... optional arguments passed to [assign_col()]
#' @param segments logical. Whether the segments should be shown or only the points?
#' @param show.center logical. Whether the center point `y` of the mean should be highlighted in the plot.
#' @inheritParams stereo_point
#'
#' @returns list. `angles` is a vector of the geodesic angles (in degrees)
#' between all vectors in `x` and `y` (or the mean), and `var` is a scalar giving the Fr&eacute;chet variance.
#' Rows of `x` with missing values are omitted, and their angle is `NA`.
#' @export
#'
#' @seealso [stereo_segment()], [sph_mean()], [geodesic_mean()], [projected_mean()], [geodesic_var()]
#'
#' @examples
#' set.seed(20250411)
#' variance_plot(example_lines)
#' variance_plot(example_planes, example_planes[1, ], segments = FALSE)
variance_plot <- function(x, y = NULL, .mean = c("geodesic", "arithmetic", "projected"), show.center = TRUE, segments = TRUE, upper.hem = NULL, earea = NULL, ...) {
  upper.hem <- upper.hem %||% getOption("structr.upper.hem")
  earea <- earea %||% getOption("structr.earea")

  # missing observations get the angle NA
  ok <- .complete_rows(x)
  if (!any(ok)) stop("`x` has no complete observations")
  x <- x[ok, ]
  
  if (is.null(y)) {
    y <- switch(match.arg(.mean),
                geodesic = geodesic_mean(x),
                arithmetic = sph_mean(x),
                projected = projected_mean(x)
    )
  }
  stopifnot(nrow(y) == 1)
  
  xl <- Ray(x)
  yl <- Ray(y)
  # as in geodesic_var(): only rays (and faults) are directed
  axial <- !(is.Ray(x) || is.Fault(x))
  ang <- angle(xl, yl, axial = axial)
  ang_col <- assign_col(ang, ...)
  
  stereoplot(guides = FALSE, earea = earea)
  
  if (isTRUE(segments)) {
    for (i in which(!is.na(ang))) {
      stereo_segment(xl[i, ], yl, axial = axial, col = ang_col[i], upper.hem = upper.hem, earea = earea)
    }
  }
  stereo_point(xl, col = if (isTRUE(segments)) "black" else ang_col, pch = 16, cex = .66, upper.hem = upper.hem, earea = earea)
  if (isTRUE(show.center)) {
    stereo_point(yl, pch = 1, lwd = 2, col = "red", upper.hem = upper.hem, earea = earea)
  }
  
  var_frechet <- geodesic_var(x, y)
  center <- if (is.Vec3(y)) yl else y
  
  graphics::title(
    main = "Variance plot",
    sub = paste(
      "Center vector:", round(center[1, 1]), "/", round(center[1, 2]),
      "\nFrechet variance:", round(var_frechet, 2)
    )
  )
  
  angles <- rep(NA_real_, length(ok))
  angles[ok] <- ang
  invisible(list(angles = angles, var = var_frechet))
}


#' Plot Bootstrapped Confidence Ellipse
#'
#' Adds an ellipse marking the bootstrapped confidence interval of the arithmetic mean to an existing plot
#'
#' @param x Spherical object or an object of class `"confidence_region"`
#' @param .center logical. Whether the ellipse's center should be plotted?
#' @param col Color of the ellipse and its center
#' @param pch,cex Plotting symbol and size of the ellipse center. Ignored if `.center` is `FALSE`.
#' @param fill logical. Whether to fill the inner part of the ellipse? `FALSE` by default.
#' @param border Color of the filled ellipse's outline (ignored if `fill=FALSE`)
#' @param params list. Parameters passed to [confidence_ellipse()]
#' @inheritParams stereo_smallcircle
#'
#' @returns output of [confidence_ellipse()]
#' @family stereo-plot
#' @family confidence
#' @export
#'
#' @examples
#' set.seed(20250411)
#' plot(example_lines, col = "grey")
#' stereo_confidence(example_lines, params = list(n = 100, res = 100), col = "red")
stereo_confidence <- function(x, params = list(), .center = TRUE, col = par("col"), cex = par("cex"), pch = 16, fill = FALSE, border = NA, upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  ce <- if (inherits(x, "confidence_region")) x else do.call(confidence_ellipse, c(list(x = x), params))
  
  ring <- .stereo_vec(ce$ellipse)
  if (isTRUE(fill)) {
    .fill_ring(ring,
               inside = colMeans(ring), upper.hem = upper.hem, earea = earea, radius = radius,
               col = col, border = border, ...
    )
  } else {
    .draw_path(ring, upper.hem = upper.hem, earea = earea, radius = radius, closed = TRUE, col = col, ...)
  }
  
  if (.center) {
    stereo_point(ce$center, pch = pch, col = col, cex = cex, upper.hem = upper.hem, earea = earea, radius = radius)
  }
  
  invisible(ce)
}


#' Deformation Paths in Stereoplot
#'
#' Plot the paths of deformed vectors in a equal-area or stereographic projection
#'
#' @param x list of spherical objects, one for each deformation step.
#' @param add logical. Whether the paths should be added to a existing plot or a
#' new one should be created?
#' @param n integer. Number of points to be interpolated
#' @param type character. Type of plotting the path. `"l"`if only the path line
#' should be shown, `"p"` if only the vectors should be shown, and `"b"` if both
#' should be plotted.
#' @inheritParams plot.Vec3
#' @param radius numeric. Radius of circle. Defaults to `getOption("structr.radius")`.
#' @inheritParams graphics::lines
#'
#' @return `NULL`
#' @export
#' @seealso [defgrad()] and [velgrad()]
#'
#' @examples
#' d <- defgrad_from_generalshear(k = 2.5, gamma = 0.9)
#' v <- velgrad(d, time = 10)
#' d_steps <- defgrad(v, time = 10, steps = 2)
#'
#' # apply on orientation data
#' set.seed(20250411)
#' l <- rvmf(100, mu = Line(0, 90), k = 100)
#' l_trans <- lapply(d_steps, function(i) {
#'   transform_linear(l, i)
#' })
#'
#' # plot in stereonet
#' axes <- Vec3(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1))
#' stereo_path(l_trans, type = "l", add = FALSE)
#' stereo_path(l_trans, type = "p", col = assign_col(seq_along(l_trans)), pch = 16, cex = .4)
stereo_path <- function(x, type = c("l", "p", "b"), add = TRUE, n = 5L, upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  type <- match.arg(type)
  if (isFALSE(add)) stereoplot(earea = earea, radius = radius)
  
  directed <- .is_directed(x[[1]])
  # one matrix for each vector, with the deformation steps in rows
  paths <- transpose_list(lapply(x, .stereo_vec))
  
  for (v in paths) {
    if (!directed) v <- .align_axes(v)
    
    if (type != "p" && nrow(v) > 1) {
      steps <- lapply(seq_len(nrow(v) - 1), function(i) {
        if (anyNA(v[i + 0:1, ])) return(matrix(NA_real_, 1, 3))
        slerp(as.Vec3(v[i, ]), as.Vec3(v[i + 1, ]), t = seq(0, 1, length.out = n)) |> unclass()
      })
      .draw_path(do.call(rbind, steps), upper.hem = upper.hem, earea = earea, radius = radius, ...)
    }
    if (type != "l") {
      points.spherical(as.Vec3(v), upper.hem = upper.hem, earea = earea, radius = radius, ...)
    }
  }
  invisible(NULL)
}


#' Center grid lines on a given vector
#'
#' @param x center position of grid lines.
#' @inheritParams stereoplot_guides
#' @inheritParams stereoplot
#' @param ... arguments passed to [stereo_smallcircle()], such as `earea`, `upper.hem`, or `radius`
#'
#' @returns NULL
#' @export
#'
#' @examples
#' stereoplot(guides = FALSE)
#' rotate_stereogrid(Plane(120, 50), earea = FALSE)
rotate_stereogrid <- function(x, d = 10, col = "gray90", lwd = 0.5, equator = TRUE, equator_lwd = 1.5 * lwd, lty = 1, ...) {
  axis <- .stereo_vec(x)[1, ]
  offset <- seq(0, 90, by = d)[-1]
  
  # small circles, d degrees from the equator of the grid
  latitude <- c(0, offset, -offset)
  latitude <- latitude[abs(latitude) < 90]
  stereo_smallcircle(as.Vec3(axis), d = 90 - latitude, col = col, lwd = lwd, lty = lty, N = 361, ...)
  
  # great circles through the axis, d degrees from the vertical one
  azimuth <- atan2d(axis[2], axis[1])
  e1 <- c(-sind(azimuth), cosd(azimuth), 0)
  e2 <- c(vcross(t(axis), t(e1)))
  longitude <- c(0, offset, -offset[offset < 90])
  poles <- outer(cosd(longitude), e1) + outer(sind(longitude), e2)
  stereo_smallcircle(as.Vec3(poles), d = 90, col = col, lwd = lwd, lty = lty, N = 361, ...)
  
  if (isTRUE(equator)) {
    stereo_smallcircle(as.Vec3(axis), d = 90, col = col, lwd = equator_lwd, lty = lty, N = 361, ...)
  }
}

#' Plot Focal Mechanism Solution in a Spherical Plot
#'
#' Shows the principal faults associated with a stress tensor and a given
#' friction coefficient using the focal mechanism / beach ball style.
#'
#' @inheritParams sigma2shearnorm
#' @param ...  optional plotting parameters passed to [stereo_greatcircle()]
#' @param fill logical. Whether to fill the quadrants that contain \eqn{\sigma_3}?
#' @param col fill color of the quadrants
#' @param border color of the principal fault planes
#' @inheritParams stereo_smallcircle
#'
#' @returns `"Fault"` object
#'
#' @seealso [principal_fault()]
#'
#' @export
#'
#' @examples
#' f <- angelier1990$TYM
#' sig <- reduced_stress(f)
#'
#' stereoplot()
#' stereo_fms(sig)
stereo_fms <- function(sigma, friction = 0.6, fill = TRUE, col = "#BEBEBE80", border = "black", upper.hem = NULL, earea = NULL, radius = NULL, ...) {
  axes <- sigma2stress(sigma)$axes
  pf <- principal_fault(axes[1, ], axes[3, ], friction = friction)
  
  if (isTRUE(fill)) {
    # dihedron between the two planes that contains sigma3. The planes intersect in sigma2.
    s1 <- .stereo_vec(axes[1, ])
    s2 <- .stereo_vec(axes[2, ])
    s3 <- .stereo_vec(axes[3, ])
    mu <- 0.5 * atan(1 / friction)
    phi <- seq(0, pi, length.out = 500)
    
    # half of the great circle from s2 to -s2, through the vector v
    half <- function(v, phi) outer(cos(phi), c(s2)) + outer(sin(phi), c(v))
    ring <- rbind(
      half(cos(mu) * s1 + sin(mu) * s3, phi),
      half(-cos(mu) * s1 + sin(mu) * s3, rev(phi))
    )
    .fill_ring(ring, inside = c(s3), upper.hem = upper.hem, earea = earea, radius = radius, col = col, border = NA)
  }
  stereo_greatcircle(pf, col = border, upper.hem = upper.hem, earea = earea, radius = radius, ...)
  invisible(pf)
}
