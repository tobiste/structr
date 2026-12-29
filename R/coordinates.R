#' Convert spherical coordinates to Cartesian direction cosines
#'
#' Convert polar, geographical or geological coordinates to unit vectors
#' (direction cosines).
#'
#' @param colatitude Angle from the positive z-axis, in degrees (0 to 180).
#' @param longitude Angle in the xy-plane from the positive x-axis towards the
#'   positive y-axis, in degrees.
#' @param latitude Geographical latitude in degrees (-90 to 90).
#' @param declination,azimuth Direction clockwise from north, in degrees.
#' @param inclination,plunge Angle from the horizontal, in degrees, positive
#'   downwards.
#' @param dip_direction Dip direction of the plane, clockwise from north, in
#'   degrees.
#' @param dip Dip angle of the plane in degrees (0 to 90).
#'
#' @details
#' All functions use the polar form
#' \deqn{x = \sin\theta \cos\phi, \quad y = \sin\theta \sin\phi, \quad
#'   z = \cos\theta}
#' where \eqn{\theta} is the colatitude and \eqn{\phi} the longitude.
#'
#' The meaning of the axes depends on the coordinate system:
#' \describe{
#'   \item{Geographical}{x points to latitude 0, longitude 0, y to latitude 0,
#'     longitude 90 and z to the North Pole.}
#'   \item{Geological}{x points north, y east and z down.}
#' }
#'
#' `plane_to_vec3()` returns the downward pole (normal) of the plane, not its
#' dip vector. For the dip vector use `line_to_vec3(dip_direction, dip)`.
#'
#' @returns A `Vec3` object holding the x, y and z direction cosines.
#'
#' @references
#' Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). *Statistical Analysis
#' of Spherical Data*. Cambridge University Press.
#'
#' @seealso [vec3_to_polar()] and related functions for the inverse,
#'   and [astronomical_coordinates] for astronomical systems.
#'
#' @examples
#' polar_to_vec3(colatitude = 90, longitude = 0)
#' geographical_to_vec3(latitude = 50, longitude = 8)
#' geological_to_vec3(declination = 120, inclination = -30)
#' line_to_vec3(azimuth = 120, plunge = 30)
#' plane_to_vec3(dip_direction = 120, dip = 30)
#'
#' @name spherical_to_vec3
NULL

#' @rdname spherical_to_vec3
#' @export
polar_to_vec3 <- function(colatitude, longitude) {
  theta <- colatitude * pi / 180
  phi <- longitude * pi / 180
  
  Vec3(
    sin(theta) * cos(phi),
    sin(theta) * sin(phi),
    cos(theta)
  )
}

#' @rdname spherical_to_vec3
#' @export
geographical_to_vec3 <- function(latitude, longitude) {
  polar_to_vec3(colatitude = 90 - latitude, longitude = longitude)
}

#' @rdname spherical_to_vec3
#' @export
geological_to_vec3 <- function(declination, inclination) {
  polar_to_vec3(colatitude = 90 - inclination, longitude = declination)
}

#' @rdname spherical_to_vec3
#' @export
line_to_vec3 <- function(azimuth, plunge) {
  geological_to_vec3(declination = azimuth, inclination = plunge)
}

#' @rdname spherical_to_vec3
#' @export
plane_to_vec3 <- function(dip_direction, dip) {
  geological_to_vec3(declination = dip_direction + 180, inclination = 90 - dip)
}

#' Convert Cartesian vectors to spherical coordinates
#'
#' Convert Cartesian vectors to polar, geographical or geological coordinates.
#' These functions are the inverse of [polar_to_vec3()] and related functions.
#'
#' @param x A `Vec3` object, a three-column matrix or data frame with the x, y
#'   and z components, or a numeric vector of length 3. Vectors do not need to
#'   have unit length.
#'
#' @details
#' `vec3_to_polar()`, `vec3_to_geographical()` and `vec3_to_geological()` treat
#' `x` as directed vectors and keep their sense.
#'
#' `vec3_to_line()` and `vec3_to_plane()` treat `x` as undirected axes. Vectors
#' that point upwards (z < 0) are replaced by their antipode, so plunge and dip
#' are always between 0 and 90 degrees. `vec3_to_plane()` expects the pole of
#' the plane, as returned by [plane_to_vec3()].
#'
#' Some angles are not unique. The longitude, azimuth or declination of a
#' vector parallel to the z-axis and the dip direction of a horizontal plane
#' are arbitrary. A horizontal line has two equivalent azimuths, and a vertical
#' plane two equivalent dip directions, 180 degrees apart. Zero-length vectors
#' give `NA`.
#'
#' @returns A data frame with one row per vector and angles in degrees:
#' \describe{
#'   \item{`vec3_to_polar()`}{`colatitude` from 0 to 180, `longitude` from
#'     0 to below 360.}
#'   \item{`vec3_to_geographical()`}{`latitude` from -90 to 90, `longitude` from
#'     -180 to below 180.}
#'   \item{`vec3_to_geological()`}{`declination` from 0 to below 360, `inclination` from
#'     -90 to 90.}
#'   \item{`vec3_to_line()`}{`azimuth` from 0 to below 360, `plunge` from 0 to 90.}
#'   \item{`vec3_to_plane()`}{`dip_direction` from 0 to below 360, `dip` from
#'     0 to 90.}
#' }
#'
#' @inherit spherical_to_vec3 references
#'
#' @seealso [polar_to_vec3()] and related functions for the inverse,
#'   and [astronomical_coordinates] for astronomical systems.
#'
#' @examples
#' vec3_to_polar(c(0, 0, 1))
#' vec3_to_geographical(geographical_to_vec3(latitude = 50, longitude = 8))
#' vec3_to_geological(geological_to_vec3(declination = 120, inclination = -30))
#' vec3_to_line(line_to_vec3(azimuth = 120, plunge = 30))
#' vec3_to_plane(plane_to_vec3(dip_direction = 120, dip = 30))
#'
#' @name vec3_to_spherical
NULL

#' @rdname vec3_to_spherical
#' @export
vec3_to_polar <- function(x) {
  xyz <- as_xyz(x)
  # atan2() is more accurate than acos() near the poles and ignores length
  colatitude <- atan2(sqrt(xyz[, 1]^2 + xyz[, 2]^2), xyz[, 3]) * 180 / pi
  longitude <- atan2(xyz[, 2], xyz[, 1]) * 180 / pi
  
  zero <- which(rowSums(xyz^2) == 0)
  colatitude[zero] <- NA_real_
  longitude[zero] <- NA_real_
  
  data.frame(colatitude = colatitude, longitude = wrap_360(longitude))
}

#' @rdname vec3_to_spherical
#' @export
vec3_to_geographical <- function(x) {
  p <- vec3_to_polar(x)
  data.frame(
    latitude = 90 - p$colatitude,
    longitude = ifelse(p$longitude >= 180, p$longitude - 360, p$longitude)
  )
}

#' @rdname vec3_to_spherical
#' @export
vec3_to_geological <- function(x) {
  p <- vec3_to_polar(x)
  data.frame(declination = p$longitude, inclination = 90 - p$colatitude)
}

#' @rdname vec3_to_spherical
#' @export
vec3_to_line <- function(x) {
  g <- vec3_to_geological(point_down(x))
  data.frame(azimuth = g$declination, plunge = g$inclination)
}

#' @rdname vec3_to_spherical
#' @export
vec3_to_plane <- function(x) {
  g <- vec3_to_geological(point_down(x))
  data.frame(
    dip_direction = wrap_360(g$declination + 180),
    dip = 90 - g$inclination
  )
}

#' Convert between astronomical coordinates and Cartesian vectors
#'
#' Convert horizon, equatorial, ecliptic or galactic coordinates to unit
#' vectors (direction cosines) and back.
#'
#' @param azimuth Azimuth clockwise from north, in degrees.
#' @param altitude Angle above the horizon in degrees (-90 to 90).
#' @param right_ascension Right ascension in degrees. Multiply hours by 15.
#' @param declination Angle north of the celestial equator, in degrees (-90 to
#'   90). Not to be confused with the geological declination in
#'   [geological_to_vec3()].
#' @param longitude,latitude Ecliptic or galactic longitude and latitude in
#'   degrees.
#' @inheritParams vec3_to_spherical
#'
#' @details
#' Each system has its own right-handed axes:
#' \describe{
#'   \item{Horizon}{x points north, y west and z to the zenith.}
#'   \item{Equatorial}{x points to the vernal equinox, y to a right ascension
#'     of 90 degrees and z to the north celestial pole.}
#'   \item{Ecliptic}{x points to the vernal equinox, y to an ecliptic longitude
#'     of 90 degrees and z to the north ecliptic pole.}
#'   \item{Galactic}{x points to the galactic centre, y to a galactic longitude
#'     of 90 degrees and z to the north galactic pole.}
#' }
#'
#' These functions only change between angles and vectors within one system.
#' They do not rotate from one system to another, so vectors from different
#' systems must not be combined. This includes horizon and geological vectors:
#' [geological_to_vec3()] uses x north, y east and z down.
#'
#' The longitude, azimuth or right ascension of a vector parallel to the z-axis
#' is arbitrary. Zero-length vectors give `NA`.
#'
#' @returns
#' The `*_to_vec3()` functions return a `Vec3` object. The `vec3_to_*()`
#' functions return a data frame with one row per vector and angles in degrees.
#' Azimuth, right ascension and longitude range from 0 to below 360, and
#' altitude, declination and latitude from -90 to 90.
#'
#' @inherit spherical_to_vec3 references
#'
#' @seealso [polar_to_vec3()] and [vec3_to_polar()] for polar, geographical and
#'   geological coordinates.
#'
#' @examples
#' horizon_to_vec3(azimuth = 120, altitude = 30)
#' ecliptic_to_vec3(longitude = 200, latitude = -10)
#' galactic_to_vec3(longitude = 200, latitude = -10)
#'
#' # Right ascension of 6.75 hours
#' sirius <- equatorial_to_vec3(right_ascension = 6.75 * 15, declination = -16.7)
#' vec3_to_equatorial(sirius)
#'
#' @name astronomical_coordinates
NULL

#' @rdname astronomical_coordinates
#' @export
horizon_to_vec3 <- function(azimuth, altitude) {
  polar_to_vec3(colatitude = 90 - altitude, longitude = 360 - azimuth)
}

#' @rdname astronomical_coordinates
#' @export
equatorial_to_vec3 <- function(right_ascension, declination) {
  polar_to_vec3(colatitude = 90 - declination, longitude = right_ascension)
}

#' @rdname astronomical_coordinates
#' @export
ecliptic_to_vec3 <- function(longitude, latitude) {
  polar_to_vec3(colatitude = 90 - latitude, longitude = longitude)
}

#' @rdname astronomical_coordinates
#' @export
galactic_to_vec3 <- function(longitude, latitude) {
  polar_to_vec3(colatitude = 90 - latitude, longitude = longitude)
}

#' @rdname astronomical_coordinates
#' @export
vec3_to_horizon <- function(x) {
  p <- vec3_to_polar(x)
  data.frame(
    azimuth = wrap_360(360 - p$longitude),
    altitude = 90 - p$colatitude
  )
}

#' @rdname astronomical_coordinates
#' @export
vec3_to_equatorial <- function(x) {
  p <- vec3_to_polar(x)
  data.frame(right_ascension = p$longitude, declination = 90 - p$colatitude)
}

#' @rdname astronomical_coordinates
#' @export
vec3_to_ecliptic <- function(x) {
  p <- vec3_to_polar(x)
  data.frame(longitude = p$longitude, latitude = 90 - p$colatitude)
}

#' @rdname astronomical_coordinates
#' @export
vec3_to_galactic <- function(x) {
  p <- vec3_to_polar(x)
  data.frame(longitude = p$longitude, latitude = 90 - p$colatitude)
}

# Internal helpers -----------------------------------------------------------

# Coerce to a plain n x 3 numeric matrix
as_xyz <- function(x) {
  xyz <- if (is.null(dim(x))) {
    matrix(as.numeric(unlist(x)), ncol = 3)
  } else {
    unname(as.matrix(x))
  }
  if (!is.numeric(xyz) || ncol(xyz) != 3) {
    stop("`x` must have three numeric components (x, y, z).", call. = FALSE)
  }
  xyz + 0 # turns -0 into 0, which atan2() would treat differently
}

# Replace upward-pointing vectors by their antipode (z is positive down)
point_down <- function(x) {
  xyz <- as_xyz(x)
  up <- which(xyz[, 3] < 0)
  xyz[up, ] <- -xyz[up, ]
  xyz
}

# Wrap angles to [0, 360)
wrap_360 <- function(angle) {
  angle <- angle %% 360
  angle[which(angle >= 360)] <- 0 # tiny negative angles can round up to 360
  angle
}








vec2mat <- function(x) {
  vm <- if (is.null(dim(x))) {
    as.matrix(t(x))
  } else {
    as.matrix(x)
  }
  rownames(vm) <- rownames(x)
  vm
}


# fol2vec <- function(azi, inc) {
#   radians <- pi / 180
#   
#   azi <- azi * radians
#   inc <- inc * radians
#   
#   ca <- cos(azi)
#   sa <- sin(azi)
#   ci <- cos(inc)
#   si <- sin(inc)
#   
#   matrix(
#     c(
#       -ca * si,
#       -sa * si,
#       ci
#     ),
#     ncol = 3,
#     dimnames = list(
#       rownames(azi),
#       c("x", "y", "z")
#     )
#   )
# }
fol2vec <- function(azi, inc) plane_to_vec3(azi, inc)

# lin2vec <- function(azi, inc) {
#   radians <- pi / 180
#   azi <- azi * radians
#   inc <- inc * radians
#   
#   ca <- cos(azi)
#   sa <- sin(azi)
#   ci <- cos(inc)
#   si <- sin(inc)
#   
#   matrix(
#     c(
#       ca * ci,
#       sa * ci,
#       si
#     ),
#     ncol = 3,
#     dimnames = list(
#       rownames(azi),
#       c("x", "y", "z")
#     )
#   )
# }
lin2vec <- function(azi, inc) line_to_vec3(azi, inc)

# vec2lin <- function(x, y, z) {
#   xyz <- matrix(
#     c(x, y, z),
#     ncol = 3
#   )
#   n <- vnorm(xyz) # normalized vector
#   nz <- n[, 3]
#   azimuth_rad <- atan2(n[, 2], n[, 1]) %% (2 * pi)
#   plunge_rad <- asin(nz)
#   
#   degree <- 180 / pi
#   azimuth <- azimuth_rad * degree
#   plunge <- plunge_rad * degree
#   
#   i <- plunge < 0
#   plunge[i] <- -plunge[i]
#   azimuth[i] <- (azimuth[i] + 180) %% 360
#   
#   matrix(
#     c(
#       azimuth,
#       plunge
#     ),
#     ncol = 2,
#     dimnames = list(
#       rownames(x),
#       c("azimuth", "plunge")
#     )
#   )
# }
vec2lin <- function(x, y, z) vec3_to_line(cbind(x, y, z))

# vec2fol <- function(x, y, z) {
#   n <- vnorm(cbind(x, y, z)) # normalized vector
#   nz <- n[, 3]
#   
#   dip_direction_rad <- (atan2(n[, 2], n[, 1]) + pi) %% (2 * pi)
#   dip_rad <- pi / 2 - asin(nz)
#   
#   degree <- 180 / pi
#   dip_direction <- dip_direction_rad * degree
#   dip <- dip_rad * degree
#   
#   i <- dip < 0
#   dip[i] <- -dip[i]
#   dip_direction[i] <- (dip_direction[i] + 180) %% 360
#   
#   matrix(
#     c(
#       dip_direction,
#       dip
#     ),
#     ncol = 2,
#     dimnames = list(
#       rownames(x),
#       c("dip_direction", "dip")
#     )
#   )
# }
vec2fol <- function(x, y, z) vec3_to_plane(cbind(x, y, z))

# correct_inc <- function(azi, inc) {
#   if (inc > 90) {
#     inc <- 180 - inc
#     azi <- (azi + 180) %% 360
#   } else if (inc < 0) {
#     inc <- abs(inc)
#     azi <- (azi + 180) %% 360
#   }
#   c(azi, inc)
# }
