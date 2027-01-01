#' Ellipsoid class
#'
#' In deformation analysis, the quadratic forms of the three-dimensional stretches
#' are represented by the `ellipsoid` class.
#' It can be used to represents either ellipsoid objects or finite strain ellipsoids.
#'
#' @param x Either a symmetric matrix (the ellipsoid tensor) or a `"defgrad"`
#' object. The product of two `"defgrad"` objects is a plain matrix: convert it
#' with [as.defgrad()] first.
#' @param left logical. `TRUE`  for left Cauchy–Green deformation tensor (or
#' Finger deformation tensor, the default), `FALSE` for right Cauchy–Green deformation tensor (or Green’s deformation tensor)
#' @param ... optional parameters passed to function call.
#'
#' @name ellipsoid-class
#' @family ellipsoid
#' @seealso [ortensor()]
#'
#' @details
#' The eigenvalues \eqn{\lambda} of the deformation matrix are the quadratic
#' forms of the principal stretches \eqn{s} (\eqn{s = 1 + \epsilon = l/l_0}).
#'
#' @returns
#' `is.ellipsoid` returns `TRUE` if `x` is an `"ellipsoid"` object, and `FALSE` otherwise.
#'
#' `as.ellipsoid` coerces a 3x3 matrix into an `"ellipsoid"` object.
#'
#' @examples
#' test <- as.ellipsoid(diag(3))
#' is.ellipsoid(test)
#'
#' R <- defgrad_from_ratio(2, 3)
#' ellipsoid(R)
NULL

#' @rdname ellipsoid-class
#' @export
is.ellipsoid <- function(x) inherits(x, "ellipsoid")

#' @rdname ellipsoid-class
#' @export
as.ellipsoid <- function(x) .as_tensor(x, "ellipsoid")

#' @rdname ellipsoid-class
#' @export
ellipsoid <- function(x, left, ...) UseMethod("ellipsoid")

#' @rdname ellipsoid-class
#' @export
ellipsoid.default <- function(x, left = NULL, ...) {
  x <- as.matrix(x)
  if (!isSymmetric(unname(unclass(x)))) {
    stop("`x` is not symmetric. Use `as.defgrad(x)` for a deformation gradient", call. = FALSE)
  }
  as.ellipsoid(x)
}

#' @rdname ellipsoid-class
#' @export
ellipsoid.defgrad <- function(x, left = TRUE, ...) {
  x <- unclass(x)
  as.ellipsoid(if (isTRUE(left)) tcrossprod(x) else crossprod(x))
}

#' @exportS3Method base::print
print.ellipsoid <- function(x, ...) {
  cat("Ellipsoid tensor\n")
  print(unclass(x), ...)
  invisible(x)
}


#' Ellipsoid tensor from principal stretches
#'
#' Return diagonal tensor defined by magnitudes of principal stretches
#'
#' @param x,y,z numeric. Magnitudes of principal stretches
#'
#' @returns object of class `"ellipsoid"`
#' @export
#'
#' @details
#' The eigenvalues \eqn{\lambda} of the deformation matrix are the quadratic
#' forms of the principal stretches \eqn{s} (\eqn{s = 1 + \epsilon = l/l_0}).
#'
#' @family ellipsoid
#'
#' @examples
#' el <- ellipsoid_from_stretch(4, 3, 1)
#' principal_stretch(el)
#'
#' lapply(seq.int(nrow(hossack1968)), function(i) {
#'   ellipsoid_from_stretch(hossack1968[i, 3], hossack1968[i, 2], hossack1968[i, 1])
#' })
ellipsoid_from_stretch <- function(x = 1, y = 1, z = 1) {
  as.ellipsoid(diag(c(x, y, z)^2))
}


#' Ellipsoid shape parameters
#'
#' @param x numeric. either a 3-element vector giving the ellipsoid's semi-axis
#' lengths (in any order), or an object of class `"ellipsoid"`, `"defgrad"`,
#' `"ortensor"`, `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or `"Fault"`, for
#' which the semi-axes are given by [principal_stretch()].
#' @param ... optional arguments passed to [ortensor()] if `x` is orientation data
#'
#' @returns number. `flinn()` returns a list with the elements `k` and `d`, and
#' `kind()` a character (see [shape_params()] for the types).
#' @family ellipsoid
#' @name ellipsoid-params
#'
#' @details The natural strain is
#' \deqn{\bar{\epsilon}_i = \log s_i = \log(1 + \epsilon_i)} with \eqn{s_1 \geq s_2 \geq s_3} the semi-axis lengths of the ellipsoid, or
#' \eqn{\epsilon_i} the strains (elongation) given by \eqn{\epsilon = \frac{l-l_0}{l_0}} (hence \eqn{s = \frac{l}{l_0}}).
#'
#' Lode's parameter for **strain symmetry**:
#' \deqn{\nu = \frac{2 \bar{\epsilon}_2 - \bar{\epsilon}_1 - \bar{\epsilon}_3}{\bar{\epsilon}_1-\bar{\epsilon}_3}}
#' with \eqn{\bar{\epsilon}_1 \geq \bar{\epsilon}_2 \geq \bar{\epsilon}_3}. Note that \eqn{\nu} is undefined for spheres,
#' but we arbitrarily declare \eqn{\nu=0} for them (plane strain).
#' Otherwise \eqn{-1 \leq \nu \leq 1}. \eqn{\nu=-1} for prolate spheroids (constriction) and \eqn{\nu=1} for oblate spheroids (flattening).
#'
#' **Octahedral shear strain** \eqn{\bar{\epsilon}_s} (Nádai 1963):
#' \deqn{\bar{\epsilon}_s = \sqrt{\frac{(\bar{\epsilon}_1 - \bar{\epsilon}_2)^2 + (\bar{\epsilon}_2 - \bar{\epsilon}_3)^2 + (\bar{\epsilon}_1 - \bar{\epsilon}_3)^2 }{3}}}
#' This is the amount of strain assuming coaxial deformation (pure-shear).
#'
#' **Strain symmetry** (Flinn 1963):
#' \deqn{k = \frac{s_1/s_2 - 1}{s_2/s_3 - 1}}
#' The value ranges from 0 to \eqn{\infty}, and is 0 for oblate ellipsoids
#' (flattening), 1 for plane strain and  \eqn{\infty} for prolate ellipsoids (constriction).
#'
#' and **strain intensity** (Flinn 1963):
#' \deqn{d = \sqrt{(s_1/s_2 - 1)^2 + (s_2/s_3 - 1)^2}}
#' This is analogous to Nadai's strain parameter.
#'
#' Jelinek (1981)'s \eqn{P_j} parameter:
#' \deqn{P_j = \exp\left(\sqrt{2 \vec{v}\cdot \vec{v}}\right) = \exp(\sqrt{2}\, \bar{\epsilon}_s)}
#' with \eqn{\vec{v} = \bar{\epsilon}_i - \frac{\sum \bar{\epsilon}_i}{3}}. Jelinek defined it for
#' the principal susceptibilities. Here, it is calculated from the semi-axes.
#'
#' **Invariants** of the natural strain: size
#' \eqn{\bar{\epsilon}_1 + \bar{\epsilon}_2 + \bar{\epsilon}_3}, strain
#' \eqn{\bar{\epsilon}_1 \bar{\epsilon}_2 + \bar{\epsilon}_2 \bar{\epsilon}_3 + \bar{\epsilon}_3 \bar{\epsilon}_1},
#' and shape \eqn{\bar{\epsilon}_1 \bar{\epsilon}_2 \bar{\epsilon}_3}.
#'
#' @references
#' Flinn, Derek.(1963): "On the statistical analysis of fabric diagrams."
#' Geological Journal 3.2: 247-253.
#'
#' Lode, Walter (1926): "Versuche über den Einfluß der mittleren Hauptspannung
#' auf das Fließen der Metalle Eisen, Kupfer und Nickel“
#'  (*"Experiments on the influence of the mean principal stress on the flow of
#'  the metals iron, copper and nickel"*], Zeitschrift für Physik, vol. 36 (November),
#'  pp. 913–939, \doi{10.1007/BF01400222}
#'
#' Nádai, A., and Hodge, P. G., Jr. (1963): "Theory of Flow and Fracture of Solids,
#' vol. II." ASME. J. Appl. Mech. December 1963; 30(4): 640. \doi{10.1115/1.3636654}
#'
#' Jelinek, Vit. "Characterization of the magnetic fabric of rocks."
#' Tectonophysics 79.3-4 (1981): T63-T67.
#'
#' @seealso [shape_params()], [ot_eigen()], [hsu_plot()], [flinn_plot()]
#' @examples
#' # Generate some random orientation data
#' set.seed(20250411)
#' dat <- rvmf(100, k = 20)
#' s <- principal_stretch(dat)
#'
#' # Volume of ellipsoid
#' volume(s)
#'
#' #  Size-related tensor invariant of ellipsoids
#' size_invariant(s)
#'
#' # Strain-related tensor invariant of ellipsoids
#' strain_invariant(s)
#'
#' # Shape-related tensor invariant of ellipsoids
#' shape_invariant(s)
#'
#' # Lode's shape parameter for the strain symmetry ratio
#' lode(s)
#'
#' # Nadai's octahedral shear strain
#' nadai(s)
#'
#' # Jelinek Pj parameter
#' jelinek(s)
#'
#' # Flinn's intensity and symmetry parameters
#' flinn(s)
#'
#' kind(s)
#'
#' # Ellipsoid data
#' hossack_ell <- lapply(seq.int(nrow(hossack1968)), function(i) {
#'   ellipsoid_from_stretch(hossack1968[i, 3], hossack1968[i, 2], hossack1968[i, 1])
#' })
#' sapply(hossack_ell, nadai)
NULL

# Semi-axis lengths in decreasing order
.semi_axes <- function(x, ...) {
  s <- if (is.matrix(x)) principal_stretch(x, ...) else as.numeric(unlist(x))
  if (length(s) != 3L || any(s < 0, na.rm = TRUE)) {
    stop("`x` must be a tensor, or have three non-negative semi-axis lengths", call. = FALSE)
  }
  if (anyNA(s)) return(rep(NA_real_, 3L))
  sort(unname(s), decreasing = TRUE)
}

# Axial ratios of decreasing semi-axes. Two axes of zero length have the ratio 1.
.axial_ratios <- function(s) {
  a <- s[c(1, 2, 1)]
  b <- s[c(2, 3, 3)]
  stats::setNames(ifelse(a == b, 1, a / b), c("Rxy", "Ryz", "Rxz"))
}

#' @rdname ellipsoid-params
#' @export
volume <- function(x, ...) 4 / 3 * pi * prod(.semi_axes(x, ...))

#' @rdname ellipsoid-params
#' @export
lode <- function(x, ...) {
  e <- log(.axial_ratios(.semi_axes(x, ...)))
  if (anyNA(e)) return(NA_real_)
  if (e[["Rxz"]] == 0) return(0) # sphere
  # one or two axes of zero length
  if (is.infinite(e[["Rxz"]])) return(if (is.infinite(e[["Rxy"]])) -1 else 1)
  (e[["Ryz"]] - e[["Rxy"]]) / e[["Rxz"]]
}

#' @rdname ellipsoid-params
#' @export
nadai <- function(x, ...) {
  e <- log(.axial_ratios(.semi_axes(x, ...)))
  sqrt(sum(e^2) / 3)
}

#' @rdname ellipsoid-params
#' @export
jelinek <- function(x, ...) exp(sqrt(2) * nadai(x, ...))

#' @rdname ellipsoid-params
#' @export
flinn <- function(x, ...) {
  r <- .axial_ratios(.semi_axes(x, ...)) - 1
  list(k = r[["Rxy"]] / r[["Ryz"]], d = sqrt(r[["Rxy"]]^2 + r[["Ryz"]]^2))
}

#' @rdname ellipsoid-params
#' @export
size_invariant <- function(x, ...) sum(log(.semi_axes(x, ...)))

#' @rdname ellipsoid-params
#' @export
strain_invariant <- function(x, ...) {
  e <- log(.semi_axes(x, ...))
  e[1] * e[2] + e[2] * e[3] + e[3] * e[1]
}

#' @rdname ellipsoid-params
#' @export
shape_invariant <- function(x, ...) prod(log(.semi_axes(x, ...)))

#' @rdname ellipsoid-params
#' @export
kind <- function(x, ...) {
  s <- .semi_axes(x, ...)
  nu <- lode(s)
  if (is.na(nu)) return(NA_character_)
  if (.near(nadai(s), 0)) return("O")
  
  if (nu < -0.75) {
    "L"
  } else if (nu < -0.15) {
    "LLS"
  } else if (nu <= 0.15) {
    "LS"
  } else if (nu <= 0.75) {
    "SSL"
  } else {
    "S"
  }
}
