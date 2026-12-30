# Rotate the unit vectors of `x` to their mean direction and return the sorted
# samples shared by fisher_goodness_of_fit() and sph_qqplot():
#   colatitude    1 - cos(theta'), approx. exponential with rate kappa
#   longitude     phi' / (2 * pi), uniform on [0, 1)
#   two_variable  (phi'' - pi) * sqrt(sin(theta'')), approx. N(0, 1 / kappa)
.fisher_samples <- function(x) {
  if (is.Line(x)) stop("`x` must be directed vectors, not axes.", call. = FALSE)
  
  X <- unname(as.matrix(Vec3(x)))
  X <- X / sqrt(rowSums(X^2))
  
  # only the direction of the resultant matters here
  centre <- vec3_to_polar(rbind(colSums(X)))
  A <- rotm_fisher(centre[1, 1], centre[1, 2], 0)
  R <- X %*% t(A) # A %*% x for each row; the mean direction is now the z-axis
  
  theta <- atan2(sqrt(R[, 1]^2 + R[, 2]^2), R[, 3])
  phi <- atan2(R[, 2], R[, 1]) %% (2 * pi)
  
  # Same as rotating to the pole (90 - colatitude, longitude - 180), where
  # phi'' - pi = atan2(y', z') and sin(theta'') = sqrt(y'^2 + z'^2)
  two_variable <- atan2(R[, 2], R[, 3]) * (R[, 2]^2 + R[, 3]^2)^(1 / 4)
  
  list(
    n = nrow(X),
    colatitude = sort(2 * sin(theta / 2)^2), # 1 - cos(theta) without cancellation
    longitude = sort(phi / (2 * pi)),
    two_variable = sort(two_variable)
  )
}

#' Quantile-Quantile Plots
#' 
#' Graphical device to test the goodness-of-fit of the Fisher model. Three plots 
#' are generated which permit a general assessment of the plausibility of the model, 
#' and ready identification of any isolated points subject to whose omission or 
#' adjustment the model would appear reasonable.
#' 
#' @inheritParams sph_mean
#' @param ... arguments passed to [graphics::abline()]
#' 
#' @details The first (*Colatitude plot*) and second (*Longitude plots*) plots are specifically concerned with the distribution
#' of the deviations from the pole, and with the distribution of the longitudes or 
#' azimuths of these deviations.
#' The third plot (*Two-variable plot*) is a check on the independence or otherwise of the deviation 
#' and the longitude of this deviation.
#' Any outliers in the data set will tend to show up in the colatitude pot. The 
#' first and third plots provide separate graphical estimates of \eqn{\kappa}, 
#' which should be in reasonable agreement if the underlying distribution is Fisherian.
#' 
#' @return `NULL`
#' 
#' @export
#' 
#' @seealso [fisher_goodness_of_fit()] for formal testing the Fisher model
#' 
#' @references
#' Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). *Statistical Analysis
#' of Spherical Data*. Cambridge University Press.
#'  
#' @examples
#' data(fisher_B2)
#' fisher_B2_vec <- geological_to_vec3(fisher_B2[, 1], fisher_B2[, 2])
#' sph_qqplot(fisher_B2_vec, col = 'red')
#' Quantile-Quantile Plots
#'
#' Graphical device to test the goodness-of-fit of the Fisher model. Three plots
#' are generated which permit a general assessment of the plausibility of the model,
#' and ready identification of any isolated points subject to whose omission or
#' adjustment the model would appear reasonable.
#'
#' @inheritParams sph_mean
#' @param ... arguments passed to [graphics::abline()]
#'
#' @details The first (*Colatitude plot*) and second (*Longitude plot*) plots are specifically concerned with the distribution
#' of the deviations from the pole, and with the distribution of the longitudes or
#' azimuths of these deviations.
#' The third plot (*Two-variable plot*) is a check on the independence or otherwise of the deviation
#' and the longitude of this deviation.
#' Any outliers in the data set will tend to show up in the colatitude plot. The
#' first and third plots provide separate graphical estimates of \eqn{\kappa},
#' which should be in reasonable agreement if the underlying distribution is Fisherian.
#'
#' The plotted samples are the ones tested by [fisher_goodness_of_fit()].
#'
#' @return `NULL`, invisibly
#'
#' @export
#'
#' @seealso [fisher_goodness_of_fit()] for formal testing the Fisher model
#'
#' @references
#' Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). *Statistical Analysis
#' of Spherical Data*. Cambridge University Press.
#'
#' @examples
#' data(fisher_B2)
#' fisher_B2_vec <- geological_to_vec3(fisher_B2[, 1], fisher_B2[, 2])
#' sph_qqplot(fisher_B2_vec, col = 'red')
sph_qqplot <- function(x, ...) {
  s <- .fisher_samples(x)
  p <- stats::ppoints(s$n, a = 0.5) # (i - 0.5) / n for every n
  
  # slope of the least-squares line through the origin
  slope <- function(q, y) sum(q * y) / sum(q^2)
  
  op <- graphics::par(mfrow = c(1, 3), xpd = FALSE)
  on.exit(graphics::par(op))
  
  # Plot a
  q <- stats::qexp(p)
  b <- slope(q, s$colatitude)
  graphics::plot(q, s$colatitude, xlab = "exponential quantile", ylab = "sample quantile", main = "Colatitude Q-Q Plot")
  graphics::abline(0, b, ...)
  graphics::mtext(bquote(hat(kappa) == .(round(1 / b, 3))))
  
  # Plot b
  graphics::plot(p, s$longitude, xlab = "uniform quantile", ylab = "sample quantile", main = "Longitude Q-Q Plot")
  graphics::abline(0, 1, ...)
  
  # Plot c
  q <- stats::qnorm(p)
  b <- slope(q, s$two_variable)
  graphics::plot(q, s$two_variable, xlab = "normal quantile", ylab = "sample quantile", main = "Two-Variable Q-Q Plot")
  graphics::abline(0, b, ...)
  graphics::mtext(bquote(hat(kappa) == .(round(1 / b^2, 3))))
  
  invisible(NULL)
}
