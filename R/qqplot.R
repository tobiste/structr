#' Quantile-Quantile Plots
#' 
#' Graphical device to test the goodness-of-fit of the Fisher model. Three plots 
#' are generated which permit a general assessment of the plausibility of the model, 
#' and ready identification of any isolated points subject to whose omission or 
#' adjustment the model would appear reasonable.
#' 
#' @param y object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or `"Fault"`,
#' where the rows are the observations and the columns are the coordinates.
#' @param ... passed to methods
#' 
#' @details The first and second plots are specifically concerned with the distribution
#' of the deviations from the pole, and with the distribution of the longitudes or 
#' azimuths of these deviations.
#' The third plot is a check on the independence or otherwise of the deviation 
#' and the longitude of this deviation.
#' Any outliers in the data set will tend to show up in the colatitude pot. The 
#' first and third plots provide separate graphical estimates of \eqn{\kappa}, 
#' which should be in reasonable agreement if the underlying distribution is Fisherian.
#' 
#' @return NULL
#' 
#' @exportS3Method stats::qqplot
#' 
#' @references
#' Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). *Statistical Analysis
#' of Spherical Data*. Cambridge University Press.
#'  
#' @examples
#' data(fisher_B2)
#' fisher_B2_vec <- geological_to_vec3(fisher_B2[, 1], fisher_B2[, 2])
#' fisher_qqplot(fisher_B2_vec)
qqplot.spherical <- function(y, ...) {
  x <- Vec3(y)
  
  xmean <- sph_mean(x)
  xmean_polar <- vec3_to_polar(xmean)
  
  
  xrot <- transform_linear(x, A = rotm_fisher(xmean_polar[1, 1], xmean_polar[1, 2], 0))
  xrot_polar <- vec3_to_polar(xrot)
  
  n <- nrow(x)
  i <- stats::ppoints(n)
  
  colat <- deg2rad(xrot_polar$colatitude)
  xc <- 1 - cos(colat)
  ec <- stats::qexp(i)
  
  lon <- xrot_polar$longitude
  xl <- lon / 360
  ul <- stats::qunif(i)
  
  pole <- c(colatitude = 90 - xmean_polar[1, 1], longitude = xmean_polar[1, 2] - 180)
  term <- transform_linear(x, A = rotm_fisher(pole[1], pole[2], 0)) |>
    vec3_to_polar() |>
    as.matrix()
  term_rad <- deg2rad(term)
  xp <- (term_rad[, "longitude"] - pi) * sqrt(sin(term_rad[, "colatitude"]))
  np <- stats::qnorm(i)
  
  
  par(mfrow = c(1, 3), xpd = FALSE)
  # Plot a
  lmc <- stats::lm(sort(xc) ~ ec + 0)
  stats::qqplot(ec, xc, xlab = "exponential quantile", ylab = "sample quantile", main = "Colatitude plot")
  #qqline(xc, distribution = function(p) qexp(p), col = "red")
  graphics::abline(0, stats::coef(lmc), col = "red")
  
  kappa_c <- 1 / lmc$coefficients
  graphics::mtext(bquote(hat(kappa) == .(round(kappa_c, 3))))
  
  # Plot b
  stats::qqplot(ul, xl, xlab = "uniform quantile", ylab = "sample quantile", main = "Longitude plot")
  abline(coef = c(0, 1), col = "red")
  
  # Plot c
  lmp <- stats::lm(sort(xp) ~ np + 0)
  stats::qqplot(np, xp, xlab = "normal quantile", ylab = "sample quantile", main = "Two-variable plot")
  #qqline(xp, distribution = function(p) qnorm(p), col = "red")
  graphics::abline(0, stats::coef(lmp), col = "red")
  
  kappa_p <- 1 / lmp$coefficients^2
  graphics::mtext(bquote(hat(kappa) == .(round(kappa_p, 3))))
}
