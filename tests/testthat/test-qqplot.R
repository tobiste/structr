vec <- geological_to_vec3(fisher_B2[, 1], fisher_B2[, 2])

# run a plot on a null device
draw <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  force(expr)
}

test_that("qqplot() has a method for spherical objects", {
  expect_null(draw(qqplot(vec, col = "red")))
  expect_invisible(draw(qqplot(Ray(vec))))
})

test_that("qqplot() leaves par() unchanged", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  before <- graphics::par("mfrow", "xpd")
  qqplot(vec)
  expect_identical(graphics::par("mfrow", "xpd"), before)
})

test_that("qqplot() rejects axes and a second spherical sample", {
  expect_error(draw(qqplot(Line(vec))), "directed vectors")
  expect_error(draw(qqplot(vec, vec)), "one spherical sample")
})

test_that("qqplot() still works as stats::qqplot() for other objects", {
  a <- c(3, 1, 2, 5)
  b <- c(2, 9, 4)
  expect_identical(
    qqplot(a, b, plot.it = FALSE),
    stats::qqplot(a, b, plot.it = FALSE)
  )
  expect_identical(qqplot(a, b, FALSE), stats::qqplot(a, b, FALSE)) # by position
  a <- stats::qnorm(stats::ppoints(30))
  b <- stats::qexp(stats::ppoints(25))
  expect_identical(
    qqplot(y = b, x = a, plot.it = FALSE, conf.level = 0.9),
    stats::qqplot(a, b, plot.it = FALSE, conf.level = 0.9)
  )
})
