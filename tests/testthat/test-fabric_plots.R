test_that("Lisle intensity of vollmer() does not depend on the sample size", {
  x <- vollmer(example_planes)
  expect_equal(x[["I"]], shape_params(example_planes)$Lisle_intensity)
  expect_equal(x[["I"]], 5 * x[["D"]]^2)
  expect_equal(vollmer(rbind(example_planes, example_planes))[["I"]], x[["I"]])

  # range from 0 (uniform) to 5 (identical axes)
  expect_equal(vollmer(Line(c(0, 90, 0), c(0, 0, 90)))[["I"]], 0)
  expect_equal(vollmer(Line(rep(120, 5), rep(50, 5)))[["I"]], 5)
})

test_that("hsu_plot() accepts an ellipsoid", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  x <- ellipsoid_from_stretch(4, 2, 1)
  res <- hsu_plot(x)
  expect_equal(res$lode, lode(x))
  expect_equal(res$es, nadai(x))
  expect_equal(hsu_plot(list(x)), res)
})
