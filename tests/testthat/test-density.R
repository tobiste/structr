# Schaeben (1997), Table 1, p. 372
test_that("halfwidth and concentration match Table 1", {
  k <- c(5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90, 100, 125, 150, 175, 200, 250, 300, 350, 400, 500)
  b <- c(
    84.35, 59.99, 49.08, 42.54, 38.07, 34.77, 32.20, 30.13, 28.41, 26.95, 24.61, 22.79, 21.32, 20.10,
    19.07, 17.06, 15.57, 14.42, 13.49, 12.06, 11.01, 10.20, 9.54, 8.53
  )
  expect_lt(max(abs(.poussin_halfwidth(k) * 180 / pi - b)), 0.0051)
  expect_equal(.poussin_kappa(.poussin_halfwidth(k)), k)
})

test_that("the de la Vallee Poussin kernel has the mean 1 on the sphere", {
  for (k in c(0, 0.5, 3, 50, 800)) {
    for (axial in c(TRUE, FALSE)) {
      m <- integrate(function(t) .poussin_kernel(t, k, axial) / 2, -1, 1, rel.tol = 1e-9, subdivisions = 1000)
      expect_equal(m$value, 1, tolerance = 1e-6)
    }
  }
  # half of the maximum at b / 2
  k <- 20
  expect_equal(.poussin_kernel(cos(.poussin_halfwidth(k) / 2), k, FALSE), .poussin_kernel(1, k, FALSE) / 2)
  # the kernel of an axis is even
  expect_equal(.poussin_kernel(0.3, k), .poussin_kernel(-0.3, k))
})

test_that("density() with the de la Vallee Poussin kernel", {
  set.seed(1)
  x <- rvmf(60, Line(120, 40), 15)
  l <- Line(x[, 1], abs(x[, 2]))
  r <- Ray(x[, 1], x[, 2])
  
  # the grid has equal areas
  m <- function(...) mean(density(..., kernel = "poussin", n = 256)$density, na.rm = TRUE)
  expect_equal(m(l, halfwidth = 30), 1, tolerance = 2e-3)
  expect_equal(m(r, halfwidth = 30) + m(r, halfwidth = 30, upper.hem = TRUE), 2, tolerance = 2e-3)
  
  # one axis: the value at the center of the net
  d <- density(Line(0, 90), kernel = "poussin", halfwidth = 59.99, n = 101)
  expect_equal(d$density[51, 51], 11 / 2, tolerance = 1e-3)
  
  # integer weights are repeated observations
  w <- rep(1:3, 20)
  a <- density(l, kernel = "poussin", halfwidth = 25, weights = w)
  b <- density(l[rep(1:60, w), ], kernel = "poussin", halfwidth = 25)
  expect_equal(a$density, b$density)
  
  # the optimal halfwidth is returned and reproduces the density
  for (method in c("cross", "rot")) {
    a <- density(l, kernel = "poussin", vmf_optimal = method)
    b <- density(l, kernel = "poussin", halfwidth = a$halfwidth)
    expect_equal(a$density, b$density)
  }
})

test_that("arguments of the kernels", {
  x <- Line(c(10, 20, 30), c(40, 45, 50))
  expect_equal(density(x, kernel = "vmf"), density(x, kamb = FALSE))
  expect_error(density(x, kernel = "poussin", kamb = TRUE), "kamb")
  expect_error(density(x, kernel = "poussin", vmf_hw = 10), "halfwidth")
  expect_error(density(x, halfwidth = 10), "poussin")
  expect_error(density(x, kernel = "poussin", halfwidth = 400))
  expect_error(density(x, kernel = "other"))
})

test_that("contour functions accept the de la Vallee Poussin kernel", {
  pdf(NULL)
  on.exit(dev.off())
  p <- Plane(c(10, 20, 30, 200), c(40, 45, 50, 10))
  params <- list(kernel = "poussin", halfwidth = 30)
  d <- density(p, kernel = "poussin", halfwidth = 30)
  for (f in list(contour, contourf, image)) {
    expect_equal(f(p, density.params = params), d)
    expect_equal(f(d), d)
    expect_error(f(p, kernel = "poussin"), "density.params")
  }
})
