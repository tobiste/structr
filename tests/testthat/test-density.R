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
  
  # the default is the von Mises-Fisher kernel
  expect_equal(density(x), density(x, kernel = "vmf"))
  expect_error(density(x, sigma = 3, kernel = "vmf"), "sigma")
  expect_error(density(x, sigma = 3, vmf_hw = 10), "sigma")
  # FUN or sigma select the counting methods
  kamb <- density(x, kamb = TRUE)
  expect_false(isTRUE(all.equal(kamb, density(x))))
  expect_equal(density(x, sigma = 3), kamb)
  expect_equal(density(x, FUN = exponential_kamb), kamb)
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

test_that("the methods are related as described in the documentation", {
  set.seed(1)
  n <- 100
  x <- rvmf(n, Line(120, 40), 15)
  r <- Ray(x[, 1], x[, 2])
  l <- Line(r)
  f <- 2 * (1 + n / 9)
  hw <- function(k) 180 / pi / sqrt(k)
  # exponential Kamb is a von Mises-Fisher kernel
  expect_equal(density(l, kamb = TRUE)$density / 3, density(l, kernel = "vmf", vmf_hw = hw(f))$density, tolerance = 1e-6)
  expect_equal(density(r, kamb = TRUE)$density / 3, density(r, kernel = "vmf", vmf_hw = hw(f / 2))$density, tolerance = 1e-6)
  # Kamb: the area fraction of the circle is p
  p <- 9 / (n + 9)
  d <- c(1, 1 - p + 1e-9, 1 - p - 1e-9)
  k <- kamb_count(d, 3, n)
  expect_equal(k$count, c(1, 1, 0))
  expect_equal(k$units, sqrt(n * p * (1 - p)))
})

test_that("leaving out the far end of an axis does not change the kernels", {
  d <- seq(-1, 1, length.out = 501)
  both_ends <- function(f, k) (f(d, k, FALSE) + f(-d, k, FALSE)) / 2
  for (k in c(1, 49.9, 50.1, 61, 400)) {
    expect_lt(max(abs(.vmf_kernel(d, k) - both_ends(.vmf_kernel, k))), 1e-12)
    expect_lt(max(abs(.poussin_kernel(d, k) - both_ends(.poussin_kernel, k))), 1e-12)
  }
})

test_that("the default bandwidth works for very small and very large samples", {
  set.seed(1)
  for (x in list(Line(10, 20), Line(c(10, 10), c(20, 20)), Ray(c(0, 180), c(90, -90)))) {
    for (method in c("cross", "rot")) {
      d <- density(x[1, ], n = 32, vmf_optimal = method)$density
      expect_true(all(is.finite(d[!is.na(d)])) && any(!is.na(d)))
    }
    d <- density(x, n = 32)$density
    expect_true(all(is.finite(d[!is.na(d)])) && any(!is.na(d)))
  }
  
  # the bandwidth of a subsample is close to that of the full sample
  xyz <- unname(unclass(Vec3(rvmf(4000, Line(120, 40), 20))))
  full <- function(k) .vmf_bandwidth(xyz[k, ])
  expect_equal(.vmf_bandwidth(xyz), full(1:2000) * 2^(-1 / 6), tolerance = 0.15)
})
