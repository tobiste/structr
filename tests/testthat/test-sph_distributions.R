mus <- list(Vec3(1, 2, -2), Vec3(0, 1, 0), Vec3(0, -1, 0), Vec3(0, 0, 1), Ray(120, 50), Line(120, 50), Plane(120, 50))
A <- matrix(c(1, 2, 0, 2, -3, 1, 0, 1, 4), 3)

# points and weights to integrate over the whole sphere
gl <- pracma::gaussLegendre(200, -1, 1)
phi <- 2 * pi * (1:400) / 400
r <- sqrt(1 - gl$x^2)
grid <- Vec3(cbind(c(outer(r, cos(phi))), c(outer(r, sin(phi))), rep(gl$x, 400)))
integrate_sphere <- function(f) sum(f * rep(gl$w, 400)) * 2 * pi / 400

test_that("densities integrate to 1", {
  for (mu in mus) {
    expect_equal(integrate_sphere(dvmf(grid, mu, 10)), 1)
    expect_equal(integrate_sphere(dvmf(grid, mu, 10, axial = TRUE)), 1)
    expect_equal(integrate_sphere(dkent(grid, mu, 20, 8)), 1)
    expect_equal(integrate_sphere(dfb(grid, mu, 5, A)), 1)
    expect_equal(integrate_sphere(dwatson(grid, mu, 10)), 1)
    expect_equal(integrate_sphere(dwatson(grid, mu, -10)), 1)
  }
  expect_equal(integrate_sphere(dbingham(grid, A)), 1)
  expect_equal(integrate_sphere(dunif.spherical(grid)), 1)
})

test_that("special cases agree", {
  mu <- mus[[1]]
  expect_equal(dvmf(grid, mu, 5), dfb(grid, mu, 5, diag(0, 3)))
  expect_equal(dvmf(grid, mu, 5), dkent(grid, mu, 5, 0))
  expect_equal(dvmf(grid, mu, 0), dunif.spherical(grid))
  expect_equal(dbingham(grid, A), dfb(grid, mu, 0, A, "data"))
  expect_equal(dbingham(grid, A), dbingham(grid, A + 7 * diag(3)))
  expect_equal(pvmf(1, mu, 5), pkent(1, mu, 5, 0))
  expect_equal(pwatson(1, mu, 0), punif.spherical(1, mu, axial = TRUE))
  expect_equal(dvmf(mu, mu, 5, log = TRUE), log(dvmf(mu, mu, 5)))
  # upward and downward end of a line
  expect_equal(dvmf(Line(10, 20), Line(10, 20), 5), dvmf(Ray(190, -20), Line(10, 20), 5, axial = TRUE))
})

test_that("Kent normalizing constant agrees with Kent (1982, eq. 3.4)", {
  kent <- function(k, b) {
    j <- 0:100
    2 * pi * sum(exp(lgamma(j + 0.5) - lgamma(j + 1) + 2 * j * log(b) - (2 * j + 0.5) * log(k / 2)) *
      besselI(k, 2 * j + 0.5))
  }
  expect_equal(.log_fb_const(c(20, 0, 0), c(0, -9, 9)), log(kent(20, 9)))
  expect_equal(.log_fb_const(c(100, 0, 0), c(0, -30, 30)), log(kent(100, 30)))
})

test_that("quantiles invert probabilities", {
  p <- c(0, 0.01, 0.5, 0.95, 1)
  for (mu in mus[c(1, 5)]) {
    for (k in c(0, 0.5, 5, 1e4)) {
      expect_equal(pvmf(qvmf(p, mu, k), mu, k), p)
      expect_equal(pvmf(qvmf(p, mu, k, axial = TRUE), mu, k, axial = TRUE), p)
      expect_equal(pwatson(qwatson(p, mu, k), mu, k), p)
      expect_equal(pwatson(qwatson(p, mu, -k), mu, -k), p)
      expect_equal(pkent(qkent(p, mu, k, 0.4 * k), mu, k, 0.4 * k), p)
    }
  }
  expect_equal(pbingham(qbingham(p, A, "Line"), A, "Line"), p)
  expect_equal(rad2deg(qvmf(0.5, Vec3(1, 0, 0), 5)), qvmf(0.5, Line(0, 0), 5))
})

test_that("random vectors follow the distribution functions", {
  set.seed(1)
  ks <- function(p) suppressWarnings(stats::ks.test(p, "punif")$p.value)
  for (mu in mus) {
    expect_gt(ks(pvmf(rvmf(2000, mu, 5), mu, 5)), 1e-4)
    expect_gt(ks(pkent(rkent(2000, mu, 20, 8), mu, 20, 8)), 1e-4)
    expect_gt(ks(pwatson(rwatson(2000, mu, 10), mu, 10)), 1e-4)
    expect_gt(ks(pwatson(rwatson(2000, mu, -10), mu, -10)), 1e-4)
  }
  expect_gt(ks(pbingham(rbingham(2000, A), A)), 1e-4)
  expect_gt(ks(punif.spherical(runif.spherical(2000, "Ray"), Ray(10, 20))), 1e-4)
})

test_that("sample size and axes are correct", {
  for (n in 1:3) {
    for (i in 1:20) expect_equal(nrow(rfb(n, mus[[5]], 5, A)), n)
    expect_equal(nrow(rkent(n, mus[[1]], 5, 1)), n)
    expect_length(rrot(n), n)
  }
  # the eigenvalues keep the order of the coordinate axes
  expect_equal(which.min(colMeans(unclass(rbingham_eig(1000, c(0, 1, 100)))^2)), c(z = 3L))
  # major axis of the Kent distribution
  x <- unclass(Vec3(rkent(5000, Vec3(0, 0, 1), 50, 20, major = Vec3(1, 1, 0))))
  expect_gt(cor(x[, 1], x[, 2]), 0.5)
})

test_that("random rotations are uniform", {
  set.seed(1)
  r <- rrot(5000)
  expect_equal(crossprod(unclass(r[[1]])), diag(3), ignore_attr = TRUE)
  expect_equal(det(unclass(r[[1]])), 1)
  expect_lt(abs(mean(vapply(r, function(m) sum(diag(unclass(m))), 1))), 0.08)
})
