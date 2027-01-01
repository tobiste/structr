unit <- function(x) unclass(Vec3(x)) / sqrt(rowSums(unclass(Vec3(x))^2))

# n vectors at the angles `phi` on a circle around `axis` (radians)
on_circle <- function(axis, theta, phi) {
  u <- unit(axis)[1, ]
  e1 <- svd(t(u), nu = 0, nv = 3)$v[, 2]
  e2 <- c(u[2] * e1[3] - u[3] * e1[2], u[3] * e1[1] - u[1] * e1[3], u[1] * e1[2] - u[2] * e1[1])
  as.Vec3(outer(rep(cos(theta), length(phi)), u) + sin(theta) * (outer(cos(phi), e1) + outer(sin(phi), e2)))
}

test_that("Fisher and vMF estimates agree, also for axes", {
  set.seed(1)
  x <- rvmf(50, mu = Ray(120, 50), k = 8)
  a <- fisher_MLE(x)
  b <- vmf_MLE(x)
  expect_equal(a$kappaHat, b$kappa)
  expect_equal(1 / tanh(a$kappaHat) - 1 / a$kappaHat, a$rBar)
  expect_equal(b$loglik, sum(dvmf(x, b$mu, b$kappa, log = TRUE)))
  
  # lines on both sides of the edge, and the planes with these poles
  l <- Line(c(20, 200, 22, 198), c(2, 3, 1, 2))
  expect_gt(fisher_MLE(l)$kappaHat, 100)
  expect_equal(fisher_MLE(Plane(l))$kappaHat, fisher_MLE(l)$kappaHat)
  expect_equal(fisher_inference(l)$angle, fisher_statistics(l)$alpha)
  expect_equal(fisher_inference(Plane(l)), fisher_inference(l))
})

test_that("Kent MLE", {
  # Great Whin Sill data, Kent (1982, p. 78): kappa = 42.16, beta = 9.28.
  # r1 is the length of the published mean vector, which is rounded, as is r2
  fit <- structr:::.kent_kappa_beta(sqrt(0.083^2 + 0.959^2 + 0.131^2), 0.0229)
  expect_equal(fit$k, 42.16, tolerance = 0.02)
  expect_equal(fit$b, 9.28, tolerance = 0.03)
  
  set.seed(4)
  x <- rkent(200, mu = Ray(120, 50), k = 20, b = 8)
  r <- kent_MLE(x)
  p <- r$param
  loglik <- function(k, b) sum(dkent(x, mu = r$G[1, ], k = k, b = b, major = r$G[2, ], log = TRUE))
  expect_equal(r$loglik, loglik(p[["kappa"]], p[["beta"]]))
  for (d in c(-0.1, 0.1)) {
    expect_lt(loglik(p[["kappa"]] + d, p[["beta"]]), r$loglik)
    expect_lt(loglik(p[["kappa"]], p[["beta"]] + d), r$loglik)
  }
})

test_that("Bingham MLE and confidence region", {
  set.seed(1)
  x <- rbingham_eig(300, c(0, 5, 20), "Line")
  r <- bingham_MLE(x)
  expect_equal(sum(r$values), 0)
  expect_gt(r$minEigenvalue, 0)
  ll <- sum(dbingham(x, r$A, log = TRUE))
  expect_gt(ll, sum(dbingham(x, r$A * 1.05, log = TRUE)))
  expect_gt(ll, sum(dbingham(x, r$A * 0.95, log = TRUE)))
  # rounding errors change the optimum by up to about 1e-6, depending on the platform
  expect_equal(bingham_MLE(x, w = rep(3, 300))$values, r$values, tolerance = 1e-5)
  
  # twice the data, smaller region
  a1 <- bingham_inference(x)$angles
  a2 <- bingham_inference(rbind(x, x), n_points = 10)
  expect_equal(a2$angles, a1 / sqrt(2), tolerance = 1e-5)
  expect_equal(nrow(a2$points), 11)
  expect_error(bingham_MLE(Line(c(10, 50, 90), c(0, 0, 0))), "great circle")
})

test_that("Watson MLE and inference", {
  for (k in c(-20, -2, 2, 20, 300)) {
    peak <- max(k, 0)
    f <- function(t) exp(k * t^2 - peak)
    m <- integrate(function(t) t^2 * f(t), 0, 1, rel.tol = 1e-10)$value / integrate(f, 0, 1, rel.tol = 1e-10)$value
    expect_equal(structr:::.watson_kappa_mle(m), k, tolerance = 1e-5)
  }
  r <- watson_inference(example_lines)
  expect_equal(r$shape, "bipolar")
  # several lines at once; the p-value of the mean itself is 1
  p <- r$pvalue(rbind(watson_MLE(example_lines)$muHat, Line(2, 10)))
  expect_equal(p[1], 1)
  expect_lt(p[2], 0.05)
})

test_that("circle fits do not depend on the order or the rotation of the data", {
  clea <- gray_example[1:8, ]
  a <- regression_greatcircle(clea)
  b <- regression_greatcircle(clea[c(5, 2, 8, 1, 7, 3, 6, 4), ])
  expect_equal(a$r_squared, b$r_squared, tolerance = 1e-6)
  expect_equal(unclass(a$vec), unclass(b$vec), tolerance = 1e-5)
  
  s <- regression_gray(clea, "both")
  r <- regression_gray(rotate(Line(clea), Line(77, 20), 100), "both")
  expect_equal(s$small$cone, r$small$cone, tolerance = 1e-5)
  expect_equal(s$small$rss, sum(s$small$residuals^2))
  expect_lte(s$small$rss, s$great$rss)
  
  # as in Gray et al. (1980), and in previous versions
  old <- regression_gray(clea, "small", axial = FALSE)
  expect_equal(old$cone, 88.24055, tolerance = 1e-5)
  expect_equal(old$rss * (pi / 180)^2, 0.01520125, tolerance = 1e-5)
})

test_that("small circles across the edge of the stereonet", {
  phi <- seq(0, 2 * pi, length.out = 13)[-1]
  x <- Line(on_circle(Line(30, 10), 35 * pi / 180, phi))
  for (r in list(regression_gray(x, "small"), regression_smallcircle(x))) {
    expect_equal(r$cone, 35, tolerance = 1e-5)
    expect_equal(c(unclass(r$vec)), c(30, 10), tolerance = 1e-4)
    expect_equal(r$r_squared, 1, tolerance = 1e-6)
  }
})

test_that("goodness of fit uses sigma in degrees", {
  r <- regression_greatcircle_gray(gray_example[1:8, ], sigma = 2)
  expect_equal(r$statistic, r$rss / 4)
  expect_equal(r$df, 6)
})

test_that("geodesic regression", {
  set.seed(1)
  val <- sort(runif(12, 0, 30))
  x <- on_circle(Ray(200, 40), 50 * pi / 180, 3 * val * pi / 180)
  
  r <- regression_smallcircle(Ray(x), val)
  expect_equal(c(abs(r$range), r$cone, r$r_squared), c(3, 50, 1), tolerance = 1e-5)
  expect_lt(max(angle(Ray(r$prediction(val)), Ray(x))), 1e-3)
  
  noisy <- Line(Line(x)[, 1] + rnorm(12, 0, 4), Line(x)[, 2])
  for (f in list(regression_greatcircle, regression_smallcircle)) {
    r <- f(noisy, val)
    res <- angle(Line(r$prediction(val)), noisy) * pi / 180
    mean_line <- geodesic_var(noisy) * 2 * 12
    expect_equal(r$r_squared, 1 - sum(res^2) / mean_line, tolerance = 1e-4)
  }
})

test_that("permutation test", {
  set.seed(1)
  km <- 1:12
  x <- Line(20 + 3 * km, rnorm(12, 10, 2))
  p <- perm_rsq(20, regression_greatcircle, x, km, n_points = 0)
  expect_equal(perm_rsq_pvalue(p, regression_greatcircle(x, km)), 0)
  expect_error(perm_rsq(20, regression_greatcircle, x), "val")
  expect_error(perm_rsq(2, regression_greatcircle, x, km, nonsense = 1))
})

test_that("Ramsay (1967, p. 20)", {
  x <- rbind(
    c(-67, -31, -71), c(-62, -53, -50), c(-62, -75, -34), c(-58, 85, -34),
    c(-79, 40, -52), c(90, 14, -75), c(80, 10, 90)
  )
  x <- ifelse(x < 0, -1, 1) * cos(x * pi / 180)
  r <- structr:::regression_cone_ramsay(x)
  expect_equal(unname(r[c("x", "y", "z", "K")]), c(-0.856, 0.157, 0.492, 1.56207), tolerance = 2e-3)
  # the angle belongs to the returned axis
  expect_equal(unname(sum((drop(x %*% r[1:3]) - cos(r["K"]))^2)), unname(r["e"]))
  r <- structr:::regression_plane_ramsay(x)
  expect_equal(unname(r[1:3]), c(0.852, -0.154, -0.502), tolerance = 2e-3)
})
