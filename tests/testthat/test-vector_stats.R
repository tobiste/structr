set.seed(20250411)
x <- Line(rvmf(50, mu = Line(120, 50), k = 20))
w <- rep(c(1, 3), 25)

test_that("only the ratios of the weights matter", {
  expect_equal(fisher_statistics(x, w = rep(2, 50)), fisher_statistics(x))
  expect_equal(fisher_statistics(x, w = 10 * w), fisher_statistics(x, w = w))
  expect_equal(sph_confidence_angle(x, w = 10 * w), sph_confidence_angle(x, w = w))
  expect_equal(fisher_statistics(x, w = w)$mu, sph_mean(x, w = w))
  expect_equal(sph_mean(x, w), sph_mean(x, w = w))
})

test_that("missing values are removed together with their weights", {
  y <- unclass(x)
  y[3, ] <- NA
  y <- as.Line(y)
  expect_equal(fisher_statistics(y, w = w), fisher_statistics(x[-3, ], w = w[-3]))
  expect_equal(sph_mean(y), sph_mean(x[-3, ]))
  expect_true(is.na(sph_var(y, na.rm = FALSE)))
})

test_that("lines are axes, rays are directed", {
  # 90/0 and 270/0 are the same axis
  mean_line <- sph_mean(Line(c(80, 280), c(5, 5)))
  expect_equal(c(angle(mean_line, Line(90, 0))), 0, tolerance = 1e-5)
  expect_equal(c(sph_mean(Ray(c(80, 100), c(5, 5)))) |> round(1), c(90, 5.1))

  # rotation of the data must not change the dispersion
  flat <- rotate(x, Line(30, 0), 50)
  expect_equal(sph_var(flat), sph_var(x))
  expect_equal(c(sph_dist(flat)), c(sph_dist(x)))

  opposite <- Vec3(c(1, -1), c(0, 0), c(0, 0))
  expect_equal(c(sph_dist(opposite)), pi)
  expect_equal(c(sph_dist(Line(opposite))), 0)
})

test_that("vectors are normalized", {
  v <- Vec3(x)
  v3 <- as.Vec3(3 * unclass(v))
  expect_equal(fisher_statistics(v3), fisher_statistics(v))
  expect_equal(estimate_k(v3), estimate_k(v))
})

test_that("extreme data give finite or infinite numbers", {
  same <- fisher_statistics(x[rep(1, 5), ])
  expect_equal(same$k, Inf)
  expect_equal(same$alpha, 0)
  expect_equal(rdegree(x[rep(1, 5), ]), 1)

  spread <- Ray(c(0, 120, 240), c(1, 1, 1))
  expect_equal(suppressWarnings(sph_confidence_angle(spread)), 180)
  expect_equal(fisher_statistics(spread)$alpha, 180)
  expect_equal(sph_var(x[1, ]), 0)
})

test_that("all cluster methods return `cluster`", {
  y <- rbind(rvmf(30, Ray(90, 0), 50), rvmf(30, Ray(0, 0), 50), rvmf(30, Ray(0, 90), 50))
  for (m in c("hclust", "kmeans", "diana", "agnes", "pam", "clara", "fanny")) {
    args <- if (m == "kmeans") list(nstart = 10)
    cl <- do.call(sph_cluster, c(list(y, k = 3, method = m), args))
    expect_equal(max(table(cl[["cluster"]], rep(1:3, each = 30))), 30)
    expect_length(cl[["cluster"]], 90)
  }
})

test_that("distances include the symmetry of faults and pairs", {
  f <- Fault(c(90, 270), c(89, 89), c(90, 270), c(89, 89), c(1, -1))
  expect_equal(c(sph_dist(f)), 2 * pi / 180)
  expect_equal(c(sph_dist(f, group = "trivial")), 178 * pi / 180)

  # opposite slip is a different fault, but opposite lines are the same
  f <- Fault(c(90, 90), c(50, 50), c(90, 90), c(50, 50), c(1, -1))
  expect_equal(c(sph_dist(f)), pi)
  p <- Pair(c(90, 90), c(30, 30), c(0, 180), c(0, 0))
  expect_equal(c(sph_dist(p)), 0, tolerance = 1e-6)
})
