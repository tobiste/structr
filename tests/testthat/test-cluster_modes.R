sample_lines <- function(n = 60) {
  set.seed(1)
  # rvmf() gives directed data
  Line(rbind(
    rvmf(n, mu = Line(90, 0), k = 20), rvmf(n, mu = Line(0, 0), k = 20),
    rvmf(n, mu = Line(0, 90), k = 20)
  ))
}

test_that("the bandwidth and density are those of the von Mises-Fisher kernel", {
  for (x in list(sample_lines(), Ray(sample_lines()))) {
    s <- .mode_sample(x)
    expect_equal(.mode_bandwidth(s), .vmf_bandwidth(s$v, "cross", axial = s$axial), tolerance = 1e-4)
    # von Mises-Fisher density, in multiples of the uniform density
    k <- 25
    d <- tcrossprod(s$v)
    expected <- rowMeans(if (s$axial) cosh(k * d) else exp(k * d)) * k / sinh(k)
    expect_equal(.mode_density(s$v, s, 1 / sqrt(k)), expected)
  }
})

test_that("the kernel for quaternions has the mean 1", {
  set.seed(1)
  s <- .mode_sample(simongomez)
  q <- matrix(rnorm(4 * 40000), ncol = 4)
  expect_equal(mean(.mode_density(q / sqrt(rowSums(q^2)), s, 0.3)), 1, tolerance = 0.02)
})

test_that("three clusters are found without k", {
  x <- sample_lines()
  cl <- sph_cluster_modes(x)
  expect_length(cl$size, 3)
  expect_equal(sum(cl$size), 180)
  tab <- table(rep(1:3, each = 60), cl$cluster)
  expect_gt(sum(apply(tab, 1, max)), 175)
  expect_s3_class(cl$centers, "Line")
  expect_false(is.unsorted(-cl$centers_density))
  expect_true(all(cl$density <= cl$centers_density[cl$cluster] * (1 + 1e-9)))
})

test_that("the modes are local maxima", {
  s <- .mode_sample(simongomez)
  m <- .find_modes(s, 0.3)
  set.seed(1)
  for (i in seq_along(m$density)) {
    near <- t(m$modes[i, ] + matrix(rnorm(400, sd = 0.01), 4))
    near <- near / sqrt(rowSums(near^2))
    expect_lte(max(.mode_density(near, s, 0.3)), m$density[i] * (1 + 1e-6))
  }
})

test_that("axes do not depend on their sign, rays do", {
  x <- sample_lines()
  flipped <- Vec3(x) * rep(c(1, -1), 90)
  a <- sph_cluster_modes(x, hw = 15)
  expect_equal(sph_cluster_modes(Line(flipped), hw = 15)$cluster, a$cluster)
  expect_gt(length(sph_cluster_modes(Ray(flipped), hw = 15)$size), 3)
})

test_that("the result does not depend on rotation or symmetry", {
  s <- .mode_sample(simongomez)
  f <- .mode_density(s$v, s, 0.3)
  for (g in s$sym) expect_equal(.mode_density(tcrossprod(s$v, g), s, 0.3), f)
  
  # left multiplication of quaternions is the product of the rotations
  r <- lapply(pair2rot(simongomez[1:2, ]), unclass)
  q <- drop(.quat_left(.rot_to_quat(r[[1]])) %*% .rot_to_quat(r[[2]]))
  expect_equal(abs(sum(q * .rot_to_quat(r[[1]] %*% r[[2]]))), 1)
  
  x <- sample_lines()
  y <- rotate(x, Line(30, 40), 70)
  expect_equal(sph_cluster_modes(y, hw = 15)$cluster, sph_cluster_modes(x, hw = 15)$cluster)
})

test_that("the threshold joins a girdle and leaves out scattered data", {
  set.seed(3)
  girdle <- Line(runif(120, 0, 360), abs(rnorm(120, 0, 7)))
  x <- rbind(girdle, Line(rvmf(60, mu = Line(0, 90), k = 30)))
  truth <- rep(1:2, c(120, 60))
  
  expect_gt(length(sph_cluster_modes(x)$size), 2)
  cl <- sph_cluster_modes(x, threshold = 0.2)
  expect_length(cl$size, 2)
  tab <- table(truth, cl$cluster)
  expect_equal(sum(tab), sum(apply(tab, 1, max)))
  
  n_na <- sapply(c(0, 0.2, 0.5), function(t) sum(is.na(sph_cluster_modes(x, threshold = t)$cluster)))
  expect_equal(n_na[1], 0)
  expect_false(is.unsorted(n_na))
})

test_that("pairs, faults and planes keep their class", {
  a <- sph_cluster_modes(simongomez)
  expect_s3_class(a$centers, "Fault")
  expect_s3_class(sph_cluster_modes(Pair(Fault_plane(simongomez), Fault_slip(simongomez)))$centers, "Pair")
  expect_s3_class(sph_cluster_modes(Plane(sample_lines()))$centers, "Plane")
  expect_s3_class(sph_cluster_modes(Vec3(sample_lines()))$centers, "Vec3")
})

test_that("missing values, single observations and wrong arguments", {
  x <- sample_lines()
  y <- x
  y[5, ] <- NA
  cl <- sph_cluster_modes(y, hw = 15)
  expect_true(is.na(cl$cluster[5]))
  expect_length(cl$cluster, 180)
  expect_equal(sph_cluster_modes(x[1, ], hw = 15)$cluster, 1)
  expect_error(sph_cluster_modes(x[1:2, ]), "hw")
  expect_error(sph_cluster_modes(x, threshold = 2))
})

test_that("sph_cluster() uses the modes", {
  x <- sample_lines()
  expect_length(sph_cluster(x, method = "modes")$size, 3)
  two_close <- x[c(1:60, 61:120), ]
  two_close[61:120, ] <- rotate(x[1:60, ], Line(0, 90), 40)
  expect_length(sph_cluster(rbind(two_close, x[121:180, ]), k = 2, method = "modes")$size, 2)
  expect_error(sph_cluster(x, k = 170, method = "modes"), "count_modes")
  expect_error(sph_cluster(x, k = 2, method = "modes", hw = 10), "either")
  expect_error(sph_cluster(x), "missing")
  expect_equal(max(sph_cluster(x, k = 3)$cluster), 3)
  m <- count_modes(x, hw = c(40, 5, 15))
  expect_equal(m$hw, c(5, 15, 40))
  expect_gte(m$modes[1], m$modes[3])
})
