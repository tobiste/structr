is_rotation <- function(x) {
  x <- unclass(x)
  isTRUE(all.equal(x %*% t(x), diag(3), check.attributes = FALSE)) && isTRUE(all.equal(det(x), 1))
}

apply_to <- function(x, v) as.vector(unclass(x) %*% as.vector(unclass(Vec3(v))))

test_that("length of the rotation axis does not matter", {
  expected <- defgrad_from_axisangle(Vec3(1, 2, 3) / sqrt(14), pi / 3)
  expect_true(is_rotation(expected))
  expect_equal(defgrad_from_axisangle(Vec3(1, 2, 3), pi / 3), expected)
  expect_equal(defgrad_from_axisangle(c(1, 2, 3), pi / 3), expected) # radians

  # counterclockwise
  expect_equal(apply_to(defgrad_from_axisangle(Vec3(0, 0, 5), pi / 2), Vec3(1, 0, 0)), c(0, 1, 0))
  expect_equal(apply_to(defgrad_from_axisangle(Line(0, 90), 90), Vec3(1, 0, 0)), c(0, 1, 0))

  expect_error(defgrad_from_axisangle(Vec3(0, 0, 0), 1), "zero length")
})

test_that("defgrad_from_vectors() rotates v1 to v2", {
  v1 <- Line(120, 50)
  v2 <- Line(270, 80)
  D <- defgrad_from_vectors(v1, v2)
  expect_true(is_rotation(D))
  expect_equal(apply_to(D, v1), as.vector(unclass(Vec3(v2))))

  # vectors of any length
  D <- defgrad_from_vectors(Vec3(2, 0, 0), Vec3(0, 3, 3))
  expect_true(is_rotation(D))
  expect_equal(apply_to(D, Vec3(1, 0, 0)), c(0, 1, 1) / sqrt(2))
})

test_that("defgrad_from_vectors() works for parallel vectors", {
  v <- Vec3(1, 2, 3)
  expect_equal(unclass(defgrad_from_vectors(v, v)), diag(3), ignore_attr = TRUE)

  D <- defgrad_from_vectors(v, Vec3(-1, -2, -3))
  expect_true(is_rotation(D))
  expect_equal(apply_to(D, v), c(-1, -2, -3))
})
