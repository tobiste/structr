L <- Line(c(120, 130, 110, 125, 118), c(50, 40, 55, 45, 60))
V <- unclass(Vec3(L))
W <- c(1, 2, 0.5, 1, 3)
strip <- function(x) unname(unclass(x))
faults <- Fault(c(90, 92, 88), c(80, 78, 82), c(5, 7, 2), c(20, 22, 18), c(1, 1, 1), correction = TRUE)

test_that("ortensor is the (weighted) mean of the outer products", {
  by_hand <- Reduce(`+`, lapply(1:5, function(i) W[i] * tcrossprod(V[i, ]))) / sum(W)
  expect_equal(strip(ortensor(L, w = W)), unname(by_hand))
  expect_equal(strip(ortensor(L, norm = FALSE, w = W)), unname(by_hand) * sum(W))
  expect_equal(ortensor(as.Vec3(3 * V)), ortensor(L)) # length does not matter
  expect_equal(ortensor(Ray(L)), ortensor(L))
  expect_error(ortensor(L, w = 1:2), "one element")
  expect_error(ortensor(L, w = -W), "negative")
})

test_that("missing values and their weights are ignored", {
  Lna <- as.Line(rbind(unclass(L), c(NA, 20), c(30, 20)))
  w <- c(W, 1, NA)
  expect_equal(ortensor(Lna, w = w), ortensor(L, w = W))
  expect_equal(inertia_tensor(Lna, w), inertia_tensor(L, W))
  expect_equal(projected_mean(Lna, w = w), projected_mean(L, w = W))
})

test_that("inertia and orientation tensor are complementary", { # Bachmann et al. 2010, Eq. 13
  expect_equal(inertia_tensor(L, W) / sum(W), diag(3) - strip(ortensor(L, w = W)))
  expect_equal(inertia_tensor(as.Vec3(3 * V)), inertia_tensor(L))
  expect_error(inertia_tensor(faults), "pairs")
})

test_that("Lisle tensor of pairs", {
  d <- strip(ortensor(Line(faults))) - strip(ortensor(Plane(faults)))
  expect_equal(strip(ortensor(faults, shift = FALSE)), d)
  expect_equal(strip(ortensor(faults)), (d + diag(3)) / 3)
  expect_equal(strip(ortensor(faults, norm = FALSE)), 3 * strip(ortensor(faults)))
  expect_equal(sum(principal_stretch(faults)^2), 1)
  expect_error(principal_stretch(faults, shift = FALSE), "negative")
})

test_that("a tensor has one tensor class", {
  el <- ellipsoid_from_stretch(3, 2, 1)
  expect_false(is.ellipsoid(as.ortensor(el)))
  expect_identical(as.ortensor(as.ortensor(diag(3))), as.ortensor(diag(3)))
})

test_that("projected mean", {
  up <- as.Vec3(-V)
  expect_equal(c(strip(projected_mean(up))), -c(strip(projected_mean(Vec3(L)))))
  expect_s3_class(projected_mean(Plane(L)), "Plane")
  expect_s3_class(projected_mean(Ray(L)), "Ray")
  # faults: same as the geodesic mean for concentrated data
  p <- projected_mean(faults)
  expect_true(is.Fault(p))
  expect_lt(max(abs(strip(p) - strip(geodesic_mean(faults)))), 0.1)
  one <- faults[1, ]
  expect_equal(strip(projected_mean(one)), strip(one), tolerance = 1e-6)
})

test_that("principal stretches of a deformation gradient are its singular values", {
  f <- defgrad_from_simpleshear(1)
  expect_equal(unname(principal_stretch(f)), svd(unclass(f))$d)
  expect_equal(principal_stretch(ellipsoid(f, left = FALSE)), principal_stretch(f))
  expect_error(ellipsoid(unclass(f)), "symmetric")
})

test_that("shape parameters", {
  el <- ellipsoid_from_stretch(1, 4, 2) # any order
  p <- shape_params(el)
  expect_equal(unname(p$stretch_ratios), c(2, 2, 4))
  expect_equal(p$Flinn, list(k = 1, d = sqrt(2)))
  expect_equal(p$Lode, 0)
  expect_equal(p$kind, "LS")
  expect_equal(unname(p$Woodcock), c(log(4), 1))
  expect_equal(p$Jelinek, exp(sqrt(2 * sum((log(c(4, 2, 1)) - log(2))^2))))
  expect_equal(p$Nadai[["eoct"]], log(2) * sqrt(2))

  expect_equal(shape_params(L)$Woodcock[["strength"]], vollmer(L)[["C"]])
  expect_equal(shape_params(L, norm = FALSE), shape_params(L))
  expect_equal(principal_strain(L, w = W), setNames(log(principal_stretch(L, w = W)), c("e1", "e2", "e3")))
})

test_that("order of the axes does not matter", {
  for (f in list(volume, lode, nadai, jelinek, flinn, kind, size_invariant, strain_invariant, shape_invariant)) {
    expect_equal(f(c(1, 3, 2)), f(c(3, 2, 1)))
    expect_equal(f(c(1, 3, 2)), f(ellipsoid_from_stretch(3, 2, 1)))
  }
  expect_equal(volume(c(1, 2, 3)), 8 * pi)
  expect_equal(nadai(L), nadai(ortensor(L)))
  expect_true(is.na(kind(c(1, NA, 2))))
})

test_that("limiting shapes", {
  expect_equal(kind(c(1, 1 + 1e-12, 1)), "O")
  expect_equal(shape_params(diag(3) / 3)$MAD, 54.7356, tolerance = 1e-5)
  plane <- shape_params(Line(c(0, 20, 50, 90), 0 * (1:4)))
  expect_equal(plane[c("Lode", "kind", "MAD")], list(Lode = 1, kind = "S", MAD = 0))
  point <- shape_params(L[1, ])
  expect_equal(point[c("Lode", "kind", "MAD")], list(Lode = -1, kind = "L", MAD = 0), tolerance = 1e-6)
})

test_that("center() is a rotation that brings the eigenvectors to the axes", {
  set.seed(1)
  for (i in 1:20) {
    x <- rkent(30, mu = rvmf(1), k = 20, b = 5)
    for (vertical in c(TRUE, FALSE)) {
      y <- center(x, vertical)
      a <- unclass(Vec3(x))
      b <- unclass(Vec3(y))
      expect_equal(unname(tcrossprod(a)), unname(tcrossprod(b))) # angles
      expect_gt(det(a[1:3, ]) * det(b[1:3, ]), 0) # no mirror image
      ot <- diag(strip(ortensor(y)))
      expect_equal(strip(ortensor(y)), diag(ot), tolerance = 1e-8)
      expect_equal(order(ot), if (vertical) 1:3 else 3:1)
    }
  }
  expect_gt(unclass(sph_mean(center(as.Vec3(-V))))[1, 3], 0.9)
  expect_equal(class(center(Ray(L))), class(Ray(L)))
  expect_equal(class(center(Plane(L))), class(Plane(L)))
  expect_true(is.Fault(center(faults)))
  expect_equal(principal_stretch(center(faults)), principal_stretch(faults))
  expect_equal(nrow(center(as.Line(rbind(unclass(L), NA)))), 6)
})
