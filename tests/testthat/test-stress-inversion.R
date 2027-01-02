# Faults that slip parallel to the shear traction of a known stress tensor
# (x = north, y = east, z = down; compression is positive)
synthetic_faults <- function(sigma, n = 30) {
  pole <- matrix(rnorm(3 * n), n)
  pole <- pole * ifelse(pole[, 3] < 0, -1, 1) / sqrt(rowSums(pole^2))
  slip <- pole %*% sigma
  slip <- slip - rowSums(slip * pole) * pole
  Fault(Plane(as.Vec3(pole)), Ray(as.Vec3(slip)))
}

# Angle between two tensors: 0 = same, 180 = sigma1 and sigma3 swapped
tensor_angle <- function(a, b) {
  dev <- function(s) {
    s <- matrix(as.numeric(s), 3)
    s <- s - diag(3) * mean(diag(s))
    s / sqrt(sum(s^2))
  }
  acos(max(-1, min(1, sum(dev(a) * dev(b))))) * 180 / pi
}

rot <- qr.Q(qr(matrix(c(3, 1, 2, -1, 4, 1, 1, -2, 5), 3)))
stresses <- list(
  N = diag(c(0, 0.4, 1)), # north-south extension
  S = diag(c(1, 0, 0.4)),
  T = diag(c(0.4, 1, 0)), # east-west compression
  oblique = rot %*% diag(c(1, 0.7, 0)) %*% t(rot)
)

test_that("a known stress tensor is recovered in all regimes", {
  set.seed(1)
  for (s in stresses) {
    x <- synthetic_faults(s)
    for (m in c("angelier", "yamaji", "hansen")) {
      expect_lt(tensor_angle(slip_inversion(x, m)$sigma, s), 0.01)
    }
    expect_lt(tensor_angle(slip_inversion_hansen(x, type = "6d")$sigma, s), 0.01)
    # assume the same shear stress on all planes: not exact
    expect_lt(tensor_angle(slip_inversion_michael(x, n_iter = 0)$sigma, s), 15)
    expect_lt(tensor_angle(slip_inversion_wissi(x)$sigma, s), 15)
    expect_gt(tensor_angle(slip_inversion_yamaji_sato(x, flip = TRUE)$sigma, s), 179)
  }
})

test_that("fault regimes are recognized", {
  for (type in c("N", "S", "T")) {
    expect_equal(stress_shape(stresses[[type]])$type, type)
    expect_equal(stress_shape(stresses[[type]])$phi, 0.4)
  }
  expect_equal(stress_shape(stresses$T)$A_phi, 2.4)
})

test_that("RUP does not depend on the magnitude of the tensor", {
  x <- angelier1990$TYM
  s <- reduced_stress(x)
  expect_equal(sigma2rup(5 * s, x), sigma2rup(s, x))
})

test_that("faults with weight 0 are ignored", {
  x <- angelier1990$TYM
  w <- rep(1:0, c(30, 8))
  for (m in c("angelier", "yamaji", "wissi")) {
    expect_lt(tensor_angle(
      slip_inversion(x, m, weights = w)$sigma,
      slip_inversion(x[1:30, ], m)$sigma
    ), 0.01)
  }
})

test_that("WISSI finds the minimum of its misfit function", {
  x <- angelier1990$TYM
  v <- .fault_vectors(x)
  res <- slip_inversion_wissi(x)
  misfit <- function(y) {
    tau <- .shear_traction(.y6_to_sigma(y), v$n)
    sum(res$wt_combined * rowSums((sqrt(3) / 2 * v$s - tau)^2))
  }
  set.seed(1)
  for (i in 1:50) {
    y <- res$y + drop(.B %*% rnorm(5, sd = 0.05))
    expect_gt(misfit(y / sqrt(sum(y^2))), misfit(res$y))
  }
})

test_that("WISSI agrees with Michael and Angelier on field data", {
  for (x in angelier1990) {
    res <- slip_inversion_wissi(x)
    expect_lt(tensor_angle(res$sigma, slip_inversion_michael(x, n_iter = 0)$sigma), 10)
    expect_lt(tensor_angle(res$sigma, slip_inversion_angelier(x)$sigma), 20)
  }
})

test_that("WISSI does not depend on the coordinate system", {
  x <- angelier1990$KAM
  a <- slip_inversion_wissi(x)
  turned <- x
  turned[, c(1, 3)] <- (turned[, c(1, 3)] + 40) %% 360
  b <- slip_inversion_wissi(turned)
  expect_equal((b$SHmax - a$SHmax) %% 180, 40, tolerance = 1e-4)
  expect_equal(b$stress_shape$phi, a$stress_shape$phi, tolerance = 1e-4)
})

test_that("WISSI recognizes faults with the wrong sense", {
  set.seed(1)
  x <- synthetic_faults(stresses$oblique, 40)
  x[1:6, 5] <- -x[1:6, 5]
  res <- slip_inversion_wissi(x)
  expect_equal(res$suspected_flipped, 1:6)
  expect_lt(tensor_angle(res$sigma, stresses$oblique), 20)
  expect_gt(min(res$w_robust[-(1:6)]), max(res$w_robust[1:6]))
  for (k in c("tukey", "andrews")) {
    res <- slip_inversion_wissi(x, robust_kernel = k, robust_k_deg = 60)
    expect_equal(res$w_robust[1:6], rep(0, 6))
  }
})

test_that("stress phases are separated", {
  one <- slip_inversion_wissi_polyphase(angelier1990$TYM, seed = 1)
  expect_equal(one$k_opt, 1)

  set.seed(1)
  x <- rbind(synthetic_faults(stresses$N, 30), synthetic_faults(stresses$T, 20))
  two <- slip_inversion_wissi_polyphase(x, seed = 1)
  expect_equal(two$k_opt, 2)
  expect_gt(mean(two$assignment == rep(1:2, c(30, 20))), 0.85)
  expect_lt(tensor_angle(two$phase_results[[1]]$sigma, stresses$N), 20)
  expect_lt(tensor_angle(two$phase_results[[2]]$sigma, stresses$T), 20)
  expect_error(slip_inversion_wissi_polyphase(x, k = 20), "at least 5 faults")
})

test_that("principal faults slip with the shear stress and are the most unstable ones", {
  for (s in stresses) {
    axes <- sigma2stress(s)$axes
    pf <- principal_fault(axes[1, ], axes[3, ])
    expect_false(any(slip_inversion_misfit(s, pf)$flipped))
    expect_equal(fault_instability_criterion(pf, s), c(1, 1))
    expect_lte(max(fault_instability_criterion(synthetic_faults(s, 200), s)), 1)
  }
})

test_that("a sinistral north-south fault has a northwest P axis", {
  # the hanging wall is the eastern block, which moves north
  pt <- Fault_PT(Fault(90, 90, 0, 0, sense = 1))
  expect_equal(unname(unclass(pt$p)[1, 1]) %% 180, 135)
})

test_that("bootstrap limits enclose the best fit", {
  set.seed(1)
  for (f in list(slip_inversion_michael, slip_inversion_yamaji_sato_boot)) {
    r <- f(angelier1990$TYM, n_iter = 50, res = 0)
    expect_true(r$SHmax_CI[1] <= r$SHmax && r$SHmax <= r$SHmax_CI[2])
    expect_true(all(r$phi_CI >= 0 & r$phi_CI <= 1))
  }
})

test_that("the WISSI bootstrap returns limits, and works with weights", {
  r <- slip_inversion_wissi_boot(angelier1990$TYM, n_iter = 50, seed = 1, weights = rep(1:2, 19))
  phi <- r$optimal$stress_shape$phi
  expect_true(r$phi_CI[1] <= phi && phi <= r$phi_CI[2])
  expect_equal(length(r$thetas), 50)
})

test_that("faults without variety or sense give a warning", {
  x <- synthetic_faults(stresses$N, 1)[rep(1, 8), ]
  expect_warning(slip_inversion_yamaji_sato(x), "too similar")
  expect_warning(slip_inversion_michael(osmundsen2010, n_iter = 0), "sense of slip")
})

test_that("SH agrees with the largest horizontal normal stress", {
  s <- stresses$oblique
  e <- eigen(s[1:2, 1:2])$vectors[, 1]
  axes <- sigma2stress(s)$axes
  expect_equal(
    SH(axes[1, ], axes[2, ], axes[3, ], R = 0.3),
    (atan2(e[2], e[1]) * 180 / pi) %% 180
  )
  expect_equal(length(SH(axes[c(1, 1), ], axes[c(2, 2), ], axes[c(3, 3), ], R = c(0, 1))), 2)
})
