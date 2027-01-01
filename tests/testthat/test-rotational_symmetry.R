p_values <- function(x, ...) vapply(rotational_symmetry_test(x, ...), `[[`, numeric(1), "p_value")

test_that("published Bingham concentrations and p-values (Bachmann et al. 2010, Tables 1 and 2)", {
  check <- function(n, lambda, kappa, p_spherical = NULL, p_oblate = NULL, p_prolate = NULL) {
    lambda <- c(1 - sum(lambda), lambda)
    k <- structr:::.bingham_kappa(lambda)
    expect_equal((k - k[4])[1:3], kappa, tolerance = 0.005) # the published eigenvalues are rounded
    
    p <- function(j, df) {
      stat <- n * sum((k[j] - mean(k[j])) * (lambda[j] - mean(lambda[j])))
      pchisq(stat, df, lower.tail = FALSE)
    }
    if (!is.null(p_spherical)) expect_equal(p(2:4, 5), p_spherical, tolerance = 0.02)
    if (!is.null(p_oblate)) expect_equal(p(2:3, 2), p_oblate, tolerance = 0.05)
    if (!is.null(p_prolate)) expect_equal(p(3:4, 2), p_prolate, tolerance = 0.05)
  }
  check(900, c(1.645, 1.489, 1.416) * 1e-3, c(353.44, 49.037, 17.354), p_spherical = 0.3895)
  check(3068, c(29.28, 3.000, 2.645) * 1e-4, c(1890.8, 1719.5, 224.10), p_prolate = 0.0022)
  check(4324, c(8.713, 4.989, 3.513) * 1e-4, c(1423.4, 849.16, 420.83))
  check(2253, c(21.66, 19.06, 3.120) * 1e-4, c(1602.9, 1371.6, 1340.1), p_oblate = 0.0099)
})

test_that("nonparametric statistics are eqs. 99 and 102 for p = 3", {
  set.seed(1)
  x <- rbingham_eig(60, c(10, 4, 0), "Line")
  e <- eigen(ortensor(x), symmetric = TRUE)
  l <- e$values
  c4 <- colMeans((unclass(Vec3(x)) %*% e$vectors)^4)
  res <- rotational_symmetry_test(x)
  expect_equal(
    res$bipolar$statistic,
    60 * 8 * (l[2]^2 + l[3]^2 - (1 - l[1])^2 / 2) / (2 * (1 - 2 * l[1] + c4[1])),
    ignore_attr = TRUE
  )
  expect_equal(
    res$girdle$statistic,
    60 * 8 * (l[1]^2 + l[2]^2 - (1 - l[3])^2 / 2) / (2 * (1 - 2 * l[3] + c4[3])),
    ignore_attr = TRUE
  )
  expect_equal(c(res$bipolar$df, res$girdle$df), c(2, 2))
})

test_that("Bingham statistics agree with watson_symmetry_test()", {
  set.seed(2)
  x <- rbingham_eig(80, c(12, 3, 0), "Line")
  res <- rotational_symmetry_test(x, "bingham")
  w <- watson_symmetry_test(ot_eigen(x)$values, k = res$bipolar$extra$kappa, n = 80)
  expect_equal(res$bipolar$statistic, w$bipolar$statistic)
  expect_equal(res$girdle$statistic, w$girdle$statistic)
})

test_that("axes: signs, classes, rotations and missing values do not matter", {
  set.seed(3)
  x <- rbingham_eig(50, c(8, 3, 0), "Line")
  v <- unclass(Vec3(x))
  p <- p_values(x)
  expect_equal(p_values(as.Vec3(v * sample(c(-1, 1), 50, TRUE))), p)
  expect_equal(p_values(Plane(x)), p)
  expect_equal(p_values(rotate(x, Line(30, 20), 70)), p)
  expect_equal(p_values(as.Vec3(rbind(v, NA))), p)
  expect_named(rotational_symmetry_test(x, "concentrated"), "bipolar")
})

test_that("pairs and faults", {
  for (m in c("nonparametric", "bingham", "concentrated")) {
    res <- rotational_symmetry_test(simongomez, m)
    expect_named(res, c("spherical", "prolate", "oblate"))
    expect_equal(vapply(res, `[[`, numeric(1), "df"), c(spherical = 5, prolate = 2, oblate = 2))
    expect_true(all(vapply(res, `[[`, numeric(1), "statistic") > 0))
  }
  
  # eq. 50
  q <- structr:::.pair_quaternions(simongomez)
  e <- eigen(crossprod(q) / nrow(q), symmetric = TRUE)
  l <- e$values
  y <- (q %*% e$vectors)^2
  cij <- crossprod(y) / nrow(y)
  expect_equal(
    rotational_symmetry_test(simongomez)$prolate$statistic,
    8 * nrow(q) * (l[3]^2 + l[4]^2 - (1 - l[1] - l[2])^2 / 2) /
      (2 * (1 - 2 * (l[1] + l[2]) + cij[1, 1] + 2 * cij[1, 2] + cij[2, 2]))
  )
})

test_that("useful errors", {
  x <- Line(rep(10, 10), rep(20, 10))
  expect_error(rotational_symmetry_test(x), "identical")
  expect_error(rotational_symmetry_test(x[1:3, ]), "More than 3")
  expect_error(rotational_symmetry_test(Line(1:20 * 10, rep(0, 20)), "bingham"), "zero")
})
