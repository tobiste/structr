objects <- list(
  Vec3 = Vec3(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1)),
  Line = Line(c(120, 110, 30), c(50, 25, 10)),
  Ray = Ray(c(120, 110, 30), c(50, -25, 10)),
  Plane = Plane(c(120, 110, 30), c(50, 25, 10)),
  Pair = Pair(c(120, 120, 100), c(60, 60, 50), c(110, 25, 30), c(58, 9, 23)),
  Fault = Fault(c(120, 120, 100), c(60, 60, 50), c(110, 25, 30), c(58, 9, 23), c(1, -1, 1))
)

test_that("str() works for all spherical classes", {
  for (cl in names(objects)) {
    expect_output(str(objects[[cl]]), paste0("'", cl, "' num \\[1:3"))
    expect_output(str(objects[[cl]][1, ]), paste0("'", cl, "' num \\[1, "))
  }
  expect_output(str(objects), "List of 6")
  expect_output(str(simongomez), "'Fault' num")
})

test_that("x[i] gives the elements, like a matrix", {
  for (x in objects) {
    m <- unclass(x)
    for (k in seq_along(m)) expect_identical(x[seq_len(k)], as.numeric(m[seq_len(k)]))
    expect_identical(x[-1], as.numeric(m[-1]))
    expect_identical(x[m > 20], as.numeric(m[m > 20]))
  }
})

test_that("x[i, ], x[i, j] and x[] are not affected", {
  for (x in objects) {
    m <- unclass(x)
    expect_s3_class(x[2:3, ], class(x), exact = TRUE)
    expect_equal(unclass(x[2:3, ]), m[2:3, ], ignore_attr = TRUE)
    expect_identical(x[, 2], as.numeric(m[, 2]))
    expect_identical(x[3, 1], as.numeric(m[3, 1]))
    expect_identical(x[], x)
  }
})
