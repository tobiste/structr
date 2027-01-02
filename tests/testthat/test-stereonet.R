# Evaluates `code` and returns the calls of a base graphics function
record <- function(fun, code) {
  calls <- list()
  mock <- function(x, y, ...) {
    calls[[length(calls) + 1]] <<- list(x = x, y = y, ...)
    invisible(NULL)
  }
  local_mocked_bindings(!!!stats::setNames(list(mock), fun), .package = "graphics")
  force(code)
  calls
}

grDevices::pdf(NULL)
withr::defer(grDevices::dev.off(), teardown_env())
stereoplot()

azi <- c(10, NA, 130, 250)
inc <- c(20, 45, NA, 70)
ok <- c(1, 4)
cols <- c("red", "green", "blue", "black")

objects <- list(
  Line = Line(azi, inc),
  Plane = Plane(azi, inc),
  Ray = Ray(Line(azi, inc)),
  Vec3 = Vec3(c(1, NA, 0, -0.5), c(0.2, 0, 1, 0.3), c(0.5, 1, NA, -1)),
  Pair = Pair(azi, inc, c(10, 20, 30, 250), c(20, 10, 10, 70)),
  Fault = Fault(azi, inc, c(10, 20, 30, 250), c(20, 10, 10, 70), c(1, -1, 1, -1))
)

test_that("incomplete rows are omitted and all others stay the same", {
  for (x in objects) {
    crds <- stereo_point(x, col = cols, lab = LETTERS[1:4])
    expect_equal(crds[ok, ], stereo_point(x[ok, ]))
    expect_true(all(is.na(crds[-ok, ])))
    expect_no_error({
      plot(x, col = cols)
      plot(x, upper.hem = TRUE, earea = FALSE)
      points(x, col = cols)
      text(x, labels = LETTERS[1:4])
      lines(x, col = cols)
      stereo_lines(x)
    })
  }
})

test_that("colors and angles stay matched to the circles", {
  for (fill in c(FALSE, TRUE)) {
    fun <- if (fill) "polygon" else "lines"
    a <- record(fun, stereo_greatcircle(objects$Plane, col = cols, lwd = 1:4, fill = fill))
    b <- record(fun, stereo_greatcircle(objects$Plane[ok, ], col = cols[ok], lwd = ok, fill = fill))
    expect_equal(a, b)
    expect_gt(length(a), 1)

    a <- record(fun, stereo_smallcircle(objects$Line, d = c(5, 10, 15, 20), col = cols, fill = fill))
    b <- record(fun, stereo_smallcircle(objects$Line[ok, ], d = c(5, 20), col = cols[ok], fill = fill))
    expect_equal(a, b)
  }
  expect_length(record("lines", stereo_smallcircle(Line(90, 50), d = c(10, NA, 20))), 2)
})

test_that("fault plots omit incomplete faults", {
  f <- objects$Fault
  for (type in c("angelier", "hoeppener")) {
    a <- record("arrows", fault_plot(f, type = type, col = cols))[[1]]
    b <- record("arrows", fault_plot(f[ok, ], type = type, col = cols[ok]))[[1]]
    expect_equal(a$x[ok], b$x)
    expect_equal(a$y[ok], b$y)
    expect_true(all(is.na(a$x[-ok])))
    expect_equal(a$col, cols)
  }
  # without a known slip, the plane is still shown
  f <- Fault(120, 60, 110, 58, NA)
  expect_length(record("lines", angelier(f)), 1)
  expect_length(record("points", angelier(f)), 1)
  expect_no_error(hoeppener(f))
})

test_that("missing vectors interrupt paths and segments", {
  x <- Line(c(10, 20, NA, 40, 50), c(20, 30, 40, 50, 60))
  crds <- stereo_lines(x)
  expect_equal(which(is.na(crds[, "x"])), 3)
  expect_equal(unname(crds[-3, ]), unname(stereo_point(x[-3, ])))

  expect_true(all(is.na(stereo_segment(x[3, ], x[1, ]))))
  expect_no_error(stereo_path(list(x, Line(azi[c(1, 1:4)], 40), x), type = "b"))
})

test_that("summary plots omit incomplete rows", {
  x <- example_lines
  x_na <- rbind(x[1:3, ], Line(NA, 10), x[4:nrow(x), ])
  a <- variance_plot(x_na, .mean = "projected")
  b <- variance_plot(x, .mean = "projected")
  expect_equal(a$var, b$var)
  expect_equal(a$angles[-4], b$angles)
  expect_true(is.na(a$angles[4]))

  expect_equal(contour(x_na)$density, contour(x)$density)
  expect_equal(contour(Ray(x_na), axial = TRUE)$density, contour(x)$density)
  set.seed(1)
  a <- stereo_confidence(x_na, params = list(n_iter = 100))
  set.seed(1)
  expect_equal(a$ellipse, stereo_confidence(x, params = list(n_iter = 100))$ellipse)
})

test_that("plots work if all rows are incomplete", {
  for (x in objects) expect_no_error(plot(x[2:3, ]))
})
