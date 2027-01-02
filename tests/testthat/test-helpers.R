test_that("assign_col_d() gives every group its own color", {
  # up to 8 groups: the colorblind palette, as before
  expect_equal(unname(assign_col_d(letters[1:8])), colorblind_pal(8))

  # more groups
  x <- rep(1:30, times = 2)
  expect_no_warning(cols <- assign_col_d(x))
  expect_false(anyNA(cols))
  expect_length(unique(cols), 30)
  expect_equal(cols[1:30], cols[31:60])
  expect_named(cols, as.character(x))
})

test_that("assign_col_d() handles missing values and custom palettes", {
  x <- c(1:9, NA)
  expect_equal(unname(assign_col_d(x))[10], "grey")
  expect_true(is.na(assign_col_d(x, na.translate = FALSE)[10]))
  expect_equal(unname(assign_col_d(1:3, pal = viridis::magma)), viridis::magma(3))
})
