# Benchmark implementations against Fisher, Lewis and Embleton 1987 examples
data("fisher_B1")
fisher_B1_vec <- geographical_to_vec3(fisher_B1[, 1], fisher_B1[, 2])

data(fisher_B2)
fisher_B2_vec <- geological_to_vec3(fisher_B2[, 1], fisher_B2[, 2])

test_that("Fisher GOF", {
  res <- fisher_goodness_of_fit(fisher_B2_vec)
  
  expect_s3_class(res$colatitude, "Test")
  expect_equal(round(res$colatitude$statistic, 4), 0.5619)
  expect_equal(round(res$colatitude$extra$D, 4), 0.1107)
  
  expect_s3_class(res$longitude, "Test")
  expect_equal(round(res$longitude$statistic, 4), 0.7798)
  expect_equal(round(res$longitude$extra$V, 4), 0.1575)
  
  expect_s3_class(res$two.variable, "Test")
  expect_equal(round(res$two.variable$statistic, 4), 0.5457)
  expect_equal(round(res$two.variable$extra$D, 4), 0.1038)
})

