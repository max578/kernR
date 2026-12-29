# Apart from test-l2-tail.R because it is slow: five full fits.

test_that("r2_x_given_z on the result is within 0.05 of the population R^2", {
  # no `seed` in the call: it would reset the stream and repeat the data set
  set.seed(24L)
  r2_hat <- replicate(5L, {
    z <- matrix(stats::rnorm(2000L), 1000L, 2L)
    x <- sqrt(0.3) * z[, 1L] + sqrt(0.7) * stats::rnorm(1000L)
    y <- z[, 2L] + stats::rnorm(1000L)
    bd_hsic_test(x, y, z, n_permutations = 0L)$r2_x_given_z
  })
  expect_identical(anyDuplicated(r2_hat), 0L)
  expect_lt(abs(stats::median(r2_hat) - 0.3), 0.05)
})
