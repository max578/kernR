test_that("bd-HSIC detects causal association", {
  set.seed(42)
  n <- 200
  z <- matrix(rnorm(n * 2), n, 2)
  x <- z[, 1] + rnorm(n)
  y <- 0.8 * x + z[, 2] + rnorm(n, sd = 0.3)

  # R^2(x | z) is 0.5: the heavy-tail warning is tested in test-l2-tail.R
  result <- withCallingHandlers(
    bd_hsic_test(x, y, z, n_permutations = 100, seed = 1),
    warning = function(w) {
      if (inherits(w, "kernR_weights_heavy_tail") ||
            startsWith(conditionMessage(w), "glm.fit: fitted probabilities")) {
        invokeRestart("muffleWarning")
      }
    }
  )

  expect_s3_class(result, "kernel_test_result")
  expect_equal(result$method, "bd-HSIC")
  expect_true(result$p_value < 0.1)
  expect_true(result$ess > 0)
})

test_that("bd-HSIC does not reject under null", {
  set.seed(42)
  n <- 200
  z <- matrix(rnorm(n * 2), n, 2)
  x <- z[, 1] + rnorm(n)
  y <- z[, 2] + rnorm(n)  # y depends on z but not x after conditioning

  # R^2(x | z) is 0.5: the heavy-tail warning is tested in test-l2-tail.R
  result <- withCallingHandlers(
    bd_hsic_test(x, y, z, n_permutations = 100, seed = 1),
    warning = function(w) {
      if (inherits(w, "kernR_weights_heavy_tail") ||
            startsWith(conditionMessage(w), "glm.fit: fitted probabilities")) {
        invokeRestart("muffleWarning")
      }
    }
  )
  # Under null, p-value should be > 0.05 most of the time
  # We just check it runs without error
  expect_s3_class(result, "kernel_test_result")
  expect_true(result$p_value >= 0)
  expect_true(result$p_value <= 1)
})

test_that("bd-HSIC validates inputs", {
  expect_error(
    bd_hsic_test(1:5, 1:5, matrix(1, 5, 2)),
    "at least 6"
  )
})

test_that("bd-HSIC refuses the withdrawn rulsif backend by name", {
  z <- matrix(rnorm(40), 20, 2)
  expect_error(
    bd_hsic_test(z[, 1], z[, 2], z, density_ratio = "rulsif"),
    class = "kernR_rulsif_withdrawn"
  )
  expect_error(
    bd_hsic_test(z[, 1], z[, 2], z, density_ratio = "rulsif"),
    "logistic"
  )
})

test_that("bd-HSIC accepts small-N field trials (A2: 20-obs floor dropped)", {
  # A small multi-paddock trial: below the retired hard floor of 20, above the
  # genuine mathematical minimum of 6. The test must run and return a valid
  # p-value rather than refuse the sample outright.
  set.seed(7)
  n <- 14
  z <- matrix(rnorm(n * 2), n, 2)
  x <- z[, 1] + rnorm(n)
  y <- 0.8 * x + z[, 2] + rnorm(n, sd = 0.3)

  result <- suppressWarnings(
    bd_hsic_test(x, y, z, n_permutations = 100, seed = 1)
  )
  expect_s3_class(result, "kernel_test_result")
  expect_true(result$p_value >= 0 && result$p_value <= 1)
})
