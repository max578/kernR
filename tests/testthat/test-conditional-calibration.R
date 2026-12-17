# Fast, seeded checks of conditional_calibration_test(). The size and power
# grid is not run here; it lives outside the package with the pre-registered
# acceptance table.

# Closed forms -----------------------------------------------------------------

test_that("the centred uniform kernel matches numerical integration", {
  for (h in c(0.1, 1 - 2^(-1 / 2), 1)) {
    for (u in c(0, 0.13, 0.5, 0.91, 1)) {
      g_int <- stats::integrate(function(v) {
        vapply(v, function(vi) {
          .cct_centred_uniform_gram(c(u, vi), h)[1L, 2L]
        }, numeric(1))
      }, 0, 1, rel.tol = 1e-10)$value
      expect_lt(abs(g_int), 1e-8)
    }
  }
})

# Statistics against a plain double loop ------------------------------------

test_that("the binary statistic equals its double-loop definition", {
  set.seed(21)
  n <- 30L
  covs <- cbind(stats::rnorm(n), stats::rexp(n))
  p <- stats::runif(n, 0.1, 0.9)
  y <- stats::rbinom(n, 1L, p)
  xs <- scale(covs)
  res <- conditional_calibration_test(p, y, covs, type = "binary",
                                      n_boot = 19L, seed = 1L)
  h <- res$kernel_x$bandwidth
  s <- 0
  for (i1 in seq_len(n)) {
    for (i2 in seq_len(n)) {
      if (i1 != i2) {
        s <- s + exp(-sum((xs[i1, ] - xs[i2, ])^2) / (2 * h^2)) *
          (y[i1] - p[i1]) * (y[i2] - p[i2])
      }
    }
  }
  expect_equal(res$statistic, s / (n * (n - 1)), tolerance = 1e-12)
})

test_that("the marginal part ignores the covariates", {
  set.seed(22)
  u <- stats::runif(50L)
  a <- conditional_calibration_test(u, NULL, stats::rnorm(50L), type = "pit",
                                    n_boot = 19L, seed = 1L)
  b <- conditional_calibration_test(u, NULL, stats::rexp(50L), type = "pit",
                                    n_boot = 19L, seed = 1L)
  expect_equal(a$marginal$statistic, b$marginal$statistic)
  expect_false(isTRUE(all.equal(a$statistic, b$statistic)))
})

# Randomised transform ------------------------------------------------------

test_that("the randomised transform is uniform on count data", {
  set.seed(23)
  draws <- matrix(stats::rpois(20000L * 10L, 2), 20000L, 10L)
  y <- stats::rpois(20000L, 2)
  u <- .randomised_pit(draws, y)
  expect_gt(suppressWarnings(stats::ks.test(u, "punif")$p.value), 0.001)
  expect_true(all(u >= 0 & u <= 1))
})

# Reproducibility -----------------------------------------------------------

test_that("seed reproduces the result and a new seed changes the null", {
  set.seed(24)
  n <- 40L
  covs <- stats::rnorm(n)
  draws <- matrix(stats::rpois(n * 15L, 3), n)
  y <- stats::rpois(n, 3)
  a <- conditional_calibration_test(draws, y, covs, n_boot = 49L, seed = 5L)
  b <- conditional_calibration_test(draws, y, covs, n_boot = 49L, seed = 5L)
  d <- conditional_calibration_test(draws, y, covs, n_boot = 49L, seed = 6L)
  expect_identical(a$p_value, b$p_value)
  expect_identical(a$pit, b$pit)
  expect_false(identical(a$null_distribution, d$null_distribution))
})

test_that("the median bandwidth follows set.seed() above the subsample size", {
  set.seed(25)
  x <- matrix(stats::rnorm(3000L * 2L), 3000L, 2L)
  set.seed(1L)
  bw1 <- median_bandwidth_cpp(x)
  set.seed(1L)
  bw2 <- median_bandwidth_cpp(x)
  set.seed(2L)
  bw3 <- median_bandwidth_cpp(x)
  expect_identical(bw1, bw2)
  expect_false(identical(bw1, bw3))
})

# Behaviour under the null and an alternative -------------------------------

test_that("null p-values spread over (0, 1)", {
  p_vec <- vapply(seq_len(30L), function(i1) {
    set.seed(300L + i1)
    conditional_calibration_test(stats::runif(60L), NULL, stats::rnorm(60L),
                                 type = "pit", n_boot = 99L,
                                 seed = 400L + i1)$p_value
  }, numeric(1))
  expect_lt(min(p_vec), 0.3)
  expect_gt(max(p_vec), 0.7)
  expect_gt(stats::sd(p_vec), 0.15)
})

test_that("a climatological forecast is rejected", {
  set.seed(26)
  n <- 200L
  x1 <- stats::rnorm(n)
  y <- 2 * x1 + stats::rnorm(n, sd = 0.5)
  y_train <- 2 * stats::rnorm(n) + stats::rnorm(n, sd = 0.5)
  draws <- matrix(y_train, n, n, byrow = TRUE)
  res <- conditional_calibration_test(draws, y, x1, n_boot = 199L, seed = 1L)
  expect_lt(res$p_value, 0.01)
  expect_identical(res$verdict, "miscalibrated")
})

# Abstention, print and tidy --------------------------------------------------

test_that("below the checked sample size the verdict abstains", {
  set.seed(27)
  res <- conditional_calibration_test(stats::runif(50L), NULL,
                                      stats::rnorm(50L), type = "pit",
                                      n_boot = 19L, seed = 1L)
  expect_identical(res$verdict, "undetermined")
  expect_true(inherits(res, "kernR_abstention"))
  expect_true(is.finite(res$p_value))
})

test_that("print and tidy work", {
  set.seed(28)
  res <- conditional_calibration_test(stats::runif(120L), NULL,
                                      stats::rnorm(120L), type = "pit",
                                      n_boot = 19L, seed = 1L)
  expect_output(print(res), "Conditional calibration test")
  td <- tidy(res)
  expect_identical(nrow(td), 1L)
  expect_true(all(c("p.value", "p.value_marginal", "verdict") %in% names(td)))
})

test_that("transform values saturated at 0 or 1 are accepted, not read as ties", {
  # pnorm() returns exactly 1 beyond z of about 8.3, so a continuous forecast
  # with heavy misfit can put several values at the bounds.
  set.seed(31)
  n <- 40L
  covs <- stats::rnorm(n)
  u <- c(0, 0, 1, 1, stats::runif(n - 4L))
  r <- conditional_calibration_test(u, NULL, covs, type = "pit",
                                    n_boot = 99L, seed = 1L)
  expect_true(is.finite(r$p_value))
  expect_error(conditional_calibration_test(c(u[-5L], u[6L]), NULL, covs,
                                            type = "pit"), "type = \"draws\"")
})

# Refusals --------------------------------------------------------------------

test_that("inputs that cannot be tested are refused", {
  set.seed(29)
  n <- 30L
  covs <- stats::rnorm(n)
  u <- stats::runif(n)
  expect_error(conditional_calibration_test(u, NULL, covs), "needs `type` stated")
  expect_error(conditional_calibration_test(u, NULL, covs, type = "draws"),
               "n x M matrix")
  expect_error(conditional_calibration_test(matrix(u, n, 2L), u, covs,
                                            type = "binary"), "as a vector")
  expect_error(conditional_calibration_test(u, NULL, type = "pit"),
               "covariates = NULL")
  expect_error(conditional_calibration_test(u, u, covs, type = "pit"),
               "observed = NULL")
  expect_error(conditional_calibration_test(c(u[-1L], 1.2), NULL, covs,
                                            type = "pit"), "lie in \\[0, 1\\]")
  expect_error(conditional_calibration_test(c(u[-1L], u[2L]), NULL, covs,
                                            type = "pit"), "type = \"draws\"")
  expect_error(conditional_calibration_test(c(u[-1L], NA), NULL, covs,
                                            type = "pit"), "no missing values")
  expect_error(conditional_calibration_test(u, NULL, cbind(covs, 1),
                                            type = "pit"), "constant")
  expect_error(conditional_calibration_test(u, NULL, c(covs[-1L], NA),
                                            type = "pit"), "missing values")
  expect_error(conditional_calibration_test(u[-1L], NULL, covs, type = "pit"),
               "observations")
  expect_error(conditional_calibration_test(c(u[-1L], 0),
                                            stats::rbinom(n, 1L, 0.5),
                                            covs, type = "binary"),
               "strictly inside")
  expect_error(conditional_calibration_test(u, rep(2, n), covs, type = "binary"),
               "0 or 1")
  expect_error(conditional_calibration_test(u, stats::rbinom(n - 1L, 1L, 0.5),
                                            covs, type = "binary"), "has length")
  expect_error(conditional_calibration_test(u[seq_len(5L)], NULL,
                                            covs[seq_len(5L)], type = "pit"),
               "At least 10")
  expect_error(conditional_calibration_test(u, NULL, covs, type = "pit",
                                            alpha = 1), "`alpha`")
  expect_error(conditional_calibration_test(u, NULL, covs, type = "pit",
                                            n_boot = 0L), "`n_boot`")
})
