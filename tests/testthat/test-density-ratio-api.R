# test-density-ratio-api.R -- public density-ratio API, weight diagnostics, and
# the conditional-mean-embedding print method. These exports previously had no
# direct coverage; the round-trips below pin their contracts.

# fit_density_ratio + predict_density_ratio (logistic backend) ----------------

test_that("fit_density_ratio + predict_density_ratio round-trip on the logistic backend", {
  set.seed(1L)
  n <- 200L
  z <- matrix(stats::rnorm(n * 2L), n, 2L)
  x <- stats::rbinom(n, 1L, stats::plogis(z[, 1L]))

  fit <- fit_density_ratio(x, z, method = "logistic", seed = 2L)
  expect_s3_class(fit, "density_ratio_fit")

  weights <- predict_density_ratio(fit, new_x = x, new_z = z, type = "weight")
  expect_length(weights, n)
  expect_true(all(is.finite(weights)))
  expect_true(all(weights > 0))

  log_ratio <- predict_density_ratio(fit, new_x = x, new_z = z, type = "log_ratio")
  expect_true(all(is.finite(log_ratio)))
  # The raw ratio is exp(log_ratio); the weight self-normalises to sum to n.
  ratio <- predict_density_ratio(fit, new_x = x, new_z = z, type = "ratio")
  expect_equal(ratio, exp(log_ratio), tolerance = 1e-8)
  expect_equal(sum(weights), n, tolerance = 1e-6)
})

test_that("fit_density_ratio is reproducible under a fixed seed", {
  set.seed(3L)
  n <- 150L
  z <- matrix(stats::rnorm(n * 2L), n, 2L)
  x <- stats::rbinom(n, 1L, stats::plogis(z[, 2L]))

  first <- predict_density_ratio(
    fit_density_ratio(x, z, method = "logistic", seed = 5L),
    new_x = x, new_z = z, type = "weight"
  )
  second <- predict_density_ratio(
    fit_density_ratio(x, z, method = "logistic", seed = 5L),
    new_x = x, new_z = z, type = "weight"
  )
  expect_identical(first, second)
})

# Weight direction against the closed-form back-door weight -------------------

test_that("each backend recovers log p*(x) - log p(x | z) under Gaussian confounding", {
  # p(x) = N(0, 1.64), p(x | z) = N(0.8 z, 1), p* = N((1 - c) m, 1.64 c^2)
  true_log_weight <- function(x, z, fit) {
    scale <- fit$p_star_scale
    center <- fit$p_star_center[[1L]]
    stats::dnorm(x, (1 - scale) * center, scale * sqrt(1.64), log = TRUE) -
      stats::dnorm(x, 0.8 * z, 1, log = TRUE)
  }
  backends <- "logistic"
  for (pkg in c("ranger", "xgboost")) {
    if (requireNamespace(pkg, quietly = TRUE)) backends <- c(backends, pkg)
  }
  if (requireNamespace("proxymix", quietly = TRUE) &&
      utils::packageVersion("proxymix") >= "0.3.0") {
    backends <- c(backends, "proxymix")
  }
  for (method in backends) {
    slopes <- vapply(1:3, function(r) {
      set.seed(40L + r)
      z <- stats::rnorm(1000L)
      x <- 0.8 * z + stats::rnorm(1000L)
      new_z <- stats::rnorm(500L)
      new_x <- 0.8 * new_z + stats::rnorm(500L)
      fit <- suppressWarnings(suppressMessages(
        fit_density_ratio(x, z, method = method, seed = r)
      ))
      estimated <- suppressWarnings(
        predict_density_ratio(fit, new_x, new_z, type = "log_ratio")
      )
      unname(stats::coef(stats::lm(estimated ~
                                     true_log_weight(new_x, new_z, fit)))[2L])
    }, numeric(1L))
    expect_gt(stats::median(slopes), 0.7, label = method)
    expect_lt(stats::median(slopes), 1.3, label = method)
  }
})

test_that("xgboost redraws a noise sample that leaves binary x no split", {
  skip_if_not_installed("xgboost")
  set.seed(7L)
  z <- matrix(stats::rnorm(240L), ncol = 2L)
  x <- stats::rbinom(120L, 1L, stats::plogis(1.5 * z[, 1L]))
  # with seed 12 the first noise sample holds as many ones as x
  set.seed(12L)
  expect_identical(sum(x[sample.int(120L, 120L, replace = TRUE)]), sum(x))
  fit <- fit_density_ratio(x, z, method = "xgboost", seed = 12L)
  weights <- predict_density_ratio(fit, as.matrix(x), z, type = "weight")
  expect_gt(stats::sd(weights), 0.05)
})

# plot_weights diagnostic -----------------------------------------------------

test_that("plot_weights renders and returns the weights invisibly", {
  weights <- stats::runif(100L, 0.5, 1.5)
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  result <- plot_weights(weights)
  expect_identical(result, weights)
})

# print.cme_fit ---------------------------------------------------------------

test_that("print.cme_fit emits a compact summary and returns invisibly", {
  set.seed(7L)
  x <- matrix(stats::rnorm(80L), ncol = 2L)
  y <- matrix(x[, 1L] + stats::rnorm(40L, sd = 0.2), ncol = 1L)
  fit <- fit_cme(x, y, lambda = 1e-2)

  expect_output(print(fit), "Conditional mean embedding")
  expect_output(print(fit), "Training points: *40")
  expect_invisible(print(fit))
})
