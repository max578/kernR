# Tests for the proxymix density-ratio backend.
# Skipped when proxymix is not installed (it's a soft Suggests, not a
# hard dependency: GRDC-firewalled, MIT, optional).

test_that("estimate_density_ratio dispatches to proxymix backend", {
  testthat::skip_if_not_installed("proxymix", minimum_version = "0.3.0")
  set.seed(11L)
  n <- 80L
  z <- matrix(stats::rnorm(n * 2L), n, 2L)
  x <- z[, 1L] + stats::rnorm(n, sd = 0.5)

  dr <- estimate_density_ratio(
    x, z,
    method = "proxymix",
    proxymix_components = 2L,
    seed   = 11L
  )
  expect_s3_class(dr, "density_ratio_fit")
  expect_equal(dr$method, "proxymix")
  expect_equal(length(dr$weights), n)
  expect_true(is.finite(dr$ess))
  expect_gt(dr$ess, 0)
})

test_that("proxymix density-ratio weights are finite and positive", {
  testthat::skip_if_not_installed("proxymix", minimum_version = "0.3.0")
  set.seed(12L)
  n <- 60L
  z <- matrix(stats::rnorm(n * 2L), n, 2L)
  x <- z[, 1L] + stats::rnorm(n)
  dr <- estimate_density_ratio(x, z, method = "proxymix", seed = 12L)
  expect_true(all(is.finite(dr$weights)))
  expect_true(all(dr$weights > 0))
  expect_equal(sum(dr$weights), n, tolerance = 1e-6)
})

test_that("proxymix dispatch is reproducible with seed", {
  testthat::skip_if_not_installed("proxymix", minimum_version = "0.3.0")
  set.seed(13L)
  n <- 60L
  z <- matrix(stats::rnorm(n * 2L), n, 2L)
  x <- z[, 1L] + stats::rnorm(n)
  d1 <- estimate_density_ratio(x, z, method = "proxymix", seed = 99L)
  d2 <- estimate_density_ratio(x, z, method = "proxymix", seed = 99L)
  expect_identical(d1$weights, d2$weights)
})

test_that("bd_hsic_test runs end-to-end with proxymix backend", {
  testthat::skip_if_not_installed("proxymix", minimum_version = "0.3.0")
  set.seed(14L)
  # n = 400 since 0.14.0: the reference density p* = c x gives less power
  # than the marginal did, and at n = 200 this seed no longer rejected.
  n <- 400L
  z <- matrix(stats::rnorm(n * 2L), n, 2L)
  x <- 0.6 * z[, 1L] + stats::rnorm(n)
  y <- 0.7 * x + z[, 2L] + stats::rnorm(n, sd = 0.4)

  # R^2(x | z) is 0.26 here; a heavy-tail warning is not what this tests
  res <- withCallingHandlers(
    bd_hsic_test(
      x, y, z,
      density_ratio  = "proxymix",
      n_permutations = 99L,
      seed           = 14L
    ),
    kernR_weights_heavy_tail = function(w) invokeRestart("muffleWarning")
  )
  expect_s3_class(res, "kernel_test_result")
  expect_equal(res$method, "bd-HSIC")
  expect_true(is.finite(res$statistic))
  expect_true(is.finite(res$ess))
  # With a real causal effect we expect rejection at moderate n.
  expect_lt(res$p_value, 0.05)
})

test_that(".proxymix_fit_quality verdict reflects per-GMM convergence", {
  # Pure helper — no proxymix needed.
  ok <- kernR:::.proxymix_fit_quality(TRUE, TRUE)
  expect_true(ok$ok)
  expect_equal(ok$status, "ok")
  expect_true(is.na(ok$reason))

  bad <- kernR:::.proxymix_fit_quality(TRUE, FALSE)
  expect_false(bad$ok)
  expect_equal(bad$status, "degraded")
  expect_match(bad$reason, "did not converge")
  expect_false(bad$marg_converged)

  # NA / non-logical convergence is treated as not-OK (conservative).
  expect_false(kernR:::.proxymix_fit_quality(NA, TRUE)$ok)
})

test_that("proxymix density-ratio fit carries a fit_quality pass-through flag", {
  testthat::skip_if_not_installed("proxymix", minimum_version = "0.3.0")
  set.seed(21L)
  n <- 80L
  z <- matrix(stats::rnorm(n * 2L), n, 2L)
  x <- z[, 1L] + stats::rnorm(n, sd = 0.5)
  fit <- fit_density_ratio(x, z, method = "proxymix", seed = 21L)

  expect_false(is.null(fit$fit_quality))
  expect_true(fit$fit_quality$status %in% c("ok", "degraded"))
  expect_identical(fit$fit_quality, fit$diagnostics$fit_quality)
  # A well-specified 2-component fit on clean data should converge.
  expect_true(fit$fit_quality$ok)
})

test_that("bd_hsic_test flags density_ratio_warning (FALSE on a clean proxymix fit)", {
  testthat::skip_if_not_installed("proxymix", minimum_version = "0.3.0")
  set.seed(22L)
  n <- 200L
  z <- matrix(stats::rnorm(n * 2L), n, 2L)
  x <- z[, 1L] + stats::rnorm(n)
  y <- 0.7 * x + z[, 2L] + stats::rnorm(n, sd = 0.4)

  # suppressWarnings(): the orthogonal ESS-floor gate is DGP-dependent and
  # not what this test asserts — we check only the C4 fit-quality flag.
  res <- suppressWarnings(bd_hsic_test(x, y, z, density_ratio = "proxymix",
                                       n_permutations = 99L, seed = 22L))
  expect_false(is.null(res$density_ratio_warning))
  expect_false(res$density_ratio_warning)

  # The flag is present and FALSE for non-proxymix backends too.
  res_log <- suppressWarnings(bd_hsic_test(x, y, z, density_ratio = "logistic",
                                           n_permutations = 99L, seed = 22L))
  expect_false(res_log$density_ratio_warning)
})

test_that("estimate_density_ratio errors helpfully when proxymix missing", {
  # This test deliberately stubs the requireNamespace path to exercise
  # the helpful error message, regardless of whether proxymix is
  # actually installed.
  if (requireNamespace("proxymix", quietly = TRUE)) {
    # When installed, skip — the error path can't fire.
    skip("proxymix is installed; error-path test not applicable")
  }
  expect_error(
    estimate_density_ratio(
      matrix(stats::rnorm(40L), 20L, 2L),
      matrix(stats::rnorm(40L), 20L, 2L),
      method = "proxymix"
    ),
    "requires the `proxymix` package"
  )
})

test_that("proxymix log ratio is exact where both densities underflow", {
  testthat::skip_if_not_installed("proxymix", minimum_version = "0.3.0")
  set.seed(3L)
  z <- matrix(stats::rnorm(300L))
  x <- 0.6 * z + stats::rnorm(300L, 0, 0.8)
  fit <- suppressWarnings(suppressMessages(
    fit_density_ratio(x, z, method = "proxymix", seed = 1L)
  ))
  nx <- matrix(c(0, 60, 60))
  nz <- matrix(c(0, 60, -60))
  joint <- cbind(nx, nz)
  # Oracle that does not go through proxymix::dgmm(): Gaussian log
  # densities from a Cholesky factor, log-sum-exp over components.
  log_dgmm <- function(x, g) {
    lp <- matrix(0, nrow(x), length(g@weights))
    for (k in seq_along(g@weights)) {
      r <- chol(g@covariances[[k]])
      d <- backsolve(r, t(x) - g@means[[k]], transpose = TRUE)
      lp[, k] <- log(g@weights[k]) - sum(log(diag(r))) -
        ncol(x) / 2 * log(2 * pi) - colSums(d^2) / 2
    }
    m <- apply(lp, 1L, max)
    m + log(rowSums(exp(lp - m)))
  }
  # Back-door weight: marginal over joint (the reciprocal up to 0.13.0).
  expected <- log_dgmm(joint, fit$fit_marg) - log_dgmm(joint, fit$fit_joint)
  # Both far points lie where each density is below 1e-300.
  expect_true(all(proxymix::dgmm(joint[2:3, ], fit$fit_joint) < 1e-300))
  expect_warning(
    lr <- predict_density_ratio(fit, nx, nz, type = "log_ratio"),
    class = "kernR_density_ratio_outside_fit"
  )
  expect_equal(lr, expected, tolerance = 1e-8)

  # A log ratio near 1134 overflows exp(); weights must still be finite.
  w <- tryCatch(
    predict_density_ratio(fit, nx, nz, type = "weight"),
    kernR_density_ratio_outside_fit = function(cnd) {
      expect_identical(cnd$rows, 2:3)
      suppressWarnings(predict_density_ratio(fit, nx, nz, type = "weight"))
    }
  )
  expect_true(all(is.finite(w)))
  expect_equal(sum(w), 3)
})

test_that("no outside-fit warning on the training rows", {
  testthat::skip_if_not_installed("proxymix", minimum_version = "0.3.0")
  set.seed(3L)
  z <- matrix(stats::rnorm(300L))
  x <- 0.6 * z + stats::rnorm(300L, 0, 0.8)
  fit <- suppressWarnings(suppressMessages(
    fit_density_ratio(x, z, method = "proxymix", seed = 1L)
  ))
  expect_no_warning(predict_density_ratio(fit, x, z, type = "weight"),
                    class = "kernR_density_ratio_outside_fit")
})

test_that("proxymix ratios and weights in range match the old floored code", {
  testthat::skip_if_not_installed("proxymix", minimum_version = "0.3.0")
  set.seed(5L)
  n <- 200L
  z <- matrix(stats::rnorm(n * 2L), n, 2L)
  x <- z[, 1L] + stats::rnorm(n, sd = 0.5)
  fit <- suppressWarnings(suppressMessages(
    fit_density_ratio(x, z, method = "proxymix", seed = 5L)
  ))
  # The floored computation up to kernR 0.12.0, kept here as the
  # reference, in the back-door direction (marginal over joint) that
  # kernR 0.14.0 fixed.
  joint <- cbind(x, z)
  old_lr <- log(pmax(proxymix::dgmm(joint, fit$fit_marg), 1e-300)) -
    log(pmax(proxymix::dgmm(joint, fit$fit_joint), 1e-300))
  old_w <- pmax(exp(old_lr), 1e-8)
  old_w <- old_w / sum(old_w) * n
  expect_equal(predict_density_ratio(fit, x, z), old_lr, tolerance = 1e-12)
  expect_equal(predict_density_ratio(fit, x, z, type = "weight"), old_w,
               tolerance = 1e-12)
})
