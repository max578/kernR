# conditional_hsic_test(): the check of the gaussian model of x given z

n <- 300L
draw <- function(mean_x, sd_x = function(z) 1) {
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  list(z = z, x = mean_x(z) + sd_x(z) * stats::rnorm(n),
       y = z[, 1L]^2 + stats::rnorm(n))
}
run <- function(d, ...) {
  conditional_hsic_test(d$x, d$y, d$z, n_permutations = 49L, seed = 1L, ...)
}

test_that("a missed mean of x given z gives no verdict", {
  set.seed(11L)
  d <- draw(function(z) sin(2 * z[, 1L]) + z[, 2L]^2)
  expect_warning(res <- run(d), class = "kernR_x_model_refused")
  expect_identical(res$model_check, "refused")
  expect_true(is.na(res$p_value))
  expect_length(res$null_distribution, 0L)
  expect_lte(res$model_check_p_value, 0.025)
  expect_match(res$model_reason, "mean of `x`", fixed = TRUE)
  expect_true(is_kernR_abstention(res))
  expect_output(print(res), "refused (no verdict)", fixed = TRUE)
  expect_identical(tidy(res)$p.value, NA_real_)
})

test_that("a missed interaction gives no verdict", {
  set.seed(12L)
  d <- draw(function(z) 1.5 * sin(2 * z[, 1L] * z[, 2L]))
  expect_warning(res <- run(d), class = "kernR_x_model_refused")
  expect_lte(res$model_check_p_value, 0.025)
})

test_that("a spread of x that changes with z gives no verdict", {
  set.seed(13L)
  d <- draw(function(z) z[, 1L], function(z) exp(0.5 * z[, 2L]))
  expect_warning(res <- run(d), class = "kernR_x_model_refused")
  expect_lte(res$model_spread_p_value, 0.025)
  expect_true(is.na(res$p_value))
})

test_that("a right model is accepted and keeps its verdict", {
  set.seed(14L)
  d <- draw(function(z) z[, 1L] + 0.5 * z[, 1L] * z[, 2L] + z[, 2L]^2)
  expect_no_warning(res <- run(d))
  expect_identical(res$model_check, "accepted")
  expect_false(is.na(res$p_value))
  expect_null(res$model_reason)
  expect_false(is_kernR_abstention(res))
  expect_output(print(res), "x given z: checks passed", fixed = TRUE)
})

test_that("a right model is refused in about 5% of data sets", {
  skip_on_cran()
  set.seed(15L)
  refused <- replicate(300L, {
    z <- matrix(stats::rnorm(120L), 60L, 2L)
    x <- z[, 1L] + stats::rnorm(60L)
    design <- .cond_design(z, NULL)
    model <- .cond_gaussian_model(x, design, qr(design), NULL)
    .cond_model_check(x, .cond_standardise(z), model, n_copies = 79L)$refused
  })
  expect_lte(sum(refused), stats::qbinom(0.999, 300L, 0.05))
})

test_that("two-valued x has its mean checked and not its spread", {
  set.seed(16L)
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  y <- stats::rnorm(n)
  bent <- stats::rbinom(n, 1L, stats::plogis(3 * sin(2 * z[, 1L])))
  expect_warning(res <- conditional_hsic_test(bent, y, z, n_permutations = 19L),
                 class = "kernR_x_model_refused")
  expect_true(is.na(res$model_spread_p_value))
})

test_that("strata and a function x_model are not checked", {
  set.seed(17L)
  z <- matrix(sample(4L, n, replace = TRUE), n, 1L)
  d <- list(x = z[, 1L]^3 + stats::rnorm(n), y = stats::rnorm(n), z = z)
  strata <- run(d, x_model = "strata")
  user <- run(d, x_model = function(z) z[, 1L]^3 + stats::rnorm(nrow(z)))
  for (res in list(strata, user)) {
    expect_identical(res$model_check, "not_checked")
    expect_identical(res$model_check_p_value, NA_real_)
    expect_false(is.na(res$p_value))
  }
})
