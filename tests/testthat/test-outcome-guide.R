# The prediction of the outcome from the confounders, the check that it guides,
# and the fit `cross` of bd_hsic_test().

guide_data <- function(seed, n = 150L, d = 3L) {
  set.seed(seed)
  z <- matrix(stats::rnorm(n * d), n, d)
  signal <- z[, 1L] * z[, 2L] + z[, 1L]
  list(z = z, signal = signal, y = signal + stats::rnorm(n, sd = 0.5))
}

# The log odds of x and the outcome share a wave that the model cannot follow
wave_data <- function(seed, n = 300L) {
  set.seed(seed)
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  wave <- 2.5 * sin(5 * z[, 1L]) * z[, 2L]
  list(
    z = z,
    x = stats::rbinom(n, 1L, stats::plogis(wave)),
    y = wave + stats::rnorm(n)
  )
}

seeded <- function(expr) {
  set.seed(1L)
  expr
}

# Prediction ------------------------------------------------------------------

test_that("the prediction follows single effects and a product", {
  d <- guide_data(1L)
  expect_gt(stats::cor(seeded(.outcome_guide(d$z, d$y)), d$signal), 0.7)
  one <- .outcome_guide(d$z[, 1L, drop = FALSE], d$z[, 1L]^2)
  expect_gt(stats::cor(one, d$z[, 1L]^2), 0.8)
})

test_that("a row's prediction does not use its own outcome", {
  d <- guide_data(2L, n = 60L)
  before <- seeded(.outcome_guide(d$z, d$y))
  for (row in c(1L, 30L, 60L)) {
    y <- d$y
    y[row] <- y[row] + 100
    after <- seeded(.outcome_guide(d$z, y))
    expect_identical(after[row], before[row])
    expect_false(identical(after, before))
  }
})

test_that("confounders or outcomes that do not vary give a constant", {
  z <- matrix(1, 20L, 2L)
  y <- seq_len(20L) + 0
  expect_identical(.outcome_guide(z, y), rep(mean(y), 20L))
  expect_identical(.guide_kernel(rep(3, 20L)), matrix(0, 20L, 20L))
})

test_that("the training rows of a fold are limited", {
  skip_on_cran()
  d <- guide_data(3L, n = 60L)
  local_mocked_bindings(.guide_rows = 20L)
  expect_gt(stats::cor(seeded(.outcome_guide(d$z, d$y)), d$signal), 0.3)
})

# Check -----------------------------------------------------------------------

test_that("the guided check refuses a model that misses what moves y", {
  d <- wave_data(1L)
  fit <- .propensity_fit(d$x, d$z)
  p <- seeded(.propensity_check(d$x, .standardise(d$z), fit, d$y))
  expect_lte(p[["guided"]], 0.025)
  # an outcome that has nothing to do with z leaves the model alone
  other <- seeded(stats::rnorm(300L))
  p <- seeded(.propensity_check(d$x, .standardise(d$z), fit, other))
  expect_gt(p[["guided"]], 0.025)
})

test_that("the guided check does not depend on the units of y", {
  d <- wave_data(2L, n = 120L)
  fit <- .propensity_fit(d$x, d$z)
  p <- function(y) seeded(.propensity_check(d$x, .standardise(d$z), fit, y))
  for (scale in c(1e-12, 1e9)) {
    expect_equal(p(scale * d$y), p(d$y))
  }
})

test_that("the outcome does not change the mean check or later draws", {
  d <- wave_data(3L, n = 120L)
  fit <- .propensity_fit(d$x, d$z)
  run <- function(y) {
    p <- seeded(.propensity_check(d$x, .standardise(d$z), fit, y))
    list(mean = p[["mean"]], next_draw = stats::runif(1L))
  }
  expect_identical(run(d$y), run(NULL))
})

test_that("later draws stay the same when bandwidths come from a sample", {
  # above 2500 rows the median bandwidth is that of 2500 random rows
  skip_on_cran()
  n <- 2600L
  d <- wave_data(3L, n = n)
  fit <- list(
    mean = rep(0.5, n),
    design = matrix(1, n),
    covariance = matrix(4 / n)
  )
  local_mocked_bindings(.outcome_guide = function(z, y) y)
  next_draw <- function(y) {
    seeded(.propensity_check(d$x, d$z, fit, y, n_draws = 2L))
    stats::runif(1L)
  }
  expect_identical(next_draw(d$y), next_draw(NULL))
})

test_that("the two checks of the mean share the level", {
  d <- wave_data(4L, n = 120L)
  fit <- .propensity_fit(d$x, d$z)
  y <- matrix(d$y)
  verdict <- function(mean, guided, y) {
    local_mocked_bindings(.propensity_check = function(...) {
      c(mean = mean, guided = guided)
    })
    .propensity_groups(d$x, d$z, fit, y = y)[c("verdict", "failed")]
  }
  expect_identical(verdict(0.03, 0.03, y)$verdict, "accepted")
  expect_identical(verdict(0.025, 1, y), list(verdict = "refused", failed = "mean"))
  expect_identical(verdict(1, 0.025, y), list(verdict = "refused", failed = "guided"))
  # without the guided check the other one has the whole level
  expect_identical(verdict(0.05, NA_real_, NULL)$verdict, "refused")
})

test_that("a refusal by the guided check is reported by all three tests", {
  d <- wave_data(1L)
  tests <- list(
    function() bd_hsic_test(d$x, d$y, d$z, n_permutations = 19L, seed = 1L),
    function() dr_date_test(d$y, d$x, d$z, n_permutations = 19L, seed = 1L),
    function() dr_dett_test(d$y, d$x, d$z, n_permutations = 19L, seed = 1L)
  )
  for (test in tests) {
    local_mocked_bindings(.propensity_check = function(...) {
      c(mean = 1, guided = 0.005)
    })
    withCallingHandlers(
      expect_warning(
        r <- test(),
        "follow the outcome",
        class = "kernR_propensity_refused"
      ),
      kernR_weights_heavy_tail = function(w) invokeRestart("muffleWarning")
    )
    expect_identical(r$p_value, NA_real_)
    expect_identical(r$propensity_check, "refused")
    expect_identical(r$propensity_guided_p_value, 0.005)
    expect_match(r$propensity_reason, "p = 0.005", fixed = TRUE)
    expect_true(is_kernR_abstention(r))
  }
})

test_that("several outcome columns are tested without the guided check", {
  d <- wave_data(5L, n = 120L)
  y <- cbind(d$y, d$z[, 1L])
  r <- suppressWarnings(
    bd_hsic_test(d$x, y, d$z, n_permutations = 19L, seed = 1L)
  )
  expect_identical(r$propensity_guided_p_value, NA_real_)
  expect_true(is.finite(r$propensity_check_p_value))
})

# Fit of bd_hsic_test() -------------------------------------------------------

test_that("the fit `cross` follows chance less than the first fit", {
  set.seed(6L)
  z <- matrix(stats::rnorm(1000L), 200L, 5L)
  x <- stats::rbinom(200L, 1L, stats::plogis(z[, 1L]))
  fit <- seeded(.propensity_fit(x, z, cross = TRUE))
  error <- function(score) mean((score - z[, 1L])^2)
  expect_lt(error(fit$cross$score), error(fit$score))
  # the first fit is the one of the doubly robust tests
  alone <- .propensity_fit(x, z)
  expect_null(alone$cross)
  expect_identical(fit$score, alone$score)
})

test_that("a model without a second pass has one fit", {
  set.seed(7L)
  z <- matrix(stats::rnorm(120L))
  fit <- .propensity_fit(stats::rbinom(120L, 1L, 0.5), z, cross = TRUE)
  expect_identical(fit$cross$score, fit$score)
})

test_that("a single treated row leaves the fit `cross` finite", {
  set.seed(8L)
  z <- matrix(stats::rnorm(60L), 30L, 2L)
  for (seed in 1:3) {
    set.seed(seed)
    fit <- .propensity_fit(rep(1:0, c(1L, 29L)), z, cross = TRUE)
    expect_true(all(is.finite(fit$cross$score)))
  }
})

test_that("bd_hsic_test() takes score and groups from the fit `cross`", {
  d <- wave_data(9L, n = 150L)
  r <- suppressWarnings(
    bd_hsic_test(d$x, d$y, d$z, n_permutations = 19L, seed = 1L)
  )
  fit <- seeded(.propensity_fit(d$x, d$z, cross = TRUE))
  score <- function(fit) {
    fit_density_ratio(matrix(d$x + 0), matrix(fit$score), method = "logistic")
  }
  weights <- function(fit) {
    predict_density_ratio(score(fit), matrix(d$x + 0), matrix(fit$score), type = "weight")
  }
  expect_equal(r$weights, weights(fit$cross))
  expect_false(isTRUE(all.equal(r$weights, weights(fit))))
})
