# The propensity model of bd_hsic_test(), dr_date_test() and dr_dett_test(), and
# the rules by which these tests give no verdict.

# Null data: x and y share g(z), and y has no effect of x. `slope` 0 leaves x
# to chance.
null_data <- function(seed, n, d = 2L, g = function(z) z[, 1L], slope = 1) {
  set.seed(seed)
  z <- matrix(stats::rnorm(n * d), n, d)
  shared <- g(z)
  list(
    z = z,
    x = stats::rbinom(n, 1L, stats::plogis(slope * shared)),
    y = shared + stats::rnorm(n)
  )
}

product <- function(z) z[, 1L] * z[, 2L]
wavy <- function(z) sin(4 * z[, 1L])

dr_tests <- list(dr_date_test = dr_date_test, dr_dett_test = dr_dett_test)

run_dr <- function(test, d, ...) {
  dr_tests[[test]](d$y, d$x, d$z, n_permutations = 99L, seed = 1L, ...)
}

# A result without a verdict carries its reason everywhere a user looks.
expect_no_verdict <- function(result, reason) {
  expect_identical(result$p_value, NA_real_)
  expect_length(result$null_distribution, 0L)
  expect_true(is.finite(result$statistic))
  expect_true(is.finite(result$ess))
  expect_identical(result$no_verdict, reason)
  expect_true(is_kernR_abstention(result))
  expect_output(print(result), "no verdict")
  expect_output(print(summary(result)), "no verdict")
  expect_identical(tidy(result)$no_verdict, reason)
  manifest <- as_orchestra_manifest(result)
  expect_true(manifest@summary$abstained)
  expect_true(nzchar(manifest@summary$abstain_reason))
  expect_true(verify_manifest(manifest)$ok)
}

# Terms of the model ----------------------------------------------------------

test_that("the lower limits of the penalties are 3, and 1 for pair surfaces", {
  expect_identical(
    .propensity_min_penalty,
    c(products = 3, squares = 3, curves = 3, pairs = 1)
  )
  set.seed(1L)
  crowded <- .propensity_form(matrix(stats::rnorm(500L), 100L), NULL)
  expect_identical(
    crowded$least[names(crowded$blocks)],
    .propensity_min_penalty[names(crowded$blocks)]
  )
  expect_true("pairs" %in% names(crowded$blocks))
  # room for all terms: the penalties are free
  roomy <- .propensity_form(matrix(stats::rnorm(1000L), 500L), NULL)
  expect_named(roomy$blocks, c("products", "squares", "pairs"))
  expect_null(roomy$least)
})

test_that("interactions need 0.75 (d + 1) (d + 2) rows", {
  set.seed(2L)
  for (d in c(2L, 5L, 10L)) {
    needed <- ceiling(0.75 * (d + 1) * (d + 2))
    z <- matrix(stats::rnorm(needed * d), needed, d)
    enough <- .propensity_form(z, NULL)
    fewer <- .propensity_form(z[-1L, ], NULL)
    expect_true(enough$interactions)
    expect_false(any(enough$smooth))
    expect_false(fewer$interactions)
    expect_equal(fewer$rows_needed, needed)
  }
})

test_that("the rows needed are stated when far fewer are there", {
  set.seed(13L)
  # 1.5 (1 + d + d + d (d - 1) / 2) rows, also with more confounders than rows
  for (d in c(24L, 60L)) {
    form <- .propensity_form(matrix(stats::rnorm(50L * d), 50L), NULL)
    expect_false(form$interactions)
    expect_equal(form$rows_needed, ceiling(0.75 * (d + 1) * (d + 2)))
  }
  # dummies of one factor have no products
  level <- rep(1:5, 10L)
  dummies <- outer(level, 2:5, "==") + 0
  expect_identical(.propensity_pair_count(dummies), 0L)
  expect_true(.propensity_form(dummies, NULL)$interactions)
})

test_that("the score follows an interaction and not only single effects", {
  for (n in c(80L, 300L)) {
    d <- null_data(3L, n, g = product, slope = 2)
    fit <- .propensity_fit(d$x, d$z)
    expect_gt(stats::cor(fit$score, product(d$z)), 0.7)
  }
})

test_that("rescaling a confounder does not change the score", {
  d <- null_data(4L, 150L, g = product)
  rescaled <- sweep(d$z, 2L, c(1000, 0.01), "*")
  expect_equal(
    .propensity_fit(d$x, rescaled)$score,
    .propensity_fit(d$x, d$z)$score,
    tolerance = 1e-5
  )
})

test_that("the check finds nothing when the model fits every value of z", {
  for (n in c(60L, 200L)) {
    for (seed in 1:5) {
      set.seed(seed)
      z <- matrix(stats::rbinom(n, 1L, 0.4))
      for (x in list(stats::rbinom(n, 1L, 0.5), z[, 1L] + stats::rnorm(n))) {
        res <- .propensity_groups(x, z, .propensity_fit(x, z))
        expect_identical(res$check_p_value, 1)
      }
    }
  }
})

# Level -----------------------------------------------------------------------

test_that("an interaction of the confounders is not taken for an effect", {
  skip_on_cran()
  p <- vapply(
    1:40,
    function(seed) {
      d <- null_data(seed, 150L, g = product, slope = 2)
      c(
        suppressWarnings(run_dr("dr_date_test", d))$p_value,
        suppressWarnings(
          bd_hsic_test(d$x, d$y, d$z, n_permutations = 99L, seed = 1L)
        )$p_value
      )
    },
    numeric(2L)
  )
  # 5% expected; 8 or more of 40 has probability 0.0007
  expect_lte(sum(p[1L, ] <= 0.05, na.rm = TRUE), 7L)
  expect_lte(sum(p[2L, ] <= 0.05, na.rm = TRUE), 7L)
  expect_gte(sum(!is.na(p)), 68L)
})

# No verdict ------------------------------------------------------------------

test_that("too few rows for the interactions give no verdict", {
  d <- null_data(5L, 60L, d = 10L)
  for (test in names(dr_tests)) {
    w <- expect_warning(
      r <- run_dr(test, d),
      class = "kernR_interactions_not_fitted"
    )
    expect_match(conditionMessage(w), "60 rows .* 10 confounders.* needs 99")
    expect_no_verdict(r, "interactions_not_fitted")
    expect_identical(r$propensity_check, "not_checked")
  }
  bd <- NULL
  expect_warning(
    bd <- bd_hsic_test(d$x, d$y, d$z, n_permutations = 99L, seed = 1L),
    class = "kernR_interactions_not_fitted"
  )
  expect_no_verdict(bd, "interactions_not_fitted")
})

test_that("a treatment that the confounders decide gives no verdict", {
  d <- null_data(6L, 200L, slope = 30)
  for (test in names(dr_tests)) {
    w <- expect_warning(r <- run_dr(test, d), class = "kernR_no_overlap")
    expect_match(conditionMessage(w), "assess_overlap(", fixed = TRUE)
    expect_no_verdict(r, "no_overlap")
  }
  bd <- NULL
  withCallingHandlers(
    expect_warning(
      bd <- bd_hsic_test(d$x, d$y, d$z, n_permutations = 99L, seed = 1L),
      class = "kernR_no_overlap"
    ),
    warning = function(w) invokeRestart("muffleWarning")
  )
  expect_no_verdict(bd, "no_overlap")
})

test_that("the limit on certain rows is 60 per cent", {
  fit <- list(interactions = TRUE, mean = rep(c(0.005, 0.5, 0.995), c(3, 4, 3)))
  expect_equal(.propensity_certain(fit), 0.6)
  expect_identical(.propensity_certain_max, 0.6)
})

test_that("a refused propensity model gives no verdict", {
  d <- null_data(7L, 90L, g = wavy, slope = 6)
  for (test in names(dr_tests)) {
    expect_warning(r <- run_dr(test, d), class = "kernR_propensity_refused")
    expect_no_verdict(r, "propensity_refused")
    expect_identical(r$propensity_check, "refused")
    expect_match(r$propensity_reason, "still depend on `covariates`")
  }
})

test_that("a low effective sample size gives no verdict", {
  d <- null_data(8L, 200L, slope = 3)
  for (test in names(dr_tests)) {
    w <- expect_warning(
      r <- run_dr(test, d, min_ess_fraction = 0.9),
      class = "kernR_low_ess"
    )
    expect_match(conditionMessage(w), "assess_overlap(", fixed = TRUE)
    expect_no_verdict(r, "low_ess")
    expect_true(r$ess_warning)

    expect_no_warning(r <- run_dr(test, d, min_ess_fraction = 0.001))
    expect_true(is.finite(r$p_value))
    expect_null(r$no_verdict)
    expect_false(is_kernR_abstention(r))
    expect_identical(tidy(r)$no_verdict, NA_character_)
  }
})

test_that("without permutations a doubly robust test checks nothing", {
  d <- null_data(9L, 200L, slope = 30)
  for (test in dr_tests) {
    expect_no_warning(
      r <- test(d$y, d$x, d$z, n_permutations = 0L, seed = 1L)
    )
    expect_true(is.finite(r$statistic))
    expect_null(r$no_verdict)
  }
})

# Arguments -------------------------------------------------------------------

test_that("ranger and xgboost are withdrawn from the doubly robust tests", {
  d <- null_data(10L, 100L)
  for (test in names(dr_tests)) {
    for (model in c("ranger", "xgboost")) {
      expect_error(
        run_dr(test, d, propensity_model = model),
        "logistic",
        class = "kernR_propensity_model_withdrawn"
      )
    }
    expect_error(run_dr(test, d, propensity_model = "other"), "logistic")
  }
})

test_that("n_bins is the largest number of permutation groups", {
  d <- null_data(11L, 200L)
  for (test in names(dr_tests)) {
    expect_identical(run_dr(test, d)$n_groups, 40L)
    expect_identical(run_dr(test, d, n_bins = 5L)$n_groups, 5L)
  }
})

test_that("the treatment is permuted inside the groups only", {
  set.seed(12L)
  groups <- rep(1:4, c(1L, 5L, 30L, 14L))[sample.int(50L)]
  v <- seq_len(50L)
  permuted <- .permute_within(v, groups)
  expect_identical(groups[permuted], groups)
  expect_setequal(permuted, v)
  expect_false(identical(permuted, v))
})

test_that("bd_hsic_test() gives its propensity model the clusters", {
  set.seed(13L)
  site <- rep(1:20, each = 15L)
  z <- matrix(stats::rnorm(600L), 300L, 2L)
  # the site decides most of x, and z nothing
  x <- 2 * stats::rnorm(20L)[site] + stats::rnorm(300L)
  y <- stats::rnorm(300L)
  result <- suppressWarnings(
    bd_hsic_test(x, y, z, cluster_id = site, n_permutations = 0L)
  )
  between <- summary(stats::lm(x ~ factor(site)))$r.squared
  expect_gt(between, 0.6)
  expect_equal(result$r2_x_given_z, between, tolerance = 0.05)
})

test_that("the statistic of bd_hsic_test() uses the fitted weights", {
  d <- null_data(14L, 200L)
  x <- 0.5 * d$z[, 1L] + stats::rnorm(200L)
  result <- bd_hsic_test(x, d$y, d$z, n_permutations = 0L, seed = 1L)
  # the folds of the repaired fit are the first random numbers of the test
  set.seed(1L)
  score <- .propensity_fit(x, d$z, cross = TRUE)$cross$score
  weights <- predict_density_ratio(
    result$density_ratio_fit,
    new_x = matrix(x),
    new_z = matrix(score),
    type = "weight"
  )
  gram_x <- kernel_matrix(matrix(x), kernel = result$kernel_x)
  gram_y <- kernel_matrix(matrix(d$y), kernel = result$kernel_y)
  expect_equal(result$weights, weights)
  expect_equal(result$statistic, weighted_hsic_stat(gram_x, gram_y, weights))
  unweighted <- weighted_hsic_stat(gram_x, gram_y)
  expect_gt(abs(result$statistic / unweighted - 1), 0.05)
})
