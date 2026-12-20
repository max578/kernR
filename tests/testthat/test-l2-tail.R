# Oracles: GPD samples of known shape; Gaussian weights, E[w^m] < Inf iff m < 1/k.

r_gpd <- function(n, k) {
  u <- stats::runif(n)
  ((1 - u)^(-k) - 1) / k
}

# p* = N(0, c^2): k = |rho| for c = 1, |rho| / (|rho| + sqrt(1 - rho^2)) at
# c = sqrt(1 - 2 rho^2)
gaussian_weights <- function(n, r2, scale) {
  rho <- sqrt(r2)
  z <- stats::rnorm(n)
  x <- rho * z + sqrt(1 - r2) * stats::rnorm(n)
  stats::dnorm(x, 0, scale) / stats::dnorm(x, rho * z, sqrt(1 - r2))
}

strong_design <- function(n, slope) {
  z <- matrix(stats::rnorm(n * 2L), n, 2L)
  list(x = slope * z[, 1L] + stats::rnorm(n), y = z[, 2L] + stats::rnorm(n),
       z = z)
}

# Run expr, keep every warning (muffled) for inspection.
collect_warnings <- function(expr) {
  caught <- list()
  value <- withCallingHandlers(expr, warning = function(w) {
    caught[[length(caught) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = caught)
}

test_that("the GPD fit recovers the shape of generalized Pareto samples", {
  set.seed(21L)
  for (k in c(-0.2, 0.2, 0.5, 0.8)) {
    k_hat <- replicate(50L, .gpd_shape(sort(r_gpd(1000L, k))))
    # the prior moves k-hat 10 / (n + 10) of the way to 0.5
    expected <- (1000 * k + 5) / 1010
    expect_lt(abs(mean(k_hat) - expected), 3 * stats::sd(k_hat) / sqrt(50))
  }
})

test_that("the tail of a whole GPD sample gives its shape", {
  # 2000 weights: tail of 135; exceedances of a GPD are GPD with the same k
  set.seed(22L)
  for (k in c(-0.2, 0.2, 0.5, 0.8)) {
    k_hat <- replicate(50L, .weight_tail_k(r_gpd(2000L, k)))
    expected <- (135 * k + 5) / 145
    expect_lt(abs(mean(k_hat) - expected), 3 * stats::sd(k_hat) / sqrt(50))
  }
})

test_that("k-hat of Gaussian weights is on the true k's side of 0.5", {
  set.seed(23L)
  median_k <- function(r2, scale) {
    stats::median(replicate(20L, .weight_tail_k(gaussian_weights(500L, r2,
                                                                   scale))))
  }
  # marginal reference: true k 0.32 at R^2 0.10, 0.77 at R^2 0.60
  expect_lt(median_k(0.10, 1), 0.5)
  expect_gt(median_k(0.60, 1), 0.5)
  # scaled reference c = sqrt(1 - 2 R^2): true k 0.25 at R^2 0.10
  expect_lt(median_k(0.10, sqrt(0.8)), 0.5)
})

test_that("r2_x_given_z on the result is within 0.05 of the population R^2", {
  set.seed(24L)
  r2_hat <- replicate(5L, {
    z <- matrix(stats::rnorm(4000L), 2000L, 2L)
    x <- sqrt(0.3) * z[, 1L] + sqrt(0.7) * stats::rnorm(2000L)
    y <- z[, 2L] + stats::rnorm(2000L)
    bd_hsic_test(x, y, z, n_permutations = 0L, seed = 1L)$r2_x_given_z
  })
  expect_lt(abs(stats::median(r2_hat) - 0.3), 0.05)
})

test_that("the upper R^2 bound misses the population R^2 about 5% of the time", {
  # R^2 from lm(), population 0.3, 250 training rows, 400 data sets: a 95%
  # bound misses 20 times on average, 8 to 34 in 99.9% of runs
  set.seed(26L)
  missed <- replicate(400L, {
    z <- matrix(stats::rnorm(500L), 250L, 2L)
    x <- sqrt(0.3) * z[, 1L] + sqrt(0.7) * stats::rnorm(250L)
    .r2_upper_bound(summary(stats::lm(x ~ z))$r.squared, 250L, 2L) < 0.3
  })
  expect_gte(sum(missed), 8L)
  expect_lte(sum(missed), 34L)
  expect_identical(.r2_upper_bound(0.2, 4L, 2L), 1)
})

test_that("strong confounding warns once, naming R^2 and the alternative", {
  set.seed(43L)
  d <- strong_design(400L, 2)
  run <- collect_warnings(bd_hsic_test(d$x, d$y, d$z, n_permutations = 19L,
                                       seed = 43L))
  heavy <- Filter(function(w) inherits(w, "kernR_weights_heavy_tail"),
                  run$warnings)
  expect_length(heavy, 1L)
  msg <- conditionMessage(heavy[[1L]])
  expect_match(msg, sprintf("R^2(x | z) on the training split is %.2f",
                            run$value$r2_x_given_z), fixed = TRUE)
  expect_match(msg, "conditional_hsic_test()", fixed = TRUE)
  expect_true(run$value$weight_tail_warning)
  expect_identical(run$value$p_star_fallback, "r2_ge_half")
  expect_true(is.numeric(run$value$weight_tail_k))
  expect_true(is_kernR_abstention(run$value))
})

test_that("weak confounding, 500 held-out rows: no heavy-tail warning", {
  set.seed(43L)
  d <- strong_design(1000L, 0.3)
  expect_no_warning(
    res <- bd_hsic_test(d$x, d$y, d$z, n_permutations = 19L, seed = 43L),
    class = "kernR_weights_heavy_tail"
  )
  expect_false(res$weight_tail_warning)
  expect_lt(res$weight_tail_k, 0.7)
  expect_false(is_kernR_abstention(res))
})

test_that("R^2 >= 0.5 warns even when k-hat is below the threshold", {
  local_mocked_bindings(.weight_tail_k = function(weights) 0.1)
  set.seed(43L)
  d <- strong_design(400L, 2)
  run <- collect_warnings(bd_hsic_test(d$x, d$y, d$z, n_permutations = 19L,
                                       seed = 43L))
  heavy <- Filter(function(w) inherits(w, "kernR_weights_heavy_tail"),
                  run$warnings)
  expect_length(heavy, 1L)
  expect_match(conditionMessage(heavy[[1L]]),
               "From 0.5 on, the weights have infinite variance", fixed = TRUE)
  expect_no_match(conditionMessage(heavy[[1L]]), "Pareto k-hat",
                  fixed = TRUE)
  expect_identical(run$value$weight_tail_k, 0.1)
  expect_true(run$value$weight_tail_warning)
})

test_that("k-hat above 0.7 warns and abstains without the R^2 triggers", {
  local_mocked_bindings(.weight_tail_k = function(weights) 0.95)
  set.seed(43L)
  d <- strong_design(400L, 0.3)
  expect_warning(
    res <- bd_hsic_test(d$x, d$y, d$z, n_permutations = 19L, seed = 43L),
    "Pareto k-hat 0.95, above 0.7). Heavy tails come from",
    fixed = TRUE, class = "kernR_weights_heavy_tail"
  )
  expect_identical(res$p_star_fallback, "none")
  expect_true(res$weight_tail_warning)
  expect_false(res$ess_warning)
  expect_true(is_kernR_abstention(res))
  expect_identical(as_orchestra_manifest(res)@summary$abstain_reason,
                   "heavy-tailed weights")
})

test_that("an upper R^2 bound at 0.5 warns when c < 1", {
  local_mocked_bindings(.r2_upper_bound = function(r2, n_train, n_z) 0.55)
  set.seed(43L)
  d <- strong_design(400L, 0.3)
  expect_warning(
    res <- bd_hsic_test(d$x, d$y, d$z, n_permutations = 19L, seed = 43L),
    "with upper 95% bound 0.55. From 0.5 on,",
    fixed = TRUE, class = "kernR_weights_heavy_tail"
  )
  expect_lt(res$p_star_scale, 1)
  expect_identical(res$p_star_fallback, "none")
  expect_true(res$weight_tail_warning)
})

test_that("with the marginal reference the R^2 bound is held against 0.25", {
  skip_if_not_installed("ranger")
  # x = sqrt(0.3) z1 + e: R^2 0.3, past the c = 1 boundary of 0.25
  set.seed(44L)
  z <- matrix(stats::rnorm(800L), 400L, 2L)
  x <- sqrt(0.3) * z[, 1L] + sqrt(0.7) * stats::rnorm(400L)
  y <- z[, 2L] + stats::rnorm(400L)
  expect_warning(
    res <- bd_hsic_test(x, y, z, density_ratio = "ranger",
                        n_permutations = 19L, seed = 44L),
    "From 0.25 on, weights with the marginal reference",
    fixed = TRUE, class = "kernR_weights_heavy_tail"
  )
  expect_identical(res$p_star_fallback, "tree_backend")
})

test_that("binary x is not held against an R^2 bound", {
  local_mocked_bindings(.weight_tail_k = function(weights) 0.1)
  set.seed(43L)
  z <- matrix(stats::rnorm(800L), 400L, 2L)
  x <- stats::rbinom(400L, 1L, stats::plogis(2 * z[, 1L]))
  y <- z[, 2L] + stats::rnorm(400L)
  expect_no_warning(
    res <- bd_hsic_test(x, y, z, n_permutations = 19L, seed = 43L),
    class = "kernR_weights_heavy_tail"
  )
  expect_identical(res$p_star_fallback, "binary_x")
  expect_gt(res$r2_x_given_z, 0.25)
  expect_false(res$weight_tail_warning)
})

test_that("weight_tail_k is NA below 26 weights or with tied top weights", {
  set.seed(25L)
  expect_true(is.na(.weight_tail_k(stats::rexp(25L))))
  expect_true(is.finite(.weight_tail_k(stats::rexp(26L))))
  expect_true(is.na(.weight_tail_k(c(rep(1, 30L), rep(2, 10L)))))

  z <- matrix(stats::rnorm(52L), 52L, 1L)
  x <- 0.3 * z[, 1L] + stats::rnorm(52L)
  y <- stats::rnorm(52L)
  res_25 <- bd_hsic_test(x[1:50], y[1:50], z[1:50, , drop = FALSE],
                         n_permutations = 19L, seed = 1L)
  expect_identical(res_25$n, 25L)
  expect_true(is.na(res_25$weight_tail_k))
  # an NA k-hat does not raise the flag; only the R^2 bound can here
  expect_identical(
    res_25$weight_tail_warning,
    .r2_upper_bound(res_25$r2_x_given_z, 25L, 1L) >= 0.5
  )
  run_26 <- collect_warnings(bd_hsic_test(x, y, z, n_permutations = 19L,
                                          seed = 1L))
  res_26 <- run_26$value
  expect_identical(res_26$n, 26L)
  expect_true(is.finite(res_26$weight_tail_k))
  expect_identical(
    sum(vapply(run_26$warnings, inherits, logical(1),
               what = "kernR_weights_heavy_tail")),
    as.integer(res_26$weight_tail_warning)
  )
})

test_that("weight_tail_k is Inf when the tail piles up at its cutoff, and warns", {
  # S = 100, tail of 20 above the 80th weight; 6 tail weights tied with it,
  # then 14 weights rising to one that carries most of the mass
  w <- c(seq(0.01, 0.5, length.out = 79L), rep(0.6, 7L),
         0.6 * 2^seq_len(13L), 1e5)
  expect_identical(.weight_tail_k(w), Inf)
  expect_true(is.na(.weight_tail_k(c(seq(0.01, 0.5, length.out = 79L),
                                     rep(0.6, 21L)))))

  local_mocked_bindings(.weight_tail_k = function(weights) Inf)
  set.seed(43L)
  d <- strong_design(400L, 0.3)
  expect_warning(
    res <- bd_hsic_test(d$x, d$y, d$z, n_permutations = 19L, seed = 43L),
    "Pareto k-hat Inf, above 0.7",
    fixed = TRUE, class = "kernR_weights_heavy_tail"
  )
  expect_true(res$weight_tail_warning)
  expect_true(is_kernR_abstention(res))
})

test_that("print() shows k-hat in one line", {
  set.seed(43L)
  d <- strong_design(200L, 0.3)
  res <- bd_hsic_test(d$x, d$y, d$z, n_permutations = 19L, seed = 1L)
  expect_output(print(res), sprintf("Tail k:    %.3f \\(threshold 0.7\\)",
                                    res$weight_tail_k))
})
