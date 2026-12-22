# conditional_hsic_test(): statistic, p-value grid, exactness, rejection,
# the no-variation stop, clusters, seed, binary x and the result object.

# RBF Gram matrix exp(-d^2 / (2 h^2)) from base R
rbf_gram <- function(a, h) {
  exp(-as.matrix(stats::dist(as.matrix(a)))^2 / (2 * h^2))
}

# Median heuristic: square root of the upper median of the positive squared
# distances
median_h <- function(a) {
  d2 <- as.matrix(stats::dist(as.matrix(a)))^2
  v <- sort(d2[upper.tri(d2)])
  v <- v[v > 0]
  sqrt(v[floor(length(v) / 2) + 1L])
}

# Biased HSIC as a trace, (1 / n^2) tr(K H L H)
hsic_trace <- function(K, L) {
  n <- nrow(K)
  H <- diag(n) - 1 / n
  sum(diag(K %*% H %*% L %*% H)) / n^2
}

# HSIC of two residuals, each with its median-heuristic RBF kernel
# HSIC of r_x with the pair (standardised z, r_y), each kernel with its own
# median-heuristic bandwidth
hsic_resid <- function(r_x, z, r_y) {
  u <- scale(z)
  L <- rbf_gram(u, median_h(u)) * rbf_gram(r_y, median_h(r_y))
  hsic_trace(rbf_gram(r_x, median_h(r_x)), L)
}

# Standardised z, every square and pairwise product
quad_terms <- function(z) {
  u <- scale(z)
  out <- u
  for (i in seq_len(ncol(u))) {
    for (j in i:ncol(u)) out <- cbind(out, u[, i] * u[, j])
  }
  out
}

# Counts of p on the grid k / (B + 1), k = 1..B + 1
grid_counts <- function(pv, B) tabulate(round(pv * (B + 1)), nbins = B + 1L)

muffle_glm <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("^glm\\.fit:", conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
}

test_that("statistic is HSIC of r_x with the pair (z, r_y)", {
  set.seed(601L)
  n <- 35L
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  x <- z[, 1L] + stats::rnorm(n)
  y <- cbind(z[, 2L]^2 + x + stats::rnorm(n), stats::rnorm(n))
  r_x <- stats::residuals(stats::lm(x ~ quad_terms(z)))
  r_y <- stats::residuals(stats::lm(y ~ quad_terms(z)))

  fixed <- conditional_hsic_test(
    x, y, z, n_permutations = 9L, seed = 1L,
    kernel_x = kernel_spec(bandwidth = 0.7),
    kernel_y = kernel_spec(bandwidth = 1.9),
    kernel_z = kernel_spec(bandwidth = 1.1)
  )
  L <- rbf_gram(scale(z), 1.1) * rbf_gram(r_y, 1.9)
  expected <- hsic_trace(rbf_gram(r_x, 0.7), L)
  expect_equal(fixed$statistic, expected, tolerance = 1e-10)

  draw_x <- function(z) z[, 1L] + stats::rnorm(n)
  for (model in list("gaussian", draw_x)) {
    res <- conditional_hsic_test(x, y, z, x_model = model, n_permutations = 9L,
                                 seed = 1L)
    expect_equal(res$statistic, hsic_resid(r_x, z, r_y), tolerance = 1e-10)
  }

  # Strata: x minus its stratum mean
  z_s <- cbind(rep(1:4, length.out = 48L), rep(c(0, 5), each = 24L))
  x_s <- z_s[, 1L] + stats::rnorm(48L)
  y_s <- z_s[, 2L] + stats::rnorm(48L)
  r_xs <- x_s - stats::ave(x_s, z_s[, 1L], z_s[, 2L])
  r_ys <- stats::residuals(stats::lm(y_s ~ quad_terms(z_s)))
  res <- conditional_hsic_test(x_s, y_s, z_s, x_model = "strata",
                               n_permutations = 9L)
  expect_equal(res$statistic, hsic_resid(r_xs, z_s, r_ys), tolerance = 1e-10)

  # Binary x: x minus its logistic fitted probability
  x_b <- as.numeric(z[, 1L] + stats::rnorm(n) > 0)
  fit_b <- stats::glm(x_b ~ quad_terms(z), family = stats::binomial())
  res <- conditional_hsic_test(x_b, y, z, n_permutations = 9L)
  expect_equal(res$statistic, hsic_resid(x_b - stats::fitted(fit_b), z, r_y),
               tolerance = 1e-8)
})

test_that("p-value is (1 + #{null >= statistic}) / (B + 1), on the grid", {
  set.seed(602L)
  n <- 50L
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  x <- z[, 1L] + stats::rnorm(n)
  y <- z[, 2L] + stats::rnorm(n)
  z_s <- matrix(rep(1:5, length.out = n))
  B <- 19L
  cases <- list(
    list(x, z, "gaussian"),
    list(as.numeric(x > 0), z, "gaussian"),
    list(z_s[, 1L] + stats::rnorm(n), z_s, "strata"),
    list(x, z, function(z) z[, 1L] + stats::rnorm(nrow(z)))
  )
  for (case in cases) {
    res <- conditional_hsic_test(case[[1L]], y, case[[2L]],
                                 x_model = case[[3L]], n_permutations = B,
                                 seed = 3L)
    n_exceed <- sum(res$null_distribution >= res$statistic)
    expect_identical(res$p_value, (1 + n_exceed) / (B + 1))
    expect_lt(abs(res$p_value * (B + 1) - round(res$p_value * (B + 1))), 1e-12)
    expect_gte(res$p_value, 1 / (B + 1))
    expect_length(res$null_distribution, B)
  }
})

test_that("exact under H0 with the true law of x given z", {
  skip_on_cran()
  # Strong confounding: R^2(x | z) = 0.64, y depends on z only. Each of the
  # 20 grid values of p has probability 1 / 20.
  B <- 19L
  one_rep <- function(r, make_law) {
    set.seed(61000L + r)
    n <- 40L
    z <- matrix(stats::rnorm(2L * n), n, 2L)
    x <- 0.8 * z[, 1L] + 0.6 * stats::rnorm(n)
    y <- z[, 1L]^2 + z[, 2L] + stats::rnorm(n)
    res <- conditional_hsic_test(x, y, z, x_model = make_law(x),
                                 n_permutations = B)
    res$p_value
  }
  true_law <- function(x) {
    function(z) 0.8 * z[, 1L] + 0.6 * stats::rnorm(nrow(z))
  }
  pv <- vapply(seq_len(400L), one_rep, numeric(1L), make_law = true_law)
  expect_gt(stats::chisq.test(grid_counts(pv, B))$p.value, 0.001)
  expect_lt(abs(mean(pv <= 0.05) - 0.05), 0.035)

  # The check fails on a broken null: copies equal to the data give p = 1
  data_law <- function(x) function(z) x
  pv_broken <- vapply(seq_len(100L), one_rep, numeric(1L), make_law = data_law)
  expect_lt(stats::chisq.test(grid_counts(pv_broken, B))$p.value, 0.001)
})

test_that("gaussian model is exact under H0 when x given z is normal", {
  skip_on_cran()
  # The null is tested here, not the model check, which refuses 5% of these
  local_mocked_bindings(.cond_model_check = function(...) {
    list(mean_p = 1, spread_p = 1, refused = FALSE)
  })
  # Coefficients and variance unknown, R^2(x | z) about 0.66
  B <- 19L
  pv <- vapply(seq_len(400L), function(r) {
    set.seed(64000L + r)
    n <- 40L
    z <- matrix(stats::rnorm(2L * n), n, 2L)
    x <- 0.8 * z[, 1L] + 0.3 * z[, 1L] * z[, 2L] + 0.6 * stats::rnorm(n)
    y <- sin(2 * z[, 1L]) + z[, 2L] + stats::rnorm(n)
    conditional_hsic_test(x, y, z, n_permutations = B)$p_value
  }, numeric(1L))
  expect_gt(stats::chisq.test(grid_counts(pv, B))$p.value, 0.001)
  expect_lt(abs(mean(pv <= 0.05) - 0.05), 0.035)
})

test_that("gaussian copies keep the fitted values and the residual norm", {
  set.seed(611L)
  n <- 50L
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  x <- z[, 1L] + stats::rnorm(n)
  fit <- stats::lm(x ~ quad_terms(z))
  design <- .cond_design(z, NULL)
  model <- .cond_gaussian_model(x, design, qr(design), NULL)
  x_new <- model$draw()
  fit_new <- stats::lm(x_new ~ quad_terms(z))
  expect_equal(unname(stats::fitted(fit_new)), unname(stats::fitted(fit)),
               tolerance = 1e-10)
  expect_equal(sum(stats::residuals(fit_new)^2), sum(stats::residuals(fit)^2),
               tolerance = 1e-10)
  expect_gt(max(abs(x_new - x)), 0.1)
})

test_that("gaussian model with clusters is exact under cluster confounding", {
  skip_on_cran()
  # The null is tested here, not the model check, which refuses 5% of these
  local_mocked_bindings(.cond_model_check = function(...) {
    list(mean_p = 1, spread_p = 1, refused = FALSE)
  })
  # A cluster effect shared by x and y. Given z and the cluster, y does not
  # depend on x.
  B <- 19L
  make_data <- function(r) {
    set.seed(65000L + r)
    cluster <- rep(seq_len(10L), each = 6L)
    effect <- stats::rnorm(10L)[cluster]
    z <- matrix(stats::rnorm(120L), 60L, 2L)
    list(cluster = cluster, z = z,
         x = effect + 0.8 * z[, 1L] + 0.6 * stats::rnorm(60L),
         y = effect + z[, 1L]^2 + z[, 2L] + stats::rnorm(60L))
  }
  pv <- vapply(seq_len(300L), function(r) {
    d <- make_data(r)
    conditional_hsic_test(d$x, d$y, d$z, cluster_id = d$cluster,
                          n_permutations = B)$p_value
  }, numeric(1L))
  expect_gt(stats::chisq.test(grid_counts(pv, B))$p.value, 0.001)
  expect_lt(abs(mean(pv <= 0.05) - 0.05), 0.035)

  pv_pooled <- vapply(seq_len(40L), function(r) {
    d <- make_data(r)
    conditional_hsic_test(d$x, d$y, d$z, n_permutations = B)$p_value
  }, numeric(1L))
  expect_gt(mean(pv_pooled <= 0.05), 0.3)
})

test_that("strata null is exact when z takes three values", {
  skip_on_cran()
  B <- 19L
  make_data <- function(r) {
    set.seed(62000L + r)
    n <- 60L
    z <- rep(c(0, 10, 20), each = n / 3L)
    list(z = matrix(z), x = z / 10 + stats::rnorm(n),
         y = (z / 10)^2 + stats::rnorm(n))
  }
  pv <- vapply(seq_len(300L), function(r) {
    d <- make_data(r)
    res <- conditional_hsic_test(d$x, d$y, d$z, x_model = "strata",
                                 n_permutations = B)
    expect_identical(res$n_strata, 3L)
    res$p_value
  }, numeric(1L))
  expect_gt(stats::chisq.test(grid_counts(pv, B))$p.value, 0.001)

  # x and y share z, so the unconditional test rejects
  pv_plain <- vapply(seq_len(40L), function(r) {
    d <- make_data(r)
    hsic_test(d$x, d$y, n_permutations = B)$p_value
  }, numeric(1L))
  expect_gt(mean(pv_plain <= 0.05), 0.5)
})

test_that("strata within clusters hold cluster confounding", {
  skip_on_cran()
  # A cluster effect shared by x and y, and z with two levels. Given z and
  # the cluster, y does not depend on x.
  B <- 19L
  make_data <- function(r) {
    set.seed(63000L + r)
    cluster <- rep(seq_len(10L), each = 6L)
    effect <- stats::rnorm(10L)[cluster]
    z <- rep(c(0, 1), length.out = length(cluster))
    list(cluster = cluster, z = matrix(z),
         x = effect + z + stats::rnorm(length(cluster)),
         y = effect + z + stats::rnorm(length(cluster)))
  }
  pv <- vapply(seq_len(300L), function(r) {
    d <- make_data(r)
    conditional_hsic_test(d$x, d$y, d$z, x_model = "strata",
                          cluster_id = d$cluster, n_permutations = B)$p_value
  }, numeric(1L))
  expect_gt(stats::chisq.test(grid_counts(pv, B))$p.value, 0.001)

  pv_pooled <- vapply(seq_len(40L), function(r) {
    d <- make_data(r)
    conditional_hsic_test(d$x, d$y, d$z, x_model = "strata",
                          n_permutations = B)$p_value
  }, numeric(1L))
  expect_gt(mean(pv_pooled <= 0.05), 0.3)
})

test_that("rejects when y depends on x within z", {
  set.seed(603L)
  n <- 150L
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  x <- z[, 1L] + stats::rnorm(n)
  y <- z[, 2L] + 0.8 * x + 0.5 * stats::rnorm(n)
  res <- conditional_hsic_test(x, y, z, n_permutations = 99L, seed = 4L)
  expect_equal(res$p_value, 0.01)

  z_s <- matrix(rep(1:5, length.out = n))
  x_s <- z_s[, 1L] + stats::rnorm(n)
  y_s <- z_s[, 1L] + 0.8 * x_s + 0.5 * stats::rnorm(n)
  res <- conditional_hsic_test(x_s, y_s, z_s, x_model = "strata",
                               n_permutations = 99L, seed = 4L)
  expect_equal(res$p_value, 0.01)

  # Effect whose sign turns around a circle of z values
  theta <- stats::runif(n, 0, 2 * pi)
  x_c <- 0.5 * cos(theta) + stats::rnorm(n)
  y_c <- cos(theta + x_c) + 0.5 * stats::rnorm(n)
  res <- conditional_hsic_test(x_c, y_c, cbind(cos(theta), sin(theta)),
                               n_permutations = 99L, seed = 5L)
  expect_equal(res$p_value, 0.01)
})

test_that("stops with kernR_no_within_z_variation when x is fixed by z", {
  set.seed(604L)
  n <- 80L
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  y <- z[, 2L] + stats::rnorm(n)

  expect_error(conditional_hsic_test(z[, 1L] + 0.5 * z[, 2L], y, z),
               class = "kernR_no_within_z_variation")
  expect_error(conditional_hsic_test(z[, 1L]^2, y, z),
               class = "kernR_no_within_z_variation")
  expect_error(muffle_glm(conditional_hsic_test(as.numeric(z[, 1L] > 0), y, z)),
               class = "kernR_no_within_z_variation")
  err <- tryCatch(conditional_hsic_test(z[, 1L] + 0.5 * z[, 2L], y, z),
                  kernR_no_within_z_variation = function(e) e)
  expect_match(conditionMessage(err), "not identifiable")
  expect_match(conditionMessage(err), "Randomised strips")

  # Strata: x constant within each level of a discrete z, and a continuous
  # z with no repeated values
  z_levels <- matrix(rep(c(0, 10, 20), length.out = n))
  expect_error(conditional_hsic_test(z_levels[, 1L] / 10, y, z_levels,
                                     x_model = "strata"),
               class = "kernR_no_within_z_variation")
  err <- tryCatch(conditional_hsic_test(stats::rnorm(n), y, z,
                                        x_model = "strata"),
                  kernR_no_within_z_variation = function(e) e)
  expect_s3_class(err, "kernR_no_within_z_variation")
  expect_match(conditionMessage(err), "repeated values")

  # Small real variation does not stop the test
  expect_no_error(conditional_hsic_test(
    z[, 1L] + 0.5 * z[, 2L] + 0.01 * stats::rnorm(n), y, z,
    n_permutations = 9L
  ))
  expect_no_error(conditional_hsic_test(
    z_levels[, 1L] / 10 + 0.01 * stats::rnorm(n), y, z_levels,
    x_model = "strata", n_permutations = 9L
  ))
  expect_no_error(conditional_hsic_test(
    as.numeric(z[, 1L] + stats::rnorm(n) > 0), y, z, n_permutations = 9L
  ))

  # Rows alone in their stratum are allowed
  z_part <- matrix(c(rep(1:5, each = 4L), stats::rnorm(n - 20L)))
  res <- conditional_hsic_test(z_part[, 1L] + stats::rnorm(n), y, z_part,
                               x_model = "strata", n_permutations = 9L)
  expect_identical(res$n_strata, 5L)
})

test_that("results are reproducible under seed", {
  set.seed(625L)
  n <- 60L
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  x <- z[, 1L] + stats::rnorm(n)
  y <- z[, 2L] + 0.3 * x + stats::rnorm(n)
  z_s <- matrix(rep(1:6, length.out = n))
  cases <- list(list(x, z, "gaussian"), list(as.numeric(x > 0), z, "gaussian"),
                list(z_s[, 1L] + stats::rnorm(n), z_s, "strata"),
                list(x, z, function(z) z[, 1L] + stats::rnorm(nrow(z))))
  for (case in cases) {
    first <- conditional_hsic_test(case[[1L]], y, case[[2L]],
                                   x_model = case[[3L]], n_permutations = 19L,
                                   seed = 11L)
    second <- conditional_hsic_test(case[[1L]], y, case[[2L]],
                                    x_model = case[[3L]], n_permutations = 19L,
                                    seed = 11L)
    expect_identical(first$null_distribution, second$null_distribution)
    expect_identical(first$p_value, second$p_value)
    expect_false(is.na(first$p_value))
    expect_identical(first$model_check_p_value, second$model_check_p_value)
  }
})

test_that("binary x: logistic model, draws on the two observed values", {
  set.seed(606L)
  n <- 120L
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  x <- ifelse(stats::runif(n) < stats::plogis(z[, 1L]), 5, 2)
  y <- z[, 2L] + 1.5 * (x == 5) + 0.5 * stats::rnorm(n)

  design <- .cond_design(z, NULL)
  model <- .cond_gaussian_model(x, design, qr(design), NULL)
  draws <- replicate(20L, model$draw())
  expect_setequal(unique(as.vector(draws)), c(2, 5))

  x01 <- as.numeric(x == 5)
  fit <- stats::glm(x01 ~ quad_terms(z), family = stats::binomial())
  r2_glm <- 1 - sum((x01 - stats::fitted(fit))^2) / sum((x01 - mean(x01))^2)
  res <- conditional_hsic_test(x, y, z, n_permutations = 99L, seed = 6L)
  expect_equal(res$r2_x_given_z, r2_glm, tolerance = 1e-8)
  expect_equal(res$p_value, 0.01)
})

test_that("r2_x_given_z is the R^2 of the fitted mean of x", {
  set.seed(607L)
  n <- 90L
  z <- matrix(stats::rnorm(3L * n), n, 3L)
  x <- z[, 1L] - z[, 2L] * z[, 3L] + stats::rnorm(n)
  y <- stats::rnorm(n)
  res <- conditional_hsic_test(x, y, z, n_permutations = 9L)
  r2_lm <- summary(stats::lm(x ~ quad_terms(z)))$r.squared
  expect_equal(res$r2_x_given_z, r2_lm, tolerance = 1e-10)

  z_s <- matrix(rep(1:6, length.out = n))
  x_s <- z_s[, 1L] + stats::rnorm(n)
  res <- conditional_hsic_test(x_s, y, z_s, x_model = "strata",
                               n_permutations = 9L)
  r2_strata <- summary(stats::lm(x_s ~ factor(z_s[, 1L])))$r.squared
  expect_equal(res$r2_x_given_z, r2_strata, tolerance = 1e-10)

  user <- conditional_hsic_test(x, y, z, n_permutations = 9L,
                                x_model = function(z) stats::rnorm(nrow(z)))
  expect_identical(user$r2_x_given_z, NA_real_)
})

test_that("clusters: strata stay in a cluster, gaussian has intercepts", {
  set.seed(608L)
  n <- 90L
  cluster <- rep(c("a", "b", "c"), each = 30L)
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  x <- 3 * (cluster == "b") + z[, 1L] + stats::rnorm(n)
  y <- stats::rnorm(n)

  z_s <- matrix(rep(1:5, length.out = n))
  strata <- .cond_strata_model(z_s[, 1L] + stats::rnorm(n), z_s,
                               factor(cluster))$strata
  expect_true(all(tapply(cluster, strata, function(v) length(unique(v)) == 1L)))
  expect_identical(length(unique(strata)), 15L)

  design <- .cond_design(z, factor(cluster))
  fit_lm <- stats::lm(x ~ quad_terms(z) + factor(cluster))
  expect_equal(qr.fitted(qr(design), x), unname(stats::fitted(fit_lm)),
               tolerance = 1e-10)

  # x is an exact function of z and the cluster
  x_fixed <- 3 * (cluster == "b") + z[, 1L]
  expect_error(conditional_hsic_test(x_fixed, y, z, cluster_id = cluster),
               class = "kernR_no_within_z_variation")
  # without the cluster the model of x is wrong and may be refused
  expect_no_error(suppressWarnings(
    conditional_hsic_test(x_fixed, y, z, n_permutations = 9L)
  ))
})

test_that("result object works with print() and tidy()", {
  set.seed(609L)
  n <- 40L
  z <- data.frame(a = stats::rnorm(n), b = stats::rnorm(n))
  x <- z$a + stats::rnorm(n)
  y <- stats::rnorm(n)
  res <- conditional_hsic_test(x, y, z, n_permutations = 19L, seed = 1L)
  expect_s3_class(res, "kernel_test_result")
  expect_identical(res$method, "conditional HSIC")
  expect_identical(res$x_model, "gaussian")
  expect_identical(res$n, n)
  expect_identical(res$n_permutations, 19L)
  expect_identical(res$n_strata, NA_integer_)
  expect_true(is.na(res$ess))
  expect_true(is.numeric(res$kernel_z$bandwidth))
  expect_true(is.call(res$call))
  expect_output(print(res), "conditional HSIC")
  tidied <- tidy(res)
  expect_identical(nrow(tidied), 1L)
  expect_identical(tidied$term, "conditional HSIC")
  expect_identical(tidied$p.value, res$p_value)

  z_s <- data.frame(a = rep(1:4, length.out = n))
  strata <- conditional_hsic_test(z_s$a + stats::rnorm(n), y, z_s,
                                  x_model = "strata", n_permutations = 19L)
  expect_identical(strata$x_model, "strata")
  expect_identical(strata$n_strata, 4L)

  # A function x_model receives z as supplied
  draw_x <- function(z) z$a + stats::rnorm(nrow(z))
  user <- conditional_hsic_test(x, y, z, x_model = draw_x, n_permutations = 19L)
  expect_identical(user$x_model, "user")
  expect_identical(user$n_strata, NA_integer_)
})

test_that("input errors are caught", {
  set.seed(610L)
  n <- 30L
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  x <- stats::rnorm(n)
  y <- stats::rnorm(n)
  expect_error(conditional_hsic_test(cbind(x, x), y, z),
               "single numeric column")
  expect_error(conditional_hsic_test(rep(1, n), y, z), "two distinct values")
  expect_error(conditional_hsic_test(x[-1L], y, z), "same number")
  expect_error(conditional_hsic_test(x, y, z, x_model = "bins"))
  expect_error(conditional_hsic_test(x, y, z, n_permutations = 0L),
               "n_permutations")
  expect_error(conditional_hsic_test(x, y, z, x_model = function(z) 1:3),
               "finite numeric values")
  expect_error(conditional_hsic_test(x, y, z, cluster_id = rep(1:3, 10L),
                                     x_model = function(z) z[, 1L]),
               "cluster_id")
  expect_error(conditional_hsic_test(x, y, z, cluster_id = rep(1, n)),
               "at least 2")
  z_wide <- matrix(stats::rnorm(4L * 8L), 8L, 4L)
  expect_error(conditional_hsic_test(stats::rnorm(8L), stats::rnorm(8L),
                                     z_wide),
               "terms for 8 rows")
})
