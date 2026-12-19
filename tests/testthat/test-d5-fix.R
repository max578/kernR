# Total-effect test of hsic_sensitivity(): statistic, permutation null of
# column j, design argument, and the warning on dependent inputs.

# RBF Gram matrix with the median heuristic, from the documented definitions:
# k(x, x') = exp(-|x - x'|^2 / (2 h^2)), h^2 = upper median of the positive
# squared distances.
rbf_gram_oracle <- function(x) {
  d2 <- as.matrix(stats::dist(as.matrix(x)))^2
  v <- d2[upper.tri(d2)]
  v <- sort(v[v > 0])
  exp(-d2 / (2 * v[floor(length(v) / 2) + 1L]))
}

# Biased HSIC, (1 / n^2) tr(H K H L)
hsic_oracle <- function(K, L) {
  n <- nrow(K)
  H <- diag(n) - 1 / n
  sum((H %*% K %*% H) * (H %*% L %*% H)) / n^2
}

total_p <- function(theta, y, design = "independent", B = 19L, seed = 1L,
                    ...) {
  hsic_sensitivity(theta, y, total_order = TRUE, p_value = FALSE,
                   total_order_test = "cond_perm", design = design,
                   n_permutations = B, seed = seed, ...)
}

# Monte Carlo loops: the dependent-inputs warning is expected in some draws
muffle_dependent <- function(expr) {
  withCallingHandlers(expr, kernR_sensitivity_dependent_inputs = function(w) {
    invokeRestart("muffleWarning")
  })
}

test_that("total-effect p-value of X1 changes when X1 is replaced by noise", {
  set.seed(501L)
  n <- 100L
  theta <- matrix(stats::rnorm(4L * n), n, 4L)
  y <- theta[, 1L] + theta[, 2L] + 0.5 * stats::rnorm(n)
  theta_noise <- theta
  theta_noise[, 1L] <- stats::rnorm(n)
  p_active <- total_p(theta, y, B = 99L, seed = 7L)$p_value_total_order[1L, 1L]
  p_noise <- total_p(theta_noise, y, B = 99L, seed = 7L)$p_value_total_order[1L, 1L]
  expect_equal(p_active, 0.01)
  expect_gt(p_noise, 0.05)
})

test_that("test statistic is HSIC of X_j with the product kernel of (X_{~j}, Y)", {
  set.seed(502L)
  n <- 40L
  theta <- matrix(stats::runif(3L * n), n, 3L)
  y <- cbind(theta[, 1L] * theta[, 2L] + stats::rnorm(n, sd = 0.1),
             stats::rnorm(n))
  fit <- total_p(theta, y)
  expected <- matrix(NA_real_, 3L, 2L)
  for (j in 1:3) {
    for (k in 1:2) {
      L <- rbf_gram_oracle(theta[, -j]) * rbf_gram_oracle(y[, k])
      expected[j, k] <- hsic_oracle(rbf_gram_oracle(theta[, j]), L)
    }
  }
  expect_equal(unname(fit$statistic_total_order_test), expected,
               tolerance = 1e-10)
})

test_that("p-values lie on the grid k / (B + 1), k >= 1", {
  set.seed(503L)
  n <- 50L
  theta <- matrix(stats::rnorm(3L * n), n, 3L)
  y <- stats::rnorm(n)
  for (design in c("independent", "dependent")) {
    pv <- total_p(theta, y, design = design, B = 19L)$p_value_total_order
    expect_true(all(abs(pv * 20 - round(pv * 20)) < 1e-12))
    expect_true(all(pv >= 1 / 20 & pv <= 1))
  }
})

test_that("independent design: p of an inert input is uniform on the grid", {
  skip_on_cran()
  # Exact null: each of the 20 values k / 20 has probability 1 / 20.
  pv <- vapply(seq_len(400L), function(r) {
    set.seed(10000L + r)
    n <- 30L
    theta <- matrix(stats::runif(2L * n), n, 2L)
    y <- sin(2 * pi * theta[, 2L]) + 0.3 * stats::rnorm(n)
    muffle_dependent(total_p(theta, y, B = 19L, seed = r))$p_value_total_order[1L, 1L]
  }, numeric(1L))
  counts <- tabulate(round(pv * 20), nbins = 20L)
  expect_gt(stats::chisq.test(counts)$p.value, 0.001)
  expect_lt(abs(mean(pv <= 0.05) - 0.05), 0.035)
})

test_that("dependent design is exact when X_{~j} is constant within bins", {
  skip_on_cran()
  # X2 takes three well-separated values, so k-means with three bins
  # recovers them; X1 depends on X2 but Y does not depend on X1.
  one_rep <- function(r, design) {
    set.seed(20000L + r)
    n <- 60L
    x2 <- rep(c(0, 10, 20), each = n / 3L)
    x1 <- x2 / 10 + stats::rnorm(n)
    theta <- cbind(x1, x2)
    y <- sin(x2) + stats::rnorm(n)
    muffle_dependent(total_p(theta, y, design = design, B = 19L, seed = r,
                             n_clusters_cp = 3L)$p_value_total_order[1L, 1L])
  }
  p_dep <- vapply(seq_len(300L), one_rep, numeric(1L), design = "dependent")
  p_ind <- vapply(seq_len(50L), one_rep, numeric(1L), design = "independent")
  counts <- tabulate(round(p_dep * 20), nbins = 20L)
  expect_gt(stats::chisq.test(counts)$p.value, 0.001)
  # the plain permutation ignores the X1-X2 dependence and rejects
  expect_gt(mean(p_ind <= 0.05), 0.5)
})

test_that("independent design warns on rank-correlated inputs", {
  set.seed(504L)
  n <- 100L
  z <- stats::rnorm(n)
  theta <- cbind(a = z + 0.5 * stats::rnorm(n), b = z + 0.5 * stats::rnorm(n),
                 c = stats::rnorm(n))
  y <- theta[, "a"] + stats::rnorm(n)
  expect_warning(total_p(theta, y), class = "kernR_sensitivity_dependent_inputs")
  expect_no_warning(total_p(theta, y, design = "dependent"))
})

test_that("dependence limit gives about 5% false warnings under independence", {
  # Family level 5% over the p (p - 1) / 2 pairs; the normal approximation
  # is slightly conservative against the exact law of Spearman's rho.
  set.seed(505L)
  for (n in c(100L, 400L)) {
    limit <- .sens_dependence_threshold(n, 4L)
    hits <- vapply(seq_len(2000L), function(r) {
      rho <- abs(stats::cor(matrix(stats::rnorm(4L * n), n, 4L),
                            method = "spearman"))
      max(rho[upper.tri(rho)]) > limit
    }, logical(1L))
    expect_gt(mean(hits), 0.025)
    expect_lt(mean(hits), 0.065)
  }
})

test_that("result labels the design and its null", {
  set.seed(506L)
  n <- 40L
  theta <- matrix(stats::rnorm(2L * n), n, 2L)
  y <- theta[, 1L] + stats::rnorm(n)
  ind <- total_p(theta, y)
  dep <- total_p(theta, y, design = "dependent")
  expect_identical(ind$design, "independent")
  expect_identical(ind$total_order_null, "exact")
  expect_identical(dep$design, "dependent")
  expect_identical(dep$total_order_null, "approximate")
  none <- hsic_sensitivity(theta, y, total_order = TRUE, p_value = FALSE)
  expect_null(none$design)
  expect_null(none$total_order_null)
  expect_null(none$statistic_total_order_test)
  expect_error(total_p(theta, y, design = "paired"), "should be one of")
})

test_that("total-effect p-values are reproducible under seed", {
  set.seed(507L)
  n <- 50L
  theta <- matrix(stats::rnorm(3L * n), n, 3L)
  y <- theta[, 1L] * theta[, 2L] + stats::rnorm(n)
  for (design in c("independent", "dependent")) {
    expect_identical(
      total_p(theta, y, design = design, seed = 9L)$p_value_total_order,
      total_p(theta, y, design = design, seed = 9L)$p_value_total_order
    )
  }
})
