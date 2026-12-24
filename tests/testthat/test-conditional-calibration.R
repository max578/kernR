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
  expect_identical(res$reject, NA)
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

# Estimation correction (gradient, vcov) ---------------------------------------

test_that("the kernel derivatives match finite differences of the centred kernel", {
  set.seed(41)
  u <- stats::runif(6L)
  step <- 1e-5
  der <- .cct_g_derivatives(u, "pit")
  g_at <- function(uu, vv) .cct_centred_uniform_gram(c(uu, vv), .cct_h_u)[1L, 2L]
  for (i in 1:3) for (j in 4:6) {
    g01_fd <- (g_at(u[i], u[j] + step) - g_at(u[i], u[j] - step)) / (2 * step)
    g11_fd <- (g_at(u[i] + step, u[j] + step) - g_at(u[i] + step, u[j] - step) -
      g_at(u[i] - step, u[j] + step) + g_at(u[i] - step, u[j] - step)) / (4 * step^2)
    expect_equal(der$g01[i, j], g01_fd, tolerance = 1e-7)
    expect_equal(der$g11[i, j], g11_fd, tolerance = 1e-4)
  }
})

test_that("the R multipliers reproduce the C++ wild bootstrap stream", {
  set.seed(42)
  n <- 40L
  h_mat <- .cct_centred_uniform_gram(stats::runif(n), .cct_h_u)
  set.seed(7)
  ref <- as.numeric(ksd_wild_bootstrap_cpp(h_mat, 25L))
  set.seed(7)
  eps <- .cct_multipliers(n, 25L)
  zero <- matrix(0, n, 2L)
  got <- .cct_boot_corrected(h_mat, h_mat, h_mat, zero, eps, matrix(0, 25L, 2L))
  expect_equal(got$null_distribution, ref, tolerance = 1e-12)
})

test_that("the corrected null equals its double-loop definition", {
  set.seed(43)
  n <- 12L
  p <- 2L
  u <- stats::runif(n)
  k_mat <- exp(-outer(stats::rnorm(n), stats::rnorm(n), "-")^2)
  k_mat <- (k_mat + t(k_mat)) / 2
  d_mat <- matrix(stats::rnorm(n * p), n, p)
  der <- .cct_g_derivatives(u, "pit")
  g_mat <- .cct_centred_uniform_gram(u, .cct_h_u)
  eps <- .cct_multipliers(n, 3L)
  zeta <- matrix(stats::rnorm(3L * p), 3L, p)
  got <- .cct_boot_corrected(k_mat * g_mat, k_mat * der$g01, k_mat * der$g11,
                             d_mat, eps, zeta)
  for (b in 1:3) {
    a <- as.numeric(d_mat %*% zeta[b, ])
    total <- 0
    for (i in seq_len(n)) for (j in seq_len(n)) if (i != j) {
      total <- total + k_mat[i, j] * (eps[i, b] * eps[j, b] * g_mat[i, j] +
        2 * eps[i, b] * der$g01[i, j] * a[j] + der$g11[i, j] * a[i] * a[j])
    }
    expect_equal(got$null_distribution[b], total / (n * (n - 1)), tolerance = 1e-12)
  }
})

test_that("a zero vcov leaves the result as without correction", {
  set.seed(44)
  n <- 120L
  covs <- stats::rnorm(n)
  u <- stats::runif(n)
  grad <- cbind(stats::rnorm(n), stats::rnorm(n))
  plain <- conditional_calibration_test(u, NULL, covs, type = "pit",
                                        n_boot = 99L, seed = 3L)
  zero <- conditional_calibration_test(u, NULL, covs, type = "pit", n_boot = 99L,
                                       seed = 3L, gradient = grad,
                                       vcov = matrix(0, 2L, 2L))
  expect_false(plain$estimation_corrected)
  expect_true(zero$estimation_corrected)
  expect_identical(zero$p_value, plain$p_value)
  expect_identical(zero$null_distribution, plain$null_distribution)
  expect_identical(zero$marginal, plain$marginal)
})

test_that("the correction responds to vcov and to the alignment of gradient rows", {
  set.seed(45)
  n <- 150L
  x1 <- stats::rnorm(n)
  y <- stats::rbinom(n, 1L, stats::plogis(0.3 + x1))
  p_hat <- stats::plogis(0.3 + x1)
  grad <- p_hat * (1 - p_hat) * cbind(1, x1)
  v <- diag(c(0.02, 0.02))
  run <- function(gr, vc) {
    conditional_calibration_test(p_hat, y, x1, type = "binary", n_boot = 200L,
                                 seed = 5L, gradient = gr, vcov = vc)
  }
  base <- run(grad, v)
  big <- run(grad, 10 * v)
  expect_gt(mean(big$null_distribution), mean(base$null_distribution))
  expect_gt(stats::sd(big$null_distribution), stats::sd(base$null_distribution))
  perm <- run(grad[sample.int(n), ], v)
  expect_false(isTRUE(all.equal(perm$null_distribution, base$null_distribution)))
  expect_identical(base$statistic, perm$statistic)
  expect_output(print(base), "corrected for estimated parameters")
  # a whole-gradient sign flip maps zeta to -zeta and is harmless by design
  covs_null <- conditional_calibration_test(p_hat, y, NULL, type = "binary",
                                            n_boot = 50L, seed = 5L,
                                            gradient = grad[, 1L], vcov = 0.02)
  expect_null(covs_null$marginal)
  expect_length(covs_null$null_distribution, 50L)
})

test_that("the estimation correction refuses inputs outside its scope", {
  set.seed(46)
  n <- 30L
  covs <- stats::rnorm(n)
  u <- stats::runif(n)
  g <- matrix(stats::rnorm(n * 2L), n, 2L)
  v <- diag(2L)
  expect_error(conditional_calibration_test(u, NULL, covs, type = "pit",
                                            gradient = g), "or neither")
  expect_error(conditional_calibration_test(u, NULL, covs, type = "pit",
                                            vcov = v), "or neither")
  expect_error(conditional_calibration_test(matrix(stats::rnorm(n * 5L), n), u,
                                            covs, type = "draws",
                                            gradient = g, vcov = v),
               "type = \"pit\"")
  expect_error(conditional_calibration_test(cbind(u, stats::runif(n)), NULL,
                                            covs, type = "pit",
                                            gradient = g, vcov = v), "one column")
  expect_error(conditional_calibration_test(u, NULL, covs, type = "pit",
                                            gradient = g[-1L, ], vcov = v), "rows")
  expect_error(conditional_calibration_test(u, NULL, covs, type = "pit",
                                            gradient = g, vcov = diag(3L)),
               "2 x 2")
  expect_error(conditional_calibration_test(u, NULL, covs, type = "pit",
                                            gradient = g,
                                            vcov = matrix(c(1, 0.5, 0, 1), 2L)),
               "symmetric")
  expect_error(conditional_calibration_test(u, NULL, covs, type = "pit",
                                            gradient = g, vcov = diag(c(1, -1))),
               "positive definite")
  expect_error(conditional_calibration_test(u, NULL, covs, type = "pit",
                                            gradient = g + NA, vcov = v), "finite")
  # rounding asymmetry, as from solve(), is accepted
  v_round <- solve(crossprod(matrix(stats::rnorm(400L), 200L, 2L)))
  v_round[1L, 2L] <- v_round[1L, 2L] * (1 + 1e-13)
  expect_s3_class(conditional_calibration_test(u, NULL, covs, type = "pit",
                                               n_boot = 9L, gradient = g,
                                               vcov = v_round),
                  "conditional_calibration_test")
})

# Random number streams -------------------------------------------------------

test_that("type draws holds its level with the seed of the data", {
  p <- vapply(
    seq_len(100L),
    function(i) {
      set.seed(i)
      y <- stats::rpois(200L, 3)
      draws <- matrix(stats::rpois(200L * 50L, 3), nrow = 200L)
      conditional_calibration_test(
        draws,
        y,
        NULL,
        type = "draws",
        n_boot = 99L,
        seed = i
      )$p_value
    },
    numeric(1L)
  )
  # 5% expected; 15 or more of 100 has probability 0.0001
  expect_lte(sum(p <= 0.05), 14L)
})

test_that("type draws without a seed follows the caller's stream", {
  set.seed(47L)
  y <- stats::rpois(60L, 3)
  draws <- matrix(stats::rpois(60L * 20L, 3), nrow = 60L)
  pit_at <- function(s) {
    set.seed(s)
    conditional_calibration_test(
      draws,
      y,
      NULL,
      type = "draws",
      n_boot = 19L
    )$pit
  }
  expect_identical(pit_at(1L), pit_at(1L))
  expect_false(identical(pit_at(1L), pit_at(2L)))
})
