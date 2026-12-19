# test-density-ratio-pstar.R -- the reference density p* = law of m + c (x - m)
# of Hu, Sejdinovic & Evans (2024, section 3.2.2). Oracles: the regression R^2
# from lm(), Proposition 3's c = sqrt(1 - 2 R^2), a Monte Carlo second moment,
# and the closed-form log weight of a Gaussian design.

gaussian_design <- function(n, rho) {
  z <- matrix(stats::rnorm(n * 2L), n, 2L)
  list(z = z, x = rho * z[, 1L] + sqrt(1 - rho^2) * stats::rnorm(n))
}

test_that("scalar x: c is sqrt(1 - 2 R^2) with R^2 from the regression of x on z", {
  set.seed(11L)
  d <- gaussian_design(1000L, 0.5)
  fit <- fit_density_ratio(d$x, d$z, seed = 1L)
  r2 <- summary(stats::lm(d$x ~ d$z))$r.squared
  expect_equal(fit$r2_x_given_z, r2, tolerance = 1e-10)
  expect_equal(fit$p_star_scale, sqrt(1 - 2 * r2), tolerance = 1e-10)
  expect_identical(fit$p_star_fallback, "none")
  expect_equal(fit$p_star_center, mean(d$x), tolerance = 1e-12,
               ignore_attr = TRUE)
})

test_that("c is 1 when R^2 >= 0.5 and when x is binary, with the reason recorded", {
  set.seed(12L)
  d <- gaussian_design(1000L, 0.75)
  fit <- fit_density_ratio(d$x, d$z, seed = 1L)
  expect_gt(fit$r2_x_given_z, 0.5)
  expect_identical(fit$p_star_scale, 1)
  expect_identical(fit$p_star_fallback, "r2_ge_half")

  x_binary <- stats::rbinom(1000L, 1L, stats::plogis(d$z[, 1L]))
  fit_b <- fit_density_ratio(x_binary, d$z, seed = 1L)
  expect_identical(fit_b$p_star_scale, 1)
  expect_identical(fit_b$p_star_fallback, "binary_x")
})

test_that("the tree backends keep the marginal reference", {
  skip_if_not_installed("ranger")
  set.seed(18L)
  d <- gaussian_design(300L, 0.5)
  fit <- fit_density_ratio(d$x, d$z, method = "ranger", seed = 1L)
  expect_identical(fit$p_star_scale, 1)
  expect_identical(fit$p_star_fallback, "tree_backend")
})

test_that("the closed-form second moment of the weights agrees with Monte Carlo", {
  s_xx <- matrix(c(1, 0.3, 0.3, 1), 2L)
  s_xz <- matrix(c(0.4, 0, 0.1, 0.3), 2L)
  s_zz <- diag(2L)
  sigma <- rbind(cbind(s_xx, s_xz), cbind(t(s_xz), s_zz))
  log_dnorm <- function(u, s) {
    -0.5 * rowSums((u %*% solve(s)) * u) - 0.5 * determinant(2 * pi * s)$modulus
  }
  set.seed(13L)
  n <- 400000L
  u <- matrix(stats::rnorm(4L * n), n, 4L) %*% chol(sigma)
  m <- s_xz %*% solve(s_zz)
  v <- s_xx - m %*% t(s_xz)
  w2 <- exp(2 * (log_dnorm(u[, 1:2], 0.7^2 * s_xx) -
                   log_dnorm(u[, 1:2] - u[, 3:4] %*% t(m), v)))
  closed <- .weight_second_moment(0.7, s_xx, s_xz, s_zz)
  expect_lt(abs(closed - mean(w2)), 4 * stats::sd(w2) / sqrt(n))
  # No c keeps the moment finite past R^2 = 0.5: rho^2 = 0.6, every c
  expect_true(all(is.infinite(vapply(
    c(0.05, 0.3, 0.6, 1), .weight_second_moment, numeric(1),
    s_xx = matrix(1), s_xz = matrix(sqrt(0.6)), s_zz = matrix(1)
  ))))
})

test_that("the one-dimensional search reproduces Proposition 3 for one column", {
  set.seed(14L)
  for (rho in c(0.3, 0.5, 0.65)) {
    d <- gaussian_design(2000L, rho)
    x <- matrix(d$x)
    r2 <- summary(stats::lm(d$x ~ d$z))$r.squared
    expect_equal(.p_star_scale_gaussian(x, d$z), sqrt(1 - 2 * r2),
                 tolerance = 1e-4)
  }
})

test_that("collinear confounders give the same c as their independent columns", {
  set.seed(15L)
  d <- gaussian_design(1000L, 0.4)
  x <- cbind(d$x, 0.3 * d$z[, 2L] + stats::rnorm(1000L))
  z_collinear <- cbind(d$z, d$z[, 1L] + d$z[, 2L])
  expect_equal(.p_star(x, z_collinear)$scale, .p_star(x, d$z)$scale,
               tolerance = 1e-6)
})

test_that("estimated log weights follow p*(x) / p(x | z), not p(x) / p(x | z)", {
  # Fails on kernR up to 0.13.0, whose reference density was the marginal.
  set.seed(16L)
  rho <- 0.6
  d <- gaussian_design(3000L, rho)
  train <- seq_len(2000L)
  test <- 2001:3000
  fit <- fit_density_ratio(d$x[train], d$z[train, ], seed = 1L)
  estimate <- predict_density_ratio(fit, d$x[test], d$z[test, ])
  scale <- fit$p_star_scale
  center <- fit$p_star_center[[1L]]
  log_cond <- stats::dnorm(d$x[test], rho * d$z[test, 1L], sqrt(1 - rho^2),
                           log = TRUE)
  log_star <- stats::dnorm(d$x[test], (1 - scale) * center, scale, log = TRUE)
  log_marg <- stats::dnorm(d$x[test], 0, 1, log = TRUE)
  error_star <- stats::sd(estimate - (log_star - log_cond))
  error_marg <- stats::sd(estimate - (log_marg - log_cond))
  expect_lt(scale, 0.8)
  expect_lt(error_star, 0.5 * error_marg)
})

test_that("bd_hsic_test() reports the reference density of its fit", {
  set.seed(17L)
  d <- gaussian_design(300L, 0.5)
  y <- d$z[, 1L] + stats::rnorm(300L)
  res <- bd_hsic_test(d$x, y, d$z, n_permutations = 19L, seed = 1L)
  expect_identical(res$p_star_scale, res$density_ratio_fit$p_star_scale)
  expect_identical(res$p_star_fallback, "none")
  expect_identical(res$r2_x_given_z, res$density_ratio_fit$r2_x_given_z)
})
