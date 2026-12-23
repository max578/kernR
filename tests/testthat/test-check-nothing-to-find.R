# Model checks whose statistic is 0 by construction: z takes few values and the
# residuals sum to 0 at each of them. The p-value is then 1, not a comparison of
# rounding errors.

few_valued_z <- list(
  two = function(n) matrix(rep(0:1, length.out = n)),
  three = function(n) matrix(rep(0:2, length.out = n)),
  two_by_two = function(n) {
    cbind(rep(0:1, length.out = n), rep(c(0, 0, 1, 1), length.out = n))
  }
)

test_that("the mean check has p = 1 when the model is saturated in z", {
  n <- 120L
  for (make_z in few_valued_z) {
    z <- make_z(n)
    for (seed in 1:10) {
      set.seed(seed)
      for (x in list(z[, 1L] + stats::rnorm(n),
                     stats::rbinom(n, 1L, stats::plogis(z[, 1L] - 0.5)))) {
        design <- .cond_design(z, NULL)
        model <- .cond_gaussian_model(x, design, qr(design), NULL)
        check <- .cond_model_check(x, .cond_standardise(z), model,
                                   n_copies = 39L)
        expect_identical(check$mean_p, 1)
      }
    }
  }
})

test_that("a missed mean is still found with a third value of z", {
  # Linear in z by hand, so the model is wrong at each value of z.
  set.seed(1L)
  n <- 300L
  z <- matrix(rep(0:2, length.out = n))
  x <- 3 * (z[, 1L] == 1) + stats::rnorm(n)
  design <- cbind(1, z)
  model <- .cond_gaussian_model(x, design, qr(design), NULL)
  check <- .cond_model_check(x, .cond_standardise(z), model, n_copies = 39L)
  expect_identical(check$mean_p, 1 / 40)
})

test_that("the spread check has p = 1 when each group has one value of z", {
  n <- 120L
  for (make_z in few_valued_z) {
    z <- make_z(n)
    groups <- as.integer(interaction(as.data.frame(z), drop = TRUE))
    for (seed in 1:10) {
      set.seed(seed)
      residual <- stats::rnorm(n) * (1 + z[, 1L])
      expect_identical(
        .propensity_spread_check(residual, .standardise(z), groups,
                                 n_draws = 39L),
        1
      )
    }
  }
})

test_that("a form is set to 0 only when rounding is all there is", {
  z <- rep(0:1, each = 3L)
  gram <- outer(z, z, function(a, b) exp(-(a - b)^2))
  zero <- c(0.1, 0.2, -0.1 - 0.2, 1.1, -0.4, 0.4 - 1.1)
  small <- zero + c(1e-3, 0, 0, 0, 0, 0)
  expect_identical(.quadratic_forms(gram, cbind(zero, 0)), c(0, 0),
                   ignore_attr = TRUE)
  # The sum is 1e-3 in the first group, 0 in the second.
  expect_equal(.quadratic_forms(gram, cbind(small)), 1e-6,
               tolerance = 1e-8, ignore_attr = TRUE)
})
