# With two binary variables a permutation changes the statistic only through one
# cell count, so the exact permutation p-value is a hypergeometric tail. That
# value comes from phyper(), not from the package.
exact_p_binary <- function(n1, n, k, observed) {
  support <- max(0, k - (n - n1)):min(n1, k)
  expected <- n1 * k / n
  extreme <- abs(support - expected) >= abs(observed - expected) - 1e-9
  sum(stats::dhyper(support[extreme], n1, n - n1, k))
}

# Four Monte Carlo standard errors of a p-value from `b` permutations
mc_band <- function(p, b) 4 * sqrt(p * (1 - p) / b) + 1 / b

test_that("hsic_test() counts tied permutations on binary data", {
  x <- rep(c(0, 1), each = 15L)
  y <- c(rep(c(1, 0), c(5L, 10L)), rep(c(1, 0), c(10L, 5L)))
  exact <- exact_p_binary(15, 30, 15, 10)
  fit <- hsic_test(x, y, n_permutations = 4000L, seed = 1L)
  expect_lt(abs(fit$p_value - exact), mc_band(exact, 4000))
})

test_that("mmd_test() counts tied permutations on binary data", {
  x <- rep(c(1, 0), c(19L, 11L))
  y <- rep(c(1, 0), c(11L, 19L))
  exact <- exact_p_binary(30, 60, 30, 19)
  fit <- mmd_test(x, y, n_permutations = 4000L, seed = 1L)
  expect_lt(abs(fit$p_value - exact), mc_band(exact, 4000))
})

test_that("the count is unchanged when no permutation ties", {
  set.seed(1)
  x <- stats::rnorm(60L)
  y <- stats::rnorm(60L)
  fit <- hsic_test(x, y, n_permutations = 200L, seed = 1L)
  expect_identical(
    fit$p_value,
    (1 + sum(fit$null_distribution >= fit$statistic)) / 201
  )
})

test_that(".permutation_p_value() treats rounding as a tie and nothing wider", {
  observed <- 0.1 + 0.2
  expect_identical(.permutation_p_value(c(0.3, 0.2), observed), 2 / 3)
  expect_identical(.permutation_p_value(c(-0.3, -0.4), -observed), 2 / 3)
  expect_identical(.permutation_p_value(0.3 * (1 - 1e-6), 0.3), 1 / 2)
})

test_that(".permutation_p_value() keeps ties of a statistic that is 0", {
  expect_identical(.permutation_p_value(c(0, -1e-16, 0.2, -0.1), 6e-16), 4 / 5)
  expect_identical(.permutation_p_value(c(-1e-6, 0.2), 6e-16), 2 / 3)
})

test_that("mmd_test() counts ties of a statistic that is 0", {
  # With 8 ones of 20 against 5 of 20 the unbiased statistic is exactly 0
  x <- rep(c(1, 0), c(8L, 12L))
  y <- rep(c(1, 0), c(5L, 15L))
  exact <- exact_p_binary(20, 40, 13, 8)
  fit <- mmd_test(x, y, n_permutations = 4000L, seed = 1L)
  expect_lt(abs(fit$statistic), 1e-12)
  expect_lt(abs(fit$p_value - exact), mc_band(exact, 4000))
})
