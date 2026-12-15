# Fast checks of rosenblatt_pit() and of conditional_calibration_test() on a
# matrix of transform values. The size and power grid lives outside the
# package.

cor2 <- function(r) matrix(c(1, r, r, 1), 2L)
law_2 <- list(
  weights = c(0.6, 0.4),
  means = rbind(c(-1.5, -1), c(1.5, 1)),
  covs = array(c(cor2(0.6), cor2(-0.3)), c(2L, 2L, 2L))
)
law_3 <- list(
  weights = c(0.9, 0.05, 0.05),
  means = rbind(c(0, 0, 0), c(3, 3, 0), c(-3, 0, 3)),
  covs = array(
    c(1, 0.5, 0.3, 0.5, 1, 0.4, 0.3, 0.4, 1,
      1, -0.4, 0, -0.4, 1, 0.3, 0, 0.3, 1,
      1, 0.2, -0.3, 0.2, 1, 0, -0.3, 0, 1),
    c(3L, 3L, 3L)
  )
)
draw_law <- function(n, law) {
  d <- ncol(law$means)
  z <- sample.int(length(law$weights), n, replace = TRUE, prob = law$weights)
  t(vapply(z, function(k) {
    law$means[k, ] + as.numeric(stats::rnorm(d) %*% chol(law$covs[, , k]))
  }, numeric(d)))
}
bare <- function(u) matrix(as.numeric(u), nrow(u))

# The transform against independent references ---------------------------------

test_that("one component is whitening by the inverse Cholesky factor", {
  set.seed(41)
  s <- matrix(c(1, 1, -0.15, 1, 4, 0.2, -0.15, 0.2, 0.25), 3L)
  mu <- c(1, -2, 0.3)
  y <- matrix(stats::rnorm(60L), 20L) %*% chol(s) + rep(mu, each = 20L)
  want <- stats::pnorm(t(solve(t(chol(s)), t(y) - mu)))
  got <- rosenblatt_pit(y, list(weights = 1, means = rbind(mu),
                                covs = array(s, c(3L, 3L, 1L))))
  expect_lt(max(abs(bare(got) - want)), 1e-10)
})

test_that("the transform matches numerical integration in two dimensions", {
  set.seed(42)
  y <- draw_law(15L, law_2)
  dens <- function(a, b) {
    Reduce(`+`, lapply(1:2, function(k) {
      q <- solve(law_2$covs[, , k])
      e1 <- a - law_2$means[k, 1L]
      e2 <- b - law_2$means[k, 2L]
      law_2$weights[k] * sqrt(det(q)) / (2 * pi) *
        exp(-0.5 * (q[1, 1] * e1^2 + 2 * q[1, 2] * e1 * e2 + q[2, 2] * e2^2))
    }))
  }
  area <- function(f, upper) {
    stats::integrate(f, -12, upper, rel.tol = 1e-13, abs.tol = 0,
                     subdivisions = 2000L)$value
  }
  want <- t(apply(y, 1L, function(v) {
    f1 <- function(a) {
      0.6 * stats::dnorm(a, -1.5) + 0.4 * stats::dnorm(a, 1.5)
    }
    c(area(f1, v[1L]), area(function(b) dens(v[1L], b), v[2L]) / f1(v[1L]))
  }))
  expect_lt(max(abs(bare(rosenblatt_pit(y, law_2)) - want)), 1e-10)
})

test_that("the transform matches proxymix in both dimensions and any order", {
  skip_if_not_installed("proxymix", "0.18.0")
  set.seed(43)
  for (case in list(list(law_2, 2:1), list(law_3, 1:3),
                    list(law_3, c(3L, 1L, 2L)))) {
    law <- case[[1L]]
    y <- draw_law(50L, law)
    k <- seq_along(law$weights)
    g <- proxymix::gmm(law$weights, lapply(k, function(i) law$means[i, ]),
                       lapply(k, function(i) law$covs[, , i]))
    want <- proxymix::gmm_rosenblatt(y, g, order = case[[2L]])
    got <- rosenblatt_pit(y, law, order = case[[2L]])
    expect_lt(max(abs(bare(got) - bare(want))), 1e-10)
  }
})

test_that("a list of equal laws gives the shared-law result", {
  set.seed(44)
  y <- draw_law(20L, law_3)
  colnames(y) <- c("a", "b", "c")
  one <- rosenblatt_pit(y, law_3)
  many <- rosenblatt_pit(y, rep(list(law_3), 20L))
  expect_equal(one, many, tolerance = 1e-14)
  expect_identical(colnames(one), c("a", "b", "c"))
})

test_that("the order is recorded and columns keep their coordinate", {
  set.seed(45)
  y <- draw_law(20L, law_2)
  u <- rosenblatt_pit(y, law_2, order = 2:1)
  expect_identical(attr(u, "order"), 2:1)
  marginal_2 <- 0.6 * stats::pnorm(y[, 2L], -1) + 0.4 * stats::pnorm(y[, 2L], 1)
  expect_equal(u[, 2L], marginal_2, tolerance = 1e-12)
})

test_that("outcomes far from every component stay inside [0, 1]", {
  u <- rosenblatt_pit(rbind(c(60, -60), c(-60, 60), c(60, 60)), law_2)
  expect_true(all(is.finite(u) & u >= 0 & u <= 1))
})

test_that("a one-dimensional mixture gives its distribution function", {
  y <- c(-1, 0.2, 2)
  law <- list(weights = c(0.3, 0.7), means = matrix(c(0, 1)),
              covs = array(c(1, 4), c(1L, 1L, 2L)))
  expect_equal(as.numeric(rosenblatt_pit(y, law)),
               0.3 * stats::pnorm(y) + 0.7 * stats::pnorm(y, 1, 2),
               tolerance = 1e-12)
})

# The test on a matrix of transform values --------------------------------------

test_that("the statistic equals its double-loop definition in 3 dimensions", {
  set.seed(46)
  n <- 25L
  h <- 1 - 2^(-1 / 2)
  u <- matrix(stats::runif(3L * n), n)
  covs <- cbind(stats::rnorm(n), stats::rexp(n))
  xs <- scale(covs)
  res <- conditional_calibration_test(u, NULL, covs, type = "pit",
                                      n_boot = 19L, seed = 1L)
  alone <- conditional_calibration_test(u, NULL, NULL, type = "pit",
                                        n_boot = 19L, seed = 1L)
  m_1 <- function(a) {
    stats::integrate(function(v) exp(-(a - v)^2 / (2 * h^2)), 0, 1,
                     rel.tol = 1e-12)$value
  }
  m <- apply(u, 1L, function(a) prod(vapply(a, m_1, numeric(1L))))
  c_1 <- stats::integrate(function(a) vapply(a, m_1, numeric(1L)), 0, 1,
                          rel.tol = 1e-12)$value
  s_x <- 0
  s_0 <- 0
  for (i1 in seq_len(n)) {
    for (i2 in setdiff(seq_len(n), i1)) {
      g <- exp(-sum((u[i1, ] - u[i2, ])^2) / (2 * h^2)) - m[i1] - m[i2] + c_1^3
      s_0 <- s_0 + g
      s_x <- s_x + g * exp(-sum((xs[i1, ] - xs[i2, ])^2) /
                             (2 * res$kernel_x$bandwidth^2))
    }
  }
  expect_equal(res$statistic, s_x / (n * (n - 1)), tolerance = 1e-9)
  expect_equal(res$marginal$statistic, s_0 / (n * (n - 1)), tolerance = 1e-9)
  expect_equal(alone$statistic, s_0 / (n * (n - 1)), tolerance = 1e-9)
})

test_that("a one-column matrix gives the result of the vector", {
  set.seed(47)
  u <- stats::runif(40L)
  covs <- stats::rnorm(40L)
  a <- conditional_calibration_test(u, NULL, covs, type = "pit", n_boot = 49L,
                                    seed = 2L)
  b <- conditional_calibration_test(matrix(u), NULL, covs, type = "pit",
                                    n_boot = 49L, seed = 2L)
  expect_identical(a$p_value, b$p_value)
  expect_identical(a$pit, b$pit)
})

test_that("a flipped correlation is rejected although both margins are exact", {
  set.seed(48)
  y <- draw_law(300L, law_2)
  flipped <- law_2
  flipped$covs[1L, 2L, ] <- -flipped$covs[1L, 2L, ]
  flipped$covs[2L, 1L, ] <- -flipped$covs[2L, 1L, ]
  test <- function(law) {
    conditional_calibration_test(rosenblatt_pit(y, law), NULL, NULL,
                                 type = "pit", n_boot = 199L, seed = 1L)
  }
  expect_identical(test(flipped)$verdict, "miscalibrated")
  expect_identical(test(law_2)$verdict, "not_rejected")
})

test_that("without covariates the result holds one test and prints", {
  set.seed(49)
  res <- conditional_calibration_test(matrix(stats::runif(240L), 120L), NULL,
                                      NULL, type = "pit", n_boot = 19L,
                                      seed = 1L)
  expect_null(res$marginal)
  expect_null(res$kernel_x)
  expect_output(print(res), "Marginal calibration test")
  expect_output(print(res), "Dimension:  2")
  expect_true(is.na(tidy(res)$p.value_marginal))
})

test_that("every input route runs without covariates", {
  set.seed(50)
  y <- stats::rpois(30L, 3)
  draws <- matrix(stats::rpois(600L, 3), 30L)
  p <- stats::runif(30L, 0.2, 0.8)
  a <- conditional_calibration_test(draws, y, NULL, n_boot = 19L, seed = 1L)
  b <- conditional_calibration_test(p, stats::rbinom(30L, 1L, p), NULL,
                                    type = "binary", n_boot = 19L, seed = 1L)
  expect_true(is.finite(a$p_value) && is.finite(b$p_value))
  expect_error(conditional_calibration_test(draws, y[-1L], NULL), "has length")
  expect_error(conditional_calibration_test(draws[1:5, ], y[1:5], NULL),
               "At least 10")
})

test_that("a covariance symmetric up to rounding is accepted", {
  set.seed(52)
  y <- draw_law(12L, law_2)
  rounded <- law_2
  rounded$covs[1L, 2L, ] <- rounded$covs[1L, 2L, ] * (1 + 1e-12)
  expect_equal(rosenblatt_pit(y, rounded), rosenblatt_pit(y, law_2),
               tolerance = 1e-10)
})

# Refusals --------------------------------------------------------------------

test_that("mixtures and outcomes that cannot be used are refused", {
  set.seed(51)
  y <- draw_law(12L, law_2)
  bad <- function(...) utils::modifyList(law_2, list(...))
  expect_error(rosenblatt_pit(y, bad(weights = c(0.6, 0.5))), "sum to 1")
  expect_error(rosenblatt_pit(y, bad(weights = c(1.2, -0.2))), "non-negative")
  expect_error(rosenblatt_pit(y, bad(weights = c(0.6, NA))), "finite")
  expect_error(rosenblatt_pit(y, bad(means = law_2$means[, 1L])), "2 x 2 matrix")
  expect_error(rosenblatt_pit(y, bad(covs = law_2$covs[, , 1L])),
               "2 x 2 x 2 array")
  indefinite <- law_2$covs
  indefinite[, , 2L] <- cor2(1.5)
  expect_error(rosenblatt_pit(y, bad(covs = indefinite)),
               "component 2 is not positive definite")
  laws <- rep(list(law_2), 12L)
  laws[[7L]]$covs <- indefinite
  expect_error(rosenblatt_pit(y, laws),
               "component 2 for observation 7 is not positive definite")
  skewed <- law_2$covs
  skewed[1L, 2L, 1L] <- 0.1
  expect_error(rosenblatt_pit(y, bad(covs = skewed)), "not symmetric")
  expect_error(rosenblatt_pit(y, laws[1:3]), "3 laws")
  expect_error(rosenblatt_pit(y, law_3), "2 matrix")
  expect_error(rosenblatt_pit(y, law_2["means"]), "must have elements")
  expect_error(rosenblatt_pit(y, 1), "must be a list")
  expect_error(rosenblatt_pit(replace(y, 3L, NA), law_2), "missing or infinite")
  expect_error(rosenblatt_pit(y, law_2, order = c(1L, 1L)), "permutation")
  expect_error(rosenblatt_pit(y, law_2, order = 1:3), "permutation")
})
