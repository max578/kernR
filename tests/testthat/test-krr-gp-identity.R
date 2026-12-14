# Kernel ridge through fit_cme() reproduces the Gaussian-process posterior mean
# when lambda = tau^2 / (n sigma^2), checked against a base-R closed form.

.gp_cor <- function(d, ell, type, nu) {
  r <- d / ell
  if (identical(type, "rbf")) return(exp(-0.5 * r^2))
  if (nu == 0.5) return(exp(-r))
  if (nu == 1.5) return((1 + sqrt(3) * r) * exp(-sqrt(3) * r))
  (1 + sqrt(5) * r + 5 * r^2 / 3) * exp(-sqrt(5) * r)
}

.gp_mean <- function(x, y, x_new, ell, type, nu, sigma2, tau2) {
  k_xx <- sigma2 * .gp_cor(as.matrix(dist(x)), ell, type, nu)
  d_qx <- sqrt(pmax(outer(rowSums(x_new^2), rowSums(x^2), "+") -
    2 * x_new %*% t(x), 0))
  k_qx <- sigma2 * .gp_cor(d_qx, ell, type, nu)
  as.vector(k_qx %*% solve(k_xx + tau2 * diag(nrow(x)), y))
}

.krr_mean <- function(x, y, x_new, ell, type, nu, lambda) {
  fit <- fit_cme(x, y, kernel_x = kernel_spec(type, bandwidth = ell, nu = nu),
                 kernel_y = kernel_spec("linear"), lambda = lambda)
  as.vector(stats::predict(fit, x_new) %*% y)
}

test_that("kernel ridge equals the GP posterior mean at lambda = tau2 / (n sigma2)", {
  sigma2 <- 1.7
  tau2 <- 0.3
  for (d in c(1L, 2L)) {
    set.seed(40L + d)
    n <- 25L
    x <- matrix(stats::runif(n * d, -2, 2), n, d)
    y <- sin(2 * x[, 1L]) + stats::rnorm(n, sd = 0.3)
    x_new <- matrix(stats::runif(7L * d, -2, 2), 7L, d)
    cases <- list(c("rbf", 2.5), c("matern", 0.5), c("matern", 1.5),
                  c("matern", 2.5))
    for (cs in cases) {
      type <- cs[[1L]]
      nu <- as.numeric(cs[[2L]])
      gp <- .gp_mean(x, y, x_new, 0.8, type, nu, sigma2, tau2)
      krr <- .krr_mean(x, y, x_new, 0.8, type, nu, tau2 / (n * sigma2))
      expect_equal(krr, gp, tolerance = 1e-10, label = paste(type, nu, d))
    }
  }
})

test_that("dropping the 1/n in lambda breaks the identity", {
  set.seed(43L)
  n <- 25L
  x <- matrix(stats::runif(n, -2, 2), n, 1L)
  y <- sin(2 * x[, 1L]) + stats::rnorm(n, sd = 0.3)
  x_new <- matrix(stats::runif(7L, -2, 2), 7L, 1L)
  gp <- .gp_mean(x, y, x_new, 0.8, "matern", 1.5, 1.7, 0.3)
  krr_mutant <- .krr_mean(x, y, x_new, 0.8, "matern", 1.5, 0.3 / 1.7)
  expect_gt(max(abs(krr_mutant - gp)), 1e-3)
})

test_that("a Matern smoothness without a closed form is refused", {
  expect_error(kernel_spec("matern", nu = 1), "0.5, 1.5, 2.5")
  expect_error(kernel_spec("matern", nu = 2), "0.5, 1.5, 2.5")
  x <- matrix(stats::rnorm(20L), 10L, 2L)
  k_inf <- kernel_matrix(x, kernel = kernel_spec("matern", bandwidth = 1, nu = Inf))
  k_rbf <- kernel_matrix(x, kernel = kernel_spec("rbf", bandwidth = 1))
  expect_equal(k_inf, k_rbf)
})
