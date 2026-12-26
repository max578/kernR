# Kernels and the median bandwidth at large offsets and with values equal up
# to rounding, and data.table input. Expected values are computed here from
# their definitions.

squared_dist <- function(x) {
  unname(as.matrix(stats::dist(x))^2)
}

rbf_by_hand <- function(d2, bandwidth) {
  exp(-d2 / (2 * bandwidth^2))
}

matern15_by_hand <- function(d2, bandwidth) {
  s <- sqrt(3 * d2) / bandwidth
  (1 + s) * exp(-s)
}

# Larger of the two middle values when their number is even.
upper_median <- function(v) sort(v)[length(v) %/% 2L + 1L]

# Upper median of the squared distances above (1024 eps)^2 times the largest of
# the two squared row norms and the squared scale of the data. That scale is the
# largest row norm, at most 1e6 times the median row norm.
bandwidth_by_hand <- function(x) {
  x <- as.matrix(x)
  d2 <- squared_dist(x)
  norm2 <- rowSums(x^2)
  scale2 <- min(max(norm2), 1e12 * upper_median(norm2))
  size2 <- pmax(outer(norm2, norm2, pmax), scale2)
  counts <- d2 > (1024 * .Machine$double.eps)^2 * size2
  sqrt(upper_median(d2[upper.tri(d2) & counts]))
}

# Multiples of 1/1024 stay exact when 1e9 is added.
on_grid <- function(x) round(x * 1024) / 1024

test_that("adding 1e9 leaves RBF and Matern kernels unchanged", {
  set.seed(1L)
  x <- on_grid(matrix(stats::rnorm(60L), 30L, 2L))
  d2 <- squared_dist(x)
  h <- bandwidth_by_hand(x)

  for (bandwidth in list(1.5, "median")) {
    rbf <- kernel_spec("rbf", bandwidth = bandwidth)
    matern <- kernel_spec("matern", bandwidth = bandwidth, nu = 1.5)
    b <- if (is.numeric(bandwidth)) bandwidth else h

    expect_equal(kernel_matrix(x + 1e9, kernel = rbf),
                 kernel_matrix(x, kernel = rbf), tolerance = 1e-12)
    expect_equal(kernel_matrix(x + 1e9, kernel = rbf),
                 rbf_by_hand(d2, b), tolerance = 1e-12)
    expect_equal(kernel_matrix(x + 1e9, kernel = matern),
                 kernel_matrix(x, kernel = matern), tolerance = 1e-12)
    expect_equal(kernel_matrix(x + 1e9, kernel = matern),
                 matern15_by_hand(d2, b), tolerance = 1e-12)
  }
})

test_that("a kernel between two samples is unchanged by a shared offset", {
  set.seed(2L)
  x <- on_grid(matrix(stats::rnorm(40L), 20L, 2L))
  y <- on_grid(matrix(stats::rnorm(24L), 12L, 2L))
  d2 <- squared_dist(rbind(x, y))[1:20, 21:32]

  expect_equal(
    kernel_matrix(x + 1e9, y + 1e9, kernel_spec("rbf", bandwidth = 1.5)),
    rbf_by_hand(d2, 1.5), tolerance = 1e-12
  )
  expect_equal(
    kernel_matrix(x + 1e9, y + 1e9,
                  kernel_spec("matern", bandwidth = 1.5, nu = 1.5)),
    matern15_by_hand(d2, 1.5), tolerance = 1e-12
  )
})

test_that("two tight groups 1e9 apart keep their within-group kernels", {
  set.seed(3L)
  near <- on_grid(matrix(stats::rnorm(20L), 10L, 2L))
  far <- on_grid(matrix(stats::rnorm(20L), 10L, 2L))
  x <- rbind(near, far + 1e9)
  first <- 1:10
  second <- 11:20

  k_rbf <- kernel_matrix(x, kernel = kernel_spec("rbf", bandwidth = 1))
  expect_equal(k_rbf[first, first], rbf_by_hand(squared_dist(near), 1),
               tolerance = 1e-12)
  expect_equal(k_rbf[second, second], rbf_by_hand(squared_dist(far), 1),
               tolerance = 1e-12)
  expect_true(all(k_rbf[first, second] == 0))

  k_matern <- kernel_matrix(
    x, kernel = kernel_spec("matern", bandwidth = 1, nu = 1.5)
  )
  expect_equal(k_matern[first, first],
               matern15_by_hand(squared_dist(near), 1), tolerance = 1e-12)
  expect_equal(k_matern[second, second],
               matern15_by_hand(squared_dist(far), 1), tolerance = 1e-12)
})

test_that("equal multi-column rows have a kernel value of exactly 1", {
  # At bandwidth 1e-8 a squared distance of 1e-16 already gives a value below 1.
  rbf <- kernel_spec("rbf", bandwidth = 1e-8)
  matern <- kernel_spec("matern", bandwidth = 1e-8, nu = 1.5)
  set.seed(4L)
  exact <- vapply(1:200, function(i) {
    x <- matrix(stats::rnorm(8L), 2L, 4L)[c(1L, 2L, 2L, 2L), ]
    c(all(kernel_matrix(x, kernel = rbf)[2:4, 2:4] == 1),
      all(kernel_matrix(x, kernel = matern)[2:4, 2:4] == 1))
  }, logical(2L))
  expect_identical(sum(!exact[1L, ]), 0L)
  expect_identical(sum(!exact[2L, ]), 0L)
})

test_that("hsic_test is unchanged when 1e9 is added to a variable", {
  set.seed(3L)
  x <- on_grid(stats::rnorm(80L))
  y <- 0.5 * x + stats::rnorm(80L)
  plain <- hsic_test(x, y, n_permutations = 199L, seed = 1L)
  shifted <- hsic_test(x + 1e9, y, n_permutations = 199L, seed = 1L)
  expect_equal(shifted$statistic, plain$statistic, tolerance = 1e-12)
  expect_identical(shifted$p_value, plain$p_value)
})

test_that("doses equal up to rounding give the bandwidth of exact doses", {
  exact <- c(40.4, rep(31.1, 9L))
  noisy <- c(40.4, 31.1 + c(-1, 1, 0, 0, -1, -1, -1, -1, -1) * 2^-48)
  expect_equal(select_bandwidth(exact), 40.4 - 31.1, tolerance = 1e-12)
  expect_equal(select_bandwidth(noisy), 40.4 - 31.1, tolerance = 1e-12)
})

test_that("duplicated multi-column rows do not enter the median", {
  # One row and five copies of another: every positive distance is the same.
  set.seed(5L)
  ratio <- vapply(1:100, function(i) {
    u <- matrix(stats::rnorm(10L), 2L, 5L)
    select_bandwidth(u[c(1L, 2L, 2L, 2L, 2L, 2L), ]) /
      sqrt(sum((u[1L, ] - u[2L, ])^2))
  }, numeric(1L))
  expect_equal(ratio, rep(1, 100L), tolerance = 1e-12)
})

test_that("one very large value does not change which other values count", {
  # 60 distances between the doses 40.4 and 31.1, 32 to the large value.
  doses <- c(40.4, 40.4, 31.1 + rep(-1:1, times = 10L) * 2^-48)
  for (factor in c(1e6, 1e15)) {
    x <- c(doses, factor * 40.4)
    expect_equal(select_bandwidth(x), bandwidth_by_hand(x), tolerance = 1e-12)
    expect_equal(select_bandwidth(x), 40.4 - 31.1, tolerance = 1e-12)
  }
})

test_that("standardised doses equal up to rounding count as equal", {
  # Doses of ten clusters, one at 40.4 and nine at 31.1.
  exact <- c(40.4, rep(31.1, 9L))
  set.seed(7L)
  for (i in 1:40) {
    k <- sample(-2:2, 10L, replace = TRUE)
    noisy <- exact * (1 + k * .Machine$double.eps)
    expect_false(identical(noisy, exact))
    expect_equal(select_bandwidth(scale(noisy)),
                 bandwidth_by_hand(scale(exact)), tolerance = 1e-12)
    expect_equal(select_bandwidth(scale(noisy)),
                 (40.4 - 31.1) / stats::sd(exact), tolerance = 1e-12)
  }
})

test_that("residuals equal up to rounding do not enter the median", {
  # Rows with z = 0 and z = 1, then rows with y = 1 in each. The upper median
  # is among the smallest distances of its size, so a few hundred extra pairs
  # near zero would move it to the gap between the two group means.
  for (count in list(c(750L, 250L, 106L, 52L), c(900L, 100L, 15L, 41L))) {
    z <- rep(c(0, 1), times = count[1:2])
    y <- c(rep(c(0, 1), times = c(count[1L] - count[3L], count[3L])),
           rep(c(0, 1), times = c(count[2L] - count[4L], count[4L])))
    res <- qr.resid(qr(cbind(1, z)), y)
    gap <- as.vector(stats::dist(res))
    expect_gte(sum(gap > 0 & gap < 1e-12), 100L)

    largest <- max(abs(res))
    d2 <- as.vector(stats::dist(round(res / largest, 9L) * largest))^2
    expect_equal(select_bandwidth(res), sqrt(upper_median(d2[d2 > 0])),
                 tolerance = 1e-8)
  }
})

test_that("one value of 1e30 leaves the scale of the other values", {
  set.seed(9L)
  v <- stats::rnorm(50L)
  with_code <- select_bandwidth(c(v, 1e30))
  expect_equal(with_code, bandwidth_by_hand(c(v, 1e30)), tolerance = 1e-12)
  expect_lt(with_code, 2 * bandwidth_by_hand(v))
  expect_gt(with_code, bandwidth_by_hand(v) / 2)
})

test_that("a two-valued vector that is mostly zero has its gap as bandwidth", {
  x <- rep(c(0, 1), times = c(70L, 30L))
  expect_identical(select_bandwidth(x), 1)
  # 1 is also the value returned when no distance counts.
  expect_identical(select_bandwidth(2.5 * x), 2.5)
})

test_that("time stamps in seconds that differ by 1e-3 count as distinct", {
  x <- 1.7e9 + (0:4) * 1e-3
  expect_equal(select_bandwidth(x), bandwidth_by_hand(x), tolerance = 1e-12)
  # Stored values near 1.7e9 are 2^-22 apart.
  expect_lt(abs(select_bandwidth(x) - 2e-3), 2^-22)
})

test_that("validate_input returns one matrix for every kind of table", {
  set.seed(6L)
  m <- matrix(stats::rnorm(20L), 10L, 2L, dimnames = list(NULL, c("a", "b")))
  expect_identical(validate_input(as.data.frame(m)), m)
  expect_identical(validate_input(data.table::as.data.table(m)), m)
  expect_identical(validate_input(data.table::data.table(a = m[, "a"])),
                   m[, "a", drop = FALSE])
})

test_that("a column that is not numeric stops with its name in the message", {
  labels <- list(factor(c("u", "v", "w")), c("u", "v", "w"),
                 c(TRUE, FALSE, TRUE), as.Date("2026-01-01") + 0:2)
  for (label in labels) {
    df <- data.frame(a = c(1, 2, 3), site = label, b = c(4, 5, 6))
    for (table in list(df, data.table::as.data.table(df))) {
      expect_error(validate_input(table, "z"), "`z`.*not numeric \\(site\\)")
    }
  }
})

test_that("no test runs without a confounder that is a factor", {
  set.seed(3L)
  n <- 60L
  z <- data.frame(site = factor(rep(c("u", "v", "w"), 20L)),
                  noise = stats::rnorm(n))
  x <- rep(0:1, 30L)
  y <- stats::rnorm(n)
  runs <- list(
    function(z) bd_hsic_test(x, y, z, n_permutations = 9L),
    function(z) conditional_hsic_test(x, y, z, n_permutations = 9L),
    function(z) dr_date_test(y, x, z, n_permutations = 9L),
    function(z) dr_dett_test(y, x, z, n_permutations = 9L),
    function(z) {
      hierarchical_test(y, x, z, rep(1:6, each = 10L), n_permutations = 9L)
    }
  )
  for (run in runs) expect_error(run(z), "not numeric \\(site\\)")
  # The coding that the message gives is accepted
  coded <- stats::model.matrix(~ ., data = z)[, -1]
  expect_identical(colnames(validate_input(coded)), c("sitev", "sitew", "noise"))
})

test_that("an integer64 column stops with its name in the message", {
  df <- data.frame(a = c(1, 2, 3))
  df$count <- structure(c(1, 2, 3), class = "integer64")
  for (table in list(df, data.table::as.data.table(df))) {
    expect_error(validate_input(table, "z"), "`z`.*integer64.*count")
  }
})

test_that("bd_hsic_test gives the matrix result for a data.table z", {
  set.seed(1L)
  z <- matrix(stats::rnorm(240L), 120L, 2L)
  x <- 0.4 * z[, 1L] + stats::rnorm(120L)
  y <- x + stats::rnorm(120L)
  from_matrix <- bd_hsic_test(x, y, z, n_permutations = 99L, seed = 1L)
  from_table <- bd_hsic_test(x, y, data.table::as.data.table(z),
                             n_permutations = 99L, seed = 1L)
  expect_identical(from_table$statistic, from_matrix$statistic)
  expect_identical(from_table$p_value, from_matrix$p_value)
})
