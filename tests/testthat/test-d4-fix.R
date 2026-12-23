# hierarchical_test() with treatment assigned to whole clusters. Expected
# values are computed from their definitions, not the package's helpers.

# Cluster j holds sizes[j] rows and the single treatment value dose[j];
# y = cluster effect + beta * dose + noise. Rows are in random order.
make_whole_data <- function(seed, dose, sizes = 20L, beta = 0, p = 1L) {
  set.seed(seed)
  K <- length(dose)
  cl <- sample(rep(seq_len(K), times = rep_len(sizes, K)))
  n <- length(cl)
  y <- stats::rnorm(K)[cl] + beta * dose[cl] +
    matrix(stats::rnorm(n * p), n, p)
  list(y = if (p == 1L) y[, 1L] else y, treatment = dose[cl],
       covariates = matrix(stats::rnorm(n)), cluster_id = cl)
}

# Gaussian Gram with the median heuristic written out: bandwidth = square
# root of the upper median of the positive squared distances.
gram_by_hand <- function(v) {
  d2 <- unname(as.matrix(stats::dist(v)))^2
  pos <- sort(d2[upper.tri(d2)][d2[upper.tri(d2)] > 0])
  h2 <- pos[floor(length(pos) / 2) + 1L]
  exp(-d2 / (2 * h2))
}

# Biased HSIC, 1/K^2, from centred Grams
hsic_by_hand <- function(A, B) {
  k <- nrow(A)
  H <- diag(k) - matrix(1 / k, k, k)
  sum((H %*% A %*% H) * (H %*% B %*% H)) / k^2
}

# Grams of the cluster treatments and of the cluster mean embeddings of y
between_by_hand <- function(d) {
  lev <- sort(unique(d$cluster_id))
  dose <- vapply(lev, function(k) unique(d$treatment[d$cluster_id == k]),
                 numeric(1))
  Ky <- gram_by_hand(d$y)
  Kb <- outer(seq_along(lev), seq_along(lev), Vectorize(function(i, j) {
    mean(Ky[d$cluster_id == lev[i], d$cluster_id == lev[j]])
  }))
  list(Kt = gram_by_hand(dose), Kb = Kb)
}

all_permutations <- function(k) {
  if (k == 1L) return(matrix(1L))
  sub <- all_permutations(k - 1L)
  do.call(rbind, lapply(seq_len(k), function(first) {
    cbind(first, matrix(setdiff(seq_len(k), first)[sub], nrow(sub)),
          deparse.level = 0L)
  }))
}

# Share of all cluster permutations that leave the treatment Gram unchanged
unchanged_share <- function(dose) {
  Kt <- gram_by_hand(dose)
  perms <- all_permutations(length(dose))
  mean(apply(perms, 1L, function(pp) max(abs(Kt[pp, pp] - Kt)) < 1e-10))
}

run_whole <- function(d, n_permutations = 19L, seed = 1L, ...) {
  hierarchical_test(d$y, d$treatment, d$covariates, d$cluster_id,
                    n_permutations = n_permutations, seed = seed, ...)
}


test_that("the statistic is the HSIC of treatments and cluster embeddings", {
  two_valued <- c(0, 1, 1, 0, 1, 0, 0, 1)
  continuous <- c(0.3, -1.2, 2.5, 0.9, -0.4, 1.6, 3.1, -2.2)
  unequal <- c(20L, 35L, 7L, 28L, 12L, 40L, 1L, 25L)
  for (dose in list(two_valued, continuous)) {
    for (sizes in list(20L, unequal)) {
      d <- make_whole_data(101L, dose, sizes)
      g <- between_by_hand(d)
      expect_equal(run_whole(d)$statistic, hsic_by_hand(g$Kt, g$Kb),
                   tolerance = 1e-10)
    }
  }
})

test_that("the statistic holds for a two-column outcome", {
  d <- make_whole_data(102L, c(0, 1, 1, 0, 1, 0), p = 2L)
  g <- between_by_hand(d)
  expect_equal(run_whole(d)$statistic, hsic_by_hand(g$Kt, g$Kb),
               tolerance = 1e-10)
})

test_that("5 to 7 clusters give the p-value of the full enumeration", {
  cases <- list(
    list(dose = c(0, 1, 1, 0, 1), unequal = c(20L, 35L, 7L, 1L, 12L)),
    list(dose = c(0.3, -1.2, 2.5, 0.9, -0.4),
         unequal = c(20L, 35L, 7L, 1L, 12L)),
    list(dose = c(0, 1, 1, 0, 1, 0), unequal = c(20L, 35L, 7L, 1L, 12L, 28L)),
    list(dose = c(0.3, -1.2, 2.5, 0.9, -0.4, 1.6),
         unequal = c(20L, 35L, 7L, 1L, 12L, 28L)),
    list(dose = c(0, 1, 1, 0, 1, 0, 0),
         unequal = c(20L, 35L, 7L, 1L, 12L, 28L, 16L)),
    list(dose = c(0.3, -1.2, 2.5, 0.9, -0.4, 1.6, 3.1),
         unequal = c(20L, 35L, 7L, 1L, 12L, 28L, 16L))
  )
  for (case in cases) {
    K <- length(case$dose)
    perms <- all_permutations(K)
    expect_identical(nrow(unique(perms)), as.integer(factorial(K)))
    identity_row <- apply(perms, 1L, function(pp) all(pp == seq_len(K)))
    for (sizes in list(20L, case$unequal)) {
      d <- make_whole_data(103L, case$dose, sizes)
      r <- run_whole(d)
      g <- between_by_hand(d)
      enum <- apply(perms, 1L, function(pp) hsic_by_hand(g$Kt[pp, pp], g$Kb))
      observed <- enum[identity_row]
      info <- paste("doses", toString(case$dose), "sizes", toString(sizes))

      # Statistics equal up to rounding are ties and count
      reached <- enum >= observed * (1 - sqrt(.Machine$double.eps))
      expect_equal(r$p_value, mean(reached), tolerance = 1e-12, info = info)

      expect_length(r$null_distribution, factorial(K) - 1)
      expect_equal(sort(r$null_distribution), sort(enum[!identity_row]),
                   tolerance = 1e-10, info = info)
      expect_identical(r$n_permutations, as.integer(factorial(K)) - 1L)
      expect_true(r$hierarchical$exact)
    }
  }
})

test_that("n_permutations and seed do not matter for 5 to 7 clusters", {
  for (dose in list(c(0, 1, 1, 0, 1), c(0.3, -1.2, 2.5, 0.9, -0.4, 1.6),
                    c(0, 1, 1, 0, 1, 0, 0))) {
    d <- make_whole_data(114L, dose)
    r <- run_whole(d, n_permutations = 19L, seed = 1L)
    expect_same <- function(...) {
      other <- run_whole(d, ...)
      for (field in c("statistic", "p_value", "null_distribution",
                      "n_permutations", "hierarchical")) {
        expect_identical(other[[field]], r[[field]], info = field)
      }
    }
    expect_same(n_permutations = 19L, seed = 2L)
    expect_same(n_permutations = 19L, seed = NULL)
    expect_same(n_permutations = 199L, seed = 1L)
    expect_same(n_permutations = 0, seed = 1L)
    expect_same(n_permutations = 2.5, seed = 1L)
    expect_same(n_permutations = NULL, seed = 1L)
  }
})

test_that("5 to 7 clusters without a seed leave the random stream alone", {
  for (K in 5:7) {
    d <- make_whole_data(115L, seq_len(K)^2)
    set.seed(9L)
    before <- get(".Random.seed", envir = globalenv())
    run_whole(d, seed = NULL)
    expect_identical(get(".Random.seed", envir = globalenv()), before)
  }
})

test_that("above 2,500 rows the same seed gives the same exact test", {
  # The median bandwidth of y then comes from a random subset of the rows
  d <- make_whole_data(116L, c(0.3, -1.2, 2.5, 0.9, -0.4), sizes = 520L)
  r <- run_whole(d, seed = 5L)
  other <- run_whole(d, seed = 6L)
  again <- run_whole(d, seed = 5L)
  for (field in c("statistic", "p_value", "null_distribution")) {
    expect_identical(again[[field]], r[[field]], info = field)
  }
  expect_false(identical(other$statistic, r$statistic))
  expect_length(r$null_distribution, 119L)
  expect_true(r$hierarchical$exact)
})

test_that("the p-value is never below min_p_value for 5 to 7 clusters", {
  for (dose in list(c(0, 1, 1, 0, 1), c(0, 1, 1, 0, 1, 0),
                    c(0, 1, 1, 0, 1, 0, 0), c(1, 2, 3, 4, 5))) {
    for (beta in c(0, 4)) {
      for (seed in 1:5) {
        r <- run_whole(make_whole_data(seed, dose, beta = beta),
                       n_permutations = 199L)
        expect_gte(r$p_value, r$hierarchical$min_p_value - 1e-12)
      }
    }
  }
})

test_that("a large effect gives the smallest p-value of the design", {
  cases <- list(
    list(dose = c(0, 1, 1, 0, 1), smallest = 1 / 10),
    list(dose = c(0, 1, 1, 0, 1, 0), smallest = 1 / 10),
    list(dose = c(0, 1, 1, 0, 1, 0, 0), smallest = 1 / 35)
  )
  for (case in cases) {
    r <- run_whole(make_whole_data(117L, case$dose, beta = 20))
    expect_equal(r$p_value, case$smallest, tolerance = 1e-12)
    expect_equal(r$hierarchical$min_p_value, case$smallest, tolerance = 1e-12)
  }
})

test_that("clusters with the same outcome values give a p-value of 1", {
  # One event among the 7 rows of every cluster
  for (dose in list(c(0.3, -1.2, 2.5, 0.9, -0.4, 1.6, 3.1),
                    c(0.3, -1.2, 2.5, 0.9, -0.4, 1.6, 3.1, -2.2))) {
    K <- length(dose)
    n_null <- if (K == 7L) 5039L else 19L
    d <- list(y = rep(c(1, 0, 0, 0, 0, 0, 0), K),
              treatment = rep(dose, each = 7L),
              covariates = matrix(0, 7L * K, 1L),
              cluster_id = rep(seq_len(K), each = 7L))
    Kb <- between_by_hand(d)$Kb
    expect_equal(Kb, matrix(Kb[1L, 1L], K, K), tolerance = 1e-14)

    same <- run_whole(d)
    d$y <- rep(3, 7L * K)
    constant <- run_whole(d)
    for (r in list(same, constant)) {
      expect_identical(r$statistic, 0)
      expect_identical(r$null_distribution, numeric(n_null))
      expect_identical(r$p_value, 1)
    }
  }
})

test_that("doses on a large offset give the test of the doses without it", {
  dose <- c(2, 0, 5, 3, 1, 4)
  d <- make_whole_data(118L, dose, beta = 4)
  r <- run_whole(d)
  # Time stamps in seconds, one minute apart
  d$treatment <- 1.78e9 + 60 * d$treatment
  stamped <- run_whole(d)
  expect_equal(stamped$statistic, r$statistic, tolerance = 1e-10)
  expect_equal(stamped$p_value, r$p_value, tolerance = 1e-12)
  expect_gte(stamped$p_value, stamped$hierarchical$min_p_value - 1e-12)
  # The observed order of the doses and its mirror image
  expect_equal(stamped$p_value, 2 / 720, tolerance = 1e-12)
  expect_identical(stamped$hierarchical$cluster_treatment,
                   stats::setNames(1.78e9 + 60 * dose, 1:6))

  dose <- c(3, 1, 6, 4, 7, 2, 5)
  d <- make_whole_data(119L, dose, beta = 4)
  d$treatment <- 1e6 + d$treatment / 3
  r <- run_whole(d)
  expect_equal(r$hierarchical$min_p_value, 2 / 5040, tolerance = 1e-12)
  expect_equal(r$p_value, 2 / 5040, tolerance = 1e-12)
})

test_that("8 clusters draw sample.int(K) after one set.seed(seed)", {
  # The two-valued treatment has only 70 distinct assignments, so draws tie
  # with the statistic.
  for (dose in list(c(0, 1, 1, 0, 1, 0, 0, 1),
                    c(0.3, -1.2, 2.5, 0.9, -0.4, 1.6, 3.1, -2.2))) {
    d <- make_whole_data(104L, dose)
    g <- between_by_hand(d)
    r <- run_whole(d, n_permutations = 99L, seed = 8L)
    set.seed(8L)
    by_hand <- replicate(99L, {
      pp <- sample.int(8L)
      hsic_by_hand(g$Kt[pp, pp], g$Kb)
    })
    expect_equal(r$null_distribution, by_hand, tolerance = 1e-10)
    draws <- c(hsic_by_hand(g$Kt, g$Kb), by_hand)
    expect_equal(r$p_value, mean(draws >= draws[[1L]] - 1e-10))
    expect_identical(r$n_permutations, 99L)
    expect_false(r$hierarchical$exact)

    other <- run_whole(d, n_permutations = 99L, seed = 9L)
    expect_false(identical(other$null_distribution, r$null_distribution))
  }
})

test_that("a between-cluster effect moves the p-value", {
  p <- vapply(c(0, 4), function(b) {
    d <- make_whole_data(105L, rep(0:1, 6L), beta = b)
    run_whole(d, n_permutations = 99L, seed = 4L)$p_value
  }, numeric(1))
  expect_lte(p[[2L]], 0.05)
  expect_lt(p[[2L]], p[[1L]])
})

test_that("covariates do not change the result", {
  d <- make_whole_data(106L, c(0, 1, 1, 0, 1, 0))
  r1 <- run_whole(d)
  d$covariates <- cbind(d$y, d$treatment)
  r2 <- run_whole(d)
  expect_identical(r1$statistic, r2$statistic)
  expect_identical(r1$p_value, r2$p_value)
  expect_identical(r1$null_distribution, r2$null_distribution)
})

test_that("rounding noise in the dose does not change the test", {
  noisy <- function(dose, noise) {
    d <- make_whole_data(110L, dose)
    exact <- run_whole(d)
    d$treatment <- noise(d$treatment)
    per_cluster <- tapply(d$treatment, d$cluster_id,
                          function(v) length(unique(v)))
    expect_gt(max(per_cluster), 1L)
    r <- run_whole(d)
    expect_identical(r$hierarchical$design, "whole_cluster")
    for (field in c("statistic", "p_value", "null_distribution")) {
      expect_equal(r[[field]], exact[[field]], tolerance = 1e-10,
                   info = field)
    }
    expect_equal(r$hierarchical$min_p_value, exact$hierarchical$min_p_value)
  }
  set.seed(11L)
  area <- stats::runif(120L, 1, 50)
  noisy(c(0.3, 0.7, 0.3, 0.7, 0.7, 0.3), function(v) (v * area) / area)

  # 3 / 512 has nine decimals and ends in 5: its last bit decides which way
  # it rounds to eight
  last_bit <- 1 + c(-1, 0, 1) * .Machine$double.eps
  noisy(c(0, 3, 7, 100, 512), function(v) v * rep_len(last_bit, length(v)))
})

test_that("rounding noise between clusters of one dose changes nothing", {
  exact <- c(40.4, rep(31.1, 9L))
  # 2^-48 is the last bit of 31.1
  noisy <- exact + c(0, -1, 1, 0, 0, -1, -1, -1, -1, -1) * 2^-48
  expect_length(unique(noisy), 4L)
  expect_equal(noisy, exact, tolerance = 1e-15)

  d <- make_whole_data(113L, exact, sizes = 5L)
  r_exact <- run_whole(d, n_permutations = 99L)
  d$treatment <- noisy[d$cluster_id]
  r_noisy <- run_whole(d, n_permutations = 99L)
  for (field in c("statistic", "p_value", "null_distribution")) {
    expect_equal(r_noisy[[field]], r_exact[[field]], tolerance = 1e-10,
                 info = field)
  }

  dose_exact <- r_exact$hierarchical$cluster_treatment
  dose_noisy <- r_noisy$hierarchical$cluster_treatment
  expect_identical(dose_exact, stats::setNames(exact, 1:10))
  expect_equal(dose_noisy, dose_exact)
  expect_length(unique(dose_noisy), 2L)
  expect_length(unique(dose_noisy[-1L]), 1L)
})

test_that("close but distinct doses in a cluster are not whole-cluster data", {
  d <- make_whole_data(111L, rep(0:1, 3L))
  d$treatment <- d$treatment + 1e-6 * rep_len(0:1, length(d$treatment))
  r <- suppressWarnings(run_whole(d))
  expect_identical(r$hierarchical$design, "within_cluster")
})

test_that("min_p_value is the share of permutations that change nothing", {
  min_p <- function(dose) {
    d <- make_whole_data(107L, dose, sizes = 4L)
    run_whole(d)$hierarchical$min_p_value
  }
  cases <- list(
    list(dose = c(0, 1, 0, 1, 1), share = 0.1),
    list(dose = c(0, 1, 0, 1, 1, 0), share = 0.1),
    list(dose = c(0, 0, 1, 2, 2), share = 8 / 120),
    list(dose = c(0, 0, 1, 3, 3), share = 4 / 120),
    list(dose = c(0, 1, 2, 2, 2), share = 6 / 120),
    list(dose = c(1, 2, 3, 4, 5), share = 2 / 120),
    list(dose = c(0, 1, 3, 7, 15, 31), share = 1 / 720),
    # Equal or evenly spaced only up to floating point
    list(dose = c(0.1, 0.1, 0.2, 0.3, 0.3), share = 8 / 120),
    list(dose = c(0.3, 0.1 + 0.2, 0.3, 0.7, 0.7, 0.7), share = 0.1),
    # Small units
    list(dose = c(1, 2, 4, 7, 12) * 1e-9, share = 1 / 120),
    list(dose = c(1, 2, 3, 4, 5) * 1e-9, share = 2 / 120)
  )
  for (case in cases) {
    expect_equal(unchanged_share(case$dose), case$share)
    expect_equal(min_p(case$dose), case$share, info = toString(case$dose))
  }
})

test_that("min_p_value does not depend on the number of draws", {
  # 20 clusters, 10 against 10: only the identity and the swap of the two
  # values keep the assignment
  d <- make_whole_data(109L, rep(0:1, 10L), sizes = 4L)
  for (n_perm in c(19L, 199L)) {
    expect_equal(
      run_whole(d, n_permutations = n_perm)$hierarchical$min_p_value,
      2 / choose(20, 10)
    )
  }
})

test_that("a fractional n_permutations is truncated from 8 clusters on", {
  d <- make_whole_data(112L, c(0, 1, 1, 0, 1, 0, 0, 1))
  r <- run_whole(d, n_permutations = 19.7)
  expect_identical(r$n_permutations, 19L)
  expect_length(r$null_distribution, 19L)

  d <- make_whole_data(112L, c(0, 1, 1, 0, 1, 0))
  r <- run_whole(d, n_permutations = 19.7)
  expect_identical(r$n_permutations, 719L)
  expect_length(r$null_distribution, 719L)
})
