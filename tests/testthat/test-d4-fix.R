# hierarchical_test(): between-cluster part (D4) and the 0.5 split and
# silent failures (D8). Every expected value below is computed here from
# its definition, not from the package's own helpers.

# Clustered data: K clusters of m, cluster share p_j, cluster effect u_j,
# between-cluster effect beta (tbar_j - 0.5), no within-cluster effect.
make_h_data <- function(seed, K, m = 30L, beta = 0, continuous = FALSE) {
  set.seed(seed)
  cl <- rep(seq_len(K), each = m)
  p_j <- stats::runif(K, 0.2, 0.8)
  tt <- if (continuous) {
    stats::rnorm(K * m, mean = 2 * p_j[cl])
  } else {
    stats::rbinom(K * m, 1L, p_j[cl])
  }
  tbar <- as.numeric(tapply(tt, cl, mean))[cl]
  y <- stats::rnorm(K)[cl] + beta * (tbar - 0.5) + stats::rnorm(K * m)
  list(y = y, treatment = tt, covariates = matrix(stats::rnorm(K * m)),
       cluster_id = cl)
}

# Gaussian Gram with the median heuristic written out: bandwidth = square
# root of the upper median of the positive squared distances.
gram_by_hand <- function(v) {
  d2 <- outer(v, v, "-")^2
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

between_by_hand <- function(d) {
  lev <- sort(unique(d$cluster_id))
  tbar <- vapply(lev, function(k) mean(d$treatment[d$cluster_id == k]),
                 numeric(1))
  Ky <- gram_by_hand(d$y)
  Kb <- outer(seq_along(lev), seq_along(lev), Vectorize(function(i, j) {
    mean(Ky[d$cluster_id == lev[i], d$cluster_id == lev[j]])
  }))
  list(Kt = gram_by_hand(tbar), Kb = Kb)
}


test_that("between_stat is the HSIC of cluster-mean treatment and cluster embeddings", {
  d <- make_h_data(101L, K = 8L)
  r <- hierarchical_test(d$y, d$treatment, d$covariates, d$cluster_id,
    n_permutations = 5L, seed = 1L)
  g <- between_by_hand(d)
  expect_equal(r$hierarchical$between_stat, hsic_by_hand(g$Kt, g$Kb),
               tolerance = 1e-10)
  expect_false(r$hierarchical$between_dropped)
})

test_that("a continuous treatment gets the same between statistic (no 0.5 split)", {
  d <- make_h_data(102L, K = 6L, m = 30L, continuous = TRUE)
  r <- suppressWarnings(hierarchical_test(d$y, d$treatment, d$covariates,
    d$cluster_id, method = "bd-hsic", n_permutations = 3L, seed = 2L))
  g <- between_by_hand(d)
  expect_equal(r$hierarchical$between_stat, hsic_by_hand(g$Kt, g$Kb),
               tolerance = 1e-10)
})

test_that("between_null is drawn from the full enumeration of cluster permutations", {
  d <- make_h_data(103L, K = 5L)
  n_perm <- 600L
  r <- hierarchical_test(d$y, d$treatment, d$covariates, d$cluster_id,
    n_permutations = n_perm, seed = 3L)
  bn <- r$hierarchical$between_null
  expect_length(bn, n_perm)

  g <- between_by_hand(d)
  perms <- as.matrix(expand.grid(rep(list(1:5), 5L)))
  perms <- perms[apply(perms, 1L, function(v) length(unique(v)) == 5L), ]
  expect_equal(nrow(perms), 120L)
  enum <- apply(perms, 1L, function(pp) hsic_by_hand(g$Kt[pp, pp], g$Kb))

  # every draw is one of the 120 values, and the draws follow their law
  gap <- vapply(bn, function(v) min(abs(enum - v)), numeric(1))
  expect_lt(max(gap), 1e-10)
  expect_gt(suppressWarnings(stats::ks.test(bn, stats::ecdf(enum))$p.value),
            0.01)
})

test_that("a between-cluster-only effect moves the p-value", {
  p <- vapply(c(0, 8), function(b) {
    d <- make_h_data(104L, K = 12L, beta = b)
    hierarchical_test(d$y, d$treatment, d$covariates, d$cluster_id,
      n_permutations = 99L, seed = 4L)$p_value
  }, numeric(1))
  expect_lte(p[[2L]], 0.05)
  expect_lt(p[[2L]], p[[1L]])
})

test_that("the combined p-value is recomputed from the two parts", {
  d <- make_h_data(105L, K = 8L, beta = 4)
  r <- hierarchical_test(d$y, d$treatment, d$covariates, d$cluster_id,
    n_permutations = 49L, seed = 5L)
  h <- r$hierarchical
  z <- function(o, dr) (c(o, dr) - mean(c(o, dr))) / stats::sd(c(o, dr))
  zw <- z(h$within_stat, h$within_null)
  zb <- z(h$between_stat, h$between_null)
  comb <- 0.5 * zw + 0.5 * zb
  expect_equal(r$statistic, comb[[1L]], tolerance = 1e-12)
  expect_equal(r$p_value, mean(comb >= comb[[1L]]))

  # within_only: the rank of the within average among its draws
  r_w <- hierarchical_test(d$y, d$treatment, d$covariates, d$cluster_id,
    n_permutations = 49L, weight_method = "within_only", seed = 5L)
  hw <- r_w$hierarchical
  expect_equal(r_w$p_value,
               mean(c(hw$within_stat, hw$within_null) >= hw$within_stat))

  # icc: the between weight is the share of treatment variance between clusters
  r_i <- hierarchical_test(d$y, d$treatment, d$covariates, d$cluster_id,
    n_permutations = 49L, weight_method = "icc", seed = 5L)
  hi <- r_i$hierarchical
  tbar <- tapply(d$treatment, d$cluster_id, mean)
  w_b <- stats::var(as.numeric(tbar)) / stats::var(d$treatment)
  comb_i <- (1 - w_b) * z(hi$within_stat, hi$within_null) +
    w_b * z(hi$between_stat, hi$between_null)
  expect_equal(r_i$statistic, comb_i[[1L]], tolerance = 1e-8)
})

test_that("fewer than 5 clusters drop the between part with a warning", {
  d <- make_h_data(106L, K = 4L)
  expect_warning(
    r <- hierarchical_test(d$y, d$treatment, d$covariates, d$cluster_id,
      n_permutations = 19L, seed = 6L),
    class = "kernR_between_dropped")
  h <- r$hierarchical
  expect_true(h$between_dropped)
  expect_true(is.na(h$between_stat))
  expect_length(h$between_null, 19L)
  expect_true(all(is.na(h$between_null)))
  expect_equal(r$p_value,
               mean(c(h$within_stat, h$within_null) >= h$within_stat))
})

test_that("within-cluster sub-tests that fail inside the permutation loop are counted", {
  d <- make_h_data(107L, K = 5L)
  K <- 5L
  n_perm <- 10L
  calls <- 0L
  fail_every <- 7L
  local_mocked_bindings(dr_date_test = function(y, treatment, ...) {
    calls <<- calls + 1L
    if (calls > K && calls %% fail_every == 0L) stop("sub-test failed")
    list(statistic = abs(mean(y[treatment == 1]) - mean(y[treatment == 0])))
  })

  # by construction: calls K + 1, ..., K + K * n_perm are the loop's; draw b
  # holds calls K + (b - 1) K + 1, ..., K + b K
  loop_calls <- K + seq_len(K * n_perm)
  failed <- loop_calls[loop_calls %% fail_every == 0L]
  n_draws <- length(unique((failed - K - 1L) %/% K))

  w <- tryCatch(
    hierarchical_test(d$y, d$treatment, d$covariates, d$cluster_id,
      n_permutations = n_perm, seed = 7L),
    kernR_within_failed_permutations = function(w) w)
  expect_s3_class(w, "kernR_within_failed_permutations")
  expect_match(conditionMessage(w),
               sprintf("^%d within-cluster dr-date sub-tests failed in %d of %d ",
                       length(failed), n_draws, n_perm))
})

test_that("bd-hsic leaves clusters under 30 rows out of the within part", {
  d <- make_h_data(108L, K = 6L, m = 35L)
  drop_rows <- unlist(lapply(1:3, function(k) which(d$cluster_id == k)[26:35]))
  keep <- setdiff(seq_along(d$y), drop_rows)
  r <- suppressWarnings(hierarchical_test(d$y[keep], d$treatment[keep],
    d$covariates[keep, , drop = FALSE], d$cluster_id[keep],
    method = "bd-hsic", n_permutations = 3L, seed = 8L))
  # clusters 1-3 hold 25 rows, clusters 4-6 hold 35
  expect_true(all(is.na(r$hierarchical$within_stats[1:3])))
  expect_false(anyNA(r$hierarchical$within_stats[4:6]))
})
