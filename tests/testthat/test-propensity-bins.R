# Permutation groups of bd_hsic_test(): bins of a fitted propensity score,
# inside each design cluster, and the check of the propensity model.

# Binary x with logit `slope` * z1; y depends on z1 alone: the null is true.
# Slope 31.86 gives R^2(x | z) 0.95.
confounded_binary <- function(n, slope = 4.5) {
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  x <- as.numeric(stats::rbinom(n, 1L, stats::plogis(slope * z[, 1L])))
  list(x = x, y = z[, 1L] + stats::rnorm(n), z = z)
}

# Logit 6 tanh(2 z1 z2): an interaction no additive model can represent
interaction_binary <- function(n) {
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  u <- tanh(2 * z[, 1L] * z[, 2L])
  x <- as.numeric(stats::rbinom(n, 1L, stats::plogis(6 * u)))
  list(x = x, y = u + stats::rnorm(n), z = z)
}

quiet <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    known <- inherits(w, c("kernR_weights_heavy_tail",
                           "kernR_propensity_refused")) ||
      grepl("ESS|glm.fit", conditionMessage(w))
    if (known) invokeRestart("muffleWarning")
  })
}

# Muffles every warning but the refusal of the propensity model.
quiet_except_refusal <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (!inherits(w, "kernR_propensity_refused")) {
      invokeRestart("muffleWarning")
    }
  })
}

test_that("bins hold at least five rows and are ordered in the score", {
  set.seed(1L)
  for (n in c(10L, 25L, 29L, 199L, 200L, 250L)) {
    score <- stats::rnorm(n)
    bins <- .propensity_bins(score, 40L, 5L)
    expect_identical(max(bins), min(40L, n %/% 5L))
    expect_gte(min(tabulate(bins)), 5L)
    expect_false(is.unsorted(bins[order(score)]))
  }
  expect_identical(.propensity_bins(stats::rnorm(9L), 40L, 5L), rep(1L, 9L))
  expect_identical(.propensity_bins(rep(1, 50L), 40L, 5L), rep(1L, 50L))
})

test_that("each value of a score with few values is a bin of its own", {
  set.seed(3L)
  for (n in c(100L, 200L, 1000L)) {
    for (size in list(c(0.5, 0.5), c(0.9, 0.1), c(0.3, 0.3, 0.2, 0.2))) {
      value <- sample(seq_along(size), n, replace = TRUE, prob = size)
      expect_identical(.propensity_bins(2.7 * value, 40L, 5L), value)
      # equal scores that differ by rounding
      noisy <- 2.7 * value * (1 + sample(-2:2, n, TRUE) * .Machine$double.eps)
      expect_identical(.propensity_bins(noisy, 40L, 5L), value)
    }
  }
  # a value with a single row
  expect_identical(.propensity_bins(c(rep(0, 60L), rep(1, 39L), 5), 40L, 5L),
                   rep(1:3, c(60L, 39L, 1L)))
})

test_that("two values of a score stay apart inside each cluster", {
  cluster <- gl(4L, 25L)
  value <- rep(c(1, 1, 2, 1, 2), 20L)
  bins <- .propensity_bins(value, 40L, 2L, cluster = cluster)
  expect_identical(bins, 2L * (as.integer(cluster) - 1L) + as.integer(value))
})

test_that("y is permuted only among rows with the same few-valued z", {
  set.seed(4L)
  n <- 200L
  for (make_z in list(function() matrix(stats::rbinom(n, 1L, 0.5)),
                      function() matrix(stats::rbinom(2L * n, 1L, 0.5), n),
                      function() matrix(stats::rpois(n, 1.5)))) {
    z <- make_z()
    x <- stats::rbinom(n, 1L, stats::plogis(rowSums(z) - 1))
    groups <- .propensity_groups(x, z, .propensity_score(x, z))$groups
    value <- interaction(as.data.frame(z), drop = TRUE)
    expect_true(all(tapply(as.integer(value), groups,
                           function(v) length(unique(v))) == 1L))
  }
})

test_that("no bin holds rows of two clusters and small clusters stay whole", {
  set.seed(2L)
  cluster <- factor(sample(rep(c("a", "b", "c"), c(100L, 30L, 7L))))
  bins <- .propensity_bins(stats::rnorm(137L), 40L, 5L, cluster = cluster)
  per_cluster <- tapply(bins, cluster, function(b) length(unique(b)))
  expect_identical(as.vector(per_cluster), c(20L, 6L, 1L))
  expect_identical(length(unique(bins)), sum(per_cluster))
  expect_identical(sort(unique(bins)), seq_len(27L))
})

test_that("the model check refuses a missed interaction and accepts a fit", {
  verdict <- function(make, seed) {
    set.seed(seed)
    d <- make(500L)
    .propensity_groups(d$x, d$z, .propensity_score(d$x, d$z))$verdict
  }
  # 400 of 400 refused and at most 1.3% refused in the calibration runs
  expect_identical(vapply(1:5, function(s) verdict(interaction_binary, s), ""),
                   rep("refused", 5L))
  expect_identical(vapply(1:5, function(s) verdict(confounded_binary, s), ""),
                   rep("accepted", 5L))
})

test_that("the model check sees a small column of z beside a large one", {
  set.seed(3L)
  d <- interaction_binary(500L)
  z <- cbind(d$z, stats::rnorm(500L, sd = 1000))
  res <- .propensity_groups(d$x, z, .propensity_score(d$x, z))
  expect_identical(res$verdict, "refused")
})

test_that("the default holds its level under strong confounding", {
  # 13 is the 99.9% point of a binomial of 100 at 5%; clusters on the
  # weights, used up to 0.13.0, give about 54 here.
  p <- vapply(1:100, function(s) {
    set.seed(s)
    d <- confounded_binary(500L, slope = 31.86)
    score <- .propensity_score(d$x, d$z)
    fit <- fit_density_ratio(d$x, score)
    w <- predict_density_ratio(fit, d$x, score, type = "weight")
    gram <- function(a) {
      a <- as.matrix(a)
      kernel_matrix(a, kernel = resolve_bandwidth(kernel_spec(), a))
    }
    k_x <- gram(d$x)
    k_y <- gram(d$y)
    groups <- .propensity_groups(d$x, d$z, score)$groups
    .permutation_p_value(
      cluster_permutation_hsic(k_x, k_y, w, groups, 99L),
      weighted_hsic_stat_cpp(k_x, k_y, w)
    )
  }, numeric(1L))
  expect_lte(sum(p <= 0.05), 13L)
})

test_that("bd_hsic_test() gives no p-value when the model is refused", {
  set.seed(4L)
  d <- interaction_binary(500L)
  expect_warning(
    quiet_tail <- withCallingHandlers(
      bd_hsic_test(d$x, d$y, d$z, n_permutations = 19L, seed = 1L),
      warning = function(w) {
        if (!inherits(w, "kernR_propensity_refused")) {
          invokeRestart("muffleWarning")
        }
      }
    ),
    class = "kernR_propensity_refused"
  )
  expect_identical(quiet_tail$p_value, NA_real_)
  expect_identical(quiet_tail$p_value_two_sided, NA_real_)
  expect_identical(quiet_tail$propensity_check, "refused")
  expect_match(quiet_tail$propensity_reason, "still depend on `z`")
  expect_length(quiet_tail$null_distribution, 0L)
  expect_true(is_kernR_abstention(quiet_tail))
  expect_true(is.na(tidy(quiet_tail)$p.value))
  expect_output(print(quiet_tail), "refused, no verdict")
  expect_error(plot(quiet_tail), "no null distribution")
})

test_that("with cluster_id the groups are bins inside each cluster", {
  set.seed(5L)
  n <- 400L
  site <- rep(c("s1", "s2", "s3", "s4"), each = 100L)
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  x <- 0.4 * z[, 1L] + stats::rnorm(n)
  y <- z[, 1L] + stats::rnorm(n)
  res <- quiet(bd_hsic_test(x, y, z, n_permutations = 19L, seed = 1L,
                            cluster_id = site))
  expect_identical(res$permutation_scheme, "propensity_within_cluster")
  # 100 rows in each site: the cap of 40 bins binds
  expect_identical(res$n_groups, 160L)
  capped <- quiet(bd_hsic_test(x, y, z, n_permutations = 19L, seed = 1L,
                               cluster_id = site, n_clusters = 1))
  within <- quiet(bd_hsic_test(x, y, z, n_permutations = 19L, seed = 1L,
                               cluster_id = site,
                               permutation = "within_cluster"))
  expect_identical(capped$n_groups, 4L)
  expect_identical(within$n_groups, 4L)
  expect_null(within$propensity_check)
})

test_that("below 100 rows the model is linear and marked as not checked", {
  set.seed(6L)
  z <- matrix(stats::rnorm(160L), 80L, 2L)
  x <- 0.3 * z[, 1L] + stats::rnorm(80L)
  y <- z[, 1L] + stats::rnorm(80L)
  res <- quiet(bd_hsic_test(x, y, z, n_permutations = 19L, seed = 1L))
  expect_identical(res$propensity_check, "not_checked")
  expect_false(is.na(res$p_value))
  expect_output(print(res), "not checked")
  # the linear score is that of lm()
  expect_equal(.propensity_score(x, z), unname(stats::fitted(stats::lm(x ~ z))))
})

test_that("x with several columns needs another permutation scheme", {
  set.seed(7L)
  z <- matrix(stats::rnorm(240L), 120L, 2L)
  x <- 0.3 * z + matrix(stats::rnorm(240L), 120L, 2L)
  y <- stats::rnorm(120L)
  expect_error(bd_hsic_test(x, y, z, n_permutations = 19L),
               class = "kernR_propensity_multicolumn_x")
  res <- quiet(bd_hsic_test(x, y, z, n_permutations = 19L, seed = 1L,
                            permutation = "naive"))
  expect_false(is.na(res$p_value))
})

test_that("n_permutations = 0 returns the statistic and fits no propensity", {
  set.seed(8L)
  d <- interaction_binary(200L)
  res <- quiet(bd_hsic_test(d$x, d$y, d$z, n_permutations = 0L, seed = 1L))
  expect_null(res$propensity_check)
  expect_identical(res$n_groups, NA_integer_)
  expect_gt(res$statistic, 0)
})

test_that("columns of z that no smooth fits still give a finite score", {
  set.seed(9L)
  n <- 300L
  z <- cbind(stats::rnorm(n), sample(0:1, n, TRUE), 5)
  x <- as.numeric(z[, 1L] + z[, 2L] + stats::rnorm(n) > 0.5)
  site <- factor(rep(1:10, each = 30L))
  for (cluster in list(NULL, site)) {
    res <- .propensity_groups(x, z, .propensity_score(x, z, cluster), cluster)
    expect_true(res$verdict %in% c("accepted", "refused"))
    expect_length(res$groups, 300L)
  }
  # sites 6 to 10 are not among the rows of this fit
  fit <- .propensity_fit(as.numeric(x), z, site, 1:150, 151:300, TRUE)
  expect_true(all(is.finite(fit$score)))
  wide <- matrix(stats::rnorm(120L * 12L), 120L, 12L)
  fit <- .propensity_fit(wide[, 1L] + stats::rnorm(120L), wide, NULL, 1:60,
                         61:120, flexible = TRUE)
  expect_true(all(is.finite(fit$score)))
})

test_that("two values of x other than 0 and 1 give the same groups", {
  set.seed(10L)
  d <- confounded_binary(300L)
  groups <- function(x) {
    set.seed(1L)
    .propensity_groups(x, d$z, .propensity_score(x, d$z))
  }
  expect_identical(groups(d$x), groups(10 + 5 * d$x))
})

test_that("the two-sided p-value doubles the smaller tail", {
  set.seed(11L)
  z <- matrix(stats::rnorm(400L), 200L, 2L)
  x <- 0.3 * z[, 1L] + stats::rnorm(200L)
  res <- quiet(bd_hsic_test(x, stats::rnorm(200L), z, n_permutations = 99L,
                            seed = 1L))
  above <- sum(res$null_distribution >= res$statistic)
  below <- sum(res$null_distribution <= res$statistic)
  expect_equal(res$p_value, (1 + above) / 100)
  expect_equal(res$p_value_two_sided,
               min(1, 2 * (1 + min(above, below)) / 100))
})

# x and y share a spread that changes with z2, which the score cannot show
changing_spread <- function(n, rate) {
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  s <- exp(rate * z[, 2L])
  list(x = 0.6 * z[, 1L] + s * stats::rnorm(n),
       y = z[, 1L] + s * stats::rnorm(n), z = z)
}

test_that("a spread of x that changes with z gives no verdict", {
  set.seed(12L)
  d <- changing_spread(400L, 0.6)
  expect_warning(
    res <- quiet_except_refusal(
      bd_hsic_test(d$x, d$y, d$z, n_permutations = 19L, seed = 1L)
    ),
    class = "kernR_propensity_refused"
  )
  expect_identical(res$p_value, NA_real_)
  expect_gt(res$propensity_check_p_value, 0.05)
  expect_lte(res$propensity_spread_p_value, 0.05)
  expect_match(res$propensity_reason, "spread of `x`")
  expect_identical(as_orchestra_manifest(res)@summary$abstain_reason,
                   res$propensity_reason)
  expect_true(is_kernR_abstention(res))
})

test_that("the spread check holds its level when the spread is constant", {
  # 13 is the 99.9% point of a binomial of 100 at 5%
  p <- vapply(1:100, function(s) {
    set.seed(s)
    d <- changing_spread(200L, 0)
    .propensity_spread_check(d$x - 0.6 * d$z[, 1L], d$z,
                             .propensity_bins(d$z[, 1L], 40L, 5L))
  }, numeric(1L))
  expect_lte(sum(p <= 0.05), 13L)
})

test_that("the spread is not checked for x with two values", {
  set.seed(13L)
  d <- confounded_binary(200L)
  res <- .propensity_groups(d$x, d$z, .propensity_score(d$x, d$z))
  expect_identical(res$spread_p_value, NA_real_)
  expect_identical(res$verdict, "accepted")
})

test_that("split_ratio is ignored with a warning and all rows are tested", {
  set.seed(14L)
  z <- matrix(stats::rnorm(240L), 120L, 2L)
  x <- 0.3 * z[, 1L] + stats::rnorm(120L)
  y <- z[, 2L] + stats::rnorm(120L)
  expect_warning(
    old <- quiet(bd_hsic_test(x, y, z, n_permutations = 19L, seed = 1L,
                              split_ratio = 0.5)),
    class = "kernR_split_ratio_deprecated"
  )
  new <- quiet(bd_hsic_test(x, y, z, n_permutations = 19L, seed = 1L))
  expect_identical(old$n, 120L)
  expect_length(old$weights, 120L)
  expect_identical(old$p_value, new$p_value)
})

test_that("the statistic does not depend on the permutation scheme", {
  set.seed(15L)
  z <- matrix(stats::rnorm(240L), 120L, 2L)
  x <- 0.3 * z[, 1L] + stats::rnorm(120L)
  y <- z[, 2L] + stats::rnorm(120L)
  statistic <- function(...) {
    quiet(bd_hsic_test(x, y, z, seed = 1L, ...))$statistic
  }
  expect_identical(statistic(n_permutations = 19L),
                   statistic(n_permutations = 19L, permutation = "naive"))
  expect_identical(statistic(n_permutations = 19L),
                   statistic(n_permutations = 0L))
})
