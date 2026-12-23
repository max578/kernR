# hierarchical_test(): the design read from the data, the within-cluster test
# against a direct call of bd_hsic_test(), input checks and output. The
# whole-cluster statistic is checked by hand in test-d4-fix.R.

# K clusters of m rows; treatment varies within every cluster.
make_within <- function(seed = 1L, K = 6L, m = 25L) {
  set.seed(seed)
  cl <- rep(seq_len(K), each = m)
  z <- matrix(stats::rnorm(2L * K * m), K * m, 2L)
  tt <- stats::rbinom(K * m, 1L, stats::plogis(0.3 * z[, 1L]))
  y <- 0.5 * tt + stats::rnorm(K)[cl] + z[, 1L] + stats::rnorm(K * m)
  list(y = y, treatment = tt, covariates = z, cluster_id = cl)
}

# The same rows with treatment set to one value per cluster.
make_whole <- function(...) {
  d <- make_within(...)
  d$treatment <- d$cluster_id %% 2
  d
}

designs <- list(within_cluster = make_within(), whole_cluster = make_whole())

run_h <- function(d, ..., n_permutations = 19L, seed = 1L) {
  hierarchical_test(d$y, d$treatment, d$covariates, d$cluster_id, ...,
                    n_permutations = n_permutations, seed = seed)
}

run_bd <- function(d, ..., n_permutations = 19L, seed = 1L) {
  bd_hsic_test(x = d$treatment, y = d$y, z = d$covariates,
               cluster_id = d$cluster_id, ...,
               n_permutations = n_permutations, seed = seed)
}

expect_same_test <- function(a, b) {
  for (field in c("statistic", "p_value", "null_distribution")) {
    expect_identical(a[[field]], b[[field]], info = field)
  }
}


# Treatment varies within clusters ---------------------------------------------

test_that("treatment varying within clusters gives the bd_hsic_test() result", {
  d <- designs$within_cluster
  r <- run_h(d, n_permutations = 49L, seed = 7L)
  direct <- run_bd(d, n_permutations = 49L, seed = 7L)

  expect_same_test(r, direct)
  expect_length(r$null_distribution, 49L)
  expect_identical(class(r), class(direct))
  same <- c("per_cluster_statistic", "permutation_scheme",
            "propensity_check", "ess", "n", "n_permutations")
  expect_identical(unclass(r)[same], unclass(direct)[same])

  expect_identical(r$method, "Hierarchical bd-HSIC (within clusters)")
  expect_identical(r$call[[1L]], quote(hierarchical_test))
  expect_mapequal(r$hierarchical, list(design = "within_cluster",
                                       n_clusters = 6L,
                                       n_constant_clusters = 0L))
})

test_that("a continuous treatment gives the bd_hsic_test() result", {
  d <- designs$within_cluster
  set.seed(2L)
  d$treatment <- 0.3 * d$covariates[, 1L] + stats::rnorm(length(d$y))
  r <- run_h(d)
  expect_same_test(r, run_bd(d))
  expect_identical(r$hierarchical$design, "within_cluster")
})

test_that("the DR tests stop when treatment varies within clusters", {
  for (method in c("dr-date", "dr-dett")) {
    e <- expect_error(run_h(designs$within_cluster, method = method),
                      class = "kernR_hierarchical_method_withdrawn")
    expect_match(conditionMessage(e), "bd-hsic", fixed = TRUE)
  }
})

test_that("an unknown method stops", {
  d <- designs$within_cluster
  expect_no_error(run_h(d, method = "bd-hsic"))
  expect_error(run_h(d, method = "hsic"))
  expect_error(run_h(d, method = c("bd-hsic", "dr-date")))
  expect_error(run_h(d, method = 1))
})

test_that("permutation = 'naive' stops and other arguments are passed on", {
  d <- designs$within_cluster
  expect_error(run_h(d, permutation = "naive"), "naive")

  default <- run_h(d)
  expect_identical(default$permutation_scheme, "propensity_within_cluster")

  within <- run_h(d, permutation = "within_cluster")
  expect_same_test(within, run_bd(d, permutation = "within_cluster"))
  expect_identical(within$permutation_scheme, "within_cluster")
  expect_false(identical(within$null_distribution, default$null_distribution))

  bins <- run_h(d, n_clusters = 2L)
  expect_same_test(bins, run_bd(d, n_clusters = 2L))
  expect_false(identical(bins$null_distribution, default$null_distribution))

  fixed <- kernel_spec("rbf", bandwidth = 0.3)
  narrow <- run_h(d, kernel_y = fixed)
  expect_same_test(narrow, run_bd(d, kernel_y = fixed))
  expect_false(identical(narrow$statistic, default$statistic))
})

test_that("clusters with one treatment value are counted in a warning", {
  d <- make_within(K = 7L)
  expect_no_warning(run_h(d), class = "kernR_constant_treatment_clusters")

  d$treatment[d$cluster_id %in% c(2L, 5L, 6L)] <- 1
  w <- expect_warning(r <- run_h(d),
                      class = "kernR_constant_treatment_clusters")
  expect_match(conditionMessage(w), "\\b3\\b")
  expect_match(conditionMessage(w), "\\b7\\b")
  expect_identical(r$hierarchical$design, "within_cluster")
  expect_equal(r$hierarchical$n_clusters, 7)
  expect_equal(r$hierarchical$n_constant_clusters, 3)
  expect_same_test(r, run_bd(d))
})

test_that("small clusters and two clusters run", {
  small <- make_within(K = 5L, m = 12L)
  expect_same_test(run_h(small), run_bd(small))

  two <- make_within(K = 2L, m = 25L)
  r <- run_h(two)
  expect_same_test(r, run_bd(two))
  expect_true(is.finite(r$p_value))
  expect_equal(r$hierarchical$n_clusters, 2)
})

test_that("a refused propensity model gives NA, as in bd_hsic_test()", {
  # Logit 6 tanh(2 z1 z2), an interaction the additive propensity model misses
  set.seed(4L)
  n <- 500L
  z <- matrix(stats::rnorm(2L * n), n, 2L)
  u <- tanh(2 * z[, 1L] * z[, 2L])
  d <- list(treatment = stats::rbinom(n, 1L, stats::plogis(6 * u)),
            y = u + stats::rnorm(n), covariates = z,
            cluster_id = rep(1:5, each = 100L))
  direct <- suppressWarnings(run_bd(d))
  expect_identical(direct$propensity_check, "refused")

  expect_warning(
    r <- withCallingHandlers(run_h(d), warning = function(w) {
      if (!inherits(w, "kernR_propensity_refused")) {
        invokeRestart("muffleWarning")
      }
    }),
    class = "kernR_propensity_refused"
  )
  expect_same_test(r, direct)
  expect_identical(r$p_value, NA_real_)
  expect_identical(r$propensity_check, "refused")
  expect_true(is_kernR_abstention(r))
})


# Treatment assigned to whole clusters -----------------------------------------

test_that("treatment constant in every cluster gives the whole-cluster test", {
  d <- designs$whole_cluster
  d$cluster_id <- c("f", "b", "d", "a", "e", "c")[d$cluster_id]
  r <- run_h(d)
  expect_s3_class(r, "kernel_test_result", exact = TRUE)
  expect_identical(r$method, "Hierarchical HSIC (whole clusters)")
  expect_identical(r$call[[1L]], quote(hierarchical_test))
  expect_equal(r$n, 150)
  # All 6! arrangements but the observed one
  expect_equal(r$n_permutations, 719)
  expect_length(r$null_distribution, 719L)
  expect_identical(r$ess, NA_real_)
  expect_null(r$weights)
  expect_null(r$kernel_x)
  expect_s3_class(r$kernel_y, "kernel_spec")

  h <- r$hierarchical
  expect_setequal(names(h), c("design", "n_clusters", "cluster_treatment",
                              "assumption", "min_p_value", "exact"))
  expect_identical(h$design, "whole_cluster")
  expect_equal(h$n_clusters, 6)
  expect_equal(h$cluster_treatment,
               c(a = 0, b = 0, c = 0, d = 1, e = 1, f = 1))
  expect_identical(h$assumption,
                   "no cluster-level confounding; covariates are not used")
  expect_true(h$exact)
})

test_that("fewer than 5 whole clusters stop and 5 run", {
  e <- expect_error(run_h(make_whole(K = 4L)),
                    class = "kernR_too_few_clusters")
  expect_match(conditionMessage(e), "\\b4\\b")
  expect_match(conditionMessage(e), "\\b24\\b")
  expect_error(run_h(make_whole(K = 2L)), class = "kernR_too_few_clusters")

  r <- run_h(make_whole(K = 5L))
  expect_true(is.finite(r$p_value))
  expect_equal(r$hierarchical$n_clusters, 5)
})

test_that("arguments of bd_hsic_test() stop for whole clusters", {
  d <- designs$whole_cluster
  expect_error(run_h(d, n_clusters = 10L), "n_clusters")
  expect_error(run_h(d, permutation = "within_cluster"), "permutation")
  e <- expect_error(run_h(d, density_ratio = "logistic", alpha = 0.1))
  expect_match(conditionMessage(e), "density_ratio")
  expect_match(conditionMessage(e), "alpha")
})

test_that("method makes no difference for whole clusters", {
  d <- designs$whole_cluster
  default <- run_h(d)
  for (method in c("dr-date", "dr-dett")) {
    r <- run_h(d, method = method)
    expect_same_test(r, default)
    expect_identical(r$method, default$method)
  }
})


# Both designs -----------------------------------------------------------------

test_that("weight_method stops in both designs, before any other error", {
  for (d in designs) {
    for (weight in c("equal", "icc", "within_only")) {
      expect_error(run_h(d, weight_method = weight),
                   class = "kernR_weight_method_removed")
    }
    expect_error(run_h(d, weight_method = "icc", method = "dr-date"),
                 class = "kernR_weight_method_removed")
    expect_error(run_h(d, weight_method = "icc", method = "none"),
                 class = "kernR_weight_method_removed")
    expect_error(run_h(d, weight_method = "icc", permutation = "naive"),
                 class = "kernR_weight_method_removed")
    d$y[1L] <- NA
    expect_error(run_h(d, weight_method = "icc"),
                 class = "kernR_weight_method_removed")
  }
  expect_error(run_h(make_whole(K = 3L), weight_method = "icc"),
               class = "kernR_weight_method_removed")
})

test_that("weight_method in its former eighth position stops", {
  # The eighth argument is now `seed`
  eighth <- function(d, value) {
    hierarchical_test(d$y, d$treatment, d$covariates, d$cluster_id,
                      "bd-hsic", kernel_spec(), 19L, value)
  }
  for (d in designs) {
    for (weight in c("equal", "icc", "within_only")) {
      expect_error(eighth(d, weight), class = "kernR_weight_method_removed")
    }
    expect_same_test(eighth(d, 3L), run_h(d, seed = 3L))
  }
})

test_that("a treatment with one value overall stops", {
  d <- designs$whole_cluster
  d$treatment <- rep(1, length(d$y))
  expect_error(run_h(d), "treatment")
})

test_that("missing values and disagreeing lengths stop", {
  for (d in designs) {
    expect_no_error(run_h(d))
    for (arg in c("y", "treatment", "covariates", "cluster_id")) {
      bad <- d
      bad[[arg]][3L] <- NA
      expect_error(run_h(bad), info = paste("NA in", arg))

      bad <- d
      bad[[arg]] <- if (arg == "covariates") {
        d[[arg]][-1L, ]
      } else {
        d[[arg]][-1L]
      }
      expect_error(run_h(bad), info = paste("short", arg))
    }
    bad <- d
    bad$treatment <- cbind(d$treatment, d$treatment)
    expect_error(run_h(bad))
    bad$treatment <- as.character(d$treatment)
    expect_error(run_h(bad))
  }
})

test_that("one changed row moves the design from whole to within clusters", {
  d <- designs$whole_cluster
  expect_no_warning(r <- run_h(d))
  expect_identical(r$hierarchical$design, "whole_cluster")

  d$treatment[1L] <- 1 - d$treatment[1L]
  classes <- character()
  r <- withCallingHandlers(run_h(d), warning = function(w) {
    classes <<- c(classes, class(w))
    invokeRestart("muffleWarning")
  })
  expect_true("kernR_constant_treatment_clusters" %in% classes)
  expect_identical(r$hierarchical$design, "within_cluster")
  expect_equal(r$hierarchical$n_constant_clusters, 5)
})

test_that("the same seed gives the same result and keeps the RNG kind", {
  old <- RNGkind("Wichmann-Hill")
  on.exit(RNGkind(old[1L], old[2L], old[3L]))
  kind <- RNGkind()
  for (d in designs) {
    r <- run_h(d, seed = 5L)
    expect_identical(RNGkind(), kind)
    expect_same_test(run_h(d, seed = 5L), r)
  }
})

test_that("another seed changes the within-cluster test only", {
  d <- designs$within_cluster
  expect_false(identical(run_h(d, seed = 6L)$null_distribution,
                         run_h(d, seed = 5L)$null_distribution))
  # All permutations of the 6 clusters are used
  d <- designs$whole_cluster
  expect_same_test(run_h(d, seed = 6L), run_h(d, seed = 5L))
})

test_that("the type of cluster_id does not change the result", {
  for (d in designs) {
    id <- d$cluster_id
    r <- run_h(d)
    for (same in list(as.character(id), factor(id), factor(id, 0:8))) {
      d$cluster_id <- same
      r2 <- run_h(d)
      expect_same_test(r2, r)
      expect_equal(r2$hierarchical$n_clusters, 6)
    }
  }
})

test_that("y may be a vector, a one-column matrix or a two-column matrix", {
  for (d in designs) {
    r <- run_h(d)
    y <- d$y
    d$y <- matrix(y)
    expect_same_test(run_h(d), r)
    d$y <- cbind(y, rev(y))
    r2 <- run_h(d)
    expect_true(is.finite(r2$p_value))
    expect_false(identical(r2$statistic, r$statistic))
  }
})

test_that("nothing is printed or messaged by default", {
  for (d in designs) expect_silent(run_h(d))
})

test_that("verbose says when all permutations are used", {
  said <- function(K) {
    capture_messages(run_h(make_whole(K = K, m = 10L), verbose = TRUE))
  }
  expect_match(said(7L), "all permutations", all = FALSE)
  expect_no_match(said(8L), "all permutations")
  expect_match(said(8L), "\\b19 permutations", all = FALSE)
})

test_that("print and summary show the design and its assumption", {
  extra <- "Clusters:|Assumes:|Smallest p:"
  within <- run_h(designs$within_cluster)
  whole <- run_h(designs$whole_cluster)
  plain <- run_bd(designs$within_cluster)

  shown <- utils::capture.output(print(within))
  expect_match(shown, "^Clusters: +6 \\(treatment varies within clusters\\)",
               all = FALSE)
  expect_length(grep(extra, shown), 1L)

  shown <- utils::capture.output(print(whole))
  expect_match(shown, paste0("^Clusters: +6 \\(treatment assigned to whole ",
                             "clusters, all permutations used\\)"),
               all = FALSE)
  expect_match(
    shown,
    "^Assumes: +no cluster-level confounding; covariates are not used",
    all = FALSE
  )
  # 6 clusters split 3 and 3: 2 / choose(6, 3)
  smallest <- function(value) {
    paste0("Smallest p: +", value,
           " \\(exact permutation p-value cannot be lower\\)")
  }
  expect_match(shown, smallest("0\\.1000"), all = FALSE)

  expect_length(grep(extra, utils::capture.output(print(plain))), 0L)

  shown <- utils::capture.output(summary(within))
  expect_match(shown, "Clusters: +6 \\(treatment varies", all = FALSE)
  expect_length(grep(extra, shown), 1L)
  shown <- utils::capture.output(summary(whole))
  expect_match(shown, "Clusters: +6 \\(treatment assigned", all = FALSE)
  expect_match(shown, "Assumes: +no cluster-level confounding", all = FALSE)
  expect_match(shown, smallest("0\\.1000"), all = FALSE)
  expect_length(grep(extra, utils::capture.output(summary(plain))), 0L)

  # 10 against 10: 2 / choose(20, 10), about 1e-5
  many <- run_h(make_whole(K = 20L, m = 5L))
  for (show in list(print, summary)) {
    shown <- utils::capture.output(show(many))
    expect_match(shown, smallest("< 0\\.0001"), all = FALSE)
    expect_no_match(grep("Smallest p:", shown, value = TRUE), "0.0000",
                    fixed = TRUE)
  }
})

test_that("print and summary say when all permutations are used", {
  line <- "^Clusters: +%d \\(treatment assigned to whole clusters%s\\)"
  for (show in list(print, summary)) {
    shown <- utils::capture.output(show(run_h(make_whole(K = 5L))))
    expect_match(shown, sprintf(line, 5L, ", all permutations used"),
                 all = FALSE)
    shown <- utils::capture.output(show(run_h(make_whole(K = 8L))))
    expect_match(shown, sprintf(line, 8L, ""), all = FALSE)
  }
})

test_that("a whole-cluster result without the field exact prints", {
  r <- run_h(designs$whole_cluster)
  used <- "all permutations used"
  expect_match(utils::capture.output(print(r)), used, all = FALSE)

  r$hierarchical$exact <- NULL
  shown <- utils::capture.output(print(r))
  expect_match(shown,
               "^Clusters: +6 \\(treatment assigned to whole clusters\\)",
               all = FALSE)
  expect_no_match(shown, used)
})

test_that("weight_method and the fields of the combined test are absent", {
  expect_false("weight_method" %in% names(formals(hierarchical_test)))
  for (d in designs) {
    h <- run_h(d)[["hierarchical"]]
    for (field in c("within_stats", "within_stat", "within_null",
                    "between_stat", "between_null", "between_dropped",
                    "weight_method")) {
      expect_null(h[[field]], info = field)
    }
  }
})
