#' Hierarchical Kernel Causal Test
#'
#' Extends bd-HSIC and DR-DATE/DR-DETT to hierarchical (nested/clustered)
#' data by decomposing the test statistic into within-cluster and
#' between-cluster components.
#'
#' @param y Numeric vector or matrix. Outcome.
#' @param treatment Treatment variable (binary for DR tests, any for bd-HSIC).
#' @param covariates Numeric matrix of confounders.
#' @param cluster_id Factor or integer vector identifying clusters.
#' @param method Character. `"dr-date"` (default), `"dr-dett"`, or `"bd-hsic"`.
#' @param kernel_y Kernel specification for outcomes.
#' @param n_permutations Integer. Number of permutations. Default is 500.
#' @param weight_method Character. How to weight the within- and
#'   between-cluster parts after each is standardised (see Details):
#'   `"equal"` (default, 0.5 each), `"icc"` (the between part gets the share
#'   of treatment variance that lies between clusters, so it counts for
#'   little when treatment is assigned within clusters), or
#'   `"within_only"`.
#' @param seed Integer or `NULL`. Passed to [set.seed()] once, before any
#'   draw; the RNG kind in use is not changed (the default is
#'   Mersenne-Twister).
#' @param verbose Logical.
#' @param ... Additional arguments passed to the underlying test. Do not
#'   pass `cross_fit` or `n_folds`: within-cluster sub-tests are always
#'   fit in-sample, as the top-level within-cluster permutation supplies
#'   the calibration.
#'
#' @return An object of class `"kernel_test_result"` with an additional
#'   `hierarchical` list: `n_clusters`; `within_stats` (one per cluster,
#'   `NA` for skipped or failed clusters); `within_stat` and `within_null`
#'   (the size-weighted average and its permutation draws); `between_stat`
#'   and `between_null` (the between-cluster HSIC and its draws, `NA` when
#'   the part is dropped); `between_dropped`; `weight_method`.
#'
#' @details
#' For clustered data (e.g., patients within hospitals, plots within
#' farms), standard kernel tests may have inflated type I error because
#' observations within the same cluster are not independent.
#'
#' This function decomposes the test into:
#' - **Within-cluster**: size-weighted average of the within-cluster test
#'   statistics (treatment effects within each cluster). Its null permutes
#'   treatment within clusters.
#' - **Between-cluster**: biased HSIC between the cluster-mean treatment
#'   (Gaussian kernel, median-heuristic bandwidth) and the cluster mean
#'   embeddings of the outcome (treatment effects across clusters). It
#'   serves binary and continuous treatments alike. Its null permutes the
#'   cluster-mean treatments across clusters.
#'
#' Each permutation draw permutes treatment within clusters and,
#' independently, the cluster-mean treatments across clusters. Each part is
#' centred and scaled by the mean and standard deviation of its observed
#' value pooled with its draws; the combined statistic is their weighted
#' sum, with weights from `weight_method`. The RNG is used for the
#' within-cluster draws first and the between-cluster draws second.
#'
#' The test is valid for the null hypothesis of no treatment effect at
#' either level when clusters are exchangeable with respect to treatment
#' assignment (cluster-randomised designs, or no cluster-level
#' confounding). Cluster-level covariates are not adjusted for. Each part's
#' null is exact under that assumption; the combined null drawn as above is
#' exact when the two parts are also independent of each other under the
#' null, which holds approximately when clusters differ by a shift in the
#' outcome and their within-cluster noise is alike. Clusters with fewer
#' than 30 rows are left out of the within-cluster part for both methods:
#' below that size the bd-HSIC sub-test failed in up to 17% of simulated
#' clusters and its effective-sample-size check could not fire. With fewer
#' than 5 clusters the between-cluster part has at most 24 distinct
#' permutations; it is then dropped with a warning and the p-value uses the
#' within-cluster part only. A within-cluster sub-test that fails inside a
#' permutation draw leaves that cluster out of the draw's average, and a
#' warning reports how many sub-tests and draws were affected.
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' n_clusters <- 20
#' n_per <- 30
#' n <- n_clusters * n_per
#' cluster_id <- rep(1:n_clusters, each = n_per)
#'
#' # Cluster-level random effects
#' cluster_effect <- rnorm(n_clusters, sd = 1)[cluster_id]
#' x <- matrix(rnorm(n * 2), n, 2)
#' t <- rbinom(n, 1, plogis(0.3 * x[, 1]))
#' y <- 0.5 * t + cluster_effect + x[, 1] + rnorm(n)
#'
#' result <- hierarchical_test(y, t, x, cluster_id,
#'   method = "dr-date",
#'   n_permutations = 100,
#'   seed = 1
#' )
#' print(result)
#' }
#'
#' @family causal association tests
#' @export
hierarchical_test <- function(y, treatment, covariates, cluster_id,
                              method = c("dr-date", "dr-dett", "bd-hsic"),
                              kernel_y = kernel_spec(),
                              n_permutations = 500L,
                              weight_method = c("equal", "icc", "within_only"),
                              seed = NULL,
                              verbose = FALSE,
                              ...) {
  cl <- match.call()
  method <- match.arg(method)
  weight_method <- match.arg(weight_method)

  y <- validate_input(y, "y")
  covariates <- validate_input(covariates, "covariates")
  n <- nrow(y)
  cluster_id <- as.factor(cluster_id)
  clusters <- levels(cluster_id)
  n_clust <- length(clusters)

  if (n_clust < 3) {
    stop("At least 3 clusters are required.", call. = FALSE)
  }

  if (!is.null(seed)) set.seed(seed)

  kernel_y <- resolve_bandwidth(kernel_y, y)

  # Within-cluster statistics. Sub-tests run in-sample (cross_fit = FALSE);
  # the top-level within-cluster permutation supplies the calibration.
  # Sub-tests need at least 30 observations per cluster (the standalone
  # `dr_*_test` minimum, also used for bd-hsic); smaller clusters are
  # skipped, not silently zeroed. `within_stats` stays NA for skipped or
  # failed clusters so they are excluded from the within-cluster average.
  min_cluster_n <- 30L
  within_stats <- rep(NA_real_, n_clust)
  within_n <- integer(n_clust)
  n_within_failed <- 0L
  first_within_err <- NULL

  for (j in seq_along(clusters)) {
    idx <- which(cluster_id == clusters[j])
    nj <- length(idx)
    within_n[j] <- nj

    if (nj < min_cluster_n) next  # too small for the within-cluster sub-test

    tryCatch(
      {
        if (method == "bd-hsic") {
          res_j <- bd_hsic_test(
            x = treatment[idx],
            y = y[idx, , drop = FALSE],
            z = covariates[idx, , drop = FALSE],
            kernel_y = kernel_y,
            n_permutations = 0L,
            ...
          )
        } else {
          test_fn <- if (method == "dr-date") dr_date_test else dr_dett_test
          res_j <- test_fn(
            y = y[idx, , drop = FALSE],
            treatment = treatment[idx],
            covariates = covariates[idx, , drop = FALSE],
            kernel_y = kernel_y,
            n_permutations = 0L,
            cross_fit = FALSE,
            ...
          )
        }
        within_stats[j] <- res_j$statistic
      },
      error = function(e) {
        n_within_failed <<- n_within_failed + 1L
        if (is.null(first_within_err)) {
          first_within_err <<- conditionMessage(e)
        }
      }
    )
  }

  # Surface skipped / failed within-cluster sub-tests rather than silently
  # dropping them.
  n_eligible <- sum(within_n >= min_cluster_n)
  if (n_eligible == 0L) {
    warning(sprintf(
      paste0(
        "No cluster met the minimum size (%d) for within-cluster %s ",
        "sub-tests; using the between-cluster component only."
      ),
      min_cluster_n, method
    ), call. = FALSE)
  } else if (n_within_failed > 0L) {
    if (n_within_failed >= n_eligible) {
      stop(sprintf(
        "All %d eligible clusters failed the within-cluster %s test (first error: %s).",
        n_eligible, method, first_within_err
      ), call. = FALSE)
    }
    warning(sprintf(
      paste0(
        "%d of %d within-cluster %s tests failed and were dropped from ",
        "the within-cluster average (first error: %s)."
      ),
      n_within_failed, n_eligible, method, first_within_err
    ), call. = FALSE)
  }

  # Between-cluster statistic: cluster-level mean embeddings
  Ky_full <- kernel_matrix(y, kernel = kernel_y)

  # Compute cluster-level mean embedding kernel
  K_between <- matrix(0, n_clust, n_clust)
  for (j1 in seq_along(clusters)) {
    idx1 <- which(cluster_id == clusters[j1])
    for (j2 in j1:n_clust) {
      idx2 <- which(cluster_id == clusters[j2])
      K_between[j1, j2] <- mean(Ky_full[idx1, idx2])
      K_between[j2, j1] <- K_between[j1, j2]
    }
  }

  # Between-cluster statistic: HSIC between the cluster-mean treatment and
  # the cluster mean embeddings of y, for any treatment type. Clusters are
  # in level order, as in K_between.
  between_dropped <- n_clust < 5L
  if (between_dropped) {
    if (n_eligible == 0L) {
      stop(sprintf(paste0(
        "With %d clusters the between-cluster part is not used and no ",
        "cluster met the minimum size (%d) for the within-cluster part: ",
        "nothing to test."), n_clust, min_cluster_n), call. = FALSE)
    }
    warning(warningCondition(sprintf(paste0(
      "Only %d clusters: the between-cluster part has at most %d distinct ",
      "permutations and is dropped; the p-value uses the within-cluster ",
      "part only. It needs at least 5 clusters."), n_clust,
      factorial(n_clust)), class = "kernR_between_dropped"))
    between_stat <- NA_real_
  } else {
    tbar <- matrix(as.numeric(tapply(as.numeric(treatment), cluster_id, mean)))
    K_t <- kernel_matrix(tbar,
      kernel = resolve_bandwidth(kernel_spec(), tbar))
    between_stat <- hsic_stat_cpp(K_t, K_between)
  }

  # Within-cluster part: size-weighted average of the cluster statistics
  valid_within <- !is.na(within_stats)
  avg_within <- if (sum(valid_within) > 0) {
    weighted.mean(within_stats[valid_within], within_n[valid_within])
  } else {
    0
  }

  # Within-cluster null: permute treatment within clusters
  within_null <- numeric(n_permutations)
  n_perm_failed <- 0L
  n_draws_failed <- 0L
  for (p in seq_len(n_permutations)) {
    t_perm <- treatment
    for (j in seq_along(clusters)) {
      idx <- which(cluster_id == clusters[j])
      if (length(idx) > 1) {
        t_perm[idx] <- treatment[idx[sample.int(length(idx))]]
      }
    }

    # Recompute within stats
    perm_within <- rep(NA_real_, n_clust)
    for (j in seq_along(clusters)) {
      idx <- which(cluster_id == clusters[j])
      nj <- length(idx)
      if (nj < min_cluster_n) next

      tryCatch(
        {
          if (method == "bd-hsic") {
            res_j <- bd_hsic_test(
              x = t_perm[idx],
              y = y[idx, , drop = FALSE],
              z = covariates[idx, , drop = FALSE],
              kernel_y = kernel_y,
              n_permutations = 0L,
              ...
            )
          } else {
            test_fn <- if (method == "dr-date") dr_date_test else dr_dett_test
            res_j <- test_fn(
              y = y[idx, , drop = FALSE],
              treatment = t_perm[idx],
              covariates = covariates[idx, , drop = FALSE],
              kernel_y = kernel_y,
              n_permutations = 0L,
              cross_fit = FALSE,
              ...
            )
          }
          perm_within[j] <- res_j$statistic
        },
        error = function(e) {
          perm_within[j] <<- NA_real_
        }
      )
    }

    # A cluster that ran in the observed data but failed here is counted
    failed_here <- sum(is.na(perm_within) & valid_within)
    n_perm_failed <- n_perm_failed + failed_here
    n_draws_failed <- n_draws_failed + (failed_here > 0L)

    within_null[p] <- if (sum(!is.na(perm_within)) > 0) {
      weighted.mean(perm_within[!is.na(perm_within)],
        within_n[!is.na(perm_within)])
    } else {
      0
    }
  }

  if (n_perm_failed > 0L) {
    warning(warningCondition(sprintf(paste0(
      "%d within-cluster %s sub-tests failed in %d of %d permutation draws ",
      "(%.1f%%); each failed cluster was left out of that draw's ",
      "size-weighted average."), n_perm_failed, method, n_draws_failed,
      n_permutations, 100 * n_draws_failed / n_permutations),
      class = "kernR_within_failed_permutations"))
  }

  # Between-cluster null: permute the cluster-mean treatments across
  # clusters, independently of the within-cluster draws
  between_null <- rep(NA_real_, n_permutations)
  if (!between_dropped) {
    for (p in seq_len(n_permutations)) {
      pi_p <- sample.int(n_clust)
      between_null[p] <- hsic_stat_cpp(K_t[pi_p, pi_p, drop = FALSE],
        K_between)
    }
  }

  # Combine: each part centred and scaled by its observed value pooled
  # with its draws, so that neither part decides through its scale alone
  w_between <- if (between_dropped) 0 else switch(weight_method,
    equal = 0.5,
    icc = {
      # share of treatment variance between clusters: outcome variance
      # between clusters is cluster noise, not information on the effect
      var_between <- var(tapply(treatment, cluster_id, mean))
      var_total <- var(treatment)
      max(0, min(1, var_between / (var_total + 1e-10)))
    },
    within_only = 0
  )
  if (w_between == 0) {
    combined_stat <- avg_within
    null_dist <- within_null
  } else {
    z_within <- .standardise_part(avg_within, within_null)
    z_between <- .standardise_part(between_stat, between_null)
    combined_stat <- (1 - w_between) * z_within$obs +
      w_between * z_between$obs
    null_dist <- (1 - w_between) * z_within$draws +
      w_between * z_between$draws
  }

  p_value <- (1 + sum(null_dist >= combined_stat)) / (1 + n_permutations)

  structure(
    list(
      statistic = combined_stat,
      p_value = p_value,
      method = paste0("Hierarchical-", toupper(sub("-", "", method))),
      n = n,
      n_permutations = n_permutations,
      null_distribution = null_dist,
      ess = NA_real_,
      weights = NULL,
      kernel_x = NULL,
      kernel_y = kernel_y,
      call = cl,
      hierarchical = list(
        n_clusters = n_clust,
        within_stats = within_stats,
        within_stat = avg_within,
        within_null = within_null,
        between_stat = between_stat,
        between_null = between_null,
        between_dropped = between_dropped,
        weight_method = weight_method
      )
    ),
    class = "kernel_test_result"
  )
}

#' Centre and scale one part of the hierarchical statistic
#'
#' Uses the mean and standard deviation of the observed value pooled with
#' its permutation draws. The map is the same for all values and does not
#' depend on which one is observed, so the permutation p-value stays valid.
#' A part with no spread carries no information and maps to 0.
#'
#' @param obs Observed value.
#' @param draws Permutation draws.
#' @return List with `obs` and `draws` on the standardised scale.
#' @noRd
.standardise_part <- function(obs, draws) {
  pooled <- c(obs, draws)
  s <- if (length(pooled) > 1L) stats::sd(pooled) else 0
  if (s == 0) {
    return(list(obs = 0, draws = rep(0, length(draws))))
  }
  m <- mean(pooled)
  list(obs = (obs - m) / s, draws = (draws - m) / s)
}
