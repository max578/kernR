#' Hierarchical Kernel Causal Test
#'
#' Tests for a treatment effect in clustered data, such as patients within
#' hospitals or plots within farms. The level at which treatment was assigned
#' decides which test runs, and it is read from the data. When treatment varies
#' within at least one cluster, `y` is permuted within clusters. When every
#' cluster holds a single treatment value, whole clusters are permuted.
#' Treatment values closer than 1e-8 of their overall range count as equal.
#'
#' @param y Numeric vector or matrix. Outcome.
#' @param treatment Numeric vector with one value per row. Two-valued or
#'   continuous.
#' @param covariates Numeric matrix, data.frame, or data.table. Confounders.
#'   They are adjusted for when treatment varies within clusters. They are not
#'   used when treatment is assigned to whole clusters.
#' @param cluster_id Vector with one value per row identifying the clusters.
#' @param method Character. `"bd-hsic"` (default) is the only test that runs
#'   when treatment varies within clusters. `"dr-date"` and `"dr-dett"` were
#'   withdrawn there in 0.14.0 and stop with an error of class
#'   `kernR_hierarchical_method_withdrawn`. The argument is not used when
#'   treatment is assigned to whole clusters.
#' @param kernel_y Kernel specification for outcomes. Default is RBF with
#'   median heuristic.
#' @param n_permutations Integer. Number of permutations. Default is 500. Not
#'   used when treatment is assigned to 5 to 7 whole clusters.
#' @param seed Integer or `NULL`. Passed to [set.seed()] once, before any
#'   draw. The RNG kind in use is not changed. With 5 to 7 whole clusters it
#'   matters only above 2,500 rows (see the section on whole clusters).
#' @param verbose Logical. Print progress. Default is `FALSE`.
#' @param ... Further arguments of [bd_hsic_test()], for example
#'   `density_ratio`, when treatment varies within clusters.
#'   `permutation = "naive"` is refused, because it permutes rows across
#'   clusters. When treatment is assigned to whole clusters, any further
#'   argument is an error. `weight_method` was removed in 0.14.0 and stops with
#'   an error of class `kernR_weight_method_removed`.
#'
#' @section Treatment varies within clusters:
#' The test is [bd_hsic_test()] with `cluster_id`. By default `y` is permuted
#' among rows of the same cluster with similar propensity scores, as described
#' in the section Permutation groups of [bd_hsic_test()]. When the propensity
#' model is refused there, `p_value` is `NA` here too.
#'
#' Clusters that hold a single treatment value carry no information about the
#' effect. If there are any, a warning of class
#' `kernR_constant_treatment_clusters` gives their number. If treatment was
#' meant to be assigned to whole clusters, check the data: every cluster must
#' then hold a single value.
#'
#' @section Treatment assigned to whole clusters:
#' The statistic is the HSIC between the treatment values of the clusters and
#' the distributions of `y` in the clusters, each represented by its kernel
#' mean. The p-value comes from permuting the treatment values across clusters.
#'
#' With 5 to 7 clusters every permutation of the clusters is used and the
#' p-value is exact. `n_permutations` is not used and the result does not
#' depend on `seed`, with one exception: with more than 2,500 rows the median
#' bandwidth of `y` is found from a random subset of the rows, which `seed`
#' fixes. With 8 or more clusters, `n_permutations` permutations are drawn at
#' random and the reported p-value estimates the exact one.
#'
#' The test assumes no cluster-level confounding, as in a cluster-randomised
#' design. It does not adjust for any covariate. Clusters are permuted freely,
#' so pairing or stratification of the clusters is not used.
#'
#' At least 5 clusters are required. With fewer the function stops with an error
#' of class `kernR_too_few_clusters`. With few clusters and a two-valued
#' treatment the p-value cannot become small. The exact permutation p-value is
#' at least the share of cluster permutations that leave the assignment
#' unchanged or, when both treatment values are equally frequent, swap them.
#' For 5 clusters, 2 treated and 3 not, this share is 0.1, and the p-value
#' cannot be lower. The result prints this bound as `Smallest p`.
#'
#' @return An object of class `"kernel_test_result"` with an additional list
#'   `hierarchical`.
#'
#'   When treatment varies within clusters, the object is the result of
#'   [bd_hsic_test()], including `per_cluster_statistic`, and `hierarchical`
#'   holds:
#'   \describe{
#'     \item{design}{`"within_cluster"`.}
#'     \item{n_clusters}{Number of clusters.}
#'     \item{n_constant_clusters}{Number of clusters with a single treatment
#'       value.}
#'   }
#'
#'   When treatment is assigned to whole clusters, the object holds
#'   `statistic`, `p_value`, `method`, `n`, `n_permutations`,
#'   `null_distribution`, `kernel_y` and `call`. Its `ess` is `NA`, and
#'   `weights` and `kernel_x` are `NULL`. With `K` clusters, 5 to 7,
#'   `n_permutations` is `factorial(K) - 1`, because the observed arrangement
#'   is counted separately. `hierarchical` holds:
#'   \describe{
#'     \item{design}{`"whole_cluster"`.}
#'     \item{n_clusters}{Number of clusters.}
#'     \item{cluster_treatment}{Treatment value of each cluster, named by
#'       cluster.}
#'     \item{assumption}{The assumption of the test, as text.}
#'     \item{min_p_value}{Lower bound for the exact permutation p-value: the
#'       share of cluster permutations that leave all distances between the
#'       treatment values of the clusters unchanged. With 5 to 7 clusters the
#'       reported p-value is never below it. With 8 or more, the reported
#'       p-value is estimated from `n_permutations` draws: it can fall below
#'       this bound, and it is never below `1 / (n_permutations + 1)`.}
#'     \item{exact}{`TRUE` when every permutation of the clusters was used (5
#'       to 7 clusters), `FALSE` when permutations were drawn.}
#'   }
#'
#' @references
#' Hu, R., Sejdinovic, D., & Evans, R. J. (2024). A kernel test for
#' causal association via noise contrastive backdoor adjustment. *JMLR*,
#' 25(160), 1-56.
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' n_clusters <- 10
#' n_per <- 20
#' n <- n_clusters * n_per
#' cluster_id <- rep(seq_len(n_clusters), each = n_per)
#' cluster_effect <- rnorm(n_clusters)[cluster_id]
#' x <- matrix(rnorm(n * 2), n, 2)
#'
#' # Treatment varies within clusters
#' t_within <- rbinom(n, 1, plogis(0.3 * x[, 1]))
#' y <- t_within + cluster_effect + x[, 1] + rnorm(n)
#' hierarchical_test(y, t_within, x, cluster_id,
#'   n_permutations = 100, seed = 1
#' )
#'
#' # Treatment assigned to whole clusters
#' t_whole <- sample(rep(0:1, length.out = n_clusters))[cluster_id]
#' y <- 2 * t_whole + cluster_effect + rnorm(n)
#' hierarchical_test(y, t_whole, x, cluster_id,
#'   n_permutations = 100, seed = 1
#' )
#' }
#'
#' @family causal association tests
#' @export
hierarchical_test <- function(y, treatment, covariates, cluster_id,
                              method = "bd-hsic",
                              kernel_y = kernel_spec(),
                              n_permutations = 500L,
                              seed = NULL,
                              verbose = FALSE,
                              ...) {
  cl <- match.call()
  # Up to 0.13.0 `weight_method` had the position that `seed` has now
  if ("weight_method" %in% ...names() ||
        isTRUE(seed %in% c("equal", "icc", "within_only"))) {
    stop(errorCondition(paste0(
      "hierarchical_test(): `weight_method` was removed in kernR 0.14.0. The ",
      "within-cluster and between-cluster parts are no longer combined: the ",
      "design decides which test runs. Treatment that varies within clusters ",
      "is tested within clusters, as \"within_only\" did. Drop the argument."
    ), class = "kernR_weight_method_removed"))
  }
  if (!is.character(method) || length(method) != 1L ||
        !method %in% c("bd-hsic", "dr-date", "dr-dett")) {
    stop("`method` must be one of \"bd-hsic\", \"dr-date\" or \"dr-dett\".",
         call. = FALSE)
  }

  y <- validate_input(y, "y")
  covariates <- validate_input(covariates, "covariates")
  treatment <- validate_input(treatment, "treatment")
  n <- nrow(y)
  if (ncol(treatment) != 1L) {
    stop("`treatment` must have one column.", call. = FALSE)
  }
  if (nrow(treatment) != n || nrow(covariates) != n ||
        length(cluster_id) != n) {
    stop("`y`, `treatment`, `covariates` and `cluster_id` must have the same ",
         "number of observations.", call. = FALSE)
  }
  if (anyNA(cluster_id)) {
    stop("`cluster_id` contains missing values.", call. = FALSE)
  }
  treatment <- treatment[, 1L]
  cluster_id <- droplevels(as.factor(cluster_id))

  if (length(unique(treatment)) == 1L) {
    stop("`treatment` has a single value: there is nothing to test.",
         call. = FALSE)
  }

  # Treatment on a 0 to 1 scale; gaps below 1e-8 are floating-point noise
  level <- (treatment - min(treatment)) / diff(range(treatment))
  cluster_levels <- split(level, cluster_id)
  constant <- vapply(cluster_levels, function(values) {
    diff(range(values)) < 1e-8
  }, logical(1L))
  result <- if (all(constant)) {
    .whole_cluster_test(
      y = y, treatment = treatment, cluster_id = cluster_id,
      cluster_level = vapply(cluster_levels, `[`, numeric(1L), 1L),
      kernel_y = kernel_y, n_permutations = n_permutations, seed = seed,
      verbose = verbose, ...
    )
  } else {
    .within_cluster_test(
      y = y, treatment = treatment, covariates = covariates,
      cluster_id = cluster_id, method = method, kernel_y = kernel_y,
      n_permutations = n_permutations, seed = seed, verbose = verbose,
      n_constant = sum(constant), ...
    )
  }
  result$call <- cl
  result
}

#' Test of a treatment that varies within clusters
#'
#' @inheritParams hierarchical_test
#' @param n_constant Number of clusters with a single treatment value.
#' @return The [bd_hsic_test()] result with the element `hierarchical`.
#' @noRd
#' @keywords internal
.within_cluster_test <- function(y, treatment, covariates, cluster_id, method,
                                 kernel_y, n_permutations, seed, verbose,
                                 n_constant, ...) {
  if (method != "bd-hsic") {
    stop(errorCondition(paste0(
      "hierarchical_test(): method = \"", method, "\" was withdrawn in kernR ",
      "0.14.0 for treatment that varies within clusters. It rejected a true ",
      "null hypothesis far too often when a covariate drove treatment within ",
      "clusters. Use method = \"bd-hsic\" (the default), which runs ",
      "bd_hsic_test(cluster_id = )."
    ), class = "kernR_hierarchical_method_withdrawn"))
  }
  # bd_hsic_test() accepts abbreviations of the argument and of its value
  dots <- list(...)
  scheme <- dots[!is.na(pmatch(names(dots), "permutation"))]
  if (length(scheme) == 1L && identical(pmatch(scheme[[1L]], "naive"), 1L)) {
    stop("permutation = \"naive\" permutes rows across clusters, which a ",
         "clustered design does not allow. Use \"auto\" or ",
         "\"within_cluster\".", call. = FALSE)
  }

  n_clusters <- nlevels(cluster_id)
  if (n_constant > 0L) {
    warning(warningCondition(paste0(
      "hierarchical_test(): treatment has a single value in ", n_constant,
      " of ", n_clusters, " clusters. They carry no information about ",
      "the effect, so the result rests on the others. If treatment was ",
      "assigned to whole clusters, every cluster must hold a single value."
    ), class = "kernR_constant_treatment_clusters"))
  }

  result <- bd_hsic_test(
    x = treatment, y = y, z = covariates, kernel_y = kernel_y,
    n_permutations = n_permutations, seed = seed, verbose = verbose,
    cluster_id = cluster_id, ...
  )
  result$method <- "Hierarchical bd-HSIC (within clusters)"
  result$hierarchical <- list(
    design = "within_cluster",
    n_clusters = n_clusters,
    n_constant_clusters = n_constant
  )
  result
}

#' Test of a treatment assigned to whole clusters
#'
#' @inheritParams hierarchical_test
#' @param cluster_level Treatment of each cluster on the 0 to 1 scale.
#' @return A `"kernel_test_result"` with the element `hierarchical`.
#' @noRd
#' @keywords internal
.whole_cluster_test <- function(y, treatment, cluster_id, cluster_level,
                                kernel_y, n_permutations, seed, verbose, ...) {
  if (...length() > 0L) {
    unused <- methods::allNames(list(...))
    unused[unused == ""] <- "(unnamed)"
    stop("Arguments not used when treatment is assigned to whole clusters: ",
         paste(unused, collapse = ", "), ".", call. = FALSE)
  }
  n_clusters <- nlevels(cluster_id)
  if (n_clusters < 5L) {
    stop(errorCondition(paste0(
      "hierarchical_test(): treatment is assigned to whole clusters and there ",
      "are only ", n_clusters, " of them, with at most ",
      factorial(n_clusters), " distinct permutations. At least 5 clusters ",
      "are required."
    ), class = "kernR_too_few_clusters"))
  }

  exact <- n_clusters <= 7L
  if (exact) {
    n_permutations <- as.integer(factorial(n_clusters)) - 1L
  } else {
    n_permutations <- as.integer(n_permutations)
  }

  if (!is.null(seed)) set.seed(seed)

  kernel_y <- resolve_bandwidth(kernel_y, y)
  Ky <- kernel_matrix(y, kernel = kernel_y)
  rows <- split(seq_len(nrow(y)), cluster_id)
  K_between <- matrix(0, n_clusters, n_clusters)
  for (j1 in seq_len(n_clusters)) {
    for (j2 in j1:n_clusters) {
      K_between[j1, j2] <- mean(Ky[rows[[j1]], rows[[j2]]])
      K_between[j2, j1] <- K_between[j1, j2]
    }
  }
  # Equal entries make every statistic 0; rounding noise would break the ties
  if (diff(range(K_between)) <= 1e-12 * max(abs(K_between))) K_between[] <- 0

  cluster_treatment <- vapply(rows, function(idx) treatment[idx[1L]],
                              numeric(1L))
  # Clusters whose levels differ by floating-point noise share one dose
  by_level <- order(cluster_level)
  sorted <- cluster_level[by_level]
  group <- cumsum(c(TRUE, diff(sorted) >= 1e-8))
  first <- match(group, group)
  cluster_treatment[by_level] <- cluster_treatment[by_level][first]
  # A large offset in the raw doses would cost the kernel digits
  t_matrix <- matrix(0, n_clusters, 1L)
  t_matrix[by_level, 1L] <- sorted[first]
  K_t <- kernel_matrix(t_matrix,
    kernel = resolve_bandwidth(kernel_spec(), t_matrix))
  statistic <- hsic_stat_cpp(K_t, K_between)

  if (exact) {
    if (verbose) message("Using all permutations of the clusters...")
    # The first row is the observed arrangement
    all_perms <- .all_permutations(n_clusters)[-1L, , drop = FALSE]
  } else if (verbose) {
    message("Computing ", n_permutations, " permutations...")
  }
  null_dist <- numeric(n_permutations)
  for (p in seq_len(n_permutations)) {
    pi_p <- if (exact) all_perms[p, ] else sample.int(n_clusters)
    null_dist[p] <- hsic_stat_cpp(K_t[pi_p, pi_p, drop = FALSE], K_between)
  }

  # Share of cluster permutations that leave K_t unchanged: those that keep
  # every value and, for a symmetric assignment, those that reflect the values
  counts <- tabulate(group)
  values <- as.vector(tapply(sorted, group, mean))
  symmetric <- identical(counts, rev(counts)) &&
    isTRUE(all.equal(values + rev(values), rep(1, length(values)),
                     tolerance = 1e-8))
  p_same <- exp(sum(lfactorial(counts)) - lfactorial(n_clusters)) *
    (1 + symmetric)

  structure(
    list(
      statistic = statistic,
      p_value = .permutation_p_value(null_dist, statistic),
      method = "Hierarchical HSIC (whole clusters)",
      n = nrow(y),
      n_permutations = n_permutations,
      null_distribution = null_dist,
      ess = NA_real_,
      weights = NULL,
      kernel_x = NULL,
      kernel_y = kernel_y,
      call = NULL,
      hierarchical = list(
        design = "whole_cluster",
        n_clusters = n_clusters,
        cluster_treatment = cluster_treatment,
        assumption = "no cluster-level confounding; covariates are not used",
        min_p_value = p_same,
        exact = exact
      )
    ),
    class = "kernel_test_result"
  )
}

#' All permutations of `1:k`
#'
#' @param k Integer, at most 7.
#' @return Integer matrix with one permutation per row, the identity first.
#' @noRd
#' @keywords internal
.all_permutations <- function(k) {
  if (k == 1L) return(matrix(1L))
  shorter <- .all_permutations(k - 1L)
  do.call(rbind, lapply(seq_len(k), function(first) {
    unname(cbind(first, shorter + (shorter >= first)))
  }))
}
