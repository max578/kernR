#' Backdoor-HSIC Test for Causal Association
#'
#' Tests the do-null hypothesis H_0: p(y | do(x)) = p*(y) using a
#' kernel-based test with backdoor adjustment via density ratio
#' estimation. Detects causal associations including non-linear effects
#' that standard linear methods miss.
#'
#' @param x Numeric vector or matrix. Treatment variable.
#' @param y Numeric vector or matrix. Outcome variable.
#' @param z Numeric matrix, data.frame, or data.table. Confounders.
#' @param kernel_x Kernel specification for treatment space. Default is
#'   RBF with median heuristic.
#' @param kernel_y Kernel specification for outcome space. Default is
#'   RBF with median heuristic.
#' @param density_ratio Character. Method for density ratio estimation:
#'   `"logistic"` (default), `"ranger"`, `"xgboost"` or `"proxymix"`.
#'   `"rulsif"` was withdrawn in 0.14.0 and now stops with an error of
#'   class `kernR_rulsif_withdrawn`. The `"proxymix"` backend fits Gaussian-mixture proxies
#'   to the joint and product-of-marginals sample clouds via
#'   classical EM (Hoek & Elliott, 2024), giving a parametric
#'   alternative to NCE-based classifiers; useful for multimodal
#'   densities or when classifier calibration is unreliable. Requires
#'   the `proxymix` package (`>= 0.3.0`).
#' @param n_permutations Integer. Number of permutations for the null
#'   distribution. Default is 500.
#' @param n_clusters Integer. Largest number of propensity bins, in each
#'   cluster when `cluster_id` is supplied. Default is 40. A bin holds at
#'   least 5 rows, or 2 inside a cluster, so small samples get fewer bins.
#'   When the score takes no more values than there are bins, as with a few
#'   two-valued confounders, each value is a bin, however few its rows.
#' @param split_ratio Deprecated and ignored with a warning since 0.14.0: all
#'   rows are used for the fit and for the test.
#' @param alpha Not used. The result has a p-value and no verdict, so compare
#'   `p_value` with your own level.
#' @param seed Integer or `NULL`. Random seed for reproducibility.
#' @param verbose Logical. Print progress. Default is `FALSE`.
#' @param cluster_id Optional vector of length `nrow(x)` identifying
#'   design clusters (e.g. site, season, paddock, farm). Rows are then never
#'   permuted across clusters, and the propensity model gets a random intercept
#'   for them. For nested designs pass the innermost level. The result also
#'   carries a bd-HSIC computed inside each cluster.
#' @param permutation Character. Rows among which `y` is permuted:
#'   * `"auto"` (default): bins of the propensity score, inside each cluster
#'     when `cluster_id` is supplied. Needs `x` with one column.
#'   * `"within_cluster"`: whole clusters. Requires `cluster_id`. Use it when
#'     treatment was randomised inside the clusters.
#'   * `"naive"`: all rows. Use it only when `x` does not depend on `z`.
#' @param min_ess_fraction Numeric in `(0, 1)` or `0` / non-finite to
#'   disable. ESS-floor reliability gate (added 0.0.0.9013): if the
#'   weighted-HSIC effective sample size is below
#'   `min_ess_fraction * n`, a warning is emitted and
#'   `result$ess_warning` is `TRUE`. The default `0.1` (10%) is a
#'   conservative floor; tighten it for studies with strict reliability
#'   requirements.
#'
#' @section Permutation groups:
#' Under the null hypothesis `y` may be permuted only among rows with the same
#' distribution of `x` given `z`. The default groups rows by a propensity score,
#' the fitted value of `x` given `z` on the scale of the linear predictor. The
#' section *Propensity model* describes the fit, which is logistic when `x` has
#' two values.
#'
#' Score and weights are fitted on all rows, and all rows are tested (up to
#' 0.13.0 one half was used for each). The fits never use `y`. Since 0.15.0 the
#' score comes from a second, smoother version of the propensity model, which
#' follows chance in `x` less when there are many confounders. It uses random
#' folds, so the statistic also depends on `seed`. The weight is
#' `p*(x) / p(x | score)`, whatever the permutation scheme. For `x` with several
#' columns no score exists: the weight is `p*(x) / p(x | z)` and `permutation`
#' must be `"within_cluster"` or `"naive"`.
#'
#' Three checks look at the residuals of `x` from the propensity model:
#'
#' * their mean must not depend on `z`, which fails for example when the model
#'   misses an interaction;
#' * they must not follow `y` as `z` predicts it (the check guided by the
#'   outcome, for `y` with one column);
#' * their spread must not depend on `z` beyond the score (not checked for `x`
#'   with two values).
#'
#' The first two do not test the smoother fit that gives the score. They test the
#' less smooth one that [dr_date_test()] uses. They share a level of 5%: each refuses the model at a
#' p-value of 0.025 or less, or the first at 0.05 when `y` has several columns.
#' The third refuses it at 0.05 or less. The bins may then not group exchangeable
#' rows, and the test gives no verdict: `p_value` is `NA`, a warning of class
#' `kernR_propensity_refused` says why, and [is_kernR_abstention()] returns
#' `TRUE`. The checks can refuse a correct model: the third in about 5% of data
#' sets, the first two together in fewer.
#'
#' There is no verdict either when the rows are too few for the interactions
#' among the confounders (class `kernR_interactions_not_fitted`), or when a
#' two-valued `x` is almost certain from `z` for more than 60% of the rows, with
#' a fitted chance below 1% or above 99% (class `kernR_no_overlap`). The checks
#' and these two rules do not apply to `"within_cluster"` and `"naive"`, whose
#' validity rests on the design.
#'
#' This is not Algorithm 1 of Hu, Sejdinovic and Evans (2024), which clusters
#' the rows by conditional mean embeddings. Their Theorem 3 asks for groups of
#' rows with the same `p(x | z)`. For a two-valued `x` the propensity is that
#' distribution, so the bins approximate such groups when the propensity model
#' is right. For other `x` the score holds only the mean of `x` given `z`, and
#' the bins approximate such groups only if nothing else about `x` depends on
#' `z`. The third check looks for a changing spread and can miss a small one.
#'
#' The fitted density-ratio model is in `result$density_ratio_fit` (see
#' [fit_density_ratio()]).
#'
#' @inheritSection dr_date_test Propensity model
#'
#' @section proxymix fit-quality gate:
#' For `density_ratio = "proxymix"`, the backend surfaces a single
#' `fit_quality` verdict from its per-GMM convergence diagnostics. If a
#' mixture proxy fails to converge, the density-ratio weights are
#' unreliable; the test then emits a warning and sets
#' `result$density_ratio_warning = TRUE` (it is `FALSE` for a clean fit
#' and for all other backends). This mirrors the ESS-floor gate:
#' an untrustworthy verdict is flagged, never reported silently.
#'
#' @return An object of class `"kernel_test_result"`. When `cluster_id`
#'   is supplied, the result additionally carries:
#'   \describe{
#'     \item{cluster_id}{Integer cluster assignment.}
#'     \item{cluster_levels}{Character cluster labels.}
#'     \item{per_cluster_statistic}{Per-cluster weighted HSIC (stratified
#'       contributions); `NA` for clusters with one row.}
#'   }
#'   Every result carries `p_star_scale`, `p_star_fallback` and
#'   `r2_x_given_z` from the density-ratio fit: the scale of the
#'   reference density `p*`, the reason it was set to 1 if it was, and
#'   the squared correlation of `x` with its propensity score (with `z`, for
#'   several columns of `x`; see [fit_density_ratio()]). It also carries
#'   `weight_tail_k`, the Pareto shape of the largest weights (`NA` with fewer
#'   than 26 rows), and `weight_tail_warning`, `TRUE` when the heavy-tail
#'   warning was raised (see the section Strong confounding).
#'
#'   `p_value` is upper-tailed; `p_value_two_sided` doubles the smaller tail.
#'   `permutation_scheme` names the scheme used and `n_groups` counts its
#'   groups. `no_verdict` is `NULL` when there is a p-value, and otherwise the
#'   reason: `"interactions_not_fitted"`, `"no_overlap"` or
#'   `"propensity_refused"`. `propensity_check` is `"accepted"`, `"refused"` or,
#'   when one of the first two reasons applies, `"not_checked"`, with
#'   `propensity_check_p_value` (mean), `propensity_guided_p_value` (guided by
#'   the outcome, `NA` for `y` with several columns), `propensity_spread_p_value`
#'   (spread) and `propensity_reason`; they are `NULL` when no propensity score was asked
#'   for.
#'
#' @section Strong confounding:
#' For `x` with two values, more than 60% of fitted chances below 1% or above
#' 99% leave too few rows to compare, and the test gives no verdict (class
#' `kernR_no_overlap`). The rest of this section is about the weights.
#'
#' When `x` is largely predictable from `z`, a few rows can carry most of the
#' weight. For jointly Gaussian `x` and `z`, the weights have infinite variance
#' once `R^2(x | z)` reaches 0.25 if the reference density `p*` is the marginal
#' of `x`. The `"ranger"` and `"xgboost"` backends and binary `x` use the
#' marginal (`p_star_scale = 1`). The `"logistic"` and `"proxymix"` backends
#' rescale `p*` by an estimated constant `c`. A suitable `c` gives finite
#' variance while `R^2(x | z) < 0.5`. From 0.5 on no `c` does: `c` is then set
#' to 1 and `p_star_fallback` is `"r2_ge_half"`.
#'
#' `weight_tail_k` is the Pareto k-hat of the weights, computed as
#' in `loo::psis()` (Vehtari et al., 2024; Zhang and Stephens, 2009) from
#' the largest `ceiling(min(0.2 S, 3 sqrt(S)))` of the `S` weights. A tail
#' shape below 0.5 means finite variance. `weight_tail_k` is `NA` when
#' fewer than 6 weights fall in the tail (`S < 26`) or when all the weights
#' in the tail are equal. It is `Inf`, as in `loo::psis()`, when a quarter
#' or more of the tail is tied at its lowest value below larger weights, which
#' happens when a few weights carry nearly all the mass.
#'
#' `bd_hsic_test()` warns (class `kernR_weights_heavy_tail`, once per call),
#' sets `weight_tail_warning = TRUE`, and [is_kernR_abstention()] returns
#' `TRUE` for the result when any of these holds:
#'
#' * `weight_tail_k` is above 0.7, beyond which weighted estimates converge
#'   too slowly to be useful (Vehtari et al., 2024, section 3);
#' * `R^2(x | z)` is 0.5 or more, so the reference
#'   could not be rescaled (`p_star_fallback = "r2_ge_half"`);
#' * the upper one-sided 95% bound of `R^2(x | z)` is at least 0.5 when
#'   `p_star_scale < 1`, or at least 0.25 when `p_star_scale = 1`. The bound
#'   is `tanh(atanh(r) + qnorm(0.95) / sqrt(n - ncol(z) - 2))^2`, with `r` the
#'   square root of `r2_x_given_z` and `n` the number of rows: Fisher's z, an
#'   approximation when `z` has several columns. If `n <= ncol(z) + 2` the
#'   bound is 1. Binary `x` has no
#'   bound, so only the first two conditions apply to it.
#'
#' A p-value may still be returned but should not be trusted. `R^2(x | z)` here
#' is `r2_x_given_z` of the result, and the limits 0.25 and 0.5 hold for
#' Gaussian `x` and `z`. `conditional_hsic_test()` tests whether `y` depends on
#' `x` given `z`. It needs `x` to vary among rows with similar `z`, which fails
#' when `z` almost determines `x`.
#'
#' The effective sample size check (`min_ess_fraction`) is separate. With
#' infinite-variance weights the effective sample size is itself unstable,
#' and passing that check says little about heavy tails.
#'
#' @details
#' The bd-HSIC test (Hu, Sejdinovic & Evans, 2024) tests whether
#' treatment X has a causal effect on outcome Y after adjusting for
#' confounders Z via the backdoor criterion.
#'
#' The test works by:
#' 1. Estimating density ratios `w = p*(x) / p(x | z)` to reweight
#'    observational samples to the interventional distribution.
#' 2. Computing a weighted HSIC statistic between X and Y.
#' 3. Obtaining p-values by permuting Y inside groups of rows with similar
#'    `p(x | z)` (see the section Permutation groups).
#'
#' **Clustered designs.** In multi-site trials, paddock x season designs or
#' patient x hospital data, supplying `cluster_id` keeps cluster-level effects
#' in the null. Permuting across clusters can inflate the type I error when
#' cluster effects exist.
#'
#' Unlike PDS or Double ML, bd-HSIC can detect non-linear causal effects
#' (e.g., U-shaped relationships) where the treatment affects higher
#' moments of the outcome but not necessarily the mean.
#'
#' **Small samples.** The minimum sample size is 6. With two or more
#' confounders more rows are needed for a verdict (see the section Propensity
#' model), and below 10 rows without `cluster_id` there is a single permutation
#' group. Small-N field trials are
#' supported, but reliability is not guaranteed by size alone: the ESS-floor
#' gate (`min_ess_fraction`) will warn when a small or poorly-overlapping
#' sample yields a weighted statistic dominated by a handful of high-weight
#' points.
#'
#' @references
#' Hu, R., Sejdinovic, D., & Evans, R. J. (2024). A kernel test for
#' causal association via noise contrastive backdoor adjustment. *JMLR*,
#' 25(160), 1-56.
#'
#' Vehtari, A., Simpson, D., Gelman, A., Yao, Y., & Gabry, J. (2024).
#' Pareto smoothed importance sampling. *JMLR*, 25(72), 1-58.
#'
#' Zhang, J., & Stephens, M. A. (2009). A new and efficient estimation
#' method for the generalized Pareto distribution. *Technometrics*, 51,
#' 316-325.
#'
#' @examples
#' set.seed(42)
#' n <- 300
#' z <- matrix(rnorm(n * 2), n, 2)
#' x <- 0.5 * z[, 1] + rnorm(n)
#' y <- 0.5 * x + z[, 2] + rnorm(n, sd = 0.5)
#'
#' result <- bd_hsic_test(x, y, z, n_permutations = 200, seed = 1)
#' print(result)
#'
#' @family causal association tests
#' @export
bd_hsic_test <- function(x, y, z,
                         kernel_x = kernel_spec(),
                         kernel_y = kernel_spec(),
                         density_ratio = c("logistic", "ranger", "xgboost",
                                           "proxymix"),
                         n_permutations = 500L,
                         n_clusters = 40L,
                         split_ratio = NULL,
                         alpha = 0.05,
                         seed = NULL,
                         verbose = FALSE,
                         cluster_id = NULL,
                         permutation = c("auto", "within_cluster", "naive"),
                         min_ess_fraction = 0.1) {
  cl <- match.call()
  if (identical(density_ratio, "rulsif")) {
    stop(errorCondition(paste0(
      "bd_hsic_test(): density_ratio = \"rulsif\" was withdrawn in ",
      "kernR 0.14.0. Up to 0.13.0 it ignored the confounders z, and ",
      "estimated on (x, z) its weights were too small at the top of ",
      "their range and too large at the bottom in simulation. Use ",
      "\"logistic\", \"ranger\", \"xgboost\" or \"proxymix\"."
    ), class = "kernR_rulsif_withdrawn"))
  }
  density_ratio <- match.arg(density_ratio)
  permutation <- match.arg(permutation)
  n_permutations <- as.integer(n_permutations)
  if (!is.numeric(n_clusters) || length(n_clusters) != 1L ||
        !isTRUE(n_clusters >= 1)) {
    stop("`n_clusters` must be a single number, the largest number of ",
         "propensity bins.", call. = FALSE)
  }

  # Small-N floor (A2). The earlier hard floor of 20 observations blocked
  # legitimate small-N field trials (a handful of paddocks x seasons). The
  # floor of 6 keeps the kernel machinery well posed; the ESS-floor reliability
  # gate (below) surfaces the statistical risk a small sample carries rather
  # than refuse it outright.
  x <- validate_input(x, "x", min_n = 6)
  y <- validate_input(y, "y", min_n = 6)
  z <- validate_input(z, "z", min_n = 6)
  n <- nrow(x)

  if (nrow(y) != n || nrow(z) != n) {
    stop("`x`, `y`, and `z` must have the same number of observations.",
      call. = FALSE
    )
  }
  if (!is.null(cluster_id)) {
    if (length(cluster_id) != n) {
      stop("`cluster_id` length must match `nrow(x)`.", call. = FALSE)
    }
    cluster_id <- droplevels(as.factor(cluster_id))
    if (nlevels(cluster_id) < 2L) {
      stop("`cluster_id` must define at least 2 distinct clusters.",
           call. = FALSE)
    }
  }
  if (permutation == "within_cluster" && is.null(cluster_id)) {
    stop("permutation = \"within_cluster\" requires `cluster_id`.",
         call. = FALSE)
  }
  # A test without permutations returns the statistic only and needs no groups
  use_propensity <- permutation == "auto" && n_permutations > 0L
  if (use_propensity && ncol(x) > 1L) {
    stop(errorCondition(paste0(
      "bd_hsic_test(): `x` has ", ncol(x), " columns, and the default ",
      "permutation groups need a propensity score, which exists for one ",
      "column only. If rows are exchangeable within design clusters, supply ",
      "`cluster_id` with permutation = \"within_cluster\"; if they are ",
      "exchangeable throughout, use permutation = \"naive\"."
    ), class = "kernR_propensity_multicolumn_x"))
  }

  if (!is.null(split_ratio)) {
    warning(warningCondition(paste0(
      "bd_hsic_test(): `split_ratio` is deprecated and ignored since kernR ",
      "0.14.0. The density ratio is fitted on all rows, from `x` and `z` ",
      "alone, and all rows are tested."
    ), class = c("kernR_split_ratio_deprecated", "deprecatedWarning")))
  }

  if (!is.null(seed)) set.seed(seed)

  # The weight is p*(x) / p(x | score). For a two-valued x the score is
  # that law. For other x it is the mean only, hence the spread check. Several
  # columns have no score. The fits never see y, so all rows are used.
  propensity_fit <- if (ncol(x) == 1L) {
    .propensity_fit(x[, 1L], z, cluster_id, cross = TRUE)
  }
  adjust_for <- if (is.null(propensity_fit)) {
    z
  } else {
    matrix(propensity_fit$cross$score)
  }
  if (verbose) message("Fitting the density ratio on ", n, " obs...")
  dr_quality_warning <- FALSE
  dr_fit <- fit_density_ratio(x = x, z = adjust_for, method = density_ratio)
  # an unconverged mixture proxy makes the weights unreliable
  if (density_ratio == "proxymix" &&
      !is.null(dr_fit$fit_quality) && !isTRUE(dr_fit$fit_quality$ok)) {
    warning(
      "bd_hsic_test(): ", dr_fit$fit_quality$reason,
      ". The density-ratio weights are unreliable; the resulting ",
      "p-value is not a trustworthy verdict. Increase n, raise ",
      "proxymix_components, or switch the density_ratio backend.",
      call. = FALSE
    )
    dr_quality_warning <- TRUE
  }
  weights <- predict_density_ratio(dr_fit, new_x = x, new_z = adjust_for,
                                   type = "weight")

  ess <- effective_sample_size(weights)

  if (verbose) message("ESS: ", round(ess, 1), " / ", n)

  # ESS-floor reliability gate (0.0.0.9013). When ESS collapses
  # the weighted statistic is effectively driven by a handful of
  # points; surface this loudly rather than reporting a finite-but-
  # noisy p-value as if it were trustworthy.
  if (is.finite(min_ess_fraction) && min_ess_fraction > 0 &&
      ess < min_ess_fraction * n) {
    warning(
      "bd_hsic_test(): ESS (", round(ess, 1L), ") is below ",
      formatC(100 * min_ess_fraction, digits = 0, format = "f"),
      "% of n (", n, "). The weighted test statistic ",
      "is dominated by a small number of high-weight observations; ",
      "the resulting p-value is not a reliable verdict. Increase ",
      "n, switch density_ratio backend, or tighten the design.",
      call. = FALSE
    )
    ess_warning <- TRUE
  } else {
    ess_warning <- FALSE
  }

  # R^2 boundary of finite weight variance: 0.5 when c < 1, 0.25 when c = 1
  weight_tail_k <- .weight_tail_k(weights)
  r2_upper <- if (is.null(dr_fit$r2_x_given_z) ||
                  identical(dr_fit$p_star_fallback, "binary_x")) {
    NA_real_
  } else {
    .r2_upper_bound(dr_fit$r2_x_given_z, dr_fit$n_train, ncol(z))
  }
  r2_boundary <- if (isTRUE(dr_fit$p_star_scale < 1)) 0.5 else 0.25
  weight_tail_warning <- isTRUE(weight_tail_k > .weight_tail_k_max) ||
    identical(dr_fit$p_star_fallback, "r2_ge_half") ||
    isTRUE(r2_upper >= r2_boundary)
  if (weight_tail_warning) {
    .warn_heavy_tail(weight_tail_k, dr_fit$r2_x_given_z, r2_upper,
                     r2_boundary, dr_fit$p_star_fallback)
  }

  kernel_x <- resolve_bandwidth(kernel_x, x)
  kernel_y <- resolve_bandwidth(kernel_y, y)
  Kx <- kernel_matrix(x, kernel = kernel_x)
  Ky <- kernel_matrix(y, kernel = kernel_y)

  # Observed weighted HSIC
  stat_obs <- weighted_hsic_stat_cpp(Kx, Ky, weights)

  if (verbose) message("Computing ", n_permutations, " permutations...")

  # Permutation groups: the design first, propensity bins inside it
  cluster_int <- NULL
  per_cluster <- NULL
  if (!is.null(cluster_id)) {
    cluster_int <- as.integer(cluster_id)
    per_cluster <- vapply(split(seq_len(n), cluster_id), function(rows) {
      if (length(rows) < 2L) return(NA_real_)
      weighted_hsic_stat_cpp(
        Kx[rows, rows, drop = FALSE],
        Ky[rows, rows, drop = FALSE],
        weights[rows]
      )
    }, numeric(1L))
  }
  permutation_scheme <- if (permutation != "auto") {
    permutation
  } else if (is.null(cluster_id)) {
    "propensity"
  } else {
    "propensity_within_cluster"
  }
  propensity <- if (use_propensity) {
    .propensity_verdict(x[, 1L], z, propensity_fit, cluster_id,
                        max_bins = as.integer(n_clusters), y = y)
  }
  clusters <- switch(permutation,
    auto = propensity$groups,
    within_cluster = cluster_int,
    naive = rep(1L, n)
  )
  no_verdict <- propensity$no_verdict

  # Permutation null distribution and p-value, or no verdict
  if (!is.null(no_verdict)) {
    null_dist <- numeric(0)
    p_value <- NA_real_
    p_value_two_sided <- NA_real_
    propensity_reason <- if (no_verdict == "propensity_refused") {
      .propensity_refusal(propensity)
    }
    spread_failed <- identical(propensity$failed, "spread")
    .warn_no_verdict("bd_hsic_test", no_verdict, switch(
      no_verdict,
      interactions_not_fitted = .too_few_rows_text(n, z, propensity_fit),
      no_overlap = sprintf(
        paste0(
          ". For %.0f%% of the rows `z` decides almost with certainty which of ",
          "its two values `x` takes (a chance below 1%% or above 99%%), so too ",
          "few rows are left to compare. It may help to limit the question to ",
          "rows where both values occur. See the section 'Strong confounding' ",
          "in ?bd_hsic_test."
        ),
        100 * .propensity_certain(propensity_fit$cross)
      ),
      propensity_refused = paste0(
        ": ", propensity_reason, ". ",
        if (spread_failed) {
          paste(
            "The spread of `x` may change with `z`, or its noise may be skewed",
            "or heavy-tailed. A transformation of `x` may help."
          )
        } else {
          "Add interactions or transformed confounders as columns of `z`."
        }
      )
    ))
  } else {
    propensity_reason <- NULL
    null_dist <- if (n_permutations > 0L) {
      cluster_permutation_hsic(Kx, Ky, weights, clusters, n_permutations)
    } else {
      numeric(0)
    }
    p_value <- .permutation_p_value(null_dist, stat_obs)
    p_value_two_sided <- min(
      1, 2 * min(p_value, .permutation_p_value(-null_dist, -stat_obs))
    )
  }

  result <- structure(
    list(
      statistic = stat_obs,
      p_value = p_value,
      p_value_two_sided = p_value_two_sided,
      method = "bd-HSIC",
      n = n,
      n_permutations = n_permutations,
      null_distribution = null_dist,
      ess = ess,
      ess_fraction = ess / n,
      ess_warning = ess_warning,
      min_ess_fraction = min_ess_fraction,
      density_ratio_fit = dr_fit,
      density_ratio_warning = dr_quality_warning,
      p_star_scale = dr_fit$p_star_scale,
      p_star_fallback = dr_fit$p_star_fallback,
      r2_x_given_z = dr_fit$r2_x_given_z,
      weight_tail_k = weight_tail_k,
      weight_tail_warning = weight_tail_warning,
      weights = weights,
      kernel_x = kernel_x,
      kernel_y = kernel_y,
      permutation_scheme = permutation_scheme,
      n_groups = if (is.null(clusters)) NA_integer_ else max(clusters),
      no_verdict = no_verdict,
      propensity_check = propensity$verdict,
      propensity_check_p_value = propensity$check_p_value,
      propensity_guided_p_value = propensity$guided_p_value,
      propensity_spread_p_value = propensity$spread_p_value,
      propensity_reason = propensity_reason,
      cluster_id = cluster_int,
      cluster_levels = levels(cluster_id),
      per_cluster_statistic = per_cluster,
      call = cl
    ),
    class = "kernel_test_result"
  )

  # K4 residual: stamp the typed abstention marker when any reliability
  # gate tripped, so a cross-member gate recognises this as a decline
  # without knowing kernR's field names (see R/abstention.R).
  if (ess_warning || dr_quality_warning || weight_tail_warning ||
        !is.null(no_verdict)) {
    result <- .mark_kernR_abstention(result)
  }
  result
}
