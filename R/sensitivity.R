#' HSIC-Based Distributional Sensitivity Index
#'
#' Computes HSIC-based sensitivity indices (Da Veiga, 2015) for each
#' input parameter against each output. By default returns first-order
#' indices only; `total_order = TRUE` adds the complementary total-order
#' decomposition.
#'
#' **First-order index** (always computed):
#' \deqn{S^{HSIC}_j = \frac{HSIC(X_j, Y)}{\sqrt{HSIC(X_j, X_j) \cdot HSIC(Y, Y)}}}{
#'       S_j^HSIC = HSIC(X_j, Y) / sqrt(HSIC(X_j, X_j) * HSIC(Y, Y))}
#' is the direct contribution of `X_j` to `Y` -- analogous to (but not
#' equal to) the Sobol first-order index. Da Veiga (2015, eq. 19) defines
#' the index as the square root of this ratio, so `index` is the square
#' of his index. The ranking of inputs is the same.
#'
#' **Total-order index** (when `total_order = TRUE`):
#' \deqn{T^{HSIC}_j = 1 - \frac{HSIC(X_{\sim j}, Y)}{\sqrt{HSIC(X_{\sim j}, X_{\sim j}) \cdot HSIC(Y, Y)}}}{
#'       T_j^HSIC = 1 - HSIC(X_(-j), Y) / sqrt(HSIC(X_(-j), X_(-j)) * HSIC(Y, Y))}
#' where `X_{~j}` is the parameter design with column `j` removed. Like
#' the Sobol total index, `T_j` is computed from `X_{~j}` and `Y` only;
#' the total-effect test below is the one that uses `X_j`. The
#' difference `T_j - S_j` is used as an *interaction screen*: `S_j` and
#' `T_j` are built from different normalisers
#' (`HSIC(X_j, .)` versus `1 - HSIC(X_{~j}, .)`), so **this is not a
#' variance-budget identity** -- unlike a Sobol decomposition, `T_j - S_j`
#' is not guaranteed to be exactly zero on a purely additive model, and
#' the two indices need not sum, or agree, in any exact sense. On a
#' purely additive model `Y = sum_j f_j(X_j)` the gap is typically small
#' relative to a genuinely interactive model (`Y = X_1 X_2`), where
#' `S_j` may be near zero (the marginal signal averages out) while `T_j`
#' is strong; use the *relative size* of the gap across parameters as
#' the interaction screen, not its distance from an exact zero.
#'
#' Unlike variance-based Sobol indices, both versions of the
#' HSIC-Sensitivity Index capture non-linear and distributional
#' effects: a parameter that affects the variance, skewness, or tail
#' of `Y` without shifting its mean is invisible to Sobol but visible
#' to HSIC. The normalisation bounds each index to `[0, 1]`.
#'
#' @section Relationship to Sobol indices:
#' The HSIC-Sensitivity Index is a *dependence screen*, not a variance
#' decomposition, and it is **not a drop-in substitute for a Sobol
#' index**. A Sobol index apportions the variance of `Y`; the HSIC index
#' measures how strongly `X_j` and `Y` are statistically dependent under
#' the chosen kernels. Because the two answer different questions, their
#' *rankings* of the inputs need not agree -- and on a function with a
#' strong additive-versus-interaction contrast they often will not. On
#' the Ishigami function, for instance, `X_2` carries the largest
#' first-order variance while `X_1` carries the strongest overall
#' dependence (it drives both a main effect and the `X_1`-`X_3`
#' interaction), so the HSIC ranking and the variance-based ranking
#' differ by construction, not by error. Use the HSIC index when the goal
#' is to detect *any* statistical influence -- on the mean, variance,
#' skewness, or tail of `Y` -- and to screen a large parameter set for
#' dependence. When the goal is specifically to apportion output variance
#' (a first/total-order variance budget), use a variance-based estimator
#' such as `sensitivity::sobolEff()` or `sensitivity::soboljansen()`; do
#' not read an HSIC ranking as a Sobol ranking.
#'
#' Optional permutation p-values are computed for first-order indices
#' (Benjamini-Hochberg-adjusted across the grid by default).
#'
#' **Total-order uncertainty quantification (`total_order_ci = TRUE`,
#' since 0.0.0.9013).** A pair-bootstrap percentile CI on the index
#' `T_j` itself: resample `(theta, y)` pairs with replacement
#' `n_bootstrap` times, recompute `T_j` on each resample, report a
#' `ci_level` (default 95%) two-sided percentile interval. This is
#' uncertainty quantification, not a hypothesis test.
#'
#' **Total-effect test of `X_j` (`total_order_test = "cond_perm"`).**
#' Tests `H_0: Y _||_ X_j | X_{~j}`, that `Y` does not depend on `X_j`
#' once `X_{~j}` is known. The statistic is `HSIC(X_j, (X_{~j}, Y_k))`,
#' with the product kernel `K_{~j} * K_{Y_k}` on the pair, and its null
#' distribution comes from permuting column `j` of `theta`:
#' \itemize{
#'   \item `design = "independent"` (default): column `j` is permuted
#'     over all rows. When the inputs are drawn independently (Monte
#'     Carlo or Latin hypercube sampling from independent priors), `X_j`
#'     is independent of `(X_{~j}, Y)` under `H_0`, so the test is
#'     exact at every `n`: the p-value
#'     `(1 + #{T_perm >= T_obs}) / (1 + n_permutations)` satisfies
#'     `P(p <= alpha) <= alpha`. With dependent inputs this test rejects
#'     even when `H_0` holds; a warning of class
#'     `kernR_sensitivity_dependent_inputs` is given when the Spearman
#'     correlation of any pair of inputs exceeds the two-sided 5%
#'     Bonferroni critical value over all pairs. Choose `design` from
#'     how the inputs were drawn, not from the warning: in 200 simulated
#'     data sets at `n = 100` with pairwise input correlation 0.1, the
#'     test rejected a true `H_0` in 12.5% at the 5% level, and the
#'     warning fired in 26% of them.
#'   \item `design = "dependent"` (correlated inputs, posterior
#'     ensembles): column `j` is permuted within `n_clusters_cp`
#'     k-means bins of `X_{~j}`, after the conditional permutation test
#'     of Berrett, Wang, Barber and Samworth (2020). The test is exact
#'     when `X_{~j}` is constant within each bin and approximate
#'     otherwise; the result records this in `total_order_null`.
#' }
#' The `p_adjust` method applies grid-wide. Permutations are drawn
#' through R's random number generator, so `seed` makes the p-values
#' reproducible under the active RNG kind (the R default
#' Mersenne-Twister, with `sample.kind = "Rejection"` for the binned
#' permutations, unless changed by the caller).
#'
#' Total-order CIs cost `B * p * q` kernel re-evaluations on resampled
#' designs; set `n_bootstrap` accordingly. Use the CI for
#' uncertainty bars on the index magnitude; do not interpret it as a
#' significance verdict.
#'
#' @param theta Numeric matrix `n x p` of input draws (one row per
#'   simulator run, one column per parameter). Vectors are coerced via
#'   [as.matrix()].
#' @param y Numeric matrix `n x q` of simulator outputs. Vectors are
#'   coerced via [as.matrix()].
#' @param total_order Logical. If `TRUE`, additionally compute the
#'   total-order HSIC-Sensitivity Index via Da Veiga's complement
#'   formulation. Requires `p >= 2`. Default `FALSE` (backwards-
#'   compatible).
#' @param p_value Logical. If `TRUE` (default), compute permutation
#'   p-values and BH-adjusted p-values for *first-order* indices. Set
#'   `FALSE` to skip the permutation null. Has no effect on total-order
#'   indices (see Details).
#' @param n_permutations Integer. Permutations per HSIC test. Default
#'   `500`.
#' @param total_order_ci Logical. If `TRUE`, compute pair-bootstrap
#'   percentile CIs for the total-order indices. Requires
#'   `total_order = TRUE`. Default `FALSE` (backwards-compatible).
#'   Replaces the misleading 0.0.0.9012 `total_order_p_value` argument
#'   (removed in 0.0.0.9013; see Details).
#' @param n_bootstrap Integer. Pair-bootstrap resamples used for the
#'   total-order CI. Default `200`. Only consulted when
#'   `total_order_ci = TRUE`.
#' @param ci_level Numeric in `(0, 1)`. Two-sided percentile CI level
#'   for the total-order bootstrap. Default `0.95`. Only consulted
#'   when `total_order_ci = TRUE`.
#' @param total_order_test Character. `"none"` (default) or
#'   `"cond_perm"`. The latter runs the total-effect test of each input
#'   (see Details) and fills `p_value_total_order` and
#'   `p_value_total_order_adjusted`. Requires `total_order = TRUE`.
#' @param design Character. How the inputs were drawn, which sets the
#'   null of the total-effect test: `"independent"` (default, exact
#'   permutation null) or `"dependent"` (permutation within bins of
#'   `X_{~j}`, approximate). Only consulted when
#'   `total_order_test = "cond_perm"`.
#' @param n_clusters_cp Integer or `"auto"`. Number of k-means bins of
#'   `X_{~j}` for `design = "dependent"`. `"auto"` chooses
#'   `max(2, min(floor(n / 5), 20))`.
#' @param total_order_p_value Defunct as of 0.0.0.9013. Passing any
#'   non-`NULL` value errors with a pointer to `total_order_test`
#'   and `total_order_ci`.
#' @param p_adjust Character. Across-grid p-value adjustment method
#'   passed to [stats::p.adjust()]. Default `"BH"`.
#' @param kernel_theta A [kernel_spec()] for parameter columns. Default
#'   RBF with median heuristic. Used for both first-order (per-column)
#'   and total-order (per `X_{~j}` subset).
#' @param kernel_y A [kernel_spec()] for output columns. Default RBF
#'   with per-column median heuristic.
#' @param seed Integer or `NULL`. Random seed for reproducibility.
#'
#' @return An object of class `"hsic_sensitivity"` with components:
#'   \describe{
#'     \item{index}{`p x q` matrix of first-order HSIC-Sensitivity Indices
#'       in `[0, 1]`.}
#'     \item{statistic}{`p x q` matrix of raw first-order HSIC statistics.}
#'     \item{p_value}{`p x q` matrix of raw permutation p-values
#'       (first-order), or `NULL` if `p_value = FALSE`.}
#'     \item{p_value_adjusted}{`p x q` matrix of adjusted p-values
#'       (first-order), or `NULL`.}
#'     \item{index_total_order}{`p x q` matrix of total-order indices,
#'       or `NULL` when `total_order = FALSE`.}
#'     \item{statistic_total_order}{`p x q` matrix of HSIC(`X_{~j}`,
#'       `Y_k`) statistics, or `NULL`.}
#'     \item{p_value_total_order, p_value_total_order_adjusted}{`p x q`
#'       matrices of raw and adjusted p-values of the total-effect test,
#'       or `NULL` when `total_order_test = "none"`.}
#'     \item{statistic_total_order_test}{`p x q` matrix of the test
#'       statistics HSIC(`X_j`, (`X_{~j}`, `Y_k`)), or `NULL`.}
#'     \item{design, total_order_null}{The `design` used by the test and
#'       its null, `"exact"` (independent) or `"approximate"`
#'       (dependent); `NULL` when `total_order_test = "none"`.}
#'     \item{total_order}{Logical flag: was total-order requested?}
#'     \item{total_index}{Length-`p` vector: per-parameter maximum
#'       *first-order* index across outputs (used for ranking; kept
#'       under this historical name for backwards compatibility).}
#'     \item{rank}{Parameter indices ordered by descending
#'       `total_index`.}
#'     \item{n, n_permutations, param_names, output_names, p_adjust}{Metadata.}
#'     \item{call}{The matched call.}
#'   }
#'
#' @references
#' Berrett, T. B., Wang, Y., Barber, R. F., & Samworth, R. J. (2020). The
#' conditional permutation test for independence while controlling for
#' confounders. *Journal of the Royal Statistical Society Series B*,
#' 82(1), 175-197. \doi{10.1111/rssb.12340}
#'
#' Da Veiga, S. (2015). Global sensitivity analysis with dependence
#' measures. *Journal of Statistical Computation and Simulation*,
#' 85(7), 1283-1305.
#'
#' Gretton, A., Bousquet, O., Smola, A., & Scholkopf, B. (2005).
#' Measuring statistical dependence with Hilbert-Schmidt norms.
#' *ALT*, 63-77.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 80L
#' theta <- matrix(stats::runif(n * 3L), nrow = n,
#'                 dimnames = list(NULL, c("active", "weak", "inert")))
#' y <- 2 * theta[, "active"] +
#'      0.5 * theta[, "weak"] +
#'      stats::rnorm(n, sd = 0.1)
#' fit <- hsic_sensitivity(theta, y, total_order = TRUE,
#'                         n_permutations = 199L, seed = 1L)
#' fit
#' }
#'
#' @seealso [hsic_identifiability()], [hsic_test()]
#' @family sensitivity and identifiability
#' @export
hsic_sensitivity <- function(theta, y,
                             total_order = FALSE,
                             p_value = TRUE,
                             n_permutations = 500L,
                             total_order_ci = FALSE,
                             n_bootstrap = 200L,
                             ci_level = 0.95,
                             total_order_test = c("none", "cond_perm"),
                             design = c("independent", "dependent"),
                             n_clusters_cp = "auto",
                             p_adjust = c("BH", "holm", "hochberg",
                                          "bonferroni", "BY", "fdr",
                                          "none"),
                             kernel_theta = kernel_spec(),
                             kernel_y = kernel_spec(),
                             seed = NULL,
                             total_order_p_value = NULL) {
  cl <- match.call()
  p_adjust <- match.arg(p_adjust)
  total_order_test <- match.arg(total_order_test)
  design <- match.arg(design)
  if (!is.null(total_order_p_value)) {
    stop(
      "`total_order_p_value` is defunct since kernR 0.0.0.9013. The ",
      "0.0.0.9012 implementation was not null-calibrated (see ",
      "?hsic_sensitivity Details). For a CI on the index, use ",
      "`total_order_ci = TRUE`. For a null-calibrated significance ",
      "test against H_0: X_j _||_ Y | X_{~j}, use ",
      "`total_order_test = \"cond_perm\"` (0.0.0.9014+).",
      call. = FALSE
    )
  }
  if (isTRUE(total_order_ci) && !isTRUE(total_order)) {
    stop("`total_order_ci = TRUE` requires `total_order = TRUE`.",
         call. = FALSE)
  }
  if (!identical(total_order_test, "none") && !isTRUE(total_order)) {
    stop("`total_order_test = \"", total_order_test,
         "\"` requires `total_order = TRUE`.", call. = FALSE)
  }
  n_bootstrap <- as.integer(n_bootstrap)
  if (length(n_bootstrap) != 1L || is.na(n_bootstrap) ||
      n_bootstrap < 1L) {
    stop("`n_bootstrap` must be a positive integer.", call. = FALSE)
  }
  if (length(ci_level) != 1L || is.na(ci_level) ||
      ci_level <= 0 || ci_level >= 1) {
    stop("`ci_level` must be a single numeric in (0, 1).", call. = FALSE)
  }

  theta <- as.matrix(theta)
  y <- as.matrix(y)
  n <- nrow(theta)

  if (nrow(y) != n) {
    stop("`theta` and `y` must have the same number of rows.", call. = FALSE)
  }
  if (n < 10L) {
    stop("At least 10 observations (design points) are required.",
         call. = FALSE)
  }
  n_permutations <- as.integer(n_permutations)
  if (length(n_permutations) != 1L || is.na(n_permutations) ||
      n_permutations < 1L) {
    stop("`n_permutations` must be a positive integer.", call. = FALSE)
  }

  p <- ncol(theta)
  q <- ncol(y)
  if (isTRUE(total_order) && p < 2L) {
    stop("`total_order = TRUE` requires p >= 2 parameters.", call. = FALSE)
  }

  param_names <- colnames(theta)
  if (is.null(param_names)) param_names <- paste0("theta", seq_len(p))
  output_names <- colnames(y)
  if (is.null(output_names)) output_names <- paste0("y", seq_len(q))

  if (!is.null(seed)) set.seed(seed)

  # Per-column kernel matrices (reused across the first-order grid).
  Kx_list <- vector("list", p)
  Kxx_diag <- numeric(p)
  for (j in seq_len(p)) {
    xj <- theta[, j, drop = FALSE]
    kj <- resolve_bandwidth(kernel_theta, xj)
    Kx_list[[j]] <- kernel_matrix(xj, kernel = kj)
    Kxx_diag[j]  <- hsic_stat_cpp(Kx_list[[j]], Kx_list[[j]])
  }
  Ky_list <- vector("list", q)
  Kyy_diag <- numeric(q)
  for (k in seq_len(q)) {
    yk <- y[, k, drop = FALSE]
    kk <- resolve_bandwidth(kernel_y, yk)
    Ky_list[[k]] <- kernel_matrix(yk, kernel = kk)
    Kyy_diag[k]  <- hsic_stat_cpp(Ky_list[[k]], Ky_list[[k]])
  }

  # ---- First-order indices ----
  stat_mat  <- matrix(NA_real_, p, q,
                      dimnames = list(param_names, output_names))
  index_mat <- stat_mat
  pval_mat  <- if (p_value) stat_mat else NULL

  for (j in seq_len(p)) {
    for (k in seq_len(q)) {
      hsic_xy <- hsic_stat_cpp(Kx_list[[j]], Ky_list[[k]])
      stat_mat[j, k] <- hsic_xy
      denom <- sqrt(Kxx_diag[j] * Kyy_diag[k])
      index_mat[j, k] <- if (denom > 0) hsic_xy / denom else 0
      if (p_value) {
        nd <- permutation_hsic_cpp(
          Kx_list[[j]], Ky_list[[k]], n_permutations
        )
        pval_mat[j, k] <- (1 + sum(nd >= hsic_xy)) / (1 + n_permutations)
      }
    }
  }
  index_mat[index_mat < 0] <- 0
  index_mat[index_mat > 1] <- 1

  pval_adj <- if (is.null(pval_mat) || p_adjust == "none") {
    pval_mat
  } else {
    matrix(stats::p.adjust(as.vector(pval_mat), method = p_adjust),
           nrow = p, ncol = q,
           dimnames = dimnames(pval_mat))
  }

  # ---- Total-order indices (Da Veiga complement) ----
  if (isTRUE(total_order)) {
    index_total <- matrix(NA_real_, p, q,
                          dimnames = list(param_names, output_names))
    stat_total  <- index_total
    for (j in seq_len(p)) {
      theta_minus_j <- theta[, -j, drop = FALSE]
      kj <- resolve_bandwidth(kernel_theta, theta_minus_j)
      K_minus_j <- kernel_matrix(theta_minus_j, kernel = kj)
      Kxx_minus_j <- hsic_stat_cpp(K_minus_j, K_minus_j)
      for (k in seq_len(q)) {
        hsic_xy <- hsic_stat_cpp(K_minus_j, Ky_list[[k]])
        stat_total[j, k] <- hsic_xy
        denom <- sqrt(Kxx_minus_j * Kyy_diag[k])
        complement <- if (denom > 0) hsic_xy / denom else 0
        index_total[j, k] <- 1 - complement
      }
    }
    index_total[index_total < 0] <- 0
    index_total[index_total > 1] <- 1
  } else {
    index_total <- NULL
    stat_total  <- NULL
  }

  # ---- Total-effect permutation test of X_j ----
  pval_total       <- NULL
  pval_total_adj   <- NULL
  stat_total_test  <- NULL
  if (identical(total_order_test, "cond_perm")) {
    if (identical(design, "independent")) {
      .sens_warn_dependent_inputs(theta, param_names)
    }
    if (identical(n_clusters_cp, "auto")) {
      n_clusters_cp_eff <- max(2L, min(floor(n / 5L), 20L))
    } else {
      n_clusters_cp_eff <- as.integer(n_clusters_cp)
    }
    tt <- .sens_total_effect_test(theta, Kx_list, Ky_list, kernel_theta,
                                  design, n_permutations, n_clusters_cp_eff)
    stat_total_test <- tt$statistic
    pval_total <- tt$p_value
    dimnames(stat_total_test) <- list(param_names, output_names)
    dimnames(pval_total) <- dimnames(stat_total_test)
    pval_total_adj <- if (p_adjust == "none") {
      pval_total
    } else {
      matrix(stats::p.adjust(as.vector(pval_total), method = p_adjust),
             nrow = p, ncol = q, dimnames = dimnames(pval_total))
    }
  }

  # ---- Pair-bootstrap percentile CI for total-order indices ----
  # The bootstrap is over (theta, y) pairs with replacement, giving a
  # percentile CI on the index itself (NOT a null-calibrated p-value
  # for H_0: T_j = 0; see Details, and the 2026-05-16 critical-review
  # retraction in NEWS 0.0.0.9013).
  ci_total_lower  <- NULL
  ci_total_upper  <- NULL
  if (isTRUE(total_order_ci)) {
    ci_total_lower <- matrix(NA_real_, p, q,
                             dimnames = list(param_names, output_names))
    ci_total_upper <- ci_total_lower
    ci_alpha       <- (1 - ci_level) / 2
    for (j in seq_len(p)) {
      for (k in seq_len(q)) {
        t_boot <- numeric(n_bootstrap)
        for (b in seq_len(n_bootstrap)) {
          idx <- sample.int(n, n, replace = TRUE)
          theta_mj_b <- theta[idx, -j, drop = FALSE]
          y_k_b      <- y[idx, k, drop = FALSE]
          kj_b <- resolve_bandwidth(kernel_theta, theta_mj_b)
          kk_b <- resolve_bandwidth(kernel_y, y_k_b)
          Kx_b <- kernel_matrix(theta_mj_b, kernel = kj_b)
          Ky_b <- kernel_matrix(y_k_b,      kernel = kk_b)
          hxx <- hsic_stat_cpp(Kx_b, Kx_b)
          hyy <- hsic_stat_cpp(Ky_b, Ky_b)
          hxy <- hsic_stat_cpp(Kx_b, Ky_b)
          denom_b <- sqrt(hxx * hyy)
          comp_b  <- if (denom_b > 0) hxy / denom_b else 0
          t_boot[b] <- max(0, min(1, 1 - comp_b))
        }
        ci_total_lower[j, k] <- stats::quantile(t_boot, ci_alpha,
                                                names = FALSE)
        ci_total_upper[j, k] <- stats::quantile(t_boot, 1 - ci_alpha,
                                                names = FALSE)
      }
    }
  }

  total_index <- apply(index_mat, 1L, max)
  rank <- order(total_index, decreasing = TRUE)

  structure(
    list(
      index                 = index_mat,
      statistic             = stat_mat,
      p_value               = pval_mat,
      p_value_adjusted      = pval_adj,
      index_total_order     = index_total,
      statistic_total_order = stat_total,
      ci_total_order_lower  = ci_total_lower,
      ci_total_order_upper  = ci_total_upper,
      ci_level              = ci_level,
      n_bootstrap           = if (isTRUE(total_order_ci))
                                n_bootstrap else NA_integer_,
      p_value_total_order   = pval_total,
      p_value_total_order_adjusted = pval_total_adj,
      statistic_total_order_test = stat_total_test,
      total_order_test      = total_order_test,
      design                = if (is.null(pval_total)) NULL else design,
      total_order_null      = if (is.null(pval_total)) NULL else
                                c(independent = "exact",
                                  dependent = "approximate")[[design]],
      total_order           = isTRUE(total_order),
      total_order_ci        = isTRUE(total_order_ci),
      total_index           = total_index,
      rank                  = rank,
      n                     = n,
      n_permutations        = n_permutations,
      p_adjust              = p_adjust,
      param_names           = param_names,
      output_names          = output_names,
      call                  = cl
    ),
    class = "hsic_sensitivity"
  )
}
