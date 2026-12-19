# sensitivity-total-test.R -- Total-effect permutation test of hsic_sensitivity().
#
# For input j and output k the statistic is HSIC(X_j, (X_{~j}, Y_k)), with the
# product kernel K_{~j} * K_{Y_k} on the pair. Its null permutes column j of
# theta: over all rows for independent inputs, within k-means bins of X_{~j}
# for dependent inputs (after Berrett, Wang, Barber and Samworth, 2020,
# doi:10.1111/rssb.12340). The warning on dependent inputs is here too.

#' Spearman correlation above which inputs are reported as dependent
#'
#' Two-sided Bonferroni critical value at family level 5% over the
#' `p (p - 1) / 2` input pairs, from the normal approximation
#' `sqrt(n - 1) * rho ~ N(0, 1)` under independence.
#'
#' @param n Number of design points.
#' @param p Number of inputs.
#' @return A single number.
#' @noRd
#' @keywords internal
.sens_dependence_threshold <- function(n, p) {
  stats::qnorm(1 - 0.05 / (p * (p - 1))) / sqrt(n - 1)
}

#' Warn when the inputs of an independent design are rank-correlated
#'
#' @param theta Numeric matrix of inputs.
#' @param param_names Input names.
#' @return `NULL`, invisibly; called for its warning of class
#'   `kernR_sensitivity_dependent_inputs`.
#' @noRd
#' @keywords internal
.sens_warn_dependent_inputs <- function(theta, param_names) {
  n <- nrow(theta)
  p <- ncol(theta)
  rho <- abs(stats::cor(theta, method = "spearman"))
  rho[lower.tri(rho, diag = TRUE)] <- 0
  limit <- .sens_dependence_threshold(n, p)
  if (!isTRUE(max(rho, na.rm = TRUE) > limit)) {
    return(invisible(NULL))
  }

  top <- which(rho == max(rho, na.rm = TRUE), arr.ind = TRUE)[1L, ]
  msg <- sprintf(paste0(
    "Inputs `%s` and `%s` have Spearman correlation %.3f (limit %.3f at ",
    "n = %d). The total-effect test with `design = \"independent\"` ",
    "assumes independent inputs and rejects when they are dependent. ",
    "Use `design = \"dependent\"` for correlated inputs."),
    param_names[top[[1L]]], param_names[top[[2L]]], max(rho, na.rm = TRUE),
    limit, n)
  warning(warningCondition(msg, class = "kernR_sensitivity_dependent_inputs"))
  invisible(NULL)
}

#' HSIC values of K_j permuted within bins
#'
#' @param L Gram matrix of (X_{~j}, Y_k).
#' @param K_j Gram matrix of X_j.
#' @param bins Integer bin label per row.
#' @param n_permutations Number of permutations.
#' @return Numeric vector of `n_permutations` HSIC values.
#' @noRd
#' @keywords internal
.sens_binned_null <- function(L, K_j, bins, n_permutations) {
  groups <- split(seq_along(bins), bins)
  groups <- groups[lengths(groups) > 1L]
  vapply(seq_len(n_permutations), function(b) {
    idx <- seq_along(bins)
    for (g in groups) {
      idx[g] <- g[sample.int(length(g))]
    }
    hsic_stat_cpp(L, K_j[idx, idx])
  }, numeric(1L))
}

#' Total-effect test of every input against every output
#'
#' @param theta Numeric matrix `n x p` of inputs.
#' @param Kx_list List of the `p` Gram matrices of the single inputs.
#' @param Ky_list List of the `q` Gram matrices of the single outputs.
#' @param kernel_theta A [kernel_spec()] for the inputs.
#' @param design `"independent"` or `"dependent"`.
#' @param n_permutations Number of permutations.
#' @param n_clusters Number of k-means bins (dependent design only).
#' @return A list with `p x q` matrices `statistic` and `p_value`.
#' @noRd
#' @keywords internal
.sens_total_effect_test <- function(theta, Kx_list, Ky_list, kernel_theta,
                                    design, n_permutations, n_clusters) {
  n <- nrow(theta)
  p <- ncol(theta)
  q <- length(Ky_list)
  stat <- matrix(NA_real_, p, q)
  pval <- stat

  for (j in seq_len(p)) {
    # Kernel of X_{~j}, and bins of X_{~j} for the dependent design ---------
    theta_minus_j <- theta[, -j, drop = FALSE]
    K_minus_j <- kernel_matrix(
      theta_minus_j,
      kernel = resolve_bandwidth(kernel_theta, theta_minus_j)
    )
    if (identical(design, "dependent")) {
      bins <- stats::kmeans(theta_minus_j, centers = min(n_clusters, n - 1L),
                            nstart = 3L, iter.max = 50L)$cluster
    }

    # Statistic and permutation null of column j, per output ---------------
    for (k in seq_len(q)) {
      L <- K_minus_j * Ky_list[[k]]
      stat[j, k] <- hsic_stat_cpp(L, Kx_list[[j]])
      null <- if (identical(design, "independent")) {
        permutation_hsic_cpp(L, Kx_list[[j]], n_permutations)
      } else {
        .sens_binned_null(L, Kx_list[[j]], bins, n_permutations)
      }
      pval[j, k] <- (1 + sum(null >= stat[j, k])) / (1 + n_permutations)
    }
  }

  list(statistic = stat, p_value = pval)
}
