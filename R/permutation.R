#' P-value of an upper-tail test from draws of its null distribution
#'
#' Returns `(1 + r) / (1 + B)` for `B` draws, `r` of them at least as large as
#' the observed statistic (Phipson and Smyth 2010). A draw below the observed
#' statistic by no more than `sqrt(.Machine$double.eps)` of its size counts as
#' equal to it. On discrete data many permutations leave the statistic
#' unchanged, but the sums run in another order and differ in the last digits;
#' an exact comparison loses about half of those ties.
#'
#' @param null_dist Numeric vector of draws from the null distribution.
#' @param statistic Observed statistic, a single number.
#' @returns A single p-value.
#' @references
#' Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
#' zero: Calculating exact p-values when permutations are randomly drawn.
#' *Statistical Applications in Genetics and Molecular Biology*, 9(1).
#' \doi{10.2202/1544-6115.1585}
#' @noRd
#' @keywords internal
.permutation_p_value <- function(null_dist, statistic) {
  tolerance <- sqrt(.Machine$double.eps) * abs(statistic)
  (1 + sum(null_dist >= statistic - tolerance)) / (1 + length(null_dist))
}

#' Quadratic forms `v' K v` of the columns of `v`
#'
#' A form can be 0 by construction, for example when `K` is constant within
#' groups of rows and `v` sums to 0 in each. It is then computed as rounding
#' error, and comparing it with others of its kind gives an arbitrary p-value.
#' Forms below `1e-10` of `|v|' K |v|` are returned as exactly 0.
#'
#' @param gram Kernel matrix with no negative entries.
#' @param v Numeric matrix, one vector per column.
#' @returns Numeric vector, one value per column of `v`.
#' @noRd
#' @keywords internal
.quadratic_forms <- function(gram, v) {
  forms <- colSums(v * (gram %*% v))
  size <- colSums(abs(v) * (gram %*% abs(v)))
  forms[abs(forms) <= 1e-10 * size] <- 0
  forms
}

#' Cluster-Based Permutation for bd-HSIC
#'
#' Permutes Y indices within the given groups of rows.
#'
#' @param Kx n x n kernel matrix for X.
#' @param Ky n x n kernel matrix for Y.
#' @param weights Density ratio weights.
#' @param clusters Integer vector of cluster assignments.
#' @param n_permutations Number of permutations.
#'
#' @return Vector of permuted weighted HSIC statistics.
#' @keywords internal
cluster_permutation_hsic <- function(Kx, Ky, weights, clusters,
                                     n_permutations) {
  n <- nrow(Kx)
  n_clusters <- max(clusters)
  results <- numeric(n_permutations)

  for (p in seq_len(n_permutations)) {
    # Permute Y indices within each cluster
    perm <- seq_len(n)
    for (k in seq_len(n_clusters)) {
      idx <- which(clusters == k)
      if (length(idx) > 1) {
        perm[idx] <- idx[sample.int(length(idx))]
      }
    }
    Ky_perm <- Ky[perm, perm]
    results[p] <- weighted_hsic_stat_cpp(Kx, Ky_perm, weights)
  }

  results
}

#' Bin-Based Permutation for DR Tests
#'
#' Permutes treatment labels within propensity score bins.
#'
#' @param treatment Binary treatment vector.
#' @param propensity_scores Propensity score vector.
#' @param n_bins Number of bins.
#'
#' @return Permuted treatment vector.
#' @keywords internal
bin_permute_treatment <- function(treatment, propensity_scores, n_bins = 10L) {
  bins <- as.integer(cut(propensity_scores,
    breaks = n_bins,
    labels = FALSE,
    include.lowest = TRUE
  ))

  perm_idx <- stratified_permute_cpp(bins, n_bins)
  # C++ returns 0-indexed
  treatment[perm_idx + 1L]
}
