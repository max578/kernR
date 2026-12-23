# Permutation groups for bd-HSIC. Under the null, y may be permuted only among
# rows with the same law of x given z. The groups are quantile bins of a fitted
# propensity score, inside each design cluster when there are any. The score and
# its checks use x and z alone, never y, so all rows serve the fit and the test.

# Below this many rows the fit is linear and is not checked.
.propensity_min_rows <- 100L

# Basis size of one smooth, the default of mgcv::s().
.propensity_basis <- 10L

# Level of each model check.
.propensity_check_level <- 0.05

# Fewest rows in a bin, without design clusters and inside them.
.propensity_min_bin <- 5L
.propensity_min_bin_cluster <- 2L

#' Propensity score of every row
#'
#' The linear predictor of `x` given `z`, and given the cluster if there is one,
#' from a fit to all rows.
#'
#' @param x Numeric vector, the treatment.
#' @param z Numeric matrix of confounders.
#' @param cluster Design cluster of every row as a factor, or `NULL`.
#' @returns Numeric vector.
#' @noRd
#' @keywords internal
.propensity_score <- function(x, z, cluster = NULL) {
  rows <- seq_along(x)
  .propensity_fit(.zero_one(x), z, cluster, rows, rows,
                  flexible = length(x) >= .propensity_min_rows)$score
}

#' Permutation groups from a propensity score, with checks of its model
#'
#' The checks are cross-fitted: the residuals of each random half come from the
#' fit to the other half. One asks whether their mean still depends on `z`, the
#' other, for `x` with more than two values, whether their spread does.
#'
#' @param score Propensity score of every row.
#' @param max_bins Largest number of bins, in each cluster if there are any.
#' @returns A list: `groups` (integer group of each row), `n_bins` (their
#'   number), `check_p_value` and `spread_p_value` (`NA` if not checked) and
#'   `verdict`, one of `"accepted"`, `"refused"` or `"not_checked"`.
#' @noRd
#' @keywords internal
.propensity_groups <- function(x, z, score, cluster = NULL, max_bins = 40L) {
  min_rows <- if (is.null(cluster)) {
    .propensity_min_bin
  } else {
    .propensity_min_bin_cluster
  }
  groups <- .propensity_bins(score, max_bins, min_rows, cluster)
  check_p_value <- NA_real_
  spread_p_value <- NA_real_
  verdict <- "not_checked"
  if (length(x) >= .propensity_min_rows) {
    residual <- .propensity_residual(.zero_one(x), z, cluster)
    check_p_value <- .propensity_check(residual, .standardise(z))
    if (length(unique(x)) > 2L) {
      spread_p_value <- .propensity_spread_check(residual, .standardise(z),
                                                 groups)
    }
    smallest <- min(check_p_value, spread_p_value, na.rm = TRUE)
    verdict <- if (smallest <= .propensity_check_level) {
      "refused"
    } else {
      "accepted"
    }
  }
  list(groups = groups, n_bins = max(groups), check_p_value = check_p_value,
       spread_p_value = spread_p_value, verdict = verdict)
}

#' Residuals of x given z, each half from the fit to the other half
#' @noRd
#' @keywords internal
.propensity_residual <- function(x, z, cluster) {
  n <- length(x)
  half <- sample.int(n, n %/% 2L)
  other <- setdiff(seq_len(n), half)
  residual <- x
  residual[other] <- x[other] -
    .propensity_fit(x, z, cluster, half, other, flexible = TRUE)$mean
  residual[half] <- x[half] -
    .propensity_fit(x, z, cluster, other, half, flexible = TRUE)$mean
  residual
}

#' Code two values of x as 0 and 1 and leave any other x alone
#' @noRd
#' @keywords internal
.zero_one <- function(x) {
  if (length(unique(x)) == 2L) as.numeric(x == max(x)) else x
}

#' Fit x on z to some rows and evaluate it on others
#'
#' Additive model with one smooth per column of `z`, logistic when `x` is 0/1.
#' A column with fewer distinct values than a smooth has basis functions enters
#' as a linear term, and so do all columns when the smooths would need more
#' coefficients than there are rows. Clusters enter as a random intercept,
#' which stays finite where a cluster has a single value of `x` and is 0 for a
#' cluster absent from the rows of the fit.
#'
#' @param rows,rows_new Row numbers to fit to and to evaluate at.
#' @param flexible `FALSE` for linear terms only.
#' @returns A list with the linear predictor `score` and the fitted `mean`.
#' @noRd
#' @keywords internal
.propensity_fit <- function(x, z, cluster, rows, rows_new, flexible) {
  binary <- all(x %in% c(0, 1))
  family <- if (binary) stats::binomial() else stats::gaussian()
  distinct <- apply(z[rows, , drop = FALSE], 2L, function(column) {
    length(unique(column))
  })
  smooth <- flexible & distinct >= .propensity_basis
  if (1L + sum(ifelse(smooth, .propensity_basis - 1L, 1L)) >= length(rows)) {
    smooth[] <- FALSE
  }

  if (!any(smooth) && is.null(cluster)) {
    design <- cbind(1, z)
    fit <- .muffle_separation(
      stats::glm.fit(design[rows, , drop = FALSE], x[rows], family = family)
    )
    beta <- fit$coefficients
    beta[is.na(beta)] <- 0
    score <- drop(design[rows_new, , drop = FALSE] %*% beta)
  } else {
    keep <- distinct > 1L
    names_z <- paste0("z", seq_len(ncol(z)))
    data <- data.frame(x = x, z)
    names(data) <- c("x", names_z)
    terms <- ifelse(smooth, paste0("s(", names_z, ")"), names_z)[keep]
    if (!is.null(cluster)) {
      data$cluster <- cluster
      terms <- c(terms, "s(cluster, bs = \"re\")")
    }
    formula <- stats::reformulate(terms, response = "x")
    fit <- .muffle_separation(tryCatch(
      mgcv::gam(formula, data = data[rows, ], family = family,
                method = "REML", drop.unused.levels = FALSE),
      error = function(e) {
        # nearly separated binary x can stop gam(); bam() fits the same model
        if (!startsWith(conditionMessage(e),
                        "NA/NaN/Inf in foreign function call")) {
          stop(e)
        }
        mgcv::bam(formula, data = data[rows, ], family = family,
                  method = "fREML", drop.unused.levels = FALSE)
      }
    ))
    score <- as.numeric(stats::predict(fit, data[rows_new, ]))
  }
  if (!all(is.finite(score))) {
    stop("The propensity model of `x` given `z` has no finite fit.",
         call. = FALSE)
  }
  list(score = score, mean = family$linkinv(score))
}

#' Evaluate a fit without the warnings that separation of binary x raises
#' @noRd
#' @keywords internal
.muffle_separation <- function(expr) {
  expected <- paste("fitted probabilities numerically 0 or 1",
                    "did not converge", "terminated with step failure",
                    "Iteration limit reached without full convergence",
                    "Possible divergence detected in fast.REML.fit",
                    sep = "|")
  withCallingHandlers(expr, warning = function(w) {
    if (grepl(expected, conditionMessage(w))) invokeRestart("muffleWarning")
  })
}

#' Quantile bins of a score, inside each cluster
#'
#' A cluster of `m` rows gets `min(max_bins, m %/% min_rows)` bins, fewer when
#' scores are tied, and stays whole when that is below 2. When it has no more
#' distinct scores than that, each score is a bin of its own, however few its
#' rows. Scores closer than `1e-8` of the range of all scores count as equal.
#'
#' @returns Integer group of each row, numbered from 1 without gaps. No group
#'   holds rows of two clusters.
#' @noRd
#' @keywords internal
.propensity_bins <- function(score, max_bins, min_rows, cluster = NULL) {
  if (is.null(cluster)) cluster <- rep.int(1L, length(score))
  groups <- integer(length(score))
  tolerance <- 1e-8 * diff(range(score))
  for (rows in split(seq_along(score), cluster, drop = TRUE)) {
    k <- min(max_bins, length(rows) %/% min_rows)
    bin <- rep.int(1L, length(rows))
    ordered <- sort(score[rows])
    starts <- ordered[c(TRUE, diff(ordered) > tolerance)]
    if (k >= 2L && length(starts) <= k) {
      bin <- findInterval(score[rows], starts)
    } else if (k >= 2L) {
      breaks <- unique(stats::quantile(score[rows], seq(0, 1, length.out = k + 1L),
                                       names = FALSE))
      if (length(breaks) > 2L) {
        bin <- as.integer(cut(score[rows], breaks, include.lowest = TRUE,
                              labels = FALSE))
      }
    }
    groups[rows] <- max(groups) + bin
  }
  match(groups, sort(unique(groups)))
}

#' Test that residuals of x have mean zero given z
#'
#' The statistic is `r' K r` with an RBF kernel on `z`; its null distribution
#' comes from random sign flips of the residuals.
#'
#' @param residual Numeric vector of cross-fitted residuals.
#' @param z Numeric matrix with columns on a common scale.
#' @returns A p-value.
#' @noRd
#' @keywords internal
.propensity_check <- function(residual, z, n_flips = 200L) {
  gram <- kernel_matrix(z, kernel = resolve_bandwidth(kernel_spec(), z))
  signs <- sample(c(-1, 1), length(residual) * n_flips, replace = TRUE)
  flipped <- residual * matrix(signs, length(residual))
  .permutation_p_value(colSums(flipped * (gram %*% flipped)),
                       sum(residual * (gram %*% residual)))
}

#' Test that the spread of x given z depends on z through the score alone
#'
#' Rows of one group then have squared residuals of the same law. The statistic
#' is `u' K u` with an RBF kernel on `z` and `u` the ranks of the squared
#' residuals, centred in each group; its null distribution comes from permuting
#' `u` within the groups.
#'
#' @param groups Integer group of each row.
#' @returns A p-value.
#' @noRd
#' @keywords internal
.propensity_spread_check <- function(residual, z, groups, n_draws = 200L) {
  gram <- kernel_matrix(z, kernel = resolve_bandwidth(kernel_spec(), z))
  u <- rank(residual^2)
  u <- u - stats::ave(u, groups)
  by_group <- order(groups)
  drawn <- vapply(seq_len(n_draws), function(draw) {
    permuted <- u
    permuted[by_group] <- u[order(groups, stats::runif(length(u)))]
    permuted
  }, numeric(length(u)))
  .permutation_p_value(.quadratic_forms(gram, drawn),
                       .quadratic_forms(gram, as.matrix(u)))
}

#' Columns with mean 0 and standard deviation 1; constant columns become 0.
#' @noRd
#' @keywords internal
.standardise <- function(z) {
  sds <- apply(z, 2L, stats::sd)
  sds[sds == 0] <- 1
  sweep(sweep(z, 2L, colMeans(z)), 2L, sds, "/")
}
