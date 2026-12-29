# propensity-bins.R -- permutation groups and verdicts of the adjusted tests.
#
# Under the null hypothesis, rows may be permuted only among rows with the same
# law of the treatment given the confounders. The groups are quantile bins of a
# fitted propensity score, inside each design cluster when there are any. The
# file also decides when bd_hsic_test(), dr_date_test() and dr_dett_test() give
# no verdict, and says why.

# Fewest rows in a bin, without design clusters and inside them.
.propensity_min_bin <- 5L
.propensity_min_bin_cluster <- 2L

# The fitted chances of treatment are held to [0.01, 0.99] in the weights.
.propensity_trim <- 0.01

# Largest share of rows with a fitted chance at one of these limits. Above it too
# few rows are left to compare.
.propensity_certain_max <- 0.6

#' Permutation groups from a propensity model, with checks of the model
#'
#' One check asks whether the mean of the residuals still depends on `z`, one
#' whether it follows the outcome as `z` predicts it, and one, for `x` with more
#' than two values, whether their spread depends on `z`. The first two share
#' their level.
#'
#' When the fit holds `cross`, that fit forms the groups and is checked for its
#' spread. The two checks of the mean then still judge the first fit: on `cross`,
#' which is smoother, they refuse too many right models.
#'
#' @param x Numeric vector, the treatment.
#' @param z Numeric matrix of confounders.
#' @param fit Result of `.propensity_fit()`.
#' @param cluster Design cluster of every row as a factor, or `NULL`.
#' @param max_bins Largest number of bins, in each cluster if there are any.
#' @param y Outcome as a matrix. The check guided by the outcome needs a single
#'   column.
#' @returns A list: `groups` (integer group of each row), `n_bins` (their
#'   number), `check_p_value`, `guided_p_value` and `spread_p_value` (`NA` if not
#'   checked), `failed` (the first check that failed, `"mean"`, `"guided"` or
#'   `"spread"`, or `NULL`) and `verdict`, `"accepted"` or `"refused"`.
#' @noRd
#' @keywords internal
.propensity_groups <- function(
  x,
  z,
  fit,
  cluster = NULL,
  max_bins = 40L,
  y = NULL
) {
  used <- if (is.null(fit$cross)) fit else fit$cross
  min_rows <- if (is.null(cluster)) {
    .propensity_min_bin
  } else {
    .propensity_min_bin_cluster
  }
  groups <- .propensity_bins(used$score, max_bins, min_rows, cluster)
  x <- .zero_one(x)
  z <- .standardise(z)
  p_values <- .propensity_check(
    x,
    z,
    fit,
    y = if (!is.null(y) && ncol(y) == 1L) y[, 1L]
  )
  spread_p_value <- NA_real_
  if (length(unique(x)) > 2L) {
    leverage <- rowSums((used$design %*% used$covariance) * used$design)
    residual <- (x - used$mean) / sqrt(pmax(1 - leverage, 1e-8))
    spread_p_value <- .propensity_spread_check(residual, z, groups)
  }
  all_p_values <- c(p_values, spread = spread_p_value)
  level <- .propensity_check_level / c(rep(sum(!is.na(p_values)), 2L), 1)
  failed <- names(which(all_p_values <= level))
  list(
    groups = groups,
    n_bins = max(groups),
    check_p_value = p_values[["mean"]],
    guided_p_value = p_values[["guided"]],
    spread_p_value = spread_p_value,
    failed = if (length(failed) > 0L) failed[[1L]],
    verdict = if (length(failed) > 0L) "refused" else "accepted"
  )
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
  if (is.null(cluster)) {
    cluster <- rep.int(1L, length(score))
  }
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
      breaks <- unique(stats::quantile(
        score[rows],
        seq(0, 1, length.out = k + 1L),
        names = FALSE
      ))
      if (length(breaks) > 2L) {
        bin <- as.integer(cut(
          score[rows],
          breaks,
          include.lowest = TRUE,
          labels = FALSE
        ))
      }
    }
    groups[rows] <- max(groups) + bin
  }
  match(groups, sort(unique(groups)))
}

#' Permute a vector within groups of rows
#'
#' @param v Vector.
#' @param groups Integer group of each row, numbered from 1 without gaps.
#' @returns `v` with its values permuted inside every group.
#' @noRd
#' @keywords internal
.permute_within <- function(v, groups) {
  # row numbers from C++ start at 0
  v[as.vector(stratified_permute_cpp(groups, max(groups))) + 1L]
}

# Verdicts ---------------------------------------------------------------------

#' Groups for a test, or the reason why it gives no verdict
#'
#' In this order: too few rows for the interactions of the confounders, no
#' overlap (two-valued `x` only), a refused model. The model is checked only when
#' the first two do not apply.
#'
#' @inheritParams .propensity_groups
#' @returns The elements of `.propensity_groups()`, with `verdict`
#'   `"not_checked"` and `groups` `NULL` when no groups were formed, and
#'   `no_verdict`, `NULL` or one of `"interactions_not_fitted"`, `"no_overlap"`
#'   and `"propensity_refused"`.
#' @noRd
#' @keywords internal
.propensity_verdict <- function(
  x,
  z,
  fit,
  cluster = NULL,
  max_bins = 40L,
  y = NULL
) {
  used <- if (is.null(fit$cross)) fit else fit$cross
  no_verdict <- if (!fit$interactions) {
    "interactions_not_fitted"
  } else if (
    length(unique(x)) == 2L &&
      .propensity_certain(used) > .propensity_certain_max
  ) {
    "no_overlap"
  }
  if (!is.null(no_verdict)) {
    return(list(
      groups = NULL,
      n_bins = NA_integer_,
      check_p_value = NA_real_,
      guided_p_value = NA_real_,
      spread_p_value = NA_real_,
      verdict = "not_checked",
      no_verdict = no_verdict
    ))
  }
  out <- .propensity_groups(x, z, fit, cluster, max_bins, y)
  if (out$verdict == "refused") {
    out$no_verdict <- "propensity_refused"
  }
  out
}

#' Share of rows for which a two-valued x is almost certain from z
#' @noRd
#' @keywords internal
.propensity_certain <- function(fit) {
  mean(fit$mean <= .propensity_trim | fit$mean >= 1 - .propensity_trim)
}

#' Why a propensity model was refused
#'
#' @param propensity Result of `.propensity_verdict()`.
#' @param x_name,z_name Names of the two arguments in the test.
#' @returns One sentence without a full stop.
#' @noRd
#' @keywords internal
.propensity_refusal <- function(propensity, x_name = "x", z_name = "z") {
  finding <- switch(
    propensity$failed,
    mean = sprintf(
      "the residuals of `%s` given `%s` from the propensity model still depend on `%s`",
      x_name,
      z_name,
      z_name
    ),
    guided = sprintf(
      paste0(
        "the residuals of `%s` given `%s` from the propensity model still ",
        "follow the outcome as `%s` predicts it"
      ),
      x_name,
      z_name,
      z_name
    ),
    spread = sprintf(
      "the check of the spread of `%s` given `%s` found a misfit of the propensity model",
      x_name,
      z_name
    )
  )
  p_value <- switch(
    propensity$failed,
    mean = propensity$check_p_value,
    guided = propensity$guided_p_value,
    spread = propensity$spread_p_value
  )
  paste0(
    finding,
    " (p = ",
    formatC(p_value, digits = 3L, format = "f"),
    "), so its bins may not group exchangeable rows"
  )
}

# Class of the warning for each reason to give no verdict.
.no_verdict_class <- c(
  interactions_not_fitted = "kernR_interactions_not_fitted",
  no_overlap = "kernR_no_overlap",
  propensity_refused = "kernR_propensity_refused",
  low_ess = "kernR_low_ess"
)

#' Short text for a reason to give no verdict
#'
#' @param no_verdict The `no_verdict` element of a result.
#' @returns A string for `print()` and the manifest.
#' @noRd
#' @keywords internal
.no_verdict_label <- function(no_verdict) {
  switch(
    no_verdict,
    interactions_not_fitted = "too few rows for the confounders",
    no_overlap = "the confounders almost decide the treatment",
    propensity_refused = "propensity model refused",
    low_ess = "too little overlap between the groups"
  )
}

#' Warn that a test gives no verdict
#'
#' @param test Name of the test.
#' @param no_verdict Reason, a name of `.no_verdict_class`.
#' @param ... Sentences that follow "no verdict, `p_value` is NA".
#' @returns The warning, invisibly.
#' @noRd
#' @keywords internal
.warn_no_verdict <- function(test, no_verdict, ...) {
  warning(warningCondition(
    paste0(test, "(): no verdict, `p_value` is NA", ...),
    class = .no_verdict_class[[no_verdict]]
  ))
}

#' Warning text for too few rows
#' @noRd
#' @keywords internal
.too_few_rows_text <- function(n, z, fit) {
  sprintf(
    paste0(
      ". %d rows are too few to allow for interactions among %d confounders. ",
      "An interaction that is left out can look like an effect of the ",
      "treatment. Use fewer confounders, or more rows: this design needs %d."
    ),
    n,
    ncol(z),
    fit$rows_needed
  )
}

#' Groups for a doubly robust test, with a warning when it gives no verdict
#'
#' @param test Name of the test.
#' @param treatment Integer vector of 0 and 1.
#' @param covariates Numeric matrix of confounders.
#' @param fit Result of `.propensity_fit()`.
#' @param y Numeric matrix, the outcome.
#' @param max_bins Largest number of bins.
#' @param ess_warning Whether the effective sample size is below its floor.
#' @param low_ess Sentence that states the effective sample size.
#' @returns The result of `.propensity_verdict()`, whose `no_verdict` can also be
#'   `"low_ess"`, with the `reason` for a refused model.
#' @noRd
#' @keywords internal
.dr_verdict <- function(
  test,
  treatment,
  covariates,
  fit,
  y,
  max_bins,
  ess_warning,
  low_ess
) {
  out <- .propensity_verdict(
    treatment,
    covariates,
    fit,
    max_bins = max_bins,
    y = y
  )
  if (is.null(out$no_verdict) && ess_warning) {
    out$no_verdict <- "low_ess"
  }
  if (is.null(out$no_verdict)) {
    return(out)
  }
  if (out$no_verdict == "propensity_refused") {
    out$reason <- .propensity_refusal(out, "treatment", "covariates")
  }
  see_overlap <- paste0(
    " See how far the two groups overlap with ",
    "assess_overlap(result$weights, treatment). It may help to limit the ",
    "question to rows where both treatments occur"
  )
  section <- paste0(" See the section 'Strong confounding' in ?", test, ".")
  .warn_no_verdict(
    test,
    out$no_verdict,
    switch(
      out$no_verdict,
      interactions_not_fitted = .too_few_rows_text(
        length(treatment),
        covariates,
        fit
      ),
      no_overlap = paste0(
        sprintf(
          paste0(
            ". For %.0f%% of the rows the confounders decide almost with ",
            "certainty who is treated (a chance below 1%% or above 99%%), so too ",
            "few rows are left to compare."
          ),
          100 * .propensity_certain(fit)
        ),
        see_overlap,
        ".",
        section
      ),
      propensity_refused = paste0(
        ": ",
        out$reason,
        ". Add interactions or transformed confounders as ",
        "columns of `covariates`."
      ),
      low_ess = paste0(
        ". ",
        low_ess,
        " A p-value from so few rows is not reliable. This ",
        "happens when the confounders decide almost completely who is treated.",
        see_overlap,
        ", or to collect more such rows.",
        section
      )
    )
  )
  out
}

#' Stop when a propensity model is asked for that was withdrawn
#' @noRd
#' @keywords internal
.check_propensity_model <- function(propensity_model, test) {
  withdrawn <- c("ranger", "xgboost")
  if (
    is.character(propensity_model) &&
      length(propensity_model) == 1L &&
      propensity_model %in% withdrawn
  ) {
    stop(errorCondition(
      paste0(
        test,
        "(): propensity_model = \"",
        propensity_model,
        "\" was ",
        "withdrawn in kernR 0.14.0. In simulation its weights gave up to 12.5% ",
        "false positives at the 5% level and less power. Use the default, ",
        "\"logistic\", which holds smooth effects and interactions."
      ),
      class = "kernR_propensity_model_withdrawn"
    ))
  }
  match.arg(propensity_model, "logistic")
}
