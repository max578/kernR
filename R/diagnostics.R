#' Assess Propensity Score Overlap
#'
#' Diagnoses overlap (positivity) between treated and control groups
#' by summarising the propensity score distributions.
#'
#' `overlap_fraction` is 1 minus the largest vertical gap between the empirical
#' distribution functions of the two groups' scores. It is 1 when the two
#' distributions are the same and 0 when a cut-off separates the groups. When
#' the odds of treatment rise with the score, as they do for the true propensity
#' score, it estimates the area shared by the two score densities. It depends on
#' the order of the scores only, so a few extreme scores change it little.
#' Random differences between small groups lower it.
#'
#' `overlap_warning` is `TRUE` when `overlap_fraction` is below 0.5. That limit
#' is a convention, not a test of positivity.
#'
#' Up to 0.13.0 `overlap_fraction` compared the ranges of the scores, which grow
#' as treatment depends more on the confounders. It could then report good
#' overlap for groups that hardly overlap.
#'
#' @param propensity A `propensity_fit` object or a numeric vector of scores.
#' @param treatment Binary treatment vector. Required if `propensity` is a
#'   numeric vector.
#'
#' @return A list of class `"overlap_diagnostic"` with:
#'   \describe{
#'     \item{treated}{Summary statistics of propensity scores for treated.}
#'     \item{control}{Summary statistics for controls.}
#'     \item{overlap_fraction}{Shared part of the two score distributions,
#'       from 0 to 1.}
#'     \item{overlap_warning}{Logical. `TRUE` when `overlap_fraction` is below
#'       0.5.}
#'   }
#'
#' @examples
#' set.seed(1L)
#' n <- 200L
#' treatment <- rbinom(n, 1L, 0.5)
#' scores <- plogis(rnorm(n) + 0.6 * treatment)
#' assess_overlap(scores, treatment)
#'
#' # Overlap for the propensity model of a doubly robust test
#' z <- matrix(rnorm(2L * n), n, 2L)
#' treated <- rbinom(n, 1L, plogis(z[, 1L]))
#' result <- dr_date_test(z[, 1L] + rnorm(n), treated, z,
#'                        n_permutations = 99L, seed = 1L)
#' assess_overlap(result$weights, treated)
#'
#' @family density ratio and propensity
#' @export
assess_overlap <- function(propensity, treatment = NULL) {
  if (inherits(propensity, "propensity_fit")) {
    scores <- propensity$scores
  } else {
    scores <- as.numeric(propensity)
  }

  if (is.null(treatment)) {
    stop("`treatment` is required.", call. = FALSE)
  }
  treatment <- as.integer(treatment)

  if (length(scores) != length(treatment)) {
    stop("The scores and `treatment` must have the same length.",
         call. = FALSE)
  }
  if (anyNA(scores) || anyNA(treatment)) {
    stop("The scores and `treatment` must have no missing values.",
         call. = FALSE)
  }

  s1 <- scores[treatment == 1]
  s0 <- scores[treatment == 0]
  if (length(s1) == 0L || length(s0) == 0L) {
    stop("`treatment` must have rows in both groups, coded 0 and 1.",
         call. = FALSE)
  }

  treated_summary <- c(
    min = min(s1), q25 = unname(quantile(s1, 0.25)),
    median = median(s1), q75 = unname(quantile(s1, 0.75)),
    max = max(s1)
  )
  control_summary <- c(
    min = min(s0), q25 = unname(quantile(s0, 0.25)),
    median = median(s0), q75 = unname(quantile(s0, 0.75)),
    max = max(s0)
  )

  # Largest gap between the two distribution functions, over all scores
  at <- unique(scores)
  overlap_frac <- 1 - max(abs(stats::ecdf(s1)(at) - stats::ecdf(s0)(at)))

  structure(
    list(
      treated = treated_summary,
      control = control_summary,
      overlap_fraction = overlap_frac,
      overlap_warning = overlap_frac < 0.5
    ),
    class = "overlap_diagnostic"
  )
}

#' @export
print.overlap_diagnostic <- function(x, ...) {
  cat("Propensity Score Overlap Diagnostic\n\n")
  cat("Treated:  ", paste(names(x$treated), "=",
    formatC(x$treated, digits = 3, format = "f"),
    collapse = ", "
  ), "\n")
  cat("Control:  ", paste(names(x$control), "=",
    formatC(x$control, digits = 3, format = "f"),
    collapse = ", "
  ), "\n")
  cat("Overlap:  ", formatC(x$overlap_fraction * 100, digits = 1, format = "f"), "%\n")
  if (x$overlap_warning) {
    cat("WARNING: Poor overlap detected. If some units could never be treated, ",
        "consider dr_dett_test().\nIt does not help where nearly every unit ",
        "is treated.\n", sep = "")
  }
  invisible(x)
}

#' Plot Weight Diagnostics
#'
#' Plots the distribution of importance weights with effective sample
#' size annotation.
#'
#' @param weights Numeric vector of importance weights.
#' @param main Title. Default is "Weight Distribution".
#'
#' @return Invisibly returns `weights`.
#' @examples
#' set.seed(1L)
#' weights <- rgamma(200L, shape = 2, rate = 2)
#' plot_weights(weights)
#'
#' @family density ratio and propensity
#' @export
plot_weights <- function(weights, main = "Weight Distribution") {
  ess <- effective_sample_size(weights)
  n <- length(weights)

  hist(weights,
    breaks = 30,
    main = main,
    xlab = "Weight",
    col = "grey80",
    border = "grey60",
    freq = FALSE
  )
  abline(v = 1, col = "#0072B2", lwd = 2, lty = 2)
  legend("topright",
    legend = c(
      paste("ESS =", formatC(ess, digits = 1, format = "f"),
        "/", n
      ),
      paste("ESS ratio =", formatC(ess / n * 100, digits = 1, format = "f"), "%")
    ),
    bty = "n"
  )

  invisible(weights)
}
