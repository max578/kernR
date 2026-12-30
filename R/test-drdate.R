#' Doubly Robust Distributional Average Treatment Effect Test (DR-DATE)
#'
#' Tests whether the distributions of potential outcomes Y(1) and Y(0)
#' differ using a doubly robust kernel MMD statistic. Detects
#' distributional effects (variance, shape) that mean-based tests miss.
#'
#' @param y Numeric vector or matrix. Outcome variable.
#' @param treatment Binary vector (0/1). Treatment indicator.
#' @param covariates Numeric matrix, data.frame, or data.table. Confounders.
#' @param kernel_y Kernel specification for outcome space. Default is RBF.
#' @param propensity_model Character. `"logistic"` is the only value: the model
#'   described in the section *Propensity model*. `"ranger"` and `"xgboost"` were
#'   withdrawn in 0.14.0 and stop with an error of class
#'   `kernR_propensity_model_withdrawn`.
#' @param outcome_model Character. `"krr"` (kernel ridge regression,
#'   default) fits a conditional mean embedding for each arm and forms
#'   the doubly robust statistic; `"zero"` drops the outcome model and
#'   returns the inverse-probability-weighted (singly robust) statistic.
#' @param cross_fit Logical. If `TRUE` (default), the outcome model is estimated
#'   by `n_folds`-fold cross-fitting and evaluated out-of-fold. If `FALSE`, it is
#'   fitted in-sample (faster, but the test can be anti-conservative). The
#'   propensity model is always fitted to all rows.
#' @param n_folds Integer. Number of cross-fitting folds of the outcome model.
#'   Default is 5.
#' @param n_permutations Integer. Number of permutations. Default is 500.
#' @param n_bins Integer. Largest number of propensity score bins, inside which
#'   the treatment is permuted. Default is 40. A bin holds at least 5 rows, so
#'   small samples get fewer bins.
#' @param regularisation Numeric or `"cv"`. Ridge parameter for the CME.
#'   Default is `"cv"`.
#' @param min_ess_fraction Numeric in (0, 1). The test gives no verdict when
#'   the effective sample size of the weights is below this fraction of all
#'   rows, or in [dr_dett_test()] of the treated rows. Default 0.1. See the
#'   section *Strong confounding*.
#' @param alpha Not used. The result has a p-value and no verdict, so compare
#'   `p_value` with your own level.
#' @param seed Integer or `NULL`. Random seed. Permutations are drawn
#'   through R's RNG, so a fixed `seed` makes the test fully reproducible.
#' @param verbose Logical. Print progress. Default is `FALSE`.
#'
#' @return An object of class `"kernel_test_result"`. The `ess` element
#'   holds the smaller of the two per-arm effective sample sizes and
#'   `ess_warning` records whether it is below its floor. `weights` holds the
#'   fitted chances of treatment, held to `[0.01, 0.99]`.
#'
#'   `no_verdict` is `NULL` when there is a p-value. Otherwise `p_value` is `NA`,
#'   [is_kernR_abstention()] returns `TRUE`, and `no_verdict` is the first of
#'   these reasons that applies, each with a warning of its own class:
#'   \describe{
#'     \item{`"interactions_not_fitted"`}{Too few rows for the number of
#'       confounders (`kernR_interactions_not_fitted`).}
#'     \item{`"no_overlap"`}{The confounders decide the treatment of most rows
#'       almost with certainty (`kernR_no_overlap`).}
#'     \item{`"propensity_refused"`}{The check of the propensity model failed
#'       (`kernR_propensity_refused`). `propensity_reason` says how.}
#'     \item{`"low_ess"`}{The effective sample size is below its floor
#'       (`kernR_low_ess`).}
#'   }
#'   `propensity_check` is `"accepted"`, `"refused"`, or `"not_checked"` when one
#'   of the first two reasons applies, with `propensity_check_p_value` and
#'   `propensity_guided_p_value` (see the section *Propensity model*).
#'   `n_groups` counts the bins. With `n_permutations = 0` only the statistic is
#'   computed and nothing is checked.
#'
#' @details
#' The DR-DATE test (Fawkes, Hu, Evans & Sejdinovic, 2024) constructs
#' doubly robust (augmented inverse-probability-weighted) estimators for
#' the counterfactual mean embeddings of Y(1) and Y(0) in a reproducing
#' kernel Hilbert space. For arm \eqn{a} the augmented embedding is
#' \deqn{\hat\mu_a = \frac{1}{n}\sum_i \tilde w_{a,i}
#'   \bigl(k(y_i,\cdot) - \hat m_a(x_i)\bigr) + \hat m_a(x_i),}
#' where \eqn{\hat m_a} is the conditional mean embedding fitted on arm
#' \eqn{a} and \eqn{\tilde w_{a,i}} are stabilised inverse-probability
#' weights. The statistic is \eqn{\|\hat\mu_1 - \hat\mu_0\|^2} in the
#' RKHS. Setting `outcome_model = "zero"` sets \eqn{\hat m_a \equiv 0}
#' and recovers the inverse-probability-weighted statistic.
#'
#' **Double robustness**: the statistic is consistent if *either* the
#' propensity model *or* the outcome (CME) model is correctly specified.
#' Cross-fitting of the outcome model (`cross_fit = TRUE`) removes the bias from
#' fitting and evaluating it on the same rows (Chernozhukov et al., 2018).
#'
#' **Permutation null**: the reference distribution permutes treatment
#' labels *within* propensity-score bins, holding the fitted models
#' fixed. The p-value therefore rests on the propensity model, whatever the
#' outcome model. It is approximate. Proposition 1 of Fawkes et al. (2024) gives
#' a valid p-value under exact matching: each matched set lies wholly in the
#' training or the test part, treatment is permuted within matched sets in both
#' parts, and the models are refitted for every permutation of the training
#' part. Here rows with similar fitted scores are grouped, all rows are
#' permuted, and the models are fitted once, on the rows that are tested.
#'
#' **Key advantage**: unlike DML or TMLE which test only for mean
#' shifts, DR-DATE detects *any* distributional difference including
#' changes in variance, skewness, or shape.
#'
#' @section Propensity model:
#' [bd_hsic_test()], `dr_date_test()` and [dr_dett_test()] share one model of the
#' treatment given the confounders. It is fitted to all rows, and the fit never
#' sees the outcome. [bd_hsic_test()] takes its score from a second, smoother
#' version of the fit. It holds a smooth curve for each confounder and smooth surfaces for
#' pairs of confounders, with penalties that shrink what the data do not support
#' ([mgcv::gam()]). A confounder with fewer than 10 distinct values enters as a
#' linear term, with its products. If it has 3 to 9 distinct values, a curved
#' effect of it on the treatment is therefore not in the model. If you expect
#' one, add its square as a column.
#'
#' With few rows, below 100 or with many confounders, the model holds straight
#' lines, squares and products only. For `d` numeric confounders it needs
#' `0.75 (d + 1) (d + 2)` rows: 9 for 2 confounders, 32 for 5, 99 for 10 and 204
#' for 15. With fewer rows the tests give no verdict, because an interaction that
#' is left out can look like an effect of the treatment. Design clusters need one
#' and a half rows more each. A single confounder has a straight line only below
#' 100 rows, so a curved relation usually ends without a verdict there. Its
#' square as a second column helps.
#'
#' The model does not cover interactions among three or more confounders, or
#' relations much finer than a few waves over the range of a confounder. A
#' surface for pairs needs room: there is none below 100 rows, and none with 10
#' confounders below about 195 rows. If you expect a relation that is not
#' covered, add it as a column of the confounders.
#'
#' Two checks look for what the model of the mean leaves out. The first asks whether the
#' residuals of the treatment still depend on the confounders. The second, new in
#' 0.15.0, predicts the outcome from the confounders, each row from the other
#' rows, and asks whether the residuals of the treatment follow that prediction.
#' It needs an outcome with one column.
#'
#' When either p-value is 0.025 or less, the test gives no verdict. With several
#' outcome columns only the first check is made, and its limit is 0.05. The
#' checks find some wrong models, not all, and fewer the fewer rows there are. A
#' model that passes them (`propensity_check` is `"accepted"`) can still be
#' wrong. The checks can also refuse a correct model. In simulations with a
#' model that held the right terms, they refused at most 4% of data sets.
#'
#' **A fast wavy interaction of two confounders can give false positives, often
#' without a warning.** This happens with few rows and, for some outcomes or with
#' many confounders, also with 500 rows. In simulations the log odds of treatment
#' and the outcome both held the same interaction, and the treatment had no
#' effect. The outcome had normal errors. The table gives false positives at the
#' 5% level, and data sets in which the checks refused the model (400 data sets
#' for each setting with 5 confounders and 500 rows, 600 for the others). Two
#' numbers under Refused are the lowest and highest of the three tests:
#'
#' | Interaction | Confounders | Rows | Refused | `bd_hsic_test()` | `dr_date_test()` | `dr_dett_test()` |
#' |---|---|---|---|---|---|---|
#' | `1.5 sin(4 z_1) z_2` | 5 | 200 | 10% | 79% | 65% | 62% |
#' | `1.5 sin(4 z_1) z_2` | 5 | 500 | 98.5% | 1% | 2% | 1% |
#' | `1.5 sin(4 z_1) z_2` | 2 | 500 | 71% to 72% | 4% | 3% | 3% |
#' | `1.5 sin(4 z_1) cos(3 z_2)` | 5 | 500 | 98% to 99% | 1% | 2% | 2% |
#' | `1.5 sin(2 z_1) sin(2 z_2)` | 5 | 500 | 30% to 34% | 2% | 1% | 1% |
#'
#' These rates count a data set without a p-value as no false positive. Where the
#' checks refuse most models, the rates are low because there is mostly no
#' p-value. If your test returned a p-value, use the next table. It shows how
#' often a returned p-value was 0.05 or less although there was no effect, as a
#' number when fewer than 10 were returned:
#'
#' | Interaction | Confounders | Rows | `bd_hsic_test()` | `dr_date_test()` | `dr_dett_test()` |
#' |---|---|---|---|---|---|
#' | `1.5 sin(4 z_1) z_2` | 5 | 200 | 88% | 72% | 69% |
#' | `1.5 sin(4 z_1) z_2` | 5 | 500 | 5 of 6 | 6 of 6 | 5 of 6 |
#' | `1.5 sin(4 z_1) z_2` | 2 | 500 | 14% | 11% | 11% |
#' | `1.5 sin(4 z_1) cos(3 z_2)` | 5 | 500 | 5 of 5 | 7 of 8 | 6 of 8 |
#' | `1.5 sin(2 z_1) sin(2 z_2)` | 5 | 500 | 3% | 1% | 2% |
#'
#' With 200 rows `dr_date_test()` rejected 65% of all data sets (72% in 0.14.1)
#' and [dr_dett_test()] 62% (69%). The drop comes only from refusals. Where both
#' versions give a p-value, it is the same.
#'
#' **With some outcomes, other shapes and more confounders the checks refuse fewer
#' wrong models.** The second check predicts the mean of the outcome. It finds
#' almost nothing when the confounders change only the spread of the outcome, and
#' less when the outcome has two values. For these two outcomes the tests gave
#' more false positives with 500 rows than with 200. There were 100 to 150 data
#' sets for each setting, so the rates can be off by about 10 points, and by more
#' where few p-values were returned. The columns marked "returned" count only data
#' sets with a p-value. [dr_dett_test()] was not run.
#'
#' | Interaction and outcome | Confounders | Rows | Refused | `bd_hsic_test()` | `dr_date_test()` | `bd_hsic_test()`, returned | `dr_date_test()`, returned |
#' |---|---|---|---|---|---|---|---|
#' | `1.5 sin(4 z_1) z_2`, two values | 5 | 200 | 5% to 6% | 52% | 36% | 55% | 38% |
#' | `1.5 sin(4 z_1) z_2`, two values | 5 | 500 | 29% to 30% | 65% | 63% | 93% | 89% |
#' | `1.5 sin(4 z_1) z_2`, spread only | 5 | 200 | 1% | 59% | 39% | 59% | 39% |
#' | `1.5 sin(4 z_1) z_2`, spread only | 5 | 500 | 3% | 88% | 72% | 90% | 74% |
#' | `1.5 sin(4 z_1) z_2`, normal errors | 10 | 500 | 58% to 63% | 42% | 37% | 42 of 42 | 37 of 37 |
#' | `1.5 sign(sin(3 z_1)) z_2`, normal errors | 5 | 500 | 63% to 65% | 25% | 32% | 68% | 91% |
#'
#' **These two checks do not test the propensity score that [bd_hsic_test()]
#' uses.** They test a less smooth fit, the one that `dr_date_test()` uses. With
#' 5 confounders and 200 rows the smoother score was closer to the true log odds
#' when these were a sum of straight lines (mean correlation 0.91 against 0.77
#' in 200 data sets). For `1.5 sin(4 z_1) z_2` it was further away (0.16 against
#' 0.32). A model that passes the checks can therefore still give a poor score.
#'
#' The wavy settings were not run with 100 rows in 0.15.0. In 0.14.0 the
#' interaction `1.5 sin(4 z_1) z_2`, with 5 confounders and normal errors, gave
#' 37% to 42% false positives there. If the treatment may follow such a pattern,
#' add it to the confounders as a column, for example `sin(4 * z1) * z2`.
#'
#' **Many confounders.** Up to 0.14.1 [bd_hsic_test()] gave too many false
#' positives with many confounders and many rows. In simulations a two-valued
#' treatment followed one of the confounders and had no effect. False positives
#' at the 5% level, with 95% intervals:
#'
#' | Confounders | Rows | Data sets | `bd_hsic_test()` | `dr_date_test()` |
#' |---|---|---|---|---|
#' | 5 | 200 | 1000 | 4.2% (3.0 to 5.6) | 4.8% (3.6 to 6.3) |
#' | 10 | 500 | 600 | 3.0% (1.8 to 4.7) | 3.7% (2.3 to 5.5) |
#' | 10 | 1000 | 500 | 3.8% (2.3 to 5.9) | not run |
#'
#' In the last setting [bd_hsic_test()] of 0.14.1 rejected 11.0% of the same data
#' sets (8.4 to 14.1). More than 10 confounders were not tried.
#'
#' A call takes seconds with a few hundred rows. With 1000 rows, 10 confounders
#' and the default 500 permutations [bd_hsic_test()] took 5 minutes on one core
#' and `dr_date_test()` 2 minutes. With 2000 rows and 2 confounders [bd_hsic_test()] took 2 minutes.
#'
#' @section Strong confounding:
#' The doubly robust tests compare treated and untreated rows that had a similar
#' chance of being treated. When the confounders decide almost completely who is
#' treated, few such rows exist, and a few rows carry most of the weight.
#'
#' `ess` says how many equally weighted rows the comparison is worth. If it is
#' below `min_ess_fraction` (default 0.1) of all rows, or in [dr_dett_test()] of
#' the treated rows, the test gives no verdict: `p_value` is `NA`, a warning of
#' class `kernR_low_ess` says why, and [is_kernR_abstention()] returns `TRUE`.
#' The statistic and `ess` are still returned. Use [assess_overlap()] to see
#' where the groups differ.
#'
#' The tests also give no verdict when for more than 60% of the rows the fitted
#' chance of treatment is below 1% or above 99% (class `kernR_no_overlap`). `ess`
#' can be large in that case, because all these rows get the same weight, and it
#' does not show the problem.
#'
#' A verdict can still be a little too ready to find an effect when confounding
#' is strong. In simulations without any effect, where one standard deviation of
#' a confounder multiplied the odds of treatment by 20 to 150, the verdicts given
#' at the 5% level were wrong more often than in 5 of 100: about 6 of 100 for
#' `dr_date_test()` (95% interval 5.3 to 6.6) and about 8 of 100 for
#' [dr_dett_test()] (7.4 to 9.3). With odds multiplied by 4.5 it was about 5 of
#' 100 for both. Treat a
#' p-value just below your level with care when [assess_overlap()] reports poor
#' overlap.
#'
#' Lowering `min_ess_fraction` brings the p-value back. It does not make it
#' reliable.
#'
#' @references
#' Fawkes, J., Hu, R., Evans, R. J., & Sejdinovic, D. (2024). Doubly
#' robust kernel statistics for testing distributional treatment effects.
#' *Transactions on Machine Learning Research*.
#'
#' Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C.,
#' Newey, W., & Robins, J. (2018). Double/debiased machine learning for
#' treatment and structural parameters. *The Econometrics Journal*,
#' 21(1), C1-C68.
#'
#' @examples
#' set.seed(42)
#' n <- 300
#' x <- matrix(rnorm(n * 2), n, 2)
#' logit_p <- 0.5 * x[, 1]
#' t <- rbinom(n, 1, plogis(logit_p))
#' y <- t * 1.0 + x[, 1] + rnorm(n, sd = 0.5)
#'
#' result <- dr_date_test(y, t, x, n_permutations = 200, seed = 1)
#' print(result)
#'
#' @family distributional treatment effects
#' @export
dr_date_test <- function(y, treatment, covariates,
                         kernel_y = kernel_spec(),
                         propensity_model = "logistic",
                         outcome_model = c("krr", "zero"),
                         cross_fit = TRUE,
                         n_folds = 5L,
                         n_permutations = 500L,
                         n_bins = 40L,
                         regularisation = "cv",
                         min_ess_fraction = 0.1,
                         alpha = 0.05,
                         seed = NULL,
                         verbose = FALSE) {
  cl <- match.call()
  .check_propensity_model(propensity_model, "dr_date_test")
  outcome_model <- match.arg(outcome_model)
  n_permutations <- as.integer(n_permutations)
  n_folds <- as.integer(n_folds)

  y <- validate_input(y, "y", min_n = 30)
  covariates <- validate_input(covariates, "covariates", min_n = 30)
  treatment <- as.integer(treatment)
  n <- nrow(y)

  if (length(treatment) != n || nrow(covariates) != n) {
    stop("All inputs must have the same number of observations.", call. = FALSE)
  }
  if (!all(treatment %in% c(0L, 1L))) {
    stop("`treatment` must be binary (0/1).", call. = FALSE)
  }

  if (!is.null(seed)) set.seed(seed)

  # Propensity model of all rows. It never sees y.
  if (verbose) message("Fitting the propensity model...")
  propensity_fit <- .propensity_fit(treatment, covariates)
  e_hat <- pmin(pmax(propensity_fit$mean, .propensity_trim),
                1 - .propensity_trim)

  # Resolve kernel and compute outcome kernel matrix
  kernel_y <- resolve_bandwidth(kernel_y, y)
  Ky <- kernel_matrix(y, kernel = kernel_y)

  # Conditional mean embedding coefficient matrices (out-of-fold when
  # cross_fit = TRUE). Zero matrices recover the IPW-only statistic.
  warn_reliability <- n_permutations > 0L
  if (outcome_model == "krr") {
    if (verbose) message("Fitting conditional mean embeddings...")
    lambda <- if (identical(regularisation, "cv")) {
      "cv"
    } else {
      as.numeric(regularisation)
    }
    fold_id <- if (cross_fit) {
      sample(rep(seq_len(n_folds), length.out = n))
    } else {
      rep(1L, n)
    }
    C1 <- .cme_coef_matrix(y, covariates, which(treatment == 1L), n,
      lambda, cross_fit, n_folds, fold_id, kernel_y, warn_reliability)
    C0 <- .cme_coef_matrix(y, covariates, which(treatment == 0L), n,
      lambda, cross_fit, n_folds, fold_id, kernel_y, warn_reliability)
  } else {
    C1 <- matrix(0, n, n)
    C0 <- matrix(0, n, n)
  }

  # Effective-sample-size reliability gate on the IPW weights
  ess1 <- effective_sample_size((treatment / e_hat)[treatment == 1L])
  ess0 <- effective_sample_size(((1 - treatment) / (1 - e_hat))[treatment == 0L])
  ess <- min(ess1, ess0)
  ess_warning <- ess < min_ess_fraction * n

  # Permutation groups, or the reason to give no verdict. A call without
  # permutations returns the statistic only.
  low_ess <- sprintf(
    paste0(
      "The treated and untreated rows are too different to compare: after ",
      "weighting, the group with less information counts for about %.0f ",
      "rows, of %d in all."
    ),
    ess, n
  )
  propensity <- if (n_permutations > 0L) {
    .dr_verdict(
      "dr_date_test",
      treatment,
      covariates,
      propensity_fit,
      y,
      max_bins = as.integer(n_bins),
      ess_warning = ess_warning,
      low_ess = low_ess
    )
  }
  no_verdict <- propensity$no_verdict

  # Observed statistic
  stat_obs <- compute_dr_date_stat(Ky, treatment, e_hat, C1, C0)

  if (verbose) message("Computing ", n_permutations, " permutations...")
  null_dist <- numeric(if (is.null(no_verdict)) n_permutations else 0L)
  for (p in seq_along(null_dist)) {
    t_perm <- .permute_within(treatment, propensity$groups)
    null_dist[p] <- compute_dr_date_stat(Ky, t_perm, e_hat, C1, C0)
  }

  p_value <- if (is.null(no_verdict)) {
    .permutation_p_value(null_dist, stat_obs)
  } else {
    NA_real_
  }

  result <- structure(
    list(
      statistic = stat_obs,
      p_value = p_value,
      method = "DR-DATE",
      n = n,
      n_permutations = n_permutations,
      null_distribution = null_dist,
      ess = ess,
      ess_warning = ess_warning,
      no_verdict = no_verdict,
      n_groups = if (n_permutations > 0L) propensity$n_bins,
      propensity_check = propensity$verdict,
      propensity_check_p_value = propensity$check_p_value,
      propensity_guided_p_value = propensity$guided_p_value,
      propensity_reason = propensity$reason,
      weights = e_hat,
      kernel_x = NULL,
      kernel_y = kernel_y,
      call = cl
    ),
    class = "kernel_test_result"
  )
  if (is.null(no_verdict)) result else .mark_kernR_abstention(result)
}

#' Compute DR-DATE Test Statistic (augmented IPW)
#'
#' @param Ky n x n outcome kernel matrix.
#' @param treatment Binary treatment vector.
#' @param e_hat Propensity scores.
#' @param C1,C0 n x n conditional-mean-embedding coefficient matrices for
#'   the treated and control arms. Row `i` holds the coefficients of
#'   \eqn{\hat m_a(x_i)} over the n outcome embeddings; zero matrices give
#'   the inverse-probability-weighted statistic.
#'
#' @return Scalar test statistic.
#' @keywords internal
compute_dr_date_stat <- function(Ky, treatment, e_hat, C1, C0) {
  n <- length(treatment)
  t <- treatment

  # Stabilised (Hajek) inverse-probability weights
  w1 <- t / e_hat
  w0 <- (1 - t) / (1 - e_hat)
  w1 <- w1 / mean(w1)
  w0 <- w0 / mean(w0)

  # Augmented (doubly robust) coefficient vectors over the n outcome
  # embeddings: alpha_a = (1/n) [ w_a + C_a^T (1 - w_a) ]. With C_a = 0
  # this reduces to the IPW coefficients w_a / n.
  alpha1 <- (w1 + as.numeric(crossprod(C1, 1 - w1))) / n
  alpha0 <- (w0 + as.numeric(crossprod(C0, 1 - w0))) / n

  d <- alpha1 - alpha0
  mmd2 <- as.numeric(crossprod(d, Ky %*% d))
  max(mmd2, 0)
}

#' Out-of-Fold Conditional-Mean-Embedding Coefficient Matrix
#'
#' Builds the n x n matrix `C` whose row `i` holds the coefficients of
#' the fitted conditional mean embedding \eqn{\hat m(x_i)} over the n
#' outcome embeddings \eqn{k(y_l, \cdot)}. The CME smoother weights are a
#' function of the conditioning (covariate) kernel only, so they are
#' valid coordinates over the global outcome basis. Columns are non-zero
#' only for the arm's training rows and, under cross-fitting, only for
#' rows outside `i`'s fold. An arm (or a fold's training arm) with fewer
#' than 10 units leaves a zero block (IPW-only for those rows); when
#' `warn = TRUE` this is surfaced via a single `warning()`.
#'
#' @keywords internal
.cme_coef_matrix <- function(y, covariates, arm_idx, n, lambda,
                             cross_fit, n_folds, fold_id, kernel_y,
                             warn = TRUE) {
  C <- matrix(0, n, n)
  if (length(arm_idx) < 10L) {
    if (warn) {
      warning("A treatment arm has fewer than 10 units; using IPW only (zero outcome model) for that arm.",
        call. = FALSE
      )
    }
    return(C)
  }
  if (!cross_fit) {
    cme <- fit_cme(covariates[arm_idx, , drop = FALSE],
      y[arm_idx, , drop = FALSE],
      kernel_y = kernel_y, lambda = lambda
    )
    C[, arm_idx] <- predict(cme, covariates)
    return(C)
  }
  any_fold_short <- FALSE
  for (k in seq_len(n_folds)) {
    test_i <- which(fold_id == k)
    if (length(test_i) == 0L) next
    train_arm <- arm_idx[fold_id[arm_idx] != k]
    if (length(train_arm) < 10L) {
      any_fold_short <- TRUE
      next # rows test_i stay zero -> IPW-only for those rows
    }
    cme <- fit_cme(covariates[train_arm, , drop = FALSE],
      y[train_arm, , drop = FALSE],
      kernel_y = kernel_y, lambda = lambda
    )
    C[test_i, train_arm] <- predict(cme, covariates[test_i, , drop = FALSE])
  }
  if (warn && any_fold_short) {
    warning("Some cross-fitting folds had fewer than 10 arm units; those rows fall back to IPW only.",
      call. = FALSE
    )
  }
  C
}
