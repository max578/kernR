#' Doubly Robust Distributional Effect on the Treated Test (DR-DETT)
#'
#' Tests whether the distribution of the treated potential outcome Y(1)
#' differs from the control potential outcome Y(0) among the treated
#' subpopulation. Every kind of unit must have some chance of being untreated.
#'
#' @inheritParams dr_date_test
#' @inheritSection dr_date_test Propensity model
#' @inheritSection dr_date_test Strong confounding
#'
#' @return An object of class `"kernel_test_result"`. The `ess` element
#'   holds the effective sample size of the control reconstruction
#'   weights and `ess_warning` records whether it is below its floor. All other
#'   elements are as in [dr_date_test()], `no_verdict` included.
#'
#' @details
#' DR-DETT is analogous to DR-DATE but focuses on the **effect on the
#' treated** (ETT) rather than the average treatment effect. The treated
#' counterfactual Y(1) | T = 1 is observed directly, so only the
#' *control* arm needs an outcome model. The control counterfactual
#' Y(0) | T = 1 is reconstructed by augmented inverse-probability
#' weighting, reweighting controls by the treatment odds
#' \eqn{e(x) / (1 - e(x))} so that their covariate distribution matches
#' the treated. With `outcome_model = "krr"` the control conditional mean
#' embedding \eqn{\hat m_0} supplies the doubly robust augmentation;
#' `outcome_model = "zero"` returns the inverse-probability-weighted
#' statistic.
#'
#' It requires overlap on one side only: P(T = 1 | X) must stay away from 1, so
#' that every treated unit has comparable controls. It may be 0, so units that
#' could never be treated do no harm. Where nearly every unit is treated the
#' odds grow without bound, and [dr_date_test()] fails there too.
#'
#' @references
#' Fawkes, J., Hu, R., Evans, R. J., & Sejdinovic, D. (2024). Doubly
#' robust kernel statistics for testing distributional treatment effects.
#' *Transactions on Machine Learning Research*.
#'
#' @examples
#' set.seed(42)
#' n <- 300
#' x <- matrix(rnorm(n * 2), n, 2)
#' t <- rbinom(n, 1, plogis(0.5 * x[, 1]))
#' y <- t * rnorm(n, sd = 2) + (1 - t) * rnorm(n, sd = 1) + x[, 1]
#'
#' result <- dr_dett_test(y, t, x, n_permutations = 200, seed = 1)
#' print(result)
#'
#' @family distributional treatment effects
#' @export
dr_dett_test <- function(y, treatment, covariates,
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
  .check_propensity_model(propensity_model, "dr_dett_test")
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
  propensity_fit <- .propensity_fit(treatment, covariates)
  e_hat <- pmin(pmax(propensity_fit$mean, .propensity_trim),
                1 - .propensity_trim)

  kernel_y <- resolve_bandwidth(kernel_y, y)
  Ky <- kernel_matrix(y, kernel = kernel_y)

  # Only the control arm needs an outcome model for the ETT estimand
  # (treated outcomes are observed). Cross-fitted when cross_fit = TRUE.
  warn_reliability <- n_permutations > 0L
  if (outcome_model == "krr") {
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
    C0 <- .cme_coef_matrix(y, covariates, which(treatment == 0L), n,
      lambda, cross_fit, n_folds, fold_id, kernel_y, warn_reliability)
  } else {
    C0 <- matrix(0, n, n)
  }

  # ESS reliability gate on the treatment-odds control weights, relative
  # to the treated count (the ETT compares within the treated).
  n1 <- sum(treatment)
  ess <- effective_sample_size(((1 - treatment) * e_hat / (1 - e_hat))[treatment == 0L])
  ess_warning <- ess < min_ess_fraction * n1

  # Permutation groups, or the reason to give no verdict. A call without
  # permutations returns the statistic only.
  low_ess <- sprintf(
    paste0(
      "The untreated rows are too different from the treated ones: after ",
      "weighting, they count for about %.0f rows, of %d treated."
    ),
    ess, n1
  )
  propensity <- if (n_permutations > 0L) {
    .dr_verdict(
      "dr_dett_test",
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

  # Compute DR-DETT statistic
  stat_obs <- compute_dr_dett_stat(Ky, treatment, e_hat, C0)

  # Permutation null
  null_dist <- numeric(if (is.null(no_verdict)) n_permutations else 0L)
  for (p in seq_along(null_dist)) {
    t_perm <- .permute_within(treatment, propensity$groups)
    null_dist[p] <- compute_dr_dett_stat(Ky, t_perm, e_hat, C0)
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
      method = "DR-DETT",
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

#' Compute DR-DETT Test Statistic (augmented IPW, effect on the treated)
#'
#' @param Ky n x n outcome kernel matrix.
#' @param treatment Binary treatment vector.
#' @param e_hat Propensity scores.
#' @param C0 n x n control-arm conditional-mean-embedding coefficient
#'   matrix (zero matrix gives the inverse-probability-weighted statistic).
#'
#' @return Scalar test statistic.
#' @keywords internal
compute_dr_dett_stat <- function(Ky, treatment, e_hat, C0) {
  n <- length(treatment)
  t <- treatment
  n1 <- sum(t)

  if (n1 < 2) {
    return(0)
  }

  # Treated arm Y(1) | T = 1 is observed: uniform over the treated.
  beta1 <- t / n1

  # Control counterfactual Y(0) | T = 1 by augmented IPW, reweighting
  # controls by the treatment odds e / (1 - e) toward the treated
  # covariate distribution:
  #   beta_0 = (1/n1) [ u + C0^T (t - u) ],  u_i = (1 - t_i) e_i / (1 - e_i).
  # With C0 = 0 this is the inverse-probability-weighted ETT statistic.
  u <- (1 - t) * e_hat / (1 - e_hat)
  beta0 <- (u + as.numeric(crossprod(C0, t - u))) / n1

  d <- beta1 - beta0
  mmd2 <- as.numeric(crossprod(d, Ky %*% d))
  max(mmd2, 0)
}
