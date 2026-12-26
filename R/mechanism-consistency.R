# mechanism-consistency.R -- the mechanism-consistency test.
#
# The test asks a question the model-free tests cannot: does an observed treatment
# effect agree with the effect a calibrated mechanistic model predicts? The
# reference distribution is built from the model's own posterior-predictive
# draws, so the null and the alternative are both mechanism-implied. The test
# statistic is kernR's weighted bd-HSIC, assembled here against that custom
# reference via the exported `weighted_hsic_stat()` / `resolve_bandwidth()`
# primitives -- the statistic IS kernR's bd-HSIC, scored against a model band
# rather than a permutation band. Backdoor adjustment reuses kernR's
# density-ratio machinery so an observational, confounded treatment is handled
# correctly.

# --- internal helpers --------------------------------------------------------

#' Gaussian gram matrix at the median-heuristic bandwidth
#'
#' @param v Numeric vector or matrix of observations.
#' @returns A square kernel matrix, the RBF gram at the data-resolved bandwidth.
#' @noRd
#' @keywords internal
.mc_kgram <- function(v) {
  v <- as.matrix(v)
  kernel_matrix(v, kernel = resolve_bandwidth(kernel_spec(), v))
}

#' Backdoor density-ratio weights w(t, z) = p*(t) / p(t | z)
#'
#' Breaks the T <- Z -> Y confounding path by reweighting the observational
#' sample toward the interventional treatment marginal. Returns unit weights
#' (plain HSIC) when there are no confounders. Carries the proxymix C4
#' fit-quality flag through as an attribute when that backend is used.
#'
#' @param treatment Numeric treatment vector.
#' @param z Confounder matrix, or `NULL` for the unadjusted statistic.
#' @param method Character density-ratio backend passed to [fit_density_ratio()].
#' @returns A numeric weight vector with a `fit_quality` attribute.
#' @noRd
#' @keywords internal
.mc_backdoor_weights <- function(treatment, z, method) {
  if (is.null(z)) {
    return(rep(1, length(treatment)))
  }
  fit <- fit_density_ratio(x = as.matrix(treatment), z = as.matrix(z),
                           method = method)
  w <- as.numeric(predict_density_ratio(fit, as.matrix(treatment),
                                         as.matrix(z), type = "weight"))
  attr(w, "fit_quality") <- fit$fit_quality
  w
}

#' Coerce a posterior argument to a numeric draw matrix
#'
#' @param posterior A numeric matrix or data.frame of posterior parameter draws,
#'   one row per draw.
#' @returns A numeric matrix of draws.
#' @noRd
#' @keywords internal
.mc_posterior <- function(posterior) {
  if (!is.matrix(posterior) && !is.data.frame(posterior)) {
    stop("`posterior` must be a matrix or data.frame of parameter draws ",
         "(one row per draw).", call. = FALSE)
  }
  m <- as.matrix(posterior)
  if (!is.numeric(m)) {
    stop("`posterior` must contain only numeric parameter columns; drop any ",
         "label column before calling `mechanism_consistency_test()`.", call. = FALSE)
  }
  m
}

# Level of the check that the mechanism holds the effect of the confounders
.mc_confounder_check_level <- 0.05

# Largest row-to-row spread of the baseline contrast, as a share of the noise
# standard deviation, at which the default baseline is accepted
.mc_baseline_tolerance <- 0.1

#' Columns that let a regression follow a curve in one variable
#'
#' A natural spline with 4 terms for 10 or more distinct values, otherwise
#' polynomial terms up to the fourth power or one fewer than the values.
#'
#' @param v Numeric vector.
#' @returns Matrix of regression columns, or `v` for one or two values.
#' @noRd
#' @keywords internal
.mc_curve_terms <- function(v) {
  values <- unique(v)
  if (length(values) >= 10L) {
    # quartiles of the distinct values stay inside the range under heavy ties
    knots <- stats::quantile(values, c(0.25, 0.5, 0.75), names = FALSE)
    return(splines::ns(v, knots = knots))
  }
  if (length(values) > 2L) {
    return(stats::poly(v, min(4L, length(values) - 1L)))
  }
  v
}

#' Does the model residual still depend on the confounders?
#'
#' F statistic of the confounders (curves and products of pairs) in a
#' regression of the residual on a curve of the treatment. The curve takes up a
#' real treatment effect the model lacks. The null distribution comes from
#' random sign flips of the residuals of the regression without the
#' confounders, which allows the noise to differ between rows.
#'
#' @param residual Outcome less the model at the posterior mean.
#' @param treatment Numeric treatment vector.
#' @param confounders Confounder matrix, or `NULL`.
#' @param n_flips Number of sign flips.
#' @returns List with `ok`, `p_value` and `reason`. All are `NA` without
#'   confounders, and when the statistic cannot be computed.
#' @noRd
#' @keywords internal
.mc_confounder_check <- function(
  residual,
  treatment,
  confounders,
  n_flips = 199L
) {
  unchecked <- list(ok = NA, p_value = NA_real_, reason = NA_character_)
  if (is.null(confounders) || !all(is.finite(residual))) {
    return(unchecked)
  }
  z <- as.matrix(confounders)
  n <- length(residual)

  # Regressions without and with the confounders ------------------------------
  without <- cbind(1, .mc_curve_terms(treatment))
  curves <- lapply(seq_len(ncol(z)), function(j) .mc_curve_terms(z[, j]))
  with <- cbind(without, do.call(cbind, curves))
  if (ncol(z) > 1L) {
    products <- utils::combn(ncol(z), 2L, function(j) z[, j[1L]] * z[, j[2L]])
    if (qr(cbind(with, products))$rank < n) {
      with <- cbind(with, products)
    }
  }
  qr_without <- qr(without)
  qr_with <- qr(with)
  if (qr_with$rank >= n || qr_with$rank == qr_without$rank) {
    return(unchecked)
  }

  # Statistic and its sign-flip distribution ----------------------------------
  start <- qr.resid(qr_without, residual)
  signs <- matrix(sample(c(-1, 1), n * n_flips, replace = TRUE), n)
  start <- cbind(start, start * signs)
  rss_without <- colSums(qr.resid(qr_without, start)^2)
  rss_with <- colSums(qr.resid(qr_with, start)^2)
  f <- (rss_without - rss_with) / rss_with
  if (!all(is.finite(f))) {
    return(unchecked)
  }
  p_value <- .permutation_p_value(f[-1L], f[[1L]])
  ok <- p_value > .mc_confounder_check_level
  reason <- if (ok) {
    NA_character_
  } else {
    paste0(
      "the outcome still depends on the confounders after the prediction of ",
      "the mechanism is taken out (p = ",
      formatC(p_value, digits = 3L, format = "f"),
      "): the mechanism may lack an effect of a confounder, or a treatment ",
      "effect that differs with it, and false positives can then be far above ",
      "`alpha` -- include the confounders in `X` and in the mechanism"
    )
  }
  list(ok = ok, p_value = p_value, reason = reason)
}

#' Does the null depend on a baseline the user did not choose?
#'
#' For each row, takes the model outcome at `baseline` less that at the lowest
#' observed treatment, averaged over the posterior draws. The null depends on
#' the baseline when this contrast differs between rows.
#'
#' @param mechanism,theta,x The mechanism, posterior draws and covariates.
#' @param baseline Default baseline.
#' @param lowest Lowest observed treatment.
#' @param noise_sd Noise standard deviation.
#' @returns List with `ok`, `spread` (standard deviation of the contrast over
#'   rows) and `reason`.
#' @noRd
#' @keywords internal
.mc_baseline_check <- function(
  mechanism,
  theta,
  x,
  baseline,
  lowest,
  noise_sd
) {
  n <- nrow(x)
  contrast <- numeric(n)
  for (s in seq_len(nrow(theta))) {
    contrast <- contrast +
      mechanism(theta[s, ], x, rep(baseline, n)) -
      mechanism(theta[s, ], x, rep(lowest, n))
  }
  spread <- stats::sd(contrast / nrow(theta))
  ok <- isTRUE(spread <= .mc_baseline_tolerance * noise_sd)
  reason <- if (ok) {
    NA_character_
  } else {
    paste0(
      "`baseline` was not given and the null depends on it, because the ",
      "treatment effect of the mechanism differs between rows. The default, ",
      "the mean treatment ",
      signif(baseline, 3L),
      ", is right only if untreated units behave as at that value -- set ",
      "`baseline` to the untreated level (0 for a dose)"
    )
  }
  list(ok = ok, spread = spread, reason = reason)
}

# --- the mechanism-consistency test ---------------------------------------

#' Mechanism-consistency test
#'
#' Tests whether an observed treatment effect is consistent with the effect a
#' calibrated mechanistic model predicts. Unlike a model-free causal test, which
#' asks only whether treatment and outcome are associated, it anchors both the
#' null and the alternative in a process model: the reference distribution is
#' built from the model's own posterior-predictive draws. The verdict is
#' three-way -- the data are consistent with the model-implied effect, the data
#' show an effect the model does not predict, or there is no detectable effect.
#'
#' @param posterior A numeric matrix or data.frame of posterior parameter draws,
#'   one row per draw, columns in the order the `mechanism` expects. Typically
#'   the parameter ensemble of a fitted simulator (for example a PESTO IES
#'   posterior); any numeric draw matrix is accepted.
#' @param mechanism A function `mechanism(theta, X, t)` that, given one posterior
#'   draw `theta` (a numeric vector), a covariate matrix `X` (`n` by `p`), and a
#'   treatment vector `t` (length `n` or scalar), returns the model-implied mean
#'   outcome `E[Y]` as a length-`n` numeric vector.
#' @param X Numeric matrix of covariates, `n` rows. Use a single constant column
#'   when the mechanism has no covariate dependence.
#' @param treatment Numeric treatment vector of length `n`. Binary or continuous;
#'   the construction adapts via `treatment_type`.
#' @param outcome Numeric outcome vector of length `n`.
#' @param confounders Numeric matrix of backdoor confounders, or `NULL` (default)
#'   for the unadjusted statistic. When supplied, density-ratio weights break the
#'   backdoor path so an observational treatment is handled correctly. The
#'   mechanism must hold their effect on the outcome too (see *Check of the
#'   confounder effect*).
#' @param density_ratio Character density-ratio backend used for backdoor
#'   adjustment, passed to [fit_density_ratio()]. Default is `"logistic"`.
#' @param h0_mode Character null construction. The only value is
#'   `"model_without_treatment"`: the outcome is simulated from the mechanism
#'   with every row at `baseline`, so the model keeps the effect of the
#'   covariates and has no treatment effect. The former default,
#'   `"permute_within_model"`, is withdrawn and stops with an error of class
#'   `"kernR_permute_within_model_withdrawn"`.
#' @param treatment_type Character. `"auto"` (default) calls a treatment with two
#'   or fewer distinct levels binary, otherwise continuous. Both contrast the
#'   lowest with the highest observed value, so a two-valued treatment may be
#'   coded 0 and 1, 1 and 2, or in any other way the mechanism understands. The
#'   type sets the default of `baseline`.
#' @param mechanism_provenance Optional. A record of where the `mechanism`'s
#'   calibration came from (e.g. a PESTO manifest `run_id` + `apsim_version`, a
#'   citation, a fitted-model handle). The test builds its entire reference band
#'   from the `mechanism` and cannot itself verify the calibration corresponds
#'   to reality; supplying this declares the mechanism grounded. When `NULL`
#'   (the default), the result's `grounding` is `"ungrounded"` and the
#'   human-facing `verdict` string is suffixed `[ungrounded]` so a verdict built
#'   on an un-grounded mechanism is never presented as unconditionally
#'   confident (Independent Oracle Principle). The `decision` enum is unchanged.
#' @param posterior_provenance Optional. The analogous record for the
#'   `posterior` draws; carried through to the result for completeness.
#' @param baseline Numeric. The untreated level, at which the mechanism is
#'   evaluated for the null. Defaults to the lower level of a binary treatment
#'   and to the mean of a continuous one. Set it for a dose, usually to `0`:
#'   see *Choice of the baseline*.
#' @param noise_sd Numeric observation-noise standard deviation for the
#'   model-implied draws, or `NULL` (default) to estimate it from the model
#'   residual at the posterior mean. The model residual is shape-correct for a
#'   saturating dose-response, where a treatment-only detrend would leave
#'   curvature and over-noise the reference band.
#' @param n_perm Integer number of model-implied reference replicates. Default is
#'   `300L`.
#' @param alpha Numeric significance level. Default is `0.05`.
#' @param seed Integer random seed, or `NULL`. Set it for a reproducible
#'   reference distribution.
#'
#' @returns An object of class `"mechanism_consistency_result"`: a list carrying the observed
#'   bd-HSIC statistic, the H0 tail p-value and in-tail flag, the H1 central
#'   interval, the H1 consistency flag and percentile, a `borderline` flag, the
#'   three-way `decision`, a `posterior_adequacy` diagnostic, and the reference
#'   draws. `confounder_check` is a list with `ok`, `p_value` and `reason`; `ok`
#'   is `NA` without `confounders`, or when the check cannot be computed.
#'   `baseline_check` is a list with `ok`, `spread` (the standard deviation the
#'   check uses, `NA` when it is not needed) and `reason`. When
#'   `posterior_adequacy`, `confounder_check` or `baseline_check` has `ok =
#'   FALSE`, the result has the extra class `"kernR_abstention"`: the numbers and
#'   the decision are as computed but should not be relied on. A `print()`
#'   method is provided.
#'
#' @details
#' The statistic is a weighted bd-HSIC between treatment and outcome, identical
#' to the engine [bd_hsic_test()] uses. It differs in the reference: rather
#' than a permutation null, it draws `n_perm` model-implied replicates, sampling
#' a posterior draw with replacement each time so the band integrates over the
#' posterior. The alternative band H1 is the model's prediction at the observed
#' treatment; the null band H0 is its prediction with every row at `baseline`. The
#' observed statistic is read against both: a small H0 tail p-value means an
#' effect is present, and consistency with the H1 band means that effect matches
#' the model's prediction.
#'
#' A posterior-adequacy guard protects against a degenerate H1 band. When the
#' posterior pins the model-implied *effect* too precisely (effect coefficient
#' of variation below `0.02`), "consistency with H1" is not meaningful; the guard
#' warns and flags `posterior_adequacy$ok = FALSE`. The remedy is to widen the
#' posterior at its source, for example with ensemble inflation in the simulator
#' calibration. The guard reads the spread of the effect itself, not per-
#' parameter spread, so a well-identified nuisance covariate does not trip it.
#'
#' @section Check of the confounder effect:
#' The weights do not remove the need for a mechanism that holds the effect of
#' the confounders on the outcome. In simulation with 200 rows, confounders that
#' explained 60% of the treatment and a mechanism without their effect, the test
#' rejected 12% to 18% of true nulls at the 5% level when the effect was linear,
#' and nearly all when it was curved. With a two-valued treatment that depended
#' less on the confounder it rejected 8%.
#'
#' With `confounders`, the test therefore checks whether the outcome less the
#' prediction of the mechanism still depends on them once the treatment is
#' accounted for, at the 5% level. A real treatment effect the mechanism does
#' not predict does not trigger the check. When it finds dependence, the test
#' warns, sets `confounder_check$ok = FALSE` and declines its verdict.
#'
#' What it sees: linear and curved effects of single confounders, and products
#' of pairs if there are enough rows. In the same simulations it found every kind
#' of fully omitted effect in at least 99% of data sets.
#'
#' What it can miss or misread:
#' \itemize{
#'   \item Effects of another shape, and confounders that were not supplied.
#'   \item Small omissions. With five confounders and one left out it found 40%
#'     at 100 rows and 87% at 200.
#'   \item It also fires when the treatment effect differs with a confounder in a
#'     way the mechanism lacks. The test then declines although the effect is
#'     real.
#'   \item It declines about 5% of correct mechanisms, and about 6% when the
#'     noise spreads with a confounder. It judges the mechanism at the posterior
#'     mean, so an uncertain confounder coefficient adds to that (10% in one
#'     setting).
#' }
#'
#' @section Choice of the baseline:
#' `baseline` must be the untreated level. It does not matter when the treatment
#' effect of the mechanism is the same in every row. When the effect differs with
#' a covariate, the null contains that difference at `baseline`, and a wrong
#' value gives false positives if the treatment is confounded.
#'
#' The default for a continuous treatment is its mean, which is wrong for a
#' dose. If `confounders` are given and `baseline` is not, the test compares the
#' predictions at the mean and at the lowest observed treatment. When their
#' difference varies between rows by more than 0.1 of `noise_sd` (standard
#' deviation), it warns with class `"kernR_baseline_not_set"`, sets
#' `baseline_check$ok = FALSE` and declines its verdict.
#'
#' A wrong `baseline` that you set yourself is not detected. In one simulated
#' setting it led to 12.4% rejections of true nulls at the 5% level.
#'
#' @references
#' Hu, R., Sejdinovic, D., & Evans, R. J. (2024). A kernel test for causal
#' association via noise contrastive backdoor adjustment. *JMLR*, 25(160), 1-56.
#'
#' @examples
#' set.seed(1)
#' n <- 80
#' nrate <- runif(n, 0, 200)
#' yield <- 1.1 + 4.2 * (1 - exp(-0.018 * nrate)) + rnorm(n, 0, 0.25)
#' post <- cbind(ymax = rnorm(200, 4.2, 0.30),
#'               rate = rnorm(200, 0.018, 0.004),
#'               y0   = rnorm(200, 1.1, 0.15))
#' mitscherlich <- function(theta, X, t) {
#'   theta[3] + theta[1] * (1 - exp(-theta[2] * t))
#' }
#' res <- mechanism_consistency_test(post, mitscherlich, X = matrix(1, n, 1),
#'                  treatment = nrate, outcome = yield, n_perm = 100, seed = 1)
#' print(res)
#' res$grounding            # "ungrounded" -- no mechanism provenance declared
#'
#' # Declaring mechanism provenance grounds the verdict (Independent Oracle
#' # Principle). The test builds its whole reference band from `mechanism`, which it
#' # cannot itself check against reality; naming where the calibration came from
#' # -- a citation, a fitted-model handle, or a PESTO manifest's run id and the
#' # simulator version it was calibrated with -- moves `grounding` from
#' # "ungrounded" to "grounded".
#' res_grounded <- mechanism_consistency_test(
#'   post, mitscherlich, X = matrix(1, n, 1),
#'   treatment = nrate, outcome = yield, n_perm = 100, seed = 1,
#'   mechanism_provenance = list(
#'     run_id = "ies-2026-06-12-0042",
#'     simulator = "APSIM NG 2024.6.7579",
#'     reference = "Mitscherlich (1909) N-response form"
#'   )
#' )
#' res_grounded$grounding   # "grounded"
#'
#' @family causal association tests
#' @export
mechanism_consistency_test <- function(posterior, mechanism, X, treatment, outcome,
                      confounders = NULL,
                      density_ratio = "logistic",
                      h0_mode = "model_without_treatment",
                      treatment_type = c("auto", "binary", "continuous"),
                      baseline = NULL,
                      noise_sd = NULL,
                      n_perm = 300L,
                      alpha = 0.05,
                      mechanism_provenance = NULL,
                      posterior_provenance = NULL,
                      seed = NULL) {
  if (identical(h0_mode, "permute_within_model")) {
    stop(errorCondition(
      paste0(
        "`h0_mode = \"permute_within_model\"` is withdrawn. It also breaks the ",
        "link between the outcome and the confounders, so the test rejected ",
        "far too many true nulls when they drive the treatment. Use the ",
        "default, `\"model_without_treatment\"`."
      ),
      class = "kernR_permute_within_model_withdrawn"
    ))
  }
  h0_mode <- match.arg(h0_mode)
  treatment_type <- match.arg(treatment_type)
  if (!is.function(mechanism)) {
    stop("`mechanism` must be a function(theta, X, t) returning E[Y].",
         call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)

  Theta <- .mc_posterior(posterior)
  X  <- as.matrix(X)
  Tt <- as.numeric(treatment)
  Y  <- as.numeric(outcome)
  n  <- length(Y)
  S  <- nrow(Theta)

  # Resolve the treatment contrast ----------------------------------------
  # "auto" calls anything with two or fewer distinct levels binary. The
  # model-implied effect is the contrast of the lowest and highest observed
  # treatment; the baseline is the level at which the null holds the mechanism.
  if (treatment_type == "auto") {
    treatment_type <- if (length(unique(Tt)) <= 2L) "binary" else "continuous"
  }
  t_lo <- min(Tt)
  t_hi <- max(Tt)
  baseline_given <- !is.null(baseline)
  if (!baseline_given) {
    baseline <- if (treatment_type == "binary") t_lo else mean(Tt)
  }

  # Noise scale for the model-implied draws -------------------------------
  # The test is conditional on the calibrated mechanism, so the natural noise scale
  # is the model residual at the posterior mean -- Y minus the model's own
  # prediction at the observed treatment. A treatment-only detrend of a
  # saturating dose-response leaves curvature in the residual and over-noises
  # the reference draws; the model residual is shape-correct. Falls back to a
  # treatment detrend only when the mechanism prediction is non-finite.
  mhat <- tryCatch(mechanism(colMeans(Theta), X, Tt),
                   error = function(e) rep(NA_real_, n))
  if (is.null(noise_sd)) {
    noise_sd <- if (all(is.finite(mhat))) {
      stats::sd(Y - mhat)
    } else {
      detrend <- if (treatment_type == "binary") {
        stats::lm(Y ~ factor(Tt))
      } else {
        stats::lm(Y ~ stats::poly(Tt, min(2L, length(unique(Tt)) - 1L)))
      }
      stats::sd(stats::residuals(detrend))
    }
  }

  # Posterior-adequacy guard ----------------------------------------------
  # The concern is a model-implied treatment EFFECT the posterior pins too
  # precisely: then the H1 band is degenerate and "consistency with H1" is
  # meaningless. The right quantity is the posterior spread of the effect itself
  # -- mean[ M(theta; X, t_hi) - M(theta; X, t_lo) ] across draws -- not per-
  # parameter spread, so a well-identified nuisance covariate does not trip it.
  # Computed over ALL draws (deterministic), so the guard consumes no RNG and
  # never perturbs the reference-loop stream.
  .eff_of <- function(th) {
    mean(mechanism(th, X, rep(t_hi, n)) - mechanism(th, X, rep(t_lo, n)))
  }
  eff    <- apply(Theta, 1L, .eff_of)
  eff_cv <- stats::sd(eff) / (abs(mean(eff)) + 1e-12)
  post_ok <- eff_cv >= 0.02
  adequacy <- list(
    ok = post_ok, effect_cv = eff_cv, effect_mean = mean(eff),
    reason = if (post_ok) NA_character_ else paste0(
      "model-implied treatment effect is over-determined (effect coeff. of ",
      "variation ", sprintf("%.3g", eff_cv), " < 0.02): the posterior pins ",
      "the effect too precisely, so the H1 band is degenerate and the ",
      "mechanism-consistency verdict is unreliable -- widen the posterior ",
      "(for example with ensemble inflation) at its source first"))
  if (!post_ok) {
    warning("mechanism_consistency_test(): ", adequacy$reason, call. = FALSE)
  }

  # Baseline guard --------------------------------------------------------
  # Needed only for a default baseline above the lowest treatment, and with
  # confounders: without them the test holds its level whatever the baseline.
  skip_baseline <- baseline_given || is.null(confounders) || baseline == t_lo
  baseline_check <- if (skip_baseline) {
    list(ok = TRUE, spread = NA_real_, reason = NA_character_)
  } else {
    .mc_baseline_check(mechanism, Theta, X, baseline, t_lo, noise_sd)
  }
  if (!baseline_check$ok) {
    warning(warningCondition(
      paste0("mechanism_consistency_test(): ", baseline_check$reason),
      class = "kernR_baseline_not_set"
    ))
  }

  # Backdoor-adjusted weighted bd-HSIC ------------------------------------
  # Density-ratio weights break the T <- Z -> Y backdoor path so an
  # observational, confounded treatment is handled correctly. The treatment
  # kernel and weights are fixed across replicates (only Y varies).
  adjusted <- !is.null(confounders)
  w   <- .mc_backdoor_weights(Tt, confounders, density_ratio)
  Kt  <- .mc_kgram(Tt)
  whsic <- function(yv) weighted_hsic_stat(Kt, .mc_kgram(yv), w)
  obs_stat <- whsic(Y)

  # Model-implied reference draws -----------------------------------------
  # Each replicate samples a posterior draw with replacement, integrating over
  # p(theta | D_obs). H1 is the model's prediction at the OBSERVED treatment. H0
  # is its prediction with treatment held at the baseline, which keeps the
  # effect of the covariates.
  h1 <- numeric(n_perm)
  h0 <- numeric(n_perm)
  t_control <- rep(baseline, n)
  for (b in seq_len(n_perm)) {
    theta <- Theta[sample.int(S, 1L), ]
    Ysim  <- mechanism(theta, X, Tt) + stats::rnorm(n, sd = noise_sd)
    h1[b] <- whsic(Ysim)
    Y0    <- mechanism(theta, X, t_control) + stats::rnorm(n, sd = noise_sd)
    h0[b] <- whsic(Y0)
  }

  # Confounder check -------------------------------------------------------
  # Drawn after the reference replicates, which therefore stay the same for a
  # given seed.
  confounder_check <- .mc_confounder_check(Y - mhat, Tt, confounders)
  if (isFALSE(confounder_check$ok)) {
    warning("mechanism_consistency_test(): ", confounder_check$reason,
            call. = FALSE)
  }

  # Verdict ----------------------------------------------------------------
  p_h0 <- .permutation_p_value(h0, obs_stat)
  in_tail <- p_h0 < alpha
  q <- stats::quantile(h1, c(alpha / 2, 1 - alpha / 2), names = FALSE)
  h1_consistent <- obs_stat >= q[1] && obs_stat <= q[2]
  # Where obs sits within H1 (0 = below the model's effect, 1 = above). Values
  # near the interval edges are BORDERLINE -- the label is then fragile.
  h1_percentile <- mean(h1 <= obs_stat)
  borderline <- abs(h1_percentile - (1 - alpha / 2)) < 0.05 ||
                abs(h1_percentile - (alpha / 2)) < 0.05

  decision <- if (!in_tail) {
    "no_effect"
  } else if (h1_consistent) {
    "mechanism_consistent_effect"
  } else {
    "mechanism_inconsistent_effect"
  }

  # FX-9 (Independent Oracle Principle): The null + alternative bands are
  # built entirely from the caller-supplied `mechanism` (+ `posterior`), and
  # nothing here verifies that the mechanism's calibration corresponds to
  # reality. If the mechanism encodes a hallucinated APSIM fact, the verdict is
  # confidently wrong. We therefore LABEL the verdict's grounding rather than
  # emit it as unconditionally confident: `grounding` is "grounded" only when
  # the caller declares where the mechanism came from (`mechanism_provenance`),
  # else "ungrounded" (orchestra provenance vocabulary). The `decision` enum
  # is left intact for downstream consumers; the label rides in `grounding`
  # and the human-facing `verdict` string. Pure metadata -- nil statistical risk.
  grounding <- if (is.null(mechanism_provenance)) "ungrounded" else "grounded"
  verdict <- if (identical(grounding, "ungrounded") &&
                 decision %in% c("mechanism_consistent_effect",
                                 "mechanism_inconsistent_effect")) {
    paste0(decision, " [ungrounded]")
  } else {
    decision
  }

  result <- structure(
    list(observed_statistic = obs_stat,
         p_h0 = p_h0, in_tail = in_tail,
         h1_interval = q, h1_consistent = h1_consistent,
         h1_percentile = h1_percentile, borderline = borderline,
         decision = decision,
         grounding = grounding, verdict = verdict,
         mechanism_provenance = if (is.null(mechanism_provenance)) NA
                                else mechanism_provenance,
         posterior_provenance = if (is.null(posterior_provenance)) NA
                                else posterior_provenance,
         posterior_adequacy = adequacy,
         confounder_check = confounder_check,
         baseline_check = baseline_check,
         treatment_type = treatment_type, baseline = baseline,
         adjusted = adjusted, h0_mode = h0_mode,
         density_ratio = if (adjusted) density_ratio else NA_character_,
         dr_fit_quality = attr(w, "fit_quality"),
         h0_ref = h0, h1_ref = h1,
         n = n, n_posterior = S, alpha = alpha, noise_sd = noise_sd),
    class = "mechanism_consistency_result"
  )

  # K4 residual: stamp the typed abstention marker when a guard tripped (see
  # R/abstention.R).
  if (!post_ok || isFALSE(confounder_check$ok) || !baseline_check$ok) {
    result <- .mark_kernR_abstention(result)
  }
  result
}
