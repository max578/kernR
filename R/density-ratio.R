#' Fit a Density-Ratio Model
#'
#' Trains a density-ratio estimator for the do-null reweighting
#' `w(x, z) = p*(x) / p(x | z)` used by [bd_hsic_test()]. The fitted
#' model is decoupled from evaluation: [predict_density_ratio()] applies
#' it to held-out rows, so train/test splits are honoured cleanly.
#'
#' The weight is `w(x, z) = p(x) / p(x | z) = p(x) p(z) / p(x, z)`, the
#' product-of-marginals density over the joint density.
#'
#' Four backends are supported (the `method` argument):
#'
#' * `"logistic"` (default), `"ranger"`, `"xgboost"` -- classifier-based
#'   noise-contrastive estimation. The classifier is trained to
#'   distinguish joint samples `(x, z)` from product-of-marginals
#'   samples `(x_perm, z)`; the density ratio is recovered from the
#'   calibrated class probabilities. Log-ratios are stored internally
#'   for numerical stability. The `"logistic"` backend standardises
#'   `x` and `z` on the training data and regresses on every column,
#'   square and pairwise product, so its log ratio is a full quadratic
#'   in `(x, z)`: exact when `(x, z)` is jointly Gaussian.
#' * `"proxymix"` -- Gaussian-mixture density-ratio. Fits one GMM to the
#'   joint sample cloud `(x, z)` and one to a permuted
#'   product-of-marginals cloud via `proxymix::fit_proxymix(regime =
#'   "sample")`; ratios are evaluated in log-space from
#'   `proxymix::dgmm()`. Per-GMM convergence diagnostics (BIC, AIC,
#'   final log-likelihood, iteration count) are surfaced on the
#'   returned fit; query them via `fit$diagnostics`.
#'
#' Introduced in kernR 0.0.0.9014 to close the documented-but-
#' unimplemented sample-split gap in [bd_hsic_test()] (see NEWS).
#' [estimate_density_ratio()] is now a thin backwards-compatible
#' wrapper that fits and predicts on the same data.
#'
#' @param x Numeric vector or matrix. Treatment variable (training).
#' @param z Numeric matrix or data.frame. Confounders (training).
#' @param method Character. Backend: `"logistic"` (default),
#'   `"ranger"`, `"xgboost"`, or `"proxymix"`.
#' @param n_noise Integer. Noise samples per real sample for
#'   classifier backends. Default `1L`.
#' @param proxymix_components Integer. Mixture components per density
#'   when `method = "proxymix"`. Default `2L`.
#' @param seed Integer or `NULL`. Random seed.
#'
#' @return An object of class `density_ratio_fit` (plus
#'   `density_ratio_fit_<method>` as the dispatch class). Carries:
#'   `method`, the backend-specific fit (`model` for classifiers;
#'   `fit_joint` + `fit_marg` for proxymix), `diagnostics`,
#'   `n_train`, `ncol_x`, `ncol_z`, `seed`. For `method = "proxymix"` it
#'   additionally carries `fit_quality` -- a single-verdict
#'   pass-through flag (`ok`, `status`, `reason`, per-GMM convergence)
#'   that [bd_hsic_test()] gates its verdict on when a mixture proxy
#'   fails to converge.
#' @seealso [predict_density_ratio()], [estimate_density_ratio()],
#'   [bd_hsic_test()].
#' @examples
#' set.seed(1L)
#' n <- 200L
#' z <- matrix(rnorm(n * 2L), n, 2L)
#' x <- z[, 1L] + rnorm(n)
#' fit <- fit_density_ratio(x, z, method = "logistic", seed = 1L)
#' fit$diagnostics
#'
#' @family density ratio and propensity
#' @export
fit_density_ratio <- function(x, z,
                              method = c("logistic", "ranger",
                                         "xgboost", "proxymix"),
                              n_noise = 1L,
                              proxymix_components = 2L,
                              seed = NULL) {
  method <- match.arg(method)
  x <- as.matrix(x)
  z <- as.matrix(z)
  n <- nrow(x)
  if (nrow(z) != n) {
    stop("`x` and `z` must have the same number of rows.",
         call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)

  if (method == "proxymix") {
    return(.fit_density_ratio_proxymix(x, z, proxymix_components, seed))
  }

  n_neg <- n * n_noise
  perm_idx <- sample.int(n, n_neg, replace = TRUE)
  x_perm <- x[perm_idx, , drop = FALSE]
  z_rep <- z[rep(seq_len(n), n_noise), , drop = FALSE]
  features_pos <- cbind(x, z)
  features_neg <- cbind(x_perm, z_rep)
  features <- rbind(features_pos, features_neg)
  labels <- c(rep(1L, n), rep(0L, n_neg))
  colnames(features) <- c(paste0("x", seq_len(ncol(x))),
                          paste0("z", seq_len(ncol(z))))

  # Training-data scaling for the logistic backend's quadratic features
  scaling <- NULL
  if (method == "logistic") {
    joint <- cbind(x, z)
    scale_sd <- apply(joint, 2L, stats::sd)
    scale_sd[scale_sd == 0] <- 1
    scaling <- list(center = colMeans(joint), scale = scale_sd)
  }

  model <- switch(method,
    logistic = {
      df <- data.frame(y = labels,
                       .quadratic_features(features, scaling))
      stats::glm(y ~ ., data = df, family = stats::binomial())
    },
    ranger = {
      if (!requireNamespace("ranger", quietly = TRUE)) {
        stop("Package 'ranger' required for method = 'ranger'.",
             call. = FALSE)
      }
      df <- data.frame(y = factor(labels), features)
      ranger::ranger(y ~ ., data = df, probability = TRUE,
                     num.trees = 500L)
    },
    xgboost = {
      if (!requireNamespace("xgboost", quietly = TRUE)) {
        stop("Package 'xgboost' required for method = 'xgboost'.",
             call. = FALSE)
      }
      dtrain <- xgboost::xgb.DMatrix(data = features, label = labels)
      xgboost::xgb.train(
        params = list(objective = "binary:logistic",
                      max_depth = 4L, eta = 0.1),
        data = dtrain, nrounds = 100L, verbose = 0L
      )
    }
  )

  structure(
    list(
      method        = method,
      model         = model,
      n_train       = n,
      n_noise       = as.integer(n_noise),
      ncol_x        = ncol(x),
      ncol_z        = ncol(z),
      feature_names = colnames(features),
      scaling       = scaling,
      diagnostics   = list(method = method, n_train = n,
                           n_noise = as.integer(n_noise)),
      seed          = seed
    ),
    class = c(paste0("density_ratio_fit_", method),
              "density_ratio_fit")
  )
}

#' Standardise columns, then append every square and pairwise product.
#' @noRd
#' @keywords internal
.quadratic_features <- function(features, scaling) {
  u <- sweep(sweep(features, 2L, scaling$center), 2L, scaling$scale, "/")
  pairs <- which(upper.tri(diag(ncol(u)), diag = TRUE), arr.ind = TRUE)
  products <- u[, pairs[, 1L], drop = FALSE] * u[, pairs[, 2L], drop = FALSE]
  colnames(products) <- paste0(colnames(u)[pairs[, 1L]], "_",
                               colnames(u)[pairs[, 2L]])
  cbind(u, products)
}

# Fit-quality pass-through flag (C4). Reduces the per-GMM convergence
# diagnostics to a single verdict that downstream consumers
# (e.g. [bd_hsic_test()]) can gate on, mirroring the ESS-floor gate: a
# density-ratio proxy that did not converge yields unreliable weights, and
# any verdict built on them should be flagged rather than reported as if
# trustworthy. Pure and side-effect-free so it is unit-testable in isolation.
.proxymix_fit_quality <- function(joint_converged, marg_converged) {
  ok <- isTRUE(joint_converged) && isTRUE(marg_converged)
  list(
    ok     = ok,
    status = if (ok) "ok" else "degraded",
    reason = if (ok) NA_character_ else sprintf(
      paste0("proxymix density-ratio proxy did not converge ",
             "(joint_converged = %s, marg_converged = %s)"),
      joint_converged, marg_converged
    ),
    joint_converged = isTRUE(joint_converged),
    marg_converged  = isTRUE(marg_converged)
  )
}

.fit_density_ratio_proxymix <- function(x, z, n_components, seed) {
  if (!requireNamespace("proxymix", quietly = TRUE)) {
    stop("method = \"proxymix\" requires the `proxymix` package ",
         "(>= 0.3.0).", call. = FALSE)
  }
  n <- nrow(x)
  joint <- cbind(x, z)
  perm  <- sample.int(n)
  marg  <- cbind(x[perm, , drop = FALSE], z)
  target_joint <- proxymix::gmm_target_from_samples(joint)
  target_marg  <- proxymix::gmm_target_from_samples(marg)
  fit_joint <- proxymix::fit_proxymix(target_joint,
                                      N = as.integer(n_components),
                                      regime = "sample")
  fit_marg  <- proxymix::fit_proxymix(target_marg,
                                      N = as.integer(n_components),
                                      regime = "sample")
  diagnostics <- list(
    method            = "proxymix",
    n_components      = as.integer(n_components),
    joint_converged   = fit_joint@converged,
    marg_converged    = fit_marg@converged,
    joint_loglik      = fit_joint@diagnostics$loglik_final,
    marg_loglik       = fit_marg@diagnostics$loglik_final,
    joint_bic         = fit_joint@diagnostics$bic,
    marg_bic          = fit_marg@diagnostics$bic,
    joint_aic         = fit_joint@diagnostics$aic,
    marg_aic          = fit_marg@diagnostics$aic,
    joint_iterations  = fit_joint@iterations,
    marg_iterations   = fit_marg@iterations
  )
  fit_quality <- .proxymix_fit_quality(fit_joint@converged,
                                       fit_marg@converged)
  # A new point is outside the fitted region when a fitted density there is
  # more than n^2 times lower than at every training row (about 1% of
  # clean runs flagged; a margin of n flagged 14-19%).
  log_density_floor <- c(
    joint = min(proxymix::dgmm(joint, fit_joint, log = TRUE)),
    marg  = min(proxymix::dgmm(marg,  fit_marg,  log = TRUE))
  ) - 2 * log(n)
  diagnostics$fit_quality <- fit_quality
  structure(
    list(
      method       = "proxymix",
      fit_joint    = fit_joint,
      fit_marg     = fit_marg,
      log_density_floor = log_density_floor,
      n_train      = n,
      n_components = as.integer(n_components),
      ncol_x       = ncol(x),
      ncol_z       = ncol(z),
      diagnostics  = diagnostics,
      fit_quality  = fit_quality,
      seed         = seed
    ),
    class = c("density_ratio_fit_proxymix", "density_ratio_fit")
  )
}

#' Predict from a Fitted Density-Ratio Model
#'
#' Applies a `density_ratio_fit` object (from [fit_density_ratio()])
#' to new `(x, z)` rows and returns the back-door weight
#' `w(x, z) = p(x) p(z) / p(x, z)`: above 1 where a treatment value is
#' rarer given `z` than overall. All four backends compute ratios in
#' log-space internally for numerical stability; `type` controls the
#' returned representation.
#'
#' @param object A `density_ratio_fit`.
#' @param new_x Numeric vector or matrix. Treatment values to evaluate.
#' @param new_z Numeric matrix or data.frame. Confounders to evaluate.
#' @param type Character. Return type:
#'   `"log_ratio"` -- natural-log density ratio (default; preferred for
#'   downstream calculation);
#'   `"ratio"` -- raw density ratio (`exp(log_ratio)`; `Inf` where the
#'   log ratio exceeds about 709);
#'   `"weight"` -- IES-compatible normalised weights (positive,
#'   sum-to-`n_new`), normalised on the log scale so they stay finite.
#'
#' @details Up to kernR 0.13.0 every backend returned the reciprocal,
#'   `p(x, z) / (p(x) p(z))`; `"log_ratio"` has changed sign and
#'   `"ratio"` is the reciprocal of its old value.
#'
#'   For a `"proxymix"` fit the log ratio is the difference of the
#'   two mixture log densities, exact even far outside the training data.
#'   A new point where either fitted density is more than `n_train^2`
#'   times lower than at every training row raises a warning of class
#'   `kernR_density_ratio_outside_fit`, whose `rows` field lists those
#'   points: their ratios come from the mixtures' tails and can take most
#'   of the weight.
#'
#' @return Numeric vector of length `nrow(new_x)`.
#' @seealso [fit_density_ratio()].
#' @examples
#' set.seed(1L)
#' n <- 200L
#' z <- matrix(rnorm(n * 2L), n, 2L)
#' x <- z[, 1L] + rnorm(n)
#' fit <- fit_density_ratio(x, z, method = "logistic", seed = 1L)
#' weights <- predict_density_ratio(fit, new_x = x, new_z = z,
#'                                  type = "weight")
#' summary(weights)
#'
#' @family density ratio and propensity
#' @export
predict_density_ratio <- function(object, new_x, new_z,
                                  type = c("log_ratio", "weight",
                                           "ratio")) {
  if (!inherits(object, "density_ratio_fit")) {
    stop("`object` must be a `density_ratio_fit` from ",
         "fit_density_ratio().", call. = FALSE)
  }
  type <- match.arg(type)
  new_x <- as.matrix(new_x)
  new_z <- as.matrix(new_z)
  n_new <- nrow(new_x)
  if (nrow(new_z) != n_new) {
    stop("`new_x` and `new_z` must have the same number of rows.",
         call. = FALSE)
  }
  if (ncol(new_x) != object$ncol_x ||
      ncol(new_z) != object$ncol_z) {
    stop("`new_x` / `new_z` column counts do not match the training ",
         "data (training had ncol_x = ", object$ncol_x,
         ", ncol_z = ", object$ncol_z, ").", call. = FALSE)
  }

  if (object$method == "proxymix") {
    joint_new <- cbind(new_x, new_z)
    # Log densities from proxymix (log-sum-exp over components), so
    # points where both densities underflow still get their ratio.
    ld_joint <- proxymix::dgmm(joint_new, object$fit_joint, log = TRUE)
    ld_marg  <- proxymix::dgmm(joint_new, object$fit_marg,  log = TRUE)
    log_ratio <- ld_marg - ld_joint
    floor <-object$log_density_floor  # NULL in fits from kernR 0.12.0 and earlier
    if (!is.null(floor)) {
      outside <- which(ld_joint < floor[["joint"]] | ld_marg < floor[["marg"]])
      if (length(outside) > 0L) .warn_outside_fit(outside, n_new,
                                                 object$n_train)
    }
  } else {
    features_new <- cbind(new_x, new_z)
    colnames(features_new) <- object$feature_names
    if (object$method == "logistic" && is.null(object$scaling)) {
      stop("This logistic fit is from kernR 0.13.0 or earlier, whose ",
           "model cannot represent the weight; refit it with ",
           "fit_density_ratio().", call. = FALSE)
    }
    probs <- switch(object$method,
      logistic = stats::predict(
        object$model,
        newdata = data.frame(.quadratic_features(features_new,
                                                 object$scaling)),
        type = "response"
      ),
      ranger   = stats::predict(object$model,
                                data = data.frame(features_new))$
                   predictions[, "1"],
      xgboost  = stats::predict(object$model, features_new)
    )
    probs <- pmax(pmin(as.numeric(probs), 1 - 1e-6), 1e-6)
    # log[p / (1 - p)] + log(n_noise) estimates log p(x, z) - log p(x)p(z)
    # under noise-contrastive estimation; the weight is its negative.
    log_ratio <- -(log(probs) - log(1 - probs) + log(object$n_noise))
  }

  switch(type,
    log_ratio = log_ratio,
    ratio     = exp(log_ratio),
    weight    = {
      # Normalise in log space: exp() of a large log ratio overflows.
      log_ratio <- pmax(log_ratio, log(1e-8))
      ratios <- exp(log_ratio - max(log_ratio))
      ratios / sum(ratios) * n_new
    }
  )
}

# Warning for new points outside the region the proxymix mixtures were
# fitted on. Classed so a caller can catch it by name.
.warn_outside_fit <- function(rows, n_new, n_train) {
  shown <- paste(utils::head(rows, 10L), collapse = ", ")
  if (length(rows) > 10L) shown <- paste0(shown, ", ...")
  msg <- sprintf(paste0(
    "%d of %d points lie outside the region the proxymix mixtures were ",
    "fitted on (rows %s): a fitted density there is more than %s times ",
    "lower than at every training row. Their ratios come from the ",
    "mixtures' tails and can take most of the weight. Check these rows for ",
    "data errors or unit mismatches, standardise `x` and `z` before ",
    "fitting (for example with scale()), refit on training data that ",
    "covers them, or leave them out."),
    length(rows), n_new, shown,
    format(n_train^2, big.mark = ",", scientific = FALSE))
  warning(warningCondition(msg, rows = rows,
                           class = "kernR_density_ratio_outside_fit"))
}

#' @export
print.density_ratio_fit <- function(x, ...) {
  cat("Density-ratio fit (", x$method, ")\n", sep = "")
  cat("  n_train: ", x$n_train, "\n", sep = "")
  cat("  ncol_x:  ", x$ncol_x,  "\n", sep = "")
  cat("  ncol_z:  ", x$ncol_z,  "\n", sep = "")
  if (identical(x$method, "proxymix")) {
    cat("  components: ", x$n_components,
        "  joint_converged: ", x$diagnostics$joint_converged,
        "  marg_converged: ",  x$diagnostics$marg_converged, "\n",
        sep = "")
    cat("  joint BIC: ",
        formatC(x$diagnostics$joint_bic, digits = 3, format = "g"),
        "  marg BIC: ",
        formatC(x$diagnostics$marg_bic,  digits = 3, format = "g"),
        "\n", sep = "")
    cat("  fit_quality: ", x$fit_quality$status,
        if (!isTRUE(x$fit_quality$ok)) paste0(" (", x$fit_quality$reason, ")")
        else "", "\n", sep = "")
  }
  invisible(x)
}

#' Estimate Density Ratios (backwards-compatible wrapper)
#'
#' Wraps [fit_density_ratio()] + [predict_density_ratio()] on the same
#' data. Preserved for backwards compatibility with kernR 0.0.0.901x
#' callers; new code should prefer the explicit fit/predict pair so
#' train/test splits are honoured.
#'
#' The return shape (`weights`, `ratios`, `ess`, `method`, `n`) is
#' unchanged from previous versions. Internally, ratios are now
#' computed in log-space (which fixes pathological tail behaviour
#' that the classifier-based 0.0.0.9012 implementation occasionally
#' showed under extreme imbalance).
#'
#' @inheritParams fit_density_ratio
#' @return A list of class `density_ratio_fit_estimate` with components
#'   `weights`, `ratios`, `ess`, `method`, `n`, and `fit` (the
#'   underlying `density_ratio_fit` for callers that want diagnostics).
#' @seealso [fit_density_ratio()] for the fit/predict surface.
#' @examples
#' set.seed(42)
#' n <- 200
#' z <- matrix(rnorm(n * 2), n, 2)
#' x <- z[, 1] + rnorm(n)
#' dr <- estimate_density_ratio(x, z)
#' dr$ess
#' @family density ratio and propensity
#' @export
estimate_density_ratio <- function(x, z,
                                   method = c("logistic", "ranger",
                                              "xgboost", "proxymix"),
                                   n_noise = 1L,
                                   proxymix_components = 2L,
                                   seed = NULL) {
  method <- match.arg(method)
  fit <- fit_density_ratio(x, z, method = method, n_noise = n_noise,
                           proxymix_components = proxymix_components,
                           seed = seed)
  weights <- predict_density_ratio(fit, x, z, type = "weight")
  ratios  <- predict_density_ratio(fit, x, z, type = "ratio")
  ess <- effective_sample_size(weights)
  structure(
    list(
      weights = as.numeric(weights),
      ratios  = as.numeric(ratios),
      ess     = ess,
      method  = method,
      n       = nrow(as.matrix(x)),
      fit     = fit
    ),
    # Inherits "density_ratio_fit" so legacy call-sites that do
    # `inherits(dr, "density_ratio_fit")` keep working after the
    # 0.0.0.9014 fit/predict refactor.
    class = c("density_ratio_fit_estimate", "density_ratio_fit_legacy",
              "density_ratio_fit")
  )
}

#' @export
print.density_ratio_fit_legacy <- function(x, ...) {
  cat("Density ratio estimation (", x$method, ")\n", sep = "")
  cat("  N:   ", x$n, "\n")
  cat("  ESS: ", formatC(x$ess, digits = 1, format = "f"), "\n")
  cat("  Weight range: [",
    formatC(min(x$weights), digits = 3, format = "g"), ", ",
    formatC(max(x$weights), digits = 3, format = "g"), "]\n",
    sep = ""
  )
  invisible(x)
}


#' Estimate Density Ratios via uLSIF
#'
#' Unconstrained least-squares importance fitting (Kanamori, Hido &
#' Sugiyama, 2009, JMLR 10, 1391-1445): the ratio p_num / p_den is a
#' non-negative combination of RBF kernels centred at `min(100, n_num)`
#' numerator samples drawn at random. The kernel width and the ridge
#' `lambda` are chosen by the closed-form leave-one-out score of the
#' paper's Figure 2, which holds out the i-th numerator and the i-th
#' denominator sample together; the candidate grids are kernR's.
#'
#' No exported function calls it since kernR 0.14.0: on a Gaussian
#' confounding design its back-door weights had the right ranks but a
#' log-scale slope of about 1.4 against the true weights, so
#' `bd_hsic_test()` no longer offers it.
#'
#' @param x_num Numeric matrix. Numerator samples.
#' @param x_den Numeric matrix. Denominator samples, where the ratio is
#'   evaluated.
#' @param bandwidth_multipliers Numeric vector. Candidate kernel widths
#'   as multiples of the median-heuristic bandwidth of the pooled sample.
#' @param lambdas Numeric vector. Candidate ridge parameters.
#'
#' @return Named list with `weights` (the ratio at the rows of `x_den`,
#'   normalised to sum to `nrow(x_den)`), `ess`, `method`, and the chosen
#'   `bandwidth` and `lambda`.
#'
#' @keywords internal
estimate_rulsif <- function(x_num, x_den,
                            bandwidth_multipliers = c(0.125, 0.25, 0.5,
                                                      1, 2),
                            lambdas = 10^(-3:1)) {
  x_num <- as.matrix(x_num)
  x_den <- as.matrix(x_den)
  n_num <- nrow(x_num)
  n_den <- nrow(x_den)
  centres <- x_num[sample.int(n_num, min(100L, n_num)), , drop = FALSE]
  median_bw <- resolve_bandwidth(kernel_spec(),
                                 rbind(x_num, x_den))$bandwidth

  # Leave-one-out score over the grid (Kanamori et al. 2009, Fig. 2) ----
  best <- list(score = Inf)
  for (multiplier in bandwidth_multipliers) {
    kernel <- kernel_spec(bandwidth = multiplier * median_bw)
    K_num_c <- kernel_matrix(x_num, centres, kernel = kernel)
    K_den_c <- kernel_matrix(x_den, centres, kernel = kernel)
    for (lambda in lambdas) {
      score <- .ulsif_loocv(K_num_c, K_den_c, lambda)
      if (score < best$score) {
        best <- list(score = score, bandwidth = multiplier * median_bw,
                     lambda = lambda)
      }
    }
  }

  # Fit at the chosen width and ridge --------------------------------------
  kernel <- kernel_spec(bandwidth = best$bandwidth)
  K_num_c <- kernel_matrix(x_num, centres, kernel = kernel)
  K_den_c <- kernel_matrix(x_den, centres, kernel = kernel)
  theta <- solve(crossprod(K_den_c) / n_den +
                   best$lambda * diag(nrow(centres)),
                 colMeans(K_num_c))
  theta <- pmax(theta, 0)

  weights <- as.numeric(K_den_c %*% theta)
  weights <- pmax(weights, 1e-8)
  weights <- weights / sum(weights) * n_den

  ess <- effective_sample_size(weights)

  list(weights = weights, ess = ess, method = "rulsif",
       bandwidth = best$bandwidth, lambda = best$lambda)
}

#' Closed-form uLSIF leave-one-out score (Kanamori et al. 2009, Fig. 2)
#' from the numerator-by-centre and denominator-by-centre kernel matrices.
#' @noRd
#' @keywords internal
.ulsif_loocv <- function(K_num_c, K_den_c, lambda) {
  n_num <- nrow(K_num_c)
  n_den <- nrow(K_den_c)
  n_min <- min(n_num, n_den)
  H <- crossprod(K_den_c) / n_den
  h <- colMeans(K_num_c)
  X_den <- t(K_den_c[seq_len(n_min), , drop = FALSE])
  X_num <- t(K_num_c[seq_len(n_min), , drop = FALSE])
  B_inv <- solve(H + lambda * (n_den - 1) / n_den * diag(ncol(K_den_c)))
  B_inv_den <- B_inv %*% X_den
  denom <- n_den - colSums(X_den * B_inv_den)
  B0 <- outer(as.numeric(B_inv %*% h), rep(1, n_min)) +
    sweep(B_inv_den, 2L, as.numeric(crossprod(h, B_inv_den)) / denom, "*")
  B1 <- B_inv %*% X_num +
    sweep(B_inv_den, 2L, colSums(X_num * B_inv_den) / denom, "*")
  B2 <- pmax((n_den - 1) / (n_den * (n_num - 1)) * (n_num * B0 - B1), 0)
  sum(colSums(X_den * B2)^2) / (2 * n_min) - sum(colSums(X_num * B2)) / n_min
}
