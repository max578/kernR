#' Fit a Density-Ratio Model
#'
#' Trains a density-ratio estimator for the do-null reweighting
#' `w(x, z) = p*(x) / p(x | z)` used by [bd_hsic_test()]. The fitted
#' model is decoupled from evaluation: [predict_density_ratio()] applies
#' it to held-out rows, so train/test splits are honoured cleanly.
#'
#' The reference density `p*` is the law of `m + c (x - m)`, where `x`
#' follows its marginal and `m` is the training mean of `x` (Hu,
#' Sejdinovic & Evans, 2024, section 3.2.2). The scale `c` minimises the
#' second moment of the weights when `(x, z)` is jointly Gaussian, which
#' maximises their effective sample size: `c = sqrt(1 - 2 R^2)` for a
#' single treatment column, where `R^2` is that of the linear regression
#' of `x` on `z` (their Proposition 3), and a one-dimensional minimisation
#' over `c` for several columns (their Proposition 4), with `R^2` the
#' largest squared canonical correlation between `x` and `z`. Both are
#' estimated on the training data. No `c` keeps the second moment finite
#' once `R^2 >= 0.5`; `c` is then 1 (the marginal of `x`). A treatment
#' column with exactly two distinct values also gets `c = 1`, and so do
#' the `"ranger"` and `"xgboost"` backends: in simulation with
#' `n = 1000` training rows their estimated log weights did not follow
#' the sharper curvature of `log p*` when `c < 1`.
#'
#' The weight is then `w(x, z) = p*(x) p(z) / p(x, z)`, the
#' reference-times-marginal density over the joint density.
#'
#' Four backends are supported (the `method` argument):
#'
#' * `"logistic"` (default), `"ranger"`, `"xgboost"` -- classifier-based
#'   noise-contrastive estimation. The classifier is trained to
#'   distinguish joint samples `(x, z)` from product-of-marginals
#'   samples `(m + c (x_perm - m), z)`; the density ratio is recovered from the
#'   calibrated class probabilities. Log-ratios are stored internally
#'   for numerical stability. The `"logistic"` backend standardises
#'   `x` and `z` on the training data and regresses on every column,
#'   square and pairwise product, so its log ratio is a full quadratic
#'   in `(x, z)`: exact when `(x, z)` is jointly Gaussian. For `x` with two
#'   values the log odds of `x` are then a straight line in `z`. When they
#'   curve, for example because the groups differ in the spread of `z`, add
#'   the squares of `z` as columns. [bd_hsic_test()] with one column of `x`
#'   does not need this: it passes a propensity score in place of `z`.
#'   The weights of `"ranger"` and `"xgboost"` follow the exact weights only
#'   loosely. In one simulated data set with one Gaussian confounder and 1500
#'   rows, the slope of their log weight on the exact log weight was 0.53 and
#'   0.66, against about 1 for `"logistic"` and `"proxymix"`.
#' * `"proxymix"` -- Gaussian-mixture density-ratio. Fits one GMM to the
#'   joint sample cloud `(x, z)` and one to a permuted
#'   product-of-marginals cloud via `proxymix::fit_proxymix(regime =
#'   "sample")`; ratios are evaluated in log-space from
#'   `proxymix::dgmm()`. Per-GMM convergence diagnostics (BIC, AIC,
#'   final log-likelihood, iteration count) are surfaced on the
#'   returned fit; query them via `fit$diagnostics`. Its weights are
#'   noisier than those of `"logistic"`: with `x` independent of `z` and
#'   1000 training rows, the median ratio of their standard deviation to
#'   their mean was 0.18, against 0.07, in simulation.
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
#'   `n_train`, `ncol_x`, `ncol_z`, `seed`, and the reference density:
#'   `p_star_scale` (`c`), `p_star_center` (`m`, one value per column of
#'   `x`), `p_star_fallback` (`"none"`, `"r2_ge_half"`, `"binary_x"` or
#'   `"tree_backend"`, the reason `c` was set to 1) and `r2_x_given_z`. For
#'   `method = "proxymix"` it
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
  p_star <- .p_star(x, z)
  if (method %in% c("ranger", "xgboost") && p_star$fallback == "none") {
    p_star$scale <- 1
    p_star$fallback <- "tree_backend"
  }

  if (method == "proxymix") {
    return(.fit_density_ratio_proxymix(x, z, proxymix_components, seed,
                                       p_star))
  }

  n_neg <- n * n_noise
  perm_idx <- sample.int(n, n_neg, replace = TRUE)
  x_perm <- .p_star_draw(x[perm_idx, , drop = FALSE], p_star)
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
      fit_xgb <- function(features) {
        dtrain <- xgboost::xgb.DMatrix(data = features, label = labels)
        xgboost::xgb.train(
          params = list(objective = "binary:logistic",
                        max_depth = 4L, eta = 0.1),
          data = dtrain, nrounds = 100L, verbose = 0L
        )
      }
      fit <- fit_xgb(features)
      # Every z row is in both classes, so a split on z alone has no gain.
      # When the noise sample holds each value of a binary x as often as the
      # data do, no first split has any gain, every tree is a single leaf and
      # the weights are flat. Redraw the noise sample then.
      draw <- 1L
      while (length(unique(stats::predict(fit, features))) == 1L) {
        if (draw == 5L) {
          stop(errorCondition(
            paste0("The xgboost density-ratio fit made no split in 5 ",
                   "draws of the noise sample, so its weights would all ",
                   "be equal. Use density_ratio = \"logistic\" or ",
                   "\"ranger\"."),
            class = "kernR_density_ratio_flat"))
        }
        draw <- draw + 1L
        perm_idx <- sample.int(n, n_neg, replace = TRUE)
        features[n + seq_len(n_neg), seq_len(ncol(x))] <-
          .p_star_draw(x[perm_idx, , drop = FALSE], p_star)
        fit <- fit_xgb(features)
      }
      fit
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
      seed          = seed,
      p_star_scale    = p_star$scale,
      p_star_center   = p_star$center,
      p_star_fallback = p_star$fallback,
      r2_x_given_z    = p_star$r2
    ),
    class = c(paste0("density_ratio_fit_", method),
              "density_ratio_fit")
  )
}

#' Reference density p* = law of m + c (x - m), x from its marginal
#' (Hu, Sejdinovic & Evans 2024, section 3.2.2, Propositions 3 and 4).
#' @noRd
#' @keywords internal
.p_star <- function(x, z) {
  center <- colMeans(x)
  # Largest squared canonical correlation; the regression R^2 for one column
  r2 <- stats::cancor(x, z)$cor[[1L]]^2
  two_valued <- any(apply(x, 2L, function(column) {
    length(unique(column)) == 2L
  }))
  fallback <- if (two_valued) {
    "binary_x"
  } else if (r2 >= 0.5) {
    "r2_ge_half"
  } else {
    "none"
  }
  scale <- if (fallback != "none") {
    1
  } else if (ncol(x) == 1L) {
    sqrt(1 - 2 * r2)
  } else {
    .p_star_scale_gaussian(x, z)
  }
  list(scale = scale, center = center, fallback = fallback, r2 = r2)
}

#' Draws of p* from draws of the marginal of x: m + c (x - m).
#' @noRd
#' @keywords internal
.p_star_draw <- function(x, p_star) {
  sweep(p_star$scale * x, 2L, (1 - p_star$scale) * p_star$center, "+")
}

#' The c minimising E(w^2) under a Gaussian fit to (x, z). z is replaced by
#' an orthonormal basis of its centred column space, which leaves E(w^2)
#' unchanged and keeps its covariance invertible when z has collinear columns.
#' @noRd
#' @keywords internal
.p_star_scale_gaussian <- function(x, z) {
  qr_z <- qr(sweep(z, 2L, colMeans(z)))
  z_basis <- qr.Q(qr_z)[, seq_len(qr_z$rank), drop = FALSE]
  s_xx <- stats::cov(x)
  s_xz <- stats::cov(x, z_basis)
  s_zz <- stats::cov(z_basis)
  second_moment <- function(scale) {
    min(.weight_second_moment(scale, s_xx, s_xz, s_zz), .Machine$double.xmax)
  }
  stats::optimize(second_moment, c(1e-3, 1))$minimum
}

#' E(w^2) for jointly Gaussian (x, z) with mean 0 and p* = N(0, c^2 S_xx).
#' With x | z ~ N(M z, V), M = S_xz S_zz^-1, V = S_xx - M S_zx, the integral
#' of p*(x)^2 p(z) / p(x | z) is |S|^-1 |V|^(1/2) |S_zz|^(-1/2) |Q|^(-1/2),
#' S = c^2 S_xx, finite only when Q is positive definite.
#' @noRd
#' @keywords internal
.weight_second_moment <- function(scale, s_xx, s_xz, s_zz) {
  s_zz_inv <- solve(s_zz)
  m <- s_xz %*% s_zz_inv
  v <- s_xx - m %*% t(s_xz)
  v_inv <- solve(v)
  s <- scale^2 * s_xx
  q <- rbind(cbind(2 * solve(s) - v_inv, v_inv %*% m),
             cbind(t(m) %*% v_inv, s_zz_inv - t(m) %*% v_inv %*% m))
  eigenvalues <- eigen(q, symmetric = TRUE, only.values = TRUE)$values
  if (min(eigenvalues) <= 0) return(Inf)
  exp(-determinant(s)$modulus + 0.5 * determinant(v)$modulus -
        0.5 * determinant(s_zz)$modulus - 0.5 * sum(log(eigenvalues)))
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

.fit_density_ratio_proxymix <- function(x, z, n_components, seed, p_star) {
  if (!requireNamespace("proxymix", quietly = TRUE)) {
    stop("method = \"proxymix\" requires the `proxymix` package ",
         "(>= 0.3.0).", call. = FALSE)
  }
  n <- nrow(x)
  joint <- cbind(x, z)
  perm  <- sample.int(n)
  marg  <- cbind(.p_star_draw(x[perm, , drop = FALSE], p_star), z)
  target_joint <- proxymix::gmm_target_from_samples(joint)
  target_marg  <- proxymix::gmm_target_from_samples(marg)
  fit_joint <- proxymix::fit_proxymix(target_joint,
                                      N = as.integer(n_components),
                                      regime = "sample",
                                      max_iter = 1000L)
  fit_marg  <- proxymix::fit_proxymix(target_marg,
                                      N = as.integer(n_components),
                                      regime = "sample",
                                      max_iter = 1000L)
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
  # Outside the fit: a fitted density more than n^2 times lower than at every
  # training row. Floors use the observed rows; draws in `marg` are narrower.
  log_density_floor <- c(
    joint = min(proxymix::dgmm(joint, fit_joint, log = TRUE)),
    marg  = min(proxymix::dgmm(joint, fit_marg,  log = TRUE))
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
      seed         = seed,
      p_star_scale    = p_star$scale,
      p_star_center   = p_star$center,
      p_star_fallback = p_star$fallback,
      r2_x_given_z    = p_star$r2
    ),
    class = c("density_ratio_fit_proxymix", "density_ratio_fit")
  )
}

#' Predict from a Fitted Density-Ratio Model
#'
#' Applies a `density_ratio_fit` object (from [fit_density_ratio()])
#' to new `(x, z)` rows and returns the back-door weight
#' `w(x, z) = p*(x) p(z) / p(x, z) = p*(x) / p(x | z)`, with the reference
#' density `p*` described in [fit_density_ratio()]: above 1 where a
#' treatment value is rarer given `z` than under `p*`. All four backends compute ratios in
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
#'   `"ratio"` is the reciprocal of its old value. Up to kernR 0.13.0
#'   the reference density was the marginal of `x`, so ratios also
#'   change wherever `p_star_scale` is below 1.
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

#' Pareto shape k-hat of the largest weights as Pareto smoothed importance
#' sampling estimates it (Vehtari, Simpson, Gelman, Yao & Gabry 2024; loo
#' 2.10.1): the ceiling(min(0.2 S, 3 sqrt(S))) largest of S weights, as
#' exceedances over the largest weight outside that tail. NA when the tail
#' has fewer than 6 weights (S < 26; with 5 the fit's quartile point is the
#' smallest exceedance and loo returns Inf) or its values are tied.
#' @noRd
#' @keywords internal
.weight_tail_k <- function(weights) {
  n_weights <- length(weights)
  n_tail <- ceiling(min(0.2 * n_weights, 3 * sqrt(n_weights)))
  if (n_tail < 6L) {
    return(NA_real_)
  }
  sorted <- sort(weights)
  tail_rows <- seq.int(n_weights - n_tail + 1L, n_weights)
  .gpd_shape(sorted[tail_rows] - sorted[[n_weights - n_tail]])
}

#' Shape k of a generalized Pareto fitted to ascending exceedances `x` by the
#' profile estimator of Zhang & Stephens (2009; k is the negative of theirs),
#' then pulled towards 0.5 by a prior worth 10 observations, as
#' posterior::gpdfit() does for loo.
#' @noRd
#' @keywords internal
.gpd_shape <- function(x) {
  n <- length(x)
  if (!(x[[n]] > x[[1L]])) {
    return(NA_real_)
  }
  # A quarter of the tail tied at its lower end, below larger values: the
  # profile estimator is undefined. loo::psis() reports k = Inf here, and so
  # does this, so the k-hat trigger fails closed on the most extreme weights.
  x_quartile <- x[[floor(n / 4 + 0.5)]]
  if (!(x_quartile > x[[1L]])) {
    return(Inf)
  }
  n_grid <- 30L + floor(sqrt(n))
  theta <- 1 / x[[n]] +
    (1 - sqrt(n_grid / (seq_len(n_grid) - 0.5))) / (3 * x_quartile)
  k <- colMeans(log1p(-outer(x, theta)))
  log_lik <- n * (log(-theta / k) - k - 1)
  posterior <- exp(log_lik - max(log_lik))
  theta_hat <- sum(theta * posterior) / sum(posterior)
  k_hat <- mean(log1p(-theta_hat * x))
  (n * k_hat + 10 * 0.5) / (n + 10)
}

#' k-hat above which weighted estimates have high bias whatever the number of
#' weights (Vehtari et al. 2024, section 3; loo 2.10.1, ?pareto-k-diagnostic).
#' @noRd
#' @keywords internal
.weight_tail_k_max <- 0.7

#' Upper one-sided 95% bound of R^2(x | z) by Fisher's z of its square root,
#' variance 1 / (n_train - n_z - 2); 1 when that count is not positive.
#' @noRd
#' @keywords internal
.r2_upper_bound <- function(r2, n_train, n_z) {
  df <- n_train - n_z - 2
  if (df <= 0) {
    return(1)
  }
  tanh(atanh(min(sqrt(r2), 1)) + stats::qnorm(0.95) / sqrt(df))^2
}

# Warning for weights too heavy-tailed to carry the test. Classed so a caller
# can catch it by name.
.warn_heavy_tail <- function(k_hat, r2, r2_upper, boundary, fallback) {
  msg <- paste0(
    "bd_hsic_test(): ",
    if (isTRUE(k_hat > .weight_tail_k_max)) {
      sprintf("the weights are heavy-tailed (Pareto k-hat %.2f, above %.1f). ",
              k_hat, .weight_tail_k_max)
    },
    if (identical(fallback, "r2_ge_half")) {
      sprintf(paste0("x is largely predictable from z: ",
                     "R^2(x | z) is %.2f. From 0.5 ",
                     "on, the weights have infinite variance for any ",
                     "rescaling of the reference density (Gaussian x and ",
                     "z), and p_star_scale was set to 1. "), r2)
    } else if (isTRUE(r2_upper >= boundary)) {
      sprintf(paste0("x depends strongly on z: R^2(x | z) ",
                     "is %.2f, with upper 95%% bound ",
                     "%.2f. From %s on, %s (Gaussian x and z). "),
              r2, r2_upper, format(boundary),
              if (boundary == 0.5) {
                paste0("the weights have infinite variance for any ",
                       "rescaling of the reference density")
              } else {
                paste0("weights with the marginal reference ",
                       "(p_star_scale = 1) have infinite variance")
              })
    } else {
      sprintf(paste0("Heavy tails come from x being largely predictable ",
                     "from z, or from a density ratio fitted on few rows. ",
                     "R^2(x | z) is %.2f. "), r2)
    },
    "A p-value from these weights should not be trusted. See 'Strong ",
    "confounding' in ?bd_hsic_test. To test whether y depends on x given z, ",
    "use conditional_hsic_test()."
  )
  warning(warningCondition(msg, class = "kernR_weights_heavy_tail"))
}

#' @export
print.density_ratio_fit <- function(x, ...) {
  cat("Density-ratio fit (", x$method, ")\n", sep = "")
  cat("  n_train: ", x$n_train, "\n", sep = "")
  cat("  ncol_x:  ", x$ncol_x,  "\n", sep = "")
  cat("  ncol_z:  ", x$ncol_z,  "\n", sep = "")
  if (!is.null(x$p_star_scale)) {
    cat("  p* scale: ", formatC(x$p_star_scale, digits = 3, format = "f"),
        "  (fallback: ", x$p_star_fallback, ";  R^2(x | z): ",
        formatC(x$r2_x_given_z, digits = 3, format = "f"), ")\n", sep = "")
  }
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
