#' Conditional HSIC Test of No Effect Given Confounders
#'
#' Tests whether `y` is independent of `x` given `z`. When every common
#' cause of `x` and `y` is in `z` (the back-door assumption), this is the
#' hypothesis that `x` has no effect on `y` at any value of `z`. The
#' statistic is the HSIC between the residual of `x` given `z` and the pair
#' formed by `z` and the residual of `y`. Its null distribution comes from
#' copies of `x` drawn from a model of `x` given `z`, which keep the
#' dependence of `x` on `z` but not any dependence on `y`.
#'
#' @section Difference from bd_hsic_test():
#' [bd_hsic_test()] tests whether the distribution of `y` under the
#' intervention `do(x)` changes with `x`, averaged over `z`. Effects that
#' differ in sign between values of `z` can cancel in that average. This test
#' compares rows with similar `z` and detects them. It also works when `x` is
#' largely predictable from `z`, where the density-ratio weights of
#' [bd_hsic_test()] become unstable: it needs only that `x` varies among rows
#' with similar `z`.
#'
#' @section Statistic:
#' The terms of the model in `z` are an intercept, the standardised columns
#' of `z`, their squares and their pairwise products, and one intercept per
#' cluster when `cluster_id` is given. `r_y` is the residual of the
#' least-squares fit of `y` on these terms. `r_x` is `x` minus its fitted
#' mean: from least squares on the same terms for `"gaussian"` and a
#' function `x_model`, from the logistic fit for a binary `x` under
#' `"gaussian"`, and the mean of its stratum for `"strata"`. Each copy of `x`
#' gets its residual in the same way. The statistic is the biased HSIC
#' estimate `tr(K H L H) / n^2`, where `K` is the kernel matrix of `r_x`,
#' `L` is the elementwise product of the kernel matrices of the standardised
#' columns of `z` and of `r_y`, and `H` is the centring matrix.
#'
#' @section Power:
#' In simulation (two normal confounders, `x` normal given `z` with R^2 0.4
#' or 0.8, 5% level, 1000 data sets per setting at `n = 200` and 500 at
#' `n = 500`), the test detected a linear effect of `x` on `y` in about 80% of
#' data sets at `n = 200` and 95% at `n = 500`, a U-shaped effect in 91% to
#' 96%, an effect on the spread of `y` only in 67% to 95%, and an effect whose
#' sign turns around a circle of `z` values in about 95%. The 4% to 7% of data
#' sets without a verdict count as not detected. The test was weaker for an
#' effect whose sign follows the sign of one confounder (33% at `n = 200`, 87%
#' at `n = 500`) and for a small linear-plateau response whose slope grows with
#' `z` (19% to 56%).
#'
#' @section Models of x given z:
#' `x_model` sets how the null copies of `x` are drawn.
#' * `"gaussian"` (default): `x` given `z` is normal with constant variance,
#'   and its mean is a linear combination of the terms above. Each copy is a
#'   new draw of `x` for every row from this model, given the least-squares
#'   fitted values and residual sum of squares of `x`. When the model is
#'   right, the test is then exact whatever its coefficients and variance.
#'   When the mean of `x` given `z` is not quadratic in `z`, the test rejects
#'   too often, and more data makes it worse. The same holds when the spread
#'   of `x` changes with `z`. See the next section. When `x` takes exactly two
#'   values, the model is a logistic regression on the same terms and the
#'   copies are Bernoulli draws from the fitted probabilities. This test is
#'   approximate: with two normal confounders and `n = 100` it rejected 2.6% of
#'   true nulls at the 5% level (4000 data sets), so it was cautious.
#' * `"strata"`: `x` is permuted within strata, groups of rows with
#'   identical `z` (and cluster). The test is exact when the rows of a
#'   stratum are exchangeable. `z` must take repeated values; rows alone in
#'   their stratum do not enter the permutation.
#' * A function of `z` that returns one draw of `x` for every row, called
#'   with `z` as supplied. The test is exact at every sample size when the
#'   function draws from the true distribution of `x` given `z`, as in a
#'   randomised design whose allocation rule is known.
#'
#' @section When the model of x given z is wrong:
#' The test holds its level only if the model of `x` given `z` is right. The
#' statistic contains `z`, so a part of the mean of `x` that the model misses
#' looks like an effect. So does a spread of `x` that changes with `z`: with a
#' standard deviation proportional to `exp(0.2 z_2)` and no effect of `x`, the
#' unchecked test rejected in 82% of 1000 data sets at `n = 500`.
#'
#' With `x_model = "gaussian"` the model is therefore checked first. The
#' residuals of `x` are compared with those of 200 copies of `x` drawn from the
#' model, once for a mean and once for a spread that depends on `z`, each at the
#' 2.5% level. When either check fails there is no verdict: `p_value` is `NA`,
#' with a warning of class `kernR_x_model_refused`. A right normal model is
#' refused in about 5% of data sets. For a two-valued `x` only the mean is
#' checked. When `z` takes so few values that the model fits a mean to each,
#' no mean can be missed and `model_check_p_value` is 1. The checks do not see
#' a spread that differs between clusters but not with `z`, and they can miss a
#' small departure.
#'
#' So a p-value that gets past the checks is not always reliable. In 2000 data
#' sets with the changing spread above, the checks refused 1930, and 15 of the
#' 70 p-values that were returned (21%) were false rejections. Skewed noise in
#' `x` does the same to a lesser degree. With exponential noise around a linear
#' mean and `n = 160`, they refused 287 of 1000 data sets, and 73 of the 713
#' p-values returned (10%) were false rejections. The test is exact only when
#' the model is right, and passing the checks does not show that it is.
#'
#' Without the check, in 1000 simulated data sets per setting with no
#' effect of `x`, and the mean of `x` proportional to `sin(2 z_1) + z_2^2`,
#' the test with `x_model = "gaussian"` rejected at the 5% level in:
#'
#' | R^2 of `x` on `z` | 0.10 | 0.25 | 0.40 | 0.60 | 0.80 | 0.95 |
#' |---|---|---|---|---|---|---|
#' | `n = 200` | 5% | 5% | 7% | 15% | 52% | 99.9% |
#' | `n = 500` | 7% | 10% | 16% | 50% | 99.6% | 100% |
#'
#' After a refusal, plot the residual of `x` against each column of `z` and add
#' the missing terms as columns of `z`, or pass a function as `x_model` when the
#' allocation of `x` is known. A function is not checked.
#'
#' @section No variation of x within z:
#' When `x` is a function of `z`, the data cannot show an effect of `x` at
#' fixed `z`, and the test stops with an error of class
#' `kernR_no_within_z_variation`. With `"gaussian"` it stops when the
#' residual variance is zero to machine precision or the logistic model
#' separates the two values of `x`, and with `"strata"` when no stratum
#' holds two distinct values of `x`, as with a continuous `z` that has no
#' repeated values. The test needs rows with the same `z` and different `x`,
#' as in randomised strip trials.
#'
#' @section Clusters:
#' With `cluster_id`, the null hypothesis is that `y` is independent of `x`
#' given `z` and the cluster. For `"gaussian"`, the model of `x` has one
#' intercept per cluster, and the test stays exact when that model is right.
#' For `"strata"`, strata are formed within clusters. A function `x_model`
#' cannot be combined with `cluster_id`. Handle clusters inside the function
#' instead.
#'
#' @section Random numbers:
#' The null copies use R's random number generator: `rnorm()` (normal kind
#' `"Inversion"` by default) for the gaussian model, `runif()` for a binary
#' `x`, and `sample.int()` (sample kind `"Rejection"` by default) for
#' permutations within strata. `seed` is passed to `set.seed()`. The
#' median-heuristic bandwidth for `r_x` is recomputed for each copy.
#'
#' @param x Numeric vector, or a one-column matrix or data frame: the
#'   treatment. A treatment with exactly two distinct values is binary.
#' @param y Numeric vector, matrix or data frame: the outcome.
#' @param z Numeric matrix or data frame: the confounders, one row per
#'   observation.
#' @param x_model `"gaussian"` (default), `"strata"`, or a function of `z`
#'   returning one draw of `x` for every row. See the section on models of
#'   `x` given `z`.
#' @param n_permutations Integer. Number of null copies of `x`. Default 200.
#' @param cluster_id Optional vector of length `nrow(z)` giving the cluster
#'   of each row (site, paddock, farm), with at least two clusters.
#' @param seed Integer or `NULL`. Random seed.
#' @param kernel_x,kernel_y,kernel_z Kernel specifications for `r_x` and
#'   `r_y`, the residuals of `x` and `y`, and for the standardised columns
#'   of `z`. Default RBF with the median-heuristic bandwidth.
#'
#' @return An object of class `"kernel_test_result"` with components:
#'   \describe{
#'     \item{statistic}{HSIC between the residual of `x` and the pair of `z`
#'       and the residual of `y` (see the section on the statistic).}
#'     \item{p_value}{(1 + number of null values at least `statistic`) /
#'       (1 + `n_permutations`), or `NA` when the model of `x` is refused.}
#'     \item{method}{`"conditional HSIC"`.}
#'     \item{n}{Number of rows.}
#'     \item{n_permutations}{Number of null copies.}
#'     \item{null_distribution}{The statistic on each null copy.}
#'     \item{x_model}{`"gaussian"`, `"strata"` or `"user"`.}
#'     \item{r2_x_given_z}{R^2 of the fitted mean of `x` given `z` (and
#'       cluster) used for `r_x`, `1 - sum(r_x^2) / sum((x - mean(x))^2)`,
#'       with `x` coded 0 and 1 when binary. `NA` for a function
#'       `x_model`.}
#'     \item{n_strata}{Number of strata with at least two rows when
#'       `x_model = "strata"`, and `NA` otherwise.}
#'     \item{model_check}{`"accepted"`, `"refused"` or, unless `x_model` is
#'       `"gaussian"`, `"not_checked"`.}
#'     \item{model_check_p_value, model_spread_p_value}{p-values of the checks
#'       of the mean and of the spread of `x` given `z`, `NA` when not made.}
#'     \item{model_reason}{Why the model was refused, or `NULL`.}
#'     \item{ess}{Effective sample size: `NA`, as the test is unweighted.}
#'     \item{kernel_x, kernel_y, kernel_z}{Kernel specifications with the
#'       bandwidths used. For `r_x`, the bandwidth of the observed data.}
#'     \item{call}{The matched call.}
#'   }
#'
#' @references
#' Berrett, T. B., Wang, Y., Barber, R. F., & Samworth, R. J. (2020). The
#' conditional permutation test for independence while controlling for
#' confounders. *Journal of the Royal Statistical Society Series B*, 82(1),
#' 175-197. \doi{10.1111/rssb.12340}
#'
#' Candès, E., Fan, Y., Janson, L., & Lv, J. (2018). Panning for gold:
#' 'model-X' knockoffs for high dimensional controlled variable selection.
#' *Journal of the Royal Statistical Society Series B*, 80(3), 551-577.
#' \doi{10.1111/rssb.12265}
#'
#' @seealso [bd_hsic_test()] for the do-null.
#'
#' @examples
#' set.seed(1)
#' n <- 200
#' z <- matrix(rnorm(2 * n), n, 2)
#' x <- z[, 1] + rnorm(n)
#' y <- sin(z[, 1]) + z[, 2] + 0.5 * x + rnorm(n, sd = 0.5)
#' res <- conditional_hsic_test(x, y, z, n_permutations = 199, seed = 1)
#' res
#'
#' # Allocation of x given z known from the design: the test is exact
#' draw_x <- function(z) z[, 1] + rnorm(nrow(z))
#' conditional_hsic_test(x, y, z, x_model = draw_x, n_permutations = 199,
#'                       seed = 1)$p_value
#'
#' @export
conditional_hsic_test <- function(
  x,
  y,
  z,
  x_model = c("gaussian", "strata"),
  n_permutations = 200L,
  cluster_id = NULL,
  seed = NULL,
  kernel_x = kernel_spec(),
  kernel_y = kernel_spec(),
  kernel_z = kernel_spec()
) {
  cl <- match.call()

  # Inputs ---------------------------------------------------------------------
  user_model <- is.function(x_model)
  if (!user_model) {
    x_model <- match.arg(x_model)
  }
  z_supplied <- z
  x <- .cond_check_x(x)
  y <- validate_input(y, "y", min_n = 6L)
  z <- validate_input(z, "z", min_n = 6L)
  n <- length(x)
  if (nrow(y) != n || nrow(z) != n) {
    stop("`x`, `y`, and `z` must have the same number of observations.",
         call. = FALSE)
  }
  n_permutations <- as.integer(n_permutations)
  if (length(n_permutations) != 1L || is.na(n_permutations) ||
      n_permutations < 1L) {
    stop("`n_permutations` must be a positive integer.", call. = FALSE)
  }
  cluster_id <- .cond_check_cluster(cluster_id, n, user_model)
  design <- .cond_design(z, cluster_id)
  qr_design <- qr(design)
  if (n <= qr_design$rank) {
    stop("The model in `z` has ", ncol(design), " terms for ", n, " rows. ",
         "Use fewer columns of `z`.", call. = FALSE)
  }

  if (!is.null(seed)) set.seed(seed)

  # Model of x given z ---------------------------------------------------------
  model <- if (user_model) {
    .cond_user_model(x_model, z_supplied, n, qr_design)
  } else if (x_model == "gaussian") {
    .cond_gaussian_model(x, design, qr_design, cluster_id)
  } else {
    .cond_strata_model(x, z, cluster_id)
  }

  check <- if (!user_model && x_model == "gaussian") {
    .cond_model_check(x, .cond_standardise(z), model)
  }
  refused <- isTRUE(check$refused)

  # Observed statistic ---------------------------------------------------------
  u <- .cond_standardise(z)
  kernel_z <- resolve_bandwidth(kernel_z, u)
  r_y <- qr.resid(qr_design, y)
  kernel_y <- resolve_bandwidth(kernel_y, r_y)
  L <- kernel_matrix(u, kernel = kernel_z) *
    kernel_matrix(r_y, kernel = kernel_y)
  r_x <- as.matrix(model$residual(x))
  kernel_x_obs <- resolve_bandwidth(kernel_x, r_x)
  K_rx <- kernel_matrix(r_x, kernel = kernel_x_obs)
  stat_obs <- hsic_stat_cpp(K_rx, L)

  # Null distribution ----------------------------------------------------------
  null_dist <- if (refused) {
    numeric(0)
  } else if (is.null(model$strata)) {
    .cond_draw_null(L, model, kernel_x, n_permutations)
  } else {
    .sens_binned_null(L, K_rx, model$strata, n_permutations)
  }
  p_value <- if (refused) {
    NA_real_
  } else {
    .permutation_p_value(null_dist, stat_obs)
  }
  if (refused) {
    warning(warningCondition(paste0(
      "conditional_hsic_test(): no verdict, `p_value` is NA: ", check$reason,
      ". ", check$remedy, " If the allocation of `x` is known, pass it as a ",
      "function `x_model`."
    ), class = "kernR_x_model_refused"))
  }

  result <- structure(
    list(
      statistic = stat_obs,
      p_value = p_value,
      method = "conditional HSIC",
      n = n,
      n_permutations = n_permutations,
      null_distribution = null_dist,
      x_model = if (user_model) "user" else x_model,
      r2_x_given_z = model$r2,
      n_strata = model$n_strata,
      model_check = if (is.null(check)) {
        "not_checked"
      } else if (refused) {
        "refused"
      } else {
        "accepted"
      },
      model_check_p_value = if (is.null(check)) NA_real_ else check$mean_p,
      model_spread_p_value = if (is.null(check)) NA_real_ else check$spread_p,
      model_reason = check$reason,
      ess = NA_real_,
      kernel_x = kernel_x_obs,
      kernel_y = kernel_y,
      kernel_z = kernel_z,
      call = cl
    ),
    class = "kernel_test_result"
  )
  if (refused) .mark_kernR_abstention(result) else result
}

# Level of each check of the model of x given z, 5% for the two together.
.cond_check_level <- 0.025

#' Check the gaussian (or logistic) model of x given z
#'
#' Compares the residuals of `x` with those of copies drawn from the model, on
#' `r' K r` for the mean and, for `x` with more than two values, on `u' K u` for
#' the spread, where `K` is an RBF kernel on `z` and `u` the centred ranks of
#' `r^2`. Exact when the gaussian model is right.
#'
#' @param u Standardised columns of `z`.
#' @returns A list: `mean_p`, `spread_p` (`NA` for two-valued `x`), `refused`
#'   and, when refused, `reason` and `remedy`.
#' @noRd
#' @keywords internal
.cond_model_check <- function(x, u, model, n_copies = 200L) {
  n <- length(x)
  copies <- vapply(seq_len(n_copies), function(b) {
    as.numeric(model$residual(model$draw()))
  }, numeric(n))
  residuals <- cbind(as.numeric(model$residual(x)), copies)
  p_of <- function(kernel, values) {
    stats <- .quadratic_forms(kernel_matrix(u, kernel = kernel), values)
    .permutation_p_value(stats[-1L], stats[[1L]])
  }
  wide <- resolve_bandwidth(kernel_spec(), u)
  narrow <- wide
  narrow$bandwidth <- wide$bandwidth / 2
  mean_p <- p_of(narrow, residuals)
  spread_p <- if (length(unique(x)) > 2L) {
    p_of(wide, apply(residuals^2, 2L, rank) - (n + 1) / 2)
  } else {
    NA_real_
  }
  mean_failed <- mean_p <= .cond_check_level
  refused <- mean_failed || isTRUE(spread_p <= .cond_check_level)
  out <- list(mean_p = mean_p, spread_p = spread_p, refused = refused)
  if (refused) {
    out$reason <- paste0(
      if (mean_failed) {
        "the check of the mean of `x` given `z` found a misfit"
      } else {
        "the check of the spread of `x` given `z` found a misfit"
      },
      " (p = ", formatC(if (mean_failed) mean_p else spread_p, digits = 3L,
                        format = "f"), ")"
    )
    out$remedy <- if (mean_failed) {
      "Transformed confounders as columns of `z` may help."
    } else {
      paste(
        "The spread of `x` may change with `z`, or its noise may be skewed or",
        "heavy-tailed. A transformation of `x` may help."
      )
    }
  }
  out
}

#' Treatment as a numeric vector with at least two distinct values
#' @noRd
#' @keywords internal
.cond_check_x <- function(x) {
  x <- validate_input(x, "x", min_n = 6L)
  if (ncol(x) != 1L) {
    stop("`x` must be a single numeric column.", call. = FALSE)
  }
  x <- x[, 1L]
  if (length(unique(x)) < 2L) {
    stop("`x` must take at least two distinct values.", call. = FALSE)
  }
  x
}

#' Cluster labels as a factor with at least two levels, or NULL
#' @noRd
#' @keywords internal
.cond_check_cluster <- function(cluster_id, n, user_model) {
  if (is.null(cluster_id)) {
    return(NULL)
  }
  if (user_model) {
    stop("`cluster_id` applies to x_model = \"gaussian\" or \"strata\". A ",
         "function `x_model` draws from its own distribution: write the ",
         "clusters into the function.", call. = FALSE)
  }
  if (length(cluster_id) != n || anyNA(cluster_id)) {
    stop("`cluster_id` must have one non-missing value per row.",
         call. = FALSE)
  }
  cluster_id <- factor(cluster_id)
  if (nlevels(cluster_id) < 2L) {
    stop("`cluster_id` must define at least 2 distinct clusters.",
         call. = FALSE)
  }
  cluster_id
}

#' Columns of z centred by their mean and divided by their standard
#' deviation (1 for a constant column)
#' @noRd
#' @keywords internal
.cond_standardise <- function(z) {
  scale_sd <- apply(z, 2L, stats::sd)
  scale_sd[scale_sd == 0] <- 1
  sweep(sweep(z, 2L, colMeans(z)), 2L, scale_sd, "/")
}

#' Design matrix of the models in z: intercept, standardised z with every
#' square and pairwise product, and one indicator per cluster after the
#' first.
#' @noRd
#' @keywords internal
.cond_design <- function(z, cluster_id) {
  u <- .cond_standardise(z)
  colnames(u) <- paste0("z", seq_len(ncol(u)))
  no_scaling <- list(center = rep(0, ncol(u)), scale = rep(1, ncol(u)))
  design <- cbind(1, .quadratic_features(u, no_scaling))
  if (!is.null(cluster_id)) {
    indicators <- outer(cluster_id, levels(cluster_id)[-1L], "==") * 1
    design <- cbind(design, indicators)
  }
  design
}

#' R^2 of a fitted mean from the vector and its residual
#' @noRd
#' @keywords internal
.cond_r2 <- function(v, residual) {
  1 - sum(residual^2) / sum((v - mean(v))^2)
}

#' A function x_model: checked draws, and residuals from least squares on
#' the design
#' @noRd
#' @keywords internal
.cond_user_model <- function(x_model, z_supplied, n, qr_design) {
  list(
    r2 = NA_real_,
    n_strata = NA_integer_,
    residual = function(v) qr.resid(qr_design, v),
    draw = function() {
      x_new <- x_model(z_supplied)
      if (!is.numeric(x_new) || length(x_new) != n ||
          any(!is.finite(x_new))) {
        stop("`x_model` must return ", n, " finite numeric values, one ",
             "draw of `x` for every row of `z`.", call. = FALSE)
      }
      as.numeric(x_new)
    }
  )
}

#' The gaussian (or, for two-valued x, logistic) model of x given z: R^2 of
#' its fitted mean, the residual of a vector, and one draw of x for every
#' row. Stops when the model leaves no variation of x within z.
#' @noRd
#' @keywords internal
.cond_gaussian_model <- function(x, design, qr_design, cluster_id) {
  n <- length(x)
  values <- sort(unique(x))

  # Two-valued x: logistic regression, Bernoulli draws ----------------------
  if (length(values) == 2L) {
    x01 <- as.numeric(x == values[[2L]])
    fit <- stats::glm.fit(design, x01, family = stats::binomial())
    eta <- fit$linear.predictors
    prob <- fit$fitted.values
    separated <- max(eta[x01 == 0]) < min(eta[x01 == 1])
    saturated <- all(pmin(prob, 1 - prob) <= .Machine$double.eps)
    if (separated || saturated) {
      .cond_stop_no_variation(
        "the logistic model of `x` given `z` separates its two values",
        cluster_id
      )
    }
    return(list(
      r2 = .cond_r2(x01, x01 - prob),
      n_strata = NA_integer_,
      residual = function(v) .cond_logistic_residual(v, values, design),
      draw = function() {
        ifelse(stats::runif(n) < prob, values[[2L]], values[[1L]])
      }
    ))
  }

  # Continuous x: normal draws with the fitted values and residual sum of
  # squares of x, uniform on the sphere they define ------------------------
  residual_x <- qr.resid(qr_design, x)
  residual_var <- sum(residual_x^2) / (n - qr_design$rank)
  if (residual_var <= .Machine$double.eps * stats::var(x)) {
    .cond_stop_no_variation(
      "the residual variance of `x` given `z` is zero to machine precision",
      cluster_id
    )
  }
  fitted <- x - residual_x
  residual_norm <- sqrt(sum(residual_x^2))
  basis <- qr.Q(qr_design)[, seq_len(qr_design$rank), drop = FALSE]
  list(
    r2 = .cond_r2(x, residual_x),
    n_strata = NA_integer_,
    residual = function(v) qr.resid(qr_design, v),
    draw = function() {
      noise <- stats::rnorm(n)
      noise <- noise - drop(basis %*% crossprod(basis, noise))
      fitted + residual_norm * noise / sqrt(sum(noise^2))
    }
  )
}

#' Residual of a two-valued vector from its own logistic fit on the design.
#' glm.fit() warnings here concern drawn copies. Those on the data are given
#' when the model is fitted.
#' @noRd
#' @keywords internal
.cond_logistic_residual <- function(v, values, design) {
  v01 <- as.numeric(v == values[[2L]])
  fit <- withCallingHandlers(
    stats::glm.fit(design, v01, family = stats::binomial()),
    warning = function(w) {
      if (startsWith(conditionMessage(w), "glm.fit:")) {
        invokeRestart("muffleWarning")
      }
    }
  )
  v01 - fit$fitted.values
}

#' Strata of rows with identical z (within clusters): stratum labels, the
#' number of strata with at least two rows, R^2 of the stratum means and the
#' residual of a vector from its stratum means. Stops when no stratum holds
#' two distinct values of x.
#' @noRd
#' @keywords internal
.cond_strata_model <- function(x, z, cluster_id) {
  codes <- matrix(apply(z, 2L, function(column) match(column, unique(column))),
                  nrow = nrow(z))
  if (!is.null(cluster_id)) {
    codes <- cbind(codes, as.integer(cluster_id))
  }
  key <- do.call(paste, c(as.data.frame(codes), sep = "_"))
  strata <- match(key, unique(key))
  varies <- tapply(x, strata, function(v) length(unique(v)) > 1L)
  if (!any(varies)) {
    .cond_stop_no_variation(
      "no stratum of rows with identical `z` holds two distinct values of `x`",
      cluster_id,
      extra = paste0(
        "With x_model = \"strata\", `z` must take repeated values. For a ",
        "continuous `z`, use x_model = \"gaussian\" or a function giving the ",
        "known allocation of `x`."
      )
    )
  }
  residual <- function(v) v - stats::ave(v, strata)
  list(
    r2 = .cond_r2(x, residual(x)),
    n_strata = sum(tabulate(strata) >= 2L),
    strata = strata,
    residual = residual
  )
}

#' Statistic on each drawn copy of x: the residual of the copy under the
#' model, its kernel with the bandwidth resolved on that residual, and HSIC
#' with L.
#' @noRd
#' @keywords internal
.cond_draw_null <- function(L, model, kernel_x, n_permutations) {
  vapply(seq_len(n_permutations), function(b) {
    r_new <- as.matrix(model$residual(model$draw()))
    K_new <- kernel_matrix(r_new, kernel = resolve_bandwidth(kernel_x, r_new))
    hsic_stat_cpp(K_new, L)
  }, numeric(1L))
}

#' Error of class kernR_no_within_z_variation
#' @noRd
#' @keywords internal
.cond_stop_no_variation <- function(detail, cluster_id, extra = NULL) {
  where <- if (is.null(cluster_id)) "`z`" else "`z` and cluster"
  stop(errorCondition(paste0(
    "`x` does not vary among rows with the same ", where, ": ", detail,
    ". The effect of `x` on `y` given ", where, " is not identifiable from ",
    "these data. Randomised strips, with `x` varied at random among rows ",
    "with the same ", where, ", are the remedy.",
    if (is.null(extra)) "" else paste0(" ", extra)
  ), class = "kernR_no_within_z_variation"))
}
