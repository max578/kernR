# outcome-guide.R -- the part of the outcome that the confounders predict.
#
# A propensity model that misses something does harm where the outcome follows
# what was missed. The outcome is therefore predicted from the confounders, and
# .propensity_check() asks whether the residuals of the treatment follow the
# prediction. Every row is predicted from the other folds: a prediction that has
# seen the row's own outcome would carry an effect of the treatment into the
# check. The propensity model itself never sees the outcome.

# Folds of the prediction, and the most rows of the other folds it learns from
.guide_folds <- 5L
.guide_rows <- 800L

# Kernels of pairs are tried at the median bandwidth divided by each of these
.guide_scales <- c(2, 4, 8)

#' Predict the outcome from the confounders, each row from the other folds
#'
#' Kernel ridge regression on single confounders and pairs of them. Two more
#' passes weight each term by the size of its part, so that one strong pair can
#' stand out among many. Bandwidth of the pairs, pass and penalty have the
#' smallest leave-one-out error in the training rows.
#'
#' @param z Numeric matrix of confounders.
#' @param y Numeric vector, the outcome.
#' @returns Numeric vector, one prediction for each row.
#' @noRd
#' @keywords internal
.outcome_guide <- function(z, y) {
  n <- length(y)
  # one kernel for each column is kept, never one for each pair
  single <- .propensity_column_kernels(z, .guide_scales[[1L]])
  n_single <- length(single)
  pairs <- if (n_single > 1L) {
    utils::combn(n_single, 2L)
  } else {
    matrix(0L, 2L, 0L)
  }
  n_terms <- n_single + ncol(pairs)
  fold <- sample(rep_len(seq_len(.guide_folds), n))
  if (n_terms == 0L) {
    return(rep(mean(y), n))
  }
  train <- lapply(seq_len(.guide_folds), function(k) {
    rows <- which(fold != k)
    if (length(rows) > .guide_rows) sort(sample(rows, .guide_rows)) else rows
  })

  best <- vector("list", .guide_folds)
  # without pairs the scales do not differ
  for (scale in .guide_scales[seq_len(if (ncol(pairs) > 0L) 3L else 1L)]) {
    finer <- if (scale == .guide_scales[[1L]]) {
      single
    } else {
      .propensity_column_kernels(z, scale)
    }
    size <- c(
      vapply(single, function(gram) mean(diag(gram)), numeric(1L)),
      vapply(
        seq_len(ncol(pairs)),
        function(j) {
          mean(diag(finer[[pairs[1L, j]]]) * diag(finer[[pairs[2L, j]]]))
        },
        numeric(1L)
      )
    )
    for (k in seq_len(.guide_folds)) {
      best[[k]] <- .guide_fold(
        single,
        finer,
        pairs,
        size,
        y,
        rows = train[[k]],
        held = fold == k,
        best = best[[k]]
      )
    }
  }
  prediction <- numeric(n)
  for (k in seq_len(.guide_folds)) {
    prediction[fold == k] <- best[[k]]$prediction
  }
  prediction
}

#' Three passes of the prediction in one fold at one bandwidth
#'
#' @param single,finer Centred kernel matrices of the confounders, for the
#'   single terms and for the pairs.
#' @param pairs Matrix with two rows, the confounders of each pair.
#' @param size Mean diagonal of each term.
#' @param y Numeric vector, the outcome.
#' @param rows Training rows.
#' @param held Logical, the rows to predict.
#' @param best Best result so far, or `NULL`.
#' @returns A list: `error` and `prediction` of the better one.
#' @noRd
#' @keywords internal
.guide_fold <- function(single, finer, pairs, size, y, rows, held, best) {
  single <- lapply(single, function(gram) gram[, rows, drop = FALSE])
  finer <- lapply(finer, function(gram) gram[, rows, drop = FALSE])
  term <- function(i) {
    if (i <= length(single)) {
      return(single[[i]] / size[[i]])
    }
    pair <- pairs[, i - length(single)]
    finer[[pair[[1L]]]] * finer[[pair[[2L]]]] / size[[i]]
  }
  weights <- rep(1 / length(size), length(size))
  for (pass in 1:3) {
    gram <- 0
    for (i in seq_along(size)) {
      gram <- gram + term(i) * weights[[i]]
    }
    fit <- .ridge_fit(gram[rows, , drop = FALSE], y[rows])
    if (is.null(best) || fit$error < best$error) {
      best <- list(
        error = fit$error,
        prediction = mean(y[rows]) +
          drop(gram[held, , drop = FALSE] %*% fit$dual)
      )
    }
    part <- vapply(
      seq_along(size),
      function(i) {
        weights[[i]]^2 * mean((term(i)[rows, , drop = FALSE] %*% fit$dual)^2)
      },
      numeric(1L)
    )
    if (max(part) <= 0) {
      break
    }
    weights <- pmax(sqrt(part / max(part)), 1e-6)
    weights <- weights / sum(weights)
  }
  best
}

#' Kernel ridge regression with the penalty of least leave-one-out error
#'
#' @param gram Kernel matrix of the training rows.
#' @param y Numeric vector.
#' @returns A list: `error`, the mean squared leave-one-out error, and `dual`,
#'   the coefficients of the rows.
#' @noRd
#' @keywords internal
.ridge_fit <- function(gram, y) {
  decomposed <- eigen(gram, symmetric = TRUE)
  vectors <- decomposed$vectors
  values <- pmax(decomposed$values, 0)
  centred <- y - mean(y)
  rotated <- drop(crossprod(vectors, centred))
  best <- list(error = Inf)
  for (lambda in 10^seq(-2, 3, by = 0.5)) {
    shrink <- values / (values + lambda)
    fitted <- drop(vectors %*% (shrink * rotated))
    leverage <- drop(vectors^2 %*% shrink) + 1 / length(y)
    error <- mean(((centred - fitted) / pmax(1 - leverage, 1e-3))^2)
    if (error < best$error) {
      best <- list(
        error = error,
        dual = drop(vectors %*% (rotated / (values + lambda)))
      )
    }
  }
  best
}

#' Kernel of a prediction: its linear part plus an RBF part of equal size
#'
#' @param guide Result of `.outcome_guide()`.
#' @returns Kernel matrix, all 0 for a prediction that does not vary.
#' @noRd
#' @keywords internal
.guide_kernel <- function(guide) {
  if (stats::sd(guide) < 1e-8) {
    return(matrix(0, length(guide), length(guide)))
  }
  guide <- .standardise(matrix(guide))
  rbf <- kernel_matrix(guide, kernel = resolve_bandwidth(kernel_spec(), guide))
  means <- rowMeans(rbf)
  rbf <- rbf - outer(means, means, "+") + mean(means)
  tcrossprod(guide) / length(guide) + rbf / mean(diag(rbf))
}

#' Evaluate with random numbers of its own and put the generator back
#'
#' The caller's later draws are then those it would have made without the call.
#' It must have drawn before, so that a generator state exists.
#' @noRd
#' @keywords internal
.with_own_stream <- function(expr) {
  state <- globalenv()$.Random.seed
  on.exit(assign(".Random.seed", state, envir = globalenv()))
  set.seed(sample.int(.Machine$integer.max, 1L))
  expr
}
