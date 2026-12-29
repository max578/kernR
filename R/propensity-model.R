# propensity-model.R -- the model of the treatment given the confounders.
#
# Shared by bd_hsic_test(), dr_date_test() and dr_dett_test(). The model holds a
# smooth of each confounder, their products in pairs, and smooth surfaces over
# pairs, each group of terms under a ridge penalty of its own. Few rows get a
# quadratic model. The fit never sees the outcome. Checks look for what the model
# leaves out, and one of them uses the outcome (outcome-guide.R).
#
# With many confounders the fit follows chance in the treatment, and
# bd_hsic_test() then finds effects that are not there. It therefore takes its
# score from a second version of the fit, `cross`.

# Below this many rows no confounder has a smooth.
.propensity_min_rows <- 100L

# Basis size of one smooth, the default of mgcv::s().
.propensity_basis <- 10L

# Level of the model checks. The check of the mean and the one guided by the
# outcome share it, half each.
.propensity_check_level <- 0.05

# The fit `cross`: folds that keep the first pass away from the rows it weights,
# and the factor that makes the second pass smoother (`gamma` of mgcv::gam()).
.propensity_cross_folds <- 5L
.propensity_cross_gamma <- 1.5

# Lower limits of the ridge penalties, used when no confounder has a smooth and
# when the model has more coefficients than two thirds of the rows. They keep the
# scores in range. As a prior: a standard deviation of 1 / sqrt(3) for the
# coefficient of a column of unit size, and of 1 for the pair surfaces as a
# whole, on the log-odds scale for a two-valued treatment and in residual
# standard deviations otherwise.
.propensity_min_penalty <- c(products = 3, squares = 3, curves = 3, pairs = 1)

# Fewest and most columns of the block of pair surfaces.
.propensity_pair_columns <- c(least = 10L, most = 40L)

#' Propensity model of all rows
#'
#' @param x Numeric vector, the treatment. Two values are coded 0 and 1.
#' @param z Numeric matrix of confounders.
#' @param cluster Design cluster of every row as a factor, or `NULL`.
#' @param cross Whether to add the fit that `bd_hsic_test()` uses. It draws
#'   random folds.
#' @returns A list: the linear predictor `score`, the fitted `mean`,
#'   `interactions` (`FALSE` when the rows were too few for them),
#'   `rows_needed` (the fewest rows that allow them, `NA` when there are enough),
#'   and the `design` and `covariance` of `.propensity_linear()`. With `cross`
#'   also `cross`, the same elements for the second fit.
#' @noRd
#' @keywords internal
.propensity_fit <- function(x, z, cluster = NULL, cross = FALSE) {
  x <- .zero_one(x)
  binary <- all(x %in% c(0, 1))
  family <- if (binary) stats::binomial() else stats::gaussian()
  form <- .propensity_form(z, cluster)
  design <- cbind(1, z)
  result <- function(fit, score) {
    if (!all(is.finite(score))) {
      stop(
        "The propensity model of `x` given `z` has no finite fit.",
        call. = FALSE
      )
    }
    mean <- family$linkinv(score)
    c(
      list(
        score = score,
        mean = mean,
        interactions = form$interactions,
        rows_needed = form$rows_needed
      ),
      .propensity_linear(fit, design, mean, binary)
    )
  }

  if (!any(form$smooth) && is.null(cluster) && length(form$blocks) == 0L) {
    fit <- .muffle_separation(stats::glm.fit(design, x, family = family))
    beta <- fit$coefficients
    beta[is.na(beta)] <- 0
    out <- result(fit, drop(design %*% beta))
    crossed <- out
  } else {
    fits <- .propensity_gam(x, z, cluster, form, family, cross)
    out <- result(fits$all, as.numeric(stats::predict(fits$all)))
    crossed <- if (is.null(fits$cross)) {
      out
    } else {
      result(fits$cross, as.numeric(stats::predict(fits$cross)))
    }
  }
  if (cross) {
    out$cross <- crossed
  }
  out
}

#' Code two values of x as 0 and 1 and leave any other x alone
#' @noRd
#' @keywords internal
.zero_one <- function(x) {
  if (length(unique(x)) == 2L) as.numeric(x == max(x)) else x
}

#' Choose the terms of the propensity model that the rows allow
#'
#' With room for them (smooths and products within 3/4 of the rows), every
#' confounder with enough distinct values has a smooth, and products of pairs,
#' products with squares and pair surfaces are added. Otherwise the model is
#' quadratic: linear terms, squares and products, within 2/3 of the rows. When
#' that does not fit either, the interactions are left out.
#'
#' @inheritParams .propensity_fit
#' @returns A list: `smooth` (which columns have a smooth), `blocks` (named list
#'   of matrices, one ridge penalty each), `reweight` (function of
#'   `.propensity_pairs()`, or `NULL`), `least` (lower limits of the penalties,
#'   or `NULL`), `interactions` and `rows_needed` (`NA` when there are enough).
#' @noRd
#' @keywords internal
.propensity_form <- function(z, cluster) {
  n <- nrow(z)
  n_cluster <- if (is.null(cluster)) 0L else nlevels(cluster)
  distinct <- apply(z, 2L, function(column) length(unique(column)))
  count <- function(smooth) {
    1L + n_cluster + sum(ifelse(smooth, .propensity_basis - 1L, 1L))
  }
  smooth <- n >= .propensity_min_rows & distinct >= .propensity_basis
  if (count(smooth) - n_cluster >= n) {
    smooth[] <- FALSE
  }

  # Products, squares and curves ----------------------------------------------
  none <- matrix(0, n, 0L)
  products <- .propensity_products(z)
  squares <- none
  curves <- none
  # with as many confounders as rows, the products vanish in what they explain
  n_pairs <- ncol(products)
  if (ncol(z) + 1L >= n) {
    n_pairs <- .propensity_pair_count(z)
  }
  wanted <- n_pairs > 0L
  rows_needed <- NA_integer_
  if (any(smooth) && 4L * (count(smooth) + ncol(products)) <= 3L * n) {
    squares <- .propensity_products(z, squares = TRUE)
    if (2L * (count(smooth) + ncol(products) + ncol(squares)) > n) {
      squares <- none
    }
  } else if (wanted) {
    linear <- logical(ncol(z))
    curves <- .propensity_curves(z)
    size <- count(linear) + ncol(curves) + n_pairs
    if (3L * size <= 2L * n) {
      smooth <- linear
      squares <- .propensity_products(z, squares = TRUE)
      if (3L * (size + ncol(squares)) > n) {
        squares <- none
      }
    } else {
      # few rows also limit how many products are linearly independent
      size <- count(linear) + ncol(curves) + .propensity_pair_count(z)
      rows_needed <- as.integer(ceiling(3 * size / 2))
      products <- none
      curves <- none
    }
  }
  blocks <- list(products = products, squares = squares, curves = curves)
  blocks <- Filter(ncol, blocks)

  # Surfaces over pairs, as far as the rows allow -----------------------------
  pairs <- NULL
  if (any(smooth) && ncol(z) > 1L) {
    used <- count(smooth) + ncol(products) + ncol(squares)
    size <- min(.propensity_pair_columns[["most"]], (3L * n) %/% 4L - used)
    if (size >= .propensity_pair_columns[["least"]]) {
      pairs <- .propensity_pairs(z, size)
    }
  }
  blocks$pairs <- pairs$columns

  # Lower limits, in the order of the penalties in the fit --------------------
  least <- NULL
  if (length(blocks) > 0L) {
    size <- count(smooth) + sum(vapply(blocks, ncol, integer(1L)))
    if (!any(smooth) || 3L * size > 2L * n) {
      least <- c(
        .propensity_min_penalty[names(blocks)],
        rep(0, sum(smooth) + !is.null(cluster))
      )
    }
  }
  list(
    smooth = smooth,
    blocks = blocks,
    reweight = pairs$reweight,
    least = least,
    interactions = !wanted || ncol(products) > 0L,
    rows_needed = rows_needed
  )
}

#' Fit the penalised propensity model
#'
#' Clusters enter as a random intercept, which stays finite where a cluster has a
#' single value of `x`. One penalty for a block shrinks a single real
#' interaction among many too much, so the model is fitted twice: the second time
#' with each column scaled by its first coefficient and each pair surface by the
#' size of its first fit.
#'
#' These sizes come from the same rows as the second fit, which then follows
#' chance in `x`. In the fit `cross` the sizes used for a row come from a first
#' pass without its fold, and the second pass is made smoother.
#'
#' @inheritParams .propensity_fit
#' @param form Result of `.propensity_form()`.
#' @param family Family of `x`.
#' @returns A list of `gam` objects: `all` and, with `cross`, `cross`. The
#'   latter is `NULL` when the model has no second pass.
#' @noRd
#' @keywords internal
.propensity_gam <- function(x, z, cluster, form, family, cross = FALSE) {
  n <- length(x)
  names_z <- paste0("z", seq_len(ncol(z)))
  data <- data.frame(x = x, z)
  names(data) <- c("x", names_z)
  data$cluster <- cluster

  fit_rows <- function(blocks, rows = rep(TRUE, n), gamma = 1) {
    distinct <- apply(
      z[rows, , drop = FALSE],
      2L,
      function(column) length(unique(column))
    )
    # a smooth needs as many distinct values as its basis has functions
    smooth <- form$smooth & distinct >= .propensity_basis
    terms <- ifelse(smooth, paste0("s(", names_z, ")"), names_z)
    terms <- c(
      terms[distinct > 1L],
      if (!is.null(cluster)) "s(cluster, bs = \"re\")",
      names(blocks)
    )
    data[names(blocks)] <- blocks
    least <- form$least
    if (!is.null(least)) {
      least <- c(
        .propensity_min_penalty[names(blocks)],
        rep(0, sum(smooth) + !is.null(cluster))
      )
    }
    fit <- function(engine, method) {
      engine(
        stats::reformulate(terms, response = "x"),
        data = data[rows, , drop = FALSE],
        family = family,
        method = method,
        gamma = gamma,
        paraPen = lapply(blocks, function(block) list(diag(ncol(block)))),
        min.sp = least,
        drop.unused.levels = FALSE
      )
    }
    .muffle_separation(tryCatch(
      fit(mgcv::gam, "REML"),
      error = function(e) {
        # nearly separated binary x can stop gam(); bam() fits the same model
        if (
          !startsWith(
            conditionMessage(e),
            "NA/NaN/Inf in foreign function call"
          )
        ) {
          stop(e)
        }
        fit(mgcv::bam, "fREML")
      }
    ))
  }

  first <- fit_rows(form$blocks)
  if (length(.propensity_scaled(form)) == 0L && is.null(form$reweight)) {
    return(list(all = first))
  }
  second <- .propensity_second_blocks(form, first)
  out <- list(all = fit_rows(second))
  if (cross) {
    mixed <- second
    fold <- sample(rep_len(seq_len(.propensity_cross_folds), n))
    for (k in seq_len(.propensity_cross_folds)) {
      held <- fold == k
      # with a single value of x left there is nothing to learn from
      if (length(unique(x[!held])) < 2L) {
        next
      }
      other <- .propensity_second_blocks(form, fit_rows(form$blocks, !held))
      if (!is.null(form$reweight)) {
        # components of two fits differ by a rotation
        turn <- svd(crossprod(other$pairs, second$pairs))
        other$pairs <- other$pairs %*% tcrossprod(turn$u, turn$v)
      }
      for (block in names(mixed)) {
        mixed[[block]][held, ] <- other[[block]][held, , drop = FALSE]
      }
    }
    out$cross <- fit_rows(mixed, gamma = .propensity_cross_gamma)
  }
  out
}

#' Blocks whose columns are scaled in the second pass
#' @noRd
#' @keywords internal
.propensity_scaled <- function(form) {
  several <- vapply(form$blocks, ncol, integer(1L)) > 1L
  intersect(names(form$blocks)[several], c("products", "squares"))
}

#' Blocks of the second pass, weighted by the coefficients of a first pass
#'
#' @param form Result of `.propensity_form()`.
#' @param first A `gam` object.
#' @returns Named list of matrices, as `form$blocks`.
#' @noRd
#' @keywords internal
.propensity_second_blocks <- function(form, first) {
  blocks <- form$blocks
  beta <- stats::coef(first)
  coefficients_of <- function(block) beta[startsWith(names(beta), block)]
  for (block in .propensity_scaled(form)) {
    size <- abs(coefficients_of(block))
    blocks[[block]] <- sweep(
      blocks[[block]],
      2L,
      pmax(size / max(size), 1e-3),
      "*"
    )
  }
  if (!is.null(form$reweight)) {
    blocks$pairs <- form$reweight(coefficients_of("pairs"))
  }
  blocks
}

#' Evaluate a fit without the warnings that separation of binary x raises
#' @noRd
#' @keywords internal
.muffle_separation <- function(expr) {
  expected <- paste(
    "fitted probabilities numerically 0 or 1",
    "did not converge",
    "terminated with step failure",
    "Iteration limit reached without full convergence",
    "Possible divergence detected in fast.REML.fit",
    sep = "|"
  )
  withCallingHandlers(expr, warning = function(w) {
    if (grepl(expected, conditionMessage(w))) invokeRestart("muffleWarning")
  })
}

#' Design and inverse penalised information of a propensity fit
#'
#' @param fit Result of `glm.fit()` or a `gam` object.
#' @param design Matrix given to `glm.fit()`, not used for a `gam` object.
#' @param mean Fitted mean of every row.
#' @param binary Whether `x` is coded 0 and 1.
#' @returns A list with `design` and `covariance`, in units of the residual
#'   variance.
#' @noRd
#' @keywords internal
.propensity_linear <- function(fit, design, mean, binary) {
  if (inherits(fit, "gam")) {
    return(list(
      design = stats::model.matrix(fit),
      covariance = fit$Vp / fit$sig2
    ))
  }
  weight <- if (binary) mean * (1 - mean) else rep(1, nrow(design))
  decomposed <- qr(sqrt(weight) * design)
  kept <- seq_len(decomposed$rank)
  list(
    design = design[, decomposed$pivot[kept], drop = FALSE],
    covariance = chol2inv(qr.R(decomposed)[kept, kept, drop = FALSE])
  )
}

# Terms ------------------------------------------------------------------------

#' Products of pairs of confounders, free of what each explains by itself
#'
#' @param z Numeric matrix of confounders.
#' @param squares `TRUE` for the products that hold a square: `a b^2`, `a^2 b`
#'   and `(a^2 - 1) (b^2 - 1)`.
#' @returns Matrix of linearly independent columns of unit size, possibly with no
#'   column.
#' @noRd
#' @keywords internal
.propensity_products <- function(z, squares = FALSE) {
  z <- .standardise(z[, apply(z, 2L, stats::sd) > 0, drop = FALSE])
  if (ncol(z) < 2L) {
    return(matrix(0, nrow(z), 0L))
  }
  pairs <- utils::combn(ncol(z), 2L)
  a <- z[, pairs[1L, ], drop = FALSE]
  b <- z[, pairs[2L, ], drop = FALSE]
  terms <- if (squares) {
    cbind(a * b^2, a^2 * b, (a^2 - 1) * (b^2 - 1))
  } else {
    a * b
  }

  main <- cbind(1, z)
  beta <- qr.coef(qr(main), terms)
  beta[is.na(beta)] <- 0
  terms <- terms - main %*% beta
  size <- sqrt(colMeans(terms^2))
  keep <- size > 1e-6
  terms <- sweep(terms[, keep, drop = FALSE], 2L, size[keep], "/")
  if (ncol(terms) > 0L) {
    decomposed <- qr(terms)
    independent <- decomposed$pivot[seq_len(decomposed$rank)]
    terms <- terms[, sort(independent), drop = FALSE]
  }
  terms
}

#' Number of pairs of confounders with a product that adds to them
#'
#' The product of two dummies of one factor adds nothing to the dummies.
#'
#' @param z Numeric matrix of confounders.
#' @returns Integer.
#' @noRd
#' @keywords internal
.propensity_pair_count <- function(z) {
  z <- .standardise(z[, apply(z, 2L, stats::sd) > 0, drop = FALSE])
  if (ncol(z) < 2L) {
    return(0L)
  }
  adds <- utils::combn(ncol(z), 2L, function(pair) {
    both <- z[, pair, drop = FALSE]
    rest <- qr.resid(qr(cbind(1, both)), both[, 1L] * both[, 2L])
    sqrt(mean(rest^2)) > 1e-6
  })
  sum(adds)
}

#' Squares of the confounders with more than two values, standardised
#' @noRd
#' @keywords internal
.propensity_curves <- function(z) {
  keep <- apply(z, 2L, function(column) length(unique(column)) > 2L)
  z <- z[, keep, drop = FALSE]
  .standardise(sweep(z, 2L, colMeans(z))^2)
}

#' Smooth surfaces over pairs of confounders
#'
#' Leading principal components of the sum, over all pairs, of the products of
#' their centred kernels: the kernel of `.propensity_check()` without the single
#' columns.
#'
#' @param z Numeric matrix of confounders.
#' @param size Number of components.
#' @returns `NULL` with fewer than two columns that vary, otherwise a list:
#'   `columns`, and `reweight()`, which takes the coefficients of a first fit and
#'   returns the components with each pair weighted by the size of its part of
#'   that fit.
#' @noRd
#' @keywords internal
.propensity_pairs <- function(z, size) {
  one <- .propensity_column_kernels(z)
  if (length(one) < 2L) {
    return(NULL)
  }
  pairs <- utils::combn(length(one), 2L)
  gram_of <- function(k) one[[pairs[1L, k]]] * one[[pairs[2L, k]]]
  components <- function(weights) {
    gram <- 0
    for (k in seq_len(ncol(pairs))) {
      gram <- gram + gram_of(k) * weights[[k]]
    }
    decomposed <- eigen(gram / mean(diag(gram)), symmetric = TRUE)
    vectors <- decomposed$vectors[, seq_len(size), drop = FALSE]
    values <- sqrt(pmax(decomposed$values[seq_len(size)], 0))
    list(
      vectors = vectors,
      values = values,
      columns = sweep(vectors, 2L, values, "*")
    )
  }
  first <- components(rep(1, ncol(pairs)))
  reweight <- function(beta) {
    dual <- first$vectors %*% (beta / pmax(first$values, 1e-6))
    part <- vapply(
      seq_len(ncol(pairs)),
      function(k) mean((gram_of(k) %*% dual)^2),
      numeric(1L)
    )
    components(pmax(part / max(part), 1e-6))$columns
  }
  list(columns = first$columns, reweight = reweight)
}

#' Centred RBF kernel of each column that varies
#'
#' @param z Numeric matrix.
#' @param scale The bandwidth is the median one divided by this number.
#' @returns List of kernel matrices.
#' @noRd
#' @keywords internal
.propensity_column_kernels <- function(z, scale = 2) {
  lapply(which(apply(z, 2L, stats::sd) > 0), function(j) {
    column <- z[, j, drop = FALSE]
    kernel <- resolve_bandwidth(kernel_spec(), column)
    kernel$bandwidth <- kernel$bandwidth / scale
    gram <- kernel_matrix(column, kernel = kernel)
    means <- rowMeans(gram)
    gram - outer(means, means, "+") + mean(means)
  })
}

# Checks -----------------------------------------------------------------------

#' Test that the propensity model leaves nothing of z in its residuals
#'
#' The statistic is `r' K r`, with `r` the residuals of the fit to all rows and
#' `K` a kernel for the effects of single columns of `z` and of pairs of them.
#' Its null distribution comes from new errors drawn from the fitted model: a
#' two-valued `x` from its fitted chances, any other `x` with normal errors of
#' the residual variance. Each draw is passed through the linearised fit, so
#' that what the model absorbs in the data is absorbed in the draws as well.
#'
#' With `y`, a second statistic takes for `K` a kernel on the prediction of `y`
#' from `z`, on the same draws. It has power where confounding does harm.
#'
#' @param x Treatment, two values coded 0 and 1.
#' @param z Numeric matrix with columns on a common scale.
#' @param fit Result of `.propensity_fit()`.
#' @param y Outcome, a numeric vector, or `NULL`.
#' @param n_draws Number of draws.
#' @returns Two p-values, `mean` and `guided`, the latter `NA` without `y`. They
#'   are 1 when the model separates the two values of `x` completely: no residual
#'   is left to check. The random numbers left to the caller do not depend on `y`.
#' @noRd
#' @keywords internal
.propensity_check <- function(x, z, fit, y = NULL, n_draws = 200L) {
  n <- length(x)
  binary <- all(x %in% c(0, 1))
  residual <- x - fit$mean
  weight <- if (binary) fit$mean * (1 - fit$mean) else 1
  absorbed <- weight * (fit$design %*% fit$covariance)
  drawn <- if (binary) {
    matrix(stats::rbinom(n * n_draws, 1L, fit$mean), n) - fit$mean
  } else {
    used <- sum(absorbed * fit$design)
    spread <- sqrt(sum(residual^2) / max(n - used, 1))
    matrix(stats::rnorm(n * n_draws, sd = spread), n)
  }
  drawn <- drawn - absorbed %*% crossprod(fit$design, drawn)
  p_value <- function(gram) {
    .permutation_p_value(
      .quadratic_forms(gram, drawn),
      .quadratic_forms(gram, as.matrix(residual))
    )
  }
  c(
    mean = p_value(.propensity_check_kernel(z)),
    guided = if (is.null(y)) {
      NA_real_
    } else {
      y <- .standardise(matrix(y))[, 1L]
      p_value(.with_own_stream(.guide_kernel(.outcome_guide(z, y))))
    }
  )
}

#' Sum of the centred kernels of the columns of z and of the products of pairs
#'
#' The products of two centred kernels see interactions of any shape and not the
#' single effects.
#' @noRd
#' @keywords internal
.propensity_check_kernel <- function(z) {
  one <- .propensity_column_kernels(z)
  total <- Reduce(`+`, one)
  total + (total^2 - Reduce(`+`, lapply(one, function(gram) gram^2))) / 2
}

#' Test that the spread of x given z depends on z through the score alone
#'
#' Rows of one group then have squared residuals of the same law. The statistic
#' is `u' K u` with an RBF kernel on `z` and `u` the ranks of the squared
#' residuals, centred in each group; its null distribution comes from permuting
#' `u` within the groups.
#'
#' @param residual Residuals of the propensity model, each divided by its
#'   standard error.
#' @param z Numeric matrix with columns on a common scale.
#' @param groups Integer group of each row.
#' @param n_draws Number of permutations.
#' @returns A p-value.
#' @noRd
#' @keywords internal
.propensity_spread_check <- function(residual, z, groups, n_draws = 200L) {
  gram <- kernel_matrix(z, kernel = resolve_bandwidth(kernel_spec(), z))
  u <- rank(residual^2)
  u <- u - stats::ave(u, groups)
  by_group <- order(groups)
  drawn <- vapply(
    seq_len(n_draws),
    function(draw) {
      permuted <- u
      permuted[by_group] <- u[order(groups, stats::runif(length(u)))]
      permuted
    },
    numeric(length(u))
  )
  .permutation_p_value(
    .quadratic_forms(gram, drawn),
    .quadratic_forms(gram, as.matrix(u))
  )
}

#' Columns with mean 0 and standard deviation 1; constant columns become 0.
#' @noRd
#' @keywords internal
.standardise <- function(z) {
  sds <- apply(z, 2L, stats::sd)
  sds[sds == 0] <- 1
  sweep(sweep(z, 2L, colMeans(z)), 2L, sds, "/")
}
