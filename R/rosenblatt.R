# rosenblatt.R -- multivariate probability integral transform for
# Gaussian-mixture predictive laws.
#
# rosenblatt_pit() maps each observed vector to the unit cube by the Rosenblatt
# (1952) transform of its predictive mixture: every coordinate goes through its
# conditional distribution function given the coordinates before it. One
# forward substitution per component gives all the conditional laws.

#' Multivariate probability integral transform for a Gaussian-mixture forecast
#'
#' Applies the Rosenblatt (1952) transform of a Gaussian-mixture predictive
#' distribution to each observed vector. When every observation is drawn from
#' its own predictive distribution, the transformed vectors are independent and
#' uniform on the unit cube. [conditional_calibration_test()] tests that.
#'
#' @details
#' With the default `order`, coordinate \eqn{j} of the result is
#' \eqn{U_j = \hat F(y_j \mid y_1, \dots, y_{j-1})}. For the mixture
#' \eqn{\sum_k \pi_k N(\mu_k, \Sigma_k)} with Cholesky factors
#' \eqn{\Sigma_k = L_k L_k^\top} and \eqn{z_k = L_k^{-1}(y - \mu_k)},
#' \deqn{U_j = \sum_k w_{kj}\, \Phi(z_{kj}), \qquad
#'   w_{kj} \propto \pi_k \prod_{l < j} \phi(z_{kl}) / L_{k,ll}.}
#' The weights \eqn{w_{kj}} sum to 1 over \eqn{k} and are the component
#' probabilities given the earlier coordinates.
#'
#' With another `order`, each coordinate is conditioned on those that come before
#' it in `order`. A correct forecast gives independent uniform values in any
#' order. For a wrong forecast, the power of a test on the result depends on the
#' order.
#' Choose `order` before looking at the outcomes.
#'
#' @param observed Numeric `n x d` matrix of realised outcomes, one per row. A
#'   vector is read as `n` outcomes in one dimension.
#' @param mixture The predictive distribution. Either one list with elements
#'   `weights` (length `K`, summing to 1), `means` (`K x d` matrix) and `covs`
#'   (`d x d x K` array), shared by all rows, or an unnamed list of `n` such
#'   lists, one per row of `observed`.
#' @param order A permutation of `1:d` giving the order in which coordinates
#'   are conditioned on. `NULL` (the default) means `1:d`.
#'
#' @returns An `n x d` numeric matrix of transform values in \eqn{[0, 1]}.
#'   Column `j` refers to column `j` of `observed` whatever `order` is. The
#'   attribute `"order"` holds the order used.
#'
#' @references
#' Rosenblatt, M. (1952). Remarks on a multivariate transformation. *The Annals
#' of Mathematical Statistics*, 23(3), 470-472.
#' \doi{10.1214/aoms/1177729394}
#'
#' @examples
#' set.seed(1)
#' n <- 200L
#' z <- stats::rbinom(n, 1L, 0.4)
#' e <- matrix(stats::rnorm(2L * n), n)
#' y <- cbind(e[, 1L], 0.6 * e[, 1L] + 0.8 * e[, 2L]) + 3 * z
#' r <- matrix(c(1, 0.6, 0.6, 1), 2L)
#' law <- list(weights = c(0.6, 0.4), means = rbind(c(0, 0), c(3, 3)),
#'             covs = array(c(r, r), c(2L, 2L, 2L)))
#'
#' u <- rosenblatt_pit(y, law)
#' conditional_calibration_test(u, NULL, covariates = NULL, type = "pit",
#'                              n_boot = 200L, seed = 1L)
#'
#' # The same margins with the wrong correlation
#' wrong <- law
#' wrong$covs[1L, 2L, ] <- wrong$covs[2L, 1L, ] <- -0.6
#' conditional_calibration_test(rosenblatt_pit(y, wrong), NULL,
#'                              covariates = NULL, type = "pit",
#'                              n_boot = 200L, seed = 1L)
#'
#' @seealso [conditional_calibration_test()] to test the result, and
#'   [joint_coverage_test()] for a forecast held as an ensemble of draws.
#' @family goodness-of-fit tests
#' @author Max Moldovan, \email{max.moldovan@@adelaide.edu.au}
#' @export
rosenblatt_pit <- function(observed, mixture, order = NULL) {
  observed <- .rpit_check_observed(observed)
  n <- nrow(observed)
  d <- ncol(observed)
  order <- .rpit_check_order(order, d)

  # One shared law, or one law per row ----------------------------------------
  if (!is.list(mixture)) {
    stop("`mixture` must be a list.", call. = FALSE)
  }
  if (!is.null(names(mixture))) {
    law <- .rpit_factorise(mixture, d, order, where = "")
    pit <- .rpit_transform(observed[, order, drop = FALSE], law)
  } else {
    if (length(mixture) != n) {
      stop("`mixture` holds ", length(mixture), " laws but `observed` has ", n,
           " rows.", call. = FALSE)
    }
    pit <- matrix(0, n, d)
    for (i in seq_len(n)) {
      law <- .rpit_factorise(mixture[[i]], d, order,
                             where = paste0(" for observation ", i))
      pit[i, ] <- .rpit_transform(observed[i, order, drop = FALSE], law)
    }
  }

  # Columns back in the order of `observed` -----------------------------------
  out <- pit
  out[, order] <- pit
  dimnames(out) <- dimnames(observed)
  attr(out, "order") <- order
  out
}

# ---------------------------------------------------------------
# Internal: the transform
# ---------------------------------------------------------------

#' Rosenblatt transform of rows under one factorised mixture
#'
#' @param y Numeric `n x d` matrix, columns already in conditioning order.
#' @param law A list from `.rpit_factorise()`.
#' @returns Numeric `n x d` matrix in `[0, 1]`.
#' @noRd
#' @keywords internal
.rpit_transform <- function(y, law) {
  n <- nrow(y)
  d <- ncol(y)
  n_comp <- length(law$log_weights)
  z <- array(0, c(n, d, n_comp))
  for (k in seq_len(n_comp)) {
    z[, , k] <- t(backsolve(law$chol[[k]], t(y) - law$means[k, ],
                            transpose = TRUE))
  }

  # Log of component weight times density of the coordinates already seen
  log_w <- matrix(law$log_weights, n, n_comp, byrow = TRUE)
  out <- matrix(0, n, d)
  for (j in seq_len(d)) {
    z_j <- matrix(z[, j, ], n, n_comp)
    top <- do.call(pmax, lapply(seq_len(n_comp), function(k) log_w[, k]))
    w <- exp(log_w - top)
    out[, j] <- rowSums(w * stats::pnorm(z_j)) / rowSums(w)
    log_sd <- vapply(law$chol, function(r) log(r[j, j]), numeric(1L))
    log_w <- log_w + stats::dnorm(z_j, log = TRUE) -
      matrix(log_sd, n, n_comp, byrow = TRUE)
  }
  out[out > 1] <- 1
  out
}

# ---------------------------------------------------------------
# Internal: input checks
# ---------------------------------------------------------------

#' Check and coerce the observed outcomes
#'
#' @param observed Outcomes as supplied.
#' @returns Numeric matrix with finite entries.
#' @noRd
#' @keywords internal
.rpit_check_observed <- function(observed) {
  observed <- as.matrix(observed)
  if (!is.numeric(observed) || length(observed) == 0L) {
    stop("`observed` must be a numeric matrix with one outcome per row.",
         call. = FALSE)
  }
  if (!all(is.finite(observed))) {
    stop("`observed` contains missing or infinite values.", call. = FALSE)
  }
  observed
}

#' Check the conditioning order
#'
#' @param order Order as supplied, or `NULL`.
#' @param d Number of coordinates.
#' @returns Integer permutation of `1:d`.
#' @noRd
#' @keywords internal
.rpit_check_order <- function(order, d) {
  if (is.null(order)) return(seq_len(d))
  if (!is.numeric(order) || length(order) != d ||
        !identical(sort(as.numeric(order)), as.numeric(seq_len(d)))) {
    stop("`order` must be a permutation of 1:", d, ".", call. = FALSE)
  }
  as.integer(order)
}

#' Check one mixture and factorise its covariances in conditioning order
#'
#' @param law List with `weights`, `means` and `covs`.
#' @param d Number of coordinates.
#' @param order Integer permutation of `1:d`.
#' @param where Text naming the observation in error messages.
#' @returns List of `log_weights`, `means` (reordered) and `chol`, a list of
#'   upper-triangular factors.
#' @noRd
#' @keywords internal
.rpit_factorise <- function(law, d, order, where) {
  if (!is.list(law) || !all(c("weights", "means", "covs") %in% names(law))) {
    stop("`mixture`", where, " must have elements `weights`, `means` and ",
         "`covs`.", call. = FALSE)
  }
  weights <- law$weights
  means <- as.matrix(law$means)
  covs <- law$covs
  n_comp <- length(weights)
  if (!is.numeric(weights) || !is.numeric(means) || !is.numeric(covs) ||
        !all(is.finite(c(weights, means, covs)))) {
    stop("`mixture`", where, " must hold finite numbers only.", call. = FALSE)
  }
  if (n_comp == 0L || any(weights < 0) || abs(sum(weights) - 1) > 1e-8) {
    stop("`weights`", where, " must be non-negative and sum to 1.",
         call. = FALSE)
  }
  if (!identical(dim(means), c(n_comp, d))) {
    stop("`means`", where, " must be a ", n_comp, " x ", d, " matrix.",
         call. = FALSE)
  }
  if (!identical(dim(covs), c(d, d, n_comp))) {
    stop("`covs`", where, " must be a ", d, " x ", d, " x ", n_comp, " array.",
         call. = FALSE)
  }

  factors <- lapply(seq_len(n_comp), function(k) {
    s <- matrix(covs[, , k], d, d)
    # a fitted covariance is symmetric only up to rounding
    if (!isSymmetric(s, tol = 1e-8)) {
      stop("The covariance of component ", k, where, " is not symmetric.",
           call. = FALSE)
    }
    tryCatch(chol(s[order, order, drop = FALSE]), error = function(e) {
      stop("The covariance of component ", k, where,
           " is not positive definite.", call. = FALSE)
    })
  })
  list(log_weights = log(weights), means = means[, order, drop = FALSE],
       chol = factors)
}
