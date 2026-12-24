# conditional-calibration.R -- conditional calibration test for predictive
# distributions and probabilities.
#
# conditional_calibration_test() asks whether a predictive model is right at
# every covariate value: the probability integral transform U = F^(Y | X) is
# uniform and independent of X. One kernel U-statistic, the squared MMD under a
# product kernel between the law of (U, X) and Uniform(0, 1) x P_X, tests both
# at once; the uniform side is centred in closed form. For a binary outcome the
# same template uses the residual y - p^(x). The null is a Rademacher wild
# bootstrap (Chwialkowski, Sejdinovic & Gretton, 2014) through the engine that
# ksd_test() uses. A matrix of multivariate transform values uses the product
# kernel over its columns.

#' Conditional calibration test for a predictive model
#'
#' Tests whether a predictive model is calibrated at every covariate value, not
#' only on average. A predictive distribution \eqn{\hat F(\cdot \mid x)} is
#' conditionally calibrated when \eqn{U = \hat F(Y \mid X)} is uniform on
#' \eqn{(0, 1)} and independent of \eqn{X}. A probability \eqn{\hat p(x)} for a
#' binary outcome is conditionally calibrated when
#' \eqn{E[Y - \hat p(X) \mid X] = 0}, which is strong calibration in Van Calster
#' et al. (2016). One statistic tests the whole hypothesis. For a multivariate
#' outcome, pass the matrix returned by [rosenblatt_pit()].
#'
#' @details
#' For a continuous or count outcome the statistic is
#' \deqn{S = \frac{1}{n(n-1)} \sum_{i \ne j} k_X(x_i, x_j)\, g(U_i, U_j),}
#' where \eqn{k_X} is `kernel_x` on the covariates standardised by column and
#' \eqn{g} is a Gaussian kernel on \eqn{[0, 1]} centred against the uniform
#' law, \eqn{g(u, u') = k_U(u, u') - m(u) - m(u') + c} with
#' \eqn{m(u) = E\,k_U(u, V)} and \eqn{c = E\,k_U(V, V')} for independent
#' uniform \eqn{V, V'}, both in closed form. The bandwidth of \eqn{k_U} is fixed
#' at \eqn{1 - 2^{-1/2}}, the median distance between two uniform draws. The
#' population value of \eqn{S} is the squared maximum mean discrepancy, under
#' the product kernel, between the joint distribution of \eqn{(U, X)} and the
#' product of the uniform distribution with the distribution of \eqn{X}. With a
#' characteristic `kernel_x`, such as the default, it is zero if and only if
#' \eqn{U} is uniform given \eqn{X}. For a binary outcome \eqn{g} is replaced by
#' \eqn{(y_i - \hat p_i)(y_j - \hat p_j)}.
#'
#' Under the null \eqn{S} is a degenerate U-statistic, and p-values come from a
#' Rademacher wild bootstrap. The result also holds the same statistic with
#' \eqn{k_X \equiv 1} (`marginal`), which tests calibration on average. A
#' forecast can pass the marginal test and fail the conditional one. With
#' `covariates = NULL` only the marginal test is run, and it is returned as
#' `statistic` and `p_value`.
#'
#' For a matrix of transform values with \eqn{d} columns, \eqn{k_U} is the
#' product of the Gaussian kernels over the columns, with the same bandwidth for
#' each, centred against the uniform distribution on the unit cube. The marginal
#' test then checks that the columns are uniform and independent of each other.
#'
#' There are three kinds of input:
#' \describe{
#'   \item{`"draws"`}{An `n x M` matrix whose row `i` holds \eqn{M} draws from
#'     \eqn{\hat F(\cdot \mid x_i)}. The function computes the randomised
#'     probability integral transform
#'     \eqn{U_i = (L_i + W_i (E_i + 1)) / (M + 1)}, with \eqn{L_i} draws below
#'     \eqn{y_i}, \eqn{E_i} draws equal to it and \eqn{W_i \sim} Uniform(0, 1).
#'     It is exactly uniform under the null for any \eqn{M}, ties included
#'     (Czado, Gneiting & Held, 2009). Use this input for counts and other
#'     discrete outcomes.}
#'   \item{`"pit"`}{Transform values already computed: a vector, or for a
#'     multivariate outcome the `n x d` matrix from [rosenblatt_pit()]. A matrix
#'     needs `type = "pit"` stated. Ties within a column inside
#'     \eqn{(0, 1)} are an error. They point to a discrete outcome, which needs
#'     `"draws"`, or to rounded values. Ties at exactly 0 or 1 are allowed,
#'     because floating-point rounding can produce them.}
#'   \item{`"binary"`}{A vector of predicted probabilities in \eqn{(0, 1)}, with
#'     `observed` in \{0, 1\}.}
#' }
#'
#' @section Assumptions:
#' The null hypothesis is that the fitted forecast, with its parameter values
#' held fixed, is calibrated at every covariate value (as in Giacomini & White,
#' 2006). A correctly specified model fitted on few rows can fail it, because
#' its estimates are off. With `gradient` and `vcov` the null hypothesis is
#' instead that the model is calibrated at its true parameter values (West,
#' 1996). The observations must be
#' independent of each other and of the data the forecast was fitted on. The bootstrap does not allow for serial dependence.
#' Do not test a forecast on its own training rows. The test then rejects far
#' less often than the nominal level: a correctly specified forecast was never
#' rejected at the 5% level in 3000 simulated data sets.
#'
#' Memory use grows as \eqn{n^2} and is at least 2.4 GB at \eqn{n = 10^4}. For a
#' larger test set, use a random subsample.
#'
#' @section Size of the training set:
#' Without `gradient` and `vcov`, fit the forecast on at least 30 times as many
#' rows as you test it on. The test then makes no correction for estimated
#' parameters. With less training data it
#' also detects their estimation error, and a rejection can mean either that the
#' forecast is miscalibrated or that it was fitted on too few rows.
#'
#' The table gives the rejection rate at `alpha = 0.05` for correctly specified
#' forecasts in simulation, fitted and tested on separate rows. Each row of the
#' table pools 12 settings of 1000 data sets: two normal, one Poisson and one
#' logistic design, each at 100, 500 and 2000 test rows. The forecasts had two
#' to five fitted parameters.
#'
#' \tabular{rrr}{
#'   Training rows per test row \tab Rejected (%) \tab Monte Carlo 95% interval \cr
#'   1 \tab 17.1 \tab 16.4 to 17.8 \cr
#'   3 \tab 8.8 \tab 8.3 to 9.3 \cr
#'   10 \tab 6.2 \tab 5.8 to 6.6 \cr
#'   30 \tab 5.5 \tab 5.1 to 5.9 \cr
#'   100 \tab 5.3 \tab 4.9 to 5.7
#' }
#'
#' At a ratio of 30 a small excess of about half a percentage point remains. The
#' highest rate in any one setting was 6.6%, which is not unusual for the
#' largest of 12 rates estimated from 1000 data sets each. At a ratio of 100 the
#' highest was 6.2%. The rate changed with the ratio and showed no trend with
#' the number of test rows. West (1996) shows that the ratio has the same role
#' for sample means computed from out-of-sample forecasts. Flexible learners
#' were not simulated and may need a larger ratio.
#'
#' Fitted Gaussian mixtures tested through [rosenblatt_pit()] were simulated at
#' 30 training rows per test row only. Correctly specified mixtures of two
#' components in two dimensions (11 parameters) and three components in three
#' dimensions (29 parameters) were rejected at the 5% level in 4.4% to 6.1% of
#' 1000 data sets, at 100, 500 and 2000 test rows. The fits started from the true
#' parameter values, so the rates do not cover a fit stuck in a poor local
#' optimum.
#'
#' @section Correcting for estimated parameters:
#' When the forecast comes from a parametric model fitted on other rows, pass
#' `gradient` and `vcov` to allow for the error in the fitted parameters. Each
#' bootstrap replicate then adds a normal draw of that error, carried through
#' the gradient to first order, to the bootstrap distribution. Nothing is
#' refitted, and a replicate costs about as much as without the correction.
#'
#' The fitted parameters must be approximately normal with covariance `vcov`,
#' and the forecast differentiable in them. Use a robust (sandwich) covariance
#' if the model may be misspecified. In simulation with the designs of the
#' table above, correctly specified forecasts were rejected at the 5% level in
#' 5.0%, 5.1% and 4.8% of data sets with 1, 3 and 10 training rows per test
#' row, pooled over 12, 12 and 8 settings (a ratio of 10 was not run at 2000
#' test rows). No single setting exceeded 6.6%. With 500 test rows, the
#' logistic forecast described under Power was rejected in 36% of data sets
#' when fitted on 3 times as many rows with the correction, and in 59% when
#' fitted on 100 times as many rows without it. A larger training set still
#' gives more power.
#'
#' The correction covers `type = "pit"` with one column and `type = "binary"`.
#' For a count outcome, pass a randomised PIT `F(y - 1) + w f(y)` and its
#' gradient with the uniform draw `w` held fixed, as in the Poisson design.
#' For predictive draws, compute the PIT and its gradient from the model and
#' pass them with `type = "pit"`. The correction was not simulated for
#' flexible learners, whose fitted parameters need not be approximately
#' normal.
#'
#' @section Power:
#' A small test set has little power. In simulation, a logistic forecast that
#' omits a quadratic term was rejected in 11%, 59% and 100% of 500 data sets at
#' 100, 500 and 2000 test rows, when fitted on 100 times as many rows as it was
#' tested on. With a separate training set of the same size as the test set the
#' rates were 26%, 64% and 100%, part of which is the over-rejection described
#' above.
#'
#' For a two-dimensional Gaussian mixture tested through [rosenblatt_pit()], with
#' known parameters, a forecast with the signs of the correlations reversed was
#' rejected in 99% of 500 data sets at 100 test rows. A forecast with covariances
#' 0.64 times the true ones was rejected in 25%, 98% and 100% at 100, 500 and 2000
#' test rows.
#'
#' @section Relation to other calibration tests:
#' Econometric specification tests ask a closely related question, whether a
#' parametric model for the conditional distribution is correct, and account for
#' its estimated parameters (Andrews, 1997; Zheng, 2000; Delgado & Stute, 2008).
#' The test of Delgado & Stute also works with the probability integral
#' transform and the covariate. \eqn{S} is a kernel analogue of the Cramér-von
#' Mises statistic of their empirical process, before its correction for
#' estimated parameters. It accepts several covariates and needs only transform
#' values or predictive draws.
#'
#' Zhao et al. (2021) test the same hypothesis by estimating the conditional
#' distribution of the transform by regression, an approach that Dey et al.
#' (2022) extend to local diagnostics. The kernel calibration error of Widmann
#' et al. (2021) compares joint distributions in the same way but conditions on
#' the predicted distribution. The two hypotheses coincide when distinct
#' covariate values always yield distinct predictions. For a binary outcome
#' \eqn{S} is the kernel conditional moment statistic of Muandet et al. (2020)
#' with the residual \eqn{y - \hat p(x)}. Their p-values come from a multinomial
#' bootstrap and those here from a Rademacher wild bootstrap.
#'
#' @param x The forecast. An `n x M` numeric matrix of predictive draws for
#'   `type = "draws"`, a numeric vector of length `n` or `n x d` matrix of
#'   transform values for `type = "pit"`, or a numeric vector of predicted
#'   probabilities for `type = "binary"`.
#' @param observed Numeric vector of the `n` realised outcomes, in \{0, 1\}
#'   for `type = "binary"`. Must be `NULL` for `type = "pit"`, where the
#'   outcome is already inside the transform values.
#' @param covariates Numeric matrix, data frame or vector with `n` rows: the
#'   covariates the forecast conditions on. Each column is standardised, and a
#'   constant column is an error. `NULL` tests calibration on average only.
#' @param type Character. `"draws"`, `"pit"` or `"binary"`. A matrix `x` with
#'   more than one column implies `"draws"`. A vector `x` needs `type` stated.
#' @param kernel_x A [kernel_spec()] for the covariates. The default is a
#'   Gaussian kernel with the median-heuristic bandwidth on the standardised
#'   covariates.
#' @param n_boot Integer. Number of wild-bootstrap replicates for each of the
#'   conditional and the marginal null.
#' @param alpha Numeric in `(0, 1)`. Significance level for the verdict.
#' @param seed Integer or `NULL`. Random seed for the randomised transform and
#'   the bootstrap multipliers. With `type = "draws"` both use a random number
#'   stream derived from `seed`, separate from the one that `set.seed(seed)`
#'   starts, so `seed` may be the seed the data were made with. If you leave
#'   `seed` as `NULL` with `type = "draws"`, do not repeat the `set.seed()` call
#'   that made the data just before the test: the randomised transform would then
#'   use the random numbers that made the data, and a calibrated forecast can be
#'   rejected far too often.
#' @param gradient Numeric `n x p` matrix, or a vector for `p = 1`. Row `i`
#'   is the derivative, with respect to the `p` fitted parameters and at their
#'   estimates, of the PIT of test observation `i` with its outcome held fixed
#'   (`type = "pit"`), or of its predicted probability (`type = "binary"`).
#'   Columns follow the parameters in the order of `vcov`. The sign of the
#'   whole matrix does not change the result. `NULL` (the default) for no
#'   correction.
#' @param vcov Numeric `p x p` covariance matrix of the parameter estimates
#'   from the fit on the training rows, in the same parametrisation as the
#'   columns of `gradient`. `stats::vcov(fit)` suits a `glm()` fit. For an
#'   `lm()` fit it leaves out the residual standard deviation, which a normal
#'   PIT also depends on (see the examples). Pass both `gradient` and `vcov`,
#'   or neither. A zero matrix gives the uncorrected test.
#'
#' @returns An object of class `c("conditional_calibration_test",
#'   "kernel_test_result")`, a list with:
#'   \describe{
#'     \item{statistic, p_value}{The conditional statistic \eqn{S} and its
#'       wild-bootstrap p-value, or the marginal ones when `covariates` is
#'       `NULL`.}
#'     \item{null_distribution}{The `n_boot` bootstrap replicates.}
#'     \item{marginal}{List of `statistic`, `p_value` and `null_distribution`
#'       for the same statistic with \eqn{k_X \equiv 1}. `NULL` when
#'       `covariates` is `NULL`.}
#'     \item{estimation_corrected}{`TRUE` when `gradient` and `vcov` were
#'       passed.}
#'     \item{verdict}{`"miscalibrated"` when `p_value <= alpha`,
#'       `"not_rejected"` otherwise, and `"undetermined"` below the sample size
#'       at which the test's size was checked (100). An `"undetermined"` result
#'       also carries the `kernR_abstention` class.}
#'     \item{reject}{Logical, `p_value <= alpha`, or `NA` when `verdict` is
#'       `"undetermined"`.}
#'     \item{pit}{The transform values used (a matrix for a multivariate
#'       outcome), or for `type = "binary"` the residuals \eqn{y - \hat p}.}
#'     \item{type, n, n_permutations, alpha}{Inputs and sizes.
#'       `n_permutations` holds `n_boot`.}
#'     \item{kernel_x, kernel_u}{The kernels used. `kernel_x` is `NULL`
#'       when `covariates` is `NULL`, and `kernel_u` is `NULL` for
#'       `type = "binary"`.}
#'     \item{method, ess, weights, kernel_y, call}{Fields shared with other
#'       `kernel_test_result` objects, such as the result of [mmd_test()].}
#'   }
#'
#' @references
#' Andrews, D. W. K. (1997). A conditional Kolmogorov test. *Econometrica*,
#' 65(5), 1097-1128. \doi{10.2307/2171880}
#'
#' Chwialkowski, K., Sejdinovic, D., & Gretton, A. (2014). A wild bootstrap for
#' degenerate kernel tests. arXiv:1408.5404.
#'
#' Czado, C., Gneiting, T., & Held, L. (2009). Predictive model assessment for
#' count data. *Biometrics*, 65(4), 1254-1261.
#' \doi{10.1111/j.1541-0420.2009.01191.x}
#'
#' Delgado, M. A., & Stute, W. (2008). Distribution-free specification tests of
#' conditional models. *Journal of Econometrics*, 143(1), 37-55.
#' \doi{10.1016/j.jeconom.2007.08.006}
#'
#' Dey, B., Zhao, D., Andrews, B. H., Newman, J. A., Izbicki, R., & Lee, A. B.
#' (2022). Towards instance-wise calibration: Local amortized diagnostics and
#' reshaping of conditional densities. arXiv:2205.14568.
#'
#' Giacomini, R., & White, H. (2006). Tests of conditional predictive ability.
#' *Econometrica*, 74(6), 1545-1578. \doi{10.1111/j.1468-0262.2006.00718.x}
#'
#' Muandet, K., Jitkrittum, W., & Kübler, J. (2020). Kernel conditional moment
#' test via maximum moment restriction. *Proceedings of the 36th Conference on
#' Uncertainty in Artificial Intelligence*, PMLR 124, 41-50.
#'
#' Van Calster, B., Nieboer, D., Vergouwe, Y., De Cock, B., Pencina, M. J., &
#' Steyerberg, E. W. (2016). A calibration hierarchy for risk models was
#' defined: from utopia to empirical data. *Journal of Clinical Epidemiology*,
#' 74, 167-176. \doi{10.1016/j.jclinepi.2015.12.005}
#'
#' West, K. D. (1996). Asymptotic inference about predictive ability.
#' *Econometrica*, 64(5), 1067-1084. \doi{10.2307/2171956}
#'
#' Widmann, D., Lindsten, F., & Zachariah, D. (2021). Calibration tests beyond
#' classification. *International Conference on Learning Representations*.
#'
#' Zhao, D., Dalmasso, N., Izbicki, R., & Lee, A. B. (2021). Diagnostics for
#' conditional density models and Bayesian inference algorithms. *Proceedings
#' of the 37th Conference on Uncertainty in Artificial Intelligence*, PMLR 161,
#' 1830-1840.
#'
#' Zheng, J. X. (2000). A consistent test of conditional parametric
#' distributions. *Econometric Theory*, 16(5), 667-691.
#' \doi{10.1017/S026646660016503X}
#'
#' @examples
#' set.seed(1)
#' n <- 300L
#' x1 <- stats::rnorm(n)
#' y <- stats::rnorm(n, mean = x1, sd = exp(x1 / 2))
#'
#' # A forecast that is right at every x
#' u_good <- stats::pnorm(y, mean = x1, sd = exp(x1 / 2))
#' conditional_calibration_test(u_good, NULL, x1, type = "pit",
#'                              n_boot = 200L, seed = 1L)
#'
#' # Right on average, wrong at each x: constant spread
#' u_flat <- stats::pnorm(y, mean = x1, sd = stats::sd(y - x1))
#' res <- conditional_calibration_test(u_flat, NULL, x1, type = "pit",
#'                                     n_boot = 200L, seed = 1L)
#' res
#' res$marginal$p_value
#'
#' # Binary outcome
#' p <- stats::plogis(x1)
#' yb <- stats::rbinom(n, 1L, stats::plogis(x1 + 0.8 * x1^2))
#' conditional_calibration_test(p, yb, x1, type = "binary",
#'                              n_boot = 200L, seed = 1L)
#'
#' # A logistic model fitted on 300 other rows, corrected for its estimation
#' x_train <- stats::rnorm(n)
#' y_train <- stats::rbinom(n, 1L, stats::plogis(x_train))
#' fit <- stats::glm(y_train ~ x_train, family = stats::binomial())
#' p_fit <- stats::plogis(stats::coef(fit)[[1L]] + stats::coef(fit)[[2L]] * x1)
#' y_test <- stats::rbinom(n, 1L, stats::plogis(x1))
#' # d p / d (intercept, slope), one row per test row, columns as in vcov(fit)
#' conditional_calibration_test(p_fit, y_test, x1, type = "binary",
#'                              n_boot = 200L, seed = 1L,
#'                              gradient = p_fit * (1 - p_fit) * cbind(1, x1),
#'                              vcov = stats::vcov(fit))
#'
#' # A normal linear model: the PIT also depends on the standard deviation
#' y_train_n <- stats::rnorm(n, mean = x_train)
#' fit_n <- stats::lm(y_train_n ~ x_train)
#' sigma <- sqrt(mean(stats::residuals(fit_n)^2))
#' y_test_n <- stats::rnorm(n, mean = x1)
#' z <- (y_test_n - stats::coef(fit_n)[[1L]] - stats::coef(fit_n)[[2L]] * x1) /
#'   sigma
#' # d PIT / d (intercept, slope, log sigma); var(log sigma) is about 1 / (2 m)
#' grad_n <- -stats::dnorm(z) * cbind(1 / sigma, x1 / sigma, z)
#' vcov_n <- matrix(0, 3L, 3L)
#' vcov_n[1:2, 1:2] <- stats::vcov(fit_n)
#' vcov_n[3L, 3L] <- 1 / (2 * n)
#' conditional_calibration_test(stats::pnorm(z), NULL, x1, type = "pit",
#'                              n_boot = 200L, seed = 1L,
#'                              gradient = grad_n, vcov = vcov_n)
#'
#' @seealso [rosenblatt_pit()] for a multivariate outcome with a
#'   Gaussian-mixture forecast, [coverage_test()] and [joint_coverage_test()] for
#'   an ensemble shared by all observations, and [calibration_suite()] for slope and intercept of
#'   a point prediction.
#' @family goodness-of-fit tests
#' @author Max Moldovan, \email{max.moldovan@@adelaide.edu.au}
#' @export
conditional_calibration_test <- function(
  x,
  observed,
  covariates,
  type = c("draws", "pit", "binary"),
  kernel_x = kernel_spec(),
  n_boot = 1000L,
  alpha = 0.05,
  seed = NULL,
  gradient = NULL,
  vcov = NULL
) {
  cl <- match.call()
  type <- .cct_type(x, type, missing(type))
  if (missing(covariates)) {
    stop("`covariates` must be supplied. Pass `covariates = NULL` to test ",
         "calibration on average only.", call. = FALSE)
  }
  n <- if (is.null(covariates)) NROW(x) else NROW(covariates)
  covariates <- .cct_check_covariates(covariates, n)
  .cct_check_forecast(x, observed, type, n)
  n_boot <- .cct_check_scalars(n_boot, alpha)
  corr <- .cct_check_correction(gradient, vcov, x, type, n)
  # a zero vcov leaves the null as it is, and draws no zeta
  draw_zeta <- corr$corrected && any(corr$vcov != 0)

  if (identical(type, "draws")) {
    .fresh_stream(seed)
  } else if (!is.null(seed)) {
    set.seed(seed)
  }

  # Transform the forecast into U, or the binary residual ---------------------
  pit <- switch(
    type,
    draws = .randomised_pit(as.matrix(x), as.numeric(observed)),
    pit = if (is.matrix(x) && ncol(x) > 1L) {
      matrix(as.numeric(x), nrow(x), ncol(x))
    } else {
      as.numeric(x)
    },
    binary = as.numeric(observed) - as.numeric(x)
  )

  # Kernel matrices -----------------------------------------------------------
  if (identical(type, "binary")) {
    kernel_u <- NULL
    g_mat <- tcrossprod(pit)
  } else {
    kernel_u <- kernel_spec("rbf", bandwidth = .cct_h_u)
    g_mat <- .cct_centred_uniform_gram(pit, .cct_h_u)
  }

  # Statistics and wild-bootstrap nulls ---------------------------------------
  if (is.null(covariates)) {
    kernel_x <- NULL
    k_mat <- NULL
  } else {
    xs <- .cct_standardise(covariates)
    kernel_x <- resolve_bandwidth(kernel_x, xs)
    k_mat <- kernel_matrix(xs, kernel = kernel_x)
  }
  if (!draw_zeta) {
    main <- .cct_boot(if (is.null(k_mat)) g_mat else k_mat * g_mat, n_boot)
    marginal <- if (is.null(k_mat)) NULL else .cct_boot(g_mat, n_boot)
  } else {
    # RNG order: multipliers of the conditional null, then of the marginal
    # null, then one zeta per replicate shared by both
    eps_main <- .cct_multipliers(n, n_boot)
    eps_marg <- if (is.null(k_mat)) NULL else .cct_multipliers(n, n_boot)
    zeta <- matrix(stats::rnorm(n_boot * ncol(corr$gradient)), n_boot) %*%
      chol(corr$vcov)
    # d_mat = derivative of the transform value: the PIT, or the residual y - p
    d_mat <- if (identical(type, "binary")) -corr$gradient else corr$gradient
    g_der <- .cct_g_derivatives(pit, type)
    main <- if (is.null(k_mat)) {
      .cct_boot_corrected(g_mat, g_der$g01, g_der$g11, d_mat, eps_main, zeta)
    } else {
      .cct_boot_corrected(k_mat * g_mat, k_mat * g_der$g01, k_mat * g_der$g11,
                          d_mat, eps_main, zeta)
    }
    marginal <- if (is.null(k_mat)) {
      NULL
    } else {
      .cct_boot_corrected(g_mat, g_der$g01, g_der$g11, d_mat, eps_marg, zeta)
    }
  }

  # Verdict -------------------------------------------------------------------
  abstain <- n < .cct_min_n
  verdict <- if (abstain) {
    "undetermined"
  } else if (main$p_value <= alpha) {
    "miscalibrated"
  } else {
    "not_rejected"
  }

  out <- structure(
    list(
      statistic = main$statistic,
      p_value = main$p_value,
      method = if (is.null(covariates)) {
        "Marginal calibration"
      } else {
        "Conditional calibration"
      },
      n = n,
      n_permutations = n_boot,
      null_distribution = main$null_distribution,
      ess = NA_real_,
      weights = NULL,
      kernel_x = kernel_x,
      kernel_y = NULL,
      kernel_u = kernel_u,
      type = type,
      pit = pit,
      marginal = marginal,
      estimation_corrected = corr$corrected,
      verdict = verdict,
      reject = if (abstain) NA else main$p_value <= alpha,
      alpha = alpha,
      call = cl
    ),
    class = c("conditional_calibration_test", "kernel_test_result")
  )
  if (abstain) out <- .mark_kernR_abstention(out)
  out
}

#' @export
print.conditional_calibration_test <- function(x, ...) {
  cat("\n  ", x$method, " test (", x$type, ")\n\n", sep = "")
  cat("Statistic:  ", formatC(x$statistic, digits = 4L, format = "g"),
      ", p = ", formatC(x$p_value, digits = 4L, format = "f"),
      " (wild bootstrap, ", x$n_permutations, " replicates)\n", sep = "")
  if (isTRUE(x$estimation_corrected)) {
    cat("Null:       corrected for estimated parameters (gradient, vcov)\n")
  }
  if (!is.null(x$marginal)) {
    cat("Marginal:   ",
        formatC(x$marginal$statistic, digits = 4L, format = "g"),
        ", p = ", formatC(x$marginal$p_value, digits = 4L, format = "f"),
        " (same statistic, covariates ignored)\n", sep = "")
  }
  cat("N:          ", x$n, "\n", sep = "")
  if (is.matrix(x$pit)) cat("Dimension:  ", ncol(x$pit), "\n", sep = "")
  if (!is.null(x$kernel_x)) {
    cat("Kernel X:   ", x$kernel_x$type, sep = "")
    if (is.numeric(x$kernel_x$bandwidth)) {
      cat(" (bw = ", formatC(x$kernel_x$bandwidth, digits = 4L, format = "g"),
          ", standardised covariates)", sep = "")
    }
    cat("\n")
  }
  cat("Verdict:    ", x$verdict, "\n\n", sep = "")
  invisible(x)
}

# ---------------------------------------------------------------
# Internal: constants, transforms and kernel pieces
# ---------------------------------------------------------------

# Median distance between two independent Uniform(0, 1) draws.
.cct_h_u <- 1 - 2^(-1 / 2)

# Smallest sample size at which the test's size was checked.
.cct_min_n <- 100L

#' Randomised probability integral transform from predictive draws
#'
#' Returns `(L + W (E + 1)) / (M + 1)` per row, with `L` draws below and `E`
#' draws equal to the observation and `W` uniform. Exactly uniform when the
#' observation and the row's draws are exchangeable.
#'
#' @param draws Numeric `n x M` matrix of predictive draws.
#' @param observed Numeric vector of length `n`.
#' @returns Numeric vector of length `n` in `[0, 1]`.
#' @noRd
#' @keywords internal
.randomised_pit <- function(draws, observed) {
  n_below <- rowSums(draws < observed)
  n_equal <- rowSums(draws == observed)
  (n_below + stats::runif(length(observed)) * (n_equal + 1)) / (ncol(draws) + 1)
}

#' Gaussian kernel on the unit cube centred against the uniform law
#'
#' `k(u, u') - m(u) - m(u') + c` with `m(u) = E k(u, V)` and `c = E k(V, V')`
#' in closed form for `k(u, u') = exp(-|u - u'|^2 / (2 h^2))`. Both are
#' products over the coordinates of their one-dimensional forms.
#'
#' @param u Numeric `n x d` matrix in `[0, 1]`, or a vector for `d = 1`.
#' @param h Positive bandwidth, the same for every coordinate.
#' @returns Symmetric `n x n` matrix.
#' @noRd
#' @keywords internal
.cct_centred_uniform_gram <- function(u, h) {
  u <- as.matrix(u)
  sq_dist <- 0
  m <- 1
  for (j in seq_len(ncol(u))) {
    u_j <- u[, j]
    sq_dist <- sq_dist + outer(u_j, u_j, "-")^2
    m <- m * (h * sqrt(2 * pi) *
      (stats::pnorm((1 - u_j) / h) - stats::pnorm(-u_j / h)))
  }
  k_u <- exp(-sq_dist / (2 * h^2))
  c0 <- 2 * (h * sqrt(2 * pi) * (stats::pnorm(1 / h) - 0.5) -
    h^2 * (1 - exp(-1 / (2 * h^2))))
  k_u - outer(m, m, "+") + c0^ncol(u)
}

#' Statistic, wild-bootstrap null and p-value for one degenerate kernel matrix
#'
#' @param h_mat Square numeric matrix.
#' @param n_boot Number of bootstrap replicates.
#' @returns List of `statistic`, `p_value` and `null_distribution`.
#' @noRd
#' @keywords internal
.cct_boot <- function(h_mat, n_boot) {
  statistic <- .cct_ustat(h_mat)
  null_dist <- as.numeric(ksd_wild_bootstrap_cpp(h_mat, n_boot))
  list(statistic = statistic,
       p_value = .permutation_p_value(null_dist, statistic),
       null_distribution = null_dist)
}

#' Rademacher multipliers in the stream order of `ksd_wild_bootstrap_cpp()`
#'
#' The C++ bootstrap draws `n` multipliers per replicate, replicate by
#' replicate, as `-1` when `unif_rand() < 0.5`. Column `b` here holds the
#' multipliers of replicate `b` from the same stream.
#'
#' @param n,n_boot Sample size and number of replicates.
#' @returns Numeric `n x n_boot` matrix of `-1` and `1`.
#' @noRd
#' @keywords internal
.cct_multipliers <- function(n, n_boot) {
  matrix(ifelse(stats::runif(n * n_boot) < 0.5, -1, 1), n, n_boot)
}

#' First and mixed derivatives of the centred kernel in its second argument
#'
#' For `type = "pit"` with `k(u, v) = exp(-(u - v)^2 / (2 h^2))`:
#' `g01(u, v) = k(u, v) (u - v) / h^2 - m'(v)` with
#' `m'(v) = k(0, v) - k(1, v)`, and `g11(u, v) = k(u, v) (1 / h^2 - (u - v)^2 / h^4)`.
#' For `type = "binary"`, `g(r, r') = r r'`, so `g01(r, r') = r` and `g11 = 1`.
#' Entry `[i, j]` is the derivative at `(u_i, u_j)`; diagonals are kept here
#' and removed by the caller.
#'
#' @param u Numeric vector of transform values, or binary residuals.
#' @param type `"pit"` or `"binary"`.
#' @returns List of the `n x n` matrices `g01` and `g11`.
#' @noRd
#' @keywords internal
.cct_g_derivatives <- function(u, type) {
  n <- length(u)
  if (identical(type, "binary")) {
    return(list(g01 = matrix(u, n, n), g11 = matrix(1, n, n)))
  }
  h2 <- .cct_h_u^2
  diff_mat <- outer(u, u, "-")
  k_u <- exp(-diff_mat^2 / (2 * h2))
  m_prime <- exp(-u^2 / (2 * h2)) - exp(-(1 - u)^2 / (2 * h2))
  list(g01 = k_u * diff_mat / h2 - rep(m_prime, each = n),
       g11 = k_u * (1 / h2 - diff_mat^2 / h2^2))
}

#' Statistic and wild-bootstrap null corrected for estimated parameters
#'
#' Replicate `b` is
#' `(eps' H eps - tr H + 2 eps' C zeta + zeta' M zeta) / (n (n - 1))` with
#' `C = H01 D` and `M = D' H11 D`, both with the diagonal of `H01` and `H11`
#' removed. With `zeta = 0` it is the replicate of `.cct_boot()`.
#'
#' @param h_mat,h01,h11 Square `n x n` matrices: the kernel matrix and its
#'   derivatives, each already weighted by the covariate kernel.
#' @param d_mat Numeric `n x p` derivative of the transform values.
#' @param eps Numeric `n x n_boot` multipliers.
#' @param zeta Numeric `n_boot x p` parameter perturbations.
#' @returns List of `statistic`, `p_value` and `null_distribution`.
#' @noRd
#' @keywords internal
.cct_boot_corrected <- function(h_mat, h01, h11, d_mat, eps, zeta) {
  n <- nrow(h_mat)
  diag(h01) <- 0
  diag(h11) <- 0
  quad_eps <- colSums(eps * (h_mat %*% eps)) - sum(diag(h_mat))
  cross <- 2 * rowSums(crossprod(eps, h01 %*% d_mat) * zeta)
  quad_zeta <- rowSums((zeta %*% crossprod(d_mat, h11 %*% d_mat)) * zeta)
  null_dist <- (quad_eps + cross + quad_zeta) / (as.numeric(n) * (n - 1))
  statistic <- .cct_ustat(h_mat)
  list(statistic = statistic,
       p_value = .permutation_p_value(null_dist, statistic),
       null_distribution = null_dist)
}

#' U-statistic mean of the off-diagonal entries
#'
#' @param h_mat Square numeric matrix.
#' @returns Numeric scalar.
#' @noRd
#' @keywords internal
.cct_ustat <- function(h_mat) {
  n <- nrow(h_mat)
  (sum(h_mat) - sum(diag(h_mat))) / (as.numeric(n) * (n - 1))
}

#' Standardise covariate columns by mean and standard deviation
#'
#' @param covariates Numeric matrix.
#' @returns Numeric matrix of the same shape.
#' @noRd
#' @keywords internal
.cct_standardise <- function(covariates) {
  centred <- sweep(covariates, 2L, colMeans(covariates))
  sweep(centred, 2L, apply(covariates, 2L, stats::sd), "/")
}

# ---------------------------------------------------------------
# Internal: input checks
# ---------------------------------------------------------------

#' Resolve the input route from `x` and `type`
#'
#' @param x The forecast argument.
#' @param type The `type` argument.
#' @param type_missing Logical, whether `type` was left at its default.
#' @returns One of `"draws"`, `"pit"`, `"binary"`.
#' @noRd
#' @keywords internal
.cct_type <- function(x, type, type_missing) {
  is_mat <- is.matrix(x) && ncol(x) > 1L
  if (type_missing) {
    if (is_mat) return("draws")
    stop("A vector `x` needs `type` stated: \"pit\" for transform values or ",
         "\"binary\" for predicted probabilities.", call. = FALSE)
  }
  type <- match.arg(type, c("draws", "pit", "binary"))
  if (identical(type, "draws") && !is.matrix(x)) {
    stop("`type = \"draws\"` needs `x` as an n x M matrix of predictive draws.",
         call. = FALSE)
  }
  if (identical(type, "binary") && is_mat) {
    stop("`type = \"binary\"` needs `x` as a vector; a matrix of draws ",
         "uses `type = \"draws\"`.", call. = FALSE)
  }
  type
}

#' Check and coerce the covariates
#'
#' @param covariates Covariates as supplied, or `NULL`.
#' @param n Number of observations.
#' @returns Numeric matrix with at least 10 rows, no missing values and no
#'   constant column, or `NULL` when none were given.
#' @noRd
#' @keywords internal
.cct_check_covariates <- function(covariates, n) {
  if (n < 10L) {
    stop("At least 10 observations are required.", call. = FALSE)
  }
  if (is.null(covariates)) return(NULL)
  covariates <- as.matrix(covariates)
  if (!is.numeric(covariates)) {
    stop("`covariates` must be numeric.", call. = FALSE)
  }
  if (anyNA(covariates)) {
    stop("`covariates` contains missing values.", call. = FALSE)
  }
  const <- apply(covariates, 2L, function(col) all(col == col[1L]))
  if (any(const)) {
    stop("`covariates` column ", paste(which(const), collapse = ", "),
         " is constant; remove it.", call. = FALSE)
  }
  covariates
}

#' Check the forecast and outcome against the input route
#'
#' @param x The forecast.
#' @param observed The outcomes.
#' @param type The resolved input route.
#' @param n Number of observations expected.
#' @returns `NULL`, invisibly. Called for its errors.
#' @noRd
#' @keywords internal
.cct_check_forecast <- function(x, observed, type, n) {
  if (!is.numeric(x) || anyNA(x)) {
    stop("`x` must be numeric with no missing values.", call. = FALSE)
  }
  n_x <- if (is.matrix(x)) nrow(x) else length(x)
  if (n_x != n) {
    stop("`x` has ", n_x, " observations but `covariates` has ", n, ".",
         call. = FALSE)
  }
  if (identical(type, "pit")) {
    if (!is.null(observed)) {
      stop("For `type = \"pit\"` the outcome is inside the transform values; ",
           "pass `observed = NULL`.", call. = FALSE)
    }
    if (any(x < 0 | x > 1)) {
      stop("Transform values in `x` must lie in [0, 1].", call. = FALSE)
    }
    # Values at exactly 0 or 1 are a continuous CDF saturating in floating
    # point (pnorm() returns 1 beyond z of about 8.3), not a discrete outcome.
    tied <- vapply(seq_len(NCOL(x)), function(j) {
      u_j <- as.matrix(x)[, j]
      anyDuplicated(u_j[u_j > 0 & u_j < 1]) > 0L
    }, logical(1L))
    if (any(tied)) {
      stop("Tied transform values in `x` indicate a discrete outcome; pass the ",
           "predictive draws with `type = \"draws\"` instead.", call. = FALSE)
    }
    return(invisible(NULL))
  }
  if (is.null(observed) || !is.numeric(observed) || anyNA(observed)) {
    stop("`observed` must be numeric with no missing values.", call. = FALSE)
  }
  if (length(observed) != n) {
    stop("`observed` has length ", length(observed), " but there are ", n,
         " observations.", call. = FALSE)
  }
  if (identical(type, "binary")) {
    if (any(x <= 0 | x >= 1)) {
      stop("Predicted probabilities in `x` must lie strictly inside (0, 1).",
           call. = FALSE)
    }
    if (!all(observed %in% c(0, 1))) {
      stop("`observed` must be 0 or 1 for `type = \"binary\"`.", call. = FALSE)
    }
  }
  invisible(NULL)
}

#' Check `gradient` and `vcov` for the estimation correction
#'
#' @param gradient,vcov As in [conditional_calibration_test()].
#' @param x The forecast.
#' @param type The resolved input route.
#' @param n Number of observations.
#' @returns List of `corrected` (logical), `gradient` (an `n x p` matrix or
#'   `NULL`) and `vcov` (a `p x p` matrix or `NULL`).
#' @noRd
#' @keywords internal
.cct_check_correction <- function(gradient, vcov, x, type, n) {
  if (is.null(gradient) && is.null(vcov)) {
    return(list(corrected = FALSE, gradient = NULL, vcov = NULL))
  }
  if (is.null(gradient) || is.null(vcov)) {
    stop("Pass both `gradient` and `vcov`, or neither.", call. = FALSE)
  }
  if (identical(type, "draws") || (is.matrix(x) && ncol(x) > 1L)) {
    stop("The estimation correction covers `type = \"pit\"` with one column ",
         "and `type = \"binary\"`. For predictive draws, compute the PIT and ",
         "its gradient and pass them with `type = \"pit\"`.", call. = FALSE)
  }
  if (!is.numeric(gradient) || !all(is.finite(gradient))) {
    stop("`gradient` must be numeric with finite values.", call. = FALSE)
  }
  gradient <- if (is.matrix(gradient)) gradient else matrix(gradient, ncol = 1L)
  if (nrow(gradient) != n) {
    stop("`gradient` has ", nrow(gradient), " rows but there are ", n,
         " observations.", call. = FALSE)
  }
  p <- ncol(gradient)
  vcov <- as.matrix(vcov)
  if (!is.numeric(vcov) || !all(is.finite(vcov)) ||
      nrow(vcov) != p || ncol(vcov) != p) {
    stop("`vcov` must be a finite numeric ", p, " x ", p,
         " matrix, one row and column per column of `gradient`.", call. = FALSE)
  }
  # a covariance from solve() is asymmetric by rounding; chol() reads only
  # the upper triangle
  if (!isSymmetric(unname(vcov), tol = sqrt(.Machine$double.eps))) {
    stop("`vcov` must be symmetric.", call. = FALSE)
  }
  if (any(vcov != 0) &&
      min(eigen(vcov, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    stop("`vcov` must be positive definite, or zero for no correction.",
         call. = FALSE)
  }
  list(corrected = TRUE, gradient = unname(gradient), vcov = unname(vcov))
}

#' Check `n_boot` and `alpha`
#'
#' @param n_boot Number of bootstrap replicates.
#' @param alpha Significance level.
#' @returns `n_boot` as an integer.
#' @noRd
#' @keywords internal
.cct_check_scalars <- function(n_boot, alpha) {
  if (!is.numeric(n_boot) || length(n_boot) != 1L || n_boot < 1) {
    stop("`n_boot` must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a number in (0, 1).", call. = FALSE)
  }
  as.integer(n_boot)
}
