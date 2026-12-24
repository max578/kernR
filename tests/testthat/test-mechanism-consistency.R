.mc_mitscherlich <- function(theta, X, t) {
  theta[3] + theta[1] * (1 - exp(-theta[2] * t))
}

test_that("the test recovers a mechanism-consistent continuous effect", {
  set.seed(1)
  n <- 120
  nrate <- runif(n, 0, 200)
  yield <- 1.1 + 4.2 * (1 - exp(-0.018 * nrate)) + rnorm(n, 0, 0.25)
  post <- cbind(ymax = rnorm(200, 4.2, 0.30),
                rate = rnorm(200, 0.018, 0.004),
                y0   = rnorm(200, 1.1, 0.15))

  res <- mechanism_consistency_test(post, .mc_mitscherlich, X = matrix(1, n, 1),
                   treatment = nrate, outcome = yield,
                   n_perm = 150, seed = 1)

  expect_s3_class(res, "mechanism_consistency_result")
  expect_identical(res$treatment_type, "continuous")
  expect_true(res$in_tail)
  expect_identical(res$decision, "mechanism_consistent_effect")
  expect_true(res$posterior_adequacy$ok)
})

test_that("the test returns no_effect on a flat outcome", {
  set.seed(2)
  n <- 120
  nrate <- runif(n, 0, 200)
  yield <- 2.5 + rnorm(n, 0, 0.30)            # no N effect in the data
  post <- cbind(ymax = rnorm(200, 4.2, 0.30),
                rate = rnorm(200, 0.018, 0.004),
                y0   = rnorm(200, 1.1, 0.15))

  res <- mechanism_consistency_test(post, .mc_mitscherlich, X = matrix(1, n, 1),
                   treatment = nrate, outcome = yield,
                   n_perm = 150, seed = 1)

  expect_false(res$in_tail)
  expect_identical(res$decision, "no_effect")
})

test_that("the posterior-adequacy guard flags an over-determined effect", {
  set.seed(3)
  n <- 120
  nrate <- runif(n, 0, 200)
  yield <- 1.1 + 4.2 * (1 - exp(-0.018 * nrate)) + rnorm(n, 0, 0.25)
  # A near-degenerate posterior pins the model-implied effect too precisely.
  post <- cbind(ymax = rnorm(200, 4.2, 1e-4),
                rate = rnorm(200, 0.018, 1e-6),
                y0   = rnorm(200, 1.1, 1e-4))

  expect_warning(
    res <- mechanism_consistency_test(post, .mc_mitscherlich, X = matrix(1, n, 1),
                     treatment = nrate, outcome = yield,
                     n_perm = 100, seed = 1),
    "over-determined"
  )
  expect_false(res$posterior_adequacy$ok)
  expect_true(res$posterior_adequacy$effect_cv < 0.02)
})

test_that("the test handles a binary treatment", {
  set.seed(4)
  n <- 160
  trt <- rbinom(n, 1, 0.5)
  y <- 1.0 + 1.5 * trt + rnorm(n, 0, 0.5)
  # Linear mechanism: theta = (effect, intercept).
  mech <- function(theta, X, t) theta[2] + theta[1] * t
  post <- cbind(effect = rnorm(200, 1.5, 0.25),
                intercept = rnorm(200, 1.0, 0.2))

  res <- mechanism_consistency_test(post, mech, X = matrix(1, n, 1),
                   treatment = trt, outcome = y,
                   n_perm = 150, seed = 1)

  expect_s3_class(res, "mechanism_consistency_result")
  expect_identical(res$treatment_type, "binary")
  expect_true(res$in_tail)
})

test_that("the test validates the posterior argument", {
  mech <- function(theta, X, t) theta[1] * t
  expect_error(
    mechanism_consistency_test(list(1, 2), mech, X = matrix(1, 4, 1),
              treatment = c(0, 1, 0, 1), outcome = rnorm(4)),
    "matrix or data.frame"
  )
})

test_that("print.mechanism_consistency_result returns its input invisibly", {
  set.seed(5)
  n <- 80
  nrate <- runif(n, 0, 200)
  yield <- 1.1 + 4.2 * (1 - exp(-0.018 * nrate)) + rnorm(n, 0, 0.25)
  post <- cbind(ymax = rnorm(150, 4.2, 0.30),
                rate = rnorm(150, 0.018, 0.004),
                y0   = rnorm(150, 1.1, 0.15))
  res <- mechanism_consistency_test(post, .mc_mitscherlich, X = matrix(1, n, 1),
                   treatment = nrate, outcome = yield,
                   n_perm = 80, seed = 1)

  expect_invisible(print(res))
})

# --- FX-9: mechanism-provenance grounding label (Independent Oracle Principle) -

test_that("the test labels an un-grounded verdict as ungrounded by default", {
  set.seed(1)
  n <- 120
  nrate <- runif(n, 0, 200)
  yield <- 1.1 + 4.2 * (1 - exp(-0.018 * nrate)) + rnorm(n, 0, 0.25)
  post <- cbind(ymax = rnorm(200, 4.2, 0.30),
                rate = rnorm(200, 0.018, 0.004),
                y0   = rnorm(200, 1.1, 0.15))

  # No mechanism_provenance: the verdict must be labelled, not confident.
  res <- mechanism_consistency_test(post, .mc_mitscherlich, X = matrix(1, n, 1),
                   treatment = nrate, outcome = yield, n_perm = 150, seed = 1)
  expect_identical(res$decision, "mechanism_consistent_effect")  # enum intact
  expect_identical(res$grounding, "ungrounded")
  expect_identical(res$verdict, "mechanism_consistent_effect [ungrounded]")
  expect_true(is.na(res$mechanism_provenance))
  expect_output(print(res), "verdict not grounded")
  res_old <- res
  res_old$grounding <- "[unverified]"
  expect_output(print(res_old), "verdict not grounded")

  # Declaring provenance grounds the verdict; the verdict string drops the tag.
  res2 <- mechanism_consistency_test(post, .mc_mitscherlich, X = matrix(1, n, 1),
                    treatment = nrate, outcome = yield, n_perm = 150, seed = 1,
                    mechanism_provenance = list(run_id = "pesto-123",
                                                apsim_version = "2026.5.8046.0"))
  expect_identical(res2$grounding, "grounded")
  expect_identical(res2$verdict, "mechanism_consistent_effect")
  expect_false(isTRUE(is.na(res2$mechanism_provenance)))
  # Grounding is pure metadata: the scientific decision is unchanged either way.
  expect_identical(res$decision, res2$decision)
})

test_that("taci_test() warns and returns a mechanism_consistency_result", {
  set.seed(1)
  n <- 60
  nrate <- runif(n, 0, 200)
  yield <- 1.1 + 4.2 * (1 - exp(-0.018 * nrate)) + rnorm(n, 0, 0.25)
  post <- cbind(ymax = rnorm(100, 4.2, 0.30),
                rate = rnorm(100, 0.018, 0.004),
                y0   = rnorm(100, 1.1, 0.15))

  expect_warning(
    res <- taci_test(post, .mc_mitscherlich, X = matrix(1, n, 1),
                     treatment = nrate, outcome = yield,
                     n_perm = 50, seed = 1),
    "deprecated"
  )
  expect_s3_class(res, "mechanism_consistency_result")
})

# Null, confounder check and baseline guard -----------------------------------

# Confounder z explains `share` of the treatment variance. The mechanism holds
# z through `X`.
.mc_confounded <- function(seed, share = 0.6, effect = 0) {
  n <- 200L
  set.seed(seed)
  z <- stats::rnorm(n)
  t <- sqrt(share) * z + sqrt(1 - share) * stats::rnorm(n)
  list(
    posterior = cbind(stats::rnorm(100L, 0, 0.1), stats::rnorm(100L, 0, 0.1)),
    mechanism = function(theta, X, t) theta[1L] + theta[2L] * t + X[, 1L],
    X = cbind(z),
    treatment = t,
    outcome = z + effect * t + stats::rnorm(n),
    confounders = cbind(z),
    n_perm = 99L,
    seed = 1L
  )
}

# The treatment effect of the mechanism and of the data differs with z.
.mc_interaction <- function(seed) {
  args <- .mc_confounded(seed)
  args$treatment <- args$treatment + 2
  args$mechanism <- function(theta, X, t) {
    theta[1L] + X[, 1L] + (theta[2L] - 0.4) * t * X[, 1L]
  }
  args$outcome <- args$outcome - 0.4 * args$treatment * args$X[, 1L]
  args
}

test_that("the default null keeps the effect of the confounders", {
  rejected <- vapply(
    1:40,
    function(i) {
      args <- .mc_confounded(i, share = 0.8)
      suppressWarnings(do.call(mechanism_consistency_test, args))$p_h0 <= 0.05
    },
    logical(1L)
  )
  # 5% expected (8 or more of 40 has probability 0.0007), 39% with the
  # withdrawn null
  expect_lte(sum(rejected), 7L)
  args <- .mc_confounded(1L)
  res <- suppressWarnings(do.call(mechanism_consistency_test, args))
  expect_identical(res$h0_mode, "model_without_treatment")
})

test_that("permute_within_model stops and names the null to use", {
  args <- c(.mc_confounded(1L), h0_mode = "permute_within_model")
  expect_error(
    do.call(mechanism_consistency_test, args),
    "model_without_treatment",
    class = "kernR_permute_within_model_withdrawn"
  )
})

test_that("a missing confounder effect declines the verdict", {
  args <- .mc_confounded(2L)
  args$mechanism <- function(theta, X, t) theta[1L] + theta[2L] * t
  expect_warning(
    res <- do.call(mechanism_consistency_test, args),
    "depends on the confounders"
  )
  expect_false(res$confounder_check$ok)
  expect_lte(res$confounder_check$p_value, 0.05)
  expect_s3_class(res, "kernR_abstention")

  printed <- paste(utils::capture.output(print(res)), collapse = " ")
  expect_match(printed, res$confounder_check$reason, fixed = TRUE)
  summary <- as_orchestra_manifest(res)@summary
  expect_true(summary$abstained)
  expect_match(
    summary$abstain_reason,
    res$confounder_check$reason,
    fixed = TRUE
  )
})

test_that("the confounder check is silent when the mechanism holds them", {
  args <- .mc_confounded(3L, effect = 0.9)
  expect_no_warning(res <- do.call(mechanism_consistency_test, args))
  expect_true(res$confounder_check$ok)
  expect_false(inherits(res, "kernR_abstention"))

  args$confounders <- NULL
  expect_identical(
    do.call(mechanism_consistency_test, args)$confounder_check,
    list(ok = NA, p_value = NA_real_, reason = NA_character_)
  )
})

test_that("a curved effect of a few dose levels is no missing confounder", {
  flagged <- vapply(
    1:40,
    function(i) {
      set.seed(i)
      z <- stats::rnorm(200L)
      dose <- as.numeric(cut(z + stats::rnorm(200L), c(-Inf, -1, 0, 1, Inf)))
      residual <- 3 * (dose - 2.5)^2 / 2.25 + stats::rnorm(200L)
      !.mc_confounder_check(residual, dose, z)$ok
    },
    logical(1L)
  )
  # 5% expected; 8 or more of 40 has probability 0.0007
  expect_lte(sum(flagged), 7L)
})

test_that("the confounder check accepts tied and exactly fitted data", {
  set.seed(4L)
  zeros <- c(rep(0, 120L), stats::runif(80L))
  noise <- stats::rnorm(200L)
  expect_no_warning(check <- .mc_confounder_check(noise, zeros, zeros^2))
  expect_type(check$ok, "logical")
  expect_identical(
    .mc_confounder_check(numeric(200L), noise, zeros)$ok,
    NA
  )
})

test_that("a default baseline that matters declines the verdict", {
  args <- .mc_interaction(5L)
  expect_warning(
    res <- do.call(mechanism_consistency_test, args),
    "untreated level",
    class = "kernR_baseline_not_set"
  )
  expect_true(res$confounder_check$ok)
  expect_false(res$baseline_check$ok)
  expect_s3_class(res, "kernR_abstention")
  printed <- paste(utils::capture.output(print(res)), collapse = " ")
  expect_match(printed, res$baseline_check$reason, fixed = TRUE)
  expect_match(
    as_orchestra_manifest(res)@summary$abstain_reason,
    res$baseline_check$reason,
    fixed = TRUE
  )
})

test_that("the baseline guard is silent when the baseline cannot mislead", {
  args <- .mc_interaction(5L)
  given <- do.call(mechanism_consistency_test, c(args, baseline = 0))
  expect_true(given$baseline_check$ok)

  args$confounders <- NULL
  expect_true(do.call(mechanism_consistency_test, args)$baseline_check$ok)

  additive <- do.call(mechanism_consistency_test, .mc_confounded(6L))
  expect_true(additive$baseline_check$ok)
  expect_lt(additive$baseline_check$spread, 1e-8)
})

test_that("a two-valued treatment takes its levels from the data", {
  set.seed(7L)
  t <- rep(1:2, 40L)
  y <- 2 * log(t) + stats::rnorm(80L)
  post <- cbind(stats::rnorm(200L, 2, 0.3))
  test <- function(mechanism, treatment) {
    mechanism_consistency_test(
      post,
      mechanism,
      X = matrix(1, 80L),
      treatment = treatment,
      outcome = y,
      n_perm = 99L,
      seed = 1L
    )
  }
  coded_12 <- test(function(theta, X, t) theta[1L] * log(t), t)
  coded_01 <- test(function(theta, X, t) theta[1L] * log(t + 1), t - 1)
  expect_equal(coded_12$baseline, 1)
  expect_equal(coded_01$baseline, 0)
  same <- c("observed_statistic", "p_h0", "h0_ref", "h1_ref")
  expect_equal(coded_12[same], coded_01[same])
  expect_equal(coded_12$posterior_adequacy, coded_01$posterior_adequacy)
})

test_that("print() and tidy() name the null", {
  res <- do.call(mechanism_consistency_test, .mc_confounded(3L))
  expect_output(print(res), "H0 null: model_without_treatment")
  expect_identical(tidy(res)$h0_mode, "model_without_treatment")
})
