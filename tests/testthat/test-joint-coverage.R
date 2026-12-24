# test-joint-coverage.R -- joint (multivariate) calibration diagnostic.
#
# joint_coverage_test() tests calibration of the ensemble's *dependence
# structure*, not just its margins. The headline property -- and the reason it
# exists -- is that band-depth catches a correlation-only miscalibration that
# the marginal coverage_test() is blind to; that differentiator is pinned here
# alongside null calibration, the dispersion-direction readings, and validation.

chol2 <- function(rho) chol(matrix(c(1, rho, rho, 1), 2L))

test_that("the differentiator: band-depth catches correlation-only error that marginal misses", {
  set.seed(7)
  # Identical standard-normal margins; ensemble independent, obs correlated.
  obs <- matrix(stats::rnorm(300L), ncol = 2L) %*% chol2(0.9)
  ens <- matrix(stats::rnorm(4000L), ncol = 2L)

  marginal <- coverage_test(ens, obs, alpha = 0.05)
  joint    <- joint_coverage_test(ens, obs, prerank = "band_depth",
                                  alpha = 0.05, seed = 7L)

  expect_false(marginal$reject)         # margins match -> marginal is blind
  expect_true(joint$reject)             # dependence wrong -> joint catches it
})

test_that("under-dispersion is detected with the correct direction per pre-rank", {
  set.seed(2)
  obs <- matrix(stats::rnorm(300L), ncol = 2L)
  ens <- matrix(stats::rnorm(4000L, sd = 0.5), ncol = 2L)   # too tight

  bd <- joint_coverage_test(ens, obs, prerank = "band_depth", seed = 2L)
  av <- joint_coverage_test(ens, obs, prerank = "average", seed = 2L)

  expect_true(bd$reject)
  expect_lt(bd$mean_rank, 0.45)                 # slope: obs outlying
  expect_match(bd$verdict, "under-dispersed")

  expect_true(av$reject)
  expect_gt(av$dispersion_ratio, 1.1)           # U-shape: var inflated
  expect_match(av$verdict, "under-dispersed")
})

test_that("a correctly correlated ensemble is judged calibrated", {
  set.seed(3)
  ch <- chol2(0.8)
  obs <- matrix(stats::rnorm(300L), ncol = 2L) %*% ch
  ens <- matrix(stats::rnorm(6000L), ncol = 2L) %*% ch
  fit <- joint_coverage_test(ens, obs, prerank = "band_depth", seed = 3L)
  expect_false(fit$reject)
  expect_match(fit$verdict, "calibrated")
})

test_that("results are reproducible with seed and vary the rank tie-breaking otherwise", {
  set.seed(4)
  obs <- matrix(stats::rnorm(200L), ncol = 2L) %*% chol2(0.5)
  ens <- matrix(stats::rnorm(3000L), ncol = 2L)
  f1 <- joint_coverage_test(ens, obs, seed = 11L)
  f2 <- joint_coverage_test(ens, obs, seed = 11L)
  expect_identical(f1$ranks, f2$ranks)
  expect_identical(f1$calibration$p_value, f2$calibration$p_value)
})

test_that("the object class and fields are well-formed", {
  set.seed(5)
  obs <- matrix(stats::rnorm(160L), ncol = 2L)
  ens <- matrix(stats::rnorm(2000L), ncol = 2L)
  fit <- joint_coverage_test(ens, obs, seed = 5L)
  expect_s3_class(fit, "joint_coverage_test")
  expect_identical(fit$prerank, "band_depth")
  expect_length(fit$ranks, nrow(obs))
  expect_true(all(fit$ranks >= 1L & fit$ranks <= nrow(ens) + 1L))
  expect_s3_class(fit$coverage, "data.frame")
  expect_true(is.finite(fit$mean_rank) && is.finite(fit$dispersion_ratio))
})

test_that("input validation guards dimension, observed, and inherited checks", {
  ens1 <- matrix(stats::rnorm(200L), ncol = 1L)             # single output
  obs1 <- matrix(stats::rnorm(20L), ncol = 1L)
  expect_error(joint_coverage_test(ens1, obs1), "at least 2 output dimensions")

  ens <- matrix(stats::rnorm(200L), ncol = 2L)
  expect_error(joint_coverage_test(ens), "observed")           # missing observed
  expect_error(
    joint_coverage_test(ens, matrix(stats::rnorm(30L), ncol = 3L)),
    "same number of columns"                                   # inherited check
  )
  expect_error(
    joint_coverage_test(matrix(stats::rnorm(8L), ncol = 2L),
                        matrix(stats::rnorm(4L), ncol = 2L)),
    "at least 10 draws"                                        # inherited check
  )
})

test_that("Type-I error rate stays near the nominal level under the null", {
  skip_on_cran()
  set.seed(99)
  alpha <- 0.1
  n_trials <- 80L
  rej_bd <- rej_av <- logical(n_trials)
  for (t in seq_len(n_trials)) {
    obs <- matrix(stats::rnorm(120L), ncol = 2L)
    ens <- matrix(stats::rnorm(1600L), ncol = 2L)
    rej_bd[t] <- joint_coverage_test(ens, obs, prerank = "band_depth",
                                     alpha = alpha)$reject
    rej_av[t] <- joint_coverage_test(ens, obs, prerank = "average",
                                     alpha = alpha)$reject
  }
  expect_lt(mean(rej_bd), alpha + 0.12)
  expect_lt(mean(rej_av), alpha + 0.12)
})

# pesto_ensemble_manifest dispatch --------------------------------------------

test_that("the manifest method dispatches via the registered S7 alias (K1)", {
  skip_if_not_installed("PESTO")
  set.seed(9)
  n <- 300L
  outputs <- data.frame(
    real_name = paste0("r", seq_len(n)),
    o1 = stats::rnorm(n), o2 = stats::rnorm(n)
  )
  params <- data.frame(real_name = paste0("r", seq_len(n)),
                       p1 = stats::rnorm(n))
  m <- PESTO::pesto_ensemble_manifest(
    run_id = "jcov", params = params, outputs = outputs,
    weights = c(o1 = 1, o2 = 1), obs_target = c(o1 = 0, o2 = 0),
    data_hash = "sha256:test", pesto_version = "0.4.1",
    timestamp = Sys.time(), method = "ies_callback",
    noptmax = 3L, lambda_schedule = c(1, 1, 1),
    fidelity = list(type = "multifidelity", final_level = 1L, n_levels = 2L)
  )
  obs <- matrix(stats::rnorm(40L), ncol = 2L)
  fit <- joint_coverage_test(m, observed = obs, seed = 9L)
  expect_s3_class(fit, "joint_coverage_test")
  expect_equal(fit$pesto_metadata$run_id, "jcov")
})

# Tied outputs ----------------------------------------------------------------

test_that("tied outputs hold the level with the seed of the data", {
  p <- vapply(
    seq_len(100L),
    function(i) {
      set.seed(i)
      ens <- matrix(stats::rbinom(400L, 1L, 0.3), ncol = 2L)
      obs <- matrix(stats::rbinom(400L, 1L, 0.3), ncol = 2L)
      c(
        joint_coverage_test(ens, obs, seed = i)$calibration$p_value,
        joint_coverage_test(
          ens,
          obs,
          prerank = "average",
          seed = i
        )$calibration$p_value
      )
    },
    numeric(2L)
  )
  # 5% expected; 15 or more of 100 has probability 0.0001
  expect_true(all(rowSums(p <= 0.05) <= 14L))
})

test_that("ranks of tied outputs lie between their strict and weak counts", {
  set.seed(10L)
  ens <- matrix(stats::rpois(300L, 3), ncol = 3L)
  obs <- matrix(stats::rpois(90L, 4), ncol = 3L)
  r <- apply(rbind(ens, obs), 2L, rank)
  score <- list(
    average = rowSums(r),
    band_depth = rowSums((r - 1) * (nrow(r) - r))
  )
  for (prerank in names(score)) {
    of_draws <- score[[prerank]][1:100]
    of_obs <- score[[prerank]][101:130]
    below <- vapply(of_obs, function(s) sum(of_draws < s), integer(1L))
    not_above <- vapply(of_obs, function(s) sum(of_draws <= s), integer(1L))
    ranks <- joint_coverage_test(ens, obs, prerank = prerank, seed = 1L)$ranks
    expect_type(ranks, "integer")
    expect_true(all(ranks >= below + 1L & ranks <= not_above + 1L))
  }
})

test_that("a biased forecast of counts is detected with its direction", {
  set.seed(11L)
  ens <- matrix(stats::rpois(400L, 5), ncol = 2L)
  obs <- matrix(stats::rpois(400L, 3), ncol = 2L)
  fit <- joint_coverage_test(ens, obs, prerank = "average", seed = 1L)
  expect_true(fit$reject)
  expect_match(fit$verdict, "too high")
})

test_that("ranks of tied outputs follow the seed or the caller's stream", {
  set.seed(12L)
  ens <- matrix(stats::rpois(400L, 3), ncol = 2L)
  obs <- matrix(stats::rpois(100L, 3), ncol = 2L)
  seeded <- function(s) joint_coverage_test(ens, obs, seed = s)$ranks
  expect_identical(seeded(1L), seeded(1L))
  expect_false(identical(seeded(1L), seeded(2L)))

  unseeded <- function(s) {
    set.seed(s)
    joint_coverage_test(ens, obs)$ranks
  }
  expect_identical(unseeded(1L), unseeded(1L))
  expect_false(identical(unseeded(1L), unseeded(2L)))
})
