# overlap_fraction is the area shared by the two score distributions, computed
# as 1 minus the largest gap between their distribution functions.

overlap_of <- function(scores, treatment) {
  assess_overlap(scores, treatment)$overlap_fraction
}

test_that("two stray scores do not hide disjoint groups", {
  treatment <- rep(1:0, each = 100L)
  scores <- c(seq(0.90, 0.99, length.out = 99L), 0.02,
              seq(0.01, 0.10, length.out = 99L), 0.98)
  result <- assess_overlap(scores, treatment)
  # Above 0.10 lie 99 treated and 1 control of 100 each
  expect_equal(result$overlap_fraction, 0.02)
  expect_true(result$overlap_warning)
})

test_that("equal scores overlap fully and separated scores not at all", {
  treatment <- rep(1:0, each = 10L)
  expect_equal(overlap_of(rep(0.4, 20L), treatment), 1)
  expect_equal(overlap_of(rep(1:10 / 11, 2L), treatment), 1)
  expect_equal(overlap_of(ifelse(treatment == 1L, 0.8, 0.2), treatment), 0)
})

test_that("overlap matches a hand count with ties", {
  # Distribution functions at 0.2, 0.4, 0.6, 0.8: treated 0, 2/4, 3/4, 1;
  # control 1/4, 3/4, 1, 1. The largest gap is 1/4.
  scores <- c(0.4, 0.4, 0.6, 0.8, 0.2, 0.4, 0.4, 0.6)
  expect_equal(overlap_of(scores, rep(1:0, each = 4L)), 0.75)
})

test_that("overlap agrees with the shared area of two normal densities", {
  # Shared area of N(d, 1) and N(0, 1): 2 pnorm(-d / 2)
  p <- stats::ppoints(4000L)
  for (d in c(0.5, 1, 2)) {
    scores <- stats::plogis(c(stats::qnorm(p, d), stats::qnorm(p)))
    expect_equal(overlap_of(scores, rep(1:0, each = 4000L)),
                 2 * stats::pnorm(-d / 2), tolerance = 1e-3)
  }
})

test_that("overlap falls as treatment depends more on a confounder", {
  set.seed(11L)
  z <- stats::rnorm(2000L)
  u <- stats::runif(2000L)
  overlap <- vapply(c(0, 0.5, 1, 2, 3), function(slope) {
    score <- stats::plogis(slope * z)
    overlap_of(score, as.integer(u < score))
  }, numeric(1L))
  expect_true(all(diff(overlap) < 0))
})

test_that("the warning does not send users to DETT where all are treated", {
  poor <- assess_overlap(c(0.8, 0.9, 0.1, 0.2), c(1, 1, 0, 0))
  expect_output(print(poor), "could never be treated")
  expect_output(print(poor), "does not help where nearly every unit is treated")
})

test_that("a group without rows or a missing score stops", {
  expect_error(assess_overlap(c(0.2, 0.4), c(1, 1)), "both")
  expect_error(assess_overlap(c(0.2, NA), c(1, 0)), "missing")
  expect_error(assess_overlap(c(0.2, 0.4, 0.5), c(1, 0)), "length")
})
