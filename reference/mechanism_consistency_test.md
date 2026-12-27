# Mechanism-consistency test

Tests whether an observed treatment effect is consistent with the effect
a calibrated mechanistic model predicts. Unlike a model-free causal
test, which asks only whether treatment and outcome are associated, it
anchors both the null and the alternative in a process model: the
reference distribution is built from the model's own
posterior-predictive draws. The verdict is three-way – the data are
consistent with the model-implied effect, the data show an effect the
model does not predict, or there is no detectable effect.

## Usage

``` r
mechanism_consistency_test(
  posterior,
  mechanism,
  X,
  treatment,
  outcome,
  confounders = NULL,
  density_ratio = "logistic",
  h0_mode = "model_without_treatment",
  treatment_type = c("auto", "binary", "continuous"),
  baseline = NULL,
  noise_sd = NULL,
  n_perm = 300L,
  alpha = 0.05,
  mechanism_provenance = NULL,
  posterior_provenance = NULL,
  seed = NULL
)
```

## Arguments

- posterior:

  A numeric matrix or data.frame of posterior parameter draws, one row
  per draw, columns in the order the `mechanism` expects. Typically the
  parameter ensemble of a fitted simulator (for example a PESTO IES
  posterior); any numeric draw matrix is accepted.

- mechanism:

  A function `mechanism(theta, X, t)` that, given one posterior draw
  `theta` (a numeric vector), a covariate matrix `X` (`n` by `p`), and a
  treatment vector `t` (length `n` or scalar), returns the model-implied
  mean outcome `E[Y]` as a length-`n` numeric vector.

- X:

  Numeric matrix of covariates, `n` rows. Use a single constant column
  when the mechanism has no covariate dependence.

- treatment:

  Numeric treatment vector of length `n`. Binary or continuous; the
  construction adapts via `treatment_type`.

- outcome:

  Numeric outcome vector of length `n`.

- confounders:

  Numeric matrix of backdoor confounders, or `NULL` (default) for the
  unadjusted statistic. When supplied, density-ratio weights break the
  backdoor path so an observational treatment is handled correctly. The
  mechanism must hold their effect on the outcome too (see *Check of the
  confounder effect*).

- density_ratio:

  Character density-ratio backend used for backdoor adjustment, passed
  to
  [`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md).
  Default is `"logistic"`.

- h0_mode:

  Character null construction. The only value is
  `"model_without_treatment"`: the outcome is simulated from the
  mechanism with every row at `baseline`, so the model keeps the effect
  of the covariates and has no treatment effect. The former default,
  `"permute_within_model"`, is withdrawn and stops with an error of
  class `"kernR_permute_within_model_withdrawn"`.

- treatment_type:

  Character. `"auto"` (default) calls a treatment with two or fewer
  distinct levels binary, otherwise continuous. Both contrast the lowest
  with the highest observed value, so a two-valued treatment may be
  coded 0 and 1, 1 and 2, or in any other way the mechanism understands.
  The type sets the default of `baseline`.

- baseline:

  Numeric. The untreated level, at which the mechanism is evaluated for
  the null. Defaults to the lower level of a binary treatment and to the
  mean of a continuous one. Set it for a dose, usually to `0`: see
  *Choice of the baseline*.

- noise_sd:

  Numeric observation-noise standard deviation for the model-implied
  draws, or `NULL` (default) to estimate it from the model residual at
  the posterior mean. The model residual is shape-correct for a
  saturating dose-response, where a treatment-only detrend would leave
  curvature and over-noise the reference band.

- n_perm:

  Integer number of model-implied reference replicates. Default is
  `300L`.

- alpha:

  Numeric significance level. Default is `0.05`.

- mechanism_provenance:

  Optional. A record of where the `mechanism`'s calibration came from
  (e.g. a PESTO manifest `run_id` + `apsim_version`, a citation, a
  fitted-model handle). The test builds its entire reference band from
  the `mechanism` and cannot itself verify the calibration corresponds
  to reality; supplying this declares the mechanism grounded. When
  `NULL` (the default), the result's `grounding` is `"ungrounded"` and
  the human-facing `verdict` string is suffixed `[ungrounded]` so a
  verdict built on an un-grounded mechanism is never presented as
  unconditionally confident (Independent Oracle Principle). The
  `decision` enum is unchanged.

- posterior_provenance:

  Optional. The analogous record for the `posterior` draws; carried
  through to the result for completeness.

- seed:

  Integer random seed, or `NULL`. Set it for a reproducible reference
  distribution.

## Value

An object of class `"mechanism_consistency_result"`: a list carrying the
observed bd-HSIC statistic, the H0 tail p-value and in-tail flag, the H1
central interval, the H1 consistency flag and percentile, a `borderline`
flag, the three-way `decision`, a `posterior_adequacy` diagnostic, and
the reference draws. `confounder_check` is a list with `ok`, `p_value`
and `reason`; `ok` is `NA` without `confounders`, or when the check
cannot be computed. `baseline_check` is a list with `ok`, `spread` (the
standard deviation the check uses, `NA` when it is not needed) and
`reason`. When `posterior_adequacy`, `confounder_check` or
`baseline_check` has `ok = FALSE`, the result has the extra class
`"kernR_abstention"`: the numbers and the decision are as computed but
should not be relied on. A
[`print()`](https://rdrr.io/r/base/print.html) method is provided.

## Details

The statistic is a weighted bd-HSIC between treatment and outcome,
identical to the engine
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
uses. It differs in the reference: rather than a permutation null, it
draws `n_perm` model-implied replicates, sampling a posterior draw with
replacement each time so the band integrates over the posterior. The
alternative band H1 is the model's prediction at the observed treatment;
the null band H0 is its prediction with every row at `baseline`. The
observed statistic is read against both: a small H0 tail p-value means
an effect is present, and consistency with the H1 band means that effect
matches the model's prediction.

A posterior-adequacy guard protects against a degenerate H1 band. When
the posterior pins the model-implied *effect* too precisely (effect
coefficient of variation below `0.02`), "consistency with H1" is not
meaningful; the guard warns and flags `posterior_adequacy$ok = FALSE`.
The remedy is to widen the posterior at its source, for example with
ensemble inflation in the simulator calibration. The guard reads the
spread of the effect itself, not per- parameter spread, so a
well-identified nuisance covariate does not trip it.

## Check of the confounder effect

The weights do not remove the need for a mechanism that holds the effect
of the confounders on the outcome. In simulation with 200 rows,
confounders that explained 60% of the treatment and a mechanism without
their effect, the test rejected 12% to 18% of true nulls at the 5% level
when the effect was linear, and nearly all when it was curved. With a
two-valued treatment that depended less on the confounder it rejected
8%.

With `confounders`, the test therefore checks whether the outcome less
the prediction of the mechanism still depends on them once the treatment
is accounted for, at the 5% level. A real treatment effect the mechanism
does not predict does not trigger the check. When it finds dependence,
the test warns, sets `confounder_check$ok = FALSE` and declines its
verdict.

What it sees: linear and curved effects of single confounders, and
products of pairs if there are enough rows. In the same simulations it
found every kind of fully omitted effect in at least 99% of data sets.

What it can miss or misread:

- Effects of another shape, and confounders that were not supplied.

- Small omissions. With five confounders and one left out it found 40%
  at 100 rows and 87% at 200.

- It also fires when the treatment effect differs with a confounder in a
  way the mechanism lacks. The test then declines although the effect is
  real.

- It declines about 5% of correct mechanisms, and about 6% when the
  noise spreads with a confounder. It judges the mechanism at the
  posterior mean, so an uncertain confounder coefficient adds to that
  (10% in one setting).

## Choice of the baseline

`baseline` must be the untreated level. It does not matter when the
treatment effect of the mechanism is the same in every row. When the
effect differs with a covariate, the null contains that difference at
`baseline`, and a wrong value gives false positives if the treatment is
confounded.

The default for a continuous treatment is its mean, which is wrong for a
dose. If `confounders` are given and `baseline` is not, the test
compares the predictions at the mean and at the lowest observed
treatment. When their difference varies between rows by more than 0.1 of
`noise_sd` (standard deviation), it warns with class
`"kernR_baseline_not_set"`, sets `baseline_check$ok = FALSE` and
declines its verdict.

A wrong `baseline` that you set yourself is not detected. In one
simulated setting it led to 12.4% rejections of true nulls at the 5%
level.

## References

Hu, R., Sejdinovic, D., & Evans, R. J. (2024). A kernel test for causal
association via noise contrastive backdoor adjustment. *JMLR*, 25(160),
1-56.

## See also

Other causal association tests:
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
[`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md),
[`kernel_causal_test()`](https://max578.github.io/kernR/reference/kernel_causal_test.md)

## Examples

``` r
set.seed(1)
n <- 80
nrate <- runif(n, 0, 200)
yield <- 1.1 + 4.2 * (1 - exp(-0.018 * nrate)) + rnorm(n, 0, 0.25)
post <- cbind(ymax = rnorm(200, 4.2, 0.30),
              rate = rnorm(200, 0.018, 0.004),
              y0   = rnorm(200, 1.1, 0.15))
mitscherlich <- function(theta, X, t) {
  theta[3] + theta[1] * (1 - exp(-theta[2] * t))
}
res <- mechanism_consistency_test(post, mitscherlich, X = matrix(1, n, 1),
                 treatment = nrate, outcome = yield, n_perm = 100, seed = 1)
print(res)
#> mechanism-consistency test
#>   treatment: continuous (H0 baseline = 105.1)
#>   statistic: unadjusted bd-HSIC
#>   H0 null: model_without_treatment
#>   observed bd-HSIC: 0.06608
#>   H0 tail p-value:  0.010  (in tail: TRUE)
#>   H1 central [0.05165, 0.08109]  obs at H1 pctile 0.48  consistent: TRUE
#>   DECISION: MECHANISM_CONSISTENT_EFFECT
#>   GROUNDING: ungrounded (mechanism provenance not declared -- verdict not grounded)
res$grounding            # "ungrounded" -- no mechanism provenance declared
#> [1] "ungrounded"

# Declaring mechanism provenance grounds the verdict (Independent Oracle
# Principle). The test builds its whole reference band from `mechanism`, which it
# cannot itself check against reality; naming where the calibration came from
# -- a citation, a fitted-model handle, or a PESTO manifest's run id and the
# simulator version it was calibrated with -- moves `grounding` from
# "ungrounded" to "grounded".
res_grounded <- mechanism_consistency_test(
  post, mitscherlich, X = matrix(1, n, 1),
  treatment = nrate, outcome = yield, n_perm = 100, seed = 1,
  mechanism_provenance = list(
    run_id = "ies-2026-06-12-0042",
    simulator = "APSIM NG 2024.6.7579",
    reference = "Mitscherlich (1909) N-response form"
  )
)
res_grounded$grounding   # "grounded"
#> [1] "grounded"
```
