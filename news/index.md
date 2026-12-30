# Changelog

## kernR 0.15.0

This release corrects the false positives of
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
described under 0.14.1, which came with many confounders and many rows.
**Please repeat analyses that used
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)**,
above all those with 5 or more confounders. Its p-values change. The
p-values of
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
and
[`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
do not, but the checks of the propensity model do, so in some data sets
these tests now return `NA` or no longer do.

Rates below are from simulations at the 5% level. Data sets without a
p-value count as not rejected.

### What changed

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  takes its propensity score from a smoother version of the model of
  `x`. With 10 confounders, 1000 rows and no effect it rejected 3.8% of
  data sets, where 0.14.1 rejected 11.0%. In 14 settings with the right
  terms in the model, 1 to 10 confounders and 30 to 1000 rows, it
  rejected 1.8% to 5.2%.

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  finds more real effects with 5 or 10 confounders. Effects found in the
  same data sets:

  | `x`        | Confounders | Rows | 0.14.1 | 0.15.0 |
  |------------|-------------|------|--------|--------|
  | two values | 5           | 200  | 29%    | 51%    |
  | two values | 10          | 500  | 31%    | 57%    |
  | two values | 2           | 500  | 82%    | 84%    |
  | continuous | 2           | 200  | 34%    | 33%    |

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  and
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
  have a second check of the propensity model, which looks for errors
  that matter for the outcome. It needs an outcome with one column. If
  either check refuses the model, `p_value` is `NA`. The result holds
  the new p-value as `propensity_guided_p_value`. The two checks refused
  at most 4.0% of data sets when the model held the right terms.

- [`print()`](https://rdrr.io/r/base/print.html) says “propensity model
  checks passed” where it said “propensity model accepted”, because a
  model that passes can still be wrong. The line for the model of `x` in
  [`conditional_hsic_test()`](https://max578.github.io/kernR/reference/conditional_hsic_test.md)
  changes in the same way.

- The help of
  [`orchestra_manifest()`](https://max578.github.io/kernR/reference/orchestra_manifest.md)
  has an example.

### Known limits

- **A fast wavy interaction of two confounders can still give false
  positives,** with few rows and, for some outcomes or with many
  confounders, also with 500 rows. With `1.5 sin(4 z_1) z_2`, 5
  confounders, 200 rows and no effect,
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  rejected 79% of data sets, more than in 0.14.1 (69%).
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  rejected 65% (72% before) and
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
  62% (69% before). The checks refused only 10% of these models. The
  lower rates of the two doubly robust tests come only from these
  refusals. Where both versions give a p-value, it is the same.

- **If a p-value is returned in such a case, it is wrong more often than
  these rates say.** In the setting above, 88% of the p-values that
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  returned were 0.05 or less although there was no effect, 72% for
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  and 69% for
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md).
  With 2 confounders and 500 rows,
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  rejected 4% of all data sets, but 14% of those with a p-value.

- With 5 confounders and 500 rows the same interaction gave 92% to 96%
  false positives in 0.14.1. It gives 1% to 2% now, only because the
  checks refuse 98.5% of the models. Do not rely on the few p-values
  that are still returned. A slower wave, `1.5 sin(2 z_1) sin(2 z_2)`,
  is refused in 30% to 34% of data sets, depending on the test.

- The 98.5% holds only for an outcome with normal errors and 5
  confounders. Other settings with the first interaction and 500 rows,
  for
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md):

  | Outcome | Confounders | Refused | False positives, all data sets | False positives, data sets with a p-value |
  |----|----|----|----|----|
  | two values | 5 | 30% | 65% | 93% |
  | only the spread changes | 5 | 3% | 88% | 90% |
  | normal errors | 10 | 58% | 42% | 42 of 42 |

  In the first two settings more rows made it worse: with 200 rows
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  rejected 52% and 59%. The section “Propensity model” of
  [`?bd_hsic_test`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  has the rates by setting.

- The two checks do not test the propensity score that
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  uses. They test a less smooth fit, the one that
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  uses. For the fast interaction with 5 confounders and 200 rows, the
  score in use was further from the truth than the one that was tested.

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  is slower. One call with the default settings, on one core:

  | Rows | Confounders | 0.14.1 | 0.15.0 |
  |------|-------------|--------|--------|
  | 500  | 2           | 2 s    | 10 s   |
  | 1000 | 2           | 8 s    | 49 s   |
  | 2000 | 2           | 46 s   | 2 min  |
  | 1000 | 10          | 68 s   | 5 min  |

  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  with 1000 rows and 10 confounders takes 2 min, before 82 s.

## kernR 0.14.1

This release documents a fault of 0.14.0. No code has changed, so all
results stay the same.

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  gives too many false positives with many confounders and many rows. In
  simulations with a two-valued treatment that followed one of 10
  confounders and had no effect, it rejected 7.6% of true nulls at the
  5% level with 500 rows and 10.5% with 1000. With 5 confounders and
  1000 rows it rejected 5.8%. The cause is error in the fitted model of
  the treatment: with the true chance of treatment the rates for 10
  confounders were 5.7% and 3.8%.
- [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  rejected 3.3% and 2.3% of the same data sets with 10 confounders. For
  a two-valued treatment and many confounders, use it instead of
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
  or check that both agree. See the section “Propensity model” of
  [`?bd_hsic_test`](https://max578.github.io/kernR/reference/bd_hsic_test.md).

## kernR 0.14.0

This release corrects errors that made several tests of kernR 0.13.0 and
earlier report effects that were not there, or miss effects that were.
**Please repeat analyses that used:**

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md),
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md),
  [`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md),
  [`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md)
  and
  [`kernel_causal_test()`](https://max578.github.io/kernR/reference/kernel_causal_test.md)
- [`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md)
- [`predict_density_ratio()`](https://max578.github.io/kernR/reference/predict_density_ratio.md)
  and
  [`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md)
  weights
- [`hsic_sensitivity()`](https://max578.github.io/kernR/reference/hsic_sensitivity.md)
  with `total_order_test = "cond_perm"`
- [`concordance_test_nystrom()`](https://max578.github.io/kernR/reference/concordance_test_nystrom.md),
  or
  [`concordance_test()`](https://max578.github.io/kernR/reference/concordance_test.md)
  above `n_exact_max` rows, with groups of different sizes
- [`assess_overlap()`](https://max578.github.io/kernR/reference/assess_overlap.md)
- any permutation or coverage test on counts or other discrete data
- [`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
  with `type = "draws"` and a `seed`
- any test with an RBF or Matern kernel on values above about 1e6
- any test that adjusts for confounders, given a data frame with a
  factor, text, logical or date column

Rates below are rejections of true nulls at the 5% level in simulation.
Data sets in which the new test gives no verdict (3% to 8%) count as not
rejected.

### What was wrong

- **Density-ratio weights, used by
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md).**
  The `ranger`, `xgboost` and `proxymix` backends returned the
  reciprocal of the back-door weight, so they adjusted in the wrong
  direction. The weights of the default `logistic` backend were nearly
  constant, so it hardly adjusted. The `rulsif` backend ignored the
  confounders. With one linear confounder and 300 rows the default test
  rejected 16.6%, and now 4.8%.
- **Permutations of
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md).**
  `y` was permuted within groups that did not hold rows with a similar
  distribution of `x` given `z`. It is now permuted among rows with a
  similar fitted propensity score.
- **[`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md).**
  The between-cluster part could not change the p-value. With
  `method = "bd-hsic"` and a covariate that drives treatment within 20
  clusters of 50 rows, it rejected in 60 of 60 data sets. The new test
  rejects 5.2% (1,000 data sets), and 7.0% with clusters of 10 to 150
  rows and a weaker covariate. For treatment assigned to whole clusters
  the p-value depended on the seed: 0.37, 0.04 and 0.85 in one data set.
- **[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  and
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md).**
  Their default model of the treatment had no curves or interactions.
  With a curved relation and 200 rows they rejected 8.3% and 13.0%, and
  now 4.8% and 6.8%.
- **[`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md).**
  With confounders that explain 60% of the treatment, the default null
  rejected in 200 of 200 data sets. The new null rejects about 5% when
  the mechanism holds the effect of the confounders.
- **Confounders that are not numeric.** A factor, text, logical or date
  column in a data frame was dropped with a warning and the test still
  gave a p-value. Such columns now stop with an error that names them
  and shows how to code them.
- **`hsic_sensitivity(total_order_test = "cond_perm")`** did not use the
  input it tested. It now permutes that input, which is right for
  independent inputs.
- **[`concordance_test_nystrom()`](https://max578.github.io/kernR/reference/concordance_test_nystrom.md)**
  used the wrong group sizes in its null. With groups of 10 and 200 rows
  two standard deviations apart, p was 0.97 where the exact test gives
  0.002.

### Known limit

- When treatment and outcome both follow the same fast wavy interaction
  of two confounders, the tests still give false positives, almost never
  with a warning, and more rows can make it worse. In one simulated case
  with 5 confounders,
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  rejected 37% of true nulls with 100 rows and 61% with 200. That is
  more than 0.13.0 (17% and 31%).
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  rejected 42% and 67%, less than 0.13.0 (61% and 93%). See the section
  “Propensity model” of
  [`?dr_date_test`](https://max578.github.io/kernR/reference/dr_date_test.md).

### Breaking changes

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  and
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
  share a new model of the treatment given the confounders, with smooth
  curves and surfaces for pairs of confounders. Its limits are in the
  section “Propensity model” of
  [`?dr_date_test`](https://max578.github.io/kernR/reference/dr_date_test.md).
  The package now imports mgcv and splines.
- These tests can withhold the verdict: `p_value` is `NA`, `no_verdict`
  gives the reason and a warning explains it. The reasons are too few
  rows for the number of confounders (10 confounders need 99 rows),
  confounders that almost decide the treatment, and a treatment model
  that fails its check.
- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md):
  - All rows are used for the fit and for the test. `split_ratio` is
    ignored with a warning.
  - `n_clusters` is the largest number of propensity bins, 40 by
    default. `"auto"` is no longer accepted.
  - `density_ratio = "rulsif"` stops with an error.
  - With `cluster_id`, the bins are formed inside each cluster. Use
    `permutation = "within_cluster"` for treatment randomised within
    clusters.
  - `n`, `weights` and `ess` of the result refer to all rows.
  - It is slower. With 1000 rows and 10 confounders the treatment model
    can take a minute or more.
  - `x` with several columns needs `permutation = "within_cluster"` or
    `"naive"`.
- [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md),
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
  and
  [`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md):
  - `propensity_model = "ranger"` and `"xgboost"` stop with an error.
    Drop the argument.
  - `n_bins` is the largest number of permutation groups, 40 by default.
    `cross_fit` and `n_folds` apply to the outcome model only.
  - They also withhold the verdict when the effective sample size is
    below `min_ess_fraction` of the rows (of the treated rows in
    [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)).
    Before, they only warned.
- [`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md)
  runs one test that depends on how treatment was assigned:
  - Treatment that varies within clusters:
    [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
    with `cluster_id`. `method` now defaults to `"bd-hsic"`. `"dr-date"`
    and `"dr-dett"` stop with an error here.
  - Treatment assigned to whole clusters: a permutation test across
    clusters. It needs at least 5 clusters, assumes no cluster-level
    confounding and does not use the covariates. With 5 to 7 clusters it
    is exact and `n_permutations` has no effect.
  - `weight_method` stops with an error. The elements `within_stats`,
    `between_stat` and `weight_method` of `result$hierarchical` are
    gone. When treatment varies within clusters, `per_cluster_statistic`
    holds the statistics by cluster.
- [`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md):
  the default is `h0_mode = "model_without_treatment"`, which simulates
  the outcome with every row at the untreated level.
  `"permute_within_model"` stops with an error.
  - With `confounders`, the test checks that the mechanism holds their
    effect on the outcome (`confounder_check`).
  - Set `baseline` to the untreated level when the treatment is a dose.
    If `confounders` are given, `baseline` is not, and it matters,
    `baseline_check` fails.
  - When a check fails, the test warns and
    [`is_kernR_abstention()`](https://max578.github.io/kernR/reference/is_kernR_abstention.md)
    is `TRUE`. `decision` and `p_h0` are still filled, but do not rely
    on them.
- [`predict_density_ratio()`](https://max578.github.io/kernR/reference/predict_density_ratio.md)
  with `type = "ratio"` returns the reciprocal of its old value, and
  `"log_ratio"` has the opposite sign. A `logistic` fit saved from
  0.13.0 or earlier stops with an error and must be refitted.
- [`hsic_sensitivity()`](https://max578.github.io/kernR/reference/hsic_sensitivity.md)
  has a new argument `design`, placed before `n_clusters_cp`, which is
  now ignored with a warning. The total-effect test warns when inputs
  are correlated. Use
  [`conditional_hsic_test()`](https://max578.github.io/kernR/reference/conditional_hsic_test.md)
  for those.
- The weights of
  [`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md)
  use the scaled reference density of Hu, Sejdinovic and Evans (2024,
  section 3.2.2) with the `logistic` and `proxymix` backends, which
  keeps their variance smaller.

### New features

- [`conditional_hsic_test()`](https://max578.github.io/kernR/reference/conditional_hsic_test.md)
  tests whether `y` is independent of `x` given `z`. It can find effects
  that change sign with `z`, and works where `z` predicts `x` too well
  for
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md).
  It gives no verdict when its model of `x` fails a check. Its help page
  gives the rate of false positives that remain.
- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  returns `p_value_two_sided`, `n_groups`, the p-values of the checks of
  its treatment model and `weight_tail_k`, the tail shape of the
  weights. It warns when the weights are too heavy-tailed to be trusted.
- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) of a test
  result has a new column `no_verdict`, filled for
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  and
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md).

### Bug fixes

- [`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md)
  took the levels of a two-valued treatment as 0 and 1 whatever the data
  held, so a treatment coded 1 and 2 could stop with an error or be
  compared with a level not in the data. The levels now come from the
  data, and the default `baseline` is the lower one.
- The permutation and bootstrap tests gave p-values that were too small
  on discrete data, because draws equal to the observed statistic differ
  from it in the last digits and only about half of them were counted.
  They now count as ties, also when the statistic is 0. In simulation
  [`mmd_test()`](https://max578.github.io/kernR/reference/mmd_test.md)
  on two-valued samples of 30 rejected 6.5% of true nulls at the 5%
  level before, and 2.9% now. Results on continuous data do not change.
- [`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md)
  rejected almost every calibrated forecast of counts and other discrete
  outputs, because observations tie with the draws. Ties are now broken
  at random, and the new argument `seed` makes the result reproducible.
  Results without such ties do not change.
- [`joint_coverage_test()`](https://max578.github.io/kernR/reference/joint_coverage_test.md)
  rejected too many calibrated forecasts of counts and other discrete
  outputs with the band-depth pre-rank, and too few with the average
  rank, because each observation was ranked separately among tied draws.
  Draws and observations are now ranked together once. Results without
  ties between observations and draws do not change.
- [`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
  with `type = "draws"` could reject far too many calibrated forecasts
  when `seed` was the seed the data were made with, because the
  randomised transform reused the random numbers of the data. It now
  uses a random number stream of its own. Every result with
  `type = "draws"` and a `seed` changes. The two coverage tests break
  ties with such a stream too.
- [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  and
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
  results with a low effective sample size are now recognised by
  [`is_kernR_abstention()`](https://max578.github.io/kernR/reference/is_kernR_abstention.md),
  as its help page said.
- [`print()`](https://rdrr.io/r/base/print.html) and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) of a
  [`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md)
  result name the null (`h0_mode`).
- RBF and Matern kernels and the median bandwidth lost precision for
  values from about 1e6 (time stamps in seconds are above 1e9). Adding a
  constant to a variable no longer changes them beyond rounding.
- The median bandwidth could collapse to almost zero when equal values
  differed only by rounding, for example after centring. Such values now
  count as equal.
- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md),
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
  and
  [`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md)
  rejected every data.table as not numeric. A data.table now gives the
  same result as a data.frame.
- The same tests now stop when a table has an `integer64` column, which
  was read as meaningless numbers. Convert such columns with
  [`as.numeric()`](https://rdrr.io/r/base/numeric.html).
- [`assess_overlap()`](https://max578.github.io/kernR/reference/assess_overlap.md)
  reported more overlap the more treatment depended on the confounders,
  and two stray scores could hide groups that do not overlap.
  `overlap_fraction` is now 1 minus the largest gap between the two
  groups’ distribution functions, so its values differ from 0.13.0 and
  `overlap_warning` can change. Missing scores and an empty group now
  stop with an error.
- [`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
  with fewer than 100 rows returns `reject = NA` with its verdict
  `"undetermined"`. It could return `TRUE`.
- `fit_density_ratio(method = "xgboost")` could give every row the same
  weight for a two-valued `x`. The noise sample is now redrawn, and a
  fit that still separates nothing stops with an error.
- The `proxymix` backend allows 1000 EM steps in place of 100, so fewer
  fits are flagged as not converged.
- HSIC statistics overflowed above 46,340 rows.

### Documentation

- The help pages of
  [`hsic_test()`](https://max578.github.io/kernR/reference/hsic_test.md),
  [`hsic_test_nystrom()`](https://max578.github.io/kernR/reference/hsic_test_nystrom.md),
  [`mmd_test()`](https://max578.github.io/kernR/reference/mmd_test.md),
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md),
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
  and
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  say that `alpha` has no effect.
- [`?joint_coverage_test`](https://max578.github.io/kernR/reference/joint_coverage_test.md)
  no longer says that the average-rank pre-rank misses errors of
  correlation. It can detect them more often than band depth.
- [`?ksd_test`](https://max578.github.io/kernR/reference/ksd_test.md)
  warns that parameters fitted to the tested rows make the test almost
  never reject, and parameters fitted to a few other rows make it reject
  too often.
- The reference for conditional mean embeddings is now Song, Fukumizu
  and Gretton (2013).
- [`?fit_density_ratio`](https://max578.github.io/kernR/reference/fit_density_ratio.md)
  explains when a two-valued `x` needs squared confounders.
- [`?dist_regression`](https://max578.github.io/kernR/reference/dist_regression.md)
  says that the fit has no intercept.
- [`?dr_dett_test`](https://max578.github.io/kernR/reference/dr_dett_test.md),
  its vignette and the warning of
  [`assess_overlap()`](https://max578.github.io/kernR/reference/assess_overlap.md)
  stated the overlap condition the wrong way round. The test needs P(T =
  1 \| X) to stay away from 1, not from 0.
- [`?hsic_sensitivity`](https://max578.github.io/kernR/reference/hsic_sensitivity.md)
  says that its first-order index is the square of the index of Da
  Veiga.
- The quick start in the README printed p-values that its code does not
  give.

## kernR 0.13.0

- [`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
  gains `gradient` and `vcov`. For a forecast whose parameters were
  fitted on other rows, they correct the wild-bootstrap null for the
  estimation of those parameters to first order, without refitting. In
  simulation, correctly specified forecasts fitted on as few rows as
  they were tested on were rejected in about 5% of data sets at the 5%
  level, against 17% without the correction. The correction covers
  `type = "pit"` with one column and `type = "binary"`, and results
  record `estimation_corrected`. Without the two arguments, or with a
  zero `vcov`, the statistic and p-values are unchanged.
- [`vignette("kernR-nystrom")`](https://max578.github.io/kernR/articles/kernR-nystrom.md)
  no longer fails when a test finishes faster than the system clock
  ticks. Such a test is now repeated and its time averaged, so no timing
  is recorded as zero.
- The benchmark in
  [`vignette("kernR-nystrom")`](https://max578.github.io/kernR/articles/kernR-nystrom.md)
  now holds the rank at 60 for every sample size. It raised the rank
  with the sample size before, which hid the slower growth of the
  low-rank tests that the text describes.
- [`predict_density_ratio()`](https://max578.github.io/kernR/reference/predict_density_ratio.md)
  with a `"proxymix"` fit returned a ratio of exactly 1 at points where
  both mixture densities fell below 1e-300, such as points far outside
  the training data.
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  then gave those points no back-door adjustment. The ratio is now
  computed from the log densities, and weights are normalised on the log
  scale so a large ratio no longer overflows. Points where a fitted
  density is more than `n_train^2` times lower than at every training
  row raise a warning of class `kernR_density_ratio_outside_fit`.

## kernR 0.12.0

### New features

- New
  [`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md)
  gives the multivariate probability integral transform of observed
  vectors under a Gaussian-mixture forecast. The forecast can be shared
  by all observations or differ by observation.
- [`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
  accepts a matrix of transform values for a multivariate outcome
  (`type = "pit"`). With `covariates = NULL` it tests calibration on
  average only.

### Bug fixes

- [`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md)
  and
  [`joint_coverage_test()`](https://max578.github.io/kernR/reference/joint_coverage_test.md)
  no longer reject a calibrated ensemble too often. Both treated the
  ranks of the observations as independent, but all are computed against
  the same draws. With 200 draws and 500 observations a perfect forecast
  was rejected about 85% of the time at the 5% level, and now about 5%.
  P-values are larger than before, most of all when observations are
  many relative to draws, and some earlier rejections will not repeat.
  The coverage table, dispersion ratio, mean PIT and mean rank are
  unchanged. The `calibration` element of the result now also holds
  `scale` and `df`, the scale and degrees of freedom of the reference
  chi-squared law.

### Other changes

- Attaching the package prints a message: this is a development release,
  all exports are experimental, and it is not on CRAN.
- kernR now needs PESTO 0.11.0 or later, the first version under the MIT
  licence.
- [`vignette("kernR-calibration")`](https://max578.github.io/kernR/articles/kernR-calibration.md)
  has a new section on testing a forecast of two outcomes at once.

## kernR 0.11.0

### Breaking changes

- `kernel_spec("matern", nu = )` now accepts only 0.5, 1.5, 2.5 or
  `Inf`. Any other `nu` used to give the RBF kernel without saying so,
  and is now an error.

### New features

- New
  [`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
  tests whether a predictive model is calibrated at every covariate
  value, not only on average. It takes predictive draws (including draws
  of counts), probability integral transform values, or predicted
  probabilities for a binary outcome. The result also holds a test of
  calibration on average. With fewer than 100 observations the verdict
  is `"undetermined"`. Tied transform values are an error, except at
  exactly 0 or 1.
- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) on a
  [`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
  result adds `p.value_marginal` and `verdict`.

### Documentation

- The
  [`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
  help page gives simulated rejection rates by training-set size. Fit
  the forecast on at least 30 times as many rows as you test it on. With
  a separate training set of the same size as the test set, correctly
  specified forecasts were rejected 17% of the time at the 5% level.
- [`vignette("kernR-calibration")`](https://max578.github.io/kernR/articles/kernR-calibration.md)
  has a new section on testing a forecast at every covariate value.
- The
  [`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md)
  help page notes that the test can miss wrong mixing proportions
  between well-separated modes.
- The package has a logo.
- README carries status badges and lists related packages.
- CI runs lintr (report-only) and test coverage.

## kernR 0.10.0

- [`taci_test()`](https://max578.github.io/kernR/reference/taci_test.md)
  is renamed
  [`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md),
  and its result class is now `mechanism_consistency_result`. The old
  name still works and gives a deprecation warning.

## kernR 0.9.0

- [`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md)
  now writes `"ungrounded"` (verdict suffix `[ungrounded]`) for a
  verdict without declared mechanism provenance;
  [`print()`](https://rdrr.io/r/base/print.html) still reads the
  bracketed token of 0.8.2 and earlier.

- **New
  [`calibration_suite()`](https://max578.github.io/kernR/reference/calibration_suite.md):
  is a prediction right in LEVEL, not merely in order.** The sibling of
  [`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md),
  which asks whether a predictive *distribution* is the right width.
  This asks whether the predictive *level* is right – the quantity a
  loss-optimal decision prices. Reports the continuous-outcome analogues
  of the clinical prediction-model suite: calibration slope, intercept,
  calibration-in-the-large and the integrated calibration index, each
  with a bootstrap percentile interval, plus a smoothed calibration
  curve.

- **The verdict is power-aware, which is the part that is not standard
  practice.** A calibration test on a handful of noisy observations
  cannot resolve a slope of 0.8 from a slope of 1.0, and a test that
  answers “calibrated” there is reporting the absence of power, not the
  presence of calibration.
  [`calibration_suite()`](https://max578.github.io/kernR/reference/calibration_suite.md)
  declines instead: when the slope interval is wider than the departure
  the caller asked to detect, the verdict is `"undetermined"` and the
  result carries the typed `kernR_abstention` marker the rest of the
  federation routes on. `detectable` reports the smallest departure from
  a slope of 1 that the sample could have resolved.

- A constant prediction vector has no slope, and the suite returns `NA`
  and abstains rather than fitting an artefact.

- Motivated by a cross-estate method transfer: a clinical calibration-
  transferability study found discrimination surviving a move to an
  unseen unit while calibration collapsed. The orchestra’s decision
  layer prices absolute magnitudes, so it depends on exactly the half
  that did not transfer. Method transfer only – no clinical data is
  involved.

- **Fixed: every manifest emitted from a kernel test failed its own
  integrity check.**
  [`as_orchestra_manifest()`](https://max578.github.io/kernR/reference/as_orchestra_manifest.md)
  for a `kernel_test_result` hashed the payload over `x$weights` but
  constructed the manifest without them, so
  [`verify_manifest()`](https://max578.github.io/kernR/reference/verify_manifest.md)
  recomputed the hash over a payload the emitter had never stored. Both
  kernR’s own verifier and `orchestraManifest::consume_manifest()`
  rejected the result, which means no downstream member could consume a
  kernR manifest at all. The manifest now carries the weights it is
  hashed over. The sibling `mechanism_consistency_result` emitter was
  already consistent and is unchanged. kernR was absent from the
  workspace manifest-conformance suite, which is why nothing caught
  this; it is now covered there.

- All thirteen vignettes were rewritten to the orchestra vignette
  quality bar: each opens with the question its reader would ask and
  answers it explicitly, carries a human-readable title, follows a fixed
  Why / What / Do / Read / Limits / What to read next / Reproduce shape,
  computes every number in its prose rather than asserting it, and
  closes with its seed and
  [`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html). Three
  claims that the previous text asserted without computing did not
  survive the rewrite and are now reported as measured: the HSIC
  sensitivity scan needs a 600-row design, not 200, before the
  mean-preserving variance parameter clears the adjusted threshold, and
  the heavy-tail parameter still does not; the linear and Gaussian outer
  kernels of
  [`dist_regression()`](https://max578.github.io/kernR/reference/dist_regression.md)
  recover a bag’s spread equally well, because the inner embedding
  already carries it; and the four density-ratio backends of
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  disagree on a confounded design, because the backend’s weights also
  determine the permutation clustering.
  [`kernel_downscale()`](https://max578.github.io/kernR/reference/kernel_downscale.md)
  is now shown on standardised inputs, which is what the shared
  median-heuristic bandwidth requires. Figures are `ggplot2`, which
  joins `Suggests`.

- The manifest integrity hash uses
  [`digest::digest()`](https://eddelbuettel.github.io/digest/man/digest.html)
  instead of
  [`tools::sha256sum()`](https://rdrr.io/r/tools/sha256sum.html), which
  only exists from R 4.5.0 (above the declared R \>= 4.1.0 floor);
  `digest` is now an Import.

### Bug fixes

- [`joint_coverage_test()`](https://max578.github.io/kernR/reference/joint_coverage_test.md)
  errored on a `pesto_ensemble_manifest` object: `.onLoad` registered
  the package-qualified S7 alias for
  [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md) and
  [`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md)
  only, so the manifest method declared in `NAMESPACE` was unreachable
  through dispatch. The third
  [`registerS3method()`](https://rdrr.io/r/base/ns-internal.html) call
  is now registered alongside the other two.

- The pkgdown reference index gained an *Orchestra manifest contract*
  section; the three new manifest exports were missing from it, which
  failed the site build.

### New features

- [`as_orchestra_manifest()`](https://max578.github.io/kernR/reference/as_orchestra_manifest.md)
  (S3 generic, methods for `mechanism_consistency_result` and
  `kernel_test_result`) emits a kernR verdict as an `orchestra_manifest`
  S7 object, closing the previously-missing emit side of the C2
  contract: a mechanism-consistency decision or a kernel hypothesis test
  can now enter `decideR` through the shared manifest, not just be
  consumed by hand. `inferential_target` is `"treatment_effects"`; the
  typed `summary` carries `abstained` set from the result’s own
  reliability flags (`posterior_adequacy$ok` for the
  mechanism-consistency test, `ess_warning` / `density_ratio_warning`
  for a kernel test).
  [`verify_manifest()`](https://max578.github.io/kernR/reference/verify_manifest.md)
  recomputes the payload hash for tamper detection. The emitted object
  is the federation’s shared contract class, not a kernR-namespaced
  look-alike: the S7 class is declared with `package = NULL` (S7
  identity is the pair name/package, so a class declared under `kernR`
  would carry the name `"kernR::orchestra_manifest"` and be refused by
  every orchestra consumer), and the payload hash follows the reference
  recipe exactly –
  [`serialize()`](https://rdrr.io/r/base/serialize.html) pinned to
  format 2 with its fixed 14-byte header dropped before hashing, so the
  digest is reproducible across R versions and recomputable by a
  consumer.

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  and
  [`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md)
  now stamp a typed `kernR_abstention` marker on their result when a
  reliability gate fails (the ESS floor and the proxymix density-ratio
  fit-quality gate for
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md);
  the mechanism-consistency posterior-adequacy guard for
  [`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md)).
  This is recognised by the orchestra’s `is_orchestra_decline()`
  predicate via the `_(refusal|abstention)$` class-name convention, and
  by the new
  [`is_kernR_abstention()`](https://max578.github.io/kernR/reference/is_kernR_abstention.md)
  predicate exported here – previously these gates only set a field and
  emitted a [`warning()`](https://rdrr.io/r/base/warning.html), so a
  cross-member gate reading only the class had no way to tell a reliable
  verdict from an unreliable one.
  [`as_orchestra_manifest()`](https://max578.github.io/kernR/reference/as_orchestra_manifest.md)’s
  `summary$abstained` is now read off this marker instead of re-deriving
  it from the same raw flags a second time. Nothing about which results
  are flagged unreliable has changed.

### Documentation

- Corrected the *HSIC-Sensitivity Index* documentation and vignette: the
  claim “for purely additive models `T_j = S_j`” was false as
  implemented (the first-order and total-order indices use different
  normalisers and are not identical even without interaction); both
  [`hsic_sensitivity()`](https://max578.github.io/kernR/reference/hsic_sensitivity.md)’s
  roxygen and *HSIC-Based Distributional Sensitivity* now describe
  `T_j - S_j` as an uncalibrated interaction screen rather than an exact
  identity.
- *HSIC-Based Distributional Sensitivity* no longer tells readers that a
  “properly null-calibrated total-order significance test remains future
  work” – that test (`total_order_test = "cond_perm"`) has shipped since
  0.0.0.9014; the vignette now demonstrates it on the additive worked
  example.
- *Posterior-Predictive Checks with
  [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md)* no
  longer contradicts itself about whether PESTO ships a native ensemble
  emitter (the earlier section said “until PESTO ships”; a later section
  said it already had); the lightweight `pesto_ensemble` path is now
  framed as an alternative to the manifest path, not a stand-in for a
  missing one.
- Added `fig.cap` and an interpreting sentence to every vignette figure
  that previously had neither: the permutation-null plot in
  *Posterior-Predictive Checks*, the identifiability screen bar chart in
  *Pre-IES Identifiability Screening*, the first-order and
  interaction-contrast plots in *HSIC-Based Distributional Sensitivity*,
  and the per-cluster bd-HSIC bar chart in *Hierarchical bd-HSIC on
  Panel Data*.
- Replaced the stale JMLR “beta” URL for the bd-HSIC citation (Hu,
  Sejdinovic & Evans, 2024) with the paper’s canonical
  `jmlr.org/papers/...` location in `README.md`.
- Added `@examples` to
  [`predict.cme_fit()`](https://max578.github.io/kernR/reference/predict.cme_fit.md),
  [`as_orchestra_manifest()`](https://max578.github.io/kernR/reference/as_orchestra_manifest.md)
  and
  [`verify_manifest()`](https://max578.github.io/kernR/reference/verify_manifest.md),
  the package’s three most substantive exported functions that
  previously shipped without a runnable example.

## kernR 0.8.2

### Documentation

- [`hsic_sensitivity()`](https://max578.github.io/kernR/reference/hsic_sensitivity.md)
  gains a “Relationship to Sobol indices” section making explicit that
  the HSIC-Sensitivity Index is a dependence screen, not a variance
  decomposition, and that its input *ranking* need not agree with a
  variance-based (Sobol) ranking – on a function with a strong
  additive-versus-interaction contrast (the Ishigami function is the
  worked example) the two orderings differ by construction, not by
  error. Readers are pointed to `sensitivity::sobolEff()` /
  `sensitivity::soboljansen()` when a variance budget is the goal. No
  code changed; this corrects an over-broad reading that an HSIC ranking
  could stand in for a Sobol ranking.

## kernR 0.8.1

### Bug fixes

- The `.validate_manifest_pair()` obs-schema test
  (`test-drdate-scenario.R`) now guards on whether the installed PESTO
  actually exports the development symbol `pesto_obs_schema`, rather
  than on a PESTO version string. A `.9000` development version cannot
  distinguish a PESTO build that exports the symbol from one that does
  not, so continuous integration – which installs PESTO from its
  published `Remotes` source – erroneously ran the test against a build
  lacking the symbol and reported an error. The test is now skipped
  where the capability is absent, in line with the federation rule that
  a member’s tests must not hard-fail on a sibling’s unreleased symbol.
  No package code changed.

## kernR 0.8.0

### New features

- New exported
  [`relative_entropy()`](https://max578.github.io/kernR/reference/relative_entropy.md),
  [`relative_entropy_ensemble()`](https://max578.github.io/kernR/reference/relative_entropy_ensemble.md),
  and
  [`cir_objective()`](https://max578.github.io/kernR/reference/cir_objective.md):
  the kernR-owned statistic of Assimilative Causal Inference (ACI;
  Andreou, Chen & Bollt, *Nat. Commun.* 2026).
  [`relative_entropy()`](https://max578.github.io/kernR/reference/relative_entropy.md)
  computes the closed-form Kullback-Leibler divergence between two
  Gaussians – the smoother-versus-filter posterior contrast that
  identifies a hidden cause;
  [`relative_entropy_ensemble()`](https://max578.github.io/kernR/reference/relative_entropy_ensemble.md)
  is the moment-matched wrapper for posterior ensembles;
  [`cir_objective()`](https://max578.github.io/kernR/reference/cir_objective.md)
  reduces a divergence-versus-lag profile to a single threshold-free
  causal influence range. The filter/smoother engine lives upstream
  (kalmix / PESTO); kernR owns the distributional measure and the range
  integral. This release unblocks kalmix v0.2.0, which consumes the ACI
  statistic.

- New [`tidy()`](https://generics.r-lib.org/reference/tidy.html) methods
  for kernR verdict objects
  ([`tidy.kernel_test_result()`](https://max578.github.io/kernR/reference/tidy.kernel_test_result.md),
  [`tidy.mechanism_consistency_result()`](https://max578.github.io/kernR/reference/tidy.mechanism_consistency_result.md)),
  registered against the `broom`-style
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) generic
  (re-exported from `generics`). They return a stable one-row-per-term
  `data.frame` so downstream code stops reaching into result fields by
  name. The summary uses the `broom`-canonical `p.value` column (with a
  dot), distinct from the result’s native `p_value` field (with an
  underscore) – the exact mismatch that previously tripped two consuming
  scripts. An `mmd_ppc` result additionally tidies its `surprise_bits`
  and `reject`; a `mechanism_consistency_result` threads its `decision`
  and `grounding` (Independent Oracle Principle).

- [`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md)
  gained `mechanism_provenance` / `posterior_provenance` arguments and
  now labels its verdict’s grounding (Independent Oracle Principle): The
  test builds its entire reference band from the caller-supplied
  `mechanism`, which it cannot itself verify against reality, so the
  result carries a `grounding` token (`"grounded"` only when
  `mechanism_provenance` is declared, else an ungrounded token) and a
  human-facing `verdict` string marked as ungrounded when un-grounded.
  The three-way `decision` enum is unchanged (consumers unaffected); the
  grounding is pure metadata.

- [`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md)
  now grounds a scenario comparison against the Independent Oracle
  Principle: `.validate_manifest_pair()` refuses a pair built against
  incompatible APSIM major versions (a silent coefficient-drift hazard
  behind an identical schema) and, when both manifests carry a
  `pesto_ensemble_manifest` `obs_schema` (PESTO schema 1.1.0+), refuses
  when a shared output column disagrees on unit or quantity.
  Opt-in-by-presence: a pre-1.1.0 manifest with no `obs_schema` skips
  the unit check gracefully.

- New exported
  [`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md)
  implements a mechanism-consistency test that asks whether an observed
  treatment effect agrees with the effect a calibrated mechanistic model
  predicts. The reference distribution is built from the model’s own
  posterior-predictive draws rather than a permutation null, and the
  statistic is the same weighted bd-HSIC the
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  engine uses, so the verdict is three-way – consistent with the
  model-implied effect, an effect the model does not predict, or no
  effect. A posterior-adequacy guard flags a degenerate H1 band when the
  posterior pins the model-implied effect too precisely. Backdoor
  adjustment reuses the density-ratio machinery; binary and continuous
  treatments are both supported.

- New exported helpers
  [`weighted_hsic_stat()`](https://max578.github.io/kernR/reference/weighted_hsic_stat.md)
  and
  [`resolve_bandwidth()`](https://max578.github.io/kernR/reference/resolve_bandwidth.md)
  expose the kernel-matrix and weighted-HSIC primitives that underpin
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md).
  [`weighted_hsic_stat()`](https://max578.github.io/kernR/reference/weighted_hsic_stat.md)
  is a validated R wrapper over the internal compiled engine;
  [`resolve_bandwidth()`](https://max578.github.io/kernR/reference/resolve_bandwidth.md)
  fills a `kernel_spec`’s median-heuristic bandwidth from data. Together
  they let downstream methods (for example the mechanism-consistency
  test) assemble a bd-HSIC-compatible statistic against a custom
  reference distribution without reaching into kernR internals.

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  now gates its verdict on the `proxymix` density-ratio backend’s fit
  quality (C4). `fit_density_ratio(method = "proxymix")` surfaces a
  single `fit_quality` pass-through flag (`ok` / `status` / `reason`)
  reduced from per-GMM convergence; when a mixture proxy fails to
  converge,
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  warns and sets `result$density_ratio_warning = TRUE` (`FALSE` for
  clean fits and all other backends). Mirrors the existing ESS-floor
  gate: an untrustworthy verdict is flagged, never reported silently.

- New
  [`joint_coverage_test()`](https://max578.github.io/kernR/reference/joint_coverage_test.md):
  a joint (multivariate) calibration diagnostic. Where
  [`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md)
  assesses each output dimension separately (marginal calibration) and
  is blind to the dependence structure, this builds a multivariate rank
  histogram – each held-out observation is reduced, with the ensemble,
  to one multivariate rank through a pre-rank function, and the
  histogram is tested for uniformity. The default band-depth pre-rank
  (Thorarinsdottir et al. 2016) is sensitive to correlation / dependence
  miscalibration that marginal and average-rank methods miss; an
  ensemble with correct margins but a wrong correlation – which
  [`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md)
  passes – is caught here. The average-rank pre-rank (Gneiting et
  al. 2008) gives the familiar U-shape = under-dispersed reading. This
  is the natural validation for PESTO 0.6.0’s covariance inflation /
  localisation: it asks whether the ensemble’s *covariance*, not just
  its margins, is calibrated.

### Minor improvements and fixes

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  no longer imposes a hard floor of 20 observations. Small-N field
  trials (a handful of paddocks by seasons) are now accepted down to the
  genuine mathematical minimum of `6` – the train/test split must leave
  at least two test observations for the weighted HSIC and two
  propensity clusters. The statistical risk a small sample carries is
  surfaced by the existing ESS-floor reliability gate (a warning), not
  refused outright.

- Documented the verdict-object p-value accessor explicitly. The field
  on a `kernel_test_result` (and on an `mmd_ppc`) is `p_value` with an
  underscore, **not** `p.value`; the
  [`?mmd_test`](https://max578.github.io/kernR/reference/mmd_test.md)
  and [`?mmd_ppc`](https://max578.github.io/kernR/reference/mmd_ppc.md)
  Value sections now say so and point at
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) for the
  dotted `p.value` column.

- Added a “declare mechanism provenance” worked example to
  [`?mechanism_consistency_test`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md),
  showing how naming where the mechanism’s calibration came from
  (`mechanism_provenance`) moves a verdict’s `grounding` from ungrounded
  to `"grounded"` (Independent Oracle Principle).

### Dependencies

- Raise the `PESTO` dependency floor to `>= 0.6.0`. PESTO 0.6.0 adds
  covariance inflation and localisation against ensemble
  under-dispersion and records per-iteration spread-ESS / inflation /
  localisation diagnostics in the ensemble manifest; the C2
  manifest-consumption surface
  ([`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md),
  [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md),
  [`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md))
  is verified against it.

- New `Imports: generics` – a small (`methods`-only) dependency
  supplying the
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) generic the
  new tidiers register against, so `broom::tidy()` and
  [`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html)
  both dispatch to them.

## kernR 0.7.0

### New features

- New
  [`concordance_test_nystrom()`](https://max578.github.io/kernR/reference/concordance_test_nystrom.md):
  a low-rank counterpart to
  [`concordance_test()`](https://max578.github.io/kernR/reference/concordance_test.md)
  for large ensembles. The pooled sample is factorised once – by the
  Nystrom method (default) or random Fourier features – and the summed
  pairwise unbiased MMD and its joint-permutation null are computed from
  the `n x m` factor in `O(n m)` per permutation rather than `O(n^2)`,
  with the rank `m` controlling the speed / accuracy trade-off. The
  verdict object and the pairwise discrepancy matrix that localises the
  offending source are identical to the exact test.

- New
  [`ksd_test_nystrom()`](https://max578.github.io/kernR/reference/ksd_test_nystrom.md):
  a low-rank counterpart to
  [`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md)
  for large samples. The `n x n` Stein-kernel matrix is never
  materialised; it is replaced by a Nystrom factor with which the kernel
  Stein discrepancy and its wild-bootstrap null are computed in
  `O(n m)`. Because the Langevin Stein kernel is itself positive
  semi-definite, the factorised kernel is a valid Stein kernel in its
  own right, so the accelerated test is the exact procedure applied to a
  rank-`m` kernel: the degenerate-U-statistic calibration is preserved
  (empirical Type-I error stays at the nominal level), and the
  approximation trades statistical power – not test validity – for
  speed.

- [`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md)
  and
  [`concordance_test()`](https://max578.github.io/kernR/reference/concordance_test.md)
  gain an `n_exact_max` argument (default `5000`). Above this
  sample-size ceiling the call is delegated to the low-rank counterpart,
  so a large sample stays tractable without an `O(n^2)` blow-up. The
  switch is never silent: it is announced by a message, recorded in the
  returned object (`approximation` and `m`, so the result is
  reproducible from the object), and escapable with `n_exact_max = Inf`
  to force the exact test at any size.

## kernR 0.6.0

### New features

- New
  [`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md):
  a graded coverage / calibration diagnostic for a predictive ensemble
  against held-out observations. Where
  [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md) and
  [`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md)
  give a binary reject/accept verdict,
  [`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md)
  reports *how* and *which way* an ensemble is mis-calibrated –
  empirical coverage at nominal interval levels, a signed dispersion
  ratio (`Var(PIT)/(1/12)`: above one is under-dispersion /
  over-confidence, below one is over-dispersion), a bias indicator, and
  a rank-histogram uniformity test – classifying the ensemble as
  calibrated, under-dispersed, over-dispersed, or biased. It is the
  interpretable companion to the kernel verdicts, and quantifies the
  ensemble-under-dispersion that the cross-member PESTO validation
  surfaced (e.g. “your 90% intervals cover 56% – under-dispersed by a
  factor of 1.9”). Dispatches on a numeric matrix, a `pesto_ensemble`,
  or a `pesto_ensemble_manifest` (threading fidelity provenance),
  mirroring
  [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md).
  Marginal (per-output) calibration; pure R.

## kernR 0.5.0

### Fidelity-provenance awareness when consuming PESTO manifests

- [`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md)
  now inspects the `fidelity` slot of the two input
  [`PESTO::pesto_ensemble_manifest`](https://max578.github.io/PESTO/reference/pesto_ensemble_manifest.html)
  objects. A provenance mismatch – one scenario single-fidelity and the
  other multi-fidelity, or two multi-fidelity runs with different stack
  shapes / final levels – raises a `warning` by default (the two
  ensembles may sit at different physical fidelities, confounding the
  distributional contrast), escalated to an error with the new
  `strict_fidelity = TRUE` argument. The fidelity provenance
  (`list(baseline, intervention)`) is threaded into the result and shown
  by [`print()`](https://rdrr.io/r/base/print.html).
- [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md) on
  a manifest records the manifest’s `fidelity` provenance in
  `result$pesto_metadata$fidelity`, so a PPC verdict traces back to the
  fidelity the producing ensemble was calibrated at.
- Both checks are forward-compatible: manifests from PESTO versions that
  do not populate the slot read as `NULL` and pass. Full fidelity
  provenance is populated by PESTO’s multi-fidelity
  [`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.html)
  runs.

## kernR 0.4.0

### New features

- New
  [`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md):
  a one-sample kernel Stein discrepancy goodness-of-fit test. Where
  [`mmd_test()`](https://max578.github.io/kernR/reference/mmd_test.md)
  compares two samples,
  [`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md)
  compares a sample against a *distribution* supplied through its score
  (the gradient of its log density), so the target may be unnormalised
  and no reference sample is needed. The calibration framing is direct –
  given posterior or ensemble draws and the score of the distribution
  they claim to represent, the test asks whether the draws actually
  follow it. It is sensitive to mean, variance, and tail
  mis-specification, and calibrates the degenerate U-statistic null with
  a wild bootstrap (Chwialkowski et al., 2016).
- The default base kernel is the inverse multi-quadric (IMQ), which
  detects non-convergence in regimes where the Gaussian kernel is blind
  as dimension grows (Gorham & Mackey, 2017); the Gaussian (RBF) base
  kernel remains available via `kernel = "rbf"`.
- New
  [`gaussian_score()`](https://max578.github.io/kernR/reference/gaussian_score.md):
  a score-function factory for a multivariate-normal target, for use as
  the `score` argument of
  [`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md).
- New
  [`concordance_test()`](https://max578.github.io/kernR/reference/concordance_test.md):
  a kernel k-sample concordance test asking whether several samples –
  posterior draws from different inference engines, or scenario
  ensembles from different simulators – come from a common distribution.
  The statistic is the summed pairwise Maximum Mean Discrepancy with a
  single joint-permutation null (so the family-wise error is
  controlled), and the result carries the full pairwise discrepancy
  matrix, so a rejection localises *which* source diverges and on which
  margin.
- New
  [`numeric_score()`](https://max578.github.io/kernR/reference/numeric_score.md):
  a finite-difference score adapter that turns any (possibly
  unnormalised) log density into the score
  [`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md)
  needs, so a target need only be expressible as a log-density function,
  not hand-differentiated.
- New vignette *Calibration and concordance: kernR’s validation layer*
  tying
  [`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md),
  [`concordance_test()`](https://max578.github.io/kernR/reference/concordance_test.md),
  and
  [`numeric_score()`](https://max578.github.io/kernR/reference/numeric_score.md)
  together.

## kernR 0.3.1

### Testing

- New end-to-end analytical-correctness test (`test-end-to-end.R`). One
  confounded data-generating process is run through the whole pipeline
  and every analytical corner is checked for a meaningful, correct
  verdict: marginal
  [`hsic_test()`](https://max578.github.io/kernR/reference/hsic_test.md)
  power and independence;
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  removing a purely confounder-induced association while detecting a
  genuine causal one; propensity recovery;
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  power, Type I control, and double robustness (AIPW and IPW-only
  fallback agree);
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md);
  two-sample
  [`mmd_test()`](https://max578.github.io/kernR/reference/mmd_test.md);
  Nystrom and RFF agreement with exact HSIC; hierarchical within-cluster
  Type I control; full-pipeline seed reproducibility; and
  permutation-null calibration.
- New coverage for the public density-ratio API and weight diagnostics
  (`test-density-ratio-api.R`):
  [`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md)
  /
  [`predict_density_ratio()`](https://max578.github.io/kernR/reference/predict_density_ratio.md)
  round-trip and reproducibility,
  [`plot_weights()`](https://max578.github.io/kernR/reference/plot_weights.md),
  and the new
  [`print.cme_fit()`](https://max578.github.io/kernR/reference/print.cme_fit.md)
  method.

### Minor improvements and fixes

- New [`print()`](https://rdrr.io/r/base/print.html) method for
  [`fit_cme()`](https://max578.github.io/kernR/reference/fit_cme.md)
  objects
  ([`print.cme_fit()`](https://max578.github.io/kernR/reference/print.cme_fit.md)).
- `@family` tags added across the exported API so the documentation
  cross-links related functions;
  [`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md)’s
  example now runs (`\donttest` rather than `\dontrun`).
- `R/sensitivity.R` split: the
  [`hsic_sensitivity()`](https://max578.github.io/kernR/reference/hsic_sensitivity.md)
  S3 methods now live in `R/sensitivity-methods.R`.
- Dropped the `Remotes: github::max578/PESTO` line now that PESTO (\>=
  0.4.1) is served from the max578 r-universe; the CI
  `extra-repositories` entry resolves it.

## kernR 0.3.0

### Correctness

- **DR-DATE and DR-DETT are now genuinely doubly robust.**
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  previously fitted a conditional mean embedding outcome model and then
  discarded it, returning an inverse-probability-weighted statistic
  regardless of `outcome_model` – so `outcome_model = "krr"` and
  `"zero"` gave identical results despite the documented
  double-robustness claim. The statistic now forms the augmented (AIPW)
  counterfactual mean embeddings, consistent if *either* the propensity
  or the outcome model is correctly specified (Fawkes, Hu, Evans &
  Sejdinovic, 2024).
- **DR-DETT control reweighting corrected.** The effect-on-the-treated
  control counterfactual was reweighting controls by the inverted
  treatment odds `(1 - e) / e`; it now uses the correct treatment odds
  `e / (1 - e)` with an augmented outcome-model correction on the
  control arm.
- **`seed=` now makes permutation tests reproducible.** The C++
  permutation routines drew from Armadillo’s internal RNG, which ignores
  [`set.seed()`](https://rdrr.io/r/base/Random.html); they now draw
  through R’s RNG, so a fixed `seed` reproduces the null distribution
  and p-value of
  [`hsic_test()`](https://max578.github.io/kernR/reference/hsic_test.md),
  [`mmd_test()`](https://max578.github.io/kernR/reference/mmd_test.md),
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md),
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
  and the permutation-based sensitivity paths exactly.
- **[`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md)
  no longer silently swallows within-cluster failures.** Failed
  within-cluster sub-tests are counted and surfaced via a warning (or an
  error if every eligible cluster fails). Clusters too small for the
  chosen sub-test (DR sub-tests need at least 30 observations) are now
  skipped with a clear message and *excluded* from the within-cluster
  average, rather than silently contributing zero.
- Integer-overflow hardening in the C++ HSIC normaliser
  (`(double)(n * n)` to `(double)n * n`).

### Features

- [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  and
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
  gain `cross_fit` (default `TRUE`) and `n_folds` arguments: both
  nuisances are cross-fitted and evaluated out-of-fold, as the doubly
  robust theory requires under flexible nuisance estimators
  (Chernozhukov et al., 2018).
- [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  and
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
  gain `min_ess_fraction` and now report the per-arm effective sample
  size (`ess`, `ess_warning`), warning when the inverse-probability
  weights collapse.
- [`estimate_propensity()`](https://max578.github.io/kernR/reference/estimate_propensity.md)
  gains a `seed` argument for reproducible cross-fitting folds.

### Documentation and packaging

- Dropped unused `Suggests` (`future`, `future.apply`, `ggplot2`,
  `viridisLite`); raised the `PESTO` floor to the tested `>= 0.4.1`.
- Removed an unpublishable talk citation from
  [`aggregate_downscale()`](https://max578.github.io/kernR/reference/aggregate_downscale.md).
- Corrected a mislabelled “two-sided” comment on the (correct, one-sided
  upper-tail) HSIC permutation p-value.

## kernR 0.2.0

First publish of the local development line to AAGI-AUS. Lands the
0.0.0.9001 → 0.0.0.9015 cycle on top of the existing AAGI v0.1.x
lineage; subsequent 0.0.0.x history below is retained as the per-feature
changelog. The version-number jump (origin v0.1.1 → v0.2.0) signals the
substantial new public surface arriving in this release.

### Public surface (31 exports)

- **Kernel primitives**:
  [`kernel_spec()`](https://max578.github.io/kernR/reference/kernel_spec.md),
  [`kernel_matrix()`](https://max578.github.io/kernR/reference/kernel_matrix.md),
  [`select_bandwidth()`](https://max578.github.io/kernR/reference/select_bandwidth.md).
- **Independence and two-sample tests**:
  [`hsic_test()`](https://max578.github.io/kernR/reference/hsic_test.md),
  [`mmd_test()`](https://max578.github.io/kernR/reference/mmd_test.md),
  [`hsic_test_nystrom()`](https://max578.github.io/kernR/reference/hsic_test_nystrom.md).
- **Causal association**:
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  (backdoor-adjusted HSIC; Hu, Sejdinovic & Evans, JMLR 2024).
- **Distributional treatment effects**:
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md),
  [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md),
  [`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md),
  [`kernel_causal_test()`](https://max578.github.io/kernR/reference/kernel_causal_test.md)
  (Fawkes, Hu, Evans & Sejdinovic, TMLR 2024).
- **Hierarchical / clustered designs**:
  [`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md)
  with within-cluster permutation.
- **Sensitivity and identifiability**:
  [`hsic_identifiability()`](https://max578.github.io/kernR/reference/hsic_identifiability.md),
  [`hsic_sensitivity()`](https://max578.github.io/kernR/reference/hsic_sensitivity.md)
  (Da Veiga 2015; conditional-permutation null for total-order
  significance).
- **Density-ratio and propensity**:
  [`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md),
  [`predict_density_ratio()`](https://max578.github.io/kernR/reference/predict_density_ratio.md),
  [`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md)
  (logistic / ranger / xgboost / proxymix backends);
  [`estimate_propensity()`](https://max578.github.io/kernR/reference/estimate_propensity.md),
  [`assess_overlap()`](https://max578.github.io/kernR/reference/assess_overlap.md),
  [`plot_weights()`](https://max578.github.io/kernR/reference/plot_weights.md),
  [`effective_sample_size()`](https://max578.github.io/kernR/reference/effective_sample_size.md).
- **Low-rank acceleration**:
  [`nystrom_factor()`](https://max578.github.io/kernR/reference/nystrom_factor.md)
  (Williams & Seeger 2001),
  [`rff_features()`](https://max578.github.io/kernR/reference/rff_features.md)
  (Rahimi & Recht 2007).
- **Kernel downscaling and distribution regression**:
  [`kernel_downscale()`](https://max578.github.io/kernR/reference/kernel_downscale.md)
  (Park, Muandet, Fukumizu & Sejdinovic 2013),
  [`fit_cme()`](https://max578.github.io/kernR/reference/fit_cme.md),
  [`dist_regression()`](https://max578.github.io/kernR/reference/dist_regression.md)
  (Szabó, Sriperumbudur, Póczos & Gretton 2016),
  [`aggregate_downscale()`](https://max578.github.io/kernR/reference/aggregate_downscale.md),
  [`posterior_sample_aggregate()`](https://max578.github.io/kernR/reference/posterior_sample_aggregate.md).
- **Posterior-predictive check + PESTO contract**:
  [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md)
  (consumes
  [`PESTO::pesto_ensemble_manifest`](https://max578.github.io/PESTO/reference/pesto_ensemble_manifest.html)
  via S3 dispatch).
- **Design**:
  [`lhs_design()`](https://max578.github.io/kernR/reference/lhs_design.md)
  Latin-hypercube helper.

### Cross-package contracts

- Imports `PESTO (>= 0.3.0)` for the `pesto_ensemble_manifest` S7 class.
- Optional `proxymix (>= 0.3.0)` in `Suggests` as a density-ratio
  backend
  ([`requireNamespace()`](https://rdrr.io/r/base/ns-load.html)-guarded).

### Documentation

- 12 vignettes covering: quick start, bd-HSIC tutorial, DR-DATE/ DETT
  tutorial, hierarchical data, HSIC identifiability, HSIC sensitivity,
  MMD posterior-predictive check, DR-DATE scenario via PESTO manifest,
  hierarchical bd-HSIC, Nyström acceleration, proxymix binding, kernel
  downscaling.

### R CMD check posture

`R CMD check --as-cran` on the AAGI / CI Linux environment is expected
to report 0 errors / 0 warnings / a small number of environmental NOTEs
(new-submission boilerplate, HTML Tidy version on macOS). Two
Apple-clang-21 toolchain WARNINGs surface only on the maintainer’s local
machine (R’s own `R_ext/Boolean.h` and a personal `~/.R/Makevars`); both
are absent on CRAN’s build farm and on standard GitHub Actions runners.

### Historical development log

All historical entries below are retained for full traceability
(0.0.0.9001 sole-authorship consolidation → 0.0.0.9015 third downscaling
method).

### kernR 0.0.0.9015

#### Third downscaling method: `aggregate_downscale()`

Closes the orchestra-completion gap surfaced after the 2026-05-16
deferral closeout: a downscaling method for the *no-paired-training-
data* regime, where only the aggregate observation and a known
aggregator are available. Companion to the proxymix Tier-2 stub
`from_aggregate_likelihood()`, hosted on the kernR (consumption) side so
proxymix’s CRAN pre-submission stays untouched.

- New export `aggregate_downscale(y, aggregator, latent_prior, ...)`.
  Dispatches on the aggregator’s class:
  - **Linear matrix `A`** — closed-form per-component Kalman update plus
    mixture-weight reweighting by per-component evidence
    `N(y | A mu_k, A Sigma_k A^T + sigma_y^2 I)`.
  - **Function `T(x)`** — importance sampling within each prior
    component (`n_samples_per_component` draws; ESS-floor
    `min_ess_fraction` reliability gate with explicit
    [`warning()`](https://rdrr.io/r/base/warning.html) on collapse).
- New export
  [`posterior_sample_aggregate()`](https://max578.github.io/kernR/reference/posterior_sample_aggregate.md)
  for drawing from the posterior mixture (downstream uncertainty
  propagation).
- Accepts the latent prior either as a list
  `(means, covariances, weights)` or as any object exposing those slots
  — including
  [`proxymix::fit_proxymix()`](https://max578.github.io/proxymix/reference/fit_proxymix.html)
  results (gated via
  [`methods::slot()`](https://rdrr.io/r/methods/slot.html), no hard
  dependency added).
- Vignette `kernR-downscaling.Rmd` reframed from “Two flavours” to
  “Three flavours”; full comparison table.
- 8 new test blocks at `tests/testthat/test-aggregate-downscale.R`:
  single-component closed-form recovery (Kalman update exact);
  two-component mixture reweighting toward the likely cluster;
  non-linear IS path runs with valid moments and p.s.d. covariance;
  reproducibility under seed; ESS-floor warning fires under collapse;
  [`posterior_sample_aggregate()`](https://max578.github.io/kernR/reference/posterior_sample_aggregate.md)
  recovers the posterior mean; input validation; proxymix `gmm_fit`
  prior accepted via slot extraction (skipped when proxymix absent).

This is the **third** kernR downscaling method, structurally distinct
from
[`kernel_downscale()`](https://max578.github.io/kernR/reference/kernel_downscale.md)
(CME, paired training data) and
[`dist_regression()`](https://max578.github.io/kernR/reference/dist_regression.md)
(bag-of-points, distribution-level regression). Each occupies a
different cell of the (training-data-shape × aggregator-knowledge)
matrix.

### kernR 0.0.0.9014

#### Deferral closeout (post 2026-05-16 critical review)

Closes the three kernR-side tickets named as deferred in
`DRAINSTORMING/reports/orchestra_critical_review_response_2026-05-16.md`:
density-ratio fit/predict refactor, backend diagnostics, and properly
null-calibrated total-order significance test.

##### Density-ratio fit/predict refactor (closes P0 [\#2](https://github.com/max578/kernR/issues/2))

- New exports: `fit_density_ratio(x, z, method, ...)` and
  `predict_density_ratio(object, new_x, new_z, type = c("log_ratio", "weight", "ratio"))`.
  All four backends (`logistic`, `ranger`, `xgboost`, `proxymix`) return
  a `density_ratio_fit` object that can be applied to held-out rows.
- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  now **honours the documented train/test split**: fits density-ratio on
  the training half, predicts on the held-out test half. The runtime
  warning about the sample-split leak from 0.0.0.9013 is therefore
  retired. Closes P0 [\#2](https://github.com/max578/kernR/issues/2) of
  the critical review.
- Internal ratio computation is now in **log-space** end-to-end
  (`log_ratio = log(p_joint) - log(p_marg)` for proxymix;
  `log_ratio = log(p) - log(1-p) + log(n_noise)` for classifier
  backends). Numerically stable on extreme tails.
- `bd_hsic_test()$density_ratio_fit` carries the fitted model so callers
  can inspect backend diagnostics.
- [`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md)
  retained as a thin backwards-compatible wrapper that fits and predicts
  on the same data; new code should prefer the explicit fit/predict
  pair.

##### Backend diagnostics for proxymix (closes P1 [\#3](https://github.com/max578/kernR/issues/3))

- `fit_density_ratio(method = "proxymix")` now surfaces per-GMM
  convergence diagnostics on `fit$diagnostics`: `joint_converged`,
  `marg_converged`, `joint_loglik`, `marg_loglik`, `joint_bic`,
  `marg_bic`, `joint_aic`, `marg_aic`, `joint_iterations`,
  `marg_iterations`, `n_components`.
- `print.density_ratio_fit()` summarises components + BIC + per-GMM
  convergence on screen.

##### Conditional-permutation total-order significance (closes P0 [\#1](https://github.com/max578/kernR/issues/1) remaining work)

- New arg `total_order_test = c("none", "cond_perm")`. When
  `"cond_perm"`: cluster the design points by `X_{~j}` similarity
  (k-means, `n_clusters_cp` bins; `"auto"` chooses
  `min(floor(n / 5), 20)`); within each cluster permute `Y`; recompute
  `T_j` on each of `n_permutations` permuted designs; report
  `p = (1 + #{T_perm ≥ T_obs}) / (1 + n_permutations)`.
- This is a **properly null-calibrated** test against
  `H_0: X_j ⫫ Y | X_{~j}`, distinct from (and replacing) the retracted
  0.0.0.9012 pair-bootstrap method. The `total_order_test` flag on the
  result distinguishes the new mode from the retracted one.
- Result list re-populates `p_value_total_order` and
  `p_value_total_order_adjusted` under the new mode. The grid-wide
  `p_adjust` applies as for first-order p-values.
- [`print()`](https://rdrr.io/r/base/print.html) surfaces a
  `min_p_total` column when `total_order_test = "cond_perm"`, with an
  annotation naming the null tested.
- Regression test asserts that under pure-noise `Y`, the new method does
  **not** systematically reject — at least one parameter’s raw p-value
  remains ≥ 0.05 (the 0.0.0.9012 failure mode is pinned).
- Defunct-arg error for `total_order_p_value` updated to point at both
  `total_order_ci` (uncertainty) and `total_order_test = "cond_perm"`
  (significance).

##### Test counts

Test suites at L99-coverage: density-ratio fit/predict + diagnostics +
refactored bd-HSIC + cond_perm calibration on additive and pure-noise
designs.

### kernR 0.0.0.9013

#### Pick-Freeze p-value retraction (post critical-review, 2026-05-16)

The 0.0.0.9012 `total_order_p_value = TRUE` mode was found by critical
review to be **not null-calibrated**. The pair-bootstrap samples the
empirical joint distribution, not a null-of-no-effect, so under
pure-noise `Y` every parameter was assigned a tiny p-value
(`p ≈ 1/(1 + B)`) by mechanical bootstrap geometry rather than real
signal. The orchestra smoke output `active min-p = inert min-p = 0.010`
was the visible failure.

Changes:

- `total_order_p_value` arg is **defunct**. Passing any non-`NULL` value
  now errors with a pointer to `total_order_ci`. Code that used the
  field must migrate.
- New arg `total_order_ci = TRUE` activates a pair-bootstrap percentile
  CI on the index `T_j` itself — uncertainty quantification, not a
  hypothesis test.
- Result list loses `p_value_total_order` and
  `p_value_total_order_adjusted`. The CI fields `ci_total_order_lower` /
  `ci_total_order_upper` remain (still valid).
- [`print()`](https://rdrr.io/r/base/print.html) drops the misleading
  `min_p_total` column; instead shows a `T_CI` range when
  `total_order_ci = TRUE`, with an explicit “NOT a significance test”
  caveat.
- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) loses
  the p-value columns; retains CI columns.
- Test suite picks up a critical-review regression test that asserts no
  significance fields are returned under pure-noise `Y`, plus a
  defunct-arg-error test.
- Docs
  ([`?hsic_sensitivity`](https://max578.github.io/kernR/reference/hsic_sensitivity.md)
  Details + `vignettes/kernR-sensitivity.Rmd`) rewritten to reflect the
  retraction and the still-open future-work item: a properly
  null-calibrated total-order significance test (candidate path:
  conditional-independence rather than the marginal complement
  formulation).

A separate `feedback_total_order_calibration.md` memory entry has been
written to ensure the lesson — “bootstrap-around-empirical is not a
null” — persists across sessions.

### kernR 0.0.0.9012

#### Pick-Freeze bootstrap p-values for total-order HSIC sensitivity

- [`hsic_sensitivity()`](https://max578.github.io/kernR/reference/hsic_sensitivity.md)
  gains three new arguments: `total_order_p_value` (logical, default
  `FALSE` — backwards-compatible), `n_bootstrap` (integer, default
  `200L`), and `ci_level` (numeric, default `0.95`). When activated,
  computes Pick-Freeze pair-bootstrap p-values for the null
  `H_0: T_j = 0` and percentile CIs for each total-order index.
- Result list picks up four new fields when active:
  `p_value_total_order`, `p_value_total_order_adjusted`,
  `ci_total_order_lower`, `ci_total_order_upper`. The grid-wide
  `p_adjust` method (default BH) applies to the total-order p-value grid
  as well as the first-order grid.
- [`print()`](https://rdrr.io/r/base/print.html) method surfaces a
  `min_p_total` column when total-order p-values are present;
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) exposes
  the four new fields as long-format columns alongside the existing
  first-order ones.
- Closes the v0.0.0.9006 deferred item (“Total-order p-values explicitly
  deferred and documented”) from the B5 total-order extension.
  Permutation null is not the right inference for `T_j = 0` — under
  marginal independence `T_j` is `1`, not `0` — hence the bootstrap
  formulation (Da Veiga 2015 §4).
- New tests at `tests/testthat/test-sensitivity.R` (8 new blocks):
  population, backwards-compat, validation, reproducibility,
  additive-case CI claim, kwarg validation.

### kernR 0.0.0.9011

#### Cross-package contract formalisation

- `proxymix (>= 0.3.0)` formally declared in `Suggests:` to match the
  optional density-ratio backend already wired in 0.0.0.9010. Closes the
  DESCRIPTION-vs-NEWS gap noted during the 2026-05-16 cross-workspace
  orchestra audit.
- New vignette `kernR-proxymix-binding.Rmd` — single-screen demo of all
  four
  [`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md)
  backends (`logistic`, `ranger`, `xgboost`, `proxymix`) on one toy
  confounded problem, with ESS, weight-range, and bd-HSIC p-value
  tabulated side-by-side. Chunks are guarded by
  [`requireNamespace("proxymix")`](https://github.com/max578/proxymix);
  the vignette renders unconditionally and degrades gracefully when
  proxymix is unavailable.
- No behavioural change to any exported function. Soft dependency only;
  CRAN-bound builds without proxymix remain green.

### kernR 0.0.0.9010

#### proxymix density-ratio backend (UQ ag-stack roadmap §C1)

- [`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md)
  gains a fourth backend, `method = "proxymix"`. Fits Gaussian-mixture
  proxies (Hoek & Elliott, 2024) to the joint and product-of-marginals
  sample clouds via `proxymix::fit_proxymix(regime = "sample")` and
  computes pointwise density ratios from
  [`proxymix::dgmm()`](https://max578.github.io/proxymix/reference/dgmm.html)
  evaluations. Useful when the underlying densities are multimodal or
  when NCE-classifier calibration is unreliable.
- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  exposes the new option via `density_ratio = "proxymix"` — the
  cross-package wedge between kernR (verdict) and proxymix
  (density-ratio bridge) in the UQ ag stack.
- New argument `proxymix_components =` (default `2L`) sets the
  Gaussian-mixture component count per density.
- `proxymix (>= 0.3.0)` added to `Suggests` (soft dependency,
  GRDC-firewalled, MIT).
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html) guard in
  the dispatch emits a clear install hint when proxymix is unavailable.
- New tests at `tests/testthat/test-density-ratio-proxymix.R`
  (`skip_if_not_installed("proxymix")` so CRAN’s farm and downstream
  users without proxymix are unaffected).
- DR-DATE /
  [`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md)
  still uses logistic / ranger / xgboost propensity backends.
  Proxymix-via-propensity is a different statistical task (modelling
  `P(T = 1 | X)` rather than a density ratio between two sample clouds)
  and is tracked as future work.

#### Contract symmetry: `mmd_ppc()` for the PESTO 0.3.0 manifest

- New
  [`mmd_ppc.pesto_ensemble_manifest()`](https://max578.github.io/kernR/reference/mmd_ppc.md)
  S3 method —
  [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md) now
  consumes a
  [`PESTO::pesto_ensemble_manifest`](https://max578.github.io/PESTO/reference/pesto_ensemble_manifest.html)
  directly, completing the v0.3.0 cross-package contract symmetry
  alongside
  [`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md).
  Posterior-predictive sample comes from `m@outputs`; the user must
  supply held-out `observed` (the manifest’s `obs_target` slot is a
  single nobs-dim point — the data the posterior was fit to — and is
  unsuitable as a two-sample comparator).
- New `outputs =` argument (parallel to
  [`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md)’s
  convention) lets the user focus the check on specific observation
  columns.
- `R/zzz.R` `.onLoad()` now calls
  [`registerS3method()`](https://rdrr.io/r/base/ns-internal.html) to
  wire the method up under PESTO’s package-qualified S7 class string
  (`"PESTO::pesto_ensemble_manifest"`) — standard
  [`UseMethod()`](https://rdrr.io/r/base/UseMethod.html) dispatch can’t
  reach it via the bare-name function file name because R can’t parse
  `::` in an S3-method identifier.
- `kernR-ppc` vignette extended with a cross-package handoff section
  demonstrating both true out-of-sample and retrodictive use against the
  new contract.

### kernR 0.0.0.9009

#### Fixes to §B2 (`dr_date_scenario()`) shipped earlier in 0.0.0.9007

- Class detection: S7 sets the S3 class attribute to the
  **package-qualified** `"PESTO::pesto_ensemble_manifest"` (plus
  `"S7_object"`), not the bare class name. `.validate_manifest_pair()`
  now accepts both qualified and bare forms via a new
  `.is_pesto_manifest()` helper.
- `PESTO` is now referenced via
  `@importFrom PESTO pesto_ensemble_manifest as_manifest` in
  `R/kernR-package.R`, clearing the “Namespace in Imports field not
  imported from: PESTO” NOTE without moving the dep to Suggests.
- Test helper rewritten: the canonical ag-scenario use case is **one
  PESTO posterior, forward-simulated under two scenarios** (same params,
  different outputs) — not two independent PESTO calibrations on
  different data (which would produce divergent posteriors and violate
  DR-DATE’s positivity assumption, returning `p ≈ 1`). Test and vignette
  now both reflect the canonical pattern, with a documented escape hatch
  for the different-posteriors case.
- `R CMD check --as-cran` now returns 0 errors / 0 notes / 2 baseline
  WARNINGs (unchanged local-env structural — gate held).

### kernR 0.0.0.9008

#### New features — kernel-based downscaling

Two complementary downscaling primitives, both rooted in the
Park-Muandet-Fukumizu-Sejdinovic / Szabó-Sriperumbudur-Póczos-Gretton
family of RKHS regression methods.

- `kernel_downscale(coarse, fine, new_coarse, ...)`: vector-in /
  vector-out kernel-based downscaling via conditional mean embedding
  (Park, Muandet, Fukumizu, Sejdinovic 2013). Trains a CME on paired
  `(coarse, fine)` data and predicts fine-resolution outputs at new
  coarse inputs. Multi-output `fine` supported. Lambda by LOO-CV by
  default. S3: `print`, `as.data.frame`. Returns the `n_new x n_train`
  weight matrix on demand.
- `dist_regression(bags, y, ...)`: bag-in / vector-out distribution
  regression (Szabó, Sriperumbudur, Póczos, Gretton 2016). Each input is
  a *bag of points* mapped to its empirical mean embedding;
  `outer = "linear"` (inner-product of embeddings) or `"rbf"` (Gaussian
  over embedding-space distance). Variable bag sizes supported.
  Multivariate `y` supported.
  [`predict()`](https://rdrr.io/r/stats/predict.html) method for
  out-of-bag prediction. S3: `print`, `as.data.frame`.
- [`fit_cme()`](https://max578.github.io/kernR/reference/fit_cme.md) and
  [`predict.cme_fit()`](https://max578.github.io/kernR/reference/predict.cme_fit.md)
  are now exported (previously `@keywords internal`); they remain the
  lower-level building block, with
  [`kernel_downscale()`](https://max578.github.io/kernR/reference/kernel_downscale.md)
  as the user-facing wrapper.
- New vignette `kernR-downscaling`: covers both methods with worked
  ag-systems examples (coarse climate → paddock yield; bag-of-soil-cores
  → paddock yield).

### kernR 0.0.0.9007

#### New features (UQ ag-stack roadmap §B2)

- `dr_date_scenario(baseline, intervention, ...)` — DR-DATE
  distributional treatment-effect test for the **two-scenario APSIM use
  case**, where `baseline` and `intervention` are
  [`PESTO::pesto_ensemble_manifest`](https://max578.github.io/PESTO/reference/pesto_ensemble_manifest.html)
  objects (the v0.3.0 cross-package S7 contract). Pools parameters as
  covariates, outputs as the outcome, scenario label as binary
  treatment; dispatches to the existing
  [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  machinery. Returns a `dr_date_scenario` (subclass of
  `kernel_test_result`) carrying both run-ids plus a directly actionable
  verdict line.
- `print.dr_date_scenario()` — verdict-focused printer.
- New vignette: `kernR-drdate-scenario` — synthetic linear-Gaussian
  scenario contrast end-to-end (PESTO IES → manifest → DR-DATE).
- `PESTO (>= 0.3.0)` becomes a hard `Imports:` so the S7 contract
  resolves at install time.

#### Notes

- This is the kernR-side counterpart of PESTO §A5 (which shipped the
  `pesto_ensemble_manifest` S7 class). The legacy lightweight
  [`pesto_ensemble()`](https://max578.github.io/kernR/reference/pesto_ensemble.md)
  S3 class for
  [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md) is
  unchanged; a future release will add a
  [`mmd_ppc.pesto_ensemble_manifest()`](https://max578.github.io/kernR/reference/mmd_ppc.md)
  method for consistency with the new contract.
- Proxymix density-ratio backend (roadmap §C1) will become a fourth
  `propensity_model` option once landed; tracked as future work.

### kernR 0.0.0.9006

#### New features

- [`hsic_sensitivity()`](https://max578.github.io/kernR/reference/hsic_sensitivity.md)
  gains `total_order = FALSE` argument (default; backwards-compatible).
  When `TRUE`, computes total-order indices via Da Veiga’s complement
  formulation
  `T_j = 1 - HSIC(X_{~j}, Y) / sqrt(HSIC(X_{~j}, X_{~j}) HSIC(Y, Y))`,
  where `X_{~j}` is the design matrix with column `j` removed.
  `T_j - S_j` (returned in the result and shown in `print`) quantifies
  the contribution of `X_j` through *interactions* with other
  parameters. Result gains `index_total_order` (`p x q` matrix),
  `statistic_total_order`, and `total_order` (logical flag) fields.
- [`plot.hsic_sensitivity()`](https://max578.github.io/kernR/reference/plot.hsic_sensitivity.md)
  gains `which = c("first", "total", "both")` argument; `"both"`
  produces side-by-side first-vs-total bars.
- `as.data.frame.hsic_sensitivity()` includes total-order columns when
  present.
- B5 vignette `kernR-sensitivity` extended with a pure-interaction
  example (Y = X1 \* X2) demonstrating S ~ 0 but T strong; and a
  near-additive contrast where T ~ S.

#### Notes

- Total-order permutation p-values are intentionally not computed. The
  natural null for `T_j = 0` is conditional independence of `X_j` and
  `Y` given `X_{~j}` – genuinely harder than the marginal-HSIC
  permutation. Indices are interpreted directly; future work may add
  Pick-Freeze-style p-values.
- Nystrom acceleration for total-order is also deferred. The naive
  materialisation `F F^T` is slower than exact computation at typical
  kernR scales; the proper unblock is a factor-only HSIC primitive
  (Nystrom-on-Nystrom), which is now the natural next acceleration item.

### kernR 0.0.0.9005

#### New features

- [`nystrom_factor()`](https://max578.github.io/kernR/reference/nystrom_factor.md):
  Nystrom low-rank kernel factorisation (Williams & Seeger, 2001).
  Returns an `n x m` factor `F` with `F %*% t(F) \approx K` for any
  \[kernel_spec()\]. `O(n m^2)` construction, `O(n m)` storage. Honours
  DESCRIPTION’s Nystrom claim.
- [`rff_features()`](https://max578.github.io/kernR/reference/rff_features.md):
  Random Fourier Features (Rahimi & Recht, 2007) for RBF kernels.
  Returns an `n x D` feature matrix with `Phi %*% t(Phi) \approx K`.
  Data-independent random projection. Honours DESCRIPTION’s RFF claim.
- [`hsic_test_nystrom()`](https://max578.github.io/kernR/reference/hsic_test_nystrom.md):
  Drop-in accelerated HSIC independence test via low-rank factorisation.
  `method = "nystrom"` (default) or `"rff"`. `O(n m_x m_y)` per
  permutation (vs `O(n^2)` for the exact test); verdict-equivalent to
  [`hsic_test()`](https://max578.github.io/kernR/reference/hsic_test.md)
  at moderate `m`. Uses the biased HSIC estimator (the form that factors
  cleanly through low-rank approximations).
- New vignette `kernR-nystrom`: correctness check + scaling benchmark +
  when-to-use guide.

#### Release-gate investigation (no package change)

- Confirmed that both observed `R CMD check --as-cran` WARNINGs on the
  development machine are local-environment artifacts:
  - `-Wno-unused-command-line-argument` and `-mcpu=native` come from the
    user’s global `~/.R/Makevars`; bypassing it via
    `R_MAKEVARS_USER=/dev/null` removes the “compilation flags” WARNING.
  - The install WARNING is from R’s own `R_ext/Boolean.h:62` using a
    `#pragma clang diagnostic ignored "-Wfixed-enum-extension"` that
    bleeding-edge Apple clang 21.0.0 (MacOSX26.4.1.sdk) does not
    recognise. Not a kernR issue; will not appear on CRAN’s build farm.
    Documented in PROJECT_LOG.

### kernR 0.0.0.9004

#### New features

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  gains `cluster_id =` and `permutation =` arguments, implementing
  roadmap item **B4** (hierarchical bd-HSIC). When `cluster_id` is
  supplied, the permutation null is built by within-cluster reshuffling
  of `y` (the safer default for clustered ag designs); the result
  carries `permutation_scheme`, `cluster_id`, `cluster_levels`, and a
  `per_cluster_statistic` stratified breakdown. Backwards-compatible:
  `cluster_id = NULL` preserves the original Hu/Sejdinovic/Evans
  propensity-cluster behaviour.
- [`hsic_sensitivity()`](https://max578.github.io/kernR/reference/hsic_sensitivity.md):
  First-order HSIC-Sensitivity Index per Da Veiga 2015 – normalised HSIC
  bounded in `[0, 1]`, Sobol-comparable in scale, captures
  distributional effects Sobol misses (variance, skewness, tails). S3
  methods: `print`, `plot`, `as.data.frame`. Implements roadmap item
  **B5** (first-order; total-order intentionally deferred until Nystrom
  acceleration lands). Reuses the per-column kernel-matrix cache pattern
  from
  [`hsic_identifiability()`](https://max578.github.io/kernR/reference/hsic_identifiability.md).
- New vignettes:
  - `kernR-hierarchical-bdhsic`: multi-site stub design comparing naive
    vs within-cluster permutation; per-site stratified contributions.
  - `kernR-sensitivity`: HSIC-SI on a stub APSIM-like simulator with
    mean / variance / tail / inert effects; demonstrates the
    distributional-effect catch.

#### Release-gate cleanup

- Added `@importFrom stats weighted.mean` (clears NOTE on missing global
  function definition).
- Escaped `{` / `}` in math expressions in three Rcpp roxygen blocks
  (`mmd2_unbiased_cpp`, `rulsif_solve_cpp`, `weighted_hsic_stat_cpp`)
  using `\deqn{...}{...}` form (clears NOTE on Rd `Lost braces`).
- `R CMD check --as-cran` is now **0 errors / 2 WARNINGs / 0 NOTES**;
  the remaining WARNINGs are the toolchain-level non-portable Makevars
  flags (`-Wno-unused-command-line-argument`, `-mcpu=native`), restored
  at the FLIBS portability release-gate ritual, per the workspace’s
  release-gate procedure.

### kernR 0.0.0.9003

#### New features

- [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md):
  Posterior-predictive check via MMD two-sample test. Returns the
  standard `kernel_test_result` plus a Shannon-information *surprise*
  diagnostic (`-log2(p_value)`) and an explicit reject/accept verdict at
  level `alpha`. Implements roadmap item **B3**.
- [`pesto_ensemble()`](https://max578.github.io/kernR/reference/pesto_ensemble.md):
  Lightweight constructor + S3 class (`pesto_ensemble`) bundling a
  posterior-predictive sample matrix, optional held-out observations,
  and free-form metadata. Defines the kernR-side schema of the
  cross-package PESTO -\> kernR contract until PESTO’s native emitter
  lands.
  [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md)
  dispatches on it.
- New vignette `kernR-ppc`: walkthrough on a stubbed ensemble across
  calibrated / narrow-variance / mean-shifted scenarios.

### kernR 0.0.0.9002

#### New features

- [`hsic_identifiability()`](https://max578.github.io/kernR/reference/hsic_identifiability.md):
  HSIC-based pre-IES screening that flags unidentifiable APSIM (or any
  simulator) parameters before ensemble-smoother calibration. Returns a
  `p x q` grid of HSIC statistics + permutation p-values across
  parameters and outputs, with Benjamini-Hochberg adjustment by default.
  S3 methods: `print`, `summary`, `plot`, `as.data.frame`. Implements
  roadmap item **B1**.
- [`lhs_design()`](https://max578.github.io/kernR/reference/lhs_design.md):
  Lightweight Latin-hypercube design helper over bounded parameter
  ranges; base-R only.
- New vignette `kernR-identifiability`: walkthrough of the pre-IES
  screening workflow on a stubbed APSIM archetype.

### kernR 0.0.0.9001

#### Authorship & administrative

- Sole authorship by Max Moldovan (`aut`, `cre`, `cph`). D. Sejdinovic
  removed from `Authors@R`; paper citations to Hu/Sejdinovic/Evans (JMLR
  2024. and Fawkes/Hu/Evans/Sejdinovic (TMLR 2024) retained throughout
        vignettes, man pages, and source comments as scientific
        attribution.
- Maintainer email corrected to `max.moldovan@adelaide.edu.au`.
- Vignette `author:` YAML headers updated.

### kernR 0.0.0.9000

- Initial development version.
- **Kernel engine**: RBF, Matern, linear, polynomial kernels with
  RcppArmadillo backend.
- **Bandwidth selection**: Median heuristic (Rcpp), Scott’s rule.
- **Base tests**:
  [`hsic_test()`](https://max578.github.io/kernR/reference/hsic_test.md)
  (independence),
  [`mmd_test()`](https://max578.github.io/kernR/reference/mmd_test.md)
  (two-sample).
- **Causal tests**:
  - [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md):
    Backdoor-adjusted HSIC for causal association testing.
  - [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md):
    Doubly robust distributional average treatment effect.
  - [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md):
    Doubly robust distributional effect on the treated.
- **Hierarchical**:
  [`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md)
  for nested/clustered data with within/between decomposition.
- **Unified interface**:
  [`kernel_causal_test()`](https://max578.github.io/kernR/reference/kernel_causal_test.md)
  with formula syntax `y ~ treatment | confounders`.
- **Density ratio estimation**: Logistic NCE via
  `glm`/`ranger`/`xgboost`; RuLSIF (kernel-based).
- **Propensity scores**: Cross-fitted estimation with trimming and
  diagnostics.
- **Diagnostics**:
  [`assess_overlap()`](https://max578.github.io/kernR/reference/assess_overlap.md),
  [`plot_weights()`](https://max578.github.io/kernR/reference/plot_weights.md),
  [`effective_sample_size()`](https://max578.github.io/kernR/reference/effective_sample_size.md).
- **Vignettes**: Quick start, bd-HSIC tutorial, DR-DATE/DETT tutorial,
  hierarchical data.
