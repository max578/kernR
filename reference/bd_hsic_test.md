# Backdoor-HSIC Test for Causal Association

Tests the do-null hypothesis H_0: p(y \| do(x)) = p\*(y) using a
kernel-based test with backdoor adjustment via density ratio estimation.
Detects causal associations including non-linear effects that standard
linear methods miss.

## Usage

``` r
bd_hsic_test(
  x,
  y,
  z,
  kernel_x = kernel_spec(),
  kernel_y = kernel_spec(),
  density_ratio = c("logistic", "ranger", "xgboost", "proxymix"),
  n_permutations = 500L,
  n_clusters = 40L,
  split_ratio = NULL,
  alpha = 0.05,
  seed = NULL,
  verbose = FALSE,
  cluster_id = NULL,
  permutation = c("auto", "within_cluster", "naive"),
  min_ess_fraction = 0.1
)
```

## Arguments

- x:

  Numeric vector or matrix. Treatment variable.

- y:

  Numeric vector or matrix. Outcome variable.

- z:

  Numeric matrix, data.frame, or data.table. Confounders.

- kernel_x:

  Kernel specification for treatment space. Default is RBF with median
  heuristic.

- kernel_y:

  Kernel specification for outcome space. Default is RBF with median
  heuristic.

- density_ratio:

  Character. Method for density ratio estimation: `"logistic"`
  (default), `"ranger"`, `"xgboost"` or `"proxymix"`. `"rulsif"` was
  withdrawn in 0.14.0 and now stops with an error of class
  `kernR_rulsif_withdrawn`. The `"proxymix"` backend fits
  Gaussian-mixture proxies to the joint and product-of-marginals sample
  clouds via classical EM (Hoek & Elliott, 2024), giving a parametric
  alternative to NCE-based classifiers; useful for multimodal densities
  or when classifier calibration is unreliable. Requires the `proxymix`
  package (`>= 0.3.0`).

- n_permutations:

  Integer. Number of permutations for the null distribution. Default is
  500.

- n_clusters:

  Integer. Largest number of propensity bins, in each cluster when
  `cluster_id` is supplied. Default is 40. A bin holds at least 5 rows,
  or 2 inside a cluster, so small samples get fewer bins. When the score
  takes no more values than there are bins, as with a few two-valued
  confounders, each value is a bin, however few its rows.

- split_ratio:

  Deprecated and ignored with a warning since 0.14.0: all rows are used
  for the fit and for the test.

- alpha:

  Not used. The result has a p-value and no verdict, so compare
  `p_value` with your own level.

- seed:

  Integer or `NULL`. Random seed for reproducibility.

- verbose:

  Logical. Print progress. Default is `FALSE`.

- cluster_id:

  Optional vector of length `nrow(x)` identifying design clusters (e.g.
  site, season, paddock, farm). Rows are then never permuted across
  clusters, and the propensity model gets a random intercept for them.
  For nested designs pass the innermost level. The result also carries a
  bd-HSIC computed inside each cluster.

- permutation:

  Character. Rows among which `y` is permuted:

  - `"auto"` (default): bins of the propensity score, inside each
    cluster when `cluster_id` is supplied. Needs `x` with one column.

  - `"within_cluster"`: whole clusters. Requires `cluster_id`. Use it
    when treatment was randomised inside the clusters.

  - `"naive"`: all rows. Use it only when `x` does not depend on `z`.

- min_ess_fraction:

  Numeric in `(0, 1)` or `0` / non-finite to disable. ESS-floor
  reliability gate (added 0.0.0.9013): if the weighted-HSIC effective
  sample size is below `min_ess_fraction * n`, a warning is emitted and
  `result$ess_warning` is `TRUE`. The default `0.1` (10%) is a
  conservative floor; tighten it for studies with strict reliability
  requirements.

## Value

An object of class `"kernel_test_result"`. When `cluster_id` is
supplied, the result additionally carries:

- cluster_id:

  Integer cluster assignment.

- cluster_levels:

  Character cluster labels.

- per_cluster_statistic:

  Per-cluster weighted HSIC (stratified contributions); `NA` for
  clusters with one row.

Every result carries `p_star_scale`, `p_star_fallback` and
`r2_x_given_z` from the density-ratio fit: the scale of the reference
density `p*`, the reason it was set to 1 if it was, and the squared
correlation of `x` with its propensity score (with `z`, for several
columns of `x`; see
[`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md)).
It also carries `weight_tail_k`, the Pareto shape of the largest weights
(`NA` with fewer than 26 rows), and `weight_tail_warning`, `TRUE` when
the heavy-tail warning was raised (see the section Strong confounding).

`p_value` is upper-tailed; `p_value_two_sided` doubles the smaller tail.
`permutation_scheme` names the scheme used and `n_groups` counts its
groups. `no_verdict` is `NULL` when there is a p-value, and otherwise
the reason: `"interactions_not_fitted"`, `"no_overlap"` or
`"propensity_refused"`. `propensity_check` is `"accepted"`, `"refused"`
or, when one of the first two reasons applies, `"not_checked"`, with
`propensity_check_p_value` (mean), `propensity_guided_p_value` (guided
by the outcome, `NA` for `y` with several columns),
`propensity_spread_p_value` (spread) and `propensity_reason`; they are
`NULL` when no propensity score was asked for.

## Details

The bd-HSIC test (Hu, Sejdinovic & Evans, 2024) tests whether treatment
X has a causal effect on outcome Y after adjusting for confounders Z via
the backdoor criterion.

The test works by:

1.  Estimating density ratios `w = p*(x) / p(x | z)` to reweight
    observational samples to the interventional distribution.

2.  Computing a weighted HSIC statistic between X and Y.

3.  Obtaining p-values by permuting Y inside groups of rows with similar
    `p(x | z)` (see the section Permutation groups).

**Clustered designs.** In multi-site trials, paddock x season designs or
patient x hospital data, supplying `cluster_id` keeps cluster-level
effects in the null. Permuting across clusters can inflate the type I
error when cluster effects exist.

Unlike PDS or Double ML, bd-HSIC can detect non-linear causal effects
(e.g., U-shaped relationships) where the treatment affects higher
moments of the outcome but not necessarily the mean.

**Small samples.** The minimum sample size is 6. With two or more
confounders more rows are needed for a verdict (see the section
Propensity model), and below 10 rows without `cluster_id` there is a
single permutation group. Small-N field trials are supported, but
reliability is not guaranteed by size alone: the ESS-floor gate
(`min_ess_fraction`) will warn when a small or poorly-overlapping sample
yields a weighted statistic dominated by a handful of high-weight
points.

## Permutation groups

Under the null hypothesis `y` may be permuted only among rows with the
same distribution of `x` given `z`. The default groups rows by a
propensity score, the fitted value of `x` given `z` on the scale of the
linear predictor. The section *Propensity model* describes the fit,
which is logistic when `x` has two values.

Score and weights are fitted on all rows, and all rows are tested (up to
0.13.0 one half was used for each). The fits never use `y`. Since 0.15.0
the score comes from a second, smoother version of the propensity model,
which follows chance in `x` less when there are many confounders. It
uses random folds, so the statistic also depends on `seed`. The weight
is `p*(x) / p(x | score)`, whatever the permutation scheme. For `x` with
several columns no score exists: the weight is `p*(x) / p(x | z)` and
`permutation` must be `"within_cluster"` or `"naive"`.

Three checks look at the residuals of `x` from the propensity model:

- their mean must not depend on `z`, which fails for example when the
  model misses an interaction;

- they must not follow `y` as `z` predicts it (the check guided by the
  outcome, for `y` with one column);

- their spread must not depend on `z` beyond the score (not checked for
  `x` with two values).

The first two do not test the smoother fit that gives the score. They
test the less smooth one that
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
uses. They share a level of 5%: each refuses the model at a p-value of
0.025 or less, or the first at 0.05 when `y` has several columns. The
third refuses it at 0.05 or less. The bins may then not group
exchangeable rows, and the test gives no verdict: `p_value` is `NA`, a
warning of class `kernR_propensity_refused` says why, and
[`is_kernR_abstention()`](https://max578.github.io/kernR/reference/is_kernR_abstention.md)
returns `TRUE`. The checks can refuse a correct model: the third in
about 5% of data sets, the first two together in fewer.

There is no verdict either when the rows are too few for the
interactions among the confounders (class
`kernR_interactions_not_fitted`), or when a two-valued `x` is almost
certain from `z` for more than 60% of the rows, with a fitted chance
below 1% or above 99% (class `kernR_no_overlap`). The checks and these
two rules do not apply to `"within_cluster"` and `"naive"`, whose
validity rests on the design.

This is not Algorithm 1 of Hu, Sejdinovic and Evans (2024), which
clusters the rows by conditional mean embeddings. Their Theorem 3 asks
for groups of rows with the same `p(x | z)`. For a two-valued `x` the
propensity is that distribution, so the bins approximate such groups
when the propensity model is right. For other `x` the score holds only
the mean of `x` given `z`, and the bins approximate such groups only if
nothing else about `x` depends on `z`. The third check looks for a
changing spread and can miss a small one.

The fitted density-ratio model is in `result$density_ratio_fit` (see
[`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md)).

## proxymix fit-quality gate

For `density_ratio = "proxymix"`, the backend surfaces a single
`fit_quality` verdict from its per-GMM convergence diagnostics. If a
mixture proxy fails to converge, the density-ratio weights are
unreliable; the test then emits a warning and sets
`result$density_ratio_warning = TRUE` (it is `FALSE` for a clean fit and
for all other backends). This mirrors the ESS-floor gate: an
untrustworthy verdict is flagged, never reported silently.

## Strong confounding

For `x` with two values, more than 60% of fitted chances below 1% or
above 99% leave too few rows to compare, and the test gives no verdict
(class `kernR_no_overlap`). The rest of this section is about the
weights.

When `x` is largely predictable from `z`, a few rows can carry most of
the weight. For jointly Gaussian `x` and `z`, the weights have infinite
variance once `R^2(x | z)` reaches 0.25 if the reference density `p*` is
the marginal of `x`. The `"ranger"` and `"xgboost"` backends and binary
`x` use the marginal (`p_star_scale = 1`). The `"logistic"` and
`"proxymix"` backends rescale `p*` by an estimated constant `c`. A
suitable `c` gives finite variance while `R^2(x | z) < 0.5`. From 0.5 on
no `c` does: `c` is then set to 1 and `p_star_fallback` is
`"r2_ge_half"`.

`weight_tail_k` is the Pareto k-hat of the weights, computed as in
`loo::psis()` (Vehtari et al., 2024; Zhang and Stephens, 2009) from the
largest `ceiling(min(0.2 S, 3 sqrt(S)))` of the `S` weights. A tail
shape below 0.5 means finite variance. `weight_tail_k` is `NA` when
fewer than 6 weights fall in the tail (`S < 26`) or when all the weights
in the tail are equal. It is `Inf`, as in `loo::psis()`, when a quarter
or more of the tail is tied at its lowest value below larger weights,
which happens when a few weights carry nearly all the mass.

`bd_hsic_test()` warns (class `kernR_weights_heavy_tail`, once per
call), sets `weight_tail_warning = TRUE`, and
[`is_kernR_abstention()`](https://max578.github.io/kernR/reference/is_kernR_abstention.md)
returns `TRUE` for the result when any of these holds:

- `weight_tail_k` is above 0.7, beyond which weighted estimates converge
  too slowly to be useful (Vehtari et al., 2024, section 3);

- `R^2(x | z)` is 0.5 or more, so the reference could not be rescaled
  (`p_star_fallback = "r2_ge_half"`);

- the upper one-sided 95% bound of `R^2(x | z)` is at least 0.5 when
  `p_star_scale < 1`, or at least 0.25 when `p_star_scale = 1`. The
  bound is `tanh(atanh(r) + qnorm(0.95) / sqrt(n - ncol(z) - 2))^2`,
  with `r` the square root of `r2_x_given_z` and `n` the number of rows:
  Fisher's z, an approximation when `z` has several columns. If
  `n <= ncol(z) + 2` the bound is 1. Binary `x` has no bound, so only
  the first two conditions apply to it.

A p-value may still be returned but should not be trusted. `R^2(x | z)`
here is `r2_x_given_z` of the result, and the limits 0.25 and 0.5 hold
for Gaussian `x` and `z`.
[`conditional_hsic_test()`](https://max578.github.io/kernR/reference/conditional_hsic_test.md)
tests whether `y` depends on `x` given `z`. It needs `x` to vary among
rows with similar `z`, which fails when `z` almost determines `x`.

The effective sample size check (`min_ess_fraction`) is separate. With
infinite-variance weights the effective sample size is itself unstable,
and passing that check says little about heavy tails.

## Propensity model

`bd_hsic_test()`,
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
and
[`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
share one model of the treatment given the confounders. It is fitted to
all rows, and the fit never sees the outcome. `bd_hsic_test()` takes its
score from a second, smoother version of the fit. It holds a smooth
curve for each confounder and smooth surfaces for pairs of confounders,
with penalties that shrink what the data do not support
([`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)). A confounder
with fewer than 10 distinct values enters as a linear term, with its
products. If it has 3 to 9 distinct values, a curved effect of it on the
treatment is therefore not in the model. If you expect one, add its
square as a column.

With few rows, below 100 or with many confounders, the model holds
straight lines, squares and products only. For `d` numeric confounders
it needs `0.75 (d + 1) (d + 2)` rows: 9 for 2 confounders, 32 for 5, 99
for 10 and 204 for 15. With fewer rows the tests give no verdict,
because an interaction that is left out can look like an effect of the
treatment. Design clusters need one and a half rows more each. A single
confounder has a straight line only below 100 rows, so a curved relation
usually ends without a verdict there. Its square as a second column
helps.

The model does not cover interactions among three or more confounders,
or relations much finer than a few waves over the range of a confounder.
A surface for pairs needs room: there is none below 100 rows, and none
with 10 confounders below about 195 rows. If you expect a relation that
is not covered, add it as a column of the confounders.

Two checks look for what the model of the mean leaves out. The first
asks whether the residuals of the treatment still depend on the
confounders. The second, new in 0.15.0, predicts the outcome from the
confounders, each row from the other rows, and asks whether the
residuals of the treatment follow that prediction. It needs an outcome
with one column.

When either p-value is 0.025 or less, the test gives no verdict. With
several outcome columns only the first check is made, and its limit is
0.05. The checks find some wrong models, not all, and fewer the fewer
rows there are. A model that passes them (`propensity_check` is
`"accepted"`) can still be wrong. The checks can also refuse a correct
model. In simulations with a model that held the right terms, they
refused at most 4% of data sets.

**A fast wavy interaction of two confounders can give false positives,
often without a warning.** This happens with few rows and, for some
outcomes or with many confounders, also with 500 rows. In simulations
the log odds of treatment and the outcome both held the same
interaction, and the treatment had no effect. The outcome had normal
errors. The table gives false positives at the 5% level, and data sets
in which the checks refused the model (400 data sets for each setting
with 5 confounders and 500 rows, 600 for the others). Two numbers under
Refused are the lowest and highest of the three tests:

|  |  |  |  |  |  |  |
|----|----|----|----|----|----|----|
| Interaction | Confounders | Rows | Refused | `bd_hsic_test()` | [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md) | [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md) |
| `1.5 sin(4 z_1) z_2` | 5 | 200 | 10% | 79% | 65% | 62% |
| `1.5 sin(4 z_1) z_2` | 5 | 500 | 98.5% | 1% | 2% | 1% |
| `1.5 sin(4 z_1) z_2` | 2 | 500 | 71% to 72% | 4% | 3% | 3% |
| `1.5 sin(4 z_1) cos(3 z_2)` | 5 | 500 | 98% to 99% | 1% | 2% | 2% |
| `1.5 sin(2 z_1) sin(2 z_2)` | 5 | 500 | 30% to 34% | 2% | 1% | 1% |

These rates count a data set without a p-value as no false positive.
Where the checks refuse most models, the rates are low because there is
mostly no p-value. If your test returned a p-value, use the next table.
It shows how often a returned p-value was 0.05 or less although there
was no effect, as a number when fewer than 10 were returned:

|  |  |  |  |  |  |
|----|----|----|----|----|----|
| Interaction | Confounders | Rows | `bd_hsic_test()` | [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md) | [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md) |
| `1.5 sin(4 z_1) z_2` | 5 | 200 | 88% | 72% | 69% |
| `1.5 sin(4 z_1) z_2` | 5 | 500 | 5 of 6 | 6 of 6 | 5 of 6 |
| `1.5 sin(4 z_1) z_2` | 2 | 500 | 14% | 11% | 11% |
| `1.5 sin(4 z_1) cos(3 z_2)` | 5 | 500 | 5 of 5 | 7 of 8 | 6 of 8 |
| `1.5 sin(2 z_1) sin(2 z_2)` | 5 | 500 | 3% | 1% | 2% |

With 200 rows
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
rejected 65% of all data sets (72% in 0.14.1) and
[`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
62% (69%). The drop comes only from refusals. Where both versions give a
p-value, it is the same.

**With some outcomes, other shapes and more confounders the checks
refuse fewer wrong models.** The second check predicts the mean of the
outcome. It finds almost nothing when the confounders change only the
spread of the outcome, and less when the outcome has two values. For
these two outcomes the tests gave more false positives with 500 rows
than with 200. There were 100 to 150 data sets for each setting, so the
rates can be off by about 10 points, and by more where few p-values were
returned. The columns marked "returned" count only data sets with a
p-value.
[`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
was not run.

|  |  |  |  |  |  |  |  |
|----|----|----|----|----|----|----|----|
| Interaction and outcome | Confounders | Rows | Refused | `bd_hsic_test()` | [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md) | `bd_hsic_test()`, returned | [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md), returned |
| `1.5 sin(4 z_1) z_2`, two values | 5 | 200 | 5% to 6% | 52% | 36% | 55% | 38% |
| `1.5 sin(4 z_1) z_2`, two values | 5 | 500 | 29% to 30% | 65% | 63% | 93% | 89% |
| `1.5 sin(4 z_1) z_2`, spread only | 5 | 200 | 1% | 59% | 39% | 59% | 39% |
| `1.5 sin(4 z_1) z_2`, spread only | 5 | 500 | 3% | 88% | 72% | 90% | 74% |
| `1.5 sin(4 z_1) z_2`, normal errors | 10 | 500 | 58% to 63% | 42% | 37% | 42 of 42 | 37 of 37 |
| `1.5 sign(sin(3 z_1)) z_2`, normal errors | 5 | 500 | 63% to 65% | 25% | 32% | 68% | 91% |

**These two checks do not test the propensity score that
`bd_hsic_test()` uses.** They test a less smooth fit, the one that
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
uses. With 5 confounders and 200 rows the smoother score was closer to
the true log odds when these were a sum of straight lines (mean
correlation 0.91 against 0.77 in 200 data sets). For
`1.5 sin(4 z_1) z_2` it was further away (0.16 against 0.32). A model
that passes the checks can therefore still give a poor score.

The wavy settings were not run with 100 rows in 0.15.0. In 0.14.0 the
interaction `1.5 sin(4 z_1) z_2`, with 5 confounders and normal errors,
gave 37% to 42% false positives there. If the treatment may follow such
a pattern, add it to the confounders as a column, for example
`sin(4 * z1) * z2`.

**Many confounders.** Up to 0.14.1 `bd_hsic_test()` gave too many false
positives with many confounders and many rows. In simulations a
two-valued treatment followed one of the confounders and had no effect.
False positives at the 5% level, with 95% intervals:

|  |  |  |  |  |
|----|----|----|----|----|
| Confounders | Rows | Data sets | `bd_hsic_test()` | [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md) |
| 5 | 200 | 1000 | 4.2% (3.0 to 5.6) | 4.8% (3.6 to 6.3) |
| 10 | 500 | 600 | 3.0% (1.8 to 4.7) | 3.7% (2.3 to 5.5) |
| 10 | 1000 | 500 | 3.8% (2.3 to 5.9) | not run |

In the last setting `bd_hsic_test()` of 0.14.1 rejected 11.0% of the
same data sets (8.4 to 14.1). More than 10 confounders were not tried.

A call takes seconds with a few hundred rows. With 1000 rows, 10
confounders and the default 500 permutations `bd_hsic_test()` took 5
minutes on one core and
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
2 minutes. With 2000 rows and 2 confounders `bd_hsic_test()` took 2
minutes.

## References

Hu, R., Sejdinovic, D., & Evans, R. J. (2024). A kernel test for causal
association via noise contrastive backdoor adjustment. *JMLR*, 25(160),
1-56.

Vehtari, A., Simpson, D., Gelman, A., Yao, Y., & Gabry, J. (2024).
Pareto smoothed importance sampling. *JMLR*, 25(72), 1-58.

Zhang, J., & Stephens, M. A. (2009). A new and efficient estimation
method for the generalized Pareto distribution. *Technometrics*, 51,
316-325.

## See also

Other causal association tests:
[`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md),
[`kernel_causal_test()`](https://max578.github.io/kernR/reference/kernel_causal_test.md),
[`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md)

## Examples

``` r
set.seed(42)
n <- 300
z <- matrix(rnorm(n * 2), n, 2)
x <- 0.5 * z[, 1] + rnorm(n)
y <- 0.5 * x + z[, 2] + rnorm(n, sd = 0.5)

result <- bd_hsic_test(x, y, z, n_permutations = 200, seed = 1)
print(result)
#> 
#>    bd-HSIC Test
#> 
#> Statistic: 0.00597069 
#> P-value:   0.0050 
#> N:         300 
#> Perms:     200 
#> Kernel X:  rbf (bw = 1.016)
#> Kernel Y:  rbf (bw = 1.199)
#> ESS:       232.3 
#> Tail k:    0.173 (threshold 0.7) 
#> Groups:    40 (propensity model checks passed) 
#> 
```
