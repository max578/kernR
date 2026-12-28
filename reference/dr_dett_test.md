# Doubly Robust Distributional Effect on the Treated Test (DR-DETT)

Tests whether the distribution of the treated potential outcome Y(1)
differs from the control potential outcome Y(0) among the treated
subpopulation. Every kind of unit must have some chance of being
untreated.

## Usage

``` r
dr_dett_test(
  y,
  treatment,
  covariates,
  kernel_y = kernel_spec(),
  propensity_model = "logistic",
  outcome_model = c("krr", "zero"),
  cross_fit = TRUE,
  n_folds = 5L,
  n_permutations = 500L,
  n_bins = 40L,
  regularisation = "cv",
  min_ess_fraction = 0.1,
  alpha = 0.05,
  seed = NULL,
  verbose = FALSE
)
```

## Arguments

- y:

  Numeric vector or matrix. Outcome variable.

- treatment:

  Binary vector (0/1). Treatment indicator.

- covariates:

  Numeric matrix, data.frame, or data.table. Confounders.

- kernel_y:

  Kernel specification for outcome space. Default is RBF.

- propensity_model:

  Character. `"logistic"` is the only value: the model described in the
  section *Propensity model*. `"ranger"` and `"xgboost"` were withdrawn
  in 0.14.0 and stop with an error of class
  `kernR_propensity_model_withdrawn`.

- outcome_model:

  Character. `"krr"` (kernel ridge regression, default) fits a
  conditional mean embedding for each arm and forms the doubly robust
  statistic; `"zero"` drops the outcome model and returns the
  inverse-probability-weighted (singly robust) statistic.

- cross_fit:

  Logical. If `TRUE` (default), the outcome model is estimated by
  `n_folds`-fold cross-fitting and evaluated out-of-fold. If `FALSE`, it
  is fitted in-sample (faster, but the test can be anti-conservative).
  The propensity model is always fitted to all rows.

- n_folds:

  Integer. Number of cross-fitting folds of the outcome model. Default
  is 5.

- n_permutations:

  Integer. Number of permutations. Default is 500.

- n_bins:

  Integer. Largest number of propensity score bins, inside which the
  treatment is permuted. Default is 40. A bin holds at least 5 rows, so
  small samples get fewer bins.

- regularisation:

  Numeric or `"cv"`. Ridge parameter for the CME. Default is `"cv"`.

- min_ess_fraction:

  Numeric in (0, 1). The test gives no verdict when the effective sample
  size of the weights is below this fraction of all rows, or in
  `dr_dett_test()` of the treated rows. Default 0.1. See the section
  *Strong confounding*.

- alpha:

  Not used. The result has a p-value and no verdict, so compare
  `p_value` with your own level.

- seed:

  Integer or `NULL`. Random seed. Permutations are drawn through R's
  RNG, so a fixed `seed` makes the test fully reproducible.

- verbose:

  Logical. Print progress. Default is `FALSE`.

## Value

An object of class `"kernel_test_result"`. The `ess` element holds the
effective sample size of the control reconstruction weights and
`ess_warning` records whether it is below its floor. All other elements
are as in
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md),
`no_verdict` included.

## Details

DR-DETT is analogous to DR-DATE but focuses on the **effect on the
treated** (ETT) rather than the average treatment effect. The treated
counterfactual Y(1) \| T = 1 is observed directly, so only the *control*
arm needs an outcome model. The control counterfactual Y(0) \| T = 1 is
reconstructed by augmented inverse-probability weighting, reweighting
controls by the treatment odds \\e(x) / (1 - e(x))\\ so that their
covariate distribution matches the treated. With `outcome_model = "krr"`
the control conditional mean embedding \\\hat m_0\\ supplies the doubly
robust augmentation; `outcome_model = "zero"` returns the
inverse-probability-weighted statistic.

It requires overlap on one side only: P(T = 1 \| X) must stay away from
1, so that every treated unit has comparable controls. It may be 0, so
units that could never be treated do no harm. Where nearly every unit is
treated the odds grow without bound, and
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
fails there too.

## Propensity model

[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
and `dr_dett_test()` share one model of the treatment given the
confounders. It is fitted to all rows and never sees the outcome. It
holds a smooth curve for each confounder and smooth surfaces for pairs
of confounders, with penalties that shrink what the data do not support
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

A check asks whether the residuals of the treatment still depend on the
confounders. When its p-value is 0.05 or less, the test gives no
verdict. It finds some wrong models, not all, and fewer the fewer rows
there are. With 10 confounders and 100 rows it finds next to nothing. A
model that is accepted has not been confirmed. It means only that
nothing was found. The check can also refuse a correct model, in about
5% of data sets when a confounder has 3 to 9 distinct values and more
rarely otherwise.

**A fast wavy interaction gives false positives, almost always without a
warning.** The check almost never finds it, and more rows can make it
worse. In simulations with 5 confounders `z` and no effect, the log odds
of treatment and the outcome both held the same interaction of two
confounders. False positives at the 5% level (1000 data sets, 500 for
`1.5 sin(4 z_1) z_2` at 200 rows):

|  |  |  |  |  |
|----|----|----|----|----|
| Interaction | Rows | [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md) | [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md) | `dr_dett_test()` |
| `1.5 sin(2 z_1) sin(2 z_2)` | 100 | 12% | 13% | 12% |
| `1.5 sin(2 z_1) sin(2 z_2)` | 200 | 5% | 4% | 4% |
| `1.5 sin(4 z_1) z_2` | 100 | 37% | 42% | 39% |
| `1.5 sin(4 z_1) z_2` | 200 | 61% | 67% | not run |

If the treatment may follow such a pattern, add it as a column.

**Many confounders can give false positives in
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md).**
This happens even when the model holds the right terms, and it gets
worse with more rows. In simulations a two-valued treatment followed one
of the confounders and had no effect. False positives at the 5% level,
with 95% intervals:

|  |  |  |  |  |
|----|----|----|----|----|
| Confounders | Rows | Data sets | [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md) | [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md) |
| 5 | 1000 | 600 | 5.8% (4.1 to 8.0) | 3.8% |
| 10 | 500 | 1200 | 7.6% (6.1 to 9.2) | 3.3% |
| 10 | 1000 | 600 | 10.5% (8.2 to 13.2) | 2.3% |

With many confounders and a two-valued treatment, use
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md),
or check that both tests agree. Other designs, other kinds of treatment
and `dr_dett_test()` were not measured.

The fit takes seconds with a few hundred rows. With 1000 rows and 10
confounders, or with several thousand rows, it can take a minute or
more.

## Strong confounding

The doubly robust tests compare treated and untreated rows that had a
similar chance of being treated. When the confounders decide almost
completely who is treated, few such rows exist, and a few rows carry
most of the weight.

`ess` says how many equally weighted rows the comparison is worth. If it
is below `min_ess_fraction` (default 0.1) of all rows, or in
`dr_dett_test()` of the treated rows, the test gives no verdict:
`p_value` is `NA`, a warning of class `kernR_low_ess` says why, and
[`is_kernR_abstention()`](https://max578.github.io/kernR/reference/is_kernR_abstention.md)
returns `TRUE`. The statistic and `ess` are still returned. Use
[`assess_overlap()`](https://max578.github.io/kernR/reference/assess_overlap.md)
to see where the groups differ.

The tests also give no verdict when for more than 60% of the rows the
fitted chance of treatment is below 1% or above 99% (class
`kernR_no_overlap`). `ess` can be large in that case, because all these
rows get the same weight, and it does not show the problem.

A verdict can still be a little too ready to find an effect when
confounding is strong. In simulations without any effect, where one
standard deviation of a confounder multiplied the odds of treatment by
20 to 150, the verdicts given at the 5% level were wrong more often than
in 5 of 100: about 6 of 100 for
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
(95% interval 5.3 to 6.6) and about 8 of 100 for `dr_dett_test()` (7.4
to 9.3). With odds multiplied by 4.5 it was about 5 of 100 for both.
Treat a p-value just below your level with care when
[`assess_overlap()`](https://max578.github.io/kernR/reference/assess_overlap.md)
reports poor overlap.

Lowering `min_ess_fraction` brings the p-value back. It does not make it
reliable.

## References

Fawkes, J., Hu, R., Evans, R. J., & Sejdinovic, D. (2024). Doubly robust
kernel statistics for testing distributional treatment effects.
*Transactions on Machine Learning Research*.

## See also

Other distributional treatment effects:
[`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md),
[`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)

## Examples

``` r
set.seed(42)
n <- 300
x <- matrix(rnorm(n * 2), n, 2)
t <- rbinom(n, 1, plogis(0.5 * x[, 1]))
y <- t * rnorm(n, sd = 2) + (1 - t) * rnorm(n, sd = 1) + x[, 1]

result <- dr_dett_test(y, t, x, n_permutations = 200, seed = 1)
print(result)
#> 
#>    DR-DETT Test
#> 
#> Statistic: 0.0331288 
#> P-value:   0.0050 
#> N:         300 
#> Perms:     200 
#> Kernel Y:  rbf (bw = 1.716)
#> ESS:       111.3 
#> Groups:    40 (propensity model accepted) 
#> 
```
