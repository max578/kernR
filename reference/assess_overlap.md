# Assess Propensity Score Overlap

Diagnoses overlap (positivity) between treated and control groups by
summarising the propensity score distributions.

## Usage

``` r
assess_overlap(propensity, treatment = NULL)
```

## Arguments

- propensity:

  A `propensity_fit` object or a numeric vector of scores.

- treatment:

  Binary treatment vector. Required if `propensity` is a numeric vector.

## Value

A list of class `"overlap_diagnostic"` with:

- treated:

  Summary statistics of propensity scores for treated.

- control:

  Summary statistics for controls.

- overlap_fraction:

  Shared part of the two score distributions, from 0 to 1.

- overlap_warning:

  Logical. `TRUE` when `overlap_fraction` is below 0.5.

## Details

`overlap_fraction` is 1 minus the largest vertical gap between the
empirical distribution functions of the two groups' scores. It is 1 when
the two distributions are the same and 0 when a cut-off separates the
groups. When the odds of treatment rise with the score, as they do for
the true propensity score, it estimates the area shared by the two score
densities. It depends on the order of the scores only, so a few extreme
scores change it little. Random differences between small groups lower
it.

`overlap_warning` is `TRUE` when `overlap_fraction` is below 0.5. That
limit is a convention, not a test of positivity.

Up to 0.13.0 `overlap_fraction` compared the ranges of the scores, which
grow as treatment depends more on the confounders. It could then report
good overlap for groups that hardly overlap.

## See also

Other density ratio and propensity:
[`effective_sample_size()`](https://max578.github.io/kernR/reference/effective_sample_size.md),
[`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md),
[`estimate_propensity()`](https://max578.github.io/kernR/reference/estimate_propensity.md),
[`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md),
[`plot_weights()`](https://max578.github.io/kernR/reference/plot_weights.md),
[`predict_density_ratio()`](https://max578.github.io/kernR/reference/predict_density_ratio.md)

## Examples

``` r
set.seed(1L)
n <- 200L
treatment <- rbinom(n, 1L, 0.5)
scores <- plogis(rnorm(n) + 0.6 * treatment)
assess_overlap(scores, treatment)
#> Propensity Score Overlap Diagnostic
#> 
#> Treated:   min = 0.141, q25 = 0.484, median = 0.627, q75 = 0.780, max = 0.914 
#> Control:   min = 0.053, q25 = 0.368, median = 0.482, q75 = 0.651, max = 0.934 
#> Overlap:   72.0 %

# Overlap for the propensity model of a doubly robust test
z <- matrix(rnorm(2L * n), n, 2L)
treated <- rbinom(n, 1L, plogis(z[, 1L]))
result <- dr_date_test(z[, 1L] + rnorm(n), treated, z,
                       n_permutations = 99L, seed = 1L)
assess_overlap(result$weights, treated)
#> Propensity Score Overlap Diagnostic
#> 
#> Treated:   min = 0.197, q25 = 0.457, median = 0.608, q75 = 0.730, max = 0.955 
#> Control:   min = 0.086, q25 = 0.333, median = 0.423, q75 = 0.534, max = 0.823 
#> Overlap:   57.9 %
```
