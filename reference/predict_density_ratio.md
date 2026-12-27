# Predict from a Fitted Density-Ratio Model

Applies a `density_ratio_fit` object (from
[`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md))
to new `(x, z)` rows and returns the back-door weight
`w(x, z) = p*(x) p(z) / p(x, z) = p*(x) / p(x | z)`, with the reference
density `p*` described in
[`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md):
above 1 where a treatment value is rarer given `z` than under `p*`. All
four backends compute ratios in log-space internally for numerical
stability; `type` controls the returned representation.

## Usage

``` r
predict_density_ratio(
  object,
  new_x,
  new_z,
  type = c("log_ratio", "weight", "ratio")
)
```

## Arguments

- object:

  A `density_ratio_fit`.

- new_x:

  Numeric vector or matrix. Treatment values to evaluate.

- new_z:

  Numeric matrix or data.frame. Confounders to evaluate.

- type:

  Character. Return type: `"log_ratio"` – natural-log density ratio
  (default; preferred for downstream calculation); `"ratio"` – raw
  density ratio (`exp(log_ratio)`; `Inf` where the log ratio exceeds
  about 709); `"weight"` – IES-compatible normalised weights (positive,
  sum-to-`n_new`), normalised on the log scale so they stay finite.

## Value

Numeric vector of length `nrow(new_x)`.

## Details

Up to kernR 0.13.0 every backend returned the reciprocal,
`p(x, z) / (p(x) p(z))`; `"log_ratio"` has changed sign and `"ratio"` is
the reciprocal of its old value. Up to kernR 0.13.0 the reference
density was the marginal of `x`, so ratios also change wherever
`p_star_scale` is below 1.

For a `"proxymix"` fit the log ratio is the difference of the two
mixture log densities, exact even far outside the training data. A new
point where either fitted density is more than `n_train^2` times lower
than at every training row raises a warning of class
`kernR_density_ratio_outside_fit`, whose `rows` field lists those
points: their ratios come from the mixtures' tails and can take most of
the weight.

## See also

[`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md).

Other density ratio and propensity:
[`assess_overlap()`](https://max578.github.io/kernR/reference/assess_overlap.md),
[`effective_sample_size()`](https://max578.github.io/kernR/reference/effective_sample_size.md),
[`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md),
[`estimate_propensity()`](https://max578.github.io/kernR/reference/estimate_propensity.md),
[`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md),
[`plot_weights()`](https://max578.github.io/kernR/reference/plot_weights.md)

## Examples

``` r
set.seed(1L)
n <- 200L
z <- matrix(rnorm(n * 2L), n, 2L)
x <- z[, 1L] + rnorm(n)
fit <- fit_density_ratio(x, z, method = "logistic", seed = 1L)
#> Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred
weights <- predict_density_ratio(fit, new_x = x, new_z = z,
                                 type = "weight")
summary(weights)
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#>  0.000001  0.003118  0.219858  1.000000  1.715860 11.015521 
```
