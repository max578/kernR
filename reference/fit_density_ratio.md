# Fit a Density-Ratio Model

Trains a density-ratio estimator for the do-null reweighting
`w(x, z) = p*(x) / p(x | z)` used by
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md).
The fitted model is decoupled from evaluation:
[`predict_density_ratio()`](https://max578.github.io/kernR/reference/predict_density_ratio.md)
applies it to held-out rows, so train/test splits are honoured cleanly.

## Usage

``` r
fit_density_ratio(
  x,
  z,
  method = c("logistic", "ranger", "xgboost", "proxymix"),
  n_noise = 1L,
  proxymix_components = 2L,
  seed = NULL
)
```

## Arguments

- x:

  Numeric vector or matrix. Treatment variable (training).

- z:

  Numeric matrix or data.frame. Confounders (training).

- method:

  Character. Backend: `"logistic"` (default), `"ranger"`, `"xgboost"`,
  or `"proxymix"`.

- n_noise:

  Integer. Noise samples per real sample for classifier backends.
  Default `1L`.

- proxymix_components:

  Integer. Mixture components per density when `method = "proxymix"`.
  Default `2L`.

- seed:

  Integer or `NULL`. Random seed.

## Value

An object of class `density_ratio_fit` (plus
`density_ratio_fit_<method>` as the dispatch class). Carries: `method`,
the backend-specific fit (`model` for classifiers; `fit_joint` +
`fit_marg` for proxymix), `diagnostics`, `n_train`, `ncol_x`, `ncol_z`,
`seed`, and the reference density: `p_star_scale` (`c`), `p_star_center`
(`m`, one value per column of `x`), `p_star_fallback` (`"none"`,
`"r2_ge_half"`, `"binary_x"` or `"tree_backend"`, the reason `c` was set
to 1) and `r2_x_given_z`. For `method = "proxymix"` it additionally
carries `fit_quality` – a single-verdict pass-through flag (`ok`,
`status`, `reason`, per-GMM convergence) that
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
gates its verdict on when a mixture proxy fails to converge.

## Details

The reference density `p*` is the law of `m + c (x - m)`, where `x`
follows its marginal and `m` is the training mean of `x` (Hu, Sejdinovic
& Evans, 2024, section 3.2.2). The scale `c` minimises the second moment
of the weights when `(x, z)` is jointly Gaussian, which maximises their
effective sample size: `c = sqrt(1 - 2 R^2)` for a single treatment
column, where `R^2` is that of the linear regression of `x` on `z`
(their Proposition 3), and a one-dimensional minimisation over `c` for
several columns (their Proposition 4), with `R^2` the largest squared
canonical correlation between `x` and `z`. Both are estimated on the
training data. No `c` keeps the second moment finite once `R^2 >= 0.5`;
`c` is then 1 (the marginal of `x`). A treatment column with exactly two
distinct values also gets `c = 1`, and so do the `"ranger"` and
`"xgboost"` backends: in simulation with `n = 1000` training rows their
estimated log weights did not follow the sharper curvature of `log p*`
when `c < 1`.

The weight is then `w(x, z) = p*(x) p(z) / p(x, z)`, the
reference-times-marginal density over the joint density.

Four backends are supported (the `method` argument):

- `"logistic"` (default), `"ranger"`, `"xgboost"` – classifier-based
  noise-contrastive estimation. The classifier is trained to distinguish
  joint samples `(x, z)` from product-of-marginals samples
  `(m + c (x_perm - m), z)`; the density ratio is recovered from the
  calibrated class probabilities. Log-ratios are stored internally for
  numerical stability. The `"logistic"` backend standardises `x` and `z`
  on the training data and regresses on every column, square and
  pairwise product, so its log ratio is a full quadratic in `(x, z)`:
  exact when `(x, z)` is jointly Gaussian. For `x` with two values the
  log odds of `x` are then a straight line in `z`. When they curve, for
  example because the groups differ in the spread of `z`, add the
  squares of `z` as columns.
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  with one column of `x` does not need this: it passes a propensity
  score in place of `z`. The weights of `"ranger"` and `"xgboost"`
  follow the exact weights only loosely. In one simulated data set with
  one Gaussian confounder and 1500 rows, the slope of their log weight
  on the exact log weight was 0.53 and 0.66, against about 1 for
  `"logistic"` and `"proxymix"`.

- `"proxymix"` – Gaussian-mixture density-ratio. Fits one GMM to the
  joint sample cloud `(x, z)` and one to a permuted product-of-marginals
  cloud via `proxymix::fit_proxymix(regime = "sample")`; ratios are
  evaluated in log-space from
  [`proxymix::dgmm()`](https://max578.github.io/proxymix/reference/dgmm.html).
  Per-GMM convergence diagnostics (BIC, AIC, final log-likelihood,
  iteration count) are surfaced on the returned fit; query them via
  `fit$diagnostics`. Its weights are noisier than those of `"logistic"`:
  with `x` independent of `z` and 1000 training rows, the median ratio
  of their standard deviation to their mean was 0.18, against 0.07, in
  simulation.

Introduced in kernR 0.0.0.9014 to close the documented-but-
unimplemented sample-split gap in
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
(see NEWS).
[`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md)
is now a thin backwards-compatible wrapper that fits and predicts on the
same data.

## See also

[`predict_density_ratio()`](https://max578.github.io/kernR/reference/predict_density_ratio.md),
[`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md),
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md).

Other density ratio and propensity:
[`assess_overlap()`](https://max578.github.io/kernR/reference/assess_overlap.md),
[`effective_sample_size()`](https://max578.github.io/kernR/reference/effective_sample_size.md),
[`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md),
[`estimate_propensity()`](https://max578.github.io/kernR/reference/estimate_propensity.md),
[`plot_weights()`](https://max578.github.io/kernR/reference/plot_weights.md),
[`predict_density_ratio()`](https://max578.github.io/kernR/reference/predict_density_ratio.md)

## Examples

``` r
set.seed(1L)
n <- 200L
z <- matrix(rnorm(n * 2L), n, 2L)
x <- z[, 1L] + rnorm(n)
fit <- fit_density_ratio(x, z, method = "logistic", seed = 1L)
#> Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred
fit$diagnostics
#> $method
#> [1] "logistic"
#> 
#> $n_train
#> [1] 200
#> 
#> $n_noise
#> [1] 1
#> 
```
