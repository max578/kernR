# Choosing a density-ratio backend

``` r

library(kernR)
```

## Why

An analyst has run the backdoor-adjusted test and does not like the
diagnostics. *The causal test reweights my observational sample to look
like an intervention, and it told me the effective sample size of those
weights had collapsed. There are four backends behind that step and I
have no idea which one to pick. What actually differs between them, and
how would I tell on my own data which one is behaving?* This vignette
puts all four on one confounded design and reads the weights they
produce, then runs the causal test under each.

## What

[`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md)
is the entry point for every kernR estimator that reweights an
observational sample towards an interventional one,
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
chief among them. It offers four backends behind one signature, and
[`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md)
plus
[`predict_density_ratio()`](https://max578.github.io/kernR/reference/predict_density_ratio.md)
split the same work into a fit step and a predict step for callers who
need to apply the ratio to new points.

Three of the four are noise-contrastive classifiers. A classifier is
trained to tell the joint sample `(x, z)` from a product-of-marginals
sample `(x_permuted, z)`, and the density ratio is recovered from its
calibrated class probabilities. `logistic` is the default and fits a
linear logit, which is robust on smooth unimodal densities and cheap.
`ranger` fits a random forest, and `xgboost` gradient-boosted trees;
both are flexible non-linear alternatives, and both need their own
package.

The fourth, `proxymix`, is parametric. It fits one Gaussian mixture to
the joint cloud and a second to the product-of-marginals cloud, then
evaluates the analytic ratio of the two mixture densities at each
observation. There is no classifier calibration step, the ratio is
closed form in the fitted parameters, and the fit carries its own
convergence diagnostics;
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
gates its verdict on them. The proxymix package is a separate
MIT-licensed package, consumed here as a soft dependency through
[`requireNamespace()`](https://rdrr.io/r/base/ns-load.html), so the
binding is one way and kernR installs without it.

[`effective_sample_size()`](https://max578.github.io/kernR/reference/effective_sample_size.md)
is the diagnostic that decides whether any of this worked, and
[`plot_weights()`](https://max578.github.io/kernR/reference/plot_weights.md)
draws the weight distribution behind it.

## Do

### Which backends this build carries

``` r

has_ranger <- requireNamespace("ranger", quietly = TRUE)
has_xgboost <- requireNamespace("xgboost", quietly = TRUE)
has_proxymix <- requireNamespace("proxymix", quietly = TRUE)
c(ranger = has_ranger, xgboost = has_xgboost, proxymix = has_proxymix)
#>   ranger  xgboost proxymix 
#>     TRUE     TRUE     TRUE
```

### A confounded design

A synthetic design of 200 observations: a two-column Gaussian
confounder, a treatment that is a linear-Gaussian function of its first
column ($`R^2`$ about 0.3), and an outcome carrying a genuine causal
effect of 0.7 per unit of treatment plus a confounded path through the
second column.

``` r

set.seed(2026L)
n_obs <- 200L
z_conf <- matrix(rnorm(n_obs * 2L), n_obs, 2L)
x_treat <- 0.65 * z_conf[, 1L] + rnorm(n_obs)
y_out <- 0.7 * x_treat + z_conf[, 2L] + rnorm(n_obs, sd = 0.4)
```

### The four ratios

``` r

dr_fits <- list(
  logistic = estimate_density_ratio(x_treat, z_conf,
                                    method = "logistic", seed = 1L)
)
if (has_ranger) {
  dr_fits$ranger <- estimate_density_ratio(x_treat, z_conf,
                                           method = "ranger", seed = 1L)
}
if (has_xgboost) {
  dr_fits$xgboost <- estimate_density_ratio(x_treat, z_conf,
                                            method = "xgboost", seed = 1L)
}
if (has_proxymix) {
  dr_fits$proxymix <- estimate_density_ratio(
    x_treat, z_conf, method = "proxymix", proxymix_components = 2L,
    seed = 1L
  )
}
names(dr_fits)
#> [1] "logistic" "ranger"   "xgboost"  "proxymix"
```

| Backend  |   ESS | ESS / n | Smallest weight | Largest weight |
|:---------|------:|--------:|----------------:|---------------:|
| logistic | 130.2 |   0.651 |           0.000 |          5.437 |
| ranger   | 170.0 |   0.850 |           0.302 |          2.796 |
| xgboost  | 146.3 |   0.732 |           0.096 |          3.799 |
| proxymix | 129.2 |   0.646 |           0.000 |          4.074 |

Density-ratio weights on the same 200-observation confounded design, one
row per available backend. {.table}

### The figure: the weights behind the diagnostic

``` r

weights_long <- do.call(rbind, lapply(names(dr_fits), function(nm) {
  data.frame(backend = nm, weight = dr_fits[[nm]]$weights,
             stringsAsFactors = FALSE)
}))
ggplot2::ggplot(
  weights_long, ggplot2::aes(x = weight, y = backend, colour = backend)
) +
  ggplot2::geom_vline(xintercept = 1, colour = "grey50",
                      linetype = "dashed") +
  ggplot2::geom_jitter(height = 0.18, alpha = 0.5, size = 1.3) +
  ggplot2::scale_x_log10() +
  ggplot2::scale_colour_viridis_d(name = NULL, end = 0.85,
                                  guide = "none") +
  ggplot2::labs(
    x = "importance weight (log scale, unit weight dashed)",
    y = NULL, title = "How wide the weights are, backend by backend"
  ) +
  ggplot2::theme_minimal()
```

![Distribution of the density-ratio weights produced by each available
backend on the same design, on a logarithmic scale, with the unit weight
that a perfectly balanced sample would carry marked. The effective
sample size in the table above is a summary of exactly this spread: the
wider the distribution, the fewer observations are really
contributing.](kernR-proxymix-binding_files/figure-html/fig-weights-1.png)

Distribution of the density-ratio weights produced by each available
backend on the same design, on a logarithmic scale, with the unit weight
that a perfectly balanced sample would carry marked. The effective
sample size in the table above is a summary of exactly this spread: the
wider the distribution, the fewer observations are really contributing.

### The causal test under each backend

When a backend’s weights cannot carry the test,
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
warns and marks the result as an abstention: when their effective sample
size collapses, or when their upper tail is too heavy for the weighted
statistic to have a finite variance. The runner below captures those
messages instead of letting them print as conditions, so that they can
be quoted where the prose reads them and the vignette still renders
without warnings.

``` r

gate_messages <- character(0)
run_bd <- function(method) {
  withCallingHandlers(
    bd_hsic_test(
      x_treat, y_out, z_conf, density_ratio = method,
      n_permutations = 199L, seed = 1L
    ),
    warning = function(w) {
      if (startsWith(conditionMessage(w), "bd_hsic_test()")) {
        gate_messages[[method]] <<- paste(c(gate_messages[method][!is.na(
          gate_messages[method])], conditionMessage(w)), collapse = " ")
      }
      invokeRestart("muffleWarning")
    }
  )
}
bd_fits <- lapply(stats::setNames(nm = names(dr_fits)), run_bd)
names(gate_messages)
#> [1] "ranger"  "xgboost"
```

| Backend  | Statistic | p-value |   ESS | Tail k | Declined |
|:---------|----------:|--------:|------:|-------:|:---------|
| logistic |    0.0148 |   0.005 | 112.9 |   0.54 | FALSE    |
| ranger   |    0.0227 |   0.005 | 151.0 |   0.03 | TRUE     |
| xgboost  |    0.0213 |   0.005 | 119.1 |   0.36 | TRUE     |
| proxymix |    0.0144 |   0.005 | 131.8 |   0.29 | FALSE    |

bd-HSIC on the same design under each available backend, 199
permutations. {.table}

## Read

The backend choice decides whether the test answers on this design,
which is the most useful thing this comparison has to report. The
weights come out very differently: the effective sample size runs from
129.2 to 170 out of 200 observations, 65 to 85 per cent, and the largest
single weight from 2.8 to 5.44. The figure shows the same fact as a
picture: ranger produces a tight cloud around the unit weight, and
proxymix a cloud spanning orders of magnitude.

The $`R^2`$ of the treatment on the confounders is 0.25. The `ranger`
and `xgboost` backends weight against the marginal law of the treatment,
and those weights have infinite variance once $`R^2`$ reaches 0.25. The
`logistic` and `proxymix` backends weight against a narrower reference
law that keeps the variance finite up to 0.5. Of the 4 backends, 2
returned a verdict (logistic, proxymix) and 2 declined (ranger,
xgboost). Their messages give the reason in each case:

> **ranger**: bd_hsic_test(): x depends strongly on z: R^2(x \| z) is
> 0.25, with upper 95% bound 0.34. From 0.25 on, weights with the
> marginal reference (p_star_scale = 1) have infinite variance (Gaussian
> x and z). A p-value from these weights should not be trusted. See
> ‘Strong confounding’ in ?bd_hsic_test. To test whether y depends on x
> given z, use conditional_hsic_test().

> **xgboost**: bd_hsic_test(): x depends strongly on z: R^2(x \| z) is
> 0.25, with upper 95% bound 0.34. From 0.25 on, weights with the
> marginal reference (p_star_scale = 1) have infinite variance (Gaussian
> x and z). A p-value from these weights should not be trusted. See
> ‘Strong confounding’ in ?bd_hsic_test. To test whether y depends on x
> given z, use conditional_hsic_test().

A declined result still carries a p-value, shown in the table, but it is
not a verdict. The p-values are logistic 0.005, ranger 0.005, xgboost
0.005, proxymix 0.005, on a design with a causal effect of 0.7 per unit
built into it. The statistics sit between 0.0144 and 0.0227, within a
factor of 1.6 of each other. The permutation groups come from the
propensity score and are the same under every backend, but the weights
enter every permuted statistic, so the null distribution differs between
backends as well.

*Does the treatment cause the outcome, or do they share a cause?* shows
the same checks firing on a design with too many covariates for its
plots, and
[`conditional_hsic_test()`](https://max578.github.io/kernR/reference/conditional_hsic_test.md)
asks a narrower question that strongly confounded data can still answer.

## Limits

This is one synthetic design with a smooth, unimodal, two-dimensional
joint density and 200 observations. It cannot rank the four backends in
general, and the disagreement above should be read as a demonstration
that backend choice is consequential, not as a ranking to carry to
another data shape: a design with a multimodal joint density would be
expected to reverse part of it. The classifier backends have a tuning
surface this vignette does not touch – forest size, boosting depth and
rounds, the noise-sample count – and only the defaults are compared. The
proxymix backend is run with two mixture components against a design
with one mode, which is a misspecification. A fair comparison on a
multimodal design would need its own vignette. The tree backends decline
once the treatment’s $`R^2`$ on the confounders may reach 0.25, so on
more strongly confounded data the choice narrows to `logistic` and
`proxymix`. A single run cannot separate a real difference between
backends from an unlucky draw of the data or of the permutations. Above
all, no backend can establish that the adjustment set is complete, and
an incomplete one produces a confident wrong answer under every backend
at once.

## When to reach for which

The classifier backends are the default for good reasons: they tolerate
a misspecified density, scale to a high-dimensional adjustment set, and
their calibration is well understood. `logistic` is the right first
choice, with `ranger` or `xgboost` when the conditional density is
plainly non-linear in the confounders.

Reach for `proxymix` when the joint density is plausibly **multimodal**,
as it is under a multi-regime climate, a paddock by variety design with
distinct production zones, or a cohort with separable subpopulations,
where a two-component mixture represents the structure cleanly and a
classifier smears across the modes; when a **parametric** ratio is
wanted whose components can be inspected or handed to a downstream
Bayesian step through
[`proxymix::gmm_target_from_posterior()`](https://max578.github.io/proxymix/reference/gmm_target_from_posterior.html);
or when classifier calibration is unreliable on the sample at hand,
because it is small, because the joint against marginal split is sharply
imbalanced, or because the features are pathologically scaled.

## What to read next

*Does the treatment cause the outcome, or do they share a cause?* is the
test this backend choice feeds, and shows the effective-sample-size
floor declining a verdict outright. *A treatment that changes the spread
and not the mean* uses the related propensity-model choice for a binary
treatment. *From a coarse grid to a paddock* uses proxymix from the
other direction, as the fitter for the Gaussian-mixture prior that
[`aggregate_downscale()`](https://max578.github.io/kernR/reference/aggregate_downscale.md)
inverts.

## References

- Hoek, J. van der, & Elliott, R. J. (2024). Mixtures of multivariate
  Gaussians. *Stochastic Analysis and Applications*. DOI:
  10.1080/07362994.2024.2372605.
- Hu, R., Sejdinovic, D., & Evans, R. J. (2024). A kernel test for
  causal association via noise contrastive backdoor adjustment. *Journal
  of Machine Learning Research*, 25(160), 1-56.

## Reproduce

Seed `2026` for the confounded design; `seed = 1L` passed to every
density-ratio fit and every test, so the classifier fits, the mixture
fits and the permutation draws are all fixed. Package versions follow.

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] kernR_0.15.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] mvnfast_0.2.8       Matrix_1.7-6        gtable_0.3.6       
#>  [4] jsonlite_2.1.0      compiler_4.6.2      ranger_0.18.0      
#>  [7] Rcpp_1.1.2          jquerylib_0.1.4     splines_4.6.2      
#> [10] systemfonts_1.3.6   scales_1.4.0        textshaping_1.1.0  
#> [13] yaml_2.3.12         fastmap_1.2.0       lattice_0.23-1     
#> [16] ggplot2_4.0.5       R6_2.6.1            generics_0.1.4     
#> [19] proxymix_0.17.0     knitr_1.53          desc_1.4.3         
#> [22] bslib_0.12.0        RColorBrewer_1.1-3  rlang_1.3.0        
#> [25] cachem_1.1.0        xfun_0.64           fs_2.1.0           
#> [28] sass_0.5.0          S7_1.0.1            otel_0.3.0         
#> [31] viridisLite_0.4.3   cli_3.6.6           mgcv_1.9-4         
#> [34] withr_3.0.3         pkgdown_2.2.1       PESTO_0.13.0       
#> [37] digest_0.6.39       grid_4.6.2          xgboost_3.2.1.1    
#> [40] nlme_3.1-171        lifecycle_1.0.5     vctrs_0.7.4        
#> [43] evaluate_1.0.5      glue_1.8.1          data.table_1.18.6.1
#> [46] farver_2.1.2        ragg_1.6.0          rmarkdown_2.33     
#> [49] tools_4.6.2         htmltools_0.5.9
```
