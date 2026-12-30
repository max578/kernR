# When plots sit inside farms

``` r

library(kernR)
```

## Why

A trial agronomist has 600 plots, but not 600 independent plots. *The
fertiliser trial ran on twenty farms, thirty plots each. The farms
differ in ways I did not measure and cannot control for, and every test
I know assumes my plots are independent, which they plainly are not. If
I hand the whole file to a two-sample test, am I measuring the
fertiliser or am I measuring the farms?* This vignette works through a
synthetic twenty-farm trial in which the fertiliser went to single
plots, the same trial with no fertiliser effect, and a trial in which
whole farms were fertilised or not.

## What

[`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md)
tests for a treatment effect in grouped data. It takes the outcome, the
treatment, the covariates and the farm of each plot. The test depends on
whether treatment varies within farms.

**Treatment varies within farms.** The test compares plots of the same
farm and adjusts for the plot covariates. Yields are permuted within
farms, among plots with similar propensity scores (the probability of
treatment given the covariates). This is
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
with `cluster_id`.

**Treatment assigned to whole farms.** The test compares farms, by
permuting the treatments across them. It needs at least 5 farms. It
assumes that nothing about a farm drove both its treatment and its
yield, as when farms are randomised. It does not use the covariates.

`hierarchical$design` in the result says which test was run:
`"within_cluster"` or `"whole_cluster"`.

## Do

### A synthetic twenty-farm trial

Twenty farms have thirty plots each. The farm effects on yield have a
standard deviation of 2, twice that of the plot noise. The first soil
covariate is a confounder: it raises both the chance of treatment and
the yield. Treatment raises yield by 0.8 units.

``` r

set.seed(42L)
n_farms <- 20L
n_plots <- 30L
n_obs <- n_farms * n_plots
farm_id <- rep(seq_len(n_farms), each = n_plots)
farm_effect <- rnorm(n_farms, sd = 2)[farm_id]
soil <- matrix(rnorm(n_obs * 2L), n_obs, 2L)
treatment <- rbinom(n_obs, 1L, plogis(0.3 * soil[, 1L]))
yield <- 0.8 * treatment + farm_effect + 0.5 * soil[, 1L] +
  rnorm(n_obs)
```

``` r

fit <- hierarchical_test(
  y = yield, treatment = treatment, covariates = soil,
  cluster_id = farm_id, n_permutations = 199L, seed = 1L
)
fit
#> 
#>    Hierarchical bd-HSIC (within clusters) Test
#> 
#> Statistic: 0.0012527 
#> P-value:   0.0050 
#> N:         600 
#> Perms:     199 
#> Kernel X:  rbf (bw =     1)
#> Kernel Y:  rbf (bw = 2.642)
#> ESS:       591.8 
#> Tail k:    0.049 (threshold 0.7) 
#> Groups:    300 (propensity model checks passed) 
#> Clusters:  20 (treatment varies within clusters)
```

``` r

str(fit$hierarchical)
#> List of 3
#>  $ design             : chr "within_cluster"
#>  $ n_clusters         : int 20
#>  $ n_constant_clusters: int 0
```

### The same trial with no treatment effect

These are the same data with the treatment effect taken out of the
yield.

``` r

yield_null <- yield - 0.8 * treatment
fit_null <- hierarchical_test(
  y = yield_null, treatment = treatment, covariates = soil,
  cluster_id = farm_id, n_permutations = 199L, seed = 1L
)
fit_null$p_value
#> [1] 0.82
```

### Farm by farm

`per_cluster_statistic` holds the statistic computed inside each farm.

``` r

farm_df <- data.frame(
  farm = rep(seq_len(n_farms), times = 2L),
  statistic = c(fit$per_cluster_statistic, fit_null$per_cluster_statistic),
  trial = rep(c("treatment effect", "no effect"), each = n_farms)
)
ggplot2::ggplot(
  farm_df,
  ggplot2::aes(x = farm, y = statistic, colour = trial, shape = trial)
) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::scale_colour_manual(
    values = c("no effect" = "#21918c", "treatment effect" = "#440154")
  ) +
  ggplot2::labs(
    x = "farm", y = "bd-HSIC statistic (unitless)",
    title = "The statistic inside each farm"
  ) +
  ggplot2::theme_minimal() +
  ggplot2::theme(legend.position = "bottom")
```

![Statistic computed inside each farm, for the trial with a treatment
effect and for the same trial without
one.](kernR-hierarchical_files/figure-html/fig-farms-1.png)

Statistic computed inside each farm, for the trial with a treatment
effect and for the same trial without one.

### Whole farms treated

Now ten of the twenty farms, chosen at random, are treated on every
plot, with an effect of 3 yield units. The call has the same form.

``` r

set.seed(43L)
farm_treated <- sample(rep(0:1, each = n_farms / 2L))
treatment_farm <- farm_treated[farm_id]
yield_farm <- yield_null + 3 * treatment_farm
fit_farm <- hierarchical_test(
  y = yield_farm, treatment = treatment_farm, covariates = soil,
  cluster_id = farm_id, n_permutations = 199L, seed = 1L
)
fit_farm
#> 
#>    Hierarchical HSIC (whole clusters) Test
#> 
#> Statistic: 0.0108185 
#> P-value:   0.0600 
#> N:         600 
#> Perms:     199 
#> Kernel Y:  rbf (bw = 3.052)
#> Clusters:  20 (treatment assigned to whole clusters) 
#> Assumes:   no cluster-level confounding; covariates are not used 
#> Smallest p: < 0.0001 (exact permutation p-value cannot be lower)
```

### Five farms

This trial has the first five farms only, two treated and three not,
with an effect of 10 yield units. With 5 to 7 farms the test uses every
permutation of the farms, so the call needs no `n_permutations` or
`seed`.

``` r

five <- farm_id <= 5L
treatment_five <- c(1, 0, 1, 0, 0)[farm_id[five]]
yield_five <- yield_null[five] + 10 * treatment_five
fit_five <- hierarchical_test(
  y = yield_five, treatment = treatment_five, covariates = soil[five, ],
  cluster_id = farm_id[five]
)
fit_five
#> 
#>    Hierarchical HSIC (whole clusters) Test
#> 
#> Statistic: 0.0772525 
#> P-value:   0.1000 
#> N:         150 
#> Perms:     119 
#> Kernel Y:  rbf (bw = 4.358)
#> Clusters:  5 (treatment assigned to whole clusters, all permutations used) 
#> Assumes:   no cluster-level confounding; covariates are not used 
#> Smallest p: 0.1000 (exact permutation p-value cannot be lower)
```

### Code written for kernR 0.13.0

A call that uses the removed argument `weight_method` stops:

``` r

hierarchical_test(
  y = yield, treatment = treatment, covariates = soil,
  cluster_id = farm_id, weight_method = "icc"
)
#> Error:
#> ! hierarchical_test(): `weight_method` was removed in kernR 0.14.0. The within-cluster and between-cluster parts are no longer combined: the design decides which test runs. Treatment that varies within clusters is tested within clusters, as "within_only" did. Drop the argument.
```

## Read

**Plots treated within farms.** With a real effect the p-value is 0.005,
the smallest that 199 permutations can give. With the effect removed it
is 0.82, although the farms differ as much as before.

The per-farm statistics range from 0.0002 to 0.0154 in the trial with an
effect, and reach 0.0053 without one. They are descriptive and do not
test single farms.

**Whole farms treated.** The p-value is 0.06, above 0.05 despite an
effect of 3 units. The trial has 600 plots, but treatment was assigned
to only 20 farms. Because farms differ this much, power comes from
adding farms, not plots per farm.

Check the line `Assumes:` against your design. It holds here because the
treated farms were drawn at random. If the better farms had chosen to
fertilise, the test could not tell the fertiliser from the farms.

**Five farms.** The p-value is 0.1 despite an effect of 10 units. There
are only 10 ways to choose two treated farms out of five. The p-value
therefore cannot be below 0.1, the value printed as `Smallest p:`. A
trial like this is too small for a test at the 5% level, however large
the effect. With two treatments you need at least seven farms: with
three treated and four not, the exact p-value can be as low as 0.029.

## Limits

These are single synthetic data sets with thirty plots on every farm.
They do not measure the type-I error rate or the power of the tests.

`cluster_id` takes one level of grouping. For plots in paddocks in
farms, use the paddock if treatment varies within paddocks. If whole
paddocks were treated, using the paddock ignores which farm it belongs
to.

When treatment varies within farms, the test adjusts only for the
covariates you supply. If the propensity model fits poorly, you get a
warning and `p_value` is `NA`. Farms in which every plot had the same
treatment carry no information about the effect, and a warning gives
their number.

When whole farms are treated, the test adjusts for nothing, even if you
supply farm-level covariates.

## What to read next

*Multi-site trials and the permutation null* uses
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
with `cluster_id` for a continuous treatment. *Does the treatment cause
the outcome, or do they share a cause?* explains the adjustment for
covariates. *A treatment that changes the spread and not the mean*
covers the doubly robust tests, for data without groups. *Getting
started with kernR* introduces kernels and permutation tests.

## Reproduce

Seed `42` generates the trial and seed `43` draws the ten treated farms.
The tests on twenty farms use `seed = 1L`. The test on five farms uses
no random numbers.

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
#>  [1] Matrix_1.7-6        gtable_0.3.6        jsonlite_2.1.0     
#>  [4] compiler_4.6.2      Rcpp_1.1.2          jquerylib_0.1.4    
#>  [7] splines_4.6.2       systemfonts_1.3.6   scales_1.4.0       
#> [10] textshaping_1.1.0   yaml_2.3.12         fastmap_1.2.0      
#> [13] lattice_0.23-1      ggplot2_4.0.5       R6_2.6.1           
#> [16] labeling_0.4.3      generics_0.1.4      knitr_1.53         
#> [19] desc_1.4.3          pillar_1.11.1       bslib_0.12.0       
#> [22] RColorBrewer_1.1-3  rlang_1.3.0         cachem_1.1.0       
#> [25] xfun_0.64           fs_2.1.0            sass_0.5.0         
#> [28] S7_1.0.1            otel_0.3.0          cli_3.6.6          
#> [31] withr_3.0.3         pkgdown_2.2.1       mgcv_1.9-4         
#> [34] PESTO_0.13.0        digest_0.6.39       grid_4.6.2         
#> [37] lifecycle_1.0.5     nlme_3.1-171        vctrs_0.7.4        
#> [40] evaluate_1.0.5      glue_1.8.1          data.table_1.18.6.1
#> [43] farver_2.1.2        ragg_1.6.0          rmarkdown_2.33     
#> [46] tools_4.6.2         htmltools_0.5.9
```
