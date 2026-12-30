# Does the treatment cause the outcome, or do they share a cause?

``` r

library(kernR)
```

## Why

An agronomist has an observational record rather than a randomised
trial. *Paddocks that got the higher residue-retention intensity also
happen to be the wetter, higher-nitrogen paddocks. Yield and management
move together in my data, but so would they if management did nothing at
all and the soil were doing all the work. Can I ask whether management
moves yield, having subtracted what the soil explains, without first
assuming the effect is a straight line?* This vignette answers that with
the backdoor-adjusted HSIC test, on three synthetic designs where the
right answer is known by construction: a linear causal effect, no causal
effect at all, and a curved causal effect. It closes with the case in
which the test declines to answer.

## What

[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
tests the do-null hypothesis of Hu, Sejdinovic and Evans (2024),

``` math
H_0 : p(y \mid do(x)) = p^{*}(y) \quad \text{for all } x,
```

which asks whether the outcome is still associated with the treatment
*after* intervening on the treatment, rather than merely in the record
as observed. It gets there in three steps. First it estimates the
density ratio $`w(x, z) = p^{*}(x) / p(x \mid z)`$, which reweights the
observational sample so that it looks like a sample in which treatment
was assigned independently of the confounders;
[`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md)
and
[`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md)
expose that step on its own, with four interchangeable backends. Second
it computes HSIC between treatment and outcome under those weights, so
any dependence the kernel can represent counts, curved or otherwise.
Third it builds the null by permuting the outcome among plots with a
similar propensity score, the treatment expected from the confounders.
If the score misses part of how treatment depends on the confounders,
the test returns no p-value.

[`kernel_causal_test()`](https://max578.github.io/kernR/reference/kernel_causal_test.md)
is the formula front door to the same machinery: `y ~ x | z1 + z2` names
outcome, treatment and adjustment set in one expression. Every call
returns a `kernel_test_result` carrying the statistic, the permutation
null, the p-value, and the effective sample size (ESS) of the
density-ratio weights – the diagnostic that decides whether the verdict
is worth anything, which is the subject of the last section.

## Do

### A linear causal effect

A synthetic design of 300 observations. A two-column confounder drives
both treatment and outcome, and the treatment additionally has a genuine
linear effect on the outcome of 0.8 per unit.

``` r

set.seed(42L)
n_obs <- 300L
z_conf <- matrix(rnorm(n_obs * 2L), n_obs, 2L)
x_lin <- 0.5 * z_conf[, 1L] + rnorm(n_obs)
y_lin <- 0.8 * x_lin + 0.5 * z_conf[, 2L] + rnorm(n_obs)

fit_linear <- bd_hsic_test(x_lin, y_lin, z_conf,
  n_permutations = 299L, seed = 1L
)
fit_linear
#> 
#>    bd-HSIC Test
#> 
#> Statistic: 0.0110967 
#> P-value:   0.0033 
#> N:         300 
#> Perms:     299 
#> Kernel X:  rbf (bw = 1.016)
#> Kernel Y:  rbf (bw = 1.374)
#> ESS:       232.3 
#> Tail k:    0.173 (threshold 0.7) 
#> Groups:    40 (propensity model checks passed)
```

### No causal effect, confounding only

The same confounder and the same treatment, but the outcome is now built
from the confounder alone. Treatment and outcome are still correlated in
the record; nothing flows from one to the other.

``` r

set.seed(42L)
z_null <- matrix(rnorm(n_obs * 2L), n_obs, 2L)
x_null <- 0.5 * z_null[, 1L] + rnorm(n_obs)
y_null <- 0.5 * z_null[, 1L] + z_null[, 2L] + rnorm(n_obs)
marginal_r <- cor(x_null, y_null)
round(marginal_r, 3L)
#> [1] 0.128

fit_confounded <- bd_hsic_test(x_null, y_null, z_null,
  n_permutations = 299L, seed = 1L
)
fit_confounded
#> 
#>    bd-HSIC Test
#> 
#> Statistic: 0.000806024 
#> P-value:   0.1733 
#> N:         300 
#> Perms:     299 
#> Kernel X:  rbf (bw = 1.016)
#> Kernel Y:  rbf (bw = 1.488)
#> ESS:       232.3 
#> Tail k:    0.173 (threshold 0.7) 
#> Groups:    40 (propensity model checks passed)
```

### A curved causal effect

The advantage of a kernel statistic over a partialling-out method is
that it does not have to be told the shape of the effect. Here the
treatment enters the outcome as its square, so the average slope is
close to zero.

``` r

set.seed(42L)
n_quad <- 400L
z_quad <- matrix(rnorm(n_quad * 2L), n_quad, 2L)
x_quad <- 0.7 * z_quad[, 1L] + rnorm(n_quad)
y_quad <- x_quad^2 + z_quad[, 2L] + rnorm(n_quad, sd = 0.5)

fit_quadratic <- bd_hsic_test(x_quad, y_quad, z_quad,
  n_permutations = 299L, seed = 1L
)
fit_quadratic
#> 
#>    bd-HSIC Test
#> 
#> Statistic: 0.00693859 
#> P-value:   0.0033 
#> N:         400 
#> Perms:     299 
#> Kernel X:  rbf (bw = 1.157)
#> Kernel Y:  rbf (bw = 1.856)
#> ESS:       205.9 
#> Tail k:    0.640 (threshold 0.7) 
#> Groups:    40 (propensity model checks passed)
```

### The formula interface

``` r

dat_quad <- data.frame(
  y = y_quad, x = x_quad, z1 = z_quad[, 1L], z2 = z_quad[, 2L]
)
fit_formula <- kernel_causal_test(
  y ~ x | z1 + z2,
  data = dat_quad, method = "bd-hsic",
  n_permutations = 299L, seed = 1L
)
fit_formula
#> 
#>    bd-HSIC Test
#> 
#> Statistic: 0.00693859 
#> P-value:   0.0033 
#> N:         400 
#> Perms:     299 
#> Kernel X:  rbf (bw = 1.157)
#> Kernel Y:  rbf (bw = 1.856)
#> ESS:       205.9 
#> Tail k:    0.640 (threshold 0.7) 
#> Groups:    40 (propensity model checks passed)
```

### The figure: two nulls, two verdicts

``` r

null_df <- rbind(
  data.frame(
    statistic = fit_linear$null_distribution, design = "linear effect"
  ),
  data.frame(
    statistic = fit_confounded$null_distribution,
    design = "confounding only"
  )
)
obs_df <- data.frame(
  design = c("linear effect", "confounding only"),
  statistic = c(fit_linear$statistic, fit_confounded$statistic)
)
ggplot2::ggplot(null_df, ggplot2::aes(x = statistic, fill = design)) +
  ggplot2::geom_histogram(bins = 40L, alpha = 0.65,
                          position = "identity", colour = NA) +
  ggplot2::geom_vline(
    data = obs_df,
    ggplot2::aes(xintercept = statistic, colour = design),
    linewidth = 1
  ) +
  ggplot2::scale_fill_viridis_d(name = "design", end = 0.85) +
  ggplot2::scale_colour_viridis_d(name = "design", end = 0.85) +
  ggplot2::labs(
    x = "weighted HSIC statistic (unitless)",
    y = "permutations",
    title = "Where the observed statistic falls in its own null"
  ) +
  ggplot2::theme_minimal()
```

![Cluster-permutation null distributions of the weighted HSIC statistic
for the linear-effect design and the confounding-only design, with each
observed statistic marked by a vertical line in the matching colour. The
two nulls are nearly the same shape; only the observed statistics
separate the two
designs.](kernR-bdhsic_files/figure-html/fig-nulls-1.png)

Cluster-permutation null distributions of the weighted HSIC statistic
for the linear-effect design and the confounding-only design, with each
observed statistic marked by a vertical line in the matching colour. The
two nulls are nearly the same shape; only the observed statistics
separate the two designs.

| Design                       | Statistic | p-value |   ESS |   n |
|:-----------------------------|----------:|--------:|------:|----:|
| linear causal effect         |    0.0111 |  0.0033 | 232.3 | 300 |
| confounding only             |    0.0008 |  0.1733 | 232.3 | 300 |
| quadratic causal effect      |    0.0069 |  0.0033 | 205.9 | 400 |
| quadratic, formula interface |    0.0069 |  0.0033 | 205.9 | 400 |

bd-HSIC verdicts on the three synthetic designs, each against a 299-draw
permutation null. {.table}

### When the test declines to answer

A verdict is worth as much as the adjustment behind it.
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
checks the weights twice, with their effective sample size and with the
shape of their upper tail. It also fits a model of the treatment given
the covariates, and gives no p-value when that model is refused or when
the plots are too few for it. The design below is the ordinary way that
happens in a field record: too many covariates for too few plots. Fifty
plots carry a 24-column soil and climate block, and the management
variable is a function of the whole block.

``` r

set.seed(9L)
n_plots <- 50L
n_cov <- 24L
z_thin <- matrix(rnorm(n_plots * n_cov), n_plots, n_cov)
x_thin <- rowSums(z_thin) / sqrt(n_cov) + rnorm(n_plots)
y_thin <- 0.5 * x_thin + rnorm(n_plots)

gate_message <- character()
fit_thin <- withCallingHandlers(
  bd_hsic_test(x_thin, y_thin, z_thin, n_permutations = 199L, seed = 1L),
  warning = function(w) {
    if (startsWith(conditionMessage(w), "bd_hsic_test()")) {
      gate_message <<- c(gate_message, conditionMessage(w))
    }
    invokeRestart("muffleWarning")
  }
)
is_kernR_abstention(fit_thin)
#> [1] TRUE
class(fit_thin)
#> [1] "kernR_abstention"   "kernel_test_result"
```

Each gate states its own case. The messages are captured above rather
than printed as conditions so that this vignette renders without
warnings.

> bd_hsic_test(): x is largely predictable from z: R^2(x \| z) is 0.63.
> From 0.5 on, the weights have infinite variance for any rescaling of
> the reference density (Gaussian x and z), and p_star_scale was set
> to 1. A p-value from these weights should not be trusted. See ‘Strong
> confounding’ in ?bd_hsic_test. To test whether y depends on x given z,
> use conditional_hsic_test().

> bd_hsic_test(): no verdict, `p_value` is NA. 50 rows are too few to
> allow for interactions among 24 confounders. An interaction that is
> left out can look like an effect of the treatment. Use fewer
> confounders, or more rows: this design needs 488.

## Read

On the linear design the weighted HSIC statistic is 0.0111 against a
null whose draws reach 0.00247, giving a p-value of 0.0033: the effect
survives adjustment, which it should, because it was built in. On the
confounding-only design the raw correlation between treatment and
outcome is 0.128 – an association any unadjusted test would report – yet
the adjusted statistic is 8.06^{-4} with a p-value of 0.173. The
reweighting has removed the association, which is the whole point: what
looked like an effect was the soil.

The curved design is where a kernel statistic separates from a linear
adjustment. The treatment enters the outcome as its square, so the
average slope over the sample is close to zero and a partialling-out
method has nothing to find; bd-HSIC returns 0.00694 with a p-value of
0.0033. The formula interface reaches the same verdict on the same data,
statistic 0.00694, p-value 0.0033.

The figure carries the part the table cannot. The two permutation nulls
are almost the same distribution: the null does not know which design
produced it, because permuting among plots with a similar score keeps
the confounding structure in both cases. What differs is where the
observed statistic lands, and that is what the p-values report.

The last design is the one an analyst most needs to recognise. An
interaction between two covariates can look like an effect of the
treatment, and 50 rows are far too few to allow for the interactions of
24 covariates. `p_value` is NA, and `no_verdict` is
`"interactions_not_fitted"`. The tail check fires too: a linear model of
the management variable fits the sample too well ($`R^2`$ 0.63, against
a true value of 0.5), and at that strength of confounding no reference
density gives the weights a finite variance.
[`is_kernR_abstention()`](https://max578.github.io/kernR/reference/is_kernR_abstention.md)
is TRUE and the result carries the class `kernR_abstention` ahead of
`kernel_test_result`, which is how an orchestra consumer downstream
recognises that kernR declined to stand behind its own verdict without
having to know kernR’s field names. The remedies are more plots, a
smaller adjustment set, or a test of the effect among plots with similar
covariates, which the next section describes.

## Comparing plots with similar covariates

[`conditional_hsic_test()`](https://max578.github.io/kernR/reference/conditional_hsic_test.md)
asks whether `y` is independent of `x` given `z`. Under the same
back-door assumption, that is the hypothesis that management has no
effect at any value of the covariates. It uses no weights. Its null
comes from new draws of `x` from a model of `x` given `z`, so it needs
only that `x` varies among plots with similar covariates. That model is
checked first: when the mean or the spread of `x` still depends on the
covariates in a way the model misses, the test gives no verdict. Here
the management variable is largely predictable from two covariates, and
it has a linear effect on yield.

``` r

set.seed(11L)
n_strong <- 300L
z_strong <- matrix(rnorm(n_strong * 2L), n_strong, 2L)
x_strong <- 0.9 * z_strong[, 1L] + 0.3 * z_strong[, 2L] +
  0.45 * rnorm(n_strong)
y_effect <- 0.5 * x_strong + z_strong[, 1L] + rnorm(n_strong)
y_none <- z_strong[, 1L] + z_strong[, 2L] + rnorm(n_strong)

bd_strong <- suppressWarnings(
  bd_hsic_test(x_strong, y_effect, z_strong, n_permutations = 199L,
               seed = 1L)
)
cond_effect <- conditional_hsic_test(x_strong, y_effect, z_strong,
  n_permutations = 99L, seed = 1L
)
cond_none <- conditional_hsic_test(x_strong, y_none, z_strong,
  n_permutations = 99L, seed = 1L
)
cond_effect
#> 
#>    conditional HSIC Test
#> 
#> Statistic: 0.00209125 
#> P-value:   0.0100 
#> N:         300 
#> Perms:     99 
#> Kernel X:  rbf (bw = 0.4176)
#> Kernel Y:  rbf (bw = 0.9531)
#> Model:     x given z: checks passed
```

[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
declines on these data: its weights have an effective sample size of
10.1 out of 300 and a tail shape of 0.65, and its p-value of 0.045
misses the effect.
[`conditional_hsic_test()`](https://max578.github.io/kernR/reference/conditional_hsic_test.md)
finds it, with a p-value of 0.01, although `x` given `z` has an $`R^2`$
of 0.81. On the same treatment with yield built from the covariates
alone, its p-value is 1. When `x` is an exact function of `z`, no
variation is left to compare, and the test stops with an error rather
than returning a p-value.

## Limits

The three designs here are synthetic, with the confounding structure
known and the adjustment set complete by construction. No test in this
package can tell you that your adjustment set is complete: bd-HSIC
assumes the backdoor criterion holds for the covariates you supplied,
and an omitted confounder produces a confident wrong answer with a
healthy ESS. The density-ratio step is a fitted model too, so a badly
specified ratio biases the weighted statistic even when the ESS looks
acceptable; the ESS floor catches collapse, not misspecification. The
permutation assumes that plots with a similar propensity score are
exchangeable. Two checks of the propensity model guard that assumption,
but they see only the covariates supplied, and they find less the fewer
plots there are. In simulations with 5 covariates and no effect, the
treatment followed a fast wavy interaction of two covariates. The checks
refused the model in 98.5% of data sets with 500 plots, but in only 10%
with 200 plots. There the test rejected in 79% of all data sets, more
than version 0.14.1 (69%), and in 88% of those with a p-value. The 98.5%
holds for an outcome with normal errors. The second check predicts the
mean of the outcome. It finds almost nothing when the covariates change
only the spread of the outcome, and less when the outcome has two
values. With 500 plots the checks refused 30% of models with a
two-valued outcome, and the test gave 65% false positives. When only the
spread changed, the figures were 3% and 88%. Both rates of false
positives were higher than with 200 plots. The two checks also test a
less smooth fit than the one that forms the groups. For this wave with
200 plots, the fit that forms the groups was further from the truth. If
such a pattern is plausible, add it as a covariate. When the propensity
model held the right terms, with up to 10 covariates and 30 to 1,000
plots, false positives stayed between 1.8% and 5.2%. The section
*Propensity model* of
[`?bd_hsic_test`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
has the rates. When the design has sites or blocks, pass them as
`cluster_id`. Finally the p-values above are permutation p-values and
cannot fall below `1 / (n_permutations + 1)`.

## What to read next

*Choosing a density-ratio backend* compares the four backends behind the
adjustment step on one confounded design, and is the place to go when
the ESS diagnostic above is unsatisfactory. *Multi-site trials and the
permutation null* keeps the permutation inside the design’s own sites,
which is the right choice whenever the design has them. *A treatment
that changes the spread and not the mean* asks the distributional
version of the same causal question for a binary treatment.

## References

- Hu, R., Sejdinovic, D., & Evans, R. J. (2024). A kernel test for
  causal association via noise contrastive backdoor adjustment. *Journal
  of Machine Learning Research*, 25(160), 1-56.

## Reproduce

Seed `42` for the three causal designs, `9` for the collapsed-ESS design
and `11` for the strongly confounded design; `seed = 1L` passed to every
test so the density-ratio fit and the permutation draws are fixed.
Package versions follow.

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
#> [19] desc_1.4.3          bslib_0.12.0        RColorBrewer_1.1-3 
#> [22] rlang_1.3.0         cachem_1.1.0        xfun_0.64          
#> [25] fs_2.1.0            sass_0.5.0          S7_1.0.1           
#> [28] otel_0.3.0          viridisLite_0.4.3   cli_3.6.6          
#> [31] withr_3.0.3         pkgdown_2.2.1       mgcv_1.9-4         
#> [34] PESTO_0.13.0        digest_0.6.39       grid_4.6.2         
#> [37] lifecycle_1.0.5     nlme_3.1-171        vctrs_0.7.4        
#> [40] evaluate_1.0.5      glue_1.8.1          data.table_1.18.6.1
#> [43] farver_2.1.2        ragg_1.6.0          rmarkdown_2.33     
#> [46] tools_4.6.2         htmltools_0.5.9
```
