# Are these draws calibrated, and do the engines agree?

``` r

library(kernR)
```

## Why

A statistician has a pipeline that produces posterior draws, and no way
to audit it from the inside. *Three inference engines were pointed at
the same model and each returned a posterior sample. I want two things
before I use any of them. Do these draws actually follow the
distribution they claim to represent, when all I can evaluate is an
unnormalised log density? And do the three engines agree with each
other, in a way that tells me which one departed if they do not?* A
third question comes up when the draws are forecasts: *is the forecast
right for every kind of case, or only on average?* This vignette answers
all three on synthetic samples where the answer is known.

## What

[`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md) is
the calibration half. It computes the kernel Stein discrepancy between a
sample and a target distribution, and its defining property is that it
needs only the target’s *score* – the gradient of its log density – so
the target may be unnormalised and no reference sample is required.
[`gaussian_score()`](https://max578.github.io/kernR/reference/gaussian_score.md)
supplies that gradient in closed form for a multivariate normal target;
[`numeric_score()`](https://max578.github.io/kernR/reference/numeric_score.md)
takes it by finite differences from any log-density function, which is
the adapter that lets an externally supplied log-posterior evaluator be
tested directly. The null is a wild bootstrap rather than a permutation,
because there is only one sample to resample. The default base kernel is
the inverse multi-quadric, which keeps power in higher dimensions where
a Gaussian kernel loses it; `kernel = "rbf"` selects the Gaussian
alternative.

[`concordance_test()`](https://max578.github.io/kernR/reference/concordance_test.md)
is the agreement half. Its input is a list of samples, one per source,
and it asks whether all of them could have come from one common
distribution. It returns a single p-value calibrated by one joint
permutation across all sources, so it is one test with one verdict
rather than a sweep of pairwise comparisons, and alongside it the full
`pairwise` matrix of discrepancies, so a rejection can be read down to
the source responsible.

[`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
answers the forecast question. It takes one set of predictive draws per
observation, the observed outcomes and the covariates, and tests whether
the forecast is calibrated at every covariate value. The result also has
a `marginal` part, which ignores the covariates and tests calibration on
average. For an outcome with several components and a Gaussian-mixture
forecast,
[`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md)
turns each observed vector into transform values that the same function
tests.

The first two are complementary and neither substitutes for the other.
Calibration compares one sample against a *density*; concordance
compares samples against *each other*. Agreement among independent
sources is corroborating evidence and is hard to fake; calibration
against the target is the absolute check that the agreed answer is also
the right one.

## Do

### A sample that follows its target

A synthetic sample of 200 points from a standard bivariate normal,
tested against the standard bivariate normal target that
[`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md)
assumes by default.

``` r

set.seed(1L)
x_ok <- matrix(rnorm(400L), ncol = 2L)
fit_ok <- ksd_test(x_ok, n_boot = 199L, seed = 1L)
fit_ok
#> 
#>    KSD Test
#> 
#> Statistic: -0.00225082 
#> P-value:   0.6300 
#> N:         200 
#> Perms:     199 
#> Kernel X:  imq
#> 
#> Goodness-of-fit verdict
#>   Stein kernel: imq (beta = -0.5)
#>   Bandwidth:    1.608 (median heuristic)
#>   Bootstrap:    wild, B = 199
#>   Surprise:     0.667 bits
#>   Verdict:      consistent with target
```

### The same sample, shifted

The identical points moved 0.7 in both coordinates, so the sample is
mis-specified against the same target by a known amount.

``` r

x_bad <- x_ok + 0.7
fit_bad <- ksd_test(x_bad, n_boot = 199L, seed = 1L)
fit_bad
#> 
#>    KSD Test
#> 
#> Statistic: 0.477917 
#> P-value:   0.0050 
#> N:         200 
#> Perms:     199 
#> Kernel X:  imq
#> 
#> Goodness-of-fit verdict
#>   Stein kernel: imq (beta = -0.5)
#>   Bandwidth:    1.608 (median heuristic)
#>   Bootstrap:    wild, B = 199
#>   Surprise:     7.644 bits
#>   Verdict:      REJECT (sample inconsistent with target)
```

### A target supplied as an unnormalised log density

When no closed-form score is available, hand
[`numeric_score()`](https://max578.github.io/kernR/reference/numeric_score.md)
a log density and it differentiates numerically. Any additive
normalising constant cancels in the gradient, so an unnormalised log
density is enough.

``` r

log_density <- function(z) -0.5 * rowSums(z^2)
fit_numeric <- ksd_test(
  x_ok, score = numeric_score(log_density), n_boot = 199L, seed = 1L
)
fit_numeric
#> 
#>    KSD Test
#> 
#> Statistic: -0.00225082 
#> P-value:   0.6300 
#> N:         200 
#> Perms:     199 
#> Kernel X:  imq
#> 
#> Goodness-of-fit verdict
#>   Stein kernel: imq (beta = -0.5)
#>   Bandwidth:    1.608 (median heuristic)
#>   Bootstrap:    wild, B = 199
#>   Surprise:     0.667 bits
#>   Verdict:      consistent with target
```

### Three sources that agree

Three synthetic samples of 200 points each, all drawn from the same
standard bivariate normal, standing in for three inference engines
pointed at one model.

``` r

set.seed(2L)
draws <- list(
  engine_a = matrix(rnorm(400L), ncol = 2L),
  engine_b = matrix(rnorm(400L), ncol = 2L),
  engine_c = matrix(rnorm(400L), ncol = 2L)
)
fit_agree <- concordance_test(draws, n_permutations = 199L, seed = 1L)
fit_agree
#> 
#>    Concordance Test
#> 
#> Statistic: 0.00131634 
#> P-value:   0.3650 
#> N:         600 
#> Perms:     199 
#> Kernel X:  rbf (bw = 1.682)
#> 
#> Concordance verdict
#>   Sources:    3 (engine_a, engine_b, engine_c)
#>   Verdict:    concordant
#>   Pairwise MMD-squared:
#>          engine_a engine_b  engine_c 
#> engine_a    0     0.00165   0.000591 
#> engine_b 0.00165     0      -0.000929
#> engine_c 0.000591 -0.000929    0
```

### One source departs

The same three samples with the third moved by 1 in both coordinates.

``` r

draws_shifted <- draws
draws_shifted$engine_c <- draws_shifted$engine_c + 1
fit_disagree <- concordance_test(
  draws_shifted, n_permutations = 199L, seed = 1L
)
fit_disagree$p_value
#> [1] 0.005
```

|          | engine_a | engine_b | engine_c |
|:---------|---------:|---------:|---------:|
| engine_a |   0.0000 |   0.0016 |   0.1788 |
| engine_b |   0.0016 |   0.0000 |   0.2067 |
| engine_c |   0.1788 |   0.2067 |   0.0000 |

Pairwise discrepancy matrix after engine_c is shifted. The overall
verdict is a single p-value; this matrix says which pair carries it.
{.table}

### The figure: what the pairwise matrix is measuring

``` r

to_frame <- function(lst, state) {
  do.call(rbind, lapply(names(lst), function(nm) {
    data.frame(
      dim1 = lst[[nm]][, 1L], dim2 = lst[[nm]][, 2L],
      source = nm, state = state, stringsAsFactors = FALSE
    )
  }))
}
cloud_df <- rbind(
  to_frame(draws, "as drawn"),
  to_frame(draws_shifted, "engine_c shifted")
)
ggplot2::ggplot(
  cloud_df, ggplot2::aes(x = dim1, y = dim2, colour = source)
) +
  ggplot2::geom_point(alpha = 0.6, size = 1.4) +
  ggplot2::facet_wrap(~state) +
  ggplot2::scale_colour_viridis_d(name = "source", end = 0.85) +
  ggplot2::labs(
    x = "coordinate 1", y = "coordinate 2",
    title = "Three sources, before and after one of them departs"
  ) +
  ggplot2::theme_minimal()
```

![The three sources' samples before and after engine_c is shifted. In
the left panel the three clouds are interleaved and the concordance test
does not reject; in the right panel engine_c has moved as a body while
the other two have not, which is the geometry the pairwise discrepancy
matrix summarises to a
number.](kernR-calibration_files/figure-html/fig-clouds-1.png)

The three sources’ samples before and after engine_c is shifted. In the
left panel the three clouds are interleaved and the concordance test
does not reject; in the right panel engine_c has moved as a body while
the other two have not, which is the geometry the pairwise discrepancy
matrix summarises to a number.

### A forecast that is right at every covariate value

Synthetic counts whose mean depends on one covariate. The forecast is a
Poisson regression fitted on 6,000 rows and tested on 200 new ones. Each
row of `draws_reg` holds 100 draws from the forecast for that row.

``` r

set.seed(3L)
make_counts <- function(n) {
  x <- rnorm(n)
  data.frame(x = x, y = rpois(n, exp(0.3 + 0.5 * x)))
}
train <- make_counts(6000L)
test <- make_counts(200L)

fit <- glm(y ~ x, family = poisson, data = train)
mu <- predict(fit, newdata = test, type = "response")
draws_reg <- matrix(rpois(200L * 100L, mu), nrow = 200L)
fit_reg <- conditional_calibration_test(
  draws_reg, test$y, test$x, n_boot = 199L, seed = 1L
)
fit_reg
#> 
#>   Conditional calibration test (draws)
#> 
#> Statistic:  -0.001616, p = 0.9750 (wild bootstrap, 199 replicates)
#> Marginal:   -0.001799, p = 0.8700 (same statistic, covariates ignored)
#> N:          200
#> Kernel X:   rbf (bw = 0.9615, standardised covariates)
#> Verdict:    not_rejected
```

### A forecast that is right only on average

The second forecast ignores `x`: each row gets 100 draws from the
training outcomes. Its marginal distribution is right, but its
distribution at any given `x` is wrong.

``` r

draws_avg <- matrix(
  sample(train$y, 200L * 100L, replace = TRUE), nrow = 200L
)
fit_avg <- conditional_calibration_test(
  draws_avg, test$y, test$x, n_boot = 199L, seed = 1L
)
fit_avg
#> 
#>   Conditional calibration test (draws)
#> 
#> Statistic:  0.009765, p = 0.0050 (wild bootstrap, 199 replicates)
#> Marginal:   -0.001379, p = 0.7000 (same statistic, covariates ignored)
#> N:          200
#> Kernel X:   rbf (bw = 0.9615, standardised covariates)
#> Verdict:    miscalibrated
```

``` r

pit_df <- rbind(
  data.frame(x = test$x, pit = fit_reg$pit, forecast = "Poisson regression"),
  data.frame(x = test$x, pit = fit_avg$pit, forecast = "ignores x")
)
pit_df$forecast <- factor(
  pit_df$forecast, levels = c("Poisson regression", "ignores x")
)
ggplot2::ggplot(pit_df, ggplot2::aes(x = x, y = pit)) +
  ggplot2::geom_point(alpha = 0.6, size = 1.4, colour = "#31688E") +
  ggplot2::facet_wrap(~forecast) +
  ggplot2::labs(
    x = "covariate x", y = "probability integral transform",
    title = "The same 200 outcomes under two forecasts"
  ) +
  ggplot2::theme_minimal()
```

![Probability integral transform of each test outcome against x. A
calibrated forecast gives values spread evenly between 0 and 1 at every
x (left). The forecast that ignores x gives low values at small x and
high values at large x, although the values taken together are spread
evenly (right).](kernR-calibration_files/figure-html/fig-pit-1.png)

Probability integral transform of each test outcome against x. A
calibrated forecast gives values spread evenly between 0 and 1 at every
x (left). The forecast that ignores x gives low values at small x and
high values at large x, although the values taken together are spread
evenly (right).

### A forecast of two outcomes at once

Here each synthetic observation is a pair, and the forecast is a mixture
of two bivariate normal distributions.
[`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md)
takes the mixture as a list of weights, means and covariances. It
returns the transform of the first coordinate, then the transform of the
second given the first. If the forecast is right, the two columns are
uniform and independent of each other. The outcomes are already inside
the transform values, so `observed = NULL`, and there are no covariates,
so `covariates = NULL`.

``` r

set.seed(4L)
cor_mat <- function(r) matrix(c(1, r, r, 1), 2L)
law <- list(
  weights = c(0.6, 0.4),
  means = rbind(c(-1.5, -1), c(1.5, 1)),
  covs = array(c(cor_mat(0.6), cor_mat(-0.3)), c(2L, 2L, 2L))
)
group <- sample(1:2, 300L, replace = TRUE, prob = law$weights)
pairs <- matrix(0, 300L, 2L)
for (k in 1:2) {
  rows <- which(group == k)
  noise <- matrix(rnorm(2L * length(rows)), ncol = 2L)
  pairs[rows, ] <- sweep(noise %*% chol(law$covs[, , k]), 2L,
                         law$means[k, ], "+")
}

fit_mix <- conditional_calibration_test(
  rosenblatt_pit(pairs, law), observed = NULL, covariates = NULL,
  type = "pit", n_boot = 199L, seed = 1L
)
fit_mix
#> 
#>   Marginal calibration test (pit)
#> 
#> Statistic:  -0.001457, p = 0.9300 (wild bootstrap, 199 replicates)
#> N:          300
#> Dimension:  2
#> Verdict:    not_rejected
```

The second forecast has the sign of each correlation reversed. Its
forecast for either coordinate alone is still exactly right.

``` r

law_flipped <- law
law_flipped$covs <- array(c(cor_mat(-0.6), cor_mat(0.3)), c(2L, 2L, 2L))

fit_flipped <- conditional_calibration_test(
  rosenblatt_pit(pairs, law_flipped), observed = NULL, covariates = NULL,
  type = "pit", n_boot = 199L, seed = 1L
)
fit_flipped
#> 
#>   Marginal calibration test (pit)
#> 
#> Statistic:  0.02061, p = 0.0050 (wild bootstrap, 199 replicates)
#> N:          300
#> Dimension:  2
#> Verdict:    miscalibrated
```

The forecast for one coordinate alone is a mixture of two normal
distributions. Testing the coordinates separately, each against its own
forecast, does not find the error:

``` r

p_separate <- vapply(1:2, function(j) {
  one <- list(
    weights = law_flipped$weights,
    means = law_flipped$means[, j, drop = FALSE],
    covs = law_flipped$covs[j, j, , drop = FALSE]
  )
  conditional_calibration_test(
    rosenblatt_pit(pairs[, j], one), observed = NULL, covariates = NULL,
    type = "pit", n_boot = 199L, seed = 1L
  )$p_value
}, numeric(1))
p_separate
#> [1] 0.795 0.440
```

Use
[`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md)
when the forecast is a Gaussian mixture whose parameters you have. Use
[`joint_coverage_test()`](https://max578.github.io/kernR/reference/joint_coverage_test.md)
when you have only draws, with one ensemble shared by all observations.

### All nine verdicts

| Check | Test | Statistic | p-value | Reject at 0.05 |
|:---|:---|---:|---:|:---|
| draws follow the target | ksd_test() | -0.00225 | 0.630 | FALSE |
| draws shifted by 0.7 | ksd_test() | 0.47792 | 0.005 | TRUE |
| target as an unnormalised log density | ksd_test(numeric_score) | -0.00225 | 0.630 | FALSE |
| three sources agree | concordance_test() | 0.00132 | 0.365 | FALSE |
| engine_c shifted by 1 | concordance_test() | 0.38710 | 0.005 | TRUE |
| Poisson regression forecast | conditional_calibration_test() | -0.00162 | 0.975 | FALSE |
| forecast that ignores x | conditional_calibration_test() | 0.00976 | 0.005 | TRUE |
| mixture forecast of pairs | conditional_calibration_test() | -0.00146 | 0.930 | FALSE |
| correlation signs reversed | conditional_calibration_test() | 0.02061 | 0.005 | TRUE |

The nine verdicts in this vignette. {.table}

## Read

The well-specified sample gives a kernel Stein discrepancy of -0.00225
with a p-value of 0.63, so the test does not reject: the sample is
consistent with the target it was drawn from, which is the answer the
construction demands. The statistic is a U-statistic and takes small
negative values under the null, which is why a number below zero is not
a sign of trouble; what matters is where it falls in its own bootstrap
null. Moving the same points by 0.7 lifts it to 0.478, larger than the
well-specified value by 0.48 in absolute terms and exceeded by 0 of the
199 bootstrap draws, so the p-value falls to 0.005. The numerically
differentiated score reproduces the well-specified verdict: statistic
-0.00225 against -0.00225 from the closed-form score, the two differing
by 4.7e-15. The finite-difference gradient is an approximation, so exact
agreement is not expected and the two verdicts matching is what the
adapter has to deliver.

The three concordant sources give a p-value of 0.365, so the joint test
does not reject and the three may be treated as mutually consistent.
Shifting the third drops the p-value to 0.005. The pairwise matrix
localises it: the two discrepancies involving `engine_c` are 0.179 and
0.207, while the `engine_a` to `engine_b` discrepancy stays at 0.0016.
The figure of the three samples shows the same fact as geometry: one
cloud has moved as a body and the other two have not.

The Poisson regression forecast gives a conditional p-value of 0.975 and
is not rejected. The forecast that ignores `x` gives 0.005 and is
rejected, while its marginal p-value is 0.7. A check that looks only at
the overall distribution of the transform values would have passed it.

The mixture forecast of pairs has a p-value of 0.93 and is not rejected.
With the correlation signs reversed the p-value is 0.005. Tested one
coordinate at a time, that forecast gives 0.795 and 0.44 and is not
rejected.

## Limits

Every sample here is synthetic and drawn independently, which is the
condition all three tests assume; posterior draws from a Markov chain
are autocorrelated, and neither the wild bootstrap nor the joint
permutation corrects for that, so a chain should be thinned to something
close to independent before
[`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md) or
[`concordance_test()`](https://max578.github.io/kernR/reference/concordance_test.md)
is applied. The kernel Stein discrepancy tests a sample against a
*stated* target: it can tell you the draws do not follow the density you
supplied, and it cannot tell you the density you supplied is the right
one. A concordance verdict is symmetric in the sources, so three engines
that share a defect will agree and pass; agreement is evidence only to
the extent that the sources are genuinely independent, and nothing in
this vignette establishes that they are. Every p-value here is bounded
below by `1 / (B + 1)` for the bootstrap or permutation budget `B` used.

[`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
needs a forecast fitted on separate data, and on enough of it. Estimated
parameters differ from the true values even when the model is correct,
and with a small training set the test rejects because of that. The
table gives simulated rejection rates at the 5% level for correctly
specified forecasts with two to five parameters.

| Training rows per test row | 1    | 3   | 10  | 30  | 100 |
|----------------------------|------|-----|-----|-----|-----|
| Rejected (%)               | 17.1 | 8.8 | 6.2 | 5.5 | 5.3 |

Fit the forecast on at least 30 times as many rows as you test it on, as
in the example above. If you cannot, and the forecast comes from a
parametric model, pass the derivative of each test row’s PIT or
predicted probability with respect to the parameters as `gradient`, and
the covariance of the estimates from the training fit as `vcov`. The
test then allows for the estimation error. This covers a binary outcome
and a PIT with one column. In the same simulations its rejection rate
stayed close to 5% from one training row per test row upwards. The help
page gives an example. A small test set has little power. A logistic
forecast that wrongly omits a quadratic term, fitted on 100 times as
many rows as it was tested on, was rejected in 11% of simulated data
sets with 100 test rows, 59% with 500 and all of them with 2,000. The
help page gives the simulation settings.

[`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md)
depends on the order of the coordinates. A correct forecast passes in
any order, but the power against a wrong one can change with it. Choose
the order before looking at the outcomes.

## What to read next

*Is the calibrated model right about more than the mean?* takes the same
distributional idea to the posterior-predictive question, comparing a
calibrated ensemble against held-out observations. *Getting started with
kernR* introduces the kernel and two-sample machinery the tests here are
built on. *Scaling HSIC to large ensembles* covers the low-rank
approximations that the two Nystrom variants,
[`ksd_test_nystrom()`](https://max578.github.io/kernR/reference/ksd_test_nystrom.md)
and
[`concordance_test_nystrom()`](https://max578.github.io/kernR/reference/concordance_test_nystrom.md),
are built from.

## Reproduce

Seed `1` for the goodness-of-fit samples, `2` for the three sources, `3`
for the counts and `4` for the pairs; `seed = 1L` passed to every test
so the wild-bootstrap and permutation draws are fixed. Package versions
follow.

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
#> [1] kernR_0.13.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] vctrs_0.7.4         cli_3.6.6           knitr_1.52         
#>  [4] rlang_1.3.0         xfun_0.63           otel_0.3.0         
#>  [7] generics_0.1.4      S7_1.0.1            textshaping_1.1.0  
#> [10] data.table_1.18.6.1 jsonlite_2.0.0      labeling_0.4.3     
#> [13] glue_1.8.1          htmltools_0.5.9     PESTO_0.12.0.9000  
#> [16] ragg_1.6.0          sass_0.5.0          scales_1.4.0       
#> [19] rmarkdown_2.32      grid_4.6.2          evaluate_1.0.5     
#> [22] jquerylib_0.1.4     fastmap_1.2.0       yaml_2.3.12        
#> [25] lifecycle_1.0.5     compiler_4.6.2      RColorBrewer_1.1-3 
#> [28] fs_2.1.0            Rcpp_1.1.2          farver_2.1.2       
#> [31] systemfonts_1.3.6   digest_0.6.39       viridisLite_0.4.3  
#> [34] R6_2.6.1            bslib_0.12.0        withr_3.0.3        
#> [37] tools_4.6.2         gtable_0.3.6        pkgdown_2.2.1      
#> [40] ggplot2_4.0.5       cachem_1.1.0        desc_1.4.3
```
