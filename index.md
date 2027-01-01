# kernR

**Kernel-Based Causal Distributional Testing for R**

kernR implements kernel-based hypothesis tests for causal inference and
distributional treatment effects. It can detect effects that standard
methods (t-tests, linear regression, Double ML) miss, including
non-linear causal associations, variance shifts, and distributional
changes that leave the mean unchanged.

A [17-minute
video](https://max578.github.io/kernR/articles/intro_video.html)
explains what a kernel is and how to choose its width, with the formulas
and the R code.

## Key Features

- **HSIC independence test** — detects non-linear dependencies that
  Pearson correlation misses
- **MMD two-sample test** — detects any distributional difference, not
  just mean shifts
- **Backdoor-adjusted HSIC (bd-HSIC)** — tests causal association after
  adjusting for confounders via density ratio estimation [(Hu,
  Sejdinovic & Evans, 2024)](https://jmlr.org/papers/v25/21-1409.html)
- **Conditional HSIC** — tests whether an outcome depends on a treatment
  at fixed values of the confounders
- **Doubly robust distributional tests (DR-DATE, DR-DETT)** — tests for
  distributional treatment effects with a doubly robust statistic
  [(Fawkes, Hu, Evans & Sejdinovic,
  2024)](https://openreview.net/pdf?id=5g5zFVj33K)
- **Hierarchical/nested data** — tests for a treatment effect in
  clustered data (farms, hospitals, schools), within clusters or across
  them depending on how treatment was assigned
- **Formula interface** —
  `kernel_causal_test(y ~ treatment | confounders, data = df)`
- **Fast C++ backend** — RcppArmadillo kernel engine with permutation
  inference

## Related packages

- [dHSIC](https://CRAN.R-project.org/package=dHSIC) implements the
  d-variable Hilbert-Schmidt independence criterion and hypothesis tests
  based on it.
- [energy](https://CRAN.R-project.org/package=energy) provides energy
  statistics for multivariate inference, including distance correlation
  and tests that compare two or more distributions.
- [DoubleML](https://CRAN.R-project.org/package=DoubleML) implements
  double (debiased) machine learning for partially linear and
  interactive regression models, including instrumental-variable
  versions.

dHSIC and energy test independence and differences between distributions
without adjusting for confounders. DoubleML estimates an average
treatment effect. kernR adds tests that adjust for confounders (bd-HSIC)
and doubly robust tests of whether a treatment changes the whole outcome
distribution (DR-DATE, DR-DETT), and a test for clustered data that
permutes within clusters, or whole clusters when treatment was assigned
to them.

## Installation

From GitHub (development version):

``` r

# install.packages("pak")
pak::pak("max578/kernR")
```

Pre-built binaries are available from r-universe (the PESTO
cross-package dependency resolves automatically from the same registry):

``` r

install.packages("kernR", repos = c(
  "https://max578.r-universe.dev",
  "https://cloud.r-project.org"
))
```

CRAN submission is in preparation.

## Quick Start

``` r

library(kernR)

# Detect non-linear dependence (HSIC)
set.seed(42)
x <- seq(-2, 2, length.out = 200)
y <- x^2 + rnorm(200, sd = 0.3)  # U-shaped relationship
cor.test(x, y)$p.value           # Pearson: p = 0.89 (misses it)
hsic_test(x, y, seed = 1)        # HSIC:    p = 0.002 (detects it)

# Test for distributional treatment effect (DR-DATE)
n <- 300
covariates <- matrix(rnorm(n * 2), n, 2)
treatment  <- rbinom(n, 1, plogis(0.3 * covariates[, 1]))
outcome    <- treatment * rnorm(n, sd = 2) +       # treatment changes variance
              (1 - treatment) * rnorm(n, sd = 1) +  # but NOT the mean
              covariates[, 1]

t.test(outcome[treatment == 1], outcome[treatment == 0])  # p = 0.94 (blind)
dr_date_test(outcome, treatment, covariates, seed = 1)    # p = 0.026 (sees it)
```

## When to Use kernR

| Your question | Traditional method | kernR function | Why kernR wins |
|----|----|----|----|
| Are X and Y related? (possibly non-linearly) | [`cor.test()`](https://rdrr.io/r/stats/cor.test.html) | [`hsic_test()`](https://max578.github.io/kernR/reference/hsic_test.md) | Detects U-shapes, periodicity, any non-linear pattern |
| Do two groups differ? (beyond means) | [`t.test()`](https://rdrr.io/r/stats/t.test.html) | [`mmd_test()`](https://max578.github.io/kernR/reference/mmd_test.md) | Detects variance, shape, and tail differences |
| Does X causally affect Y? (with confounders) | Double ML | [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md) | Detects non-linear effects; relies on a fitted model of X given the confounders |
| Does treatment change the outcome distribution? | [`t.test()`](https://rdrr.io/r/stats/t.test.html) / TMLE | [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md) | Full distributional comparison; doubly robust statistic, p-value relies on the treatment model |
| Effect on treated subgroup only? | — | [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md) | Allows units that could never be treated |
| Does treatment have an effect in clustered data? (plots in farms) | Mixed models | [`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md) | Non-parametric; permutes within clusters, or whole clusters if they were treated as a whole |

## Methodological Foundation

kernR implements methods from two peer-reviewed papers:

1.  **Hu, R., Sejdinovic, D., & Evans, R. J.** (2024). A kernel test for
    causal association via noise contrastive backdoor adjustment.
    *Journal of Machine Learning Research*, 25(160), 1–56.
    [Paper](https://jmlr.org/papers/v25/21-1409.html) \| [Original
    code](https://github.com/MrHuff/kgformula)

2.  **Fawkes, J., Hu, R., Evans, R. J., & Sejdinovic, D.** (2024).
    Doubly robust kernel statistics for testing distributional treatment
    effects. *Transactions on Machine Learning Research*.
    [Paper](https://openreview.net/pdf?id=5g5zFVj33K) \| [Original
    code](https://github.com/Jakefawkes/DR_distributional_test)

The tests for clustered data are kernR’s extension of these methods.

## Vignettes

- [`vignette("kernR-quickstart")`](https://max578.github.io/kernR/articles/kernR-quickstart.md)
  — 10-minute introduction
- [`vignette("kernR-bdhsic")`](https://max578.github.io/kernR/articles/kernR-bdhsic.md)
  — Causal association testing
- [`vignette("kernR-drtest")`](https://max578.github.io/kernR/articles/kernR-drtest.md)
  — Distributional treatment effect tests
- [`vignette("kernR-hierarchical")`](https://max578.github.io/kernR/articles/kernR-hierarchical.md)
  — Hierarchical/nested data

## Contributing

Bug reports and suggestions are welcome on the [GitHub issue
tracker](https://github.com/max578/kernR/issues). See
[CONTRIBUTING.md](https://max578.github.io/kernR/CONTRIBUTING.md) before
opening a pull request.

## Citation

If you use kernR in published work, please cite it:

``` r

citation("kernR")
```

Please also cite the papers listed under Methodological Foundation for
the methods you use.

## Licence

kernR is released under the MIT licence (sole copyright holder: Max
Moldovan).

Its required dependency **PESTO** is MIT-licensed from version 0.11.0,
the oldest version kernR accepts.
