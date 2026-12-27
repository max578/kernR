# Estimate Density Ratios via uLSIF

Unconstrained least-squares importance fitting (Kanamori, Hido &
Sugiyama, 2009, JMLR 10, 1391-1445): the ratio p_num / p_den is a
non-negative combination of RBF kernels centred at `min(100, n_num)`
numerator samples drawn at random. The kernel width and the ridge
`lambda` are chosen by the closed-form leave-one-out score of the
paper's Figure 2, which holds out the i-th numerator and the i-th
denominator sample together; the candidate grids are kernR's.

## Usage

``` r
estimate_rulsif(
  x_num,
  x_den,
  bandwidth_multipliers = c(0.125, 0.25, 0.5, 1, 2),
  lambdas = 10^(-3:1)
)
```

## Arguments

- x_num:

  Numeric matrix. Numerator samples.

- x_den:

  Numeric matrix. Denominator samples, where the ratio is evaluated.

- bandwidth_multipliers:

  Numeric vector. Candidate kernel widths as multiples of the
  median-heuristic bandwidth of the pooled sample.

- lambdas:

  Numeric vector. Candidate ridge parameters.

## Value

Named list with `weights` (the ratio at the rows of `x_den`, normalised
to sum to `nrow(x_den)`), `ess`, `method`, and the chosen `bandwidth`
and `lambda`.

## Details

No exported function calls it since kernR 0.14.0: on a Gaussian
confounding design its back-door weights had the right ranks but a
log-scale slope of about 1.4 against the true weights, so
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
no longer offers it.
