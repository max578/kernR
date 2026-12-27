# HSIC-Based Distributional Sensitivity Index

Computes HSIC-based sensitivity indices (Da Veiga, 2015) for each input
parameter against each output. By default returns first-order indices
only; `total_order = TRUE` adds the complementary total-order
decomposition.

## Usage

``` r
hsic_sensitivity(
  theta,
  y,
  total_order = FALSE,
  p_value = TRUE,
  n_permutations = 500L,
  total_order_ci = FALSE,
  n_bootstrap = 200L,
  ci_level = 0.95,
  total_order_test = c("none", "cond_perm"),
  design = c("independent", "dependent"),
  n_clusters_cp = "auto",
  p_adjust = c("BH", "holm", "hochberg", "bonferroni", "BY", "fdr", "none"),
  kernel_theta = kernel_spec(),
  kernel_y = kernel_spec(),
  seed = NULL,
  total_order_p_value = NULL
)
```

## Arguments

- theta:

  Numeric matrix `n x p` of input draws (one row per simulator run, one
  column per parameter). Vectors are coerced via
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html).

- y:

  Numeric matrix `n x q` of simulator outputs. Vectors are coerced via
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html).

- total_order:

  Logical. If `TRUE`, additionally compute the total-order
  HSIC-Sensitivity Index via Da Veiga's complement formulation. Requires
  `p >= 2`. Default `FALSE` (backwards- compatible).

- p_value:

  Logical. If `TRUE` (default), compute permutation p-values and
  BH-adjusted p-values for *first-order* indices. Set `FALSE` to skip
  the permutation null. Has no effect on total-order indices (see
  Details).

- n_permutations:

  Integer. Permutations per HSIC test. Default `500`.

- total_order_ci:

  Logical. If `TRUE`, compute pair-bootstrap percentile CIs for the
  total-order indices. Requires `total_order = TRUE`. Default `FALSE`
  (backwards-compatible). Replaces the misleading 0.0.0.9012
  `total_order_p_value` argument (removed in 0.0.0.9013; see Details).

- n_bootstrap:

  Integer. Pair-bootstrap resamples used for the total-order CI. Default
  `200`. Only consulted when `total_order_ci = TRUE`.

- ci_level:

  Numeric in `(0, 1)`. Two-sided percentile CI level for the total-order
  bootstrap. Default `0.95`. Only consulted when
  `total_order_ci = TRUE`.

- total_order_test:

  Character. `"none"` (default) or `"cond_perm"`. The latter runs the
  total-effect test of each input (see Details) and fills
  `p_value_total_order` and `p_value_total_order_adjusted`. Requires
  `total_order = TRUE`.

- design:

  Character. How the inputs were drawn. The total-effect test needs
  `"independent"` (default). `"dependent"` stops with an error of class
  `kernR_dependent_design_withdrawn`: no valid null for it is
  implemented.

- n_clusters_cp:

  Ignored, with a warning when set. It gave the number of bins of the
  test used up to 0.13.0.

- p_adjust:

  Character. Across-grid p-value adjustment method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Default
  `"BH"`.

- kernel_theta:

  A
  [`kernel_spec()`](https://max578.github.io/kernR/reference/kernel_spec.md)
  for parameter columns. Default RBF with median heuristic. Used for
  both first-order (per-column) and total-order (per `X_{~j}` subset).

- kernel_y:

  A
  [`kernel_spec()`](https://max578.github.io/kernR/reference/kernel_spec.md)
  for output columns. Default RBF with per-column median heuristic.

- seed:

  Integer or `NULL`. Random seed for reproducibility.

- total_order_p_value:

  Defunct as of 0.0.0.9013. Passing any non-`NULL` value errors with a
  pointer to `total_order_test` and `total_order_ci`.

## Value

An object of class `"hsic_sensitivity"` with components:

- index:

  `p x q` matrix of first-order HSIC-Sensitivity Indices in `[0, 1]`.

- statistic:

  `p x q` matrix of raw first-order HSIC statistics.

- p_value:

  `p x q` matrix of raw permutation p-values (first-order), or `NULL` if
  `p_value = FALSE`.

- p_value_adjusted:

  `p x q` matrix of adjusted p-values (first-order), or `NULL`.

- index_total_order:

  `p x q` matrix of total-order indices, or `NULL` when
  `total_order = FALSE`.

- statistic_total_order:

  `p x q` matrix of HSIC(`X_{~j}`, `Y_k`) statistics, or `NULL`.

- p_value_total_order, p_value_total_order_adjusted:

  `p x q` matrices of raw and adjusted p-values of the total-effect
  test, or `NULL` when `total_order_test = "none"`.

- statistic_total_order_test:

  `p x q` matrix of the test statistics HSIC(`X_j`, (`X_{~j}`, `Y_k`)),
  or `NULL`.

- design, total_order_null:

  The `design` of the test and its null, `"exact"`. `NULL` when
  `total_order_test = "none"`.

- total_order:

  Logical flag: was total-order requested?

- total_index:

  Length-`p` vector: per-parameter maximum *first-order* index across
  outputs (used for ranking; kept under this historical name for
  backwards compatibility).

- rank:

  Parameter indices ordered by descending `total_index`.

- n, n_permutations, param_names, output_names, p_adjust:

  Metadata.

- call:

  The matched call.

## Details

**First-order index** (always computed): \$\$S^{HSIC}\_j =
\frac{HSIC(X_j, Y)}{\sqrt{HSIC(X_j, X_j) \cdot HSIC(Y, Y)}}\$\$ is the
direct contribution of `X_j` to `Y` – analogous to (but not equal to)
the Sobol first-order index. Da Veiga (2015, eq. 19) defines the index
as the square root of this ratio, so `index` is the square of his index.
The ranking of inputs is the same.

**Total-order index** (when `total_order = TRUE`): \$\$T^{HSIC}\_j = 1 -
\frac{HSIC(X\_{\sim j}, Y)}{\sqrt{HSIC(X\_{\sim j}, X\_{\sim j}) \cdot
HSIC(Y, Y)}}\$\$ where `X_{~j}` is the parameter design with column `j`
removed. Like the Sobol total index, `T_j` is computed from `X_{~j}` and
`Y` only; the total-effect test below is the one that uses `X_j`. The
difference `T_j - S_j` is used as an *interaction screen*: `S_j` and
`T_j` are built from different normalisers (`HSIC(X_j, .)` versus
`1 - HSIC(X_{~j}, .)`), so **this is not a variance-budget identity** –
unlike a Sobol decomposition, `T_j - S_j` is not guaranteed to be
exactly zero on a purely additive model, and the two indices need not
sum, or agree, in any exact sense. On a purely additive model
`Y = sum_j f_j(X_j)` the gap is typically small relative to a genuinely
interactive model (`Y = X_1 X_2`), where `S_j` may be near zero (the
marginal signal averages out) while `T_j` is strong; use the *relative
size* of the gap across parameters as the interaction screen, not its
distance from an exact zero.

Unlike variance-based Sobol indices, both versions of the
HSIC-Sensitivity Index capture non-linear and distributional effects: a
parameter that affects the variance, skewness, or tail of `Y` without
shifting its mean is invisible to Sobol but visible to HSIC. The
normalisation bounds each index to `[0, 1]`.

## Relationship to Sobol indices

The HSIC-Sensitivity Index is a *dependence screen*, not a variance
decomposition, and it is **not a drop-in substitute for a Sobol index**.
A Sobol index apportions the variance of `Y`; the HSIC index measures
how strongly `X_j` and `Y` are statistically dependent under the chosen
kernels. Because the two answer different questions, their *rankings* of
the inputs need not agree – and on a function with a strong
additive-versus-interaction contrast they often will not. On the
Ishigami function, for instance, `X_2` carries the largest first-order
variance while `X_1` carries the strongest overall dependence (it drives
both a main effect and the `X_1`-`X_3` interaction), so the HSIC ranking
and the variance-based ranking differ by construction, not by error. Use
the HSIC index when the goal is to detect *any* statistical influence –
on the mean, variance, skewness, or tail of `Y` – and to screen a large
parameter set for dependence. When the goal is specifically to apportion
output variance (a first/total-order variance budget), use a
variance-based estimator such as `sensitivity::sobolEff()` or
`sensitivity::soboljansen()`; do not read an HSIC ranking as a Sobol
ranking.

Optional permutation p-values are computed for first-order indices
(Benjamini-Hochberg-adjusted across the grid by default).

**Total-order uncertainty quantification (`total_order_ci = TRUE`, since
0.0.0.9013).** A pair-bootstrap percentile CI on the index `T_j` itself:
resample `(theta, y)` pairs with replacement `n_bootstrap` times,
recompute `T_j` on each resample, report a `ci_level` (default 95%)
two-sided percentile interval. This is uncertainty quantification, not a
hypothesis test.

**Total-effect test of `X_j` (`total_order_test = "cond_perm"`).** Tests
`H_0: Y _||_ X_j | X_{~j}`, that `Y` does not depend on `X_j` once
`X_{~j}` is known. The statistic is `HSIC(X_j, (X_{~j}, Y_k))`, with the
product kernel `K_{~j} * K_{Y_k}` on the pair, and its null distribution
comes from permuting column `j` of `theta` over all rows. When the
inputs are drawn independently (Monte Carlo or Latin hypercube sampling
from independent priors), `X_j` is independent of `(X_{~j}, Y)` under
`H_0`, so the test is exact at every `n`: the p-value
`(1 + #{T_perm >= T_obs}) / (1 + n_permutations)` satisfies
`P(p <= alpha) <= alpha`.

With dependent inputs this test rejects even when `H_0` holds. A warning
of class `kernR_sensitivity_dependent_inputs` is given when the Spearman
correlation of any pair of inputs exceeds the two-sided 5% Bonferroni
critical value over all pairs. Judge independence from how the inputs
were drawn, not from the warning: in 200 simulated data sets at
`n = 100` with pairwise input correlation 0.1, the test rejected a true
`H_0` in 12.5% at the 5% level, and the warning fired in 26% of them.
For correlated inputs, test input `j` with
`conditional_hsic_test(theta[, j], y, theta[, -j])`, which has the same
`H_0` and needs a model of `X_j` given the other inputs.

The `p_adjust` method applies grid-wide. Permutations are drawn through
R's random number generator, so `seed` makes the p-values reproducible
under the active RNG kind (the R default Mersenne-Twister unless changed
by the caller).

Total-order CIs cost `B * p * q` kernel re-evaluations on resampled
designs; set `n_bootstrap` accordingly. Use the CI for uncertainty bars
on the index magnitude; do not interpret it as a significance verdict.

## References

Da Veiga, S. (2015). Global sensitivity analysis with dependence
measures. *Journal of Statistical Computation and Simulation*, 85(7),
1283-1305.

Gretton, A., Bousquet, O., Smola, A., & Scholkopf, B. (2005). Measuring
statistical dependence with Hilbert-Schmidt norms. *ALT*, 63-77.

## See also

[`hsic_identifiability()`](https://max578.github.io/kernR/reference/hsic_identifiability.md),
[`hsic_test()`](https://max578.github.io/kernR/reference/hsic_test.md)

Other sensitivity and identifiability:
[`hsic_identifiability()`](https://max578.github.io/kernR/reference/hsic_identifiability.md),
[`lhs_design()`](https://max578.github.io/kernR/reference/lhs_design.md)

## Examples

``` r
# \donttest{
set.seed(1)
n <- 80L
theta <- matrix(stats::runif(n * 3L), nrow = n,
                dimnames = list(NULL, c("active", "weak", "inert")))
y <- 2 * theta[, "active"] +
     0.5 * theta[, "weak"] +
     stats::rnorm(n, sd = 0.1)
fit <- hsic_sensitivity(theta, y, total_order = TRUE,
                        n_permutations = 199L, seed = 1L)
fit
#> 
#>   HSIC-Sensitivity Indices
#> 
#> Parameters:   3 
#> Outputs:      1 
#> N:            80 
#> Permutations: 199 
#> P-adjust:     BH 
#> Total-order: yes
#> 
#> Per-parameter ranking (descending S, max across outputs):
#>   S = first-order index   T = total-order index   interaction = T - S
#> 
#>  parameter S_first_max T_total_max interaction min_p_first
#>     active       0.879       0.956       0.077      0.0150
#>       weak       0.055       0.419       0.364      0.1200
#>      inert       0.014       0.328       0.314      0.7100
#> 
# }
```
