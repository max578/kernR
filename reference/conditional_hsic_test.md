# Conditional HSIC Test of No Effect Given Confounders

Tests whether `y` is independent of `x` given `z`. When every common
cause of `x` and `y` is in `z` (the back-door assumption), this is the
hypothesis that `x` has no effect on `y` at any value of `z`. The
statistic is the HSIC between the residual of `x` given `z` and the pair
formed by `z` and the residual of `y`. Its null distribution comes from
copies of `x` drawn from a model of `x` given `z`, which keep the
dependence of `x` on `z` but not any dependence on `y`.

## Usage

``` r
conditional_hsic_test(
  x,
  y,
  z,
  x_model = c("gaussian", "strata"),
  n_permutations = 200L,
  cluster_id = NULL,
  seed = NULL,
  kernel_x = kernel_spec(),
  kernel_y = kernel_spec(),
  kernel_z = kernel_spec()
)
```

## Arguments

- x:

  Numeric vector, or a one-column matrix or data frame: the treatment. A
  treatment with exactly two distinct values is binary.

- y:

  Numeric vector, matrix or data frame: the outcome.

- z:

  Numeric matrix or data frame: the confounders, one row per
  observation.

- x_model:

  `"gaussian"` (default), `"strata"`, or a function of `z` returning one
  draw of `x` for every row. See the section on models of `x` given `z`.

- n_permutations:

  Integer. Number of null copies of `x`. Default 200.

- cluster_id:

  Optional vector of length `nrow(z)` giving the cluster of each row
  (site, paddock, farm), with at least two clusters.

- seed:

  Integer or `NULL`. Random seed.

- kernel_x, kernel_y, kernel_z:

  Kernel specifications for `r_x` and `r_y`, the residuals of `x` and
  `y`, and for the standardised columns of `z`. Default RBF with the
  median-heuristic bandwidth.

## Value

An object of class `"kernel_test_result"` with components:

- statistic:

  HSIC between the residual of `x` and the pair of `z` and the residual
  of `y` (see the section on the statistic).

- p_value:

  (1 + number of null values at least `statistic`) / (1 +
  `n_permutations`), or `NA` when the model of `x` is refused.

- method:

  `"conditional HSIC"`.

- n:

  Number of rows.

- n_permutations:

  Number of null copies.

- null_distribution:

  The statistic on each null copy.

- x_model:

  `"gaussian"`, `"strata"` or `"user"`.

- r2_x_given_z:

  R^2 of the fitted mean of `x` given `z` (and cluster) used for `r_x`,
  `1 - sum(r_x^2) / sum((x - mean(x))^2)`, with `x` coded 0 and 1 when
  binary. `NA` for a function `x_model`.

- n_strata:

  Number of strata with at least two rows when `x_model = "strata"`, and
  `NA` otherwise.

- model_check:

  `"accepted"`, `"refused"` or, unless `x_model` is `"gaussian"`,
  `"not_checked"`.

- model_check_p_value, model_spread_p_value:

  p-values of the checks of the mean and of the spread of `x` given `z`,
  `NA` when not made.

- model_reason:

  Why the model was refused, or `NULL`.

- ess:

  Effective sample size: `NA`, as the test is unweighted.

- kernel_x, kernel_y, kernel_z:

  Kernel specifications with the bandwidths used. For `r_x`, the
  bandwidth of the observed data.

- call:

  The matched call.

## Difference from bd_hsic_test()

[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
tests whether the distribution of `y` under the intervention `do(x)`
changes with `x`, averaged over `z`. Effects that differ in sign between
values of `z` can cancel in that average. This test compares rows with
similar `z` and detects them. It also works when `x` is largely
predictable from `z`, where the density-ratio weights of
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
become unstable: it needs only that `x` varies among rows with similar
`z`.

## Statistic

The terms of the model in `z` are an intercept, the standardised columns
of `z`, their squares and their pairwise products, and one intercept per
cluster when `cluster_id` is given. `r_y` is the residual of the
least-squares fit of `y` on these terms. `r_x` is `x` minus its fitted
mean: from least squares on the same terms for `"gaussian"` and a
function `x_model`, from the logistic fit for a binary `x` under
`"gaussian"`, and the mean of its stratum for `"strata"`. Each copy of
`x` gets its residual in the same way. The statistic is the biased HSIC
estimate `tr(K H L H) / n^2`, where `K` is the kernel matrix of `r_x`,
`L` is the elementwise product of the kernel matrices of the
standardised columns of `z` and of `r_y`, and `H` is the centring
matrix.

## Power

In simulation (two normal confounders, `x` normal given `z` with R^2 0.4
or 0.8, 5% level, 1000 data sets per setting at `n = 200` and 500 at
`n = 500`), the test detected a linear effect of `x` on `y` in about 80%
of data sets at `n = 200` and 95% at `n = 500`, a U-shaped effect in 91%
to 96%, an effect on the spread of `y` only in 67% to 95%, and an effect
whose sign turns around a circle of `z` values in about 95%. The 4% to
7% of data sets without a verdict count as not detected. The test was
weaker for an effect whose sign follows the sign of one confounder (33%
at `n = 200`, 87% at `n = 500`) and for a small linear-plateau response
whose slope grows with `z` (19% to 56%).

## Models of x given z

`x_model` sets how the null copies of `x` are drawn.

- `"gaussian"` (default): `x` given `z` is normal with constant
  variance, and its mean is a linear combination of the terms above.
  Each copy is a new draw of `x` for every row from this model, given
  the least-squares fitted values and residual sum of squares of `x`.
  When the model is right, the test is then exact whatever its
  coefficients and variance. When the mean of `x` given `z` is not
  quadratic in `z`, the test rejects too often, and more data makes it
  worse. The same holds when the spread of `x` changes with `z`. See the
  next section. When `x` takes exactly two values, the model is a
  logistic regression on the same terms and the copies are Bernoulli
  draws from the fitted probabilities. This test is approximate: with
  two normal confounders and `n = 100` it rejected 2.6% of true nulls at
  the 5% level (4000 data sets), so it was cautious.

- `"strata"`: `x` is permuted within strata, groups of rows with
  identical `z` (and cluster). The test is exact when the rows of a
  stratum are exchangeable. `z` must take repeated values; rows alone in
  their stratum do not enter the permutation.

- A function of `z` that returns one draw of `x` for every row, called
  with `z` as supplied. The test is exact at every sample size when the
  function draws from the true distribution of `x` given `z`, as in a
  randomised design whose allocation rule is known.

## When the model of x given z is wrong

The test holds its level only if the model of `x` given `z` is right.
The statistic contains `z`, so a part of the mean of `x` that the model
misses looks like an effect. So does a spread of `x` that changes with
`z`: with a standard deviation proportional to `exp(0.2 z_2)` and no
effect of `x`, the unchecked test rejected in 82% of 1000 data sets at
`n = 500`.

With `x_model = "gaussian"` the model is therefore checked first. The
residuals of `x` are compared with those of 200 copies of `x` drawn from
the model, once for a mean and once for a spread that depends on `z`,
each at the 2.5% level. When either check fails there is no verdict:
`p_value` is `NA`, with a warning of class `kernR_x_model_refused`. A
right normal model is refused in about 5% of data sets. For a two-valued
`x` only the mean is checked. When `z` takes so few values that the
model fits a mean to each, no mean can be missed and
`model_check_p_value` is 1. The checks do not see a spread that differs
between clusters but not with `z`, and they can miss a small departure.

So a p-value that gets past the checks is not always reliable. In 2000
data sets with the changing spread above, the checks refused 1930, and
15 of the 70 p-values that were returned (21%) were false rejections.
Skewed noise in `x` does the same to a lesser degree. With exponential
noise around a linear mean and `n = 160`, they refused 287 of 1000 data
sets, and 73 of the 713 p-values returned (10%) were false rejections.
The test is exact only when the model is right, and passing the checks
does not show that it is.

Without the check, in 1000 simulated data sets per setting with no
effect of `x`, and the mean of `x` proportional to `sin(2 z_1) + z_2^2`,
the test with `x_model = "gaussian"` rejected at the 5% level in:

|                   |      |      |      |      |       |       |
|-------------------|------|------|------|------|-------|-------|
| R^2 of `x` on `z` | 0.10 | 0.25 | 0.40 | 0.60 | 0.80  | 0.95  |
| `n = 200`         | 5%   | 5%   | 7%   | 15%  | 52%   | 99.9% |
| `n = 500`         | 7%   | 10%  | 16%  | 50%  | 99.6% | 100%  |

After a refusal, plot the residual of `x` against each column of `z` and
add the missing terms as columns of `z`, or pass a function as `x_model`
when the allocation of `x` is known. A function is not checked.

## No variation of x within z

When `x` is a function of `z`, the data cannot show an effect of `x` at
fixed `z`, and the test stops with an error of class
`kernR_no_within_z_variation`. With `"gaussian"` it stops when the
residual variance is zero to machine precision or the logistic model
separates the two values of `x`, and with `"strata"` when no stratum
holds two distinct values of `x`, as with a continuous `z` that has no
repeated values. The test needs rows with the same `z` and different
`x`, as in randomised strip trials.

## Clusters

With `cluster_id`, the null hypothesis is that `y` is independent of `x`
given `z` and the cluster. For `"gaussian"`, the model of `x` has one
intercept per cluster, and the test stays exact when that model is
right. For `"strata"`, strata are formed within clusters. A function
`x_model` cannot be combined with `cluster_id`. Handle clusters inside
the function instead.

## Random numbers

The null copies use R's random number generator:
[`rnorm()`](https://rdrr.io/r/stats/Normal.html) (normal kind
`"Inversion"` by default) for the gaussian model,
[`runif()`](https://rdrr.io/r/stats/Uniform.html) for a binary `x`, and
[`sample.int()`](https://rdrr.io/r/base/sample.html) (sample kind
`"Rejection"` by default) for permutations within strata. `seed` is
passed to [`set.seed()`](https://rdrr.io/r/base/Random.html). The
median-heuristic bandwidth for `r_x` is recomputed for each copy.

## References

Berrett, T. B., Wang, Y., Barber, R. F., & Samworth, R. J. (2020). The
conditional permutation test for independence while controlling for
confounders. *Journal of the Royal Statistical Society Series B*, 82(1),
175-197. [doi:10.1111/rssb.12340](https://doi.org/10.1111/rssb.12340)

Candès, E., Fan, Y., Janson, L., & Lv, J. (2018). Panning for gold:
'model-X' knockoffs for high dimensional controlled variable selection.
*Journal of the Royal Statistical Society Series B*, 80(3), 551-577.
[doi:10.1111/rssb.12265](https://doi.org/10.1111/rssb.12265)

## See also

[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
for the do-null.

## Examples

``` r
set.seed(1)
n <- 200
z <- matrix(rnorm(2 * n), n, 2)
x <- z[, 1] + rnorm(n)
y <- sin(z[, 1]) + z[, 2] + 0.5 * x + rnorm(n, sd = 0.5)
res <- conditional_hsic_test(x, y, z, n_permutations = 199, seed = 1)
#> Warning: conditional_hsic_test(): no verdict, `p_value` is NA: the check of the mean of `x` given `z` found a misfit (p = 0.020). Transformed confounders as columns of `z` may help. If the allocation of `x` is known, pass it as a function `x_model`.
res
#> 
#>    conditional HSIC Test
#> 
#> Statistic: 0.014381 
#> P-value:      NA 
#> N:         200 
#> Perms:     199 
#> Kernel X:  rbf (bw = 0.9988)
#> Kernel Y:  rbf (bw = 0.7153)
#> Model:     x given z: refused (no verdict) 
#> 

# Allocation of x given z known from the design: the test is exact
draw_x <- function(z) z[, 1] + rnorm(nrow(z))
conditional_hsic_test(x, y, z, x_model = draw_x, n_permutations = 199,
                      seed = 1)$p_value
#> [1] 0.015
```
