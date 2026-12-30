# Hierarchical Kernel Causal Test

Tests for a treatment effect in clustered data: patients within
hospitals, plots within farms. The level at which treatment was assigned
decides which test runs, and it is read from the data. When treatment
varies within at least one cluster, `y` is permuted within clusters.
When every cluster holds a single treatment value, whole clusters are
permuted. Treatment values closer than 1e-8 of their overall range count
as equal.

## Usage

``` r
hierarchical_test(
  y,
  treatment,
  covariates,
  cluster_id,
  method = "bd-hsic",
  kernel_y = kernel_spec(),
  n_permutations = 500L,
  seed = NULL,
  verbose = FALSE,
  ...
)
```

## Arguments

- y:

  Numeric vector or matrix. Outcome.

- treatment:

  Numeric vector with one value per row. Two-valued or continuous.

- covariates:

  Numeric matrix, data.frame, or data.table. Confounders. They are
  adjusted for when treatment varies within clusters. They are not used
  when treatment is assigned to whole clusters.

- cluster_id:

  Vector with one value per row identifying the clusters.

- method:

  Character. `"bd-hsic"` (default) is the only test that runs when
  treatment varies within clusters. `"dr-date"` and `"dr-dett"` were
  withdrawn there in 0.14.0 and stop with an error of class
  `kernR_hierarchical_method_withdrawn`. The argument is not used when
  treatment is assigned to whole clusters.

- kernel_y:

  Kernel specification for outcomes. Default is RBF with median
  heuristic.

- n_permutations:

  Integer. Number of permutations. Default is 500. Not used when
  treatment is assigned to 5 to 7 whole clusters.

- seed:

  Integer or `NULL`. Passed to
  [`set.seed()`](https://rdrr.io/r/base/Random.html) once, before any
  draw. The RNG kind in use is not changed. With 5 to 7 whole clusters
  it matters only above 2,500 rows (see the section on whole clusters).

- verbose:

  Logical. Print progress. Default is `FALSE`.

- ...:

  Further arguments of
  [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
  for example `density_ratio`, when treatment varies within clusters.
  `permutation = "naive"` is refused, because it permutes rows across
  clusters. When treatment is assigned to whole clusters, any further
  argument is an error. `weight_method` was removed in 0.14.0 and stops
  with an error of class `kernR_weight_method_removed`.

## Value

An object of class `"kernel_test_result"` with an additional list
`hierarchical`.

When treatment varies within clusters, the object is the result of
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
including `per_cluster_statistic`, and `hierarchical` holds:

- design:

  `"within_cluster"`.

- n_clusters:

  Number of clusters.

- n_constant_clusters:

  Number of clusters with a single treatment value.

When treatment is assigned to whole clusters, the object holds
`statistic`, `p_value`, `method`, `n`, `n_permutations`,
`null_distribution`, `kernel_y` and `call`. Its `ess` is `NA`, and
`weights` and `kernel_x` are `NULL`. With `K` clusters, 5 to 7,
`n_permutations` is `factorial(K) - 1`, because the observed arrangement
is counted separately. `hierarchical` holds:

- design:

  `"whole_cluster"`.

- n_clusters:

  Number of clusters.

- cluster_treatment:

  Treatment value of each cluster, named by cluster.

- assumption:

  The assumption of the test, as text.

- min_p_value:

  Lower bound for the exact permutation p-value: the share of cluster
  permutations that leave all distances between the treatment values of
  the clusters unchanged. With 5 to 7 clusters the reported p-value is
  never below it. With 8 or more, the reported p-value is estimated from
  `n_permutations` draws: it can fall below this bound, and it is never
  below `1 / (n_permutations + 1)`.

- exact:

  `TRUE` when every permutation of the clusters was used (5 to 7
  clusters), `FALSE` when permutations were drawn.

## Treatment varies within clusters

The test is
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
with `cluster_id`. By default `y` is permuted among rows of the same
cluster with similar propensity scores, as described in the section
Permutation groups of
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md).
When that test gives no verdict, `p_value` is `NA` here too.

Clusters that hold a single treatment value carry no information about
the effect. If there are any, a warning of class
`kernR_constant_treatment_clusters` gives their number. If treatment was
meant to be assigned to whole clusters, check the data: every cluster
must then hold a single value.

## Treatment assigned to whole clusters

The statistic is the HSIC between the treatment values of the clusters
and the distributions of `y` in the clusters, each represented by its
kernel mean. The p-value comes from permuting the treatment values
across clusters.

With 5 to 7 clusters every permutation of the clusters is used and the
p-value is exact. `n_permutations` is not used and the result does not
depend on `seed`, with one exception: with more than 2,500 rows the
median bandwidth of `y` is found from a random subset of the rows, which
`seed` fixes. With 8 or more clusters, `n_permutations` permutations are
drawn at random and the reported p-value estimates the exact one.

The test assumes no cluster-level confounding, as in a
cluster-randomised design. It does not adjust for any covariate.
Clusters are permuted freely, so pairing or stratification of the
clusters is not used.

At least 5 clusters are required. With fewer the function stops with an
error of class `kernR_too_few_clusters`. With few clusters and a
two-valued treatment the p-value cannot become small. The exact
permutation p-value is at least the share of cluster permutations that
leave the assignment unchanged or, when both treatment values are
equally frequent, swap them. For 5 clusters, 2 treated and 3 not, this
share is 0.1, and the p-value cannot be lower. The result prints this
bound as `Smallest p`.

## References

Hu, R., Sejdinovic, D., & Evans, R. J. (2024). A kernel test for causal
association via noise contrastive backdoor adjustment. *JMLR*, 25(160),
1-56.

## See also

Other causal association tests:
[`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md),
[`kernel_causal_test()`](https://max578.github.io/kernR/reference/kernel_causal_test.md),
[`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md)

## Examples

``` r
# \donttest{
set.seed(42)
n_clusters <- 10
n_per <- 20
n <- n_clusters * n_per
cluster_id <- rep(seq_len(n_clusters), each = n_per)
cluster_effect <- rnorm(n_clusters)[cluster_id]
x <- matrix(rnorm(n * 2), n, 2)

# Treatment varies within clusters
t_within <- rbinom(n, 1, plogis(0.3 * x[, 1]))
y <- t_within + cluster_effect + x[, 1] + rnorm(n)
hierarchical_test(y, t_within, x, cluster_id,
  n_permutations = 100, seed = 1
)
#> 
#>    Hierarchical bd-HSIC (within clusters) Test
#> 
#> Statistic: 0.00502224 
#> P-value:   0.0099 
#> N:         200 
#> Perms:     100 
#> Kernel X:  rbf (bw =     1)
#> Kernel Y:  rbf (bw = 1.769)
#> ESS:       185.3 
#> Tail k:    0.176 (threshold 0.7) 
#> Groups:    100 (propensity model checks passed) 
#> Clusters:  10 (treatment varies within clusters) 
#> 

# Treatment assigned to whole clusters
t_whole <- sample(rep(0:1, length.out = n_clusters))[cluster_id]
y <- 2 * t_whole + cluster_effect + rnorm(n)
hierarchical_test(y, t_whole, x, cluster_id,
  n_permutations = 100, seed = 1
)
#> 
#>    Hierarchical HSIC (whole clusters) Test
#> 
#> Statistic: 0.0189814 
#> P-value:   0.0099 
#> N:         200 
#> Perms:     100 
#> Kernel Y:  rbf (bw = 1.616)
#> Clusters:  10 (treatment assigned to whole clusters) 
#> Assumes:   no cluster-level confounding; covariates are not used 
#> Smallest p: 0.0079 (exact permutation p-value cannot be lower) 
#> 
# }
```
