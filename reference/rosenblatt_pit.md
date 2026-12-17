# Multivariate probability integral transform for a Gaussian-mixture forecast

Applies the Rosenblatt (1952) transform of a Gaussian-mixture predictive
distribution to each observed vector. When every observation is drawn
from its own predictive distribution, the transformed vectors are
independent and uniform on the unit cube.
[`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
tests that.

## Usage

``` r
rosenblatt_pit(observed, mixture, order = NULL)
```

## Arguments

- observed:

  Numeric `n x d` matrix of realised outcomes, one per row. A vector is
  read as `n` outcomes in one dimension.

- mixture:

  The predictive distribution. Either one list with elements `weights`
  (length `K`, summing to 1), `means` (`K x d` matrix) and `covs`
  (`d x d x K` array), shared by all rows, or an unnamed list of `n`
  such lists, one per row of `observed`.

- order:

  A permutation of `1:d` giving the order in which coordinates are
  conditioned on. `NULL` (the default) means `1:d`.

## Value

An `n x d` numeric matrix of transform values in \\\[0, 1\]\\. Column
`j` refers to column `j` of `observed` whatever `order` is. The
attribute `"order"` holds the order used.

## Details

With the default `order`, coordinate \\j\\ of the result is \\U_j = \hat
F(y_j \mid y_1, \dots, y\_{j-1})\\. For the mixture \\\sum_k \pi_k
N(\mu_k, \Sigma_k)\\ with Cholesky factors \\\Sigma_k = L_k L_k^\top\\
and \\z_k = L_k^{-1}(y - \mu_k)\\, \$\$U_j = \sum_k w\_{kj}\\
\Phi(z\_{kj}), \qquad w\_{kj} \propto \pi_k \prod\_{l \< j}
\phi(z\_{kl}) / L\_{k,ll}.\$\$ The weights \\w\_{kj}\\ sum to 1 over
\\k\\ and are the component probabilities given the earlier coordinates.

With another `order`, each coordinate is conditioned on those that come
before it in `order`. A correct forecast gives independent uniform
values in any order. For a wrong forecast, the power of a test on the
result depends on the order. Choose `order` before looking at the
outcomes.

## References

Rosenblatt, M. (1952). Remarks on a multivariate transformation. *The
Annals of Mathematical Statistics*, 23(3), 470-472.
[doi:10.1214/aoms/1177729394](https://doi.org/10.1214/aoms/1177729394)

## See also

[`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
to test the result, and
[`joint_coverage_test()`](https://max578.github.io/kernR/reference/joint_coverage_test.md)
for a forecast held as an ensemble of draws.

Other goodness-of-fit tests:
[`calibration_suite()`](https://max578.github.io/kernR/reference/calibration_suite.md),
[`concordance_test()`](https://max578.github.io/kernR/reference/concordance_test.md),
[`concordance_test_nystrom()`](https://max578.github.io/kernR/reference/concordance_test_nystrom.md),
[`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md),
[`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md),
[`gaussian_score()`](https://max578.github.io/kernR/reference/gaussian_score.md),
[`joint_coverage_test()`](https://max578.github.io/kernR/reference/joint_coverage_test.md),
[`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md),
[`ksd_test_nystrom()`](https://max578.github.io/kernR/reference/ksd_test_nystrom.md),
[`numeric_score()`](https://max578.github.io/kernR/reference/numeric_score.md)

## Author

Max Moldovan, <max.moldovan@adelaide.edu.au>

## Examples

``` r
set.seed(1)
n <- 200L
z <- stats::rbinom(n, 1L, 0.4)
e <- matrix(stats::rnorm(2L * n), n)
y <- cbind(e[, 1L], 0.6 * e[, 1L] + 0.8 * e[, 2L]) + 3 * z
r <- matrix(c(1, 0.6, 0.6, 1), 2L)
law <- list(weights = c(0.6, 0.4), means = rbind(c(0, 0), c(3, 3)),
            covs = array(c(r, r), c(2L, 2L, 2L)))

u <- rosenblatt_pit(y, law)
conditional_calibration_test(u, NULL, covariates = NULL, type = "pit",
                             n_boot = 200L, seed = 1L)
#> 
#>   Marginal calibration test (pit)
#> 
#> Statistic:  -0.001401, p = 0.7114 (wild bootstrap, 200 replicates)
#> N:          200
#> Dimension:  2
#> Verdict:    not_rejected
#> 

# The same margins with the wrong correlation
wrong <- law
wrong$covs[1L, 2L, ] <- wrong$covs[2L, 1L, ] <- -0.6
conditional_calibration_test(rosenblatt_pit(y, wrong), NULL,
                             covariates = NULL, type = "pit",
                             n_boot = 200L, seed = 1L)
#> 
#>   Marginal calibration test (pit)
#> 
#> Statistic:  0.01405, p = 0.0100 (wild bootstrap, 200 replicates)
#> N:          200
#> Dimension:  2
#> Verdict:    miscalibrated
#> 
```
