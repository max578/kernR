# Conditional calibration test for a predictive model

Tests whether a predictive model is calibrated at every covariate value,
not only on average. A predictive distribution \\\hat F(\cdot \mid x)\\
is conditionally calibrated when \\U = \hat F(Y \mid X)\\ is uniform on
\\(0, 1)\\ and independent of \\X\\. A probability \\\hat p(x)\\ for a
binary outcome is conditionally calibrated when \\E\[Y - \hat p(X) \mid
X\] = 0\\, which is strong calibration in Van Calster et al. (2016). One
statistic tests the whole hypothesis. For a multivariate outcome, pass
the matrix returned by
[`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md).

## Usage

``` r
conditional_calibration_test(
  x,
  observed,
  covariates,
  type = c("draws", "pit", "binary"),
  kernel_x = kernel_spec(),
  n_boot = 1000L,
  alpha = 0.05,
  seed = NULL,
  gradient = NULL,
  vcov = NULL
)
```

## Arguments

- x:

  The forecast. An `n x M` numeric matrix of predictive draws for
  `type = "draws"`, a numeric vector of length `n` or `n x d` matrix of
  transform values for `type = "pit"`, or a numeric vector of predicted
  probabilities for `type = "binary"`.

- observed:

  Numeric vector of the `n` realised outcomes, in {0, 1} for
  `type = "binary"`. Must be `NULL` for `type = "pit"`, where the
  outcome is already inside the transform values.

- covariates:

  Numeric matrix, data frame or vector with `n` rows: the covariates the
  forecast conditions on. Each column is standardised, and a constant
  column is an error. `NULL` tests calibration on average only.

- type:

  Character. `"draws"`, `"pit"` or `"binary"`. A matrix `x` with more
  than one column implies `"draws"`. A vector `x` needs `type` stated.

- kernel_x:

  A
  [`kernel_spec()`](https://max578.github.io/kernR/reference/kernel_spec.md)
  for the covariates. The default is a Gaussian kernel with the
  median-heuristic bandwidth on the standardised covariates.

- n_boot:

  Integer. Number of wild-bootstrap replicates for each of the
  conditional and the marginal null.

- alpha:

  Numeric in `(0, 1)`. Significance level for the verdict.

- seed:

  Integer or `NULL`. Random seed for the randomised transform and the
  bootstrap multipliers. With `type = "draws"` both use a random number
  stream derived from `seed`, separate from the one that
  `set.seed(seed)` starts, so `seed` may be the seed the data were made
  with. If you leave `seed` as `NULL` with `type = "draws"`, do not
  repeat the [`set.seed()`](https://rdrr.io/r/base/Random.html) call
  that made the data just before the test: the randomised transform
  would then use the random numbers that made the data, and a calibrated
  forecast can be rejected far too often.

- gradient:

  Numeric `n x p` matrix, or a vector for `p = 1`. Row `i` is the
  derivative, with respect to the `p` fitted parameters and at their
  estimates, of the PIT of test observation `i` with its outcome held
  fixed (`type = "pit"`), or of its predicted probability
  (`type = "binary"`). Columns follow the parameters in the order of
  `vcov`. The sign of the whole matrix does not change the result.
  `NULL` (the default) for no correction.

- vcov:

  Numeric `p x p` covariance matrix of the parameter estimates from the
  fit on the training rows, in the same parametrisation as the columns
  of `gradient`. `stats::vcov(fit)` suits a
  [`glm()`](https://rdrr.io/r/stats/glm.html) fit. For an
  [`lm()`](https://rdrr.io/r/stats/lm.html) fit it leaves out the
  residual standard deviation, which a normal PIT also depends on (see
  the examples). Pass both `gradient` and `vcov`, or neither. A zero
  matrix gives the uncorrected test.

## Value

An object of class
`c("conditional_calibration_test", "kernel_test_result")`, a list with:

- statistic, p_value:

  The conditional statistic \\S\\ and its wild-bootstrap p-value, or the
  marginal ones when `covariates` is `NULL`.

- null_distribution:

  The `n_boot` bootstrap replicates.

- marginal:

  List of `statistic`, `p_value` and `null_distribution` for the same
  statistic with \\k_X \equiv 1\\. `NULL` when `covariates` is `NULL`.

- estimation_corrected:

  `TRUE` when `gradient` and `vcov` were passed.

- verdict:

  `"miscalibrated"` when `p_value <= alpha`, `"not_rejected"` otherwise,
  and `"undetermined"` below the sample size at which the test's size
  was checked (100). An `"undetermined"` result also carries the
  `kernR_abstention` class.

- reject:

  Logical, `p_value <= alpha`, or `NA` when `verdict` is
  `"undetermined"`.

- pit:

  The transform values used (a matrix for a multivariate outcome), or
  for `type = "binary"` the residuals \\y - \hat p\\.

- type, n, n_permutations, alpha:

  Inputs and sizes. `n_permutations` holds `n_boot`.

- kernel_x, kernel_u:

  The kernels used. `kernel_x` is `NULL` when `covariates` is `NULL`,
  and `kernel_u` is `NULL` for `type = "binary"`.

- method, ess, weights, kernel_y, call:

  Fields shared with other `kernel_test_result` objects, such as the
  result of
  [`mmd_test()`](https://max578.github.io/kernR/reference/mmd_test.md).

## Details

For a continuous or count outcome the statistic is \$\$S =
\frac{1}{n(n-1)} \sum\_{i \ne j} k_X(x_i, x_j)\\ g(U_i, U_j),\$\$ where
\\k_X\\ is `kernel_x` on the covariates standardised by column and \\g\\
is a Gaussian kernel on \\\[0, 1\]\\ centred against the uniform law,
\\g(u, u') = k_U(u, u') - m(u) - m(u') + c\\ with \\m(u) = E\\k_U(u,
V)\\ and \\c = E\\k_U(V, V')\\ for independent uniform \\V, V'\\, both
in closed form. The bandwidth of \\k_U\\ is fixed at \\1 - 2^{-1/2}\\,
the median distance between two uniform draws. The population value of
\\S\\ is the squared maximum mean discrepancy, under the product kernel,
between the joint distribution of \\(U, X)\\ and the product of the
uniform distribution with the distribution of \\X\\. With a
characteristic `kernel_x`, such as the default, it is zero if and only
if \\U\\ is uniform given \\X\\. For a binary outcome \\g\\ is replaced
by \\(y_i - \hat p_i)(y_j - \hat p_j)\\.

Under the null \\S\\ is a degenerate U-statistic, and p-values come from
a Rademacher wild bootstrap. The result also holds the same statistic
with \\k_X \equiv 1\\ (`marginal`), which tests calibration on average.
A forecast can pass the marginal test and fail the conditional one. With
`covariates = NULL` only the marginal test is run, and it is returned as
`statistic` and `p_value`.

For a matrix of transform values with \\d\\ columns, \\k_U\\ is the
product of the Gaussian kernels over the columns, with the same
bandwidth for each, centred against the uniform distribution on the unit
cube. The marginal test then checks that the columns are uniform and
independent of each other.

There are three kinds of input:

- `"draws"`:

  An `n x M` matrix whose row `i` holds \\M\\ draws from \\\hat F(\cdot
  \mid x_i)\\. The function computes the randomised probability integral
  transform \\U_i = (L_i + W_i (E_i + 1)) / (M + 1)\\, with \\L_i\\
  draws below \\y_i\\, \\E_i\\ draws equal to it and \\W_i \sim\\
  Uniform(0, 1). It is exactly uniform under the null for any \\M\\,
  ties included (Czado, Gneiting & Held, 2009). Use this input for
  counts and other discrete outcomes.

- `"pit"`:

  Transform values already computed: a vector, or for a multivariate
  outcome the `n x d` matrix from
  [`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md).
  A matrix needs `type = "pit"` stated. Ties within a column inside
  \\(0, 1)\\ are an error. They point to a discrete outcome, which needs
  `"draws"`, or to rounded values. Ties at exactly 0 or 1 are allowed,
  because floating-point rounding can produce them.

- `"binary"`:

  A vector of predicted probabilities in \\(0, 1)\\, with `observed` in
  {0, 1}.

## Assumptions

The null hypothesis is that the fitted forecast, with its parameter
values held fixed, is calibrated at every covariate value (as in
Giacomini & White, 2006). A correctly specified model fitted on few rows
can fail it, because its estimates are off. With `gradient` and `vcov`
the null hypothesis is instead that the model is calibrated at its true
parameter values (West, 1996). The observations must be independent of
each other and of the data the forecast was fitted on. The bootstrap
does not allow for serial dependence. Do not test a forecast on its own
training rows. The test then rejects far less often than the nominal
level: a correctly specified forecast was never rejected at the 5% level
in 3000 simulated data sets.

Memory use grows as \\n^2\\ and is at least 2.4 GB at \\n = 10^4\\. For
a larger test set, use a random subsample.

## Size of the training set

Without `gradient` and `vcov`, fit the forecast on at least 30 times as
many rows as you test it on. The test then makes no correction for
estimated parameters. With less training data it also detects their
estimation error, and a rejection can mean either that the forecast is
miscalibrated or that it was fitted on too few rows.

The table gives the rejection rate at `alpha = 0.05` for correctly
specified forecasts in simulation, fitted and tested on separate rows.
Each row of the table pools 12 settings of 1000 data sets: two normal,
one Poisson and one logistic design, each at 100, 500 and 2000 test
rows. The forecasts had two to five fitted parameters.

|                            |              |                          |
|----------------------------|--------------|--------------------------|
| Training rows per test row | Rejected (%) | Monte Carlo 95% interval |
| 1                          | 17.1         | 16.4 to 17.8             |
| 3                          | 8.8          | 8.3 to 9.3               |
| 10                         | 6.2          | 5.8 to 6.6               |
| 30                         | 5.5          | 5.1 to 5.9               |
| 100                        | 5.3          | 4.9 to 5.7               |

At a ratio of 30 a small excess of about half a percentage point
remains. The highest rate in any one setting was 6.6%, which is not
unusual for the largest of 12 rates estimated from 1000 data sets each.
At a ratio of 100 the highest was 6.2%. The rate changed with the ratio
and showed no trend with the number of test rows. West (1996) shows that
the ratio has the same role for sample means computed from out-of-sample
forecasts. Flexible learners were not simulated and may need a larger
ratio.

Fitted Gaussian mixtures tested through
[`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md)
were simulated at 30 training rows per test row only. Correctly
specified mixtures of two components in two dimensions (11 parameters)
and three components in three dimensions (29 parameters) were rejected
at the 5% level in 4.4% to 6.1% of 1000 data sets, at 100, 500 and 2000
test rows. The fits started from the true parameter values, so the rates
do not cover a fit stuck in a poor local optimum.

## Correcting for estimated parameters

When the forecast comes from a parametric model fitted on other rows,
pass `gradient` and `vcov` to allow for the error in the fitted
parameters. Each bootstrap replicate then adds a normal draw of that
error, carried through the gradient to first order, to the bootstrap
distribution. Nothing is refitted, and a replicate costs about as much
as without the correction.

The fitted parameters must be approximately normal with covariance
`vcov`, and the forecast differentiable in them. Use a robust (sandwich)
covariance if the model may be misspecified. In simulation with the
designs of the table above, correctly specified forecasts were rejected
at the 5% level in 5.0%, 5.1% and 4.8% of data sets with 1, 3 and 10
training rows per test row, pooled over 12, 12 and 8 settings (a ratio
of 10 was not run at 2000 test rows). No single setting exceeded 6.6%.
With 500 test rows, the logistic forecast described under Power was
rejected in 36% of data sets when fitted on 3 times as many rows with
the correction, and in 59% when fitted on 100 times as many rows without
it. A larger training set still gives more power.

The correction covers `type = "pit"` with one column and
`type = "binary"`. For a count outcome, pass a randomised PIT
`F(y - 1) + w f(y)` and its gradient with the uniform draw `w` held
fixed, as in the Poisson design. For predictive draws, compute the PIT
and its gradient from the model and pass them with `type = "pit"`. The
correction was not simulated for flexible learners, whose fitted
parameters need not be approximately normal.

## Power

A small test set has little power. In simulation, a logistic forecast
that omits a quadratic term was rejected in 11%, 59% and 100% of 500
data sets at 100, 500 and 2000 test rows, when fitted on 100 times as
many rows as it was tested on. With a separate training set of the same
size as the test set the rates were 26%, 64% and 100%, part of which is
the over-rejection described above.

For a two-dimensional Gaussian mixture tested through
[`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md),
with known parameters, a forecast with the signs of the correlations
reversed was rejected in 99% of 500 data sets at 100 test rows. A
forecast with covariances 0.64 times the true ones was rejected in 25%,
98% and 100% at 100, 500 and 2000 test rows.

## Relation to other calibration tests

Econometric specification tests ask a closely related question, whether
a parametric model for the conditional distribution is correct, and
account for its estimated parameters (Andrews, 1997; Zheng, 2000;
Delgado & Stute, 2008). The test of Delgado & Stute also works with the
probability integral transform and the covariate. \\S\\ is a kernel
analogue of the Cramér-von Mises statistic of their empirical process,
before its correction for estimated parameters. It accepts several
covariates and needs only transform values or predictive draws.

Zhao et al. (2021) test the same hypothesis by estimating the
conditional distribution of the transform by regression, an approach
that Dey et al. (2022) extend to local diagnostics. The kernel
calibration error of Widmann et al. (2021) compares joint distributions
in the same way but conditions on the predicted distribution. The two
hypotheses coincide when distinct covariate values always yield distinct
predictions. For a binary outcome \\S\\ is the kernel conditional moment
statistic of Muandet et al. (2020) with the residual \\y - \hat p(x)\\.
Their p-values come from a multinomial bootstrap and those here from a
Rademacher wild bootstrap.

## References

Andrews, D. W. K. (1997). A conditional Kolmogorov test. *Econometrica*,
65(5), 1097-1128. [doi:10.2307/2171880](https://doi.org/10.2307/2171880)

Chwialkowski, K., Sejdinovic, D., & Gretton, A. (2014). A wild bootstrap
for degenerate kernel tests. arXiv:1408.5404.

Czado, C., Gneiting, T., & Held, L. (2009). Predictive model assessment
for count data. *Biometrics*, 65(4), 1254-1261.
[doi:10.1111/j.1541-0420.2009.01191.x](https://doi.org/10.1111/j.1541-0420.2009.01191.x)

Delgado, M. A., & Stute, W. (2008). Distribution-free specification
tests of conditional models. *Journal of Econometrics*, 143(1), 37-55.
[doi:10.1016/j.jeconom.2007.08.006](https://doi.org/10.1016/j.jeconom.2007.08.006)

Dey, B., Zhao, D., Andrews, B. H., Newman, J. A., Izbicki, R., & Lee, A.
B. (2022). Towards instance-wise calibration: Local amortized
diagnostics and reshaping of conditional densities. arXiv:2205.14568.

Giacomini, R., & White, H. (2006). Tests of conditional predictive
ability. *Econometrica*, 74(6), 1545-1578.
[doi:10.1111/j.1468-0262.2006.00718.x](https://doi.org/10.1111/j.1468-0262.2006.00718.x)

Muandet, K., Jitkrittum, W., & Kübler, J. (2020). Kernel conditional
moment test via maximum moment restriction. *Proceedings of the 36th
Conference on Uncertainty in Artificial Intelligence*, PMLR 124, 41-50.

Van Calster, B., Nieboer, D., Vergouwe, Y., De Cock, B., Pencina, M. J.,
& Steyerberg, E. W. (2016). A calibration hierarchy for risk models was
defined: from utopia to empirical data. *Journal of Clinical
Epidemiology*, 74, 167-176.
[doi:10.1016/j.jclinepi.2015.12.005](https://doi.org/10.1016/j.jclinepi.2015.12.005)

West, K. D. (1996). Asymptotic inference about predictive ability.
*Econometrica*, 64(5), 1067-1084.
[doi:10.2307/2171956](https://doi.org/10.2307/2171956)

Widmann, D., Lindsten, F., & Zachariah, D. (2021). Calibration tests
beyond classification. *International Conference on Learning
Representations*.

Zhao, D., Dalmasso, N., Izbicki, R., & Lee, A. B. (2021). Diagnostics
for conditional density models and Bayesian inference algorithms.
*Proceedings of the 37th Conference on Uncertainty in Artificial
Intelligence*, PMLR 161, 1830-1840.

Zheng, J. X. (2000). A consistent test of conditional parametric
distributions. *Econometric Theory*, 16(5), 667-691.
[doi:10.1017/S026646660016503X](https://doi.org/10.1017/S026646660016503X)

## See also

[`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md)
for a multivariate outcome with a Gaussian-mixture forecast,
[`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md)
and
[`joint_coverage_test()`](https://max578.github.io/kernR/reference/joint_coverage_test.md)
for an ensemble shared by all observations, and
[`calibration_suite()`](https://max578.github.io/kernR/reference/calibration_suite.md)
for slope and intercept of a point prediction.

Other goodness-of-fit tests:
[`calibration_suite()`](https://max578.github.io/kernR/reference/calibration_suite.md),
[`concordance_test()`](https://max578.github.io/kernR/reference/concordance_test.md),
[`concordance_test_nystrom()`](https://max578.github.io/kernR/reference/concordance_test_nystrom.md),
[`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md),
[`gaussian_score()`](https://max578.github.io/kernR/reference/gaussian_score.md),
[`joint_coverage_test()`](https://max578.github.io/kernR/reference/joint_coverage_test.md),
[`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md),
[`ksd_test_nystrom()`](https://max578.github.io/kernR/reference/ksd_test_nystrom.md),
[`numeric_score()`](https://max578.github.io/kernR/reference/numeric_score.md),
[`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md)

## Author

Max Moldovan, <max.moldovan@adelaide.edu.au>

## Examples

``` r
set.seed(1)
n <- 300L
x1 <- stats::rnorm(n)
y <- stats::rnorm(n, mean = x1, sd = exp(x1 / 2))

# A forecast that is right at every x
u_good <- stats::pnorm(y, mean = x1, sd = exp(x1 / 2))
conditional_calibration_test(u_good, NULL, x1, type = "pit",
                             n_boot = 200L, seed = 1L)
#> 
#>   Conditional calibration test (pit)
#> 
#> Statistic:  -0.0008977, p = 0.8706 (wild bootstrap, 200 replicates)
#> Marginal:   -0.001168, p = 0.8507 (same statistic, covariates ignored)
#> N:          300
#> Kernel X:   rbf (bw = 0.9484, standardised covariates)
#> Verdict:    not_rejected
#> 

# Right on average, wrong at each x: constant spread
u_flat <- stats::pnorm(y, mean = x1, sd = stats::sd(y - x1))
res <- conditional_calibration_test(u_flat, NULL, x1, type = "pit",
                                    n_boot = 200L, seed = 1L)
res
#> 
#>   Conditional calibration test (pit)
#> 
#> Statistic:  0.00852, p = 0.0050 (wild bootstrap, 200 replicates)
#> Marginal:   0.005911, p = 0.0050 (same statistic, covariates ignored)
#> N:          300
#> Kernel X:   rbf (bw = 0.9484, standardised covariates)
#> Verdict:    miscalibrated
#> 
res$marginal$p_value
#> [1] 0.004975124

# Binary outcome
p <- stats::plogis(x1)
yb <- stats::rbinom(n, 1L, stats::plogis(x1 + 0.8 * x1^2))
conditional_calibration_test(p, yb, x1, type = "binary",
                             n_boot = 200L, seed = 1L)
#> 
#>   Conditional calibration test (binary)
#> 
#> Statistic:  0.001947, p = 0.0547 (wild bootstrap, 200 replicates)
#> Marginal:   0.004657, p = 0.0050 (same statistic, covariates ignored)
#> N:          300
#> Kernel X:   rbf (bw = 0.9484, standardised covariates)
#> Verdict:    not_rejected
#> 

# A logistic model fitted on 300 other rows, corrected for its estimation
x_train <- stats::rnorm(n)
y_train <- stats::rbinom(n, 1L, stats::plogis(x_train))
fit <- stats::glm(y_train ~ x_train, family = stats::binomial())
p_fit <- stats::plogis(stats::coef(fit)[[1L]] + stats::coef(fit)[[2L]] * x1)
y_test <- stats::rbinom(n, 1L, stats::plogis(x1))
# d p / d (intercept, slope), one row per test row, columns as in vcov(fit)
conditional_calibration_test(p_fit, y_test, x1, type = "binary",
                             n_boot = 200L, seed = 1L,
                             gradient = p_fit * (1 - p_fit) * cbind(1, x1),
                             vcov = stats::vcov(fit))
#> 
#>   Conditional calibration test (binary)
#> 
#> Statistic:  -0.0004068, p = 0.8607 (wild bootstrap, 200 replicates)
#> Null:       corrected for estimated parameters (gradient, vcov)
#> Marginal:   -0.000363, p = 0.6617 (same statistic, covariates ignored)
#> N:          300
#> Kernel X:   rbf (bw = 0.9484, standardised covariates)
#> Verdict:    not_rejected
#> 

# A normal linear model: the PIT also depends on the standard deviation
y_train_n <- stats::rnorm(n, mean = x_train)
fit_n <- stats::lm(y_train_n ~ x_train)
sigma <- sqrt(mean(stats::residuals(fit_n)^2))
y_test_n <- stats::rnorm(n, mean = x1)
z <- (y_test_n - stats::coef(fit_n)[[1L]] - stats::coef(fit_n)[[2L]] * x1) /
  sigma
# d PIT / d (intercept, slope, log sigma); var(log sigma) is about 1 / (2 m)
grad_n <- -stats::dnorm(z) * cbind(1 / sigma, x1 / sigma, z)
vcov_n <- matrix(0, 3L, 3L)
vcov_n[1:2, 1:2] <- stats::vcov(fit_n)
vcov_n[3L, 3L] <- 1 / (2 * n)
conditional_calibration_test(stats::pnorm(z), NULL, x1, type = "pit",
                             n_boot = 200L, seed = 1L,
                             gradient = grad_n, vcov = vcov_n)
#> 
#>   Conditional calibration test (pit)
#> 
#> Statistic:  0.0006882, p = 0.3483 (wild bootstrap, 200 replicates)
#> Null:       corrected for estimated parameters (gradient, vcov)
#> Marginal:   0.0007541, p = 0.3632 (same statistic, covariates ignored)
#> N:          300
#> Kernel X:   rbf (bw = 0.9484, standardised covariates)
#> Verdict:    not_rejected
#> 
```
