# Package index

## Kernel primitives

Kernel specifications, Gram matrices, bandwidth selection, and the
weighted HSIC statistic.

- [`kernel_spec()`](https://max578.github.io/kernR/reference/kernel_spec.md)
  : Create a Kernel Specification
- [`kernel_matrix()`](https://max578.github.io/kernR/reference/kernel_matrix.md)
  : Compute a Kernel Matrix
- [`select_bandwidth()`](https://max578.github.io/kernR/reference/select_bandwidth.md)
  : Select Kernel Bandwidth
- [`resolve_bandwidth()`](https://max578.github.io/kernR/reference/resolve_bandwidth.md)
  : Resolve Kernel Bandwidth
- [`weighted_hsic_stat()`](https://max578.github.io/kernR/reference/weighted_hsic_stat.md)
  : Weighted HSIC Statistic

## Independence and two-sample tests

HSIC independence test and MMD two-sample test, with low-rank
acceleration.

- [`hsic_test()`](https://max578.github.io/kernR/reference/hsic_test.md)
  : HSIC Independence Test
- [`mmd_test()`](https://max578.github.io/kernR/reference/mmd_test.md) :
  MMD Two-Sample Test
- [`hsic_test_nystrom()`](https://max578.github.io/kernR/reference/hsic_test_nystrom.md)
  : HSIC Independence Test via Low-Rank Factorisation
- [`plot(`*`<kernel_test_result>`*`)`](https://max578.github.io/kernR/reference/plot.kernel_test_result.md)
  : Plot a Kernel Test Result

## Goodness-of-fit, concordance, and calibration

One-sample kernel Stein discrepancy, a k-sample concordance test over
ensembles, and a graded coverage / calibration diagnostic, with low-rank
acceleration.

- [`ksd_test()`](https://max578.github.io/kernR/reference/ksd_test.md) :
  Kernel Stein Discrepancy Goodness-of-Fit Test
- [`ksd_test_nystrom()`](https://max578.github.io/kernR/reference/ksd_test_nystrom.md)
  : Accelerated Kernel Stein Discrepancy Goodness-of-Fit Test (Nystrom)
- [`concordance_test()`](https://max578.github.io/kernR/reference/concordance_test.md)
  : Kernel k-sample Concordance Test
- [`concordance_test_nystrom()`](https://max578.github.io/kernR/reference/concordance_test_nystrom.md)
  : Accelerated Kernel k-sample Concordance Test (Nystrom / RFF)
- [`coverage_test()`](https://max578.github.io/kernR/reference/coverage_test.md)
  : Coverage / Calibration Diagnostic for a Predictive Ensemble
- [`joint_coverage_test()`](https://max578.github.io/kernR/reference/joint_coverage_test.md)
  : Joint (Multivariate) Calibration Diagnostic for a Predictive
  Ensemble
- [`conditional_calibration_test()`](https://max578.github.io/kernR/reference/conditional_calibration_test.md)
  : Conditional calibration test for a predictive model
- [`rosenblatt_pit()`](https://max578.github.io/kernR/reference/rosenblatt_pit.md)
  : Multivariate probability integral transform for a Gaussian-mixture
  forecast
- [`calibration_suite()`](https://max578.github.io/kernR/reference/calibration_suite.md)
  : Calibration suite for a continuous prediction
- [`gaussian_score()`](https://max578.github.io/kernR/reference/gaussian_score.md)
  : Score function for a multivariate normal target
- [`numeric_score()`](https://max578.github.io/kernR/reference/numeric_score.md)
  : Finite-difference score from a log-density

## Causal association (bd-HSIC)

Backdoor-adjusted HSIC for testing causal association after confounder
adjustment, and the conditional HSIC test of no effect given the
confounders.

- [`bd_hsic_test()`](https://max578.github.io/kernR/reference/bd_hsic_test.md)
  : Backdoor-HSIC Test for Causal Association
- [`conditional_hsic_test()`](https://max578.github.io/kernR/reference/conditional_hsic_test.md)
  : Conditional HSIC Test of No Effect Given Confounders

## Mechanism-consistency test

Mechanism-consistency testing against a calibrated process model, with
grounding labelled per the Independent Oracle Principle.

- [`mechanism_consistency_test()`](https://max578.github.io/kernR/reference/mechanism_consistency_test.md)
  : Mechanism-consistency test

## Assimilative causal inference (ACI)

The relative-entropy causal metric and the threshold-free causal
influence range; consumed by kalmix.

- [`relative_entropy()`](https://max578.github.io/kernR/reference/relative_entropy.md)
  : Relative Entropy Between Two Gaussians (the ACI causal metric)
- [`relative_entropy_ensemble()`](https://max578.github.io/kernR/reference/relative_entropy_ensemble.md)
  : Relative Entropy Between Two Sample Ensembles (Gaussian
  approximation)
- [`cir_objective()`](https://max578.github.io/kernR/reference/cir_objective.md)
  : Objective Causal Influence Range (threshold-free)

## Distributional treatment effects

Doubly robust kernel tests for distributional treatment effects,
including a PESTO-scenario convenience.

- [`dr_date_test()`](https://max578.github.io/kernR/reference/dr_date_test.md)
  : Doubly Robust Distributional Average Treatment Effect Test (DR-DATE)
- [`dr_dett_test()`](https://max578.github.io/kernR/reference/dr_dett_test.md)
  : Doubly Robust Distributional Effect on the Treated Test (DR-DETT)
- [`dr_date_scenario()`](https://max578.github.io/kernR/reference/dr_date_scenario.md)
  : DR-DATE for Two PESTO Ensemble Scenarios
- [`kernel_causal_test()`](https://max578.github.io/kernR/reference/kernel_causal_test.md)
  : Unified Kernel Causal Test

## Hierarchical and clustered designs

Tests for clustered data (farms, hospitals, schools), with treatment
assigned within clusters or to whole clusters.

- [`hierarchical_test()`](https://max578.github.io/kernR/reference/hierarchical_test.md)
  : Hierarchical Kernel Causal Test

## Sensitivity and identifiability

First- and total-order kernel sensitivity; pre-IES identifiability
screening.

- [`hsic_identifiability()`](https://max578.github.io/kernR/reference/hsic_identifiability.md)
  : HSIC-Based Identifiability Diagnostic
- [`hsic_sensitivity()`](https://max578.github.io/kernR/reference/hsic_sensitivity.md)
  : HSIC-Based Distributional Sensitivity Index
- [`plot(`*`<hsic_identifiability>`*`)`](https://max578.github.io/kernR/reference/plot.hsic_identifiability.md)
  : Plot an HSIC Identifiability Scan
- [`plot(`*`<hsic_sensitivity>`*`)`](https://max578.github.io/kernR/reference/plot.hsic_sensitivity.md)
  : Plot HSIC-Sensitivity Indices

## Density-ratio and propensity

Plug-in density-ratio estimation with four backends; propensity-score
diagnostics.

- [`fit_density_ratio()`](https://max578.github.io/kernR/reference/fit_density_ratio.md)
  : Fit a Density-Ratio Model
- [`predict_density_ratio()`](https://max578.github.io/kernR/reference/predict_density_ratio.md)
  : Predict from a Fitted Density-Ratio Model
- [`estimate_density_ratio()`](https://max578.github.io/kernR/reference/estimate_density_ratio.md)
  : Estimate Density Ratios (backwards-compatible wrapper)
- [`estimate_propensity()`](https://max578.github.io/kernR/reference/estimate_propensity.md)
  : Estimate Propensity Scores
- [`assess_overlap()`](https://max578.github.io/kernR/reference/assess_overlap.md)
  : Assess Propensity Score Overlap
- [`plot_weights()`](https://max578.github.io/kernR/reference/plot_weights.md)
  : Plot Weight Diagnostics
- [`effective_sample_size()`](https://max578.github.io/kernR/reference/effective_sample_size.md)
  : Compute Effective Sample Size

## Low-rank acceleration

Nyström and Random Fourier Feature factorisations for large-n kernels.

- [`nystrom_factor()`](https://max578.github.io/kernR/reference/nystrom_factor.md)
  : Nystrom Low-Rank Kernel Factorisation
- [`rff_features()`](https://max578.github.io/kernR/reference/rff_features.md)
  : Random Fourier Features for the RBF Kernel

## Kernel downscaling and distribution regression

Conditional mean embedding, distribution regression, and aggregate
downscaling.

- [`kernel_downscale()`](https://max578.github.io/kernR/reference/kernel_downscale.md)
  : Kernel-Based Statistical Downscaling
- [`fit_cme()`](https://max578.github.io/kernR/reference/fit_cme.md) :
  Estimate Conditional Mean Embedding via Kernel Ridge Regression
- [`dist_regression()`](https://max578.github.io/kernR/reference/dist_regression.md)
  : Kernel Distribution Regression
- [`aggregate_downscale()`](https://max578.github.io/kernR/reference/aggregate_downscale.md)
  : Aggregate-Likelihood Downscaling
- [`posterior_sample_aggregate()`](https://max578.github.io/kernR/reference/posterior_sample_aggregate.md)
  : Sample from the posterior of an aggregate-downscale fit
- [`predict(`*`<cme_fit>`*`)`](https://max578.github.io/kernR/reference/predict.cme_fit.md)
  : Predict Conditional Mean Embedding Weights at New Points
- [`print(`*`<cme_fit>`*`)`](https://max578.github.io/kernR/reference/print.cme_fit.md)
  : Print a Conditional Mean Embedding Fit
- [`predict(`*`<dist_regression>`*`)`](https://max578.github.io/kernR/reference/predict.dist_regression.md)
  : Predict from a Fitted Distribution Regression Model

## Posterior-predictive check

MMD-based posterior-predictive check; consumes the PESTO cross-package
contract.

- [`mmd_ppc()`](https://max578.github.io/kernR/reference/mmd_ppc.md) :
  MMD Posterior-Predictive Check
- [`pesto_ensemble()`](https://max578.github.io/kernR/reference/pesto_ensemble.md)
  : PESTO Ensemble Manifest (Constructor)

## Orchestra manifest contract

Emitting a kernR verdict as the federation’s shared, integrity-hashed
manifest, and verifying one.

- [`as_orchestra_manifest()`](https://max578.github.io/kernR/reference/as_orchestra_manifest.md)
  : Emit a kernR verdict as an orchestra manifest
- [`orchestra_manifest`](https://max578.github.io/kernR/reference/orchestra_manifest.md)
  : The orchestra ensemble-manifest contract (kernR-side implementation)
- [`verify_manifest()`](https://max578.github.io/kernR/reference/verify_manifest.md)
  : Verify an orchestra manifest's payload integrity

## Tidiers

broom-style one-row-per-term summaries of kernR verdict objects.

- [`tidy(`*`<kernel_test_result>`*`)`](https://max578.github.io/kernR/reference/tidy.kernel_test_result.md)
  : Tidy a kernR Test Result Into a One-Row-Per-Term Data Frame
- [`tidy(`*`<mechanism_consistency_result>`*`)`](https://max578.github.io/kernR/reference/tidy.mechanism_consistency_result.md)
  : Tidy a Mechanism-Consistency Result

## Design

Latin-hypercube design helper.

- [`lhs_design()`](https://max578.github.io/kernR/reference/lhs_design.md)
  : Latin-Hypercube Design Over Bounded Parameters

## Typed declines

The classed abstention kernR returns instead of a verdict when the
effective sample size is below the floor.

- [`is_kernR_abstention()`](https://max578.github.io/kernR/reference/is_kernR_abstention.md)
  : Did a kernR result decline to stand behind its own verdict?
