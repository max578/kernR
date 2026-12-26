# DR-DATE for APSIM scenarios -- Year-1 §B2 of the UQ ag-stack roadmap.
# Wraps the existing dr_date_test() (Fawkes-Hu-Evans-Sejdinovic 2024) for
# the two-scenario interpretation: baseline vs intervention APSIM
# ensembles encoded as PESTO 0.3.0 pesto_ensemble_manifest objects.

#' DR-DATE for Two PESTO Ensemble Scenarios
#'
#' Tests whether the *distribution* of simulated outputs differs between
#' two APSIM (or other) scenario ensembles -- e.g. baseline management vs
#' an intervention such as stubble retention -- by running the doubly
#' robust DR-DATE statistic of Fawkes, Hu, Evans & Sejdinovic (2024)
#' over the pooled ensembles.
#'
#' This is a thin scenario-facing wrapper around [dr_date_test()]:
#' parameters are treated as covariates (so the test adjusts for any
#' systematic difference in the parameter posteriors that came from the
#' two PESTO runs), outputs are the outcome, and the scenario label is
#' the binary treatment. Sensitive to distributional differences
#' (variance, shape, tails), not just mean shifts.
#'
#' The PESTO 0.3.0 [`PESTO::pesto_ensemble_manifest`] S7 contract is the
#' supported input shape; the per-realisation file-I/O for ingestion is
#' handled by `PESTO::read_manifest()` upstream of this call.
#'
#' @param baseline A `pesto_ensemble_manifest` (S7) -- the reference
#'   scenario.
#' @param intervention A `pesto_ensemble_manifest` (S7) -- the
#'   alternative scenario. Must share `pesto_version` (major.minor) and,
#'   when both manifests record them, the APSIM major version and the
#'   `obs_schema` unit/quantity for each shared output, plus parameter and
#'   observation schemas with `baseline`. A mismatch on any of these is
#'   refused rather than silently compared (Independent Oracle Principle).
#' @param output Optional character vector of observation column names
#'   to test against. Defaults to all numeric output columns shared by
#'   the two manifests (the `real_name` column is excluded). Pass a
#'   subset to focus the test on specific outputs (e.g. end-of-season
#'   yield only).
#' @param propensity_model Forwarded to [dr_date_test()]. `"logistic"` is the
#'   only value. With two ensembles of the same size and the same parameter
#'   distribution, the fitted chance of the intervention is near 0.5 and the
#'   model absorbs the sampling imbalance.
#' @param outcome_model Forwarded to [dr_date_test()]. Default `"krr"`.
#' @param n_permutations Forwarded to [dr_date_test()]. Default 500.
#' @param n_bins Forwarded to [dr_date_test()]. Default 40.
#' @param regularisation Forwarded to [dr_date_test()]. Default `"cv"`.
#' @param alpha Numeric. Level of the verdict: `reject` is `TRUE` when `p_value`
#'   is at most `alpha`, and `NA` when the test gives no verdict. Default 0.05.
#' @param seed Integer or `NULL`. Random seed.
#' @param verbose Logical. Default `FALSE`.
#' @param strict_fidelity Logical. If `FALSE` (default) a mismatch in the
#'   two manifests' multi-fidelity provenance raises a `warning`; if `TRUE`
#'   it raises an error. See the *Fidelity provenance* section.
#' @param ... Reserved.
#'
#' @return An object of class
#'   `c("dr_date_scenario", "kernel_test_result")` with the standard
#'   `kernel_test_result` fields plus:
#'   \describe{
#'     \item{baseline_run_id}{Run id from the baseline manifest.}
#'     \item{intervention_run_id}{Run id from the intervention manifest.}
#'     \item{n_baseline}{Realisations in baseline ensemble.}
#'     \item{n_intervention}{Realisations in intervention ensemble.}
#'     \item{outputs_tested}{Character vector of output columns used.}
#'     \item{pesto_versions}{Named character -- baseline / intervention.}
#'     \item{fidelity}{List with `baseline` / `intervention` fidelity
#'       provenance from the PESTO manifests (a
#'       `list(type, schedule, final_level, n_levels, costs)` for a
#'       multi-fidelity run, or `NULL` for a single-fidelity run).}
#'   }
#'
#' @section No verdict:
#' The parameters are the confounders of [dr_date_test()], so its rules apply.
#' `p_value` and `reject` are `NA`, with a warning, when the two ensembles hold
#' very different parameters, or when there are too few realisations for the
#' number of parameters: 10 parameters need 99 realisations in all, 15 need 204.
#' See the sections *Strong confounding* and *Propensity model* there.
#'
#' @section Fidelity provenance:
#' A PESTO multi-fidelity run records, in the manifest `fidelity` slot,
#' which fidelity levels produced the ensemble. Comparing a baseline and
#' an intervention that were calibrated at different fidelities risks
#' confounding the distributional contrast with fidelity bias. This
#' wrapper therefore surfaces a provenance mismatch -- one scenario
#' single-fidelity and the other multi-fidelity, or two multi-fidelity
#' runs with different stack shapes / final levels -- as a `warning`
#' (default) or, with `strict_fidelity = TRUE`, a hard error. Matched or
#' both-single-fidelity provenance passes silently. The check is
#' forward-compatible: manifests from PESTO versions that do not populate
#' the slot read as `NULL` and pass.
#'
#' @references
#' Fawkes, J., Hu, R., Evans, R. J., & Sejdinovic, D. (2024). Doubly
#' robust kernel statistics for testing distributional treatment effects.
#' *Transactions on Machine Learning Research*.
#'
#' @seealso [dr_date_test()] for the underlying observational-causal
#'   test; [`PESTO::pesto_ensemble_manifest`] for the input contract;
#'   [`PESTO::pesto_ies_callback()`] for producing the ensembles upstream.
#'
#' @examples
#' \donttest{
#' # Requires PESTO (>= 0.4.1) -- wired through Imports.
#' library(PESTO)
#' npar <- 2L; nobs <- 4L; nreal <- 60L
#' G  <- matrix(stats::rnorm(nobs * npar), nobs, npar)
#' y0 <- as.numeric(G %*% c(1.0, -0.5)) + stats::rnorm(nobs, sd = 0.05)
#' y1 <- y0 + c(0.6, 0.6, 0.6, 0.6)   # intervention shifts outputs
#' names(y0) <- names(y1) <- paste0("o", seq_len(nobs))
#'
#' prior <- matrix(stats::rnorm(nreal * npar), nreal, npar,
#'                 dimnames = list(NULL, c("p1", "p2")))
#' fit0 <- pesto_ies_callback(function(t) t %*% t(G), prior, y0, 0.05,
#'                            noptmax = 3, verbose = FALSE)
#' fit1 <- pesto_ies_callback(function(t) t %*% t(G), prior, y1, 0.05,
#'                            noptmax = 3, verbose = FALSE)
#' m_base <- as_manifest(fit0, run_id = "baseline")
#' m_intv <- as_manifest(fit1, run_id = "intervention")
#' res <- dr_date_scenario(m_base, m_intv,
#'                          n_permutations = 200L, seed = 1L)
#' print(res)
#' }
#' @family distributional treatment effects
#' @export
dr_date_scenario <- function(baseline, intervention,
                              output            = NULL,
                              propensity_model  = "logistic",
                              outcome_model     = c("krr", "zero"),
                              n_permutations    = 500L,
                              n_bins            = 40L,
                              regularisation    = "cv",
                              alpha             = 0.05,
                              seed              = NULL,
                              verbose           = FALSE,
                              strict_fidelity   = FALSE,
                              ...) {

  cl <- match.call()
  .check_propensity_model(propensity_model, "dr_date_scenario")
  outcome_model    <- match.arg(outcome_model)

  .validate_manifest_pair(baseline, intervention)
  .validate_fidelity_pair(baseline, intervention, strict = strict_fidelity)

  params_b  <- as.data.frame(baseline@params)
  params_i  <- as.data.frame(intervention@params)
  outputs_b <- as.data.frame(baseline@outputs)
  outputs_i <- as.data.frame(intervention@outputs)

  par_cols   <- setdiff(names(params_b),  "real_name")
  out_cols   <- setdiff(names(outputs_b), "real_name")

  if (is.null(output)) {
    output <- out_cols
  } else {
    output <- as.character(output)
    missing_out <- setdiff(output, out_cols)
    if (length(missing_out)) {
      stop("`output` columns not found in manifest outputs: ",
           paste(missing_out, collapse = ", "), call. = FALSE)
    }
  }

  covariates <- rbind(
    as.matrix(params_b[,  par_cols, drop = FALSE]),
    as.matrix(params_i[,  par_cols, drop = FALSE])
  )
  y <- rbind(
    as.matrix(outputs_b[, output, drop = FALSE]),
    as.matrix(outputs_i[, output, drop = FALSE])
  )
  treatment <- c(rep(0L, nrow(params_b)), rep(1L, nrow(params_i)))

  res <- dr_date_test(
    y                = y,
    treatment        = treatment,
    covariates       = covariates,
    propensity_model = propensity_model,
    outcome_model    = outcome_model,
    n_permutations   = n_permutations,
    n_bins           = n_bins,
    regularisation   = regularisation,
    alpha            = alpha,
    seed             = seed,
    verbose          = verbose
  )

  res$method              <- "DR-DATE (scenario)"
  res$baseline_run_id     <- baseline@run_id
  res$intervention_run_id <- intervention@run_id
  res$n_baseline          <- nrow(params_b)
  res$n_intervention      <- nrow(params_i)
  res$outputs_tested      <- output
  res$pesto_versions      <- c(baseline     = baseline@pesto_version,
                               intervention = intervention@pesto_version)
  res$fidelity            <- list(baseline     = baseline@fidelity,
                                  intervention = intervention@fidelity)
  res$alpha               <- alpha
  res$reject              <- res$p_value <= alpha
  res$call                <- cl
  class(res) <- c("dr_date_scenario", class(res))
  res
}

# Validate that the two manifests can be compared. Hard-stop on
# schema mismatch -- silent comparison of incompatible scenarios would
# be a worse error mode than a noisy failure here.
.validate_manifest_pair <- function(baseline, intervention) {
  if (!.is_pesto_manifest(baseline)) {
    stop("`baseline` must be a PESTO::pesto_ensemble_manifest (S7) ",
         "object. Got: ", paste(class(baseline), collapse = "/"),
         call. = FALSE)
  }
  if (!.is_pesto_manifest(intervention)) {
    stop("`intervention` must be a PESTO::pesto_ensemble_manifest (S7) ",
         "object. Got: ", paste(class(intervention), collapse = "/"),
         call. = FALSE)
  }

  par_b <- setdiff(names(baseline@params),     "real_name")
  par_i <- setdiff(names(intervention@params), "real_name")
  if (!identical(par_b, par_i)) {
    stop("Manifest parameter schemas differ. Baseline: [",
         paste(par_b, collapse = ", "),
         "]; intervention: [", paste(par_i, collapse = ", "), "].",
         call. = FALSE)
  }

  out_b <- setdiff(names(baseline@outputs),     "real_name")
  out_i <- setdiff(names(intervention@outputs), "real_name")
  if (!identical(out_b, out_i)) {
    stop("Manifest observation schemas differ. Baseline outputs: [",
         paste(out_b, collapse = ", "),
         "]; intervention outputs: [",
         paste(out_i, collapse = ", "), "].",
         call. = FALSE)
  }

  vb <- baseline@pesto_version
  vi <- intervention@pesto_version
  if (.major_minor(vb) != .major_minor(vi)) {
    stop("Manifests come from incompatible PESTO versions: baseline=",
         vb, "; intervention=", vi,
         ". Compare only within the same major.minor.", call. = FALSE)
  }

  # APSIM major-version refusal (FX-3). A different APSIM major behind an
  # otherwise-identical manifest schema is a silent coefficient-drift hazard
  # (2024 vs 2026 coefficients, identical column names), so we refuse the way
  # we do on `pesto_version`. NA on either side (a non-APSIM forward model)
  # skips the check.
  ab <- baseline@apsim_version
  ai <- intervention@apsim_version
  if (!is.na(ab) && !is.na(ai) && .apsim_major(ab) != .apsim_major(ai)) {
    stop("Manifests were built against incompatible APSIM majors: baseline=",
         ab, "; intervention=", ai,
         ". A different APSIM major can change coefficients behind an ",
         "identical manifest schema; refusing to compare.", call. = FALSE)
  }

  # obs_schema correspondence (FX-2 enforcement at the V1 consumer). When BOTH
  # manifests carry a grounded semantic descriptor, the shared output columns
  # must agree on unit + quantity -- this is what turns a wrong-but-agreed
  # convention from all-green into a hard refusal. Opt-in-by-presence: a
  # pre-1.1.0 manifest with no obs_schema skips gracefully.
  .assert_obs_schema_units(baseline, intervention)

  invisible(NULL)
}

# Leading numeric version component, e.g. "2026" from "2026.5.8046.0".
.apsim_major <- function(v) {
  sub("^[^0-9]*([0-9]+).*$", "\\1", as.character(v))
}

# Read an obs_schema slot off a manifest, tolerating a pre-1.1.0 object that
# lacks the property entirely (matching kernR's existing `@`-access pattern, so
# no new S7 namespace dependency is introduced).
.manifest_obs_schema <- function(m) {
  tryCatch(m@obs_schema, error = function(e) NULL)
}

# Refuse if two manifests' shared output columns disagree on unit or quantity.
# Mirrors the orchestra contract's .assert_obs_schema_correspondence(); kept as
# a kernR-internal copy because the sourced contract layer is not a package
# dependency (the provenance vocabulary mandates identical semantics, which
# this preserves). No-op unless both sides carry an obs_schema.
.assert_obs_schema_units <- function(baseline, intervention) {
  ob <- .manifest_obs_schema(baseline)
  oi <- .manifest_obs_schema(intervention)
  if (is.null(ob) || is.null(oi)) return(invisible(NULL))
  ab <- ob$outputs; ai <- oi$outputs
  if (is.null(ab) || is.null(ai)) return(invisible(NULL))
  shared <- intersect(as.character(ab$name), as.character(ai$name))
  for (col in shared) {
    rb <- ab[ab$name == col, , drop = FALSE]
    ri <- ai[ai$name == col, , drop = FALSE]
    for (field in c("quantity", "unit")) {
      vb <- as.character(rb[[field]]); vi <- as.character(ri[[field]])
      if (!identical(vb, vi)) {
        stop(sprintf(paste0("Manifest obs_schema disagrees on output '%s' %s ",
                            "('%s' vs '%s'); refusing to compare ",
                            "incommensurable quantities."),
                     col, field, vb, vi), call. = FALSE)
      }
    }
  }
  invisible(NULL)
}

# Soft compatibility check on the two manifests' fidelity provenance.
# A PESTO multi-fidelity run records list(type, schedule, final_level,
# n_levels, costs) in the manifest `fidelity` slot; a single-fidelity run
# leaves it NULL. The final ensemble is always refreshed at the run's top
# fidelity, so a provenance MISMATCH (one single vs one multi, or differing
# stack shape / final level) does not prove the two ensembles sit at
# different physical fidelities -- but it is a confound risk worth
# surfacing rather than swallowing. Hence a warning by default, escalated
# to a hard stop under `strict = TRUE`. Matched (or both-NULL) provenance
# passes silently.
.validate_fidelity_pair <- function(baseline, intervention,
                                    strict = FALSE) {
  msg <- .fidelity_mismatch_message(baseline@fidelity,
                                    intervention@fidelity)
  if (is.null(msg)) return(invisible(NULL))
  if (isTRUE(strict)) {
    stop(msg, call. = FALSE)
  } else {
    warning(msg, call. = FALSE)
  }
  invisible(NULL)
}

# Returns a human-readable mismatch message, or NULL when the two
# fidelity records are compatible (both single-fidelity, or both
# multi-fidelity with the same stack shape and final level).
.fidelity_mismatch_message <- function(fb, fi) {
  if (is.null(fb) && is.null(fi)) return(NULL)

  if (is.null(fb) != is.null(fi)) {
    multi <- if (is.null(fb)) fi else fb
    side  <- if (is.null(fb)) "intervention" else "baseline"
    return(sprintf(
      paste0(
        "Fidelity provenance differs: one scenario is single-fidelity ",
        "and the other (%s) is multi-fidelity (final level %d of %d). ",
        "Confirm both ensembles were produced at the same model ",
        "fidelity before trusting the contrast, or pass ",
        "strict_fidelity = TRUE to make this a hard error."
      ),
      side, multi$final_level, multi$n_levels
    ))
  }

  diffs <- character(0)
  if (!identical(fb$n_levels, fi$n_levels)) {
    diffs <- c(diffs, sprintf("n_levels (baseline %d vs intervention %d)",
                              fb$n_levels, fi$n_levels))
  }
  if (!identical(fb$final_level, fi$final_level)) {
    diffs <- c(diffs,
               sprintf("final_level (baseline %d vs intervention %d)",
                       fb$final_level, fi$final_level))
  }
  if (length(diffs) == 0L) return(NULL)
  sprintf(
    paste0(
      "Multi-fidelity provenance differs between scenarios: %s. The two ",
      "ensembles may sit at different physical fidelities, confounding ",
      "the distributional contrast. Pass strict_fidelity = TRUE to make ",
      "this a hard error."
    ),
    paste(diffs, collapse = "; ")
  )
}

# S7 classes carry a package-qualified S3 class string
# ("PESTO::pesto_ensemble_manifest"), not the bare class name. Accept
# both qualified and bare forms so this works whether or not S7 has
# been re-loaded with a different package-prefix convention.
.is_pesto_manifest <- function(x) {
  inherits(x, c("PESTO::pesto_ensemble_manifest",
                "pesto_ensemble_manifest"))
}

.major_minor <- function(v) {
  parts <- strsplit(as.character(v), "[.\\-]")[[1L]]
  if (length(parts) < 2L) return(as.character(v))
  paste(parts[1L:2L], collapse = ".")
}

# One-line fidelity summary for print(); robust to a NULL field on
# results produced before fidelity provenance was threaded through.
.format_fidelity_summary <- function(fid) {
  if (is.null(fid)) return("n/a")
  describe_one <- function(f) {
    if (is.null(f)) return("single")
    sprintf("%s(L%d/%d)", f$type, f$final_level, f$n_levels)
  }
  sprintf("baseline=%s, intervention=%s",
          describe_one(fid$baseline), describe_one(fid$intervention))
}

#' @export
print.dr_date_scenario <- function(x, ...) {
  NextMethod()
  cat("Scenario contrast\n")
  cat("  baseline      : ", x$baseline_run_id, " (n=", x$n_baseline,
      ")\n", sep = "")
  cat("  intervention  : ", x$intervention_run_id, " (n=",
      x$n_intervention, ")\n", sep = "")
  cat("  outputs tested: ", paste(x$outputs_tested, collapse = ", "),
      "\n", sep = "")
  cat("  PESTO versions: ", paste(names(x$pesto_versions),
                                  unname(x$pesto_versions),
                                  sep = "=", collapse = ", "),
      "\n", sep = "")
  cat("  fidelity      : ", .format_fidelity_summary(x$fidelity),
      "\n", sep = "")
  cat("  Verdict:        ",
      if (is.na(x$reject)) {
        "no verdict"
      } else if (x$reject) {
        "REJECT (distributions differ; intervention has effect)"
      } else {
        "fail to reject (no distributional difference detected)"
      },
      "\n", sep = "")
  cat("\n")
  invisible(x)
}
