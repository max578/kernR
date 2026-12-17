.onLoad <- function(libname, pkgname) {
  # Register S3 methods for PESTO's package-qualified S7 class name.
  # S7 sets `class(x)` = c("PESTO::pesto_ensemble_manifest",
  # "S7_object"); the bare-name S3 method file
  # `mmd_ppc.pesto_ensemble_manifest` is not reachable through
  # standard UseMethod() dispatch because R cannot parse `::` in an
  # S3-method identifier. registerS3method() wires it up at load time.
  ns <- asNamespace(pkgname)
  registerS3method(
    "mmd_ppc", "PESTO::pesto_ensemble_manifest",
    get("mmd_ppc.pesto_ensemble_manifest", envir = ns),
    envir = ns
  )
  registerS3method(
    "coverage_test", "PESTO::pesto_ensemble_manifest",
    get("coverage_test.pesto_ensemble_manifest", envir = ns),
    envir = ns
  )
  registerS3method(
    "joint_coverage_test", "PESTO::pesto_ensemble_manifest",
    get("joint_coverage_test.pesto_ensemble_manifest", envir = ns),
    envir = ns
  )
  invisible()
}

.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    pkgname, " ", utils::packageVersion(pkgname), "\n",
    "  Development release: all exports are experimental, and it is not on CRAN."
  )
}
