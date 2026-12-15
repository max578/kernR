#' Create a Kernel Specification
#'
#' Constructs a kernel specification object used throughout `kernR` for
#' computing kernel matrices. Supports RBF (Gaussian), Matern, linear,
#' and polynomial kernels.
#'
#' @param type Character. Kernel type: `"rbf"` (default), `"matern"`,
#'   `"linear"`, or `"polynomial"`.
#' @param bandwidth Numeric or `"median"`. Lengthscale parameter for RBF
#'   and Matern kernels. If `"median"` (default), the median heuristic is
#'   used to select bandwidth automatically from the data.
#' @param nu Numeric. Smoothness parameter for the Matern kernel: one of 0.5
#'   (exponential), 1.5, 2.5, or `Inf`, which gives the RBF kernel. Any other
#'   value is an error. Default is 2.5.
#' @param degree Integer. Degree for polynomial kernel. Default is 2.
#' @param offset Numeric. Offset for polynomial kernel. Default is 1.
#'
#' @return An object of class `"kernel_spec"`.
#'
#' @examples
#' # Default RBF kernel with median heuristic bandwidth
#' k <- kernel_spec()
#'
#' # RBF with fixed bandwidth
#' k <- kernel_spec("rbf", bandwidth = 1.0)
#'
#' # Matern kernel
#' k <- kernel_spec("matern", nu = 1.5)
#'
#' # Linear kernel (no bandwidth needed)
#' k <- kernel_spec("linear")
#'
#' @family kernel primitives
#' @export
kernel_spec <- function(type = c("rbf", "matern", "linear", "polynomial"),
                        bandwidth = "median",
                        nu = 2.5,
                        degree = 2L,
                        offset = 1.0) {
  type <- match.arg(type)

  if (type %in% c("rbf", "matern")) {
    if (!identical(bandwidth, "median") && !is.numeric(bandwidth)) {
      stop("`bandwidth` must be numeric or \"median\".", call. = FALSE)
    }
    if (is.numeric(bandwidth) && bandwidth <= 0) {
      stop("`bandwidth` must be positive.", call. = FALSE)
    }
  }

  if (type == "matern" &&
      (!is.numeric(nu) || length(nu) != 1L || !(nu %in% c(0.5, 1.5, 2.5, Inf)))) {
    stop("Matern `nu` must be one of 0.5, 1.5, 2.5 or Inf (the RBF limit).",
         call. = FALSE)
  }

  structure(
    list(
      type = type,
      bandwidth = bandwidth,
      nu = nu,
      degree = as.integer(degree),
      offset = offset
    ),
    class = "kernel_spec"
  )
}

#' @export
print.kernel_spec <- function(x, ...) {
  cat("Kernel specification:\n")
  cat("  Type:", x$type, "\n")
  if (x$type %in% c("rbf", "matern")) {
    bw <- if (identical(x$bandwidth, "median")) "median heuristic" else x$bandwidth
    cat("  Bandwidth:", bw, "\n")
  }
  if (x$type == "matern") cat("  nu:", x$nu, "\n")
  if (x$type == "polynomial") {
    cat("  Degree:", x$degree, "\n")
    cat("  Offset:", x$offset, "\n")
  }
  invisible(x)
}

#' Resolve Kernel Bandwidth
#'
#' Resolves a `kernel_spec`'s bandwidth against data: when `kernel$bandwidth`
#' is `"median"` (the default for RBF and Matern kernels) the median heuristic
#' is computed from `x`; otherwise the fixed bandwidth is returned unchanged.
#' This is the helper [kernel_matrix()] uses internally, exposed so that callers
#' building kernel matrices by hand -- for example a custom HSIC statistic via
#' [weighted_hsic_stat()] -- resolve the bandwidth exactly as the package does.
#'
#' @param kernel A `kernel_spec` object.
#' @param x Numeric matrix (`n` by `d`) of data used to compute the median
#'   heuristic when `kernel$bandwidth` is `"median"`.
#'
#' @return A `kernel_spec` with a resolved numeric bandwidth.
#'
#' @examples
#' x <- matrix(rnorm(40), ncol = 2)
#' resolve_bandwidth(kernel_spec(), x)
#'
#' @seealso [kernel_spec()], [kernel_matrix()], [weighted_hsic_stat()]
#' @family kernel primitives
#' @export
resolve_bandwidth <- function(kernel, x) {
  if (!identical(kernel$bandwidth, "median")) return(kernel)

  x <- as.matrix(x)
  bw <- median_bandwidth_cpp(x)
  kernel$bandwidth <- bw
  kernel
}
