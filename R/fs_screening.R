# fs_screening.R -- marginal screening: one regression of the response on
# each candidate column, a Wald p-value per column, and selection by the
# Benjamini-Hochberg step-up rule (or Benjamini-Yekutieli under dependence).
#
# Benjamini, Y. and Hochberg, Y. (1995), JRSS B 57(1), 289-300.
# Benjamini, Y. and Yekutieli, D. (2001), Ann. Statist. 29(4), 1165-1188.

#' The marginal screening method with false-discovery control
#' @noRd
#' @keywords internal
.fs_method_marginal_bh <- function() {
  fs_method(
    id = "marginal_bh",
    name = "Marginal screening with false-discovery control",
    run = .fs_run_marginal_bh,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    tuning = list(q = 0.1, adjust = "BH"),
    controls = "FDR"
  )
}


#' Run marginal screening: per-column Wald p-values, then step-up selection
#' @noRd
#' @keywords internal
.fs_run_marginal_bh <- function(problem, tuning) {
  q <- tuning$q
  if (!is.numeric(q) || length(q) != 1L || !(q > 0 && q <= 1)) {
    stop(call. = FALSE, "`q` must be a single number in (0, 1].")
  }
  adjust <- tuning$adjust
  if (!identical(adjust, "BH") && !identical(adjust, "BY")) {
    stop(call. = FALSE, "`adjust` must be \"BH\" or \"BY\".")
  }
  pval <- .fs_marginal_pvalues(problem$y, problem$x, problem$family)
  adj <- stats::p.adjust(pval, method = adjust)
  list(selected = which(adj <= q), scores = -log10(pval),
    score_type = "ranking")
}


#' Wald p-value of the slope of y on each column alone
#'
#' Gaussian: the t-test of the least-squares slope, from the correlation.
#' Binomial and Poisson: the z-test of a canonical-link GLM slope, its
#' standard error from the unscaled covariance of the weighted fit.
#' @noRd
#' @keywords internal
.fs_marginal_pvalues <- function(y, x, family) {
  n <- length(y)
  if (family == "gaussian") {
    r <- as.vector(stats::cor(x, y))
    t_stat <- r * sqrt((n - 2) / (1 - r^2))
    return(2 * stats::pt(-abs(t_stat), df = n - 2))
  }
  fam <- switch(family, binomial = stats::binomial(), poisson = stats::poisson())
  vapply(seq_len(ncol(x)), function(j) {
    fit <- stats::glm.fit(cbind(1, x[, j]), y, family = fam)
    r_mat <- fit$qr$qr[1:2, 1:2, drop = FALSE]
    r_mat[lower.tri(r_mat)] <- 0
    cov_unscaled <- chol2inv(r_mat)
    z <- fit$coefficients[[2L]] / sqrt(cov_unscaled[2L, 2L])
    2 * stats::pnorm(-abs(z))
  }, numeric(1L))
}
