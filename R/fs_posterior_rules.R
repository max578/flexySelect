# fs_posterior_rules.R -- the rules that turn a posterior into a selected
# set, kept apart from the methods that produce the posterior so every
# Bayesian method can be read off by any rule that its output supports.
#
# * "median": the median probability model, the columns whose posterior
#   inclusion probability is at least one half. Barbieri, M. M. and
#   Berger, J. O. (2004), The Annals of Statistics 32(3), 870-897,
#   doi:10.1214/009053604000000238.
# * "credible": the columns whose central credible interval at `level`
#   excludes zero, read from posterior draws of the coefficients.
# * "bfdr": the largest set of columns, taken in decreasing order of
#   inclusion probability, whose mean posterior probability of being null
#   is at most `q` (the Bayesian false-discovery rate). Newton, M. A. et al.
#   (2004), Biostatistics 5(2), 155-176, doi:10.1093/biostatistics/5.2.155.
# * "savs": the signal adaptive variable selector, which sparsifies a point
#   estimate with per-column thresholds 1 / beta_j^2 (equation 2 of Ray, P.
#   and Bhattacharya, A. (2018), arXiv:1810.09004). The rule compares
#   |beta_j| times the squared norm of column j with 1 / beta_j^2, which is
#   free of neither the unit of the response nor the unit and origin of the
#   column. It is therefore applied on one scale: columns centred and scaled
#   to unit variance (divisor n), and a Gaussian response at unit standard
#   deviation. For a binomial or Poisson response only the columns are
#   standardised.

#' Select columns from a posterior by a named rule
#'
#' @param rule One of `"median"`, `"credible"`, `"bfdr"`, `"savs"`.
#' @param pip Posterior inclusion probabilities, one per column.
#' @param draws Posterior draws of the coefficients, one column per column
#'   of x.
#' @param beta A point estimate of the coefficients (posterior mean).
#' @param x The design matrix the coefficients belong to.
#' @param level Credible level for `"credible"`.
#' @param q Bayesian false-discovery rate for `"bfdr"`.
#' @param y_scale The standard deviation of a Gaussian response, which
#'   `"savs"` divides the coefficients by; 1 for the other families.
#' @returns The selected columns as sorted integer indices.
#' @noRd
#' @keywords internal
.fs_posterior_set <- function(rule, pip = NULL, draws = NULL, beta = NULL,
                              x = NULL, level = 0.95, q = 0.1,
                              y_scale = 1) {
  rules <- c("median", "credible", "bfdr", "savs")
  if (!is.character(rule) || length(rule) != 1L || !rule %in% rules) {
    stop(call. = FALSE, "The posterior rule must be one of ",
      paste0("\"", rules, "\"", collapse = ", "), ".")
  }
  check_pip <- function() {
    if (!is.numeric(pip) || !length(pip) || anyNA(pip) ||
        any(pip < 0 | pip > 1)) {
      stop(call. = FALSE, "Rule \"", rule, "\" needs `pip`, inclusion ",
        "probabilities between 0 and 1.")
    }
  }
  out <- switch(rule,
    median = {
      check_pip()
      which(pip >= 0.5)
    },
    credible = {
      if (!is.matrix(draws) || !is.numeric(draws) || nrow(draws) < 2L) {
        stop(call. = FALSE, "Rule \"credible\" needs `draws`, a numeric ",
          "matrix of posterior draws with one column per column of x.")
      }
      if (!is.numeric(level) || length(level) != 1L || level <= 0 ||
          level >= 1) {
        stop(call. = FALSE, "`level` must be a single number in (0, 1).")
      }
      a <- (1 - level) / 2
      lo <- apply(draws, 2L, stats::quantile, probs = a, names = FALSE)
      hi <- apply(draws, 2L, stats::quantile, probs = 1 - a, names = FALSE)
      which(lo > 0 | hi < 0)
    },
    bfdr = {
      check_pip()
      if (!is.numeric(q) || length(q) != 1L || q <= 0 || q >= 1) {
        stop(call. = FALSE, "`q` must be a single number in (0, 1).")
      }
      ord <- order(pip, decreasing = TRUE)
      running <- cumsum(1 - pip[ord]) / seq_along(ord)
      k <- if (any(running <= q)) max(which(running <= q)) else 0L
      sort(ord[seq_len(k)])
    },
    savs = {
      if (!is.numeric(beta) || !length(beta) || anyNA(beta)) {
        stop(call. = FALSE, "Rule \"savs\" needs `beta`, a point estimate.")
      }
      if (!is.matrix(x) || ncol(x) != length(beta)) {
        stop(call. = FALSE, "Rule \"savs\" needs `x`, the design matrix ",
          "with one column per coefficient.")
      }
      std <- .fs_d_standardise(x)
      which(.fs_savs(beta * std$scale / y_scale, std$x) != 0)
    }
  )
  as.integer(unname(out))
}


#' The SAVS estimate of Ray and Bhattacharya (2018), equation 2
#' @noRd
#' @keywords internal
.fs_savs <- function(beta, x) {
  norm2 <- colSums(x^2)
  out <- numeric(length(beta))
  live <- beta != 0 & norm2 > 0
  mu <- 1 / beta[live]^2
  shrunk <- abs(beta[live]) * norm2[live] - mu
  out[live] <- sign(beta[live]) * pmax(shrunk, 0) / norm2[live]
  out
}
