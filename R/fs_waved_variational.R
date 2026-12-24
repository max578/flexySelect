# fs_waved_variational.R -- spike-and-slab variable selection by
# variational approximation: varbvs (fully factorised, hyperparameters
# averaged over their fitted values) and sparsevb (mean-field spike and slab
# with a Laplace or Gaussian slab).
#
# Carbonetto, P. and Stephens, M. (2012), Bayesian Analysis 7(1), 73-108,
#   doi:10.1214/12-BA703 (the varbvs method, from citation("varbvs")).
# Clara, G., Szabo, B. and Ray, K. (2025), sparsevb: Spike-and-Slab
#   Variational Bayes for Linear and Logistic Regression, R package version
#   0.1.1, doi:10.32614/CRAN.package.sparsevb (from citation("sparsevb")).
#   The help page of svb.fit() names the algorithm's source as Ray and Szabo
#   (2020), Journal of the American Statistical Association; citation()
#   prints no entry for it, so no DOI is given here.
#
# Signatures read from varbvs 2.6-10: varbvs(X, Z, y, family =
# c("gaussian", "binomial"), sigma, sa, logodds, weights, resid.vcov, alpha,
# mu, eta, update.sigma, update.sa, optimize.eta, initialize.params,
# update.order, nr = 100, sa0 = 1, n0 = 10, tol = 1e-4, maxiter = 1e4,
# verbose = TRUE); and from sparsevb 0.1.1: svb.fit(X, Y, family =
# c("linear", "logistic"), slab = c("laplace", "gaussian"), mu, sigma =
# rep(1, ncol(X)), gamma, alpha, beta, prior_scale = 1, update_order,
# intercept = FALSE, noise_sd, max_iter = 1000, tol = 1e-05).
#
# Neither backend returns posterior draws, so the "credible" rule is not
# available; "median", "bfdr" and "savs" are, through .fs_posterior_set().
# varbvs() draws its starting values, and svb.fit() the folds of the
# cross-validated fits it starts from, from R's stream, so
# fs_select(seed =) reproduces the run.
#
# Scaling. Both priors are stated in the units of the data: the slab scale of
# sparsevb is `prior_scale` whatever the units, and varbvs places a prior
# with fixed settings on the variance of the coefficients. svb.fit() also
# updates the intercept apart from the coefficients. The columns are
# therefore centred and scaled to unit variance (divisor n), and a Gaussian
# response is centred and scaled to unit standard deviation; `prior_scale`
# is on that scale. Estimates are mapped back to the scale of x and y.

#' The varbvs method: variational spike and slab
#' @noRd
#' @keywords internal
.fs_method_varbvs <- function() {
  fs_method(
    id = "varbvs",
    name = "Variational Bayes variable selection (varbvs)",
    run = .fs_run_varbvs,
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "probability",
    backend = "varbvs",
    # rule: "median" because varbvs returns posterior inclusion
    # probabilities; q is the Bayesian false-discovery rate used by "bfdr".
    tuning = list(rule = "median", q = 0.1)
  )
}


#' The sparsevb method: mean-field spike and slab
#' @noRd
#' @keywords internal
.fs_method_sparse_vb <- function() {
  fs_method(
    id = "sparse_vb",
    name = "Mean-field spike-and-slab variational Bayes (sparsevb)",
    run = .fs_run_sparse_vb,
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "probability",
    backend = "sparsevb",
    # The defaults of svb.fit() for slab, prior_scale, max_iter and tol.
    tuning = list(rule = "median", q = 0.1, slab = "laplace",
      prior_scale = 1, max_iter = 1000L, tol = 1e-05)
  )
}


#' Check the posterior rule and its false-discovery rate
#' @noRd
#' @keywords internal
.fs_check_vb_rule <- function(tuning) {
  rule <- tuning$rule
  if (identical(rule, "credible")) {
    stop(call. = FALSE, "`rule` \"credible\" needs posterior draws, which ",
      "this method does not give; use \"median\", \"bfdr\" or \"savs\".")
  }
  if (!is.character(rule) || length(rule) != 1L ||
      !rule %in% c("median", "bfdr", "savs")) {
    stop(call. = FALSE,
      "`rule` must be one of \"median\", \"bfdr\" or \"savs\".")
  }
  q <- tuning$q
  if (!is.numeric(q) || length(q) != 1L || is.na(q) || q <= 0 || q >= 1) {
    stop(call. = FALSE, "`q` must be a single number between 0 and 1.")
  }
  invisible(NULL)
}


#' Check a positive single number
#' @noRd
#' @keywords internal
.fs_check_vb_positive <- function(value, arg, whole = FALSE) {
  ok <- is.numeric(value) && length(value) == 1L && !is.na(value) &&
    is.finite(value) && value > 0
  if (ok && whole) {
    ok <- value == round(value)
  }
  if (!ok) {
    stop(call. = FALSE, "`", arg, "` must be a single positive ",
      if (whole) "whole ", "number.")
  }
  invisible(NULL)
}


#' Turn inclusion probabilities and posterior means into the run's result
#'
#' Scores are the inclusion probabilities; estimates are the posterior mean
#' of each coefficient (inclusion probability times the coefficient given
#' inclusion). `beta` arrives on the standardised scale and is mapped back;
#' a column that is constant, as `std` records, gets probability and estimate
#' zero.
#' varbvs can return an inclusion probability a rounding error above 1
#' (2.2e-16 above, on a column in the tests), which .fs_posterior_set()
#' rightly refuses, so the probabilities are clamped to `[0, 1]`.
#' @noRd
#' @keywords internal
.fs_vb_result <- function(problem, tuning, pip, beta, std) {
  pip <- pmin(pmax(pip, 0), 1)
  y_scale <- .fs_d_y_scale(problem)
  beta <- beta * y_scale / std$scale
  pip[std$constant] <- 0
  beta[std$constant] <- 0
  sel <- .fs_posterior_set(tuning$rule, pip = pip, beta = beta,
    x = problem$x, q = tuning$q, y_scale = y_scale)
  list(selected = sel, scores = pip, score_type = "probability",
    estimates = beta)
}


#' @noRd
#' @keywords internal
.fs_run_varbvs <- function(problem, tuning) {
  .fs_check_vb_rule(tuning)
  # Z = NULL: varbvs always includes an intercept. For the binomial family
  # the help warns that only the relative magnitudes of the coefficients
  # are meaningful, because of the extra approximation on the logistic
  # factors; the estimates carry that caveat.
  std <- .fs_d_standardise(problem$x)
  fit <- varbvs::varbvs(std$x, NULL, .fs_d_standardise_y(problem),
    family = problem$family, verbose = FALSE)
  .fs_vb_result(problem, tuning, pip = unname(fit$pip),
    beta = unname(fit$beta), std = std)
}


#' @noRd
#' @keywords internal
.fs_run_sparse_vb <- function(problem, tuning) {
  .fs_need_columns(ncol(problem$x), "sparse_vb")
  .fs_check_vb_rule(tuning)
  slab <- tuning$slab
  if (!is.character(slab) || length(slab) != 1L ||
      !slab %in% c("laplace", "gaussian")) {
    stop(call. = FALSE, "`slab` must be \"laplace\" or \"gaussian\".")
  }
  .fs_check_vb_positive(tuning$prior_scale, "prior_scale")
  .fs_check_vb_positive(tuning$max_iter, "max_iter", whole = TRUE)
  .fs_check_vb_positive(tuning$tol, "tol")
  # intercept = TRUE for the logistic model, whose response is not centred;
  # the help marks this "still experimental" there. mu * gamma is the
  # posterior mean, as in the help's example.
  fam <- if (problem$family == "binomial") "logistic" else "linear"
  std <- .fs_d_standardise(problem$x)
  fit <- sparsevb::svb.fit(std$x, .fs_d_standardise_y(problem),
    family = fam, slab = slab,
    prior_scale = tuning$prior_scale, intercept = TRUE,
    max_iter = as.integer(tuning$max_iter), tol = tuning$tol)
  .fs_vb_result(problem, tuning, pip = fit$gamma, beta = fit$mu * fit$gamma,
    std = std)
}
