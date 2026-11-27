# fs_waved_shrinkage.R -- Bayesian shrinkage and spike-and-slab regression,
# read off by the shared posterior rules of fs_posterior_rules.R: the
# horseshoe, the horseshoe+ and the Bayesian lasso (bayesreg), and BayesB
# and BayesC (BGLR).
#
# Makalic, E. and Schmidt, D. (2016), High-Dimensional Bayesian Regularised
#   Regression with the BayesReg Package, arXiv:1611.06649 (the package
#   reference, from citation("bayesreg")).
# Carvalho, C. M., Polson, N. G. and Scott, J. G. (2010), Biometrika 97,
#   465-480 (the horseshoe), Bhadra, A., Datta, J., Polson, N. G. and
#   Willard, B. (2016), Bayesian Analysis (the horseshoe+), and Park, T.
#   and Casella, G. (2008), Journal of the American Statistical Association
#   103, 681-686 (the Bayesian lasso): the priors, as listed in the
#   References of help("bayesreg", package = "bayesreg").
# Perez, P. and de los Campos, G. (2014), Genome-Wide Regression and
#   Prediction with the BGLR Statistical Package, Genetics 198(2), 483-495
#   (BayesB and BayesC, from citation("BGLR")).
#
# Signatures read from bayesreg 1.3: bayesreg(formula, data, model =
# "normal", prior = "ridge", n.samples = 1000, burnin = 1000, thin = 5,
# t.dof = 5, n.cores = Inf); and from BGLR 1.1.4: BGLR(y, response_type =
# "gaussian", a, b, ETA, nIter = 1500, burnIn = 500, thin = 5, saveAt = "",
# S0, df0 = 5, R2 = 0.5, weights, verbose = TRUE, rmExistingFiles = TRUE,
# groups), with readBinMat(filename, byrow = TRUE, storageMode = "double").
#
# bayesreg: the help lists Gaussian ("normal"), logistic (binary factor)
# and Poisson targets, so those three families are declared. Coefficients
# are returned on the scale of the columns given. The sampler draws from
# R's stream (n.cores is fixed at 1, so there is one chain and no worker
# processes), and so fs_select(seed =) reproduces a run. The Poisson
# sampler tunes a Metropolis-Hastings step size during burn-in and stops
# with an error when the burn-in is too short, so burnin defaults to a
# length that has run for every Poisson design tried here. bayesreg
# prints a banner, which is captured and dropped.
# bayesreg gives posterior draws of the coefficients and no inclusion
# probabilities, so the rules "credible" and "savs" are available and
# "median" and "bfdr" are declined with a message naming `rule`.
#
# BGLR: the help lists a Gaussian response (and an ordinal probit one,
# which has no log-odds coefficient), so only "gaussian" is declared.
# ETA[[1]]$b holds the posterior means on the scale of the columns,
# ETA[[1]]$d the posterior means of the inclusion indicators (the
# posterior inclusion probabilities), and saveEffects = TRUE writes the
# post-burn-in draws of the coefficients, read back with readBinMat(), so
# all four rules are available. BGLR writes its files to saveAt; they go
# to a temporary directory that is removed on exit.

#' The horseshoe method (bayesreg)
#' @noRd
#' @keywords internal
.fs_method_horseshoe <- function() {
  fs_method(
    id = "horseshoe",
    name = "Horseshoe prior",
    run = .fs_run_horseshoe,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "bayesreg",
    # a continuous shrinkage prior with draws: "credible" by default;
    # 1000 retained draws after a 10000 burn-in (see the header on Poisson)
    tuning = list(rule = "credible", level = 0.95, n_samples = 1000L,
      burnin = 10000L, thin = 1L)
  )
}


#' The horseshoe+ method (bayesreg)
#' @noRd
#' @keywords internal
.fs_method_horseshoe_plus <- function() {
  fs_method(
    id = "horseshoe_plus",
    name = "Horseshoe+ prior",
    run = .fs_run_horseshoe_plus,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "bayesreg",
    tuning = list(rule = "credible", level = 0.95, n_samples = 1000L,
      burnin = 10000L, thin = 1L)
  )
}


#' The Bayesian lasso method (bayesreg)
#' @noRd
#' @keywords internal
.fs_method_bayes_lasso <- function() {
  fs_method(
    id = "bayes_lasso",
    name = "Bayesian lasso",
    run = .fs_run_bayes_lasso,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "bayesreg",
    tuning = list(rule = "credible", level = 0.95, n_samples = 1000L,
      burnin = 10000L, thin = 1L)
  )
}


#' The BayesB method (BGLR)
#' @noRd
#' @keywords internal
.fs_method_bayes_b <- function() {
  fs_method(
    id = "bayes_b",
    name = "BayesB",
    run = .fs_run_bayes_b,
    families = "gaussian",
    route = "whitened",
    output = "probability",
    backend = "BGLR",
    # BayesB has a continuous slab, so the default rule is "credible"
    # (central 95% interval excludes zero); "median" and "bfdr" read the
    # inclusion probabilities, "bfdr" at q = 0.1. 3000 iterations, the
    # first 1000 dropped.
    tuning = list(rule = "credible", level = 0.95, q = 0.1,
      n_iter = 3000L, burn_in = 1000L, thin = 1L)
  )
}


#' The BayesC method (BGLR)
#' @noRd
#' @keywords internal
.fs_method_bayes_c <- function() {
  fs_method(
    id = "bayes_c",
    name = "BayesC",
    run = .fs_run_bayes_c,
    families = "gaussian",
    route = "whitened",
    output = "probability",
    backend = "BGLR",
    # inclusion probabilities are the natural output: "median" by default
    tuning = list(rule = "median", level = 0.95, q = 0.1,
      n_iter = 3000L, burn_in = 1000L, thin = 1L)
  )
}


#' @noRd
#' @keywords internal
.fs_run_horseshoe <- function(problem, tuning) {
  .fs_run_bayesreg(problem, tuning, "horseshoe")
}


#' @noRd
#' @keywords internal
.fs_run_horseshoe_plus <- function(problem, tuning) {
  .fs_run_bayesreg(problem, tuning, "horseshoe+")
}


#' @noRd
#' @keywords internal
.fs_run_bayes_lasso <- function(problem, tuning) {
  .fs_run_bayesreg(problem, tuning, "lasso")
}


#' @noRd
#' @keywords internal
.fs_run_bayes_b <- function(problem, tuning) {
  .fs_run_bglr(problem, tuning, "BayesB")
}


#' @noRd
#' @keywords internal
.fs_run_bayes_c <- function(problem, tuning) {
  .fs_run_bglr(problem, tuning, "BayesC")
}


#' Check a single whole number within bounds, naming the argument
#' @noRd
#' @keywords internal
.fs_d_whole <- function(value, arg, lower) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value != round(value) || value < lower) {
    stop(call. = FALSE, "`", arg, "` must be a single whole number of at ",
      "least ", lower, ".")
  }
  as.integer(value)
}


#' Check a single number strictly between 0 and 1, naming the argument
#' @noRd
#' @keywords internal
.fs_d_unit <- function(value, arg) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      value <= 0 || value >= 1) {
    stop(call. = FALSE, "`", arg, "` must be a single number between 0 ",
      "and 1.")
  }
  value
}


#' Check `rule` against the rules the method's output supports
#' @noRd
#' @keywords internal
.fs_d_rule <- function(rule, allowed) {
  if (!is.character(rule) || length(rule) != 1L || is.na(rule) ||
      !rule %in% allowed) {
    stop(call. = FALSE, "`rule` must be one of ",
      paste0("\"", allowed, "\"", collapse = ", "),
      " for this method; its posterior does not support the other rules.")
  }
  rule
}


#' Fit a bayesreg model and select by a posterior rule
#'
#' bayesreg gives draws and no inclusion probabilities, so the scores are
#' the absolute posterior means (a ranking). A binary response is passed as
#' a two-level factor, as the help requires. Draws are t(fit$beta), one
#' column per column of x; the intercept is held apart in fit$beta0.
#' @noRd
#' @keywords internal
.fs_run_bayesreg <- function(problem, tuning, prior) {
  rule <- .fs_d_rule(tuning$rule, c("credible", "savs"))
  level <- .fs_d_unit(tuning$level, "level")
  n_samples <- .fs_d_whole(tuning$n_samples, "n_samples", 2)
  burnin <- .fs_d_whole(tuning$burnin, "burnin", 1)
  thin <- .fs_d_whole(tuning$thin, "thin", 1)

  model <- switch(problem$family,
    gaussian = "normal", binomial = "logistic", poisson = "poisson")
  x <- problem$x
  dat <- as.data.frame(x)
  names(dat) <- paste0("x", seq_len(ncol(x)))
  dat$y <- if (problem$family == "binomial") {
    factor(problem$y, levels = c(0, 1))
  } else {
    problem$y
  }
  utils::capture.output(
    fit <- bayesreg::bayesreg(y ~ ., dat, model = model, prior = prior,
      n.samples = n_samples, burnin = burnin, thin = thin, n.cores = 1)
  )

  draws <- t(fit$beta)
  beta <- as.vector(fit$mu.beta)
  sel <- .fs_posterior_set(rule, draws = draws, beta = beta, x = x,
    level = level)
  list(selected = sel, scores = abs(beta), score_type = "ranking",
    estimates = beta)
}


#' Fit a BGLR spike-and-slab regression and select by a posterior rule
#'
#' Scores are the posterior inclusion probabilities, `ETA[[1]]$d`.
#' @noRd
#' @keywords internal
.fs_run_bglr <- function(problem, tuning, model) {
  rule <- .fs_d_rule(tuning$rule, c("median", "credible", "bfdr", "savs"))
  level <- .fs_d_unit(tuning$level, "level")
  q <- .fs_d_unit(tuning$q, "q")
  n_iter <- .fs_d_whole(tuning$n_iter, "n_iter", 3)
  burn_in <- .fs_d_whole(tuning$burn_in, "burn_in", 0)
  thin <- .fs_d_whole(tuning$thin, "thin", 1)
  if (burn_in >= n_iter || (n_iter - burn_in) %/% thin < 2L) {
    stop(call. = FALSE, "`n_iter` must exceed `burn_in` by enough for at ",
      "least two retained draws at this `thin`.")
  }

  dir <- tempfile("fs_bglr_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  prefix <- file.path(dir, "bglr_")

  fit <- BGLR::BGLR(problem$y,
    ETA = list(list(X = problem$x, model = model, saveEffects = TRUE)),
    nIter = n_iter, burnIn = burn_in, thin = thin, saveAt = prefix,
    verbose = FALSE)

  eta <- fit$ETA[[1L]]
  beta <- as.vector(eta$b)
  pip <- as.vector(eta$d)
  draws <- BGLR::readBinMat(paste0(prefix, "ETA_1_b.bin"))
  sel <- .fs_posterior_set(rule, pip = pip, draws = draws, beta = beta,
    x = problem$x, level = level, q = q)
  list(selected = sel, scores = pip, score_type = "probability",
    estimates = beta)
}
