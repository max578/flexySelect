# fs_waved_spikeslab.R -- spike-and-slab and sum-of-single-effects
# selectors: Bayesian model averaging with the median probability model
# (BAS), the spike-and-slab LASSO (SSLASSO), the sum of single effects
# regression (susieR) and MCMC spike-and-slab regression (BoomSpikeSlab).
#
# Every method turns its posterior (or its posterior mode) into a selected
# set through .fs_posterior_set() in R/fs_posterior_rules.R, except the
# native rule "map" of ss_lasso.
#
# Clyde, M., Ghosh, J. and Littman, M. (2010), Journal of Computational and
#   Graphical Statistics 20(1), 80-101, doi:10.1198/jcgs.2010.09049 (BAS;
#   from the references of help("bas.lm", package = "BAS"); the package
#   itself is cited by citation("BAS") as Clyde, M. (2025), BAS: Bayesian
#   Variable Selection and Model Averaging using Bayesian Adaptive
#   Sampling, doi:10.32614/CRAN.package.BAS).
# Rockova, V. and George, E. I. (2018), Journal of the American Statistical
#   Association 113(521), 431-444; Moran, G., Rockova, V. and George, E.
#   (2019), Bayesian Analysis 14(4), 1091-1119 (SSLASSO; both from
#   citation("SSLASSO")).
# Wang, G., Sarkar, A., Carbonetto, P. and Stephens, M. (2020), Journal of
#   the Royal Statistical Society, Series B 82, 1273-1300,
#   doi:10.1101/501114 (susieR; from citation("susieR")).
# Scott, S. L. (2025), BoomSpikeSlab: MCMC for Spike and Slab Regression,
#   doi:10.32614/CRAN.package.BoomSpikeSlab (from
#   citation("BoomSpikeSlab")); the samplers are George and McCulloch
#   (1997), Statistica Sinica 7, 339-373 and Ghosh and Clyde (2011),
#   Journal of the American Statistical Association 106, 1041-1052 (from
#   help("lm.spike", package = "BoomSpikeSlab")).
#
# Signatures read from BAS 2.0.2: bas.lm(formula, data, ..., n.models,
# prior = "ZS-null", modelprior = beta.binomial(1, 1), method = "BAS",
# MCMC.iterations = NULL, ...) and bas.glm(formula, family, data, ...,
# betaprior = CCH(...), modelprior, method = "MCMC", MCMC.iterations,
# ...); SSLASSO 1.2.3: SSLASSO(X, y, penalty, variance, lambda1, lambda0,
# ..., theta, sigma, a, b, eps, max.iter, ...); susieR 0.14.2: susie(X, y,
# L = min(10, ncol(X)), ..., max_iter = 100, ...); BoomSpikeSlab 1.2.7:
# lm.spike(formula, niter, data, ..., seed = NULL, ping), logit.spike(...,
# nthreads, seed) and poisson.spike(..., nthreads, seed).
#
# Seeds. BAS and susieR keep no seed of their own (BAS draws from R's
# stream). BoomSpikeSlab keeps one for its C++ generator, so one integer is
# drawn from R's stream and passed as `seed`: fs_select(seed =) reproduces
# the run.

#' Check the posterior rule and the two numbers every rule may use
#'
#' `rules` are the rules the method's output supports. A rule outside the
#' four in .fs_posterior_set() (and "map") and a rule the output does not
#' support both stop with a message naming `rule`.
#' @noRd
#' @keywords internal
.fs_wd2_check_rule <- function(tuning, rules) {
  rule <- tuning$rule
  if (!is.character(rule) || length(rule) != 1L || is.na(rule) ||
      !rule %in% rules) {
    stop(call. = FALSE, "`rule` must be one of ",
      paste0("\"", rules, "\"", collapse = ", "), " for this method.")
  }
  q <- tuning$q
  if (!is.null(q) && (!is.numeric(q) || length(q) != 1L || is.na(q) ||
      q <= 0 || q >= 1)) {
    stop(call. = FALSE, "`q` must be a single number between 0 and 1.")
  }
  invisible(rule)
}


#' Check a single whole number of at least `low`
#' @noRd
#' @keywords internal
.fs_wd2_check_count <- function(value, name, low) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value != round(value) || value < low) {
    stop(call. = FALSE, "`", name, "` must be a single whole number of ",
      low, " or more.")
  }
  as.integer(value)
}


#' The data frame the formula interfaces read, with names that cannot clash
#' @noRd
#' @keywords internal
.fs_wd2_frame <- function(problem) {
  d <- data.frame(problem$y, problem$x)
  names(d) <- c("y", paste0("x", seq_len(ncol(problem$x))))
  d
}


#' Read a selected set off a posterior with the chosen rule
#' @noRd
#' @keywords internal
.fs_wd2_result <- function(problem, tuning, pip, beta, draws = NULL) {
  selected <- .fs_posterior_set(tuning$rule, pip = pip, draws = draws,
    beta = beta, x = problem$x, level = if (is.null(tuning$level)) 0.95 else
      tuning$level, q = if (is.null(tuning$q)) 0.1 else tuning$q,
    y_scale = .fs_d_y_scale(problem))
  list(selected = selected, scores = pip, score_type = "probability",
    estimates = beta)
}


# ---- BAS ---------------------------------------------------------------

#' Bayesian model averaging with the median probability model (BAS)
#'
#' Gaussian responses use bas.lm() with its default "ZS-null" coefficient
#' prior; binomial and Poisson responses use bas.glm() with its default
#' CCH prior. Both use the MCMC sampler with the beta-binomial(1, 1) model
#' prior (the default). The help for bas.glm() lists binomial, Poisson and
#' Gamma; Gamma is not declared.
#' @noRd
#' @keywords internal
.fs_method_bas_mpm <- function() {
  fs_method(
    id = "bas_mpm",
    name = "Bayesian model averaging (BAS)",
    run = .fs_on_varying(.fs_run_bas_mpm),
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "probability",
    backend = "BAS",
    # 5000 MCMC iterations run in well under a second at p = 20
    tuning = list(rule = "median", iterations = 5000L, q = 0.1)
  )
}


#' Fit BAS by MCMC and read the posterior inclusion probabilities
#'
#' `probne0` and the posterior means from coef(, estimator = "BMA") both
#' carry the intercept first, so it is dropped. BAS offers no posterior
#' draws, so the "credible" rule is not supported. Scores are the
#' inclusion probabilities; estimates are the model-averaged posterior
#' means on the original scale of x.
#' @noRd
#' @keywords internal
.fs_run_bas_mpm <- function(problem, tuning) {
  .fs_wd2_check_rule(tuning, c("median", "bfdr", "savs"))
  iterations <- .fs_wd2_check_count(tuning$iterations, "iterations", 2L)
  d <- .fs_wd2_frame(problem)
  fit <- if (problem$family == "gaussian") {
    BAS::bas.lm(y ~ ., data = d, method = "MCMC",
      MCMC.iterations = iterations)
  } else {
    # bas.glm() re-evaluates the expression given as `family` inside its
    # own frames, so a literal family call is passed, never a variable
    switch(problem$family,
      binomial = BAS::bas.glm(y ~ ., data = d, family = stats::binomial(),
        method = "MCMC", MCMC.iterations = iterations),
      poisson = BAS::bas.glm(y ~ ., data = d, family = stats::poisson(),
        method = "MCMC", MCMC.iterations = iterations))
  }
  pip <- as.vector(fit$probne0)[-1L]
  beta <- as.vector(stats::coef(fit, estimator = "BMA")$postmean)[-1L]
  .fs_wd2_result(problem, tuning, pip, beta)
}


# ---- SSLASSO -----------------------------------------------------------

#' The spike-and-slab LASSO (SSLASSO)
#'
#' Gaussian only (SSLASSO() fits continuous responses). The output is a
#' posterior mode, not a posterior: it gives a selected model and
#' coefficients but no inclusion probabilities or draws. The rules are the
#' native "map" (the columns with a non-zero coefficient at the last spike
#' penalty on the path, the model SSLASSO reports) and "savs".
#' @noRd
#' @keywords internal
.fs_method_ss_lasso <- function() {
  fs_method(
    id = "ss_lasso",
    name = "Spike-and-slab LASSO",
    run = .fs_run_ss_lasso,
    families = "gaussian",
    route = "whitened",
    output = "ranking",
    backend = "SSLASSO",
    # variance = "unknown" because the default "fixed" holds the residual
    # standard deviation at 1, which on the standardised response is the
    # standard deviation of y
    tuning = list(rule = "map", penalty = "adaptive", variance = "unknown")
  )
}


#' Fit the SSLASSO path on standardised columns and response
#'
#' The help says SSLASSO standardises X, but the installed code only
#' centres it, and the default spike penalties (1 to n) are meant for
#' columns of squared norm n. The penalties are in units of the inverse
#' coefficient, so they carry the unit of y as well. The columns are
#' therefore scaled to unit variance (divisor n) and the response to unit
#' standard deviation here, and the coefficients are mapped back to the
#' original scale of x and y. Scores are the absolute coefficients at the
#' last spike penalty (the model SSLASSO reports). `converged` is `FALSE`
#' when the fit at that penalty used all `max.iter` iterations, the test
#' behind SSLASSO's own warning.
#' @noRd
#' @keywords internal
.fs_run_ss_lasso <- function(problem, tuning) {
  .fs_need_columns(ncol(problem$x), "ss_lasso")
  .fs_wd2_check_rule(tuning, c("map", "savs"))
  penalty <- tuning$penalty
  if (!is.character(penalty) || length(penalty) != 1L ||
      !penalty %in% c("adaptive", "separable")) {
    stop(call. = FALSE, "`penalty` must be \"adaptive\" or \"separable\".")
  }
  variance <- tuning$variance
  if (!is.character(variance) || length(variance) != 1L ||
      !variance %in% c("fixed", "unknown")) {
    stop(call. = FALSE, "`variance` must be \"fixed\" or \"unknown\".")
  }
  std <- .fs_d_standardise(problem$x)
  y_scale <- .fs_d_y_scale(problem)
  max_iter <- 500L  # the default of SSLASSO()
  fit <- SSLASSO::SSLASSO(std$x, .fs_d_standardise_y(problem),
    penalty = penalty, variance = variance, max.iter = max_iter)
  last <- ncol(fit$beta)
  beta <- as.vector(fit$beta[, last]) * y_scale / std$scale
  selected <- if (tuning$rule == "map") {
    which(beta != 0)
  } else {
    .fs_posterior_set("savs", beta = beta, x = problem$x, y_scale = y_scale)
  }
  list(selected = selected, scores = abs(beta), score_type = "ranking",
    estimates = beta, converged = fit$iter[[last]] < max_iter)
}


# ---- susieR ------------------------------------------------------------

#' Sum of single effects regression (susieR)
#'
#' Gaussian only (the help describes the model y = mu + X b + e). The
#' posterior gives inclusion probabilities and no draws, so "credible" is
#' not supported.
#' @noRd
#' @keywords internal
.fs_method_susie <- function() {
  fs_method(
    id = "susie",
    name = "Sum of single effects regression",
    run = .fs_run_susie,
    families = "gaussian",
    route = "whitened",
    output = "probability",
    backend = "susieR",
    # L = 10 and max_iter = 100 are the susie() defaults (the help says an L
    # above p is set to p)
    tuning = list(rule = "median", L = 10L, max_iter = 100L, q = 0.1)
  )
}


#' Fit susie and read its inclusion probabilities
#'
#' `pip` is the marginal posterior inclusion probability of each column;
#' coef() returns the intercept first, on the original scale of x.
#' `converged` is susie()'s own flag.
#' @noRd
#' @keywords internal
.fs_run_susie <- function(problem, tuning) {
  .fs_wd2_check_rule(tuning, c("median", "bfdr", "savs"))
  L <- .fs_wd2_check_count(tuning$L, "L", 1L)
  max_iter <- .fs_wd2_check_count(tuning$max_iter, "max_iter", 1L)
  fit <- susieR::susie(problem$x, problem$y, L = L, max_iter = max_iter)
  beta <- as.vector(stats::coef(fit))[-1L]
  out <- .fs_wd2_result(problem, tuning, as.vector(fit$pip), beta)
  out$converged <- isTRUE(fit$converged)
  out
}


# ---- BoomSpikeSlab -----------------------------------------------------

#' MCMC spike-and-slab regression (BoomSpikeSlab)
#'
#' lm.spike() (Gaussian), logit.spike() (binomial) and poisson.spike()
#' (Poisson), each with its default prior. The draws support every rule:
#' inclusion probabilities are the share of post-burn-in draws that are
#' non-zero.
#' @noRd
#' @keywords internal
.fs_method_spike_slab <- function() {
  fs_method(
    id = "spike_slab",
    name = "Spike-and-slab regression (BoomSpikeSlab)",
    run = .fs_run_spike_slab,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "probability",
    backend = "BoomSpikeSlab",
    # 2000 draws, the first quarter discarded; a few tenths of a second
    tuning = list(rule = "median", niter = 2000L, burnin = 0.25,
      level = 0.95, q = 0.1)
  )
}


#' Run the sampler and read the post-burn-in draws
#'
#' The first column of `beta` is the intercept and is dropped. Estimates
#' are the posterior means of the remaining columns (zeros in the spike
#' included). The default prior of the backend treats the intercept as one of
#' the coefficients, so the fit moves with the origin of the columns; they
#' are centred here, as is a Gaussian response, which leaves the coefficients
#' on their original scale.
#' @noRd
#' @keywords internal
.fs_run_spike_slab <- function(problem, tuning) {
  .fs_wd2_check_rule(tuning, c("median", "credible", "bfdr", "savs"))
  niter <- .fs_wd2_check_count(tuning$niter, "niter", 10L)
  burnin <- tuning$burnin
  if (!is.numeric(burnin) || length(burnin) != 1L || is.na(burnin) ||
      burnin < 0 || burnin >= 1) {
    stop(call. = FALSE, "`burnin` must be a single number from 0 to below 1.")
  }
  level <- tuning$level
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop(call. = FALSE, "`level` must be a single number between 0 and 1.")
  }
  d <- .fs_wd2_frame(problem)
  d[-1L] <- lapply(d[-1L], function(v) v - mean(v))
  if (problem$family == "gaussian") {
    d$y <- d$y - mean(d$y)
  }
  seed <- sample.int(.Machine$integer.max, 1L)
  fit <- switch(problem$family,
    gaussian = BoomSpikeSlab::lm.spike(y ~ ., niter = niter, data = d,
      seed = seed, ping = -1),
    binomial = BoomSpikeSlab::logit.spike(y ~ ., niter = niter, data = d,
      seed = seed, nthreads = 1L, ping = -1),
    poisson = BoomSpikeSlab::poisson.spike(y ~ ., niter = niter, data = d,
      seed = seed, nthreads = 1L, ping = -1))
  keep <- seq.int(floor(burnin * niter) + 1L, niter)
  draws <- fit$beta[keep, -1L, drop = FALSE]
  .fs_wd2_result(problem, tuning, pip = colMeans(draws != 0),
    beta = colMeans(draws), draws = draws)
}
