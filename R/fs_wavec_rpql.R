# fs_wavec_rpql.R -- regularised penalised quasi-likelihood (rpql): joint
# selection in generalised linear mixed models by adding a penalty to the
# PQL loss, here on the fixed effects only.
#
# Hui, F.K.C., Mueller, S. and Welsh, A.H. (2017) Joint Selection in Mixed
# Models using Regularized PQL. Journal of the American Statistical
# Association, 112, 1323-1333. (Reference as printed by citation("rpql").)
#
# Backend read: rpql 0.8.3 (rpql::rpqlseq, rpql::build.start.fit,
# rpql::nb2) and lme4 2.0.6 (the saturated fit that supplies the adaptive
# weights).
#
# Penalty. The adaptive lasso ("adl"), which the rpql help recommends: the
# weights come from the saturated GLMM fitted by lme4 (exponent `gamma`,
# default 2, as in the help examples). A plain lasso path kept many weak
# false columns under the information criteria in a trial on simulated
# designs; the adaptive weights did not, so the adaptive lasso is the
# default and the only penalty offered.
#
# Tuning rule. rpqlseq() fits a path over `lambda` and returns the best fit
# under each of its six information criteria. `ic = "bic"` (default) takes
# the BIC-type criterion with penalty log(n) per non-zero fixed coefficient
# and log(n) per non-zero element of each random-effect covariance matrix,
# the combination the help says lme4 uses. The other criteria are "aic",
# "bic_clusters" (log of the number of clusters on the covariance part) and
# "hybrid2", "hybrid1", "hybrid05" (log(n) on the fixed part, 2, 1 or 0.5
# per random-effect coefficient). The random structure is never penalised,
# so its part of every criterion is the same at every lambda and the five
# criteria other than "aic" pick the same lambda except through that
# constant; BIC is the default for its log(n) fixed-effect penalty.
#
# Random structure. The runner fits what the problem states and leaves it
# unpenalised: lambda's second column is 0 and the random-effect adaptive
# weights are 0 (the rpql help: a weight of zero means no penalty). The
# grouped intercept is one random-intercept block on `groups`; with
# `slopes`, the same block carries a random slope on each named column, with
# an unstructured covariance, as in the lme4 fit that supplies the weights.
# `relmat` is not carried: rpql takes only independent clusters, so a
# relationship matrix has no route into it. `requires` is groups, so a
# problem with no groups is declined before the runner is called: the method
# fits a mixed model, and lme4 cannot fit one random intercept on a single
# level.
#
# Where the backend does not allow it: a column that is both a fixed effect
# and a random slope is penalised as a fixed effect while its random slope
# is not, so rpql can keep the random slope and drop the fixed slope (the
# "pure random effect" case the help warns about). The runner does not
# prevent it.
#
# Scaling. Columns of x are standardised, and a Gaussian response is
# divided by its standard deviation, as the help asks. Estimates are mapped
# back to the original scale of `x` and `y`. For non-Gaussian responses the
# PQL estimates are biased in finite samples (the help says so); the
# selection is the product, and estimates are the PQL values on the
# linear-predictor scale.
#
# Scores are the absolute coefficients at the chosen lambda on the original
# scale; estimates are the coefficients, zero for columns not selected.

#' The rpql method
#' @noRd
#' @keywords internal
.fs_method_rpql <- function() {
  fs_method(
    id = "rpql",
    name = "Regularised PQL (adaptive lasso) for GLMMs",
    run = .fs_run_rpql,
    families = c("gaussian", "binomial", "poisson", "negbin"),
    route = "native",
    output = "ranking",
    backend = c("rpql", "lme4"),
    tuning = list(ic = "bic", gamma = 2, n_lambda = 40L,
      lambda_range = c(1e-6, 10)),
    carries = c("groups", "slopes"),
    requires = "groups"
  )
}


#' Run rpql: adaptive-lasso path over lambda, best fit by information criterion
#' @noRd
#' @keywords internal
.fs_run_rpql <- function(problem, tuning) {
  ics <- c(aic = 1L, bic_clusters = 2L, bic = 3L, hybrid2 = 4L,
    hybrid1 = 5L, hybrid05 = 6L)
  ic <- tuning$ic
  if (!is.character(ic) || length(ic) != 1L || !ic %in% names(ics)) {
    stop(call. = FALSE, "`ic` must be one of ",
      paste0("\"", names(ics), "\"", collapse = ", "), ".")
  }
  gamma <- tuning$gamma
  if (!is.numeric(gamma) || length(gamma) != 1L || !is.finite(gamma) ||
      gamma <= 0) {
    stop(call. = FALSE, "`gamma` must be a single positive number.")
  }
  n_lambda <- tuning$n_lambda
  if (!is.numeric(n_lambda) || length(n_lambda) != 1L || !is.finite(n_lambda) ||
      n_lambda < 2 || n_lambda != round(n_lambda)) {
    stop(call. = FALSE, "`n_lambda` must be a whole number of at least 2.")
  }
  rng <- tuning$lambda_range
  if (!is.numeric(rng) || length(rng) != 2L || anyNA(rng) || rng[[1L]] <= 0 ||
      rng[[2L]] <= rng[[1L]]) {
    stop(call. = FALSE, "`lambda_range` must be two numbers, 0 < low < high.")
  }

  n <- length(problem$y)
  p <- ncol(problem$x)
  sx <- apply(problem$x, 2L, stats::sd)
  if (any(sx == 0)) {
    stop(call. = FALSE, "A column of `x` is constant, so it cannot be ",
      "standardised.")
  }
  x <- sweep(sweep(problem$x, 2L, colMeans(problem$x)), 2L, sx, "/")
  gaussian <- problem$family == "gaussian"
  sy <- if (gaussian) stats::sd(problem$y) else 1
  y <- problem$y / sy

  # Random-effect blocks and the saturated lme4 fit that gives the weights ---
  g <- as.integer(factor(problem$groups))
  z <- matrix(1, nrow = n, ncol = 1L)
  if (!is.null(problem$slopes)) {
    z <- cbind(1, x[, problem$slopes, drop = FALSE])
  }
  xmat <- unname(cbind(1, x))
  zmat <- unname(z)
  fam <- switch(problem$family,
    gaussian = stats::gaussian(),
    binomial = stats::binomial(),
    poisson = stats::poisson(),
    negbin = rpql::nb2()
  )
  dat <- data.frame(y = y, g = g)
  sat <- switch(problem$family,
    gaussian = lme4::lmer(y ~ xmat - 1 + (zmat - 1 | g), data = dat),
    binomial = lme4::glmer(y ~ xmat - 1 + (zmat - 1 | g), data = dat,
      family = stats::binomial()),
    poisson = lme4::glmer(y ~ xmat - 1 + (zmat - 1 | g), data = dat,
      family = stats::poisson()),
    negbin = lme4::glmer.nb(y ~ xmat - 1 + (zmat - 1 | g), data = dat)
  )
  start <- rpql::build.start.fit(sat, gamma = c(gamma, gamma))
  start$pen.weights$random[[1L]] <- rep(0, ncol(zmat))

  # The path and the chosen fit -----------------------------------------------
  lambda <- cbind(exp(seq(log(rng[[1L]]), log(rng[[2L]]),
    length.out = n_lambda)), 0)
  # rpqlseq() sends one message "Onto k" per lambda; any other passes
  fit <- withCallingHandlers(
    rpql::rpqlseq(y = y, X = xmat, Z = list(zmat), id = list(g),
      family = fam, lambda = lambda, pen.type = "adl",
      pen.weights = start$pen.weights, start = start),
    message = function(m) {
      if (grepl("^Onto [0-9]+", conditionMessage(m))) {
        invokeRestart("muffleMessage")
      }
    }
  )
  best <- fit$best.fits[[ics[[ic]]]]

  # Fixed effects only: drop the intercept column, undo the standardising -----
  est <- unname(best$fixef[-1L]) * sy / sx
  est[!(seq_len(p) + 1L) %in% best$nonzero.fixef] <- 0
  list(selected = which(est != 0), scores = abs(est), score_type = "ranking",
    estimates = est)
}
