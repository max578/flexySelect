# fs_causal_selectors.R -- selectors of adjustment covariates for the effect
# of a treatment. They read the treatment from the problem's one protected
# column and select among the candidates, for a Gaussian response without
# random effects.
#
# Belloni, A., Chernozhukov, V. and Hansen, C. (2014), Inference on treatment
# effects after selection among high-dimensional controls, The Review of
# Economic Studies 81(2), 608-650, doi:10.1093/restud/rdt044. Taken from it:
#   * Section 2.4: the union of the columns a lasso of the treatment selects
#     and the columns a lasso of the response selects. Both regress on the
#     candidates alone, so the response lasso leaves the treatment out.
#   * Equations (2.11) and (2.12): the lasso objective
#     mean((y - x b)^2) + (lambda / n) sum_j l_j |b_j| and its penalty
#     lambda = 2 c sqrt(n) qnorm(1 - gamma / (2 p)).
#   * Appendix A, Algorithm 1: the loadings l_j, iterated with least-squares
#     residuals on the selected columns, with c = 1.1 and gamma = 0.05. At
#     most five iterations are run, as in the paper's simulations (footnote
#     18).
# The paper leaves the initial set of Algorithm 1 open. It is the five columns
# most correlated with the regressed variable, as in 'hdm' 0.3.2 (Chernozhukov,
# Hansen and Spindler). From the intercept alone the first penalty can be so
# large that nothing is ever selected, and Table 1 of the paper, first cell,
# is then not reproduced.
#
# glmnet minimises sum((y - x b)^2) / (2 n) + lambda sum_j |b_j|.

#' The post-double-selection method
#'
#' Scores are the larger of a column's two absolute lasso coefficients, in
#' standard-deviation units of the column and of the regressed variable.
#' @noRd
#' @keywords internal
.fs_method_post_double <- function() {
  fs_method(
    id = "post_double",
    name = "Post-double-selection lasso",
    run = .fs_on_varying(.fs_run_post_double),
    families = "gaussian",
    route = "whitened",
    output = "ranking",
    backend = "glmnet",
    tuning = list(c = 1.1, gamma = 0.05, iterations = 5L),
    protects = TRUE
  )
}


#' The treatment of a problem: its one protected column
#' @noRd
#' @keywords internal
.fs_treatment <- function(problem, id) {
  k <- if (is.null(problem$protect)) 0L else ncol(problem$protect)
  if (k != 1L) {
    stop(.fb_refusal_condition(
      "selection_method_treatment_undefined",
      paste0("fs_select(): method `", id, "` reads the treatment from the ",
        "one protected column of the fs_problem, and this problem has ", k,
        ". Give the treatment as `protect` in fs_problem().")
    ))
  }
  d <- problem$protect[, 1L]
  if (all(d == d[[1L]])) {
    stop(call. = FALSE, "The treatment `", colnames(problem$protect),
      "` holds a single value, so it has no effect to adjust for.")
  }
  unname(d)
}


#' Check the tuning of post-double-selection
#' @noRd
#' @keywords internal
.fs_post_double_check <- function(tuning) {
  is_number <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!is_number(tuning$c) || tuning$c <= 0) {
    stop(call. = FALSE, "`c` must be a single positive number.")
  }
  if (!is_number(tuning$gamma) || tuning$gamma <= 0 || tuning$gamma >= 1) {
    stop(call. = FALSE, "`gamma` must be a single number between 0 and 1.")
  }
  k <- tuning$iterations
  if (!is_number(k) || k != round(k) || k < 1) {
    stop(call. = FALSE,
      "`iterations` must be a single whole number of at least 1.")
  }
  invisible(NULL)
}


#' Run post-double-selection
#' @noRd
#' @keywords internal
.fs_run_post_double <- function(problem, tuning) {
  d <- .fs_treatment(problem, "post_double")
  .fs_post_double_check(tuning)
  x <- .fs_d_standardise(problem$x)$x
  strength <- lapply(list(d, problem$y), function(v) {
    v <- .fs_d_standardise(cbind(v))$x[, 1L]
    abs(.fs_plugin_lasso(x, v, tuning$c, tuning$gamma, tuning$iterations))
  })
  scores <- do.call(pmax, strength)
  list(selected = which(scores > 0), scores = scores, score_type = "ranking")
}


#' The lasso with the plug-in penalty and iterated loadings
#'
#' `x` has standardised columns and `y` mean zero. The first loadings come
#' from the residuals on the five columns most correlated with `y`, or from
#' `y` where those columns reproduce it. Returns the coefficients under
#' the last loadings. The loadings depend on the fit only through the
#' selected columns, so they settle once the selection repeats. A selection
#' that reproduces `y` leaves no residual to estimate the loadings from, and
#' is returned as it stands.
#' @noRd
#' @keywords internal
.fs_plugin_lasso <- function(x, y, c, gamma, iterations) {
  n <- nrow(x)
  lambda <- 2 * c * sqrt(n) *
    stats::qnorm(gamma / (2 * ncol(x)), lower.tail = FALSE)
  loadings_of <- function(e) sqrt(drop(crossprod(x^2, e^2)) / n)
  first <- order(-abs(drop(crossprod(x, y))))
  first <- first[seq_len(min(5L, ncol(x), n - 2L))]
  e <- stats::lm.fit(x[, first, drop = FALSE], y)$residuals
  if (max(abs(e)) <= 1e-8 * max(abs(y))) {
    e <- y
  }
  loadings <- loadings_of(e)
  beta <- .fs_loaded_lasso(x, y, lambda, loadings)

  for (k in seq_len(iterations)) {
    kept <- which(beta != 0)
    if (length(kept) >= n - 1L) {
      stop(call. = FALSE, "The lasso kept ", length(kept), " columns on ", n,
        " rows, which leaves no residual to estimate its penalty from.")
    }
    e <- if (length(kept)) {
      stats::lm.fit(x[, kept, drop = FALSE], y)$residuals
    } else {
      y
    }
    if (max(abs(e)) <= 1e-8 * max(abs(y))) {
      break
    }
    updated <- loadings_of(e) * sqrt(n / (n - length(kept)))
    settled <- max(abs(updated - loadings)) <= 1e-8 * max(loadings)
    loadings <- updated
    if (settled) {
      break
    }
    beta <- .fs_loaded_lasso(x, y, lambda, loadings)
  }
  beta
}


#' Minimise mean((y - x b)^2) + (lambda / n) sum_j loadings_j |b_j|
#'
#' Dividing a column by its relative loading turns the weighted penalty into
#' an equal one, and half the objective is then glmnet's at penalty
#' `lambda * mean(loadings) / (2 n)`.
#' @noRd
#' @keywords internal
.fs_loaded_lasso <- function(x, y, lambda, loadings) {
  weight <- loadings / mean(loadings)
  # glmnet needs two columns, so a column of zeros is added
  scaled <- cbind(sweep(x, 2L, weight, "/"), 0)
  beta <- .fb_sel_glmnet_fit(scaled, y, alpha = 1,
    lambda = lambda * mean(loadings) / (2 * nrow(x)), thresh = 1e-14,
    maxit = 1e6)
  unname(beta)[seq_along(weight)] / weight
}


#' The outcome-adaptive lasso method
#'
#' Shortreed, S. M. and Ertefaie, A. (2017), Outcome-adaptive lasso: Variable
#' selection for causal inference, Biometrics 73(4), 1111-1122,
#' doi:10.1111/biom.12679. A logistic lasso of a two-valued treatment, each
#' candidate penalised by `lambda * abs(b)^-gamma`, with `b` its
#' least-squares coefficient in the response model beside the treatment
#' (equation 3). `lambda` is `n^a` for each `a` in `powers`, `gamma` solves
#' `lambda * n^(gamma / 2 - 1) = n^rate`, and the `lambda` with the smallest
#' weighted absolute mean difference between the arms is kept (Section 3.1).
#' The defaults are the values of Section 4.1.
#'
#' The authors' code (online supplement) differs in three ways. Its solver,
#' the archived package 'lqa', smooths the penalty near zero, so a column the
#' lasso drops keeps a small coefficient. 'lqa' scales columns to unit length,
#' which makes the same `lambda` heavier by `sqrt(n - 1)`. The code also tries
#' the power -2, which the paper does not list. This method follows the
#' paper's equations.
#'
#' Scores are the absolute coefficients of the treatment model, in log odds
#' per standard deviation of the column.
#' @noRd
#' @keywords internal
.fs_method_outcome_adaptive_lasso <- function() {
  fs_method(
    id = "outcome_adaptive_lasso",
    name = "Outcome-adaptive lasso",
    run = .fs_on_varying(.fs_run_outcome_adaptive_lasso),
    families = "gaussian",
    route = "whitened",
    output = "ranking",
    backend = "glmnet",
    tuning = list(powers = c(-10, -5, -1, -0.75, -0.5, -0.25, 0.25, 0.49),
      rate = 2),
    protects = TRUE
  )
}


#' A two-valued treatment as 0 and 1, the larger value as 1
#' @noRd
#' @keywords internal
.fs_two_valued <- function(d, id) {
  values <- sort(unique(d))
  if (length(values) != 2L) {
    stop(.fb_refusal_condition(
      "selection_method_treatment_not_two_valued",
      paste0("fs_select(): method `", id, "` models a treatment with two ",
        "values, and this one has ", length(values), ".")
    ))
  }
  as.numeric(d == values[[2L]])
}


#' Check the tuning of the outcome-adaptive lasso
#' @noRd
#' @keywords internal
.fs_outcome_adaptive_check <- function(tuning) {
  powers <- tuning$powers
  if (!is.numeric(powers) || !length(powers) || any(!is.finite(powers))) {
    stop(call. = FALSE, "`powers` must be one or more finite numbers.")
  }
  rate <- tuning$rate
  if (!is.numeric(rate) || length(rate) != 1L || !is.finite(rate) ||
      rate <= max(powers) - 0.5) {
    stop(call. = FALSE, "`rate` must be a single number above ",
      "`max(powers) - 0.5`, so that every weight exponent exceeds 1.")
  }
  invisible(NULL)
}


#' Run the outcome-adaptive lasso
#' @noRd
#' @keywords internal
.fs_run_outcome_adaptive_lasso <- function(problem, tuning) {
  id <- "outcome_adaptive_lasso"
  a <- .fs_two_valued(.fs_treatment(problem, id), id)
  .fs_outcome_adaptive_check(tuning)
  x <- .fs_d_standardise(problem$x)$x
  strength <- .fs_outcome_strength(x, problem$y, a, id)

  n <- nrow(x)
  best <- list(imbalance = Inf)
  for (power in tuning$powers) {
    gamma <- 2 * (tuning$rate + 1 - power)
    # Per observation, and in logs: the weights span hundreds of decades
    penalty <- exp((power - 1) * log(n) - gamma * log(strength))
    fit <- .fs_logistic_treatment(x, a, penalty)
    if (is.null(fit)) {
      next
    }
    imbalance <- .fs_weighted_imbalance(x, a, fit$propensity, strength)
    if (is.finite(imbalance) && imbalance < best$imbalance) {
      best <- list(imbalance = imbalance, alpha = fit$alpha)
    }
  }
  if (is.null(best$alpha)) {
    stop(call. = FALSE, "The treatment model did not converge at any ",
      "penalty. The candidates may separate the two treatment groups.")
  }
  scores <- abs(best$alpha)
  # Coefficients below 1e-8 count as zero, the tolerance of Section 4.1
  list(selected = which(scores > 1e-8), scores = scores,
    score_type = "ranking")
}


#' Absolute least-squares coefficients of the response on the candidates,
#' beside the treatment
#' @noRd
#' @keywords internal
.fs_outcome_strength <- function(x, y, a, id) {
  n <- nrow(x)
  p <- ncol(x)
  if (n <= p + 2L) {
    stop(.fb_refusal_condition(
      "selection_method_rows_too_few",
      paste0("fs_select(): method `", id, "` fits the response on all ", p,
        " candidates unpenalised, which needs at least ", p + 3L,
        " rows, and the problem has ", n, ".")
    ))
  }
  fit <- stats::lm.fit(cbind(1, a, x), y)
  if (fit$rank < p + 2L) {
    aliased <- names(which(is.na(fit$coefficients)))
    stop(call. = FALSE, "The response model cannot estimate every ",
      "candidate: ", paste0("`", aliased, "`", collapse = ", "),
      if (length(aliased) == 1L) " is a" else " are",
      " linear combination", if (length(aliased) == 1L) "" else "s",
      " of the treatment and the other columns. Drop the redundant columns.")
  }
  abs(unname(fit$coefficients[-(1:2)]))
}


#' The logistic lasso of a treatment under one penalty per column
#'
#' Minimises the mean negative log-likelihood plus `sum(penalty * abs(b))`,
#' the intercept unpenalised. The derivative of the likelihood part in one
#' coefficient is at most the column's mean absolute value, so a column with
#' a penalty of at least that has coefficient zero and is left out of the
#' fit. The other penalties are then of ordinary size. Returns NULL when
#' glmnet does not converge.
#' @noRd
#' @keywords internal
.fs_logistic_treatment <- function(x, a, penalty) {
  n <- nrow(x)
  alpha <- numeric(ncol(x))
  active <- which(penalty < colMeans(abs(x)))
  if (!length(active)) {
    return(list(alpha = alpha, propensity = rep(mean(a), n)))
  }
  # glmnet needs two columns, so a column of zeros is added. It rescales the
  # weights to sum to their number, which these already do.
  own <- c(penalty[active], mean(penalty[active]))
  arguments <- list(x = cbind(x[, active, drop = FALSE], 0), y = a,
    family = "binomial", lambda = mean(own),
    penalty.factor = if (all(own == 0)) own + 1 else own / mean(own),
    standardize = FALSE)
  if ("control" %in% names(formals(glmnet::glmnet))) {
    arguments$control <- list(thresh = 1e-12, maxit = 1e6)
  } else {
    arguments$thresh <- 1e-12
    arguments$maxit <- 1e6
  }
  fit <- do.call(glmnet::glmnet, arguments)
  if (fit$jerr != 0L) {
    return(NULL)
  }
  alpha[active] <- as.matrix(fit$beta)[seq_along(active), 1L]
  list(alpha = alpha,
    propensity = stats::plogis(drop(fit$a0 + x %*% alpha)))
}


#' The weighted absolute mean difference between the arms
#'
#' Inverse-probability weighted means of each column in the two arms, their
#' absolute differences summed with weights `strength`.
#' @noRd
#' @keywords internal
.fs_weighted_imbalance <- function(x, a, propensity, strength) {
  w1 <- a / propensity
  w0 <- (1 - a) / (1 - propensity)
  gap <- drop(crossprod(x, w1)) / sum(w1) - drop(crossprod(x, w0)) / sum(w0)
  sum(strength * abs(gap))
}
