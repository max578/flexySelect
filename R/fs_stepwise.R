# fs_stepwise.R -- forward stepwise selection by an information criterion:
# from the intercept-only GLM, add at each step the column that lowers the
# criterion most, and stop when no column lowers it. The criterion is AIC
# (penalty 2 per parameter) or BIC (penalty log(n)), computed as
# stats::extractAIC() computes it for a glm, so the path is the one
# stats::step(direction = "forward") takes.

#' The forward stepwise method
#' @noRd
#' @keywords internal
.fs_method_forward <- function() {
  fs_method(
    id = "forward_stepwise",
    name = "Forward stepwise selection by AIC or BIC",
    run = .fs_run_forward,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    tuning = list(criterion = "AIC")
  )
}


#' Run forward stepwise selection
#'
#' Scores rank the columns by order of entry (the first to enter scores
#' highest) and are zero for columns that never entered. Estimates are the
#' slopes of the final model, zero for columns outside it. The path stops
#' before the model leaves fewer than one residual degree of freedom.
#' `converged` is what stats::glm.fit() reports for the final model.
#' @noRd
#' @keywords internal
.fs_run_forward <- function(problem, tuning) {
  criterion <- tuning$criterion
  if (!identical(criterion, "AIC") && !identical(criterion, "BIC")) {
    stop(call. = FALSE, "`criterion` must be \"AIC\" or \"BIC\".")
  }
  y <- problem$y
  x <- problem$x
  n <- length(y)
  p <- ncol(x)
  k <- if (criterion == "AIC") 2 else log(n)
  fam <- switch(problem$family,
    gaussian = stats::gaussian(),
    binomial = stats::binomial(),
    poisson = stats::poisson()
  )
  fit_ic <- function(cols) {
    fit <- stats::glm.fit(cbind(1, x[, cols, drop = FALSE]), y, family = fam)
    list(fit = fit, ic = fit$aic + (k - 2) * fit$rank)
  }

  # Add the best column while it lowers the criterion -------------------------
  entered <- integer(0L)
  current <- fit_ic(entered)
  while (length(entered) < min(p, n - 2L)) {
    pool <- setdiff(seq_len(p), entered)
    trials <- lapply(pool, function(j) fit_ic(c(entered, j)))
    ic <- vapply(trials, `[[`, numeric(1L), "ic")
    best <- which.min(ic)
    if (!length(best) || !(ic[[best]] < current$ic)) {
      break
    }
    entered <- c(entered, pool[[best]])
    current <- trials[[best]]
  }

  # Scores by order of entry, slopes of the final model -----------------------
  scores <- numeric(p)
  scores[entered] <- rev(seq_along(entered))
  estimates <- numeric(p)
  if (length(entered)) {
    slopes <- current$fit$coefficients[-1L]
    estimates[entered] <- ifelse(is.na(slopes), 0, slopes)
  }
  list(selected = entered, scores = scores, score_type = "ranking",
    estimates = estimates, converged = current$fit$converged)
}
