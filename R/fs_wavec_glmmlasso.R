# fs_wavec_glmmlasso.R -- L1-penalised generalised linear mixed model
# selection with glmmLasso, fitted natively: the grouped intercept and the
# random slopes of the problem go into the `rnd` list, the penalty falls on
# the fixed effects only, and the penalty lambda is chosen over a grid by BIC.
#
# The grid-by-BIC rule is the package's own: the glmmLasso demo
# ("glmmLasso-soccer", "First Simple Method") fits a decreasing grid of
# lambda values and takes the one with the smallest `$bic`, which the help
# defines as -2 log-likelihood plus log(n) times the fixed non-zero
# coefficients and the random-effect covariance parameters.
#
# Groll, A. and Tutz, G. (2014), Variable selection for generalized linear
# mixed models by L1-penalized estimation. Statistics and Computing 24(2),
# 137-154 (reference printed in help("glmmLasso", package = "glmmLasso")).
#
# Read from glmmLasso 1.6.4: glmmLasso(fix, rnd, data, lambda, family =
# gaussian(link = "identity"), switch.NR = FALSE, final.re = FALSE, control =
# list()). A missing `family` fits a linear mixed model, so Gaussian problems
# leave it out. `rnd = NULL` fits no random effect. The help does not take a
# relationship matrix, so `relmat` is not carried.

#' The glmmLasso method: L1-penalised GLMM, lambda by BIC over a grid
#' @noRd
#' @keywords internal
.fs_method_glmm_lasso <- function() {
  fs_method(
    id = "glmm_lasso",
    name = "L1-penalised generalised linear mixed model (glmmLasso)",
    run = .fs_run_glmm_lasso,
    families = c("gaussian", "binomial", "poisson"),
    route = "native",
    output = "ranking",
    backend = "glmmLasso",
    tuning = list(n_lambda = 30L),
    carries = c("groups", "slopes")
  )
}


#' Run glmmLasso over a lambda grid and keep the BIC-best fit
#'
#' Scores are the absolute fixed-effect coefficients at the chosen lambda, on
#' the original scale. Random effects are never read.
#'
#' The columns are centred and scaled here (divisor n, the scaling glmmLasso
#' applies itself) and glmmLasso is told not to, because with a random slope
#' it standardises the fixed columns but warns that the slopes are not
#' standardised back. The fits are identical; the coefficients are divided
#' by the column scale afterwards.
#'
#' With no random effect and a binomial or Poisson response, glmmLasso stops
#' with "missing value where TRUE/FALSE needed" at a lambda that empties the
#' model. That one error is taken to be the empty model, whose BIC is the
#' ordinary BIC of the intercept-only GLM (glmmLasso's own BIC equals the
#' ordinary BIC when there is no random effect). Any other error passes.
#' @noRd
#' @keywords internal
.fs_run_glmm_lasso <- function(problem, tuning) {
  n_lambda <- tuning$n_lambda
  if (!is.numeric(n_lambda) || length(n_lambda) != 1L || is.na(n_lambda) ||
      n_lambda != round(n_lambda) || n_lambda < 2) {
    stop(call. = FALSE, "`n_lambda` must be a single whole number of at ",
      "least 2.")
  }
  x <- problem$x
  n <- nrow(x)
  p <- ncol(x)
  centre <- colMeans(x)
  scale_x <- sqrt(colMeans(sweep(x, 2L, centre)^2))
  if (any(scale_x == 0)) {
    stop(call. = FALSE, "glmm_lasso needs every column of `x` to vary.")
  }
  xs <- sweep(sweep(x, 2L, centre), 2L, scale_x, "/")
  vars <- paste0("v", seq_len(p))
  dat <- data.frame(y = problem$y, xs, check.names = FALSE)
  names(dat) <- c("y", vars)
  fix <- stats::as.formula(paste("y ~", paste(vars, collapse = " + ")))

  # The random part: the problem's groups, with a random slope per column in
  # `slopes`. Both are fitted, so both are declared in `carries`.
  rnd <- NULL
  if (!is.null(problem$groups)) {
    dat$g <- problem$groups
    slope_vars <- vars[match(problem$slopes, colnames(x))]
    rnd <- list(g = stats::as.formula(
      paste("~", paste(c("1", slope_vars), collapse = " + "))
    ))
  }
  fam <- switch(problem$family, gaussian = stats::gaussian(),
    binomial = stats::binomial(), poisson = stats::poisson())

  # Grid: from a lambda that empties the model in practice (twice the largest
  # absolute score of the standardised columns) down to zero, as in the demo.
  score0 <- abs(crossprod(xs, problem$y - mean(problem$y)))
  lambda <- seq(2 * max(score0), 0, length.out = as.integer(n_lambda))

  bic <- rep(Inf, length(lambda))
  coefs <- matrix(0, nrow = length(lambda), ncol = p)
  for (j in seq_along(lambda)) {
    args <- list(fix = fix, rnd = rnd, data = dat, lambda = lambda[[j]],
      control = list(center = FALSE, standardize = FALSE))
    if (problem$family != "gaussian") {
      args$family <- fam
    }
    fit <- tryCatch(
      do.call(glmmLasso::glmmLasso, args),
      error = function(e) {
        if (is.null(rnd) &&
            grepl("missing value where TRUE/FALSE needed",
              conditionMessage(e), fixed = TRUE)) {
          return(NULL)
        }
        stop(e)
      }
    )
    if (is.null(fit)) {
      bic[[j]] <- stats::BIC(stats::glm(problem$y ~ 1, family = fam))
    } else {
      b <- as.numeric(fit$bic)
      if (length(b) == 1L && is.finite(b)) {
        bic[[j]] <- b
      }
      coefs[j, ] <- fit$coefficients[vars] / scale_x
    }
  }
  if (!any(is.finite(bic))) {
    stop(call. = FALSE, "glmmLasso returned no finite BIC on the lambda grid.")
  }
  beta <- coefs[which.min(bic), ]
  list(selected = which(beta != 0), scores = abs(beta),
    score_type = "ranking", estimates = beta)
}
