# fs_wavec_glmmpen.R -- penalised generalised linear mixed model selection
# by Monte Carlo expectation conditional minimisation, fitted by glmmPen.
#
# Tuning is glmmPen's own BIC-ICQ rule (selectControl(BIC_option = "BICq"),
# its default): the penalty is chosen over a grid of nlambda values by the
# BIC-ICQ criterion, on glmmPen's abbreviated two-stage grid search.
#
# Ibrahim, J. G., Zhu, H., Garcia, R. I. and Guo, R. (2011), Biometrics
#   67(2), 495-503, doi:10.1111/j.1541-0420.2010.01463.x (BIC-ICQ; the DOI
#   from the glmmPen help for glmmPen(), authors, volume and pages from the
#   Crossref record of that DOI).
# Breheny, P. and Huang, J. (2011), Annals of Applied Statistics 5(1),
#   232-253, doi:10.1214/10-AOAS388 (MCP and SCAD penalties, from the
#   glmmPen help for glmmPen()).
# Heiling, H., Rashid, N., Li, Q. and Ibrahim, J. (2024), glmmPen: High
#   Dimensional Penalized Generalized Linear Mixed Models (pGLMM), R package
#   version 1.5.4.8, doi:10.32614/CRAN.package.glmmPen (from
#   citation("glmmPen")).
#
# Signatures read from glmmPen 1.5.4.8: glmmPen(formula, data = NULL,
# family = "binomial", covar = NULL, offset = NULL, fixef_noPen = NULL,
# penalty = c("MCP", "SCAD", "lasso"), alpha = 1, gamma_penalty,
# optim_options = optimControl(), adapt_RW_options = adaptControl(),
# trace = 0, tuning_options = selectControl(), BICq_posterior = NULL,
# progress = TRUE, ...); selectControl(lambda0_seq = NULL, lambda1_seq =
# NULL, nlambda = 10, search, BIC_option, logLik_calc, lambda.min,
# pre_screen, lambda.min.presc); optimControl(var_restrictions, ..., sampler
# = c("stan", "random_walk", "independence"), ...). The help gives the
# binomial, Gaussian and Poisson families with canonical links only, one
# grouping factor, and no relationship matrix, so `carries` is groups and
# slopes. The fixed effects are in the `fixef` element of the fitted object.
#
# Random structure. The problem's grouped intercept, and any random slopes,
# go into the formula as (1 + slopes | group), and the random effects are
# left unpenalised: selectControl(lambda1_seq = 0) sets the random-effect
# penalty to zero throughout, so only the fixed effects are penalised
# (glmmPen's help gives this penalty as `lambda1`, applied to the random
# effect covariance). Only fixed effects are scored.
#
# Randomness. The default sampler is "random_walk", the Metropolis-within-
# Gibbs sampler, which draws from R's own stream, so a run under one seed
# repeats; glmmPen's default Stan sampler keeps a separate seed.
#
# glmmPen keeps the BIC-ICQ posterior draws in a file-backed matrix. The
# runner gives it a fresh temporary file each call and removes the file
# afterwards, so no file is left in the working directory.
#
# glmmPen needs a random effect to fit, so `requires` is groups and a
# problem without them is declined before the runner is called.

#' The penalised mixed model method, tuned by BIC-ICQ
#' @noRd
#' @keywords internal
.fs_method_glmm_pen <- function() {
  fs_method(
    id = "glmm_pen",
    name = "Penalised generalised linear mixed model (glmmPen)",
    run = .fs_run_glmm_pen,
    families = c("gaussian", "binomial", "poisson"),
    route = "native",
    output = "ranking",
    backend = "glmmPen",
    tuning = list(penalty = "MCP", nlambda = 10L, sampler = "random_walk"),
    carries = c("groups", "slopes"),
    requires = "groups"
  )
}


#' Run glmmPen with BIC-ICQ selection and an unpenalised random structure
#' @noRd
#' @keywords internal
.fs_run_glmm_pen <- function(problem, tuning) {
  penalty <- tuning$penalty
  if (!is.character(penalty) || length(penalty) != 1L ||
      !penalty %in% c("MCP", "SCAD", "lasso")) {
    stop(call. = FALSE, "`penalty` must be \"MCP\", \"SCAD\" or \"lasso\".")
  }
  nlambda <- tuning$nlambda
  if (!is.numeric(nlambda) || length(nlambda) != 1L || is.na(nlambda) ||
      nlambda != round(nlambda) || nlambda < 2) {
    stop(call. = FALSE, "`nlambda` must be a single whole number of at least 2.")
  }
  sampler <- tuning$sampler
  if (!is.character(sampler) || length(sampler) != 1L ||
      !sampler %in% c("stan", "random_walk", "independence")) {
    stop(call. = FALSE,
      "`sampler` must be \"stan\", \"random_walk\" or \"independence\".")
  }
  p <- ncol(problem$x)
  dat <- .fs_glmm_pen_data(problem)
  post <- tempfile("glmmpen_bicq_")
  on.exit(unlink(paste0(post, c(".bin", ".desc"))), add = TRUE)
  fit <- glmmPen::glmmPen(
    .fs_glmm_pen_formula(problem), data = dat, family = problem$family,
    penalty = penalty,
    optim_options = glmmPen::optimControl(sampler = sampler),
    tuning_options = glmmPen::selectControl(lambda1_seq = 0,
      nlambda = as.integer(nlambda)),
    BICq_posterior = post, progress = FALSE)
  # The first fixed coefficient is the intercept; the rest follow the
  # columns of x, on the linear-predictor scale.
  beta <- as.numeric(fit$fixef)[-1L]
  if (length(beta) != p) {
    stop(call. = FALSE, "glmmPen returned ", length(beta),
      " fixed slopes for ", p, " columns.")
  }
  list(selected = which(beta != 0), scores = abs(beta),
    score_type = "ranking", estimates = beta,
    converged = .fs_glmm_pen_converged(fit))
}


#' Whether the returned glmmPen fit converged
#'
#' glmmPen 1.5.4.8 (fit_dat()) sets the fit's `warnings` in four cases: its
#' EM loop ended without convergence, the coefficients diverged, they
#' contained missing values, or the random intercept variance became too
#' small. pglmmObj keeps the text in `optinfo$warnings`, which is NULL
#' otherwise, so any text there is a failed fit. The `Converged` column of `results_optim` is not
#' used: under the default abbreviated search its minimum-BIC row can come
#' from the first stage while the returned fit is the best of the second.
#' @noRd
#' @keywords internal
.fs_glmm_pen_converged <- function(fit) {
  !any(nzchar(fit$optinfo$warnings))
}


#' The data frame glmmPen reads: response v0, columns v1..vp, group g
#' @noRd
#' @keywords internal
.fs_glmm_pen_data <- function(problem) {
  dat <- data.frame(problem$y, problem$x, problem$groups)
  names(dat) <- c("v0", paste0("v", seq_len(ncol(problem$x))), "g")
  dat
}


#' The model formula: all columns as fixed effects, the grouped intercept
#' and any random slopes as the random part
#' @noRd
#' @keywords internal
.fs_glmm_pen_formula <- function(problem) {
  fixed <- paste0("v", seq_len(ncol(problem$x)))
  # Index a name vector rather than paste a prefix: paste0("v", integer(0))
  # is "v", which put a column that does not exist into the random part.
  slope_cols <- fixed[match(problem$slopes, colnames(problem$x))]
  random <- paste0("(", paste(c("1", slope_cols), collapse = " + "), " | g)")
  stats::as.formula(paste("v0 ~", paste(fixed, collapse = " + "), "+", random))
}
