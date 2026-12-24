# fs_route3.R -- route 3, the working response: a Gaussian selection method
# lifted to binomial, Poisson and negative-binomial responses. A null GLMM
# (the intercept, any random-slope columns as fixed effects, and the
# problem's grouped random intercepts and slopes) is fitted once; the
# response is linearised round that fit as in penalised quasi-likelihood,
# giving a working response z and working weights w; the marginal covariance
# of z, diag(1 / w) + Z G Z', is whitened block by block with the whitener
# of route 2 (.fb_sel_whiten()); the whitened intercept is projected out;
# and the wrapped Gaussian method runs on what is left. The linearisation is
# one step round the null fit, not iterated to convergence, so the route is
# approximate.
#
# Breslow, N. E. and Clayton, D. G. (1993). Approximate inference in
# generalized linear mixed models. Journal of the American Statistical
# Association 88, 9-25 (as listed in the references of MASS::glmmPQL()).
# Schall, R. (1991). Estimation in generalized linear models with random
# effects. Biometrika 78, 719-727 (same source).
# Null fits: Bates, D., Maechler, M., Bolker, B. and Walker, S. (2015),
# Journal of Statistical Software 67(1), 1-48, doi:10.18637/jss.v067.i01;
# Brooks, M. E. et al. (2017), The R Journal 9(2), 378-400,
# doi:10.32614/RJ-2017-066 (both as printed by citation()).
#
# Signatures read from lme4 2.0.6: glmer(formula, data, family, control,
# start, verbose, nAGQ, ...), predict.merMod(object, newdata, newparams,
# re.form = NULL, ..., type = c("link", "response")), VarCorr(x, sigma, ...);
# glmmTMB 1.1.14: glmmTMB(formula, data, family, ...), nbinom2(link = "log"),
# predict.glmmTMB(object, ..., re.form = NULL, type = c("link", ...)),
# sigma.glmmTMB(object) returning theta of Var = mu (1 + mu / theta).

#' Lift a Gaussian selection method to non-Gaussian responses
#'
#' @description
#' Wraps a Gaussian selection method so that it runs on binomial, Poisson
#' and negative-binomial responses, with or without grouped random effects,
#' through a working response in the manner of penalised quasi-likelihood
#' (Breslow and Clayton 1993). The result is an approximation: it is marked
#' experimental and is never a default.
#'
#' @details
#' A null generalised linear mixed model is fitted once: an intercept, the
#' problem's random-slope columns as fixed effects, and a random intercept
#' and slopes across `groups` with an unstructured covariance `G`, by
#' `lme4::glmer()` for binomial (logit link) and Poisson (log link)
#' responses and by `glmmTMB::glmmTMB()` with `nbinom2()` for the negative
#' binomial; without groups, by `stats::glm()` or `glmmTMB::glmmTMB()`. With
#' `eta` the conditional linear predictor of that fit and `mu` its mean, the
#' working response and weights are
#' \deqn{z = \eta + (y - \mu) / \mu'(\eta), \qquad
#'   w = \mu'(\eta)^2 / V(\mu),}
#' the quantities of one iteratively reweighted least-squares step. The
#' working response is treated as Gaussian with covariance
#' \eqn{V = \mathrm{diag}(1 / w) + Z G Z^\top}, which is block-diagonal over
#' the groups; `z` and the columns of `x` are whitened by the Cholesky factor
#' of each block, the whitened intercept is projected out of both, and the
#' wrapped method is run on the whitened problem, which has a Gaussian
#' response and no random structure.
#'
#' Because the linearisation is taken once, round a fit that leaves out every
#' candidate column, the working response is accurate when the candidates
#' move the linear predictor little and degrades as their signal grows, and
#' penalised quasi-likelihood is known to be biased for binary responses with
#' small clusters. Error-rate claims of the wrapped method are therefore not
#' carried over (`controls` is `NA`).
#'
#' Estimates returned by the wrapped method are on the linear-predictor scale
#' of the original response, because whitening and projecting out the
#' intercept leave the coefficients of the candidate columns unchanged. They
#' are one-step estimates from the null fit, and for strong effects they lie
#' well short of the maximum-likelihood values.
#'
#' The result's `converged` is `FALSE` when the null fit did not converge,
#' because the working response is then taken round a fit that is not a
#' maximum; otherwise it is what the wrapped method reports.
#'
#' @param method An [fs_method()] or the identifier of a method listed by
#'   [fs_methods()]. It must fit Gaussian responses on the `"whitened"`
#'   route and require no random structure.
#'
#' @returns An object of class `fs_method`, with identifier
#'   `"<base id>_lift"`, route `"working_response"`, families `"binomial"`,
#'   `"poisson"` and `"negbin"`, carrying `"groups"` and `"slopes"`, maturity
#'   `"experimental"`, and the base method's output, backend (with `lme4` and
#'   `glmmTMB` added) and tuning.
#'
#' @references
#' Breslow, N. E. and Clayton, D. G. (1993). Approximate inference in
#' generalized linear mixed models. *Journal of the American Statistical
#' Association*, 88, 9-25.
#'
#' Schall, R. (1991). Estimation in generalized linear models with random
#' effects. *Biometrika*, 78, 719-727.
#'
#' @seealso [fs_select()] runs the lifted method, [fs_stabilise()] is the
#'   other wrapper.
#'
#' @examples
#' \donttest{
#' sim <- fs_design(n = 200L, p = 10L, n_true = 2L, r2 = 0.6,
#'   family = "binomial", n_groups = 20L, r2_group = 0.1, seed = 1L)
#' lifted <- fs_lift("forward_stepwise")
#' fs_select(sim, lifted, criterion = "BIC", seed = 1L)
#' }
#'
#' @export
fs_lift <- function(method) {
  base <- .fs_resolve_method(method)
  if (!"gaussian" %in% base$families) {
    stop(call. = FALSE, "Method `", base$id, "` does not fit Gaussian ",
      "responses, so it cannot be lifted to a working response.")
  }
  if (!identical(base$route, "whitened") || length(base$requires)) {
    stop(call. = FALSE, "Method `", base$id, "` is on the ", base$route,
      " route; only a method on the whitened route that requires no random ",
      "structure can be lifted.")
  }
  lifted <- fs_method(
    id = paste0(base$id, "_lift"),
    name = paste0("Working-response lift (approximate) of: ", base$name),
    run = function(problem, tuning) .fs_run_lift(base, problem, tuning),
    families = c("binomial", "poisson", "negbin"),
    route = "working_response",
    output = base$output,
    backend = unique(c(base$backend, "lme4", "glmmTMB")),
    tuning = base$tuning,
    carries = c("groups", "slopes"),
    maturity = "experimental"
  )
  .fs_with_base(lifted, base)
}


#' Run the base method on the whitened working-response problem
#' @noRd
#' @keywords internal
.fs_run_lift <- function(base, problem, tuning) {
  null <- .fs_lift_null(problem)
  lifted <- .fs_lift_problem(problem, null)
  out <- base$run(lifted, tuning)
  .check_fs_method_output(out, ncol(problem$x), base$id)
  if (!null$converged) {
    out$converged <- FALSE
  }
  out
}


#' The Gaussian, unstructured problem a lifted method hands its base
#' @noRd
#' @keywords internal
.fs_lift_problem <- function(problem, null = .fs_lift_null(problem)) {
  wr <- .fs_working_response(problem$y, null$eta, problem$family, null$theta)
  wh <- .fs_lift_whitener(wr$w, problem$groups, null$Z, null$G)

  # Whiten intercept, working response and candidates; project out the
  # whitened intercept --------------------------------------------------------
  m <- .fb_sel_whiten(wh, cbind(1, wr$z, problem$x))
  one <- m[, 1L]
  m <- m[, -1L, drop = FALSE]
  m <- m - outer(one, as.vector(crossprod(one, m)) / sum(one^2))
  x <- m[, -1L, drop = FALSE]
  colnames(x) <- colnames(problem$x)
  .new_fs_problem(y = m[, 1L], x = x, family = "gaussian", groups = NULL,
    slopes = NULL, relmat = NULL, meta = problem$meta)
}


#' The null fit: conditional linear predictor, random design and covariance
#'
#' Returns `eta`, `theta` (the negative-binomial size, NULL otherwise), and
#' for a grouped problem `Z` (an intercept column and the slope columns) and
#' `G`, the covariance of one group's random effects; both NULL otherwise.
#' `converged` is whether the backend reports that the fit converged.
#' @noRd
#' @keywords internal
.fs_lift_null <- function(problem) {
  family <- problem$family
  d <- data.frame(.y = problem$y)
  slopes <- problem$slopes
  s_names <- if (is.null(slopes)) character(0L) else
    paste0(".s", seq_along(slopes))
  for (k in seq_along(slopes)) {
    d[[s_names[[k]]]] <- problem$x[, slopes[[k]]]
  }
  fixed <- paste(c("1", s_names), collapse = " + ")
  grouped <- !is.null(problem$groups)
  rhs <- if (grouped) {
    d$.group <- problem$groups
    paste0(fixed, " + (", fixed, " | .group)")
  } else {
    fixed
  }
  f <- stats::as.formula(paste(".y ~", rhs))

  # The fit, by family and structure -------------------------------------------
  theta <- NULL
  if (family == "negbin") {
    fit <- glmmTMB::glmmTMB(f, data = d, family = glmmTMB::nbinom2())
    theta <- stats::sigma(fit)
  } else {
    fam <- switch(family, binomial = stats::binomial(),
      poisson = stats::poisson())
    fit <- if (grouped) {
      lme4::glmer(f, data = d, family = fam)
    } else {
      stats::glm(f, data = d, family = fam)
    }
  }
  eta <- as.numeric(stats::predict(fit, type = "link"))
  converged <- if (family == "negbin") {
    fit$fit$convergence == 0L && isTRUE(fit$sdr$pdHess)
  } else if (grouped) {
    .fs_mer_converged(fit)
  } else {
    isTRUE(fit$converged)
  }

  # Random design and covariance of a group's effects --------------------------
  Z <- NULL
  G <- NULL
  if (grouped) {
    vc <- if (family == "negbin") {
      glmmTMB::VarCorr(fit)$cond[[".group"]]
    } else {
      lme4::VarCorr(fit)[[".group"]]
    }
    q <- 1L + length(slopes)
    G <- matrix(as.numeric(vc), nrow = q, ncol = q)
    Z <- cbind(1, problem$x[, slopes, drop = FALSE])
  }
  list(eta = eta, theta = theta, Z = Z, G = G, converged = converged)
}


#' Working response and weights of one IRLS step at a linear predictor
#'
#' Logit link for the binomial, log link for the Poisson and the negative
#' binomial, whose variance is mu + mu^2 / theta.
#' @noRd
#' @keywords internal
.fs_working_response <- function(y, eta, family, theta = NULL) {
  if (family == "binomial") {
    mu <- stats::plogis(eta)
    deriv <- mu * (1 - mu)
    variance <- mu * (1 - mu)
  } else {
    mu <- exp(eta)
    deriv <- mu
    variance <- if (family == "negbin") mu + mu^2 / theta else mu
  }
  list(z = eta + (y - mu) / deriv, w = deriv^2 / variance, mu = mu)
}


#' The route 2 whitener for the covariance diag(1 / w) + Z G Z'
#'
#' One block per group, or one row per block without groups. Each factor is
#' the lower Cholesky factor of its block, so .fb_sel_whiten() applies its
#' inverse by a forward solve.
#' @noRd
#' @keywords internal
.fs_lift_whitener <- function(w, groups, Z, G) {
  n <- length(w)
  blocks <- if (is.null(groups)) {
    as.list(seq_len(n))
  } else {
    unname(split(seq_len(n), droplevels(groups)))
  }
  factors <- lapply(blocks, function(rows) {
    vb <- diag(1 / w[rows], nrow = length(rows))
    if (!is.null(G)) {
      zb <- Z[rows, , drop = FALSE]
      vb <- vb + zb %*% G %*% t(zb)
    }
    list(rows = rows, L = t(chol(vb)))
  })
  structure(
    list(
      builder = "block_cholesky",
      estimand = "point_estimate_covariance",
      n = n,
      block_factor = if (is.null(groups)) NULL else ".group",
      n_blocks = length(blocks),
      factors = factors,
      components = list(G = G)
    ),
    class = "fb_sel_whitener"
  )
}
