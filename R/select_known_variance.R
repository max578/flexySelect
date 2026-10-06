# select_known_variance.R: a base fitted with a known variance per row.
#
# The fold covariance of the benchmark and optimiser workflows under
# `covariance = "base_model"` carries each row's known variance on V's
# diagonal, sigma^2 + v_i, and a known covariance matrix K in full,
# sigma^2 I + K, with sigma^2 read off the fold refit, which is
# itself fitted with the known variances of the rows it is handed
# (R/selection_cov_model.R). The INLA refit of each fold's chosen support
# (`refit = list(method = "bayes")`) is fitted with it, and each held-out
# row's predictive variance gains v_i (R/selection_value.R); on brms, or
# where the held-out density is read off the engine's draws, that refit
# refuses. Every other route leaves it out, and refuses: the REML plug-in
# estimates one residual variance common to every row, and the Bayesian
# workflow and the projection's reference fit score or project posterior
# draws whose predictive variance omits it.

# .fb_sel_known_variance() --- each row's known variance, aligned to the
# base's data, or NULL when the base carries none.
.fb_sel_known_variance <- function(base) {
  fb <- base$fb %||% base$extras$fb_terms
  if (is.null(.fb_known_variance_term(fb))) {
    return(NULL)
  }
  v <- base$data[[.FB_KNOWN_VARIANCE_COL]]
  if (is.null(v) || length(v) != nrow(base$data)) {
    .fb_known_variance_refuse(paste0(
      "fb_select(): the base carries a known variance per row, and its data ",
      "has no `", .FB_KNOWN_VARIANCE_COL, "` column holding one value per ",
      "row. Refit the base with flexybayes(known_variance = ) on the data ",
      "fb_select() is to read."
    ))
  }
  as.numeric(v)
}

# .fb_sel_known_variance_refuse_route() --- a route that would leave the
# known variance out.
.fb_sel_known_variance_refuse_route <- function(route) {
  .fb_known_variance_refuse(paste0(
    "fb_select(): the base carries a known variance per row, which ", route,
    " would leave out. The penalised optimiser and the unpenalised ",
    "benchmark carry it into the fold covariance with ",
    "covariance = \"base_model\"."
  ))
}

# .fb_sel_known_variance_refuse_reml() --- the REML plug-in's refusal.
.fb_sel_known_variance_refuse_reml <- function() {
  .fb_sel_known_variance_refuse_route(paste0(
    "the REML plug-in (covariance = \"reml_plugin\"), which estimates one ",
    "residual variance common to every row,"
  ))
}

# .fb_select_require_known_variance_route() --- refuse, before any fit, a
# route that would leave a base's known variance out.
.fb_select_require_known_variance_route <- function(base,
                                                    workflow,
                                                    covariance,
                                                    value_request,
                                                    block_scope = FALSE) {
  if (is.null(.fb_sel_known_variance(base))) {
    return(invisible(NULL))
  }
  # The reference fit of a block-scoped prior carries the known variance in
  # its likelihood, and with no out-of-fold score nothing else is fitted.
  if (identical(workflow, "bayes") && isTRUE(block_scope)) {
    return(invisible(NULL))
  }
  if (identical(workflow, "bayes")) {
    .fb_sel_known_variance_refuse_route(paste0(
      "the Bayesian workflow, which scores each fold refit's posterior ",
      "predictive draws,"
    ))
  }
  if (identical(covariance, "reml_plugin")) {
    .fb_sel_known_variance_refuse_reml()
  }
  if (!is.null(value_request) &&
        !identical(.fb_sel_bayes_provider(base), "inla")) {
    .fb_sel_known_variance_refuse_route(paste0(
      "the Bayesian refit of each fold's chosen support (`refit`) on brms, ",
      "whose held-out log predictive density reads posterior draws,"
    ))
  }
  invisible(NULL)
}
