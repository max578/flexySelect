# imports.R: what flexySelect takes from flexyBayes's exported API, the
# broom generics its tidiers extend, and the orchestra emit generic it
# re-exports.

#' @importFrom flexyBayes fb_as_draws_simple fb_check_refit fb_convergence
#'   fb_engine_settings fb_fixed_design fb_inla_posterior_sample
#'   fb_isolated_lapply fb_known_variance fb_marginal_cov fb_model_terms
#'   fb_model_weights fb_offset_values fb_refit fb_refuse
#'   fb_register_refusals fb_response_values ranef
#' @importFrom generics augment glance tidy
NULL

#' @importFrom orchestraManifest as_orchestra_manifest
#' @export
orchestraManifest::as_orchestra_manifest
