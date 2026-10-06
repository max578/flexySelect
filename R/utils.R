# utils.R: small helpers, and the reads of a fit made through flexyBayes's
# extension API (?flexyBayes::fb_extension).

`%||%` <- function(a, b) if (is.null(a)) b else a


# --- refusals ------------------------------------------------------------ #

# .fb_refusal_condition() --- the refusal condition for a registered code,
# built by flexyBayes::fb_refuse() and returned rather than signalled.
.fb_refusal_condition <- function(reason_code,
                                  message,
                                  family_class = character(0),
                                  call = NULL,
                                  ...) {
  tryCatch(
    fb_refuse(reason_code, message, ..., class = family_class, call = call),
    flexybayes_refusal = function(e) e
  )
}

# .fb_known_variance_refuse() --- a route that cannot carry a known variance.
.fb_known_variance_refuse <- function(detail) {
  fb_refuse("known_variance_not_supported", detail)
}

.fb_warn_deprecated <- function(message) {
  if (identical(getOption("flexyBayes.deprecation_warnings", TRUE), FALSE)) {
    return(invisible(NULL))
  }
  warning(warningCondition(
    paste(message, collapse = "\n"),
    class = c(
      "flexybayes_deprecated",
      "lifecycle_warning_deprecated",
      "deprecatedWarning"
    ),
    call = NULL
  ))
}

.check_installed <- function(pkg, ...) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(..., call. = FALSE)
  }
  invisible(TRUE)
}


# --- text ---------------------------------------------------------------- #

.fb_prior_deparse <- function(expr) {
  paste(deparse(expr), collapse = " ")
}

.fb_squish <- function(x) {
  gsub("[[:space:]]+", " ", trimws(x))
}


# --- options ------------------------------------------------------------- #

# .fs_option() --- option flexySelect.<name>, else the flexyBayes.* name it
# had before 0.16.0, else `default`.
.fs_option <- function(name, default = NULL) {
  old <- c(
    selection_dense_gb = "flexyBayes.selection_dense_gb",
    grouped_solver = "flexyBayes.selection_grouped_solver",
    workers = "flexyBayes.selection_workers"
  )
  getOption(
    paste0("flexySelect.", name),
    getOption(old[[name]], default)
  )
}


# --- once-per-session notes ---------------------------------------------- #

.flexyselect_emit_state <- new.env(parent = emptyenv())

.emit_state_get <- function(key) {
  isTRUE(.flexyselect_emit_state[[key]])
}

.emit_state_set <- function(key, value) {
  assign(key, isTRUE(value), envir = .flexyselect_emit_state)
  invisible(NULL)
}


# --- process isolation --------------------------------------------------- #

# .fb_sel_isolation_mode() --- option flexyBayes.isolation, which flexyBayes
# reads for its own fits: "none", "process" or "fork".
.fb_sel_isolation_mode <- function() {
  value <- getOption("flexyBayes.isolation", "none")
  if (
    !is.character(value) ||
      length(value) != 1L ||
      is.na(value) ||
      !value %in% c("none", "process", "fork")
  ) {
    stop(
      "option flexyBayes.isolation must be \"none\", \"process\" or ",
      "\"fork\". It is: ",
      .fb_prior_deparse(value),
      ".",
      call. = FALSE
    )
  }
  value
}

# Tests replace it to simulate a session without callr.
.fb_sel_callr_available <- function() {
  requireNamespace("callr", quietly = TRUE)
}

# .fb_sel_isolation_active() --- TRUE when each fold runs in a separate
# process; refuses before any fold runs when callr is missing.
.fb_sel_isolation_active <- function() {
  if (!identical(.fb_sel_isolation_mode(), "process")) {
    return(FALSE)
  }
  if (!.fb_sel_callr_available()) {
    fb_refuse(
      "isolation_requires_callr",
      paste0(
        "fb_select(): options(flexyBayes.isolation = \"process\") runs each ",
        "fold in a separate R process through callr, and callr is not ",
        "installed. Install it with install.packages(\"callr\"), or set ",
        "options(flexyBayes.isolation = \"none\")."
      ),
      entry_point = "fb_select()"
    )
  }
  TRUE
}


# --- reading a fit ------------------------------------------------------- #

.fb_fit_ir <- function(object) {
  fb_model_terms(object)
}

.fb_response_values <- function(fb, data) {
  fb_response_values(fb$response, data)
}

.fb_offset_total <- function(offsets, data) {
  fb_offset_values(offsets, data)
}

.fb_offset_values <- function(fb, data) {
  fb_offset_values(fb$offsets %||% character(0), data)
}

.fb_offset_vars <- function(offsets) {
  unique(unlist(lapply(offsets, function(lbl) all.vars(str2lang(lbl)))))
}

.fb_ir_weights <- function(fb) {
  fb_model_weights(fb)
}

.fb_weights_nonconstant <- function(w) {
  !is.null(w) && is.numeric(w) && length(w) > 0L && !isTRUE(all(w == w[[1L]]))
}

.fb_known_variance_term <- function(fb) {
  fb_known_variance(fb)
}

# The data column that carries each row's known variance, and the index of
# its INLA row effect, as fb_known_variance() names them.
.FB_KNOWN_VARIANCE_COL <- "flexybayes_known_variance"
.FB_INLA_KNOWN_INDEX <- "flexybayes_known_index"

.fb_engine_opts <- function(engine) {
  if (inherits(engine, "fb_engine") || is.list(engine)) {
    fb_engine_settings(engine)
  } else {
    NULL
  }
}

.fb_convergence_verdict <- function(fit) {
  fb_convergence(fit)
}

.fb_inla_posterior_sample <- function(object, n, ...) {
  fb_inla_posterior_sample(object, n, ...)
}

# .fb_brms_draws_matrix() --- the draws of a brms fit as a matrix, under the
# names of the linear model.
.fb_brms_draws_matrix <- function(brmsfit) {
  draws <- fb_as_draws_simple(brmsfit)
  matrix(
    unlist(draws, use.names = FALSE),
    ncol = length(draws),
    dimnames = list(NULL, names(draws))
  )
}

# .fb_nested_vars() --- the grouping columns of a random term.
.fb_nested_vars <- function(term) {
  if (identical(term$type, "nested")) {
    c(term$outer, term$inner)
  } else {
    as.character(term$vars)
  }
}

# The term types flexyBayes gives fa(env, k) and us(env) paired with a plain
# inner factor.
.FB_GXE_PAIR_TYPE <- c(fa = "fa_gxe", us = "us_gxe")

.fb_na_action_choices <- function() c("augment", "omit", "fail")

.brms_main_formula <- function(form) {
  if (inherits(form, "brmsformula") && !is.null(form$formula)) {
    return(form$formula)
  }
  form
}
