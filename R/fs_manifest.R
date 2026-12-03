# fs_manifest.R -- a selection result written as an orchestraManifest object.
#
# orchestraManifest is suggested, not imported: the method is registered when
# that package is loaded, and flexySelect runs without it.
#
# The `as_orchestra_manifest()` method for `fs_result` turns one selector's
# answer into an `orchestraManifest::orchestra_manifest` with
# `inferential_target = "parameters"`: one row per candidate term in
# `params`, the headline and counts in the typed summary, the method's tuning,
# seed and backend versions in `metadata`. A declined or failed selection
# still emits a manifest, marked abstained with its reason code. The payload
# is integrity-hashed by the contract's own `manifest_data_hash()`.

#' Write a selection result as an orchestraManifest object
#'
#' @description
#' The method of `orchestraManifest::as_orchestra_manifest()` for an
#' [fs_select()] result, available when the suggested package
#' 'orchestraManifest' is installed. It records which candidate terms were
#' chosen, by which method and under which tuning. Whoever reads it can check
#' with `orchestraManifest::verify_manifest()` that the payload has not
#' changed since it was written.
#'
#' The manifest has `inferential_target = "parameters"`. Its `params` table
#' holds one row per candidate term: `index` (the column of the problem's
#' `x`), `term` (its name), `selected`, `score` and `estimate` (`NA` where
#' the method returns none). The summary carries the headline, the number of
#' candidates and of selected terms, the selected term names, the score type
#' and whether the backend reported convergence.
#'
#' A result with status `"declined"` or `"error"` is emitted with an empty
#' `params` table and a summary marked abstained, whose `abstain_reason` is
#' the registered reason code of the refusal, or `"error"`. A consumer that
#' gates on the summary therefore stops on it.
#'
#' The grounding token in `metadata$grounding` is always the unverified one:
#' a selection on data in hand is not checked against a known truth by being
#' emitted. Scoring against an implanted truth is [fs_score()].
#'
#' @param x An `fs_result` returned by [fs_select()].
#' @param ... Not used.
#' @param run_id Optional single string naming the run. When `NULL`, an
#'   identifier is derived from the payload hash, so two identical results
#'   carry the same identifier.
#'
#' @returns An `orchestraManifest::orchestra_manifest`.
#'
#' @seealso [fs_select()]; `orchestraManifest::verify_manifest()` and
#'   `orchestraManifest::consume_manifest()` on the consuming side.
#'
#' @examples
#' if (requireNamespace("orchestraManifest", quietly = TRUE)) {
#'   sim <- fs_design(n = 200L, p = 20L, n_true = 3L, r2 = 0.5, seed = 1L)
#'   res <- fs_select(sim, "marginal_bh", q = 0.05)
#'   m <- orchestraManifest::as_orchestra_manifest(res)
#'   m
#'   orchestraManifest::verify_manifest(m)$ok
#' }
#'
#' @name as_orchestra_manifest.fs_result
NULL

as_orchestra_manifest <- S7::new_external_generic(
  "orchestraManifest", "as_orchestra_manifest", "x"
)

S7::method(as_orchestra_manifest, S7::new_S3_class("fs_result")) <- function(x, ..., run_id = NULL) {
  .fs_result_manifest(x, run_id = run_id)
}

.fs_result_manifest <- function(x, run_id = NULL) {
  .check_fs_result_for_manifest(x)
  .check_run_id(run_id)

  # ---- Payload -------------------------------------------------------------
  selected_ok <- identical(x$status, "selected")
  p <- length(x$terms)
  params <- if (selected_ok) {
    data.frame(
      index = seq_len(p),
      term = x$terms,
      selected = seq_len(p) %in% x$selected,
      score = x$scores %||% rep(NA_real_, p),
      estimate = x$estimates %||% rep(NA_real_, p),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame()
  }
  seed <- if (is.null(x$provenance$seed)) {
    NA_integer_
  } else {
    as.integer(x$provenance$seed)
  }

  # ---- Summary -------------------------------------------------------------
  reason <- if (selected_ok) {
    NA_character_
  } else if (identical(x$status, "error")) {
    "error"
  } else {
    x$reason_code %|NA|% "declined"
  }
  headline <- if (selected_ok) {
    paste0(length(x$selected), " of ", p, " candidate terms selected by ",
      x$method)
  } else {
    paste0(x$method, " ", x$status, ": ", reason)
  }
  summary <- orchestraManifest::manifest_summary(
    headline = headline,
    abstained = !selected_ok,
    metrics = list(
      status = x$status,
      n_candidates = p,
      n_selected = if (selected_ok) length(x$selected) else NA_integer_,
      selected_terms = if (selected_ok) x$terms[x$selected] else character(0L),
      score_type = x$score_type,
      converged = x$converged
    ),
    abstain_reason = reason
  )

  # ---- Manifest ------------------------------------------------------------
  data_hash <- orchestraManifest::manifest_data_hash(
    params, NULL, NULL, NULL, seed, summary
  )
  orchestraManifest::orchestra_manifest(
    emitter_package = "flexySelect",
    emitter_version = as.character(utils::packageVersion("flexySelect")),
    inferential_target = "parameters",
    run_id = run_id %||%
      paste0("flexySelect-", substr(sub("^sha256:", "", data_hash), 1L, 12L)),
    method = paste0("flexySelect:", x$method),
    seed = seed,
    params = params,
    summary = summary,
    obs_schema = if (selected_ok) {
      list(params = data.frame(
        name = c("index", "term", "selected", "score", "estimate"),
        quantity = c("candidate_column", "candidate_term", "selection_flag",
          paste0("selection_score_", x$score_type), "coefficient_estimate"),
        unit = rep(NA_character_, 5L),
        stringsAsFactors = FALSE
      ))
    },
    metadata = list(
      derived = FALSE,
      grounding = orchestraManifest::GROUNDING_UNVERIFIED,
      status = x$status,
      reason_code = x$reason_code,
      runtime = x$runtime,
      tuning = x$provenance$tuning,
      backend = x$provenance$backend
    ),
    timestamp = Sys.time(),
    data_hash = data_hash
  )
}


# --- validation ----------------------------------------------------------------

#' Check an fs_result can be written into a manifest
#' @noRd
#' @keywords internal
.check_fs_result_for_manifest <- function(x) {
  if (!inherits(x, "fs_result")) {
    stop(call. = FALSE, "`x` must be an fs_result.")
  }
  if (!is.character(x$terms) || length(x$terms) == 0L) {
    stop(call. = FALSE, "`x` carries no `terms`: it was built by a ",
      "flexySelect older than 0.2.0. Re-run fs_select() to emit a manifest.")
  }
  invisible(TRUE)
}

#' Check a run identifier
#' @noRd
#' @keywords internal
.check_run_id <- function(run_id) {
  if (!is.null(run_id) &&
    !(is.character(run_id) && length(run_id) == 1L && !is.na(run_id) &&
      nzchar(run_id))) {
    stop(call. = FALSE, "`run_id` must be NULL or a single non-empty string.")
  }
  invisible(TRUE)
}

#' The first value unless it is NULL or a single NA
#' @noRd
#' @keywords internal
`%|NA|%` <- function(a, b) {
  if (is.null(a) || (length(a) == 1L && is.na(a))) b else a
}
