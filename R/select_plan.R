# select_plan.R: fb_select(plan = TRUE), the plan of a selection without
# fitting: the prior route and the projection structure verdict, reported
# before anything runs, so that a refusal is visible at plan time.
#
# `fb_select(..., plan = TRUE)` lands here. Everything it reports is derived
# from the parsed model, the resolved prior blocks and the executed structure
# gate; nothing is fitted, and the cost estimate is explicit that its per-fit
# figure is the base model's own recorded wall time rather than a probe. A
# plan that quietly paid for a fit would be the thing a plan exists to avoid.

# .fb_plan_selection() --- the four resolved axes, the prior route, the
# structure gate and the cost, without fitting.
.fb_plan_selection <- function(base,
                               axes,
                               blocks = NULL,
                               structure_gate = NULL,
                               resamples = NULL,
                               prediction = NULL,
                               fits_per_fold = 0L,
                               candidates = NULL,
                               compiled = NULL,
                               approximations = character(0),
                               base_engine = NA_character_,
                               reference_engine = NA_character_,
                               decision_resolution = NULL,
                               stability = NULL,
                               covariance = NA_character_,
                               ablation = NULL,
                               path_grid = NULL,
                               extra_fits = 0L) {
  n_folds <- if (is.null(resamples)) {
    NA_integer_
  } else {
    .fb_sel_n_folds(resamples, base$data)
  }
  per_fit <- .fb_select_base_seconds(base)
  # The whole-sample reference model is fitted only on the Bayesian route
  # with a prior. The base is already fitted and is not counted.
  bayes <- identical(axes$workflow, "bayes")
  reference_fits <- if (bayes && length(blocks) > 0L) 1L else 0L
  n_fits <- if (is.na(n_folds)) {
    NA_integer_
  } else {
    as.integer(n_folds) * as.integer(fits_per_fold) + reference_fits +
      as.integer(extra_fits)
  }
  cost_note <- if (bayes) {
    paste0(
      "the per-fit figure is the base model's own recorded wall time; the ",
      "reference model carries a wider fixed part and a shrinkage prior, ",
      "so this is a floor"
    )
  } else if (identical(n_fits, 0L)) {
    paste0(
      "no engine model is fitted: each fold is solved in closed form or by ",
      "the penalised optimiser, and that time is not estimated"
    )
  } else {
    paste0(
      "the per-fit figure is the base model's own recorded wall time; the ",
      "folds' closed-form and penalised solves are not counted"
    )
  }

  routes <- vapply(blocks %||% list(), function(b) b$route, character(1L))
  gate_verdict <- if (is.null(structure_gate)) {
    NA_character_
  } else if (all(structure_gate$verdict == "supported")) {
    "supported"
  } else {
    paste0(
      "refuses: ",
      paste(
        structure_gate$feature[structure_gate$verdict != "supported"],
        collapse = ", "
      )
    )
  }

  selection <- list(
    workflow = axes$workflow,
    provider = axes$provider,
    prior = axes$prior,
    decision = axes$decision,
    decision_requested = decision_resolution$requested %||% axes$decision,
    decision_resolved_from = decision_resolution$resolved_from %||%
      NA_character_,
    decision_resolution_reason = decision_resolution$reason %||%
      NA_character_,
    base_engine = base_engine,
    # A joint shrinkage prior is always emitted on brms, so the engine that
    # will fit the reference is not always the engine that fitted the base.
    reference_engine = reference_engine,
    prior_route = if (length(routes) == 0L) "none" else unique(routes),
    blocks = lapply(blocks %||% list(), function(b) {
      list(
        id = b$id,
        family = b$family,
        target = b$target,
        coef_names = b$coef_names,
        hyperparameters = b$hyperparameters,
        hyperparameter_mode = b$hyperparameter_mode,
        route = b$route
      )
    }),
    stanvars = !is.null(compiled$stanvars),
    approximations = as.character(approximations),
    structure_gate = structure_gate,
    structure_verdict = gate_verdict,
    candidates = if (is.null(candidates)) {
      character(0)
    } else {
      attr(stats::terms(candidates, data = base$data), "term.labels")
    },
    prediction = prediction,
    # The source of the fold covariance the benchmark and optimiser
    # workflows plug in; "base_model" refits the base once per fold.
    covariance = covariance,
    resampling = list(
      unit = resamples$unit,
      v = resamples$v,
      repeats = resamples$repeats,
      n_folds = n_folds
    ),
    cost = list(
      per_fit_seconds = per_fit,
      n_fits = n_fits,
      seconds = if (is.na(n_fits)) NA_real_ else per_fit * n_fits,
      source = "base_model_run_time",
      note = cost_note
    ),
    # Subsample stability of the penalised path, where one runs: the
    # declared settings and the count of penalised fits they cost beside the
    # cross-validated path's.
    stability = stability,
    # The grouped ablation, where one was asked for: the declared blocks and
    # the fits they cost beside the cross-validated path's.
    ablation = ablation,
    # The penalised path's `n_lambda` and `lambda_min_ratio`, where a path
    # runs.
    path_grid = path_grid
  )

  structure(list(selection = selection), class = c("fb_select_plan", "list"))
}


# The structure gate, printed as the table it is: one row per structural
# feature of the reference model, its verdict and the run behind it. It
# leads because it is what decides whether the default decision can run at
# all, and most of what this package fits is red at it.
.fb_print_structure_gate <- function(gate, indent = "  ") {
  if (!is.data.frame(gate) || nrow(gate) == 0L) {
    return(invisible(NULL))
  }
  width <- max(nchar(gate$feature))
  cat(indent, "Projection structure gate:\n", sep = "")
  for (i in seq_len(nrow(gate))) {
    cat(
      indent, "  ", format(gate$feature[[i]], width = width), "  ",
      format(gate$verdict[[i]], width = 9L), "  ",
      .fb_squish(gate$reason[[i]]), "\n",
      sep = ""
    )
  }
  invisible(NULL)
}


#' @export
print.fb_select_plan <- function(x, ...) {
  s <- x$selection
  cat("== flexySelect selection plan ", strrep("=", 27), "\n", sep = "")
  .fb_print_structure_gate(s$structure_gate)
  cat("  Workflow:     ", s$workflow, "\n", sep = "")
  cat("  Provider:     ", s$provider, "\n", sep = "")
  cat("  Prior:        ", s$prior, "  (route ",
      paste(s$prior_route, collapse = ", "), ")\n", sep = "")
  cat("  Decision:     ", s$decision,
      if (identical(s$decision_resolved_from, "auto")) {
        " (resolved from \"auto\")"
      } else {
        ""
      },
      "\n", sep = "")
  if (identical(s$decision_resolved_from, "auto")) {
    cat("                ", .fb_squish(s$decision_resolution_reason), "\n",
        sep = "")
  }
  if (identical(s$decision, "projection")) {
    cat("                 the search runs on ", .FB_SEL_PROJECTION_NCLUSTERS,
        " clustered draws and the predictive evaluation on ",
        .FB_SEL_PROJECTION_NCLUSTERS_PRED, "\n", sep = "")
  }
  if (!is.na(s$reference_engine %||% NA_character_) &&
        !identical(s$reference_engine, s$base_engine)) {
    cat("  Reference fit: ", s$reference_engine, " (the base was fitted by ",
        s$base_engine, "; the parsed model is engine-independent and a ",
        "scale-mixture prior is emitted on brms)\n", sep = "")
  }
  cat("  Candidates:   ",
      if (length(s$candidates) == 0L) "none" else
        paste(s$candidates, collapse = ", "),
      "\n", sep = "")
  if (length(s$blocks) > 0L) {
    cat("  Prior blocks:\n", sep = "")
    for (b in s$blocks) {
      cat("    ", b$id, ". ", b$target, " ~ ", b$family,
          " over ", length(b$coef_names), " coefficient(s), ",
          b$hyperparameter_mode, " hyperparameters\n", sep = "")
    }
    cat("  stanvars:     ", if (isTRUE(s$stanvars)) "yes" else "no", "\n",
        sep = "")
  }
  cat("  Structure gate: ",
      if (is.na(s$structure_verdict)) "not readable for this base"
      else s$structure_verdict,
      "\n", sep = "")
  cat("  Folds:        ", s$resampling$n_folds,
      ", prediction ", s$prediction %||% "not set", "\n", sep = "")
  if (identical(s$covariance, "base_model")) {
    cat("  Covariance:   base_model, one refit of the base model per fold\n",
        sep = "")
  }
  cat("  Cost estimate: ", format(round(s$cost$seconds, 1), nsmall = 1L),
      "s over ", s$cost$n_fits, " fit(s) at ",
      format(round(s$cost$per_fit_seconds, 2), nsmall = 2L),
      "s each\n", sep = "")
  cat("                 ", s$cost$note, "\n", sep = "")
  if (!is.null(s$path_grid)) {
    cat("  Path grid:    ", s$path_grid$n_lambda, " points, s from 1 down to ",
        format(s$path_grid$lambda_min_ratio), " of each fold's lambda_max\n",
        "                 (ridge and the exclusive lasso: two decades either ",
        "side of the declared penalty)\n", sep = "")
  }
  st <- s$stability
  if (!is.null(st)) {
    if (st$subsamples == 0L) {
      cat("  Stability:    not requested (B = 0 subsamples)\n", sep = "")
    } else {
      cat(
        "  Stability:    B = ", st$subsamples, " subsamples of ",
        st$subsample_units, " of ", st$n_units, " ",
        if (length(st$unit) > 0L) paste(st$unit, collapse = ":") else "row",
        " units, cutoff ", format(st$cutoff), "\n",
        "                 ", st$path_fits, " penalised fits and ",
        st$covariance_fits, " covariance estimates, against ",
        st$cv_path_fits, " and ", st$n_folds,
        " for the cross-validated path (",
        format(round(st$relative_cost, 1), nsmall = 1L), " times)\n",
        sep = ""
      )
    }
  }
  ab <- s$ablation
  if (!is.null(ab)) {
    cat(
      "  Ablation:     ", length(ab$blocks), " declared block",
      if (length(ab$blocks) == 1L) "" else "s", " (",
      paste(ab$blocks, collapse = ", "), "), each dropped in turn\n",
      "                 ", ab$path_fits, " penalised fits and ",
      ab$protected_fits, " protected-model fits, against ", ab$cv_path_fits,
      " for the cross-validated path; no covariance estimate",
      if (ab$engine_refits > 0L) {
        paste0("; ", ab$engine_refits, " engine refits of the ablated supports")
      } else {
        ""
      },
      "\n",
      sep = ""
    )
  }
  if (length(s$approximations) > 0L) {
    cat("  Approximations this route commits to:\n", sep = "")
    for (a in s$approximations) {
      cat("    - ", .fb_squish(a), "\n", sep = "")
    }
  }
  cat("  Nothing was fitted.\n", sep = "")
  invisible(x)
}
