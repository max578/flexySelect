# Selection resampling --- folds, the prediction estimand, and the scoring
# unit for fb_select().
#
#   Oracle 4  no fold leakage. Folds fall on original units, before any
#             rotation, and every quantity learned from data is learned on
#             the training rows. The gate is a falsifier rather than a
#             bookkeeping check: the substrate is rebuilt with the assessment
#             rows corrupted, and anything the fold declares as learned that
#             moves was not learned on the training rows.
#   Oracle 7  the prediction estimand. V_TT is built and factored; V_ST
#             V_TT^-1 is a solve, never an inverse; and for a genuinely new
#             cluster V_ST is zero, so the marginal fixed part is what the
#             fold is scored on.
#   Oracle 9  the scoring unit. The standard-error unit is the independent
#             cluster, not the row and not the correlated fold score. One
#             standard-error selection is not reproducible without it, which
#             is why the definition sits in the contract.
#
# Why the order of section 4.2 is not an implementation detail. An eigen or
# Cholesky rotation mixes observations within a covariance block, so a row of
# the rotated design is a contrast among original rows rather than an
# observation. Splitting rotated rows therefore leaves cluster mates on both
# sides of the split under a different name, and the resulting score answers
# an easier question than the one asked. Folds are assigned first, on the
# original units, and every rotation happens inside a fold.

# --- the resampling specification ------------------------------------ #
#
# `fb_resamples()` is the public constructor and lives in R/fb_resamples.R,
# beside the other classed inputs. Everything below reads the object it
# returns; nothing below builds one.


# .fb_sel_variables() --- a one-sided formula or a character vector, resolved
# to plain column names. Anything else is an argument-shape error rather than
# a refusal: there is no user-facing condition to report, only a wrong type.
.fb_sel_variables <- function(x, arg) {
  if (is.null(x)) {
    return(character(0))
  }
  if (inherits(x, "formula")) {
    if (length(x) != 2L) {
      stop(
        "`",
        arg,
        "` must be a one-sided formula, as in ~ LOCATION.",
        call. = FALSE
      )
    }
    return(all.vars(x))
  }
  if (is.character(x)) {
    return(x)
  }
  stop(
    "`",
    arg,
    "` must be a one-sided formula or a character vector of ",
    "column names.",
    call. = FALSE
  )
}


# .fb_sel_count() --- a single whole number at or above a floor.
.fb_sel_count <- function(x, arg, minimum) {
  if (
    !is.numeric(x) ||
      length(x) != 1L ||
      is.na(x) ||
      x != as.integer(x) ||
      x < minimum
  ) {
    stop(
      "`",
      arg,
      "` must be a single whole number of at least ",
      minimum,
      ".",
      call. = FALSE
    )
  }
  as.integer(x)
}


# --- reproducibility -------------------------------------------------- #

# .fb_sel_with_seed() --- evaluate under a named seed and put the caller's
# random stream back exactly as it was found.
#
# The restoration matters more than it looks. A fold assignment that silently
# advanced the session's stream would make everything downstream of an
# fb_select() call depend on whether fb_select() had been run, which is the
# kind of dependence that shows up months later as an irreproducible figure.
#
# The generator, normal and sampling kinds are R's defaults under the seed
# whatever the caller uses, so one seed gives one result in every session.
.fb_sel_with_seed <- function(seed, expr) {
  .fb_sel_keep_rng({
    set.seed(
      seed,
      kind = "Mersenne-Twister",
      normal.kind = "Inversion",
      sample.kind = "Rejection"
    )
    expr
  })
}


# .fb_sel_keep_rng() --- evaluate and put the caller's random stream and
# generator kinds back exactly as they were found.
.fb_sel_keep_rng <- function(expr) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) {
    old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  } else {
    # With no seed to put back, the kind is put back by hand: a backend
    # that switches the generator (SIS::SIS() leaves L'Ecuyer-CMRG) would
    # otherwise change it for the caller. RNGkind() reseeds, so the seed
    # it creates is removed after.
    kind <- RNGkind()
    on.exit(suppressWarnings({
      do.call(RNGkind, as.list(kind))
      rm(list = ".Random.seed", envir = globalenv())
    }), add = TRUE)
  }
  force(expr)
}


# --- fold assignment on original units -------------------------------- #

# .fb_sel_key() --- the composite level of one or more columns, as a
# character vector. `paste` with a separator rather than `interaction()`,
# because interaction() carries the full crossed level set and the empty
# cells would be dealt into folds as if they were units.
.fb_sel_key <- function(data, vars) {
  parts <- lapply(vars, function(v) as.character(data[[v]]))
  do.call(paste, c(parts, list(sep = ":")))
}


# .fb_sel_folds() --- resolve a specification against the data into splits of
# ORIGINAL row indices.
#
# Normative (contract section 4.2 step 1): assignment happens here, on the
# original units, before any covariance is built and before any rotation. The
# indices a split carries index the rows of `data` as the user supplied them,
# and they are the only currency the rest of the module uses.
#
# The seed rule (contract section 3.1): `repeats > 1` randomises, so it
# requires a seed and never invents one. A single unrepeated replicate is
# dealt systematically -- units in first-appearance order, round robin into
# `v` folds within each stratum -- which touches no random stream and is
# therefore reproducible without a seed. Supplying a seed switches the deal to
# a permutation, and the same seed twice gives the same permutation.
.fb_sel_folds <- function(spec, data, seed = NULL) {
  if (!inherits(spec, "fb_resamples")) {
    stop("`spec` must be an <fb_resamples>.", call. = FALSE)
  }
  n <- nrow(data)

  .fb_sel_require_columns(data, spec$unit, "unit")
  .fb_sel_require_columns(data, spec$strata, "strata")
  .fb_sel_require_unit_present(data, spec$unit, "unit")

  unit_key <- if (length(spec$unit) > 0L) {
    .fb_sel_key(data, spec$unit)
  } else {
    as.character(seq_len(n))
  }
  units <- unique(unit_key)

  stratum <- .fb_sel_unit_strata(data, spec$strata, unit_key, units)

  if (identical(spec$scheme, "explicit")) {
    assignments <- list(.fb_sel_explicit_folds(
      spec$fold_id,
      unit_key,
      units,
      n
    ))
    assignment <- "explicit"
  } else if (is.null(seed)) {
    if (spec$repeats > 1L) {
      stop(.fb_refusal_condition(
        reason_code = "selection_seed_required",
        message = paste0(
          "fb_select(): `repeats = ",
          spec$repeats,
          "` randomises the fold assignment and no `seed` was given. No seed ",
          "is invented here: a default seed is an unreproducible assignment ",
          "that looks reproducible."
        )
      ))
    }
    assignments <- list(.fb_sel_deal(units, units, stratum, spec$v))
    assignment <- "systematic"
  } else {
    assignments <- vector("list", spec$repeats)
    .fb_sel_with_seed(seed, {
      for (r in seq_len(spec$repeats)) {
        assignments[[r]] <- .fb_sel_deal(
          sample(units),
          units,
          stratum,
          spec$v
        )
      }
    })
    assignment <- "random"
  }

  splits <- list()
  for (r in seq_along(assignments)) {
    fold_of_row <- unname(assignments[[r]][unit_key])
    for (f in .fb_sel_order_labels(unique(fold_of_row))) {
      assess_rows <- which(fold_of_row == f)
      train_rows <- which(fold_of_row != f)
      label <- if (length(assignments) > 1L) paste0(r, ".", f) else f
      if (length(train_rows) == 0L || length(assess_rows) == 0L) {
        stop(.fb_refusal_condition(
          reason_code = "selection_fold_not_usable",
          message = paste0(
            "fb_select(): fold ",
            label,
            " has ",
            length(train_rows),
            " training and ",
            length(assess_rows),
            " assessment rows. A fold with nothing to learn on, or nothing ",
            "to score on, is not a fold."
          )
        ))
      }
      splits[[length(splits) + 1L]] <- list(
        fold_id = f,
        repeat_id = r,
        label = label,
        train_rows = train_rows,
        assess_rows = assess_rows
      )
    }
  }

  structure(
    splits,
    class = "fb_sel_folds",
    unit = spec$unit,
    unit_key = unit_key,
    strata = spec$strata,
    scheme = spec$scheme,
    assignment = assignment,
    seed = seed,
    n_rows = n,
    n_units = length(units)
  )
}


# .fb_sel_observed_folds() --- the folds with the rows that have no response
# left out of `train_rows` and `assess_rows`.
#
# For a Gaussian response, leaving a row out of y, X and V is the exact
# marginal over it. The rows stay in the data, so a structured covariance is
# still indexed over the whole padded lattice (fb_complete_grid()). The
# held-out units' rows with no response are kept as `unobserved_rows`, which a
# fold refit relabels with the rows it scores.
.fb_sel_observed_folds <- function(folds, y) {
  unobserved <- which(is.na(y))
  if (length(unobserved) == 0L) {
    return(folds)
  }
  for (i in seq_along(folds)) {
    split <- folds[[i]]
    split$unobserved_rows <- intersect(split$assess_rows, unobserved)
    split$train_rows <- setdiff(split$train_rows, unobserved)
    split$assess_rows <- setdiff(split$assess_rows, unobserved)
    if (length(split$train_rows) == 0L || length(split$assess_rows) == 0L) {
      stop(.fb_refusal_condition(
        reason_code = "selection_fold_not_usable",
        message = paste0(
          "fb_select(): fold ", split$label, " has ",
          length(split$train_rows), " training and ",
          length(split$assess_rows), " assessment rows with an observed ",
          "response. A fold with nothing to learn on, or nothing to score ",
          "on, is not a fold."
        )
      ))
    }
    folds[[i]] <- split
  }
  folds
}


# .fb_sel_require_columns() --- the named columns exist, or the refusal names
# the ones that do not.
.fb_sel_require_columns <- function(data, vars, arg) {
  if (length(vars) == 0L) {
    return(invisible(NULL))
  }
  absent <- setdiff(vars, names(data))
  if (length(absent) > 0L) {
    stop(.fb_refusal_condition(
      reason_code = "selection_fold_variable_not_in_data",
      message = paste0(
        "fb_select(): `",
        arg,
        "` names column(s) absent from the data: ",
        paste(absent, collapse = ", "),
        "."
      )
    ))
  }
  invisible(NULL)
}


# .fb_sel_require_unit_present() --- every row names its unit. Rows without
# one would be held together as one more unit.
.fb_sel_require_unit_present <- function(data, vars, arg) {
  absent <- which(Reduce(
    `|`,
    lapply(vars, function(v) is.na(data[[v]])),
    logical(nrow(data))
  ))
  if (length(absent) == 0L) {
    return(invisible(NULL))
  }
  stop(.fb_refusal_condition(
    reason_code = "selection_fold_not_usable",
    message = paste0(
      "fb_select(): `", arg, "` (", paste(vars, collapse = ", "),
      ") is missing on ", length(absent), " row(s) of the data: ",
      paste(utils::head(absent, 5L), collapse = ", "),
      if (length(absent) > 5L) ", ..." else "",
      ". A row with no unit cannot be kept with its unit in a fold. Name ",
      "the unit of each row, or leave those rows out and refit the base."
    ),
    rows = absent
  ))
}


# .fb_sel_warn_few_units() --- a scheme that asks for more folds than there
# are units gives one fold per unit.
.fb_sel_warn_few_units <- function(resamples, data) {
  if (!identical(resamples$scheme, "v_fold")) {
    return(invisible(NULL))
  }
  .fb_sel_require_columns(data, resamples$unit, "unit")
  n_units <- if (length(resamples$unit) > 0L) {
    length(unique(.fb_sel_key(data, resamples$unit)))
  } else {
    nrow(data)
  }
  if (n_units < resamples$v) {
    warning(
      "fb_select(): `v = ", resamples$v, "` folds were asked for and there ",
      "are ", n_units, " units, so there are ", n_units, " folds of one ",
      "unit each.",
      call. = FALSE
    )
  }
  invisible(NULL)
}


# .fb_sel_unit_strata() --- the stratum of each unit. A stratifying variable
# that varies inside a unit puts the unit in two strata at once, which can
# only be resolved by splitting the unit, so it refuses instead.
.fb_sel_unit_strata <- function(data, strata_vars, unit_key, units) {
  if (length(strata_vars) == 0L) {
    out <- rep("all", length(units))
    names(out) <- units
    return(out)
  }
  skey <- .fb_sel_key(data, strata_vars)
  spread <- tapply(skey, unit_key, function(x) length(unique(x)))
  split_units <- names(spread)[spread > 1L]
  if (length(split_units) > 0L) {
    stop(.fb_refusal_condition(
      reason_code = "selection_strata_not_constant_within_unit",
      message = paste0(
        "fb_select(): `",
        paste(strata_vars, collapse = ", "),
        "` is not constant within unit(s): ",
        paste(utils::head(split_units, 5L), collapse = ", "),
        if (length(split_units) > 5L) ", ..." else "",
        ". A unit that belongs to two strata cannot be dealt into a fold ",
        "without being split."
      )
    ))
  }
  out <- skey[match(units, unit_key)]
  names(out) <- units
  out
}


# .fb_sel_deal() --- round-robin units into `v` folds within each stratum.
#
# Dealing rather than cutting keeps the fold sizes within one unit of each
# other in every stratum, which is what makes the per-fold scores comparable.
# Each stratum's deal starts at the fold after the one the last stratum
# stopped at, which keeps the sizes within one unit over all strata too.
# `order_units` fixes the order the deal walks in: the natural order for the
# systematic path, a permutation for the seeded one.
.fb_sel_deal <- function(order_units, units, stratum, v) {
  label <- character(length(units))
  names(label) <- units
  dealt <- 0L
  for (s in unique(stratum)) {
    in_stratum <- order_units[stratum[order_units] == s]
    if (length(in_stratum) == 0L) {
      next
    }
    label[in_stratum] <- as.character(
      (dealt + seq_along(in_stratum) - 1L) %% v + 1L
    )
    dealt <- dealt + length(in_stratum)
  }
  label
}


# .fb_sel_explicit_folds() --- validate a user-supplied partition and lift it
# from rows to units.
#
# The load-bearing check is the last one. A `fold_id` that is not constant
# within a unit draws the fold boundary through the middle of the unit, which
# is exactly the leakage the `unit` argument exists to prevent, arriving by
# the back door.
.fb_sel_explicit_folds <- function(fold_id, unit_key, units, n) {
  if (length(fold_id) != n) {
    stop(.fb_refusal_condition(
      reason_code = "selection_fold_id_invalid",
      message = paste0(
        "fb_select(): `fold_id` has ",
        length(fold_id),
        " entries and the data has ",
        n,
        " rows."
      )
    ))
  }
  if (anyNA(fold_id)) {
    stop(.fb_refusal_condition(
      reason_code = "selection_fold_id_invalid",
      message = paste0(
        "fb_select(): `fold_id` carries ",
        sum(is.na(fold_id)),
        " missing value(s). A row with no fold is neither trained on nor ",
        "scored, and dropping it silently would change the estimand."
      )
    ))
  }
  fid <- as.character(fold_id)
  if (length(unique(fid)) < 2L) {
    stop(.fb_refusal_condition(
      reason_code = "selection_fold_id_invalid",
      message = paste0(
        "fb_select(): `fold_id` describes ",
        length(unique(fid)),
        " fold, so there is no holdout."
      )
    ))
  }
  spread <- tapply(fid, unit_key, function(x) length(unique(x)))
  split_units <- names(spread)[spread > 1L]
  if (length(split_units) > 0L) {
    stop(.fb_refusal_condition(
      reason_code = "selection_fold_id_invalid",
      message = paste0(
        "fb_select(): `fold_id` splits unit(s) ",
        paste(utils::head(split_units, 5L), collapse = ", "),
        if (length(split_units) > 5L) ", ..." else "",
        " across folds. A unit on both sides of a fold boundary is the ",
        "leakage `unit` exists to prevent."
      )
    ))
  }
  out <- fid[match(units, unit_key)]
  names(out) <- units
  out
}


# .fb_sel_order_labels() --- fold labels in a readable order: numerically
# where they parse as numbers, so fold 10 does not sort before fold 2.
.fb_sel_order_labels <- function(x) {
  num <- suppressWarnings(as.numeric(x))
  if (!anyNA(num)) x[order(num)] else x[order(x, method = "radix")]
}


# --- frozen designs --------------------------------------------------- #

# .fb_sel_design() --- the model matrix over ALL rows, under the full data's
# factor levels and contrasts.
#
# Building it once and subsetting per fold is what freezes the levels and the
# contrast map across folds (contract section 3.3). It is not a leak: the
# design is a function of the recorded covariate values and the declared
# contrast scheme, and carries nothing about the response. Rebuilding it
# inside each fold would instead let a level absent from a training fold
# silently renumber every dummy column, so that the same coefficient means a
# different contrast in different folds.
#
# `train_rows` makes a data-dependent transform in the formula fold-local.
# `scale()`, `poly()`, `splines::ns()` and `splines::bs()` learn parameters
# from the rows they are evaluated on, so a matrix built over all rows gives
# the training rows parameters their assessment rows helped set. R's safe
# prediction is the rule used: a model frame built on the training rows alone
# writes each transform's learned parameters into its terms' `predvars`
# (`makepredictcall()`), and evaluating those `predvars` over all rows applies
# the training parameters to every row. Levels and contrasts stay the whole
# data's. A transform no method covers is refused by
# `.fb_sel_require_fold_local()`.
#
# A candidate formula that `.fb_sel_code_candidates()` marked carries the
# protected right-hand side in its attribute `beside`. Its matrix is the
# candidates' columns of the joint formula, coded as the penalty's map codes
# them.
.fb_sel_design <- function(formula, data, train_rows = NULL) {
  beside <- attr(formula, "beside")
  if (is.null(beside)) {
    return(fb_fixed_design(formula, data, train_rows = train_rows))
  }
  env <- environment(formula)
  protected <- stats::as.formula(paste("~", beside), env = env)
  labels <- attr(stats::terms(formula, data = data), "term.labels")
  both <- stats::as.formula(
    paste("~", paste(c(beside, labels), collapse = " + ")), env = env
  )
  joint <- fb_fixed_design(both, data, train_rows = train_rows)
  # By name, not by position: terms() puts every main effect before the
  # interactions, so a numeric candidate comes before the base's `a:b`.
  term_key <- function(f) {
    .fb_sel_label_key(attr(stats::terms(f, data = data), "term.labels"))
  }
  at <- which(joint$assign %in% which(!term_key(both) %in% term_key(protected)))
  contrasts <- attr(joint$X, "contrasts")
  joint$X <- joint$X[, at, drop = FALSE]
  joint$assign <- joint$assign[at]
  attr(joint$X, "assign") <- joint$assign
  attr(joint$X, "contrasts") <- contrasts
  joint$column_terms <- joint$column_terms[at]
  joint$asreml_order <- match(
    joint$asreml_order[joint$asreml_order %in% at], at
  )
  joint
}


# .fb_sel_n_folds() --- the folds a scheme gives on these rows: never more
# than there are units.
.fb_sel_n_folds <- function(resamples, data = NULL) {
  if (identical(resamples$scheme, "explicit")) {
    return(length(unique(resamples$fold_id)))
  }
  v <- as.integer(resamples$v)
  if (is.data.frame(data) && nrow(data) > 0L &&
        all(resamples$unit %in% names(data))) {
    units <- if (length(resamples$unit) > 0L) {
      length(unique(.fb_sel_key(data, resamples$unit)))
    } else {
      nrow(data)
    }
    v <- min(v, units)
  }
  v * as.integer(resamples$repeats)
}


# .fb_sel_variable_rows() --- the value of a formula variable on some rows, as
# a plain matrix: factor labels as characters, and no attribute beyond its
# dimension, so values computed on different row sets compare by identity.
.fb_sel_variable_rows <- function(value, rows) {
  if (is.factor(value)) {
    value <- as.character(value)
  }
  unname(as.matrix(value))[rows, , drop = FALSE]
}


# .fb_sel_rows_read() --- the formula variables whose value on a row depends
# on other rows.
#
# `calls` is a terms object's `predvars` or `variables` attribute. A call
# passes when, evaluated on the training rows alone and on the assessment
# rows alone, it takes the values it takes on those rows over all rows. A
# column name is a row's own value and is not evaluated. A call that fails to
# evaluate on a subset of rows is reported with the error it raised.
.fb_sel_rows_read <- function(calls, data, split, env) {
  read <- character(0)
  for (v in as.list(calls)[-1L]) {
    if (!is.call(v)) {
      next
    }
    whole <- eval(v, data, env)
    for (rows in list(split$train_rows, split$assess_rows)) {
      alone <- tryCatch(
        eval(v, data[rows, , drop = FALSE], env),
        error = function(e) e
      )
      label <- paste(deparse(v), collapse = " ")
      if (inherits(alone, "error")) {
        read <- c(read, paste0(
          label, " (evaluating it on those rows alone failed: ",
          conditionMessage(alone), ")"
        ))
        break
      }
      if (!identical(
        .fb_sel_variable_rows(alone, seq_along(rows)),
        .fb_sel_variable_rows(whole, rows)
      )) {
        read <- c(read, label)
        break
      }
    }
  }
  read
}


# .fb_sel_require_fold_local() --- refuse a formula variable a fold would
# read from rows other than the one it describes.
#
# On the benchmark route the terms carry the `predvars` learned on the
# training rows (`.fb_sel_design()`), so `scale()`, `poly()`,
# `splines::ns()` and `splines::bs()` pass and a transform with no
# `makepredictcall()` method, such as `I(x - mean(x))`, `rank(x)` or
# `cut(x, 3)`, refuses. On the Bayesian route the engines evaluate the
# formula text over the rows they are handed, so the raw `variables` are
# checked and every such transform refuses.
.fb_sel_require_fold_local <- function(terms_list,
                                       data,
                                       split,
                                       route = c("benchmark", "bayes")) {
  route <- match.arg(route)
  read <- character(0)
  for (tt in terms_list) {
    if (is.null(tt)) {
      next
    }
    calls <- if (identical(route, "benchmark")) {
      attr(tt, "predvars") %||% attr(tt, "variables")
    } else {
      attr(tt, "variables")
    }
    read <- c(read, .fb_sel_rows_read(calls, data, split, environment(tt)))
  }
  read <- unique(read)
  if (length(read) == 0L) {
    return(invisible(NULL))
  }
  stop(.fb_refusal_condition(
    reason_code = "selection_formula_transform_not_fold_local",
    message = if (identical(route, "benchmark")) {
      paste0(
        "fb_select(): on fold ", split$label, ", these formula variables ",
        "take different values when evaluated on the training rows alone, ",
        "or on the assessment rows alone, than over all rows, so the ",
        "training rows' design would read the assessment rows: ",
        paste(read, collapse = ", "),
        ". This route learns scale(), poly(), splines::ns() and ",
        "splines::bs() on each fold's training rows and applies them to its ",
        "assessment rows; a transform with no such rule refuses. Write the ",
        "transform as a rule that reads one row at a time, or name the ",
        "untransformed column."
      )
    } else {
      paste0(
        "fb_select(): the Bayesian route refits the model formula on every ",
        "fold, and on fold ", split$label, " these formula variables take ",
        "different values when evaluated on the training rows alone, or on ",
        "the assessment rows alone, than over all rows: ",
        paste(read, collapse = ", "),
        ". The engines evaluate the formula over the rows they are handed, ",
        "and an INLA fold refit is handed the training and assessment rows ",
        "together, so the training rows' design would read the assessment ",
        "rows. Name the untransformed column (a penalty's candidate ",
        "standardisation is learned inside each fold), write the transform ",
        "as a rule that reads one row at a time, or score the model with ",
        "workflow = \"unpenalized_benchmark\", which learns scale(), poly(), ",
        "splines::ns() and splines::bs() on each fold's training rows."
      )
    },
    transforms = read,
    fold_label = split$label,
    route = route
  ))
}


# .fb_sel_scored_design() --- the design an arm's folds are scored on: the
# protected block beside the candidate block without its intercept, over all
# rows and before any fold-local preprocessing, as each fold's substrate
# builds it. The score contract hashes its values, so it is recorded once on
# the out-of-fold object.
.fb_sel_scored_design <- function(protected, candidates, data) {
  x_protected <- .fb_sel_design(protected, data)$X
  if (is.null(candidates)) {
    return(x_protected)
  }
  x_candidate <- .fb_sel_design(candidates, data)$X
  cbind(
    x_protected,
    x_candidate[, colnames(x_candidate) != "(Intercept)", drop = FALSE]
  )
}


# .fb_sel_check_fold_levels() --- an assessment fold carrying a level absent
# from its training rows is a named outcome, never a silent drop.
#
# The coefficient of an unseen level is not estimable from the training rows,
# so the fold's prediction for those rows is undefined. Dropping the rows
# would quietly change the denominator of the score; dropping the level would
# quietly change the model. The refusal names both the term and the level.
.fb_sel_check_fold_levels <- function(design, split) {
  frame <- design$frame
  for (nm in names(frame)) {
    column <- frame[[nm]]
    if (!is.factor(column) && !is.character(column)) {
      next
    }
    values <- as.character(column)
    absent <- setdiff(
      unique(values[split$assess_rows]),
      unique(values[split$train_rows])
    )
    if (length(absent) > 0L) {
      stop(.fb_refusal_condition(
        reason_code = "selection_fold_level_absent",
        message = paste0(
          "fb_select(): fold ",
          split$label,
          " carries level(s) of `",
          nm,
          "` absent from its training rows: ",
          paste(utils::head(absent, 5L), collapse = ", "),
          if (length(absent) > 5L) ", ..." else "",
          ". The level's contrast is not estimable on this fold."
        )
      ))
    }
  }
  invisible(NULL)
}


# --- preprocessing, learned on the training rows ---------------------- #

# .fb_sel_preprocessing() --- centre and scale, from the training rows only.
#
# A column with no spread among the training rows keeps a scale of one: it
# carries no information on this fold, and dividing by its zero spread would
# replace a harmless constant with NaN somewhere far from here.
#
# `standardise = FALSE` is `fb_penalty(scaling = "none")`: every column stays
# as supplied, with centre 0 and scale 1.
.fb_sel_preprocessing <- function(X, train_rows, standardise = TRUE) {
  if (ncol(X) == 0L) {
    return(list(centre = numeric(0), scale = numeric(0)))
  }
  if (!isTRUE(standardise)) {
    return(list(
      centre = stats::setNames(rep(0, ncol(X)), colnames(X)),
      scale = stats::setNames(rep(1, ncol(X)), colnames(X))
    ))
  }
  block <- X[train_rows, , drop = FALSE]
  centre <- colMeans(block)
  spread <- apply(block, 2L, stats::sd)
  spread[!is.finite(spread) | spread < sqrt(.Machine$double.eps)] <- 1
  list(centre = centre, scale = spread)
}


# .fb_sel_apply_preprocessing() --- apply a learned centring and scaling.
.fb_sel_apply_preprocessing <- function(X, preprocessing) {
  if (ncol(X) == 0L) {
    return(X)
  }
  out <- sweep(X, 2L, preprocessing$centre, "-")
  sweep(out, 2L, preprocessing$scale, "/")
}


# --- the covariance a fold works in ----------------------------------- #

# .fb_sel_benchmark_random() --- a base's random terms in the spelling
# `.fb_sel_Z_from_vars()` reads: the group of a random intercept, and
# `outer:inner` for a two-way interaction.
#
# Every other term refuses here by name. Those two are the structures the
# covariance builder admits, and a term missing from its list is missing
# from V: a random slope or a multi-way interaction used to reach it as
# nothing, and a two-way interaction as two crossed intercepts, so the
# benchmark scored a covariance the base does not have.
.fb_sel_benchmark_random <- function(fb) {
  .fb_sel_require_units_residual(
    fb,
    paste0(
      "the generalised-least-squares benchmark (covariance = ",
      "\"reml_plugin\") estimates one residual variance common to every row"
    ),
    reason_code = "selection_covariance_not_buildable"
  )
  out <- character(0)
  refused <- character(0)
  for (t in fb$random_terms %||% list()) {
    type <- t$type %||% "unknown"
    if (type %in% c("simple", "ide", "id")) {
      out <- c(out, t$var)
    } else if (identical(type, "nested")) {
      out <- c(out, paste0(t$outer, ":", t$inner))
    } else {
      refused <- c(refused, type)
    }
  }
  if (length(refused) > 0L) {
    stop(.fb_refusal_condition(
      reason_code = "selection_covariance_not_buildable",
      message = paste0(
        "fb_select(): the generalised-least-squares benchmark builds its ",
        "fold covariance from random intercepts and two-way interactions, ",
        "and this base also carries random terms of these types: ",
        paste(unique(refused), collapse = ", "),
        ". The Bayesian workflow refits the base's own structure on every ",
        "fold; the benchmark needs a base without those terms."
      )
    ))
  }
  unique(out)
}


# .fb_sel_Z_from_vars() --- the random-effect indicators for a data frame,
# where the grouping is named directly rather than read off a fitted base.
#
# It does not build them. `.fb_sel_random_designs()` is the one place in the
# module that turns a grouping into an indicator matrix, and a second
# implementation of that here is exactly the divergence this module exists to
# avoid, so this translates the `outer:inner` spelling into the random-term
# list that function reads and hands the work over.
.fb_sel_Z_from_vars <- function(data, vars) {
  if (length(vars) == 0L) {
    return(list())
  }
  needed <- unique(unlist(strsplit(vars, ":", fixed = TRUE)))
  .fb_sel_require_columns(data, needed, "random")
  random_terms <- lapply(vars, function(v) {
    parts <- strsplit(v, ":", fixed = TRUE)[[1L]]
    if (length(parts) == 1L) {
      list(type = "simple", var = parts[[1L]])
    } else if (length(parts) == 2L) {
      list(type = "nested", outer = parts[[1L]], inner = parts[[2L]])
    } else {
      stop(.fb_refusal_condition(
        reason_code = "selection_fold_variable_not_in_data",
        message = paste0(
          "fb_select(): `random` term `",
          v,
          "` names more than two groupings. The admitted spellings are ",
          "`group` and `outer:inner`."
        )
      ))
    }
  })
  .fb_sel_random_designs(list(
    data = data,
    fb = list(random_terms = random_terms)
  ))
}


# .fb_sel_reml_components() --- variance components from the TRAINING rows.
#
# Contract section 4.2 step 2 refits the base model per fold, and the
# production route reads that refit through `.fb_sel_variance_components()`
# under the D1 estimand. Where a full engine refit per fold is not what the
# caller wants to pay for, this is the independent REML plugin of the
# sensitivity set (section 4.5, estimand 3): the profiled restricted
# likelihood in the ratios phi_k = sigma_k^2 / sigma_e^2, with sigma_e^2 in
# closed form at the optimum. Either producer feeds the same
# `.fb_sel_cov_spec()`, and the estimand label travels with it.
#
# It is deterministic --- no random starts, no jitter --- so two calls on the
# same training rows agree bit for bit, which is what lets the leakage gate
# compare with `identical()` and need no tolerance at all.
.fb_sel_reml_components <- function(
  y,
  X,
  Z,
  train_rows,
  label = "1",
  weights = NULL
) {
  y_t <- as.numeric(y)[train_rows]
  x_t <- X[train_rows, , drop = FALSE]

  # Reduce the training design to an estimable basis first. A rank-deficient
  # X'H^-1X has no Cholesky factor and the criterion would return its
  # sentinel everywhere, which optim would read as a flat surface.
  decomposition <- qr(x_t)
  rank <- decomposition$rank
  x_t <- x_t[, sort(decomposition$pivot[seq_len(rank)]), drop = FALSE]

  n_t <- length(train_rows)
  if (n_t <= rank) {
    stop(.fb_refusal_condition(
      reason_code = "selection_fold_not_usable",
      message = paste0(
        "fb_select(): fold ",
        label,
        " has ",
        n_t,
        " training rows for ",
        rank,
        " estimable columns, so it has no residual degrees of freedom and no ",
        "variance component can be estimated on it."
      )
    ))
  }

  z_t <- lapply(Z, function(z) {
    block <- z[train_rows, , drop = FALSE]
    block[, colSums(block != 0) > 0, drop = FALSE]
  })
  n_components <- length(z_t)

  # Var(y_i) = sigma^2 / w_i, so the residual part of H is diag(1 / w).
  h_residual <- if (is.null(weights)) 1 else 1 / weights[train_rows]

  profile <- function(phi) {
    h <- diag(h_residual, nrow = n_t)
    for (k in seq_len(n_components)) {
      h <- h + phi[[k]] * tcrossprod(z_t[[k]])
    }
    factor_h <- tryCatch(chol(h), error = function(e) NULL)
    if (is.null(factor_h)) {
      return(NULL)
    }
    solve_h <- function(m) backsolve(factor_h, forwardsolve(t(factor_h), m))
    # A base with no fixed effect has no X'H^-1X to factor.
    residual <- y_t
    factor_x <- diag(0)
    if (rank > 0L) {
      xtx <- crossprod(x_t, solve_h(x_t))
      factor_x <- tryCatch(chol(xtx), error = function(e) NULL)
      if (is.null(factor_x)) {
        return(NULL)
      }
      beta <- backsolve(
        factor_x,
        forwardsolve(t(factor_x), crossprod(x_t, solve_h(y_t)))
      )
      residual <- y_t - drop(x_t %*% beta)
    }
    weighted_ss <- sum(residual * solve_h(residual))
    list(
      criterion = (n_t - rank) *
        log(weighted_ss / (n_t - rank)) +
        2 * sum(log(diag(factor_h))) +
        2 * sum(log(diag(factor_x))),
      sigma2 = weighted_ss / (n_t - rank)
    )
  }

  criterion <- function(log_phi) {
    fit <- profile(exp(log_phi))
    if (is.null(fit)) 1e10 else fit$criterion
  }

  if (n_components == 0L) {
    phi <- numeric(0)
    converged <- TRUE
  } else {
    optimum <- stats::optim(
      par = rep(log(0.5), n_components),
      fn = criterion,
      method = "L-BFGS-B",
      lower = rep(log(1e-8), n_components),
      upper = rep(log(1e8), n_components)
    )
    phi <- exp(optimum$par)
    converged <- identical(optimum$convergence, 0L)
  }

  fit <- profile(phi)
  terms <- phi * fit$sigma2
  names(terms) <- names(Z)

  list(
    residual = fit$sigma2,
    terms = terms,
    estimand = "reml_plugin_covariance",
    converged = converged,
    n_train = n_t,
    rank = rank
  )
}


# .fb_sel_cov_spec() --- the covariance a fold works in, as its parts rather
# than as a matrix.
#
# `Z` holds one indicator per random term over ALL rows, so a fold can take
# both its training block and its cross-block from the same object;
# `.fb_sel_Z_from_vars()` builds it from a data frame and
# `.fb_sel_random_designs()` from a fitted base. `residual` and `terms` are on
# the VARIANCE scale and `terms` is matched to `Z` by name. `known_variance`,
# one value per row of the data, is added to the residual on the diagonal
# (flexyBayes R/known_variance.R). `weights`, one per row, divide the
# residual on the diagonal: Var(y_i) = sigma^2 / w_i. `known_covariance`, an
# n x n matrix whose diagonal is `known_variance`, adds its off-diagonal
# part.
.fb_sel_cov_spec <- function(
  Z,
  residual,
  terms,
  estimand = "reml_plugin_covariance",
  known_variance = NULL,
  weights = NULL,
  known_covariance = NULL
) {
  if (length(Z) > 0L && !setequal(names(Z), names(terms))) {
    stop(
      "`Z` and `terms` must carry the same names: Z has ",
      paste(names(Z), collapse = ", "),
      " and terms has ",
      paste(names(terms), collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  if (!is.numeric(residual) || length(residual) != 1L || residual <= 0) {
    stop("`residual` must be a single positive variance.", call. = FALSE)
  }
  spec <- list(Z = Z, residual = residual, terms = terms, estimand = estimand)
  if (!is.null(known_variance)) {
    spec$known_variance <- known_variance
  }
  if (!is.null(weights)) {
    spec$weights <- weights
  }
  if (!is.null(known_covariance)) {
    off_diagonal <- known_covariance
    diag(off_diagonal) <- 0
    if (any(off_diagonal != 0)) {
      spec$known_off_diagonal <- off_diagonal
    }
  }
  structure(spec, class = "fb_sel_cov_spec")
}

# .fb_sel_residual_diagonal() --- the diagonal the residual contributes over
# some rows: its variance over each row's weight, plus each row's known
# variance where there is one.
.fb_sel_residual_diagonal <- function(cov_spec, rows) {
  out <- cov_spec$residual
  if (!is.null(cov_spec$weights)) {
    out <- out / cov_spec$weights[rows]
  }
  if (!is.null(cov_spec$known_variance)) {
    out <- out + cov_spec$known_variance[rows]
  }
  out
}


# --- oracle 7: the prediction estimand -------------------------------- #

# .fb_sel_fold_blocks() --- V_TT, its factor, and the assessment blocks.
#
# Contract section 5.4. With T training and S assessment rows,
#
#   E[y_S | y_T] = X_S beta + V_ST V_TT^-1 (y_T - X_T beta)
#   V_S_given_T  = V_SS - V_ST V_TT^-1 V_TS
#
# Only V_TT is factored, and V_ST V_TT^-1 is obtained as a solve against that
# factor. V^-1 is never formed: for a deposit-sized problem it cannot be, and
# for a small one it would still be the slower and less accurate route.
#
# `prediction = "new_cluster"` is the default because a held-out location's
# own effect is not estimable from the training rows. Scoring it conditionally
# hands the model the very random effect it is being asked to do without, and
# rewards it for having been handed it. The structural cross-covariance is
# computed either way and kept, so the estimand's effect is a number on the
# certificate rather than an argument about it.
.fb_sel_fold_blocks <- function(
  cov_spec,
  train_rows,
  assess_rows,
  prediction = c("new_cluster", "known_cluster"),
  label = "1"
) {
  prediction <- match.arg(prediction)
  n_train <- length(train_rows)
  n_assess <- length(assess_rows)

  v_tt <- diag(
    .fb_sel_residual_diagonal(cov_spec, train_rows),
    nrow = n_train,
    ncol = n_train
  )
  v_ss <- diag(
    .fb_sel_residual_diagonal(cov_spec, assess_rows),
    nrow = n_assess,
    ncol = n_assess
  )
  v_st_structural <- matrix(0, nrow = n_assess, ncol = n_train)

  for (nm in names(cov_spec$Z)) {
    z_t <- cov_spec$Z[[nm]][train_rows, , drop = FALSE]
    z_s <- cov_spec$Z[[nm]][assess_rows, , drop = FALSE]
    variance <- cov_spec$terms[[nm]]
    v_tt <- v_tt + variance * tcrossprod(z_t)
    v_ss <- v_ss + variance * tcrossprod(z_s)
    v_st_structural <- v_st_structural + variance * tcrossprod(z_s, z_t)
  }
  known <- cov_spec$known_off_diagonal
  if (!is.null(known)) {
    v_tt <- v_tt + known[train_rows, train_rows, drop = FALSE]
    v_ss <- v_ss + known[assess_rows, assess_rows, drop = FALSE]
    v_st_structural <- v_st_structural +
      known[assess_rows, train_rows, drop = FALSE]
  }

  # The indicator designs carry the data's row names, and a crossproduct
  # carries them into the covariance. `.fb_sel_V_dense()` strips them for the
  # same reason: a covariance block is indexed by position within the fold,
  # not by an original row label, and keeping the label invites a downstream
  # join on a name that means something else here.
  dimnames(v_tt) <- NULL
  dimnames(v_ss) <- NULL
  dimnames(v_st_structural) <- NULL

  v_st <- if (identical(prediction, "new_cluster")) {
    matrix(0, nrow = n_assess, ncol = n_train)
  } else {
    v_st_structural
  }

  factor_tt <- tryCatch(chol(v_tt), error = function(e) NULL)
  if (is.null(factor_tt)) {
    stop(.fb_refusal_condition(
      reason_code = "selection_fold_covariance_not_factorisable",
      message = paste0(
        "fb_select(): the training covariance of fold ",
        label,
        " is not positive definite, so it has no Cholesky factor. No jitter ",
        "was applied: a repair here is a misspecification carried into every ",
        "score this fold contributes."
      )
    ))
  }

  # A = V_ST V_TT^-1, as S solves against the training factor.
  gain <- t(backsolve(factor_tt, forwardsolve(t(factor_tt), t(v_st))))
  conditional <- v_ss - tcrossprod(gain, v_st)
  # Symmetric in exact arithmetic; the two triangles differ by rounding of
  # order 1e-16 and an unsymmetrised matrix makes chol() fail for no reason.
  conditional <- (conditional + t(conditional)) / 2

  list(
    v_tt = v_tt,
    factor_tt = factor_tt,
    v_ss = v_ss,
    v_st = v_st,
    v_st_structural = v_st_structural,
    gain = gain,
    v_s_given_t = conditional,
    prediction = prediction,
    logdet_v_tt = 2 * sum(log(diag(factor_tt)))
  )
}


# .fb_sel_gls_fit() --- generalised least squares as whitened least squares.
#
# This is the lambda = 0 corner of the module's objective (contract section
# 5.1) and, under D2, the corner that proves the penalised path. Aliased
# columns come back as zero rather than NA, with the rank recorded, so a
# rank-deficient candidate block yields an estimable-space answer instead of
# an NA that propagates silently into every prediction.
.fb_sel_gls_fit <- function(factor_tt, X_train, y_train) {
  if (inherits(factor_tt, "fb_sel_block_factor")) {
    x_white <- .fb_sel_whiten_train(factor_tt, X_train)
    y_white <- drop(.fb_sel_whiten_train(
      factor_tt,
      matrix(as.numeric(y_train), ncol = 1L)
    ))
  } else {
    x_white <- forwardsolve(t(factor_tt), X_train)
    y_white <- forwardsolve(t(factor_tt), as.numeric(y_train))
  }
  if (ncol(X_train) == 0L) {
    return(list(
      beta = numeric(0),
      rank = 0L,
      residual_ss = sum(y_white^2)
    ))
  }
  decomposition <- qr(x_white)
  beta <- qr.coef(decomposition, y_white)
  aliased <- is.na(beta)
  beta[aliased] <- 0
  names(beta) <- colnames(X_train)
  list(
    beta = beta,
    rank = decomposition$rank,
    aliased = colnames(X_train)[aliased],
    residual_ss = sum((y_white - drop(x_white %*% beta))^2)
  )
}


# .fb_sel_fold_predict() --- the conditional mean of the assessment rows.
.fb_sel_fold_predict <- function(blocks, beta, X_train, y_train, X_assess) {
  fixed_assess <- if (length(beta) == 0L) {
    rep(0, nrow(X_assess))
  } else {
    drop(X_assess %*% beta)
  }
  fixed_train <- if (length(beta) == 0L) {
    rep(0, nrow(X_train))
  } else {
    drop(X_train %*% beta)
  }
  if (identical(blocks$mode, "by_block")) {
    # The gain is block-diagonal, and absent under `new_cluster`.
    residual <- as.numeric(y_train) - fixed_train
    for (g in blocks$gain$blocks %||% list()) {
      fixed_assess[g$assess_positions] <- fixed_assess[g$assess_positions] +
        drop(g$gain %*% residual[g$train_positions])
    }
    return(fixed_assess)
  }
  fixed_assess + drop(blocks$gain %*% (as.numeric(y_train) - fixed_train))
}


# --- oracle 4: the fold substrate, and the leak that must turn it red -- #

# .fb_sel_fold_substrate() --- everything one fold learns, and the assessment
# blocks it will be scored against.
#
# The object separates `learned` from `assessment` deliberately, and the
# separation is the contract rather than a convenience. Every element of
# `learned` is a quantity the fold claims to have taken from its training rows
# alone; `.fb_sel_leakage_gate()` holds it to that claim by rebuilding the
# fold with the assessment rows corrupted and asking whether any of them
# moved.
.fb_sel_fold_substrate <- function(
  data,
  split,
  response,
  protected,
  candidates = NULL,
  random = character(0),
  prediction = c("new_cluster", "known_cluster"),
  cov_spec = NULL,
  offsets = character(0),
  fold_space = NULL,
  protected_alias = "refuse",
  weights = NULL,
  standardise = TRUE
) {
  prediction <- match.arg(prediction)
  # The response through the resolver the fit itself uses, so a transformed
  # response (`log(y)`, `I(10 * y)`) is the modelled quantity. Read as a
  # column name it was NULL, and the fold's variance components stopped
  # inside the optimiser.
  y <- .fb_response_values(list(response = response), data)
  if (is.null(y)) {
    stop(.fb_refusal_condition(
      reason_code = "selection_fold_variable_not_in_data",
      message = paste0(
        "fb_select(): the response `", response, "` is neither a column of ",
        "the data nor an expression that evaluates over its rows."
      )
    ))
  }
  y <- as.numeric(y)
  # A Gaussian offset is subtracted here, before anything is whitened or
  # learned, and the fold works in y - o from then on. The components, the
  # pilot fit, the predictions and the scored residuals are all of y - o, and
  # a residual of y - o against a prediction of y - o is the residual of y
  # against the prediction plus the offset, so no add-back is needed to
  # score. It is evaluated on the data this call receives, so the leakage
  # gate's perturbed rebuilds see their own offsets.
  off <- .fb_offset_total(offsets, data)
  if (!is.null(off)) {
    y <- y - off
  }

  # A formula transform learns its parameters on the training rows and is
  # applied to every row; one that cannot be refuses by name.
  protected_design <- .fb_sel_design(protected, data, split$train_rows)
  candidate_design <- if (is.null(candidates)) {
    list(X = matrix(numeric(0), nrow = nrow(data), ncol = 0L))
  } else {
    .fb_sel_design(candidates, data, split$train_rows)
  }
  .fb_sel_require_fold_local(
    list(protected_design$terms, candidate_design$terms),
    data,
    split
  )
  # The columns this fold can estimate, read off the covariates on its
  # training rows (R/selection_candidate_space.R). A level absent from the
  # training rows and a protected design they do not identify refuse there.
  if (is.null(fold_space)) {
    fold_space <- .fb_sel_fold_candidate_space(
      protected_design,
      if (is.null(candidates)) NULL else candidate_design,
      data,
      split,
      groupings = unique(unlist(strsplit(random, ":", fixed = TRUE))),
      protected_alias = protected_alias
    )
  }
  # Every later step fits the protected columns the fold keeps.
  if (nrow(fold_space$protected_dropped %||% data.frame()) > 0L) {
    protected_design$X <- protected_design$X[,
      fold_space$protected_kept,
      drop = FALSE
    ]
  }

  # Drop the candidate block's intercept: the protected block owns it, and
  # two intercepts would be an aliased pair in every fold.
  x_candidate <- candidate_design$X
  keep <- colnames(x_candidate) != "(Intercept)"
  x_candidate <- x_candidate[, keep, drop = FALSE]
  kept_candidate <- which(colnames(x_candidate) %in% fold_space$kept_columns)

  # Learned on the training rows, and only there.
  preprocessing <- .fb_sel_preprocessing(
    x_candidate, split$train_rows, standardise = standardise
  )
  # With no constant among the protected columns a centred candidate is
  # another model, so the columns are scaled and not centred. That is read on
  # the rows trained on and scored together: a protected column that is
  # constant on the training rows alone does not carry a shift to the others.
  if (!.fb_sel_spans_constant(protected_design$X[
    c(split$train_rows, split$assess_rows), , drop = FALSE
  ])) {
    preprocessing$centre[] <- 0
  }
  x_candidate <- .fb_sel_apply_preprocessing(x_candidate, preprocessing)

  covariance_inputs <- NULL
  if (is.null(cov_spec)) {
    # The REML plug-in estimates a residual variance common to every row.
    if (.FB_KNOWN_VARIANCE_COL %in% names(data)) {
      .fb_sel_known_variance_refuse_reml()
    }
    Z <- .fb_sel_Z_from_vars(data, random)
    # A held-out row is scored at w = 1: its own weight is not known from
    # the training rows.
    if (!is.null(weights)) {
      weights[split$assess_rows] <- 1
    }
    components <- .fb_sel_reml_components(
      y,
      protected_design$X,
      Z,
      split$train_rows,
      label = split$label,
      weights = weights
    )
    cov_spec <- .fb_sel_cov_spec(
      Z,
      components$residual,
      components$terms,
      components$estimand,
      weights = weights
    )
    # What `.fb_sel_model_blocks()` estimates another model's covariance from.
    covariance_inputs <- list(Z = Z, weights = weights)
  }

  # A covariance factored block by block never forms V_TT (see
  # R/selection_cov_model.R); every other one takes the dense route.
  fold_blocks <- if (identical(cov_spec$whitening, "by_block")) {
    .fb_sel_fold_blocks_by_group
  } else {
    .fb_sel_fold_blocks
  }
  blocks <- fold_blocks(
    cov_spec,
    split$train_rows,
    split$assess_rows,
    prediction = prediction,
    label = split$label
  )

  x_full <- cbind(protected_design$X, x_candidate)
  # The pilot fit uses the columns the fold keeps. Its coefficient vector is
  # indexed by every declared column, NA where the fold dropped one.
  fitted_columns <- c(
    seq_len(ncol(protected_design$X)),
    ncol(protected_design$X) + kept_candidate
  )
  pilot <- .fb_sel_gls_fit(
    blocks$factor_tt,
    x_full[split$train_rows, fitted_columns, drop = FALSE],
    y[split$train_rows]
  )
  pilot_beta <- stats::setNames(rep(NA_real_, ncol(x_full)), colnames(x_full))
  pilot_beta[fitted_columns] <- pilot$beta

  structure(
    list(
      fold_id = split$fold_id,
      repeat_id = split$repeat_id,
      label = split$label,
      train_rows = split$train_rows,
      assess_rows = split$assess_rows,
      prediction = prediction,
      covariance_estimand = cov_spec$estimand,
      response = y,
      x_protected = protected_design$X,
      # Every declared candidate column; the fold fits `candidate_kept`.
      x_candidate = x_candidate,
      candidate_kept = fold_space$kept_columns,
      candidate_space = fold_space,
      blocks = blocks,
      covariance_inputs = covariance_inputs,
      # Every entry here is claimed to be a function of the training rows
      # alone. The leakage gate holds the claim to account.
      learned = list(
        components_residual = cov_spec$residual,
        components_terms = cov_spec$terms,
        preprocessing_centre = preprocessing$centre,
        preprocessing_scale = preprocessing$scale,
        pilot_beta = pilot_beta,
        logdet_v_tt = blocks$logdet_v_tt
      ),
      assessment = list(
        y = y[split$assess_rows],
        v_s_given_t = blocks$v_s_given_t
      )
    ),
    class = "fb_sel_substrate"
  )
}


# .fb_sel_model_blocks() --- the covariance one unpenalised model of a fold is
# fitted and scored under.
#
# The substrate's V is estimated with the protected columns alone, so what the
# candidates explain sits in its variances. Under the REML plug-in a model
# that holds candidate columns gets its own estimate, with `x`, its columns
# over all rows, as the fixed part. Two cases keep the substrate's V: a fold
# covariance read off a refit of the base model, and a model whose fixed and
# random columns together have the rank of the fold's training rows, where the
# restricted likelihood has no maximum: the residual variance goes to zero.
# `components` is NULL there.
.fb_sel_model_blocks <- function(substrate, x) {
  shared <- list(
    blocks = substrate$blocks,
    v_s_given_t = substrate$assessment$v_s_given_t,
    components = NULL
  )
  inputs <- substrate$covariance_inputs
  train_rows <- substrate$train_rows
  if (is.null(inputs) || ncol(x) == ncol(substrate$x_protected)) {
    return(shared)
  }
  columns <- do.call(cbind, lapply(
    c(list(x), unname(inputs$Z)),
    function(m) as.matrix(m[train_rows, , drop = FALSE])
  ))
  if (length(train_rows) <= qr(columns)$rank) {
    return(shared)
  }
  components <- .fb_sel_reml_components(
    substrate$response,
    x,
    inputs$Z,
    train_rows,
    label = substrate$label,
    weights = inputs$weights
  )
  blocks <- .fb_sel_fold_blocks(
    .fb_sel_cov_spec(
      inputs$Z,
      components$residual,
      components$terms,
      components$estimand,
      weights = inputs$weights
    ),
    train_rows,
    substrate$assess_rows,
    prediction = substrate$prediction,
    label = substrate$label
  )
  list(
    blocks = blocks,
    v_s_given_t = blocks$v_s_given_t,
    components = components
  )
}


# .fb_sel_perturb_rows() --- a deterministic, level-preserving corruption of
# the named rows.
#
# Numeric and logical columns move; factors and characters are left alone,
# because changing a level would change the design rather than the values and
# the gate would then report a difference that is not a leak. The map is
# affine and its coefficients are arbitrary; all that matters is that it moves
# every numeric value and moves nothing else.
.fb_sel_perturb_rows <- function(data, rows) {
  for (j in seq_along(data)) {
    column <- data[[j]]
    if (is.numeric(column)) {
      data[[j]][rows] <- -3 * column[rows] + 7
    } else if (is.logical(column)) {
      data[[j]][rows] <- !column[rows]
    }
  }
  data
}


# .fb_sel_leakage_gate() --- oracle 4, as a falsifier rather than as
# bookkeeping.
#
# `build_fn(data, split, ...)` must return an object carrying a `learned`
# list. The gate rebuilds the fold twice:
#
#   with the ASSESSMENT rows corrupted --- anything in `learned` that moves
#   was read from the assessment rows, and the fold is leaking;
#   with the TRAINING rows corrupted --- anything in `learned` that does NOT
#   move is inert, and the gate would have passed on it whatever the builder
#   did.
#
# The second half is why the gate cannot pass vacuously. A recorded provenance
# label, or a check that only ever asks the first question, both stay green on
# a field that is a hard-coded constant. Reporting inert fields turns that
# into a visible failure instead of an invisible one.
#
# Comparison is by `identical()` and carries no tolerance, because both builds
# are deterministic: a field untouched by the perturbation is bitwise equal,
# not nearly equal.
.fb_sel_leakage_gate <- function(build_fn, data, split, ...) {
  reference <- build_fn(data, split, ...)
  learned <- reference$learned
  if (!is.list(learned) || length(learned) == 0L || is.null(names(learned))) {
    stop(
      "the builder returned no named `learned` list, so the leakage gate ",
      "would pass on an empty claim.",
      call. = FALSE
    )
  }

  moved <- function(other) {
    names(learned)[
      !vapply(
        names(learned),
        function(nm) identical(learned[[nm]], other$learned[[nm]]),
        logical(1L)
      )
    ]
  }

  assessment_moved <- moved(
    build_fn(.fb_sel_perturb_rows(data, split$assess_rows), split, ...)
  )
  training_moved <- moved(
    build_fn(.fb_sel_perturb_rows(data, split$train_rows), split, ...)
  )

  list(
    clean = length(assessment_moved) == 0L &&
      length(training_moved) == length(learned),
    leaked = assessment_moved,
    inert = setdiff(names(learned), training_moved),
    checked = names(learned)
  )
}


# .fb_sel_certify_no_leakage() --- run the gate and refuse on a leak.
.fb_sel_certify_no_leakage <- function(build_fn, data, split, ...) {
  report <- .fb_sel_leakage_gate(build_fn, data, split, ...)
  if (length(report$leaked) > 0L) {
    stop(.fb_refusal_condition(
      reason_code = "selection_leakage_detected",
      message = paste0(
        "fb_select(): fold ",
        split$label,
        " changed these quantities when only its assessment rows changed, so ",
        "they were not learned on its training rows: ",
        paste(report$leaked, collapse = ", "),
        "."
      )
    ))
  }
  if (length(report$inert) > 0L) {
    stop(.fb_refusal_condition(
      reason_code = "selection_leakage_detected",
      message = paste0(
        "fb_select(): fold ",
        split$label,
        " reports these quantities as learned, but they did not move when ",
        "the training rows changed either, so the gate cannot see them: ",
        paste(report$inert, collapse = ", "),
        "."
      )
    ))
  }
  invisible(report)
}


# --- oracle 9: the scoring unit --------------------------------------- #

# .fb_sel_score_fold() --- the per-row and per-cluster records of one fold.
#
# Contract section 9. Two tables come back because the difference between them
# is the point. The row table is what a row-level scorer would aggregate, and
# it treats every observation as independent evidence. The cluster table is
# the reported one: the standard-error unit is the independent cluster, and a
# row-level standard error on correlated data understates it, so a
# one-standard-error rule computed at row level selects a different model and
# does so unreproducibly.
#
# The cluster negative log predictive density uses the JOINT block of
# V_S_given_T for the cluster; the row one uses the marginal variance of each
# row. They are equal only where the block is diagonal, and where they differ
# it is the joint one that is the density of what was observed.
.fb_sel_score_fold <- function(
  y_assess,
  mu_assess,
  v_s_given_t,
  cluster,
  label = "1",
  repeat_id = 1L,
  model = "full"
) {
  residual <- as.numeric(y_assess) - as.numeric(mu_assess)
  marginal_variance <- .fb_sel_conditional_variance(v_s_given_t)
  rows <- data.table::data.table(
    model = model,
    fold = label,
    repeat_id = repeat_id,
    cluster = as.character(cluster),
    residual = residual,
    squared_error = residual^2,
    nlpd_row = 0.5 *
      (log(2 * pi) + log(marginal_variance) + residual^2 / marginal_variance)
  )

  groups <- split(
    seq_along(residual),
    factor(as.character(cluster), levels = unique(as.character(cluster)))
  )
  clusters <- data.table::rbindlist(lapply(names(groups), function(key) {
    index <- groups[[key]]
    block <- .fb_sel_conditional_rows(v_s_given_t, index)
    factor_block <- chol(block)
    standardised <- forwardsolve(t(factor_block), residual[index])
    data.table::data.table(
      model = model,
      fold = label,
      repeat_id = repeat_id,
      cluster = key,
      n = length(index),
      mse = mean(residual[index]^2),
      rmse = sqrt(mean(residual[index]^2)),
      nlpd = (0.5 *
        (length(index) *
          log(2 * pi) +
          2 * sum(log(diag(factor_block))) +
          sum(standardised^2))) /
        length(index)
    )
  }))

  list(rows = rows, clusters = clusters)
}


# .fb_sel_aggregate_scores() --- the reported score and its standard error, at
# the declared independent unit.
#
# Averaging within the unit first is what makes the standard error correct. The
# same cluster scored under three repeats is the same cluster measured three
# times, not three independent pieces of evidence, and treating the three fold
# scores as independent divides the standard error by a factor the data never
# earned.
#
# `rmse` is the root of the `mse` score, the mean over units of each unit's
# mean squared error. Its `per_unit` value is the unit's first-order
# contribution to that root, rmse + (mse_u - mse) / (2 rmse): the values
# average to the score, their standard error is the delta-method
# se(mse) / (2 rmse), and paired differences between two models average to
# the difference of their scores.
.fb_sel_aggregate_scores <- function(
  clusters,
  metric = c("rmse", "mse", "nlpd"),
  unit = c("cluster", "resample")
) {
  metric <- match.arg(metric)
  unit <- match.arg(unit)
  key <- if (identical(unit, "cluster")) {
    as.character(clusters$cluster)
  } else {
    as.character(clusters$repeat_id)
  }
  loss <- clusters[[metric]]
  per_unit <- vapply(
    split(
      if (identical(metric, "rmse")) loss^2 else loss,
      factor(key, levels = unique(key))
    ),
    mean,
    numeric(1L)
  )
  if (identical(metric, "rmse")) {
    root <- sqrt(mean(per_unit))
    per_unit <- if (isTRUE(root > 0)) {
      root + (per_unit - root^2) / (2 * root)
    } else {
      sqrt(per_unit)
    }
  }
  if (length(per_unit) < 2L) {
    stop(.fb_refusal_condition(
      reason_code = "selection_scoring_unit_undeclared",
      message = paste0(
        "fb_select(): the scoring unit `",
        unit,
        "` yields ",
        length(per_unit),
        " independent unit(s). A standard error needs at least two, and a ",
        "one-standard-error rule without one is not defined."
      )
    ))
  }
  list(
    metric = metric,
    unit = unit,
    score = mean(per_unit),
    se = stats::sd(per_unit) / sqrt(length(per_unit)),
    n_units = length(per_unit),
    per_unit = per_unit
  )
}


# .fb_sel_select_model() --- the decision rule over a scored path.
#
# `scores` carries one row per candidate model with `model`, `score`, `se` and
# `complexity`. The one-standard-error rule takes the standard error AT THE
# MINIMUM, which is the only place the rule is defined, and then the simplest
# model whose score is inside it. With the standard error computed at the row
# level that threshold is too tight and the rule collapses to the minimum,
# which is why section 9's unit is part of the contract rather than of the
# implementation.
.fb_sel_select_model <- function(
  scores,
  rule = c("one_se", "min", "tolerance"),
  tolerance = NULL
) {
  rule <- match.arg(rule)
  best <- which.min(scores$score)
  chosen <- switch(
    rule,
    min = best,
    one_se = {
      threshold <- scores$score[[best]] + scores$se[[best]]
      inside <- which(scores$score <= threshold)
      inside[which.min(scores$complexity[inside])]
    },
    tolerance = {
      if (!is.numeric(tolerance) || length(tolerance) != 1L) {
        stop(
          "`tolerance` must be a single number for rule = \"tolerance\".",
          call. = FALSE
        )
      }
      # A difference in the units of the loss, which is defined for a loss of
      # either sign: a log density loss is negative at a small residual scale.
      threshold <- scores$score[[best]] + tolerance
      inside <- which(scores$score <= threshold)
      inside[which.min(scores$complexity[inside])]
    }
  )
  list(
    rule = rule,
    selected = scores$model[[chosen]],
    index = chosen,
    minimum = scores$model[[best]],
    threshold = switch(
      rule,
      min = scores$score[[best]],
      one_se = scores$score[[best]] + scores$se[[best]],
      tolerance = scores$score[[best]] + tolerance
    )
  )
}


# --- the driver -------------------------------------------------------- #

# .fb_sel_cv() --- folds, substrate, prediction and scoring, in the order
# section 4.2 fixes.
#
# `candidate_sets` is a named list of integer column indices into the
# candidate block. The default is the pair the contract's `increments` field
# needs: the protected model alone, and the protected model with every
# candidate. A longer nested list makes a complexity path, which is what the
# one-standard-error rule selects along before any penalty code exists.
#
# `cov_model` is NULL for the REML plug-in, which estimates each fold's
# variance components on the dense training covariance, or a
# `.fb_sel_cov_model()` whose folds read them off a refit of the base model
# (R/selection_cov_model.R).
.fb_sel_cv <- function(
  data,
  response,
  protected,
  candidates = NULL,
  random = character(0),
  resamples = fb_resamples(),
  seed = NULL,
  prediction = c("new_cluster", "known_cluster"),
  candidate_sets = NULL,
  cluster = NULL,
  metric = c("rmse", "mse", "nlpd"),
  offsets = character(0),
  cov_model = NULL,
  protected_alias = "refuse",
  weights = NULL,
  fold_weights = NULL,
  standardise = TRUE
) {
  prediction <- match.arg(prediction)
  metric <- match.arg(metric)

  # The REML plug-in forms each fold's covariance densely, so above the
  # bound it refuses here, before any fold runs.
  if (is.null(cov_model)) {
    .fb_sel_require_dense(nrow(data), paste0(
      "The REML plug-in estimates the variance components on that matrix ",
      "itself. covariance = \"base_model\" reads them from a refit of the ",
      "base model and factors a block-diagonal covariance block by block."
    ))
  }

  # Step 1 of section 4.2, and it comes first for the reason the contract
  # gives: a rotation mixes observations, so a split of rotated rows is not
  # a holdout of anything.
  folds <- .fb_sel_observed_folds(
    .fb_sel_folds(resamples, data, seed = seed),
    .fb_response_values(list(response = response), data)
  )

  cluster_vars <- if (is.null(cluster)) resamples$unit else cluster
  .fb_sel_require_columns(data, cluster_vars, "cluster")
  cluster_key <- if (length(cluster_vars) > 0L) {
    .fb_sel_key(data, cluster_vars)
  } else {
    as.character(seq_len(nrow(data)))
  }

  # The candidate block's width is a property of the design, so the model
  # list is fixed once, before the folds, rather than rebuilt inside each of
  # them where a fold could quietly change what "the full model" means.
  n_candidates <- if (is.null(candidates)) {
    0L
  } else {
    sum(colnames(.fb_sel_design(candidates, data)$X) != "(Intercept)")
  }
  sets <- if (is.null(candidate_sets)) {
    list(protected_only = integer(0), full = seq_len(n_candidates))
  } else {
    candidate_sets
  }

  rows <- list()
  # Kept per model rather than as one table, because flexyBayes is not a
  # data.table-aware namespace: `dt[i, ]` inside it falls back to data.frame
  # semantics, so the module never subsets a data.table and collects instead.
  clusters <- list()
  substrates <- list()

  # Every fold's candidate space, before any fold learns anything. A
  # protected design a fold's training rows do not identify, and a level
  # only in its assessment rows, refuse here (R/selection_candidate_space.R).
  space <- .fb_sel_candidate_space(
    protected,
    candidates,
    data,
    folds,
    groupings = unique(c(
      unlist(strsplit(random, ":", fixed = TRUE)),
      resamples$unit
    )),
    route = "benchmark",
    protected_alias = protected_alias
  )
  folds <- .fb_sel_estimable_folds(folds, space)

  # One fold's whole share of the work, as a function of its position: the
  # substrate its training rows define, and every model solved on it. It
  # reads the fold's own rows and the constants fixed before the loop, and it
  # writes nothing outside itself, which is what lets a worker run it
  # (R/selection_parallel.R).
  fold_job <- function(f) {
    split <- folds[[f]]
    # Weights re-estimated from this fold's training rows (`weights_by`).
    weights_record <- NULL
    if (!is.null(fold_weights)) {
      estimated <- fold_weights(split, f)
      split$weights <- estimated$weights
      weights_record <- estimated$record
    }
    fold_cov <- if (is.null(cov_model)) {
      NULL
    } else {
      .fb_sel_cov_fold(cov_model, split, f)
    }
    substrate <- .fb_sel_fold_substrate(
      data,
      split,
      response = response,
      protected = protected,
      candidates = candidates,
      random = random,
      prediction = prediction,
      cov_spec = fold_cov$spec,
      offsets = offsets,
      fold_space = space$folds[[split$label]],
      weights = split$weights %||% weights,
      standardise = standardise
    )
    substrate$covariance_record <- fold_cov$record %||% list(
      fold = split$label,
      residual = substrate$learned$components_residual,
      terms = substrate$learned$components_terms
    )
    substrate$covariance_record$weights_by <- weights_record
    fold_scored <- list()
    model_components <- list()

    for (name in names(sets)) {
      # The set's columns this fold keeps; the set itself is declared once.
      columns <- intersect(
        sets[[name]],
        which(colnames(substrate$x_candidate) %in% substrate$candidate_kept)
      )
      x <- cbind(
        substrate$x_protected,
        substrate$x_candidate[, columns, drop = FALSE]
      )
      model <- .fb_sel_model_blocks(substrate, x)
      if (!is.null(model$components)) {
        model_components[[name]] <- list(
          residual = model$components$residual,
          terms = model$components$terms
        )
      }
      fit <- .fb_sel_gls_fit(
        model$blocks$factor_tt,
        x[split$train_rows, , drop = FALSE],
        substrate$response[split$train_rows]
      )
      mu <- .fb_sel_fold_predict(
        model$blocks,
        fit$beta,
        x[split$train_rows, , drop = FALSE],
        substrate$response[split$train_rows],
        x[split$assess_rows, , drop = FALSE]
      )
      scored <- .fb_sel_score_fold(
        substrate$assessment$y,
        mu,
        model$v_s_given_t,
        cluster_key[split$assess_rows],
        label = split$label,
        repeat_id = split$repeat_id,
        model = name
      )
      fold_scored[[length(fold_scored) + 1L]] <- list(
        model = name,
        rows = scored$rows,
        clusters = scored$clusters
      )
    }
    # The components of each model scored under its own estimate; a model
    # not named here was scored under the fold's `residual` and `terms`.
    substrate$covariance_record$models <- model_components

    list(
      label = split$label,
      substrate = substrate,
      scored = fold_scored,
      weights = split$weights
    )
  }

  # The folds do not read each other, so they may run at the same time. With
  # the REML plug-in no engine fits on this route -- the fold is a plug-in
  # and a closed-form solve -- so there are no engine threads to divide, and
  # a worker pins the linear algebra it calls instead; a base-model fold
  # refits on the base's engine, whose threads are divided
  # (R/selection_parallel.R).
  plan <- .fb_sel_worker_plan(length(folds), provider = cov_model$provider)
  results <- .fb_sel_fold_lapply(seq_along(folds), fold_job, plan)

  # The Bayesian refit of each fold's support reads the fold's own weights.
  for (f in seq_along(results)) {
    folds[[f]]$weights <- results[[f]]$weights
  }

  # Assembled in FOLD order, never in the order the workers finished.
  for (res in results) {
    substrates[[res$label]] <- res$substrate
    for (item in res$scored) {
      rows[[length(rows) + 1L]] <- item$rows
      clusters[[item$model]] <- c(
        clusters[[item$model]],
        list(item$clusters)
      )
    }
  }

  by_model <- lapply(clusters, data.table::rbindlist)
  aggregated <- data.table::rbindlist(lapply(names(by_model), function(name) {
    summary <- .fb_sel_aggregate_scores(by_model[[name]], metric = metric)
    data.table::data.table(
      model = name,
      score = summary$score,
      se = summary$se,
      n_units = summary$n_units,
      se_unit = summary$unit,
      complexity = length(sets[[name]])
    )
  }))

  list(
    folds = folds,
    substrates = substrates,
    # The design every fold was cut from, recorded once: the values the
    # score contract identifies.
    design = .fb_sel_scored_design(protected, candidates, data),
    # The declared candidate columns and, per fold, the ones its training
    # rows left unidentified and every model on that fold left out.
    candidate_space = space,
    rows = data.table::rbindlist(rows),
    clusters = data.table::rbindlist(by_model),
    by_model = by_model,
    aggregated = aggregated,
    metric = metric,
    prediction = prediction,
    seed = seed,
    # The four axes, as far as this route resolves them.
    # This is the unpenalised BENCHMARK: a closed-form GLS on a covariance
    # estimated once per fold and plugged in. It is never labelled Bayesian.
    workflow = "unpenalized_benchmark",
    provider = if (is.null(cov_model)) "gls_reml_plugin" else "gls_base_model",
    # Every quantity a fold learns -- the REML components, the candidate
    # standardisation and the pilot fit -- is read off its training rows,
    # which the leakage gate holds each substrate to.
    preprocessing = list(learned_on = "analysis_rows"),
    # How the folds were run: a property of the machine rather than of the
    # estimate, recorded here and deliberately absent from the certificate,
    # which must compare equal between a serial and a concurrent run.
    parallel = plan,
    # Read from the fold objects, never from an argument. Each substrate
    # carries the estimand of the `fb_sel_cov_spec` it actually worked in,
    # which `.fb_sel_reml_components()` set; a certificate built from this
    # field cannot disagree with what ran. `unique()` rather than the first fold's value, so a
    # run in which the folds disagreed reports two estimands rather than
    # silently reporting one of them.
    covariance_estimand = unique(vapply(
      substrates,
      function(z) z$covariance_estimand,
      character(1L)
    )),
    # Where the covariance came from, how each fold was factored and each
    # fold's components, read from the model and the fold objects.
    covariance = .fb_sel_cv_covariance_record(
      cov_model,
      substrates,
      weighted = !is.null(weights),
      weights_by = if (!is.null(fold_weights)) resamples$weights_by
    )
  )
}
