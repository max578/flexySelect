# fs_study.R -- the plan of a simulation study, written before anything runs.
#
# fs_grid() crosses the factors of one data source (a regime preset, a regime,
# or a generator) into data-generating mechanisms. fs_study() states the study
# under the headings of Morris, White and Crowther (2019): aims, mechanisms,
# estimand, methods and measures, with the replicate count, one random-number
# stream per mechanism and a hash of the plan. For causal regimes the plan
# also holds what is known before the run: the exact bias and standard error
# of each reference adjustment set, from fs_adjustment().


#' Cross the factors of a data source into mechanisms
#'
#' @description
#' Builds the data-generating mechanisms of a study from one source and the
#' values of its arguments. An argument of length one is fixed; a longer one
#' is crossed with every other crossed argument. The result is read by
#' [fs_study()].
#'
#' @details
#' **Sources.** A regime source is the name of a preset of [fs_regimes()], a
#' vector of such names (crossed like any other factor), or an `fs_regime`.
#' Its mechanisms are drawn by [fs_plant()] and need the sample size `n`. An
#' argument named by an edge (`"Z->Y"`) sets that coefficient of the regime;
#' `protect` goes to [fs_plant()], so `protect = c(TRUE, FALSE)` runs every
#' cell with the treatment in and out of the selection problem; other
#' arguments go to [fs_regime()] as the parameters of the preset
#' `"hahn_ric"`. A regime given as an object takes edge arguments
#' only when it was built from a preset other than `"hahn_ric"`.
#'
#' A generator source is [fs_design], [fs_implant] or [fs_plant] itself, and
#' its arguments are those of the generator. The seed is not among them: it
#' belongs to the study. Mechanisms of [fs_plant] drawn from a regime come
#' from a regime source.
#'
#' **Fixed and crossed.** `I()` keeps a vector as one value. A list of
#' length above one is crossed element by element, so a factor whose levels
#' are vectors is written `list(c(1, 2), c(3, 4))`. Data are always one
#' value: a matrix, a data frame or another classed object, and the vectors
#' given as `y`, `groups`, `block` or `treatment`, or as `maf`; a vector
#' `beta` is also one value, and so is a `confounding` pattern. To cross
#' several data sets, several `beta` or several patterns, give them as a list.
#'
#' The grid is a data frame with one row per mechanism. Its rows and the
#' mechanisms [fs_study()] reads are built together, so [fs_study()]
#' refuses a grid whose rows were subset; a smaller study takes a new grid.
#'
#' @param source A preset name or names, an `fs_regime`, or one of the
#'   generator functions [fs_design], [fs_implant] and [fs_plant].
#' @param ... Named arguments of the source, each a value or a vector of
#'   values to cross.
#'
#' @returns An object of class `fs_grid`: a data frame with columns
#'   `mechanism` (a readable label), `source` and one column per crossed
#'   argument. The attribute `"mechanisms"` holds each mechanism's full
#'   argument list, and for a regime source the regime itself.
#'
#' @seealso [fs_study()] to state a study over one or more grids.
#'
#' @examples
#' if (requireNamespace("dagitty", quietly = TRUE)) {
#'   fs_grid("near_instrument", n = c(100L, 500L), "Z->Y" = c(0, 0.1))
#' }
#' fs_grid(fs_design, n = c(100L, 400L), p = 50L, rho = c(0, 0.5))
#'
#' @export
fs_grid <- function(source, ...) {
  args <- list(...)
  src <- .fs_grid_source(source)
  .check_fs_grid_args(src, args)

  # Fixed and crossed arguments ---------------------------------------------
  data_args <- .fs_grid_data_args(src)
  crossed <- vapply(names(args), function(nm) {
    v <- args[[nm]]
    if (length(v) < 2L || inherits(v, "AsIs")) {
      return(FALSE)
    }
    if (nm == "confounding" && any(names(v) %in% .fs_pattern_elements)) {
      return(FALSE)
    }
    if (is.list(v)) {
      return(identical(class(v), "list"))
    }
    is.null(dim(v)) && !nm %in% data_args
  }, logical(1L))
  args <- lapply(args, .fs_drop_asis)
  factors <- c(
    list(.source = seq_along(src$labels)),
    lapply(args[crossed], seq_along)
  )
  # The last factor varies fastest.
  idx <- expand.grid(rev(factors), KEEP.OUT.ATTRS = FALSE)
  idx <- idx[, rev(names(idx)), drop = FALSE]

  # One record per mechanism ------------------------------------------------
  mechs <- lapply(seq_len(nrow(idx)), function(i) {
    a <- args[!crossed]
    for (nm in names(args)[crossed]) {
      a[[nm]] <- .fs_grid_pick(args[[nm]], idx[[nm]][i])
    }
    .fs_grid_mechanism(src, idx$.source[i], a, names(args)[crossed])
  })

  # The readable view -------------------------------------------------------
  view <- data.frame(
    mechanism = vapply(mechs, `[[`, character(1L), "label"),
    source = src$labels[idx$.source],
    stringsAsFactors = FALSE
  )
  for (nm in names(args)[crossed]) {
    v <- args[[nm]][idx[[nm]]]
    view[[nm]] <- if (is.list(v)) I(v) else v
  }
  attr(view, "mechanisms") <- mechs
  attr(view, "summary") <- .fs_grid_summary(src, args, crossed, nrow(view))
  class(view) <- c("fs_grid", "data.frame")
  view
}


#' State a simulation study before it runs
#'
#' @description
#' Writes the plan of a simulation study over one or more grids of
#' mechanisms: its aims, the methods and reference adjustment sets to
#' compare, the target scored, the number of replicates and the seed. The
#' plan prints what the study will do, and for causal regimes what is known
#' before anything runs.
#'
#' @details
#' **Target.** `"support"` scores the selected predictors against the planted
#' support. `"effect"` estimates the treatment effect after selection and
#' needs mechanisms with a planted treatment: regimes, or [fs_plant].
#'
#' **References.** Fixed adjustment sets estimated beside the selectors, for
#' the target `"effect"` only: `"none"`, `"all"` (every candidate),
#' `"valid"` (the first adjustment set of `dagitty::adjustmentSets()`) and
#' `"optimal"` (the optimal valid set of Henckel, Perkovic and Maathuis
#' 2022). The last two need regimes. By default all four for regimes, and
#' `"none"` and `"all"` otherwise.
#'
#' **Known now.** For a regime, [fs_adjustment()] gives the exact bias and
#' finite-sample standard error of each reference set at the mechanism's
#' `n`. They are in `known`, so the run spends its compute on what the
#' selectors do.
#'
#' **Replicates.** Give `n_sim`, or `mcse` where every mechanism is a regime
#' estimating its effect. The Monte Carlo standard error of a bias is
#' \eqn{\sqrt{V / n_{sim}}} (Morris et al. 2019, Table 6), so `mcse` sets
#' \eqn{n_{sim} = \lceil V / \mathrm{mcse}^2 \rceil} per mechanism, with
#' \eqn{V} the largest exact variance of any fixed adjustment set at that
#' `n`. With `n_sim` given, the plan prints the bias MCSE it implies for
#' every fixed set. A selector's variance can exceed every fixed set's.
#'
#' **Seeds.** `seed` starts an L'Ecuyer-CMRG generator. Mechanism \eqn{k}
#' takes the \eqn{k}-th stream (`parallel::nextRNGStream()`), and replicate
#' \eqn{r} its \eqn{r}-th sub-stream, so a replicate's data do not depend on
#' the methods or on the other mechanisms' replicate counts. The caller's
#' generator and its state are left as they were.
#'
#' **Your own methods.** `methods` takes [fs_method()] objects beside the
#' ids of registered methods, so a selector from another package, wrapped
#' in one call, runs in a study like the registered ones. Its id must
#' differ from every registered id and, for the target `"effect"`, from the
#' names of the references. Its declarations and the code of its
#' `run` function enter the plan hash; values its function finds in its
#' enclosing environment do not.
#'
#' **Hash.** The md5 of a canonical text form of the plan (its fields
#' sorted, every number written to 17 significant digits). The same plan
#' gives the same hash in any session, and a whole number counts the same
#' written as `60` or as `60L`.
#'
#' @param aims One sentence: the question the study answers.
#' @param data An `fs_grid`, or a list of them. Mechanism labels must be
#'   unique across the grids.
#' @param methods Ids of registered methods, from `fs_methods()$id`, an
#'   [fs_method()], or a list mixing the two.
#' @param references `NULL` for the default, or a subset of `"none"`,
#'   `"valid"`, `"all"` and `"optimal"`.
#' @param target `"support"` or `"effect"`.
#' @param n_sim Replicates per mechanism, a whole number of at least 2.
#' @param mcse The largest bias MCSE to plan for, in place of `n_sim`.
#' @param seed One whole number.
#'
#' @returns An object of class `fs_study`: a list with `aims`,
#'   `mechanisms`, `methods` (the method ids), `user_methods` (the
#'   [fs_method()] objects given, by id, or `NULL`), `references`, `target`,
#'   `n_sim` (one count per
#'   mechanism), `mcse`, `seed`, `streams` (one generator state per
#'   mechanism), `variance` (the largest exact variance of a fixed set per
#'   mechanism, `NA` where none is known), `known` (a data frame, or `NULL`),
#'   `hash` and `version`.
#'
#' @references
#' Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#' studies to evaluate statistical methods. *Statistics in Medicine*,
#' 38(11), 2074--2102. \doi{10.1002/sim.8086}
#'
#' Henckel, L., Perkovic, E., & Maathuis, M. H. (2022). Graphical criteria
#' for efficient total effect estimation via adjustment in causal linear
#' models. *Journal of the Royal Statistical Society Series B: Statistical
#' Methodology*, 84(2), 579--599. \doi{10.1111/rssb.12451}
#'
#' @seealso [fs_grid()] for the mechanisms, [fs_adjustment()] for the costs
#'   known now.
#'
#' @examples
#' if (requireNamespace("dagitty", quietly = TRUE)) {
#'   study <- fs_study(
#'     aims = "When does adjusting for a near-instrument pay?",
#'     data = fs_grid("near_instrument", n = c(100L, 500L),
#'       "Z->Y" = c(0, 0.1)),
#'     methods = c("marginal_bh", "forward_stepwise"),
#'     target = "effect",
#'     mcse = 0.01,
#'     seed = 20261201L
#'   )
#'   study
#'   study$known
#' }
#'
#' @export
fs_study <- function(
  aims,
  data,
  methods = character(0L),
  references = NULL,
  target = c("support", "effect"),
  n_sim = NULL,
  mcse = NULL,
  seed
) {
  target <- match.arg(target)
  if (inherits(data, "fs_grid")) {
    data <- list(data)
  }
  .check_fs_study_args(aims, data, n_sim, mcse, seed)
  user_methods <- .fs_study_methods(methods)
  methods <- names(user_methods)
  user_methods <- Filter(Negate(is.null), user_methods)
  if (!length(user_methods)) {
    user_methods <- NULL
  }
  mechs <-unlist(lapply(data, attr, "mechanisms"), recursive = FALSE)
  labels <- vapply(mechs, `[[`, character(1L), "label")
  if (anyDuplicated(labels)) {
    stop(call. = FALSE, "fs_study(): mechanism labels must be unique across ",
      "the grids; repeated: ",
      paste(unique(labels[duplicated(labels)]), collapse = ", "), ".")
  }
  references <- .fs_study_references(references, target, mechs, methods)

  # What is known now --------------------------------------------------------
  variance <- rep(NA_real_, length(mechs))
  known <- NULL
  if (target == "effect") {
    variance <- vapply(mechs, .fs_study_variance, numeric(1L))
    known <- .fs_study_known(mechs, references)
  }

  # Replicates ---------------------------------------------------------------
  if (!is.null(mcse)) {
    if (target != "effect" || anyNA(variance)) {
      stop(call. = FALSE, "fs_study(): `mcse` needs an exact variance, so ",
        "every mechanism must be a regime with `target = \"effect\"` and ",
        "`n` large enough for every fixed set; give `n_sim` instead.")
    }
    n_sim <- pmax(2L, as.integer(ceiling(variance / mcse^2)))
  } else {
    n_sim <- rep(as.integer(n_sim), length(mechs))
  }

  # The plan, its streams and its hash ---------------------------------------
  plan <- list(
    aims = aims,
    mechanisms = lapply(mechs, .fs_study_record),
    methods = methods,
    references = references,
    target = target,
    n_sim = n_sim,
    mcse = mcse,
    seed = seed
  )
  # Only when given, so plans of registered methods keep their hashes.
  if (!is.null(user_methods)) {
    plan$user_methods <- lapply(user_methods, .fs_study_method_record)
  }
  out <- c(plan, list(
    streams = .fs_study_streams(seed, length(mechs)),
    variance = variance,
    known = known,
    hash = .fs_plan_hash(plan),
    version = as.character(utils::packageVersion("flexySelect"))
  ))
  out$mechanisms <- mechs
  out$user_methods <- user_methods
  out$summary <- vapply(data, attr, character(1L), "summary")
  class(out) <- "fs_study"
  out
}


#' @export
print.fs_study <- function(x, ...) {
  k <- length(x$mechanisms)
  arms <- length(x$methods) + length(x$references)
  cat("<fs_study>", x$aims, "\n")
  cat("  Data        ", paste(x$summary, collapse = "\n              "),
    "\n", sep = "")
  cat("  Estimand    ", .fs_study_estimand_line(x), "\n", sep = "")
  if (!is.null(x$known)) {
    cat("  Known now   exact bias and SE of ",
      paste(unique(x$known$reference), collapse = ", "),
      " in each regime (`$known`)\n", sep = "")
  }
  cat("  Methods     ", length(x$methods), " selector",
    if (length(x$methods) != 1L) "s", if (length(x$methods)) {
      paste0(" (", paste(x$methods, collapse = ", "), ")")
    },
    if (length(x$references)) {
      paste0("; references ", paste(x$references, collapse = ", "))
    }, "\n", sep = "")
  declines <- .fs_study_decline_line(x)
  if (!is.null(declines)) {
    cat("  Declines    ", declines, "\n", sep = "")
  }
  cat("  Measures    ", if (x$target == "effect") {
    "bias, empirical SE, RMSE, coverage; kept by role; cost of each choice"
  } else {
    "support recovery as scored by fs_score(), each with its MCSE"
  }, "\n", sep = "")
  cat("  Replicates  ", .fs_study_replicate_line(x), "\n", sep = "")
  cells <- sum(x$n_sim) * arms
  cat("  Cells       ", if (length(unique(x$n_sim)) == 1L) {
    paste0(k, " x ", arms, " x ", .fs_num(x$n_sim[1L]), " = ")
  } else {
    paste0(.fs_num(sum(x$n_sim)), " replicates x ", arms, " = ")
  }, .fs_num(cells), "; seed ", x$seed, "; plan hash ",
  substr(x$hash, 1L, 8L), "\n", sep = "")
  invisible(x)
}


# Internal helpers: the grid ---------------------------------------------------

#' Resolve the source of a grid into a kind, labels and the source itself
#' @noRd
#' @keywords internal
.fs_grid_source <- function(source) {
  generators <- list(fs_design = fs_design, fs_implant = fs_implant,
    fs_plant = fs_plant)
  if (is.character(source) && length(source) && !anyNA(source)) {
    bad <- setdiff(source, names(.fs_regime_presets))
    if (length(bad)) {
      stop(call. = FALSE, "fs_grid(): not a preset of fs_regimes(): ",
        paste(bad, collapse = ", "), ".")
    }
    return(list(kind = "regime", labels = source, source = source))
  }
  if (inherits(source, "fs_regime")) {
    return(list(kind = "regime", labels = source$name %||% "regime",
      source = list(source)))
  }
  if (is.function(source)) {
    hit <- vapply(generators, identical, logical(1L), source)
    if (any(hit)) {
      nm <- names(generators)[hit]
      return(list(kind = "generator", labels = nm, source = nm))
    }
  }
  stop(call. = FALSE, "fs_grid(): `source` must be a preset name, an ",
    "fs_regime, or one of fs_design, fs_implant and fs_plant.")
}


#' Validate the arguments given to fs_grid()
#' @noRd
#' @keywords internal
.check_fs_grid_args <- function(src, args) {
  nms <- names(args)
  if (length(args) && (is.null(nms) || any(!nzchar(nms)))) {
    stop(call. = FALSE, "fs_grid(): every argument in `...` must be named.")
  }
  if (anyDuplicated(nms)) {
    stop(call. = FALSE, "fs_grid(): an argument is named twice.")
  }
  if (any(lengths(args) == 0L)) {
    stop(call. = FALSE, "fs_grid(): an argument has no values.")
  }
  if ("seed" %in% nms) {
    stop(call. = FALSE, "fs_grid(): the seed belongs to the study; give it ",
      "to fs_study().")
  }
  if (src$kind == "regime") {
    if (!"n" %in% nms) {
      stop(call. = FALSE, "fs_grid(): a regime source needs the sample ",
        "size `n`.")
    }
    return(invisible(TRUE))
  }
  if ("regime" %in% nms) {
    stop(call. = FALSE, "fs_grid(): draws from a regime take the regime as ",
      "the source, for example fs_grid(\"cinelli_7\", n = 200L).")
  }
  allowed <- names(formals(get(src$source, mode = "function")))
  bad <- setdiff(nms, allowed)
  if (length(bad)) {
    stop(call. = FALSE, "fs_grid(): not arguments of ", src$source, "(): ",
      paste(bad, collapse = ", "), ".")
  }
  invisible(TRUE)
}


#' Arguments of a generator source that hold data, never crossed as vectors
#' @noRd
#' @keywords internal
.fs_grid_data_args <- function(src) {
  if (!identical(src$kind, "generator")) {
    return(character(0L))
  }
  switch(src$source,
    fs_design = c("sigma", "relmat", "maf", "beta"),
    fs_implant = c("x", "y", "groups", "block", "beta"),
    fs_plant = c("x", "treatment", "groups"),
    character(0L)
  )
}


#' Strip the AsIs class that I() adds
#' @noRd
#' @keywords internal
.fs_drop_asis <- function(v) {
  if (inherits(v, "AsIs")) {
    class(v) <- setdiff(class(v), "AsIs")
  }
  v
}


#' The j-th level of a crossed argument: an element of a list or a vector
#' @noRd
#' @keywords internal
.fs_grid_pick <- function(v, j) {
  if (is.list(v)) v[[j]] else v[j]
}


#' One mechanism: its label, kind, source, arguments and regime
#' @noRd
#' @keywords internal
.fs_grid_mechanism <- function(src, j, a, vary) {
  label <- paste(c(src$labels[j], vapply(vary, function(nm) {
    paste0(nm, "=", .fs_value_label(a[[nm]]))
  }, character(1L))), collapse = " ")
  a <- a[order(names(a))]
  regime <- if (src$kind == "regime") .fs_grid_regime(src, j, a) else NULL
  list(label = label, kind = src$kind, source = src$labels[j], args = a,
    regime = regime)
}


#' Build the regime of one mechanism from its source and edge arguments
#' @noRd
#' @keywords internal
.fs_grid_regime <- function(src, j, a) {
  is_edge <- grepl("->", names(a), fixed = TRUE)
  edges <- unlist(a[is_edge])
  extra <- a[!is_edge & !names(a) %in% c("n", "protect")]
  if (is.character(src$source)) {
    return(do.call(fs_regime, c(list(src$source[j], coef = edges), extra)))
  }
  r <- src$source[[1L]]
  if (!length(edges) && !length(extra)) {
    return(r)
  }
  if (is.null(r$name) || identical(r$name, "hahn_ric") || length(extra)) {
    stop(call. = FALSE, "fs_grid(): a regime given as an object takes edge ",
      "arguments only when built from a preset other than \"hahn_ric\"; ",
      "give the preset name as the source instead.")
  }
  coef <- r$coef
  bad <- setdiff(names(edges), names(coef))
  if (length(bad)) {
    stop(call. = FALSE, "fs_grid(): not edges of the regime: ",
      paste(bad, collapse = ", "), ".")
  }
  coef[names(edges)] <- edges
  fs_regime(r$name, coef = coef)
}


#' A short label for one value of an argument
#' @noRd
#' @keywords internal
.fs_value_label <- function(v) {
  if (is.atomic(v) && length(v) == 1L) {
    return(as.character(.fs_whole_numbers(v)))
  }
  paste(deparse(v), collapse = "")
}


#' One line describing a grid: its size, source and crossed factors
#' @noRd
#' @keywords internal
.fs_grid_summary <- function(src, args, crossed, k) {
  parts <- vapply(names(args)[crossed], function(nm) {
    v <- args[[nm]]
    vals <- if (is.list(v)) {
      vapply(v, .fs_value_label, character(1L))
    } else {
      as.character(v)
    }
    paste0(nm, " {", paste(vals, collapse = ", "), "}")
  }, character(1L))
  if (length(src$labels) > 1L) {
    parts <- c(paste0("source {", paste(src$labels, collapse = ", "), "}"),
      parts)
  }
  paste0(k, " mechanism", if (k != 1L) "s", " from ",
    if (length(src$labels) > 1L) "regime presets" else src$labels,
    if (length(parts)) paste0(": ", paste(parts, collapse = " x ")))
}


# Internal helpers: the study --------------------------------------------------

#' Validate the arguments of fs_study()
#' @noRd
#' @keywords internal
.check_fs_study_args <- function(aims, data, n_sim, mcse, seed) {
  if (!is.character(aims) || length(aims) != 1L || is.na(aims) ||
      !nzchar(aims)) {
    stop(call. = FALSE, "fs_study(): `aims` must be one sentence.")
  }
  ok <- is.list(data) && length(data) && all(vapply(data, function(g) {
    inherits(g, "fs_grid") &&
      length(attr(g, "mechanisms")) == nrow(g)
  }, logical(1L)))
  if (!ok) {
    stop(call. = FALSE, "fs_study(): `data` must be an fs_grid or a list of ",
      "them, as fs_grid() returns them; a subsetted grid no longer ",
      "matches its mechanisms, so build a new grid instead.")
  }
  if (is.null(n_sim) == is.null(mcse)) {
    stop(call. = FALSE, "fs_study(): give exactly one of `n_sim` and `mcse`.")
  }
  if (!is.null(n_sim) && !.fs_is_count(n_sim, 2L)) {
    stop(call. = FALSE, "fs_study(): `n_sim` must be a whole number of at ",
      "least 2.")
  }
  if (!is.null(mcse) && !(is.numeric(mcse) && length(mcse) == 1L &&
      is.finite(mcse) && mcse > 0)) {
    stop(call. = FALSE, "fs_study(): `mcse` must be one positive number.")
  }
  if (missing(seed) || !.fs_is_count(seed, -.Machine$integer.max)) {
    stop(call. = FALSE, "fs_study(): `seed` must be one whole number.")
  }
  invisible(TRUE)
}


#' The methods of a study, by id: NULL for a registered one, the object for
#' one of the user's
#' @noRd
#' @keywords internal
.fs_study_methods <- function(methods) {
  if (inherits(methods, "fs_method")) {
    methods <- list(methods)
  }
  if (is.character(methods)) {
    methods <- as.list(methods)
  }
  ok <- is.list(methods) && all(vapply(methods, function(m) {
    inherits(m, "fs_method") ||
      (is.character(m) && length(m) == 1L && !is.na(m))
  }, logical(1L)))
  if (!ok) {
    stop(call. = FALSE, "fs_study(): `methods` must be method ids, ",
      "fs_method objects, or a list mixing the two.")
  }
  user <- vapply(methods, inherits, logical(1L), "fs_method")
  ids <- vapply(methods, function(m) if (inherits(m, "fs_method")) m$id else
    m, character(1L))
  if (anyDuplicated(ids)) {
    stop(call. = FALSE, "fs_study(): `methods` must have distinct ids; ",
      "repeated: ", paste(unique(ids[duplicated(ids)]), collapse = ", "), ".")
  }
  registered <- names(.fs_registry())
  bad <- setdiff(ids[!user], registered)
  if (length(bad)) {
    stop(call. = FALSE, "fs_study(): not registered methods: ",
      paste(bad, collapse = ", "), ". See fs_methods(), or give your own ",
      "as an fs_method().")
  }
  taken <- ids[user & ids %in% registered]
  if (length(taken)) {
    stop(call. = FALSE, "fs_study(): your fs_method ids must differ from ",
      "the registered ones; taken: ", paste(taken, collapse = ", "), ".")
  }
  out <- lapply(seq_along(methods), function(i) {
    if (user[i]) .validate_fs_method(methods[[i]])
  })
  names(out) <- ids
  out
}


#' The part of a user's fs_method that enters the plan hash: its
#' declarations and the code of its run function
#' @noRd
#' @keywords internal
.fs_study_method_record <- function(m) {
  rec <- unclass(m)
  rec$run <- deparse(rec$run)
  rec[order(names(rec))]
}


#' A study's method, as fs_benchmark() takes it: the user's object, or the id
#' @noRd
#' @keywords internal
.fs_study_method <- function(study, id) {
  study$user_methods[[id]] %||% id
}


#' Whether each method of a study keeps the protected columns, by id
#' @noRd
#' @keywords internal
.fs_study_protects <- function(x) {
  reg <- .fs_registry()
  vapply(x$methods, function(id) {
    isTRUE((x$user_methods[[id]] %||% reg[[id]])$protects)
  }, logical(1L))
}


#' Resolve and check the reference adjustment sets of a study
#' @noRd
#' @keywords internal
.fs_study_references <- function(references, target, mechs, methods) {
  kinds <- vapply(mechs, `[[`, character(1L), "kind")
  sources <- vapply(mechs, `[[`, character(1L), "source")
  if (target == "support") {
    if (length(references)) {
      stop(call. = FALSE, "fs_study(): references are adjustment sets, for ",
        "`target = \"effect\"` only.")
    }
    if (!length(methods)) {
      stop(call. = FALSE, "fs_study(): no methods to run.")
    }
    return(character(0L))
  }
  plantless <- kinds == "generator" & sources != "fs_plant"
  if (any(plantless)) {
    stop(call. = FALSE, "fs_study(): `target = \"effect\"` needs a planted ",
      "treatment: regimes or fs_plant, not ",
      paste(unique(sources[plantless]), collapse = ", "), ".")
  }
  choices <- c("none", "valid", "all", "optimal")
  taken <- intersect(methods, choices)
  if (length(taken)) {
    stop(call. = FALSE, "fs_study(): with `target = \"effect\"` a method ",
      "cannot take the name of a reference; rename: ",
      paste(taken, collapse = ", "), ".")
  }
  all_regime <- all(kinds == "regime")
  if (is.null(references)) {
    references <- if (all_regime) {
      c("none", "valid", "all", "optimal")
    } else {
      c("none", "all")
    }
  }
  if (!is.character(references) || anyNA(references) ||
      anyDuplicated(references) || !all(references %in% choices)) {
    stop(call. = FALSE, "fs_study(): `references` must be distinct values ",
      "from \"none\", \"valid\", \"all\" and \"optimal\".")
  }
  if (!all_regime && any(c("valid", "optimal") %in% references)) {
    stop(call. = FALSE, "fs_study(): the references \"valid\" and ",
      "\"optimal\" need every mechanism to be a regime.")
  }
  if (!length(methods) && !length(references)) {
    stop(call. = FALSE, "fs_study(): no methods or references to run.")
  }
  references
}


#' The reference sets of a regime, named by reference; NULL where none exists
#' @noRd
#' @keywords internal
.fs_reference_sets <- function(r, references) {
  sets <- list(
    none = character(0L),
    valid = if (r$identified) r$sets[[1L]] else NULL,
    all = .fs_adjustment_controls(r),
    optimal = .fs_adjustment_optimal(r, 10L)
  )
  sets[references]
}


#' Exact bias and SE of each reference set in each regime mechanism
#' @noRd
#' @keywords internal
.fs_study_known <- function(mechs, references) {
  rows <- lapply(mechs, function(m) {
    if (m$kind != "regime") {
      return(NULL)
    }
    r <- m$regime
    sets <- .fs_reference_sets(r, references)
    have <- !vapply(sets, is.null, logical(1L))
    cost <- if (any(have)) {
      fs_adjustment(r, sets = unname(sets[have]), n = m$args$n)
    }
    do.call(rbind, lapply(names(sets), function(ref) {
      s <- sets[[ref]]
      i <- if (is.null(s)) {
        integer(0L)
      } else {
        match(.fs_set_label(s), cost$set)
      }
      data.frame(
        mechanism = m$label, reference = ref,
        set = if (length(i)) cost$set[i] else NA_character_,
        valid = if (length(i)) cost$valid[i] else NA,
        bias = if (length(i)) cost$bias[i] else NA_real_,
        se = if (length(i)) cost$se[i] else NA_real_,
        rmse = if (length(i)) cost$rmse[i] else NA_real_,
        stringsAsFactors = FALSE
      )
    }))
  })
  out <- do.call(rbind, rows)
  if (!is.null(out)) {
    rownames(out) <- NULL
  }
  out
}


#' Largest exact variance of a fixed adjustment set at a regime's n, or NA
#' @noRd
#' @keywords internal
.fs_study_variance <- function(m) {
  if (m$kind != "regime") {
    return(NA_real_)
  }
  cost <- fs_adjustment(m$regime, n = m$args$n)
  if (anyNA(cost$se)) {
    return(NA_real_)
  }
  max(cost$se^2)
}


#' The part of a mechanism that enters the plan hash
#' @noRd
#' @keywords internal
.fs_study_record <- function(m) {
  rec <- m[c("label", "kind", "source", "args")]
  if (!is.null(m$regime)) {
    r <- m$regime
    rec$regime <- list(dag = as.character(r$graph), coef = r$coef,
      treatment = r$treatment, outcome = r$outcome, estimand = r$estimand)
  }
  rec
}


#' One L'Ecuyer-CMRG stream per mechanism, the caller's generator untouched
#' @noRd
#' @keywords internal
.fs_study_streams <- function(seed, k) {
  .fb_sel_with_seed(seed, {
    RNGkind("L'Ecuyer-CMRG")
    set.seed(seed)
    s <- get(".Random.seed", envir = globalenv())
    out <- vector("list", k)
    for (i in seq_len(k)) {
      out[[i]] <- s
      s <- parallel::nextRNGStream(s)
    }
    out
  })
}


#' The seeds of mechanism m: one for its benchmark and one per replicate
#'
#' The benchmark seed is the first draw of the mechanism's stream; replicate
#' r's seed is the first draw of its r-th sub-stream.
#' @noRd
#' @keywords internal
.fs_study_seeds <- function(study, m) {
  .fb_sel_with_seed(study$seed, {
    draw <- function(state) {
      assign(".Random.seed", state, envir = globalenv())
      as.integer(ceiling(stats::runif(1L) * .Machine$integer.max))
    }
    sub <- study$streams[[m]]
    bench <- draw(sub)
    reps <- integer(study$n_sim[[m]])
    for (i in seq_along(reps)) {
      sub <- parallel::nextRNGSubStream(sub)
      reps[i] <- draw(sub)
    }
    list(bench = bench, replicates = reps)
  })
}


#' md5 of a canonical text form of a plan
#'
#' Text, not serialize(): serialized bytes carry the growable bit and change
#' with no change in content. Whole numbers are written alike whether they
#' are stored as integers or as doubles.
#' @noRd
#' @keywords internal
.fs_plan_hash <- function(plan) {
  plan <- .fs_whole_numbers(plan[order(names(plan))])
  path <- tempfile(fileext = ".txt")
  on.exit(unlink(path), add = TRUE)
  writeLines(deparse(plan, control = c("keepNA", "keepInteger", "niceNames",
    "showAttributes", "digits17")), path)
  unname(tools::md5sum(path))
}


#' Store as integers every plain double vector that holds whole numbers only,
#' at any depth of a list
#' @noRd
#' @keywords internal
.fs_whole_numbers <- function(v) {
  if (is.list(v)) {
    kept <- attributes(v)
    v <- lapply(unclass(v), .fs_whole_numbers)
    attributes(v) <- kept
    return(v)
  }
  if (is.double(v) && !is.object(v) && !any(is.nan(v)) &&
      all(is.na(v) | (v == round(v) & abs(v) <= .Machine$integer.max))) {
    storage.mode(v) <- "integer"
  }
  v
}


#' The estimand line of the plan print
#' @noRd
#' @keywords internal
.fs_study_estimand_line <- function(x) {
  if (x$target == "support") {
    return("the planted support of each mechanism")
  }
  regimes <- Filter(function(m) m$kind == "regime", x$mechanisms)
  if (!length(regimes)) {
    return("the planted treatment effect")
  }
  r1 <- regimes[[1L]]$regime
  effects <- vapply(regimes, function(m) m$regime$effect, numeric(1L))
  estimands <- unique(vapply(regimes, function(m) m$regime$estimand,
    character(1L)))
  what <- paste0(paste(estimands, collapse = " or "), " effect of ",
    r1$treatment, " on ", r1$outcome)
  if (diff(range(effects)) < 1e-12) {
    paste0(what, ", ", signif(effects[1L], 4L), " in every mechanism")
  } else {
    paste0(what, ", from ", signif(min(effects), 4L), " to ",
      signif(max(effects), 4L))
  }
}


#' The declines line of the plan print: selectors that cannot keep the
#' treatment, in the mechanisms whose problems protect it; NULL for none
#' @noRd
#' @keywords internal
.fs_study_decline_line <- function(x) {
  protected <- vapply(x$mechanisms, function(m) {
    m$kind == "regime" && !identical(m$args$protect, FALSE)
  }, logical(1L))
  if (!any(protected) || !length(x$methods)) {
    return(NULL)
  }
  cannot <- x$methods[!.fs_study_protects(x)]
  if (!length(cannot)) {
    return(NULL)
  }
  paste0(length(cannot), " of ", length(x$methods), " selector",
    if (length(x$methods) != 1L) "s", " cannot keep the treatment in ",
    "their fits and decline in the ", sum(protected), " mechanism",
    if (sum(protected) != 1L) "s that protect" else " that protects",
    " it (",
    paste(cannot, collapse = ", "), ")")
}


#' The replicates line of the plan print
#' @noRd
#' @keywords internal
.fs_study_replicate_line <- function(x) {
  if (!is.null(x$mcse)) {
    return(paste0(.fs_num(min(x$n_sim)), " to ", .fs_num(max(x$n_sim)),
      " per mechanism, for a bias MCSE of at most ", signif(x$mcse, 3L),
      " for every fixed set"))
  }
  head <- paste0(.fs_num(x$n_sim[1L]), " per mechanism")
  if (all(is.na(x$variance))) {
    return(paste0(head, "; MCSE not known before the run"))
  }
  worst <- sqrt(max(x$variance, na.rm = TRUE) / x$n_sim[1L])
  paste0(head, ": bias MCSE at most ", signif(worst, 2L),
    " for every fixed set",
    if (anyNA(x$variance)) " in the regimes")
}


#' A count with thousands separators
#' @noRd
#' @keywords internal
.fs_num <- function(v) {
  format(v, big.mark = ",", scientific = FALSE, trim = TRUE)
}
