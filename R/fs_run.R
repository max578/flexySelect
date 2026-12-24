# fs_run.R -- run the plan of an fs_study.
#
# fs_run() draws every replicate of every mechanism from the plan's streams,
# runs the selectors with fs_benchmark() and the reference adjustment sets
# with fs_effect(), and returns one status row per mechanism, arm and
# replicate. It only routes: the numbers are those of the engine verbs on the
# seeds the plan derives. For causal regimes it adds what the closed forms
# give: each reference's simulated bias and SE checked against its exact
# value (a generator check), and each selector's population RMSE of the sets
# it chose, beside its simulated RMSE.


#' Run a simulation study
#'
#' @description
#' Runs the plan of an [fs_study()]: draws the replicates of every
#' mechanism, runs every selector and reference adjustment set on them, and
#' returns one status row per mechanism, arm and replicate, the estimates,
#' and their performance with Monte Carlo standard errors.
#'
#' @details
#' **Arms.** The selectors are run by [fs_benchmark()], one method at a
#' time, each under its own seed derived from the mechanism's stream and
#' the method id, so adding or removing a method leaves every other
#' method's numbers as they were. The replicates' data come from the
#' replicate sub-streams and are the same for every arm.
#'
#' **Target `"support"`.** Each mechanism's benchmark is laid out by
#' [fs_ademp()]; `performance` holds its measures with a `mechanism`
#' column.
#'
#' **Target `"effect"`.** Each replicate's treatment effect is estimated by
#' [fs_effect()] after adjusting for the selected columns, or for the
#' reference set: `"none"`, `"all"`, `"valid"`, or `"optimal"`, the
#' optimal valid set of [fs_adjustment()]. Performance is that of
#' [fs_effect_ademp()] over the replicates that gave an estimate. For a
#' regime, `roles` holds the share of each causal role each selector kept,
#' from `fs_score(by = "role")`.
#'
#' **Status.** A row is `"selected"` (an estimate or a selection was made),
#' `"declined"` (with the reason code of the typed refusal), `"failed"`
#' (with the error's message) or `"generator_flag"`. Declined and failed
#' replicates stay in the table and are counted in `cells`, so a measure
#' over fewer replicates than were run shows as such. A replicate whose data
#' could not be drawn is `"failed"` for every arm of its mechanism, and the
#' other replicates and mechanisms run.
#'
#' A selector whose backend reports a fit that did not converge keeps its
#' selection, as in [fs_benchmark()]: `converged` is `FALSE` in its status
#' row, `not_converged` counts such rows in `cells`, and the print shows
#' their number. `n_warnings` counts the warnings raised in the selector's
#' run.
#'
#' **Generator check.** In a regime, each reference set's bias and SE are
#' known exactly before the run (`study$known`). When the simulated bias
#' or empirical SE differs from its exact value by more than four Monte
#' Carlo SEs (Morris et al. 2019, Table 6, with the exact SE in place of
#' the empirical one), the reference's rows in that mechanism take the status
#' `"generator_flag"` and `checks` shows the gap: the generator, not the
#' selectors, is then the first suspect.
#'
#' **Cost of the choice.** In a regime, `rmse_known` is the population RMSE
#' of the sets an arm adjusted for: for a reference its exact value, and
#' for a selector \eqn{\sqrt{\overline{b_r^2 + v_r}}} over its replicates,
#' with \eqn{b_r} and \eqn{v_r} the exact bias and finite-sample variance
#' of the set chosen in replicate \eqn{r}. Were each chosen set fixed in
#' advance, the simulated RMSE would equal it; `rmse - rmse_known` is what
#' estimating after selecting on the same data costs.
#'
#' **Checkpoints.** With `dir`, the run writes the study to `plan.rds`
#' and each finished mechanism to `mechanism_<k>.rds` in that directory,
#' each file written under a temporary name and then renamed, so a file
#' present is a whole one. Run again with the same study and directory, it
#' reads the mechanisms already written and runs only the rest; every
#' mechanism draws from its own stream, and every draw and fit runs under
#' R's default generator kinds whatever the caller's [RNGkind()], so the
#' result equals that of an uninterrupted run except for `runtime`. A
#' directory holding the files of another plan (another hash), or files of
#' its own that are not those of a run, is refused; hidden files, whose
#' names start with a dot, are ignored. Mechanisms written by another
#' version of flexySelect are read with a warning, and refused when their
#' status rows lack the convergence columns. For a method of your own,
#' values its `run` function finds in its enclosing environment are not in
#' the hash: change them and resume, and the mechanisms already written keep
#' the old values.
#'
#' @param study An `fs_study`.
#' @param dir `NULL` (the default) to keep the run in memory only, or the
#'   path of a directory for the checkpoints, created if absent.
#'
#' @returns An object of class `fs_run`: a list with `hash` (the plan's),
#'   `study`, `status` (one row per mechanism, arm and replicate:
#'   `mechanism`, `arm`, `kind`, `replicate`, `status`, `reason_code`,
#'   `message`, `n_selected`, and for a selector `converged` and
#'   `n_warnings`), `estimates` (target `"effect"`: the rows of
#'   [fs_effect()] with `mechanism`, `arm` and `replicate`), `cells`
#'   (counts per mechanism and arm), `performance`, `roles` and `checks`
#'   (`NULL` where they do not apply), and `runtime` in seconds.
#'
#' @references
#' Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#' studies to evaluate statistical methods. *Statistics in Medicine*,
#' 38(11), 2074--2102. \doi{10.1002/sim.8086}
#'
#' @seealso [fs_study()] for the plan; [fs_benchmark()], [fs_effect()] and
#'   [fs_ademp()] for the engine it routes to.
#'
#' @examples
#' if (requireNamespace("dagitty", quietly = TRUE)) {
#'   study <- fs_study(
#'     aims = "Does a near-instrument cost the selectors precision?",
#'     data = fs_grid("near_instrument", n = 200L, protect = c(TRUE, FALSE)),
#'     methods = "forward_stepwise",
#'     references = c("none", "optimal"),
#'     target = "effect",
#'     n_sim = 10L,
#'     seed = 20261203L
#'   )
#'   run <- fs_run(study)
#'   run
#'   summary(run)
#'
#'   # With checkpoints: a second call reads the finished mechanisms.
#'   dir <- file.path(tempdir(), "near_instrument_run")
#'   run <- fs_run(study, dir = dir)
#'   identical(run$status, fs_run(study, dir = dir)$status)
#'   unlink(dir, recursive = TRUE)
#' }
#'
#' @export
fs_run <- function(study, dir = NULL) {
  .check_fs_run_args(study, dir)
  start <- proc.time()[["elapsed"]]
  done <- if (is.null(dir)) list() else .fs_run_dir_open(study, dir)
  if (length(done)) {
    message("fs_run(): ", length(done), " of ", length(study$mechanisms),
      " mechanisms read from `", dir, "`; running the rest.")
  }
  parts <- lapply(seq_along(study$mechanisms), function(k) {
    key <- as.character(k)
    if (!is.null(done[[key]])) {
      return(done[[key]])
    }
    # Every draw below sets its own seed; the kinds are fixed here for all.
    part <- .fb_sel_with_seed(study$seed, {
      RNGkind("Mersenne-Twister", "Inversion", "Rejection")
      .fs_run_mechanism(study, k)
    })
    if (!is.null(dir)) {
      .fs_run_dir_write(list(hash = study$hash, k = k,
        version = as.character(utils::packageVersion("flexySelect")),
        label = study$mechanisms[[k]]$label, part = part),
        .fs_run_dir_file(dir, k, length(study$mechanisms)))
    }
    part
  })
  pick <- function(nm) {
    out <- do.call(rbind, lapply(parts, `[[`, nm))
    if (!is.null(out)) {
      rownames(out) <- NULL
    }
    out
  }
  out <- list(
    hash = study$hash,
    study = study,
    status = pick("status"),
    estimates = pick("estimates"),
    cells = NULL,
    performance = pick("performance"),
    roles = pick("roles"),
    checks = pick("checks"),
    runtime = proc.time()[["elapsed"]] - start
  )
  out$cells <- .fs_run_cells(out$status)
  class(out) <- "fs_run"
  out
}


#' @export
print.fs_run <- function(x, ...) {
  st <- x$status
  cat("<fs_run> ", x$study$aims, "\n", sep = "")
  cat("  Plan hash ", substr(x$hash, 1L, 8L), "; ",
    .fs_count(length(unique(st$mechanism)), "mechanism"), ", ",
    .fs_count(length(unique(st$arm)), "arm"), ", ", .fs_num(nrow(st)),
    if (nrow(st) == 1L) " cell" else " cells", " in ",
    signif(x$runtime, 3L), " s\n", sep = "")
  counts <- table(factor(st$status, levels = c("selected", "declined",
    "failed", "generator_flag")))
  cat("  Status    ", paste(names(counts), counts, sep = " ",
    collapse = ", "), "\n", sep = "")
  stuck <- sum(x$cells$not_converged)
  if (stuck) {
    cat("  Converged   not in ", .fs_num(stuck),
      if (stuck == 1L) " cell" else " cells", ": see `$cells`\n", sep = "")
  }
  if (!is.null(x$checks) && any(x$checks$flag)) {
    cat("  Generator check FLAGGED in ",
      .fs_count(sum(x$checks$flag), "mechanism-reference pair"),
      ": see `$checks`\n", sep = "")
  }
  invisible(x)
}


#' @export
summary.fs_run <- function(object, ...) {
  perf <- object$performance
  if (identical(object$study$target, "effect") && !is.null(perf)) {
    keep <- c("mechanism", "arm", "kind", "outcome", "level", "n_sim",
      "truth", "bias", "bias_mcse", "emp_se", "emp_se_mcse", "rmse",
      "rmse_mcse", "rmse_known", "coverage", "coverage_mcse")
    perf <- perf[, intersect(keep, names(perf)), drop = FALSE]
  }
  structure(
    list(hash = object$hash, aims = object$study$aims,
      target = object$study$target, cells = object$cells,
      performance = perf, roles = object$roles, checks = object$checks),
    class = "summary.fs_run"
  )
}


#' @export
print.summary.fs_run <- function(x, ...) {
  cat("<summary.fs_run> ", x$aims, " (plan hash ", substr(x$hash, 1L, 8L),
    ")\n\nCells\n", sep = "")
  print(x$cells, row.names = FALSE)
  if (!is.null(x$performance)) {
    cat("\nPerformance, each measure with its Monte Carlo SE\n")
    shown <- x$performance
    num <- vapply(shown, is.numeric, logical(1L))
    shown[num] <- lapply(shown[num], signif, digits = 3L)
    print(shown, row.names = FALSE)
  }
  if (!is.null(x$checks)) {
    cat("\nGenerator check: ", sum(x$checks$flag), " of ",
      .fs_count(nrow(x$checks), "reference row"),
      " outside 4 MCSE of the exact value\n", sep = "")
  }
  invisible(x)
}


# Internal helpers -------------------------------------------------------------

#' Validate the argument of fs_run()
#' @noRd
#' @keywords internal
.check_fs_run_args <- function(study, dir) {
  if (!inherits(study, "fs_study")) {
    stop(call. = FALSE, "fs_run(): `study` must be an fs_study, as ",
      "fs_study() returns it.")
  }
  if (!is.null(dir) && !(is.character(dir) && length(dir) == 1L &&
      !is.na(dir) && nzchar(dir))) {
    stop(call. = FALSE, "fs_run(): `dir` must be NULL or one path.")
  }
  invisible(TRUE)
}


#' The checkpoint file of mechanism k, numbered to sort in run order
#' @noRd
#' @keywords internal
.fs_run_dir_file <- function(dir, k, n) {
  file.path(dir, sprintf(paste0("mechanism_%0", nchar(n), "d.rds"), k))
}


#' Write an object under a temporary name, then rename it into place
#' @noRd
#' @keywords internal
.fs_run_dir_write <- function(object, path) {
  tmp <- paste0(path, ".tmp")
  saveRDS(object, tmp)
  if (!file.rename(tmp, path)) {
    unlink(tmp)
    stop(call. = FALSE, "fs_run(): could not write `", path, "`.")
  }
  invisible(path)
}


#' Open a checkpoint directory: create it and its plan, or check that its
#' plan is this study's; return the mechanisms already written, keyed by k
#' @noRd
#' @keywords internal
.fs_run_dir_open <- function(study, dir) {
  n <- length(study$mechanisms)
  plan_path <- file.path(dir, "plan.rds")
  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE)) {
    stop(call. = FALSE, "fs_run(): could not create `", dir, "`.")
  }
  # Hidden files, as a file browser leaves them, and temporary files of an
  # interrupted write are not results.
  present <- setdiff(list.files(dir), list.files(dir, pattern = "\\.tmp$"))
  if (!file.exists(plan_path)) {
    if (length(present)) {
      stop(call. = FALSE, "fs_run(): `", dir, "` holds files but no ",
        "plan.rds, so it is not a checkpoint directory; give an empty or ",
        "new directory.")
    }
    .fs_run_dir_write(study, plan_path)
    return(list())
  }
  plan <- readRDS(plan_path)
  if (!identical(plan$hash, study$hash)) {
    stop(call. = FALSE, "fs_run(): `", dir, "` holds the run of another ",
      "plan (hash ", substr(plan$hash %||% "none", 1L, 8L), "; this ",
      "study's is ", substr(study$hash, 1L, 8L), "); give another ",
      "directory.")
  }
  expected <- basename(vapply(seq_len(n), .fs_run_dir_file, character(1L),
    dir = dir, n = n))
  stray <- setdiff(present, c("plan.rds", expected))
  if (length(stray)) {
    stop(call. = FALSE, "fs_run(): `", dir, "` holds files that are not ",
      "this run's: ", paste(stray, collapse = ", "), ".")
  }
  done <- list()
  versions <- character(0L)
  for (k in which(expected %in% present)) {
    rec <- readRDS(file.path(dir, expected[k]))
    if (!identical(rec$hash, study$hash) || !identical(rec$k, k)) {
      stop(call. = FALSE, "fs_run(): `", expected[k], "` in `", dir,
        "` is not mechanism ", k, " of this plan.")
    }
    wrote <- rec$version %||% plan$version %||% "unknown"
    if (!all(c("converged", "n_warnings") %in% names(rec$part$status))) {
      stop(call. = FALSE, "fs_run(): `", expected[k], "` in `", dir,
        "` was written by an earlier build of flexySelect (", wrote,
        ") and does not say which fits converged; give a new directory.")
    }
    versions <- c(versions, wrote)
    done[[as.character(k)]] <- rec$part
  }
  current <- as.character(utils::packageVersion("flexySelect"))
  other <- setdiff(versions, current)
  if (length(other)) {
    warning(call. = FALSE, "fs_run(): `", dir, "` holds mechanisms run by ",
      "flexySelect ", paste(other, collapse = ", "), "; this is ", current,
      ", so the result may mix versions. Give a new directory to run them ",
      "all again.")
  }
  done
}


#' Draw the replicates of one mechanism and run its arms on them
#' @noRd
#' @keywords internal
.fs_run_mechanism <- function(study, k) {
  m <- study$mechanisms[[k]]
  seeds <- .fs_study_seeds(study, k)
  sims <- lapply(seeds$replicates, function(s) {
    tryCatch(.fs_run_draw(m, s), error = function(e) e)
  })
  undrawn <- vapply(sims, inherits, logical(1L), "error")
  part <- if (all(undrawn)) {
    list()
  } else {
    .fs_run_arms(study, m, seeds$bench, sims[!undrawn])
  }
  if (any(undrawn)) {
    part <- .fs_run_add_undrawn(part, study, m$label, sims, undrawn)
  }
  part
}


#' Add the replicates whose data could not be drawn: a failed row for each
#' arm, with the other rows renumbered to the plan's replicates
#' @noRd
#' @keywords internal
.fs_run_add_undrawn <- function(part, study, label, sims, undrawn) {
  drawn <- which(!undrawn)
  for (nm in c("status", "estimates")) {
    if (!is.null(part[[nm]])) {
      part[[nm]]$replicate <- drawn[part[[nm]]$replicate]
    }
  }
  code <- vapply(sims[undrawn], function(e) {
    if (inherits(e, "flexybayes_refusal")) e$reason_code else NA_character_
  }, character(1L))
  why <- paste0("The data could not be drawn: ",
    vapply(sims[undrawn], conditionMessage, character(1L)))
  arms <- c(study$methods, study$references)
  failed <- do.call(rbind, lapply(arms, function(arm) {
    data.frame(mechanism = label, arm = arm,
      kind = if (arm %in% study$methods) "selector" else "reference",
      replicate = which(undrawn), status = "failed", reason_code = code,
      message = why, n_selected = NA_integer_, converged = NA,
      n_warnings = NA_integer_, stringsAsFactors = FALSE)
  }))
  status <- rbind(part$status, failed)
  part$status <- status[order(match(status$arm, arms), status$replicate), ,
    drop = FALSE]
  part
}


#' Run every arm of one mechanism on the replicates drawn from it
#' @noRd
#' @keywords internal
.fs_run_arms <- function(study, m, bench_seed, sims) {
  n_rep <- length(sims)

  # Selectors, one benchmark per method --------------------------------------
  benches <- lapply(study$methods, function(id) {
    fs_benchmark(sims, .fs_study_method(study, id),
      seed = .fs_run_method_seed(bench_seed, id))
  })
  names(benches) <- study$methods

  if (study$target == "support") {
    status <- do.call(rbind, lapply(study$methods, function(id) {
      .fs_run_status_from_bench(m$label, id, benches[[id]]$status)
    }))
    performance <- do.call(rbind, lapply(study$methods, function(id) {
      perf <- fs_ademp(benches[[id]], study$aims, sims,
        mechanism = rep(m$label, n_rep))$performance
      if (is.null(perf) || !nrow(perf)) {
        return(NULL)
      }
      perf$mechanism <- m$label
      perf
    }))
    return(list(status = status, performance = performance))
  }

  # Target effect: selectors, then references ---------------------------------
  arms <- list()
  for (id in study$methods) {
    st <- benches[[id]]$status
    sel <- lapply(benches[[id]]$results, `[[`, "selected")
    arms[[id]] <- .fs_run_effect_arm(m$label, id, "selector", sims, sel,
      .fs_run_status_from_bench(m$label, id, st))
  }
  for (ref in study$references) {
    arms[[ref]] <- .fs_run_reference_arm(m, ref, sims)
  }
  status <- do.call(rbind, lapply(arms, `[[`, "status"))
  estimates <- do.call(rbind, lapply(arms, `[[`, "estimates"))
  performance <- do.call(rbind, lapply(arms, `[[`, "performance"))

  roles <- NULL
  checks <- NULL
  if (m$kind == "regime" && !is.null(performance)) {
    performance$rmse_known <- vapply(seq_len(nrow(performance)), function(i) {
      a <- arms[[performance$arm[i]]]
      .fs_run_rmse_known(m, a$sets)
    }, numeric(1L))
    roles <- do.call(rbind, lapply(study$methods, function(id) {
      .fs_run_roles(m$label, id, sims, arms[[id]])
    }))
    checks <- .fs_run_checks(m$label, performance,
      study$known[study$known$mechanism == m$label, , drop = FALSE])
    flagged <- checks$arm[checks$flag]
    status$status[status$arm %in% flagged & status$status == "selected"] <-
      "generator_flag"
  }
  list(status = status, estimates = estimates, performance = performance,
    roles = roles, checks = checks)
}


#' Draw one replicate of a mechanism under its seed
#' @noRd
#' @keywords internal
.fs_run_draw <- function(m, seed) {
  if (m$kind == "regime") {
    return(fs_plant(regime = m$regime, n = m$args$n, seed = seed,
      protect = m$args$protect %||% TRUE))
  }
  gen <- switch(m$source, fs_design = fs_design, fs_implant = fs_implant,
    fs_plant = fs_plant)
  do.call(gen, c(m$args, list(seed = seed)))
}


#' A method's benchmark seed: the mechanism's seed and the method id only
#'
#' The first seven hex digits of the md5 of their canonical text, added to
#' the mechanism's seed, so no other method changes it.
#' @noRd
#' @keywords internal
.fs_run_method_seed <- function(bench, id) {
  h <- strtoi(substr(.fs_plan_hash(list(id = id)), 1L, 7L), 16L)
  as.integer((as.numeric(bench) + h) %% .Machine$integer.max)
}


#' Status rows of one selector from its benchmark's status table
#' @noRd
#' @keywords internal
.fs_run_status_from_bench <- function(label, id, st) {
  data.frame(
    mechanism = label, arm = id, kind = "selector",
    replicate = st$replicate,
    status = ifelse(st$status == "error", "failed", st$status),
    reason_code = st$reason_code, message = st$message,
    n_selected = st$n_selected, converged = st$converged,
    n_warnings = st$n_warnings, stringsAsFactors = FALSE
  )
}


#' Estimate the effect after each replicate's selection, one replicate at a
#' time, so a replicate that fails does not stop the others
#' @noRd
#' @keywords internal
.fs_run_effect_arm <- function(
  label,
  arm,
  kind,
  sims,
  sets,
  status,
  adjust = "selected"
) {
  est <- vector("list", length(sims))
  for (r in seq_along(sims)) {
    if (status$status[r] != "selected") {
      next
    }
    one <- tryCatch(
      fs_effect(sims[[r]], adjust = adjust,
        selections = if (adjust == "selected") list(sets[[r]])),
      error = function(e) e
    )
    if (inherits(one, "error")) {
      code <- if (inherits(one, "flexybayes_refusal")) one$reason_code else
        NA_character_
      status$status[r] <- if (is.na(code)) "failed" else "declined"
      status$reason_code[r] <- code
      status$message[r] <- conditionMessage(one)
      next
    }
    one[c("sim", "resid_outcomes", "resid_cor", "rho")] <- NULL
    est[[r]] <- cbind(mechanism = label, arm = arm, kind = kind,
      replicate = r, one, stringsAsFactors = FALSE)
  }
  estimates <- do.call(rbind, est)
  performance <- NULL
  if (!is.null(estimates) && nrow(estimates) >= 2L) {
    performance <- cbind(mechanism = label, arm = arm, kind = kind,
      fs_effect_ademp(estimates), stringsAsFactors = FALSE)
  }
  ok <- status$status == "selected"
  list(status = status, estimates = estimates, performance = performance,
    sets = lapply(seq_along(sims), function(r) {
      if (!ok[r]) {
        return(NULL)
      }
      names_x <- colnames(sims[[r]]$problem$x)
      names_x[.fs_as_columns(sets[[r]], names_x)]
    }))
}


#' One reference adjustment set as an arm
#' @noRd
#' @keywords internal
.fs_run_reference_arm <- function(m, ref, sims) {
  n_rep <- length(sims)
  status <- data.frame(mechanism = m$label, arm = ref, kind = "reference",
    replicate = seq_len(n_rep), status = "selected",
    reason_code = NA_character_, message = NA_character_,
    n_selected = NA_integer_, converged = NA, n_warnings = NA_integer_,
    stringsAsFactors = FALSE)
  if (ref %in% c("none", "all", "valid")) {
    sets <- if (ref == "none") {
      rep(list(character(0L)), n_rep)
    } else if (ref == "all") {
      lapply(sims, function(s) colnames(s$problem$x))
    } else {
      lapply(sims, function(s) s$truth$causal$valid %||% character(0L))
    }
    return(.fs_run_effect_arm(m$label, ref, "reference", sims, sets, status,
      adjust = ref))
  }
  # "optimal": the optimal valid set, as a fixed selection.
  o <- .fs_adjustment_optimal(m$regime, 10L)
  if (is.null(o)) {
    status$status <- "declined"
    known <- m$regime$identified && (m$regime$estimand != "total" ||
      !.fs_optimal_searched(m$regime, 10L))
    status$reason_code <- if (known) "causal_optimal_set_not_determined" else
      "causal_effect_not_identified"
    status$message <- paste0("fs_run(): mechanism `", m$label, "` has ",
      if (!known) {
        "no valid adjustment set, so no optimal one."
      } else if (m$regime$estimand != "total") {
        paste0("a direct effect as its estimand, and the optimal set is ",
          "defined for a total effect.")
      } else {
        paste0("a valid adjustment set, but its graph does not give the ",
          "optimal one and its controls are more than the 10 that are ",
          "searched.")
      })
    return(list(status = status, estimates = NULL, performance = NULL,
      sets = vector("list", n_rep)))
  }
  .fs_run_effect_arm(m$label, ref, "reference", sims, rep(list(o), n_rep),
    status)
}


#' Population RMSE of the sets an arm adjusted for, in a regime
#' @noRd
#' @keywords internal
.fs_run_rmse_known <- function(m, sets) {
  r <- m$regime
  n <- m$args$n
  sets <- Filter(Negate(is.null), sets)
  if (!length(sets)) {
    return(NA_real_)
  }
  sq <- vapply(sets, function(s) {
    fit <- union(s, r$select$node)
    k <- length(fit)
    if (n <= k + 3) {
      return(NA_real_)
    }
    (.fs_regime_slope(r, fit) - r$effect)^2 +
      .fs_regime_avar(r, fit) / (n - k - 3)
  }, numeric(1L))
  sqrt(mean(sq))
}


#' Share of each causal role a selector kept, over its selected replicates
#' @noRd
#' @keywords internal
.fs_run_roles <- function(label, id, sims, arm) {
  ok <- which(arm$status$status == "selected")
  if (!length(ok)) {
    return(NULL)
  }
  sc <- fs_score(sims[ok], arm$sets[ok], by = "role")$summary
  cbind(mechanism = label, arm = id, sc, stringsAsFactors = FALSE)
}


#' Generator check: each reference's simulated bias and SE against the
#' exact values known before the run, in units of their Monte Carlo SE
#'
#' The Monte Carlo SEs are those of Morris et al. (2019, Table 6) with the
#' exact SE in place of the empirical one: the check asks whether the
#' simulation agrees with the closed form, so its SEs are taken under that
#' agreement. The empirical SE of a few replicates is too noisy to scale its
#' own test.
#' @noRd
#' @keywords internal
.fs_run_checks <- function(label, performance, known) {
  ref <- performance[performance$kind == "reference", , drop = FALSE]
  if (!nrow(ref) || is.null(known) || !nrow(known)) {
    return(NULL)
  }
  i <- match(ref$arm, known$reference)
  out <- data.frame(
    mechanism = label, arm = ref$arm,
    bias_known = known$bias[i], bias = ref$bias,
    bias_z = (ref$bias - known$bias[i]) / (known$se[i] / sqrt(ref$n_sim)),
    se_known = known$se[i], emp_se = ref$emp_se,
    se_z = (ref$emp_se - known$se[i]) /
      (known$se[i] / sqrt(2 * (ref$n_sim - 1))),
    stringsAsFactors = FALSE
  )
  out$flag <- (!is.na(out$bias_z) & abs(out$bias_z) > 4) |
    (!is.na(out$se_z) & abs(out$se_z) > 4)
  out
}


#' Counts of cells per mechanism and arm, in the order they were run
#' @noRd
#' @keywords internal
.fs_run_cells <- function(status) {
  key <- paste(status$mechanism, status$arm, sep = "\r")
  groups <- split(status, factor(key, levels = unique(key)))
  out <- do.call(rbind, lapply(groups, function(g) {
    data.frame(mechanism = g$mechanism[1L], arm = g$arm[1L],
      kind = g$kind[1L], run = nrow(g),
      selected = sum(g$status == "selected"),
      declined = sum(g$status == "declined"),
      failed = sum(g$status == "failed"),
      generator_flag = sum(g$status == "generator_flag"),
      not_converged = sum(g$converged %in% FALSE),
      stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}
