# fs_method.R -- selection methods as objects, and the registry of the
# methods the package ships.
#
# A method declares what it fits (response families, the route by which it
# meets random effects, the backend packages it needs, its tuning parameters
# with defaults) and carries a `run` function. fs_select() reads the
# declarations to decline before running, and fs_benchmark() runs every
# method on every simulation. The registry is built from the method files
# each time it is read, so counts drawn from it are never typed by hand.

#' Define a selection method
#'
#' @description
#' Wraps a selection procedure with the declarations [fs_select()] reads
#' before running it: the response families it fits, the route by which it
#' meets random effects, the packages it needs and its tuning parameters.
#'
#' @details
#' `run` is called as `run(problem, tuning)`, with `problem` an
#' [fs_problem()] and `tuning` the named list of tuning values in force. It
#' returns a list with
#'
#'   * `selected`: the selected columns of `problem$x`, as indices;
#'   * `scores` (optional): one number per column, larger meaning more
#'     likely to be true;
#'   * `score_type` (optional): `"ranking"` or `"probability"`;
#'   * `estimates` (optional): one estimated effect per column on the
#'     linear-predictor scale;
#'   * `path` (optional): the supports along the method's path, as a list of
#'     column-index vectors in the order the path visits them.
#'
#' Routes, as in the package design: `"native"` methods fit random effects
#' themselves; `"whitened"` methods run on a Gaussian response rotated by a
#' plug-in covariance; `"working_response"` methods run on a linearised
#' non-Gaussian response; `"bayes"` methods fit the joint model through
#' 'flexyBayes'. On every route, a method runs on a problem with random
#' effects only when `carries` names every random structure the problem has,
#' and declines otherwise. A native method declares in `carries` exactly the
#' structures its backend fits, and in `requires` those it cannot run
#' without: a problem missing one of them is declined.
#'
#' @param id Short identifier, unique in a benchmark.
#' @param name Readable name of the method.
#' @param run Function of `problem` and `tuning`, described in Details.
#' @param families Response families the method fits, from `"gaussian"`,
#'   `"binomial"`, `"poisson"` and `"negbin"`.
#' @param route How the method meets random effects: `"whitened"`,
#'   `"native"`, `"working_response"` or `"bayes"`.
#' @param output What the method returns beyond a selected set:
#'   `"set"`, `"ranking"`, `"probability"` or `"path"`.
#' @param backend Character vector of packages the method needs, empty for
#'   none.
#' @param tuning Named list of tuning parameters and their defaults.
#' @param controls The error rate the method claims to control (for example
#'   `"FDR"`), or `NA` for none.
#' @param carries The random structures the method fits, from `"groups"`
#'   (grouped intercepts), `"slopes"` and `"relmat"`. Empty for none.
#' @param requires The structures, among those in `carries`, that a problem
#'   must have for the method to run. Empty for none.
#' @param protects Whether the method keeps the protected columns of a
#'   problem (see [fs_problem()]) in every fit, unpenalised. A method that
#'   does not declines a problem that has them.
#' @param maturity `"established"` for a method with a published or
#'   maintained source, `"experimental"` for one the package proposes. An
#'   experimental method is never a default.
#'
#' @returns An object of class `fs_method`.
#'
#' @seealso [fs_methods()] lists the methods the package ships,
#'   [fs_select()] runs one.
#'
#' @examples
#' top_two <- fs_method("top_two", "Two largest marginal correlations",
#'   run = function(problem, tuning) {
#'     r <- abs(stats::cor(problem$x, problem$y))[, 1L]
#'     list(selected = order(r, decreasing = TRUE)[1:2], scores = r)
#'   },
#'   output = "ranking")
#' sim <- fs_design(n = 100L, p = 10L, n_true = 2L, seed = 1L)
#' fs_select(sim$problem, top_two)
#'
#' @export
fs_method <- function(
  id,
  name,
  run,
  families = c("gaussian", "binomial", "poisson", "negbin"),
  route = c("whitened", "native", "working_response", "bayes"),
  output = c("set", "ranking", "probability", "path"),
  backend = character(0L),
  tuning = list(),
  controls = NA_character_,
  carries = character(0L),
  requires = character(0L),
  protects = FALSE,
  maturity = c("established", "experimental")
) {
  maturity <- .fs_arg_in(maturity, "maturity",
    c("established", "experimental"))
  route <- .fs_arg_in(route, "route",
    c("whitened", "native", "working_response", "bayes"))
  output <- .fs_arg_in(output, "output",
    c("set", "ranking", "probability", "path"))
  method <- structure(
    list(id = id, name = name, run = run, families = families,
      route = route, output = output, backend = backend, tuning = tuning,
      controls = controls, carries = carries, requires = requires,
      protects = protects, maturity = maturity),
    class = "fs_method"
  )
  .validate_fs_method(method)
}


#' Take the first of a default vector, or check a given string against it
#' @noRd
#' @keywords internal
.fs_arg_in <- function(value, arg, choices) {
  if (identical(value, choices)) {
    return(choices[[1L]])
  }
  if (!is.character(value) || length(value) != 1L || !value %in% choices) {
    stop(call. = FALSE, "`", arg, "` must be one of ",
      paste0("\"", choices, "\"", collapse = ", "), ".")
  }
  value
}


#' Check the declarations of an fs_method and return it
#' @noRd
#' @keywords internal
.validate_fs_method <- function(method) {
  is_string <- function(s) is.character(s) && length(s) == 1L && nzchar(s)
  if (!is_string(method$id) || !is_string(method$name)) {
    stop(call. = FALSE, "`id` and `name` must be non-empty strings.")
  }
  if (!is.function(method$run) ||
      !all(c("problem", "tuning") %in% names(formals(method$run)))) {
    stop(call. = FALSE, "`run` must be a function of `problem` and `tuning`.")
  }
  known <- c("gaussian", "binomial", "poisson", "negbin")
  if (!is.character(method$families) || !length(method$families) ||
      !all(method$families %in% known)) {
    stop(call. = FALSE, "`families` must be drawn from ",
      paste0("\"", known, "\"", collapse = ", "), ".")
  }
  structures <- c("groups", "slopes", "relmat")
  if (!is.character(method$carries) || !all(method$carries %in% structures)) {
    stop(call. = FALSE, "`carries` must be drawn from ",
      paste0("\"", structures, "\"", collapse = ", "), ".")
  }
  if (!is.character(method$requires) ||
      !all(method$requires %in% method$carries)) {
    stop(call. = FALSE, "`requires` must be drawn from `carries`.")
  }
  if (!is.character(method$backend)) {
    stop(call. = FALSE, "`backend` must be a character vector of packages.")
  }
  if (!is.logical(method$protects) || length(method$protects) != 1L ||
      is.na(method$protects)) {
    stop(call. = FALSE, "`protects` must be TRUE or FALSE.")
  }
  tuning <- method$tuning
  if (!is.list(tuning) || (length(tuning) &&
      (is.null(names(tuning)) || any(!nzchar(names(tuning)))))) {
    stop(call. = FALSE, "`tuning` must be a named list of defaults.")
  }
  method
}


#' Record in a wrapper the method it wraps
#'
#' The wrapper's `run` holds the base method in its environment, where a plan
#' hash cannot see it. The record is the base's declarations and the code of
#' its `run`, so two wrappers round different methods differ as objects.
#' @noRd
#' @keywords internal
.fs_with_base <- function(method, base) {
  method$base <- .fs_study_method_record(base)
  method
}


#' Tuning values as R code, one string: `q = 0.1, adjust = "BH"`
#' @noRd
#' @keywords internal
.fs_tuning_text <- function(tuning) {
  if (!length(tuning)) {
    return("")
  }
  values <- vapply(tuning, function(v) {
    paste(deparse(v, width.cutoff = 500L), collapse = " ")
  }, character(1L))
  paste(names(tuning), "=", values, collapse = ", ")
}


#' The methods shipped with the package
#'
#' @description
#' Lists the registry: every method [fs_select()] and [fs_benchmark()] can
#' be given by its identifier.
#'
#' @details
#' The `tuning` column gives the names and defaults of the values that
#' [fs_select()] takes in `...`. A selection or stopping rule is one of them
#' where the method has a choice, for example `rule = "1se"` for the
#' one-standard-error rule. The `controls` column gives the error rate a
#' method claims to control, at the target its tuning states: `"FDR"` is the
#' false-discovery rate and `"PFER"` the expected number of false
#' selections. The claim is that of the method's source under its own
#' assumptions.
#'
#' `mirror_mds` takes `plus1 = TRUE`, a more cautious cutoff in each split,
#' and `ties = "keep"`, which drops columns of equal inclusion rate together
#' or not at all. Use both or neither: in simulations the false discovery
#' rate stayed under its target only with `plus1 = TRUE`. With fewer than
#' `1 / fdr` true predictors that option usually selects nothing.
#'
#' **Selecting covariates for a treatment effect.** Two methods choose the
#' covariates to adjust for. Both read the treatment from the one protected
#' column of the problem (`protect` in [fs_problem()]), and both take a
#' Gaussian response without random effects.
#'
#'   * `post_double` (Belloni, Chernozhukov and Hansen 2014) keeps every
#'     candidate chosen by a lasso of the treatment or by a lasso of the
#'     response. It keeps strong instruments, which cost precision. The
#'     paper's jackknife standard errors allow unequal variances, and the
#'     standard errors of [fs_effect()] do not.
#'   * `outcome_adaptive_lasso` (Shortreed and Ertefaie 2017) models a
#'     two-valued treatment, and penalises each candidate by its weakness in
#'     the response model. It needs at least three more rows than
#'     candidates. The paper then estimates the effect by inverse-probability
#'     weighting. [fs_effect()] adjusts by regression, so its estimate can
#'     differ from the paper's. The authors' code never sets a coefficient
#'     to exactly zero and counts any above 1e-8 as selected, so it selects
#'     more. In the paper's first scenario with 200 rows and 20 candidates it
#'     selects 11% of the candidates that matter to neither model and 16% of
#'     those that matter to the treatment alone, against 7% and 10% here.
#'     The weighted effect estimates were equally accurate.
#'
#' Neither method can tell a confounder from a mediator or a collider. Offer
#' them only candidates fixed before the treatment.
#'
#' @references
#' Belloni, A., Chernozhukov, V., & Hansen, C. (2014). Inference on
#' treatment effects after selection among high-dimensional controls. *The
#' Review of Economic Studies*, 81(2), 608--650. \doi{10.1093/restud/rdt044}
#'
#' Shortreed, S. M., & Ertefaie, A. (2017). Outcome-adaptive lasso: Variable
#' selection for causal inference. *Biometrics*, 73(4), 1111--1122.
#' \doi{10.1111/biom.12679}
#'
#' @param maturity `"established"` (the default) lists the methods with a
#'   published or long-used rule; `"all"` adds the experimental ones, which
#'   run only when asked for by name.
#'
#' @returns A data frame with one row per method and columns `id`, `name`,
#'   `route`, `families` (comma-separated), `output`, `backend`
#'   (comma-separated, empty for none), `protects` (whether it keeps a
#'   problem's protected columns), `maturity`, `available` (whether
#'   every backend package is installed), `controls` (the error rate the
#'   method claims to control, `NA` for none) and `tuning` (its tuning
#'   values and their defaults, empty for none).
#'
#' @seealso [fs_method()] to define a method of your own.
#'
#' @examples
#' \donttest{
#' fs_methods()
#' }
#'
#' @export
fs_methods <- function(maturity = c("established", "all")) {
  maturity <- .fs_arg_in(maturity, "maturity", c("established", "all"))
  registry <- .fs_registry()
  if (maturity == "established") {
    keep <- vapply(registry, function(m) {
      identical(m$maturity, "established")
    }, logical(1L))
    registry <- registry[keep]
  }
  field <- function(f) {
    vapply(registry, function(m) paste(m[[f]], collapse = ","), character(1L))
  }
  data.frame(
    id = field("id"),
    name = field("name"),
    route = field("route"),
    families = field("families"),
    output = field("output"),
    backend = field("backend"),
    protects = vapply(registry, function(m) isTRUE(m$protects), logical(1L)),
    maturity = field("maturity"),
    available = vapply(registry, function(m) {
      length(.fs_missing_backend(m)) == 0L
    }, logical(1L)),
    controls = vapply(registry, function(m) {
      as.character(m$controls)
    }, character(1L)),
    tuning = vapply(registry, function(m) {
      .fs_tuning_text(m$tuning)
    }, character(1L)),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}


#' The registry as a named list of fs_method objects
#' @noRd
#' @keywords internal
.fs_registry <- function() {
  methods <- list(
    .fs_method_marginal_bh(),
    .fs_method_forward(),
    .fs_method_lasso(),
    .fs_method_elastic_net(),
    .fs_method_group_lasso(),
    .fs_method_sparse_group_lasso(),
    .fs_method_adaptive_lasso(),
    .fs_method_relaxed_lasso(),
    .fs_method_mcp(),
    .fs_method_scad(),
    .fs_method_group_mcp(),
    .fs_method_group_scad(),
    .fs_method_sparsegl(),
    .fs_method_slope(),
    .fs_method_l0_learn(),
    .fs_method_best_subset(),
    .fs_method_glinternet(),
    .fs_method_hiernet(),
    .fs_method_sis(),
    .fs_method_glmm_lasso(),
    .fs_method_glmm_pen(),
    .fs_method_rpql(),
    .fs_method_plmm(),
    .fs_method_buildmer(),
    .fs_method_horseshoe(),
    .fs_method_horseshoe_plus(),
    .fs_method_bayes_lasso(),
    .fs_method_bayes_b(),
    .fs_method_bayes_c(),
    .fs_method_bas_mpm(),
    .fs_method_ss_lasso(),
    .fs_method_susie(),
    .fs_method_spike_slab(),
    .fs_method_varbvs(),
    .fs_method_sparse_vb(),
    .fs_method_stability_stabs(),
    .fs_method_stability_sharp(),
    .fs_method_knockoff(),
    .fs_method_rf_importance(),
    .fs_method_boruta(),
    .fs_method_mirror_ds(),
    .fs_method_mirror_mds(),
    .fs_method_stg(),
    .fs_method_l0_hard_concrete(),
    .fs_method_lassonet(),
    .fs_method_vgate(),
    .fs_method_post_double(),
    .fs_method_outcome_adaptive_lasso()
  )
  names(methods) <- vapply(methods, `[[`, character(1L), "id")
  methods
}


#' An fs_method given as itself or by its registry identifier
#' @noRd
#' @keywords internal
.fs_resolve_method <- function(method) {
  if (inherits(method, "fs_method")) {
    return(method)
  }
  registry <- .fs_registry()
  if (!is.character(method) || length(method) != 1L ||
      !method %in% names(registry)) {
    stop(call. = FALSE, "`method` must be an fs_method or one of the ",
      "identifiers listed by fs_methods(); got ",
      paste(format(method), collapse = " "), ".")
  }
  registry[[method]]
}


#' The backends of a method that are not installed
#' @noRd
#' @keywords internal
.fs_missing_backend <- function(method) {
  installed <- vapply(method$backend, .fs_has_package, logical(1L))
  method$backend[!installed]
}


#' Whether a package can be loaded, the caller's random stream kept
#'
#' Some packages (torch) draw random numbers as they load.
#' @noRd
#' @keywords internal
.fs_has_package <- function(pkg) {
  .fb_sel_keep_rng(requireNamespace(pkg, quietly = TRUE))
}


#' @export
print.fs_method <- function(x, ...) {
  cat("<fs_method> ", x$id, ": ", x$name, "\n", sep = "")
  cat("  route ", x$route, "; families ", paste(x$families, collapse = ", "),
    "; output ", x$output, "\n", sep = "")
  if (length(x$backend)) {
    cat("  backend ", paste(x$backend, collapse = ", "), "\n", sep = "")
  }
  if (length(x$tuning)) {
    cat("  tuning ", .fs_tuning_text(x$tuning), "\n", sep = "")
  }
  if (!all(is.na(x$controls))) {
    cat("  claims control of ", paste(x$controls, collapse = ", "), "\n",
      sep = "")
  }
  invisible(x)
}
