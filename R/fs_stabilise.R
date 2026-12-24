# fs_stabilise.R -- complementary-pairs stability selection round any
# selection method: B pairs of disjoint halves, the base method run on each
# half, a column's selection probability taken as the share of the 2B halves
# that selected it, and the columns at or above a cutoff selected.
#
# Shah, R. D. and Samworth, R. J. (2013). Variable selection with error
# control: another look at stability selection. Journal of the Royal
# Statistical Society B 75(1), 55-80. doi:10.1111/j.1467-9868.2011.01034.x

#' Stability selection round a selection method
#'
#' @description
#' Wraps a method in complementary-pairs stability selection (Shah and
#' Samworth 2013): the method is run on both halves of `B` random splits of
#' the data, and a column is selected when the share of the `2 * B` halves
#' that selected it reaches `cutoff`.
#'
#' @details
#' Each half holds `floor(n / 2)` rows. When the problem has `groups`, the
#' halves are drawn by whole groups instead, each holding `floor(G / 2)` of
#' the `G` groups, and a relationship matrix is cut to the rows of the half.
#'
#' The wrapped method keeps the base method's families, route, backend,
#' maturity and the random structures it carries and requires, so
#' [fs_select()] declines it where it would decline the base. Its tuning
#' is the base method's tuning together with `B` and `cutoff`, and tuning
#' given to [fs_select()] reaches the base method on every half.
#'
#' The scores are the selection probabilities, on the grid `0`, `1 / (2B)`,
#' ..., `1`. For `cutoff` above one half, Theorem 1 of Shah and Samworth
#' (2013) bounds the expected number of selected columns whose selection
#' probability under the base method on half the data is at most `theta` by
#' `theta / (2 * cutoff - 1)` times the expected number of such columns the
#' base method selects on half the data.
#'
#' @param method An [fs_method()] or the identifier of a method listed by
#'   [fs_methods()].
#' @param B Number of complementary pairs of halves.
#' @param cutoff Selection probability at or above which a column is
#'   selected, in `[0, 1]`.
#'
#' @returns An object of class `fs_method`, with identifier
#'   `"<base id>_cpss"` and output `"probability"`.
#'
#' @references
#' Shah, R. D. and Samworth, R. J. (2013). Variable selection with error
#' control: another look at stability selection. *Journal of the Royal
#' Statistical Society B*, 75(1), 55-80. \doi{10.1111/j.1467-9868.2011.01034.x}
#'
#' @seealso [fs_select()] runs the wrapped method, [fs_stability()] measures
#'   agreement between selections.
#'
#' @examples
#' sim <- fs_design(n = 120L, p = 15L, n_true = 3L, r2 = 0.5, seed = 1L)
#' stable <- fs_stabilise("marginal_bh", B = 20L)
#' res <- fs_select(sim$problem, stable, seed = 1L)
#' res$selected
#' round(res$scores, 2)
#'
#' @export
fs_stabilise <- function(method, B = 50L, cutoff = 0.75) {
  base <- .fs_resolve_method(method)
  .check_fs_stabilise_tuning(B, cutoff)
  clash <- intersect(names(base$tuning), c("B", "cutoff"))
  if (length(clash)) {
    stop(call. = FALSE, "Method `", base$id, "` has its own tuning ",
      "parameter ", paste0("`", clash, "`", collapse = ", "), ", which the ",
      "stability wrapper also uses.")
  }
  wrapped <- fs_method(
    id = paste0(base$id, "_cpss"),
    name = paste0("Complementary-pairs stability selection of: ", base$name),
    run = function(problem, tuning) .fs_run_cpss(base, problem, tuning),
    families = base$families,
    route = base$route,
    output = "probability",
    backend = base$backend,
    tuning = c(base$tuning, list(B = B, cutoff = cutoff)),
    carries = base$carries,
    requires = base$requires,
    maturity = base$maturity
  )
  .fs_with_base(wrapped, base)
}


#' Check the number of pairs and the cutoff of the stability wrapper
#' @noRd
#' @keywords internal
.check_fs_stabilise_tuning <- function(B, cutoff) {
  if (!.fs_is_count(B, 1L)) {
    stop(call. = FALSE, "`B` must be a whole number of at least 1.")
  }
  if (!is.numeric(cutoff) || length(cutoff) != 1L || is.na(cutoff) ||
      cutoff < 0 || cutoff > 1) {
    stop(call. = FALSE, "`cutoff` must be a single number in [0, 1].")
  }
  invisible(TRUE)
}


#' Run the base method on both halves of B splits and threshold the shares
#' @noRd
#' @keywords internal
.fs_run_cpss <- function(base, problem, tuning) {
  B <- tuning$B
  cutoff <- tuning$cutoff
  .check_fs_stabilise_tuning(B, cutoff)
  base_tuning <- tuning[setdiff(names(tuning), c("B", "cutoff"))]
  p <- ncol(problem$x)

  # Units the halves are drawn from ------------------------------------------
  units <- if (is.null(problem$groups)) {
    seq_len(nrow(problem$x))
  } else {
    as.integer(droplevels(problem$groups))
  }
  n_units <- max(units)
  half <- n_units %/% 2L
  if (half < 2L) {
    stop(call. = FALSE, "Stability selection needs at least two ",
      if (is.null(problem$groups)) "rows" else "groups", " in each half; ",
      "the problem has ", n_units, ".")
  }
  relmat <- .fs_relmat(problem)

  # Both halves of every pair -------------------------------------------------
  counts <- numeric(p)
  for (b in seq_len(B)) {
    drawn <- sample.int(n_units, 2L * half)
    for (part in list(drawn[seq_len(half)], drawn[half + seq_len(half)])) {
      rows <- which(units %in% part)
      sub <- .fs_problem_rows(problem, rows, relmat)
      out <- base$run(sub, base_tuning)
      .check_fs_method_output(out, p, base$id)
      chosen <- unique(as.integer(out$selected))
      counts[chosen] <- counts[chosen] + 1
    }
  }
  prob <- counts / (2 * B)
  list(selected = which(prob >= cutoff), scores = prob,
    score_type = "probability")
}


#' The problem restricted to some rows, its relationship matrix cut to them
#' @noRd
#' @keywords internal
.fs_problem_rows <- function(problem, rows, relmat) {
  .new_fs_problem(
    y = problem$y[rows],
    x = problem$x[rows, , drop = FALSE],
    family = problem$family,
    groups = if (is.null(problem$groups)) NULL else
      droplevels(problem$groups[rows]),
    slopes = problem$slopes,
    relmat = if (is.null(relmat)) NULL else relmat[rows, rows, drop = FALSE],
    meta = problem$meta
  )
}
