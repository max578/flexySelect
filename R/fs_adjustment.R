# fs_adjustment.R -- the population cost of adjusting for each set of
# controls in a causal regime: the coefficient of the treatment, its bias,
# whether the set is a valid adjustment set, and the variance of the
# least-squares estimate, asymptotic and at a stated sample size; with the
# optimal valid set of Henckel, Perkovic and Maathuis (2022).


#' The population cost of each adjustment set in a regime
#'
#' @description
#' For every set of observed controls of a regime, or for the sets given,
#' returns the population coefficient of the treatment when the outcome is
#' regressed on the treatment and the set, its bias against the estimand,
#' whether the set is a valid adjustment set, and the variance of the
#' least-squares estimate. The valid set with the smallest variance is
#' marked as optimal.
#'
#' @details
#' **Variance.** Every node of a regime is Gaussian, so the least-squares
#' coefficient of the treatment \eqn{X} from \eqn{n} rows, in the regression
#' of the outcome \eqn{Y} on \eqn{X}, a set \eqn{S} and an intercept, has
#' variance
#' \deqn{\frac{\sigma^2_{Y \cdot XS}}{(n - |S| - 3)\, \sigma^2_{X \cdot S}},}
#' where \eqn{\sigma^2_{A \cdot B}} is the residual variance of \eqn{A}
#' given \eqn{B} in the implied covariance. The ratio without the sample
#' size, `avar`, is the asymptotic variance of Henckel et al. (2022,
#' proposition 1 and eq. 3, p.585). The
#' finite-sample factor \eqn{n - |S| - 3} is the mean of the inverse of a
#' Wishart matrix on \eqn{n - 1} degrees of freedom, so `se` is exact at
#' every \eqn{n > |S| + 3}, not only in the limit. `rmse` adds the squared
#' bias.
#'
#' **Validity.** A set is valid when `dagitty::isAdjustmentSet()` accepts
#' it for the total effect. Validity is not assessed for a direct effect,
#' and `valid` and `optimal` are then `NA`. A node on which the regime's
#' sample is selected is in every fit, as it is in [fs_effect()]. Selecting
#' rows on a regressor leaves the least-squares coefficients of that
#' regression unchanged, so the costs stay those of the population.
#'
#' **The optimal set.** Among the valid sets, the one with the smallest
#' asymptotic variance. When the graph's optimal set
#' \eqn{O(X, Y) = \mathrm{pa}(\mathrm{cn}) \setminus \mathrm{forb}}
#' (Henckel et al. 2022, definition 1 and theorem 3, p.590) holds observed
#' nodes only, it is that set, and it is the optimal set whatever the
#' coefficients. With hidden nodes the best set can depend on the
#' coefficients (their example 5, p.597). Otherwise,
#' and whenever a selection node is in every fit, it is found by trying
#' every set of the observed controls, when there are at most
#' `max_controls` of them. With more, the optimal set is not determined:
#' `optimal` is `NA` on the valid sets and the attribute is `NULL`. A regime
#' whose estimand is not identified has no optimal set.
#'
#' When the graph has no path from the treatment to the outcome, the effect
#' is zero and the definition of \eqn{O(X, Y)} does not apply. The set is then
#' the outcome's parents if they are observed and no descendant of the outcome
#' is, which is \eqn{O(X, Y)} once an edge of coefficient 0 joins the
#' treatment to the outcome. Otherwise it is found by the search.
#'
#' **Sets.** With `sets = NULL`, every subset of the observed controls when
#' there are at most `max_controls` of them; otherwise the empty set, all
#' controls, the minimal adjustment sets of the regime and the optimal set.
#'
#' @param regime An `fs_regime`, or the name of a preset of [fs_regimes()].
#' @param sets `NULL`, or a list of character vectors, each a set of
#'   observed controls.
#' @param n Optional sample size. With it, `se` and `rmse` are the standard
#'   error and the root mean squared error at that size.
#' @param max_controls The largest number of controls for which every
#'   subset is tried.
#'
#' @returns A data frame with one row per set: `set` (a label such as
#'   `"{Z, W}"`), `controls` (a list column with the set), `size`,
#'   `valid`, `optimal`, `slope`, `bias`, `avar`, and with `n` also `se`
#'   and `rmse`. The attribute `"optimal"` holds the optimal set, or `NULL`
#'   when there is none or it was not determined.
#'
#' @references
#' Henckel, L., Perkovic, E., & Maathuis, M. H. (2022). Graphical criteria
#' for efficient total effect estimation via adjustment in causal linear
#' models. *Journal of the Royal Statistical Society Series B: Statistical
#' Methodology*, 84(2), 579--599. \doi{10.1111/rssb.12451}
#'
#' @seealso [fs_regime()] for the regime, [fs_effect()] for the estimates
#'   these costs describe.
#'
#' @examples
#' if (requireNamespace("dagitty", quietly = TRUE)) {
#'   # An instrument costs variance only; with a hidden confounder it also
#'   # amplifies the bias.
#'   fs_adjustment("cinelli_9", n = 200L)
#'   fs_adjustment("cinelli_10", n = 200L)
#' }
#'
#' @export
fs_adjustment <- function(regime, sets = NULL, n = NULL, max_controls = 10L) {
  if (is.character(regime) && length(regime) == 1L) {
    regime <- fs_regime(regime)
  }
  .check_fs_adjustment_args(regime, sets, n, max_controls)
  r <- regime
  controls <- .fs_adjustment_controls(r)
  always <- r$select$node

  # The optimal valid set ------------------------------------------------------
  optimal <- .fs_adjustment_optimal(r, max_controls)
  searched <- .fs_optimal_searched(r, max_controls)

  # The sets to cost -----------------------------------------------------------
  if (is.null(sets)) {
    sets <- if (length(controls) <= max_controls) {
      .fs_subsets(controls)
    } else {
      c(list(character(0L), controls), r$sets,
        if (!is.null(optimal)) list(optimal))
    }
  }
  sets <- lapply(sets, function(s) controls[controls %in% s])
  sets <- sets[!duplicated(vapply(sets, .fs_set_label, character(1L)))]

  # Cost of each set -----------------------------------------------------------
  rows <- lapply(sets, function(s) {
    fit <- union(s, always)
    slope <- .fs_regime_slope(r, fit)
    avar <- .fs_regime_avar(r, fit)
    valid <- if (r$estimand == "total") {
      .fs_adjustment_valid(r, fit)
    } else {
      NA
    }
    data.frame(
      set = .fs_set_label(s), size = length(s), valid = valid,
      optimal = if (r$estimand != "total" || (valid && !searched)) {
        NA
      } else {
        !is.null(optimal) && setequal(s, optimal)
      },
      slope = slope, bias = slope - r$effect, avar = avar,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$controls <- I(sets)
  out <- out[, c("set", "controls", "size", "valid", "optimal", "slope",
    "bias", "avar")]
  if (!is.null(n)) {
    k <- out$size + length(always)
    out$se <- ifelse(n > k + 3, sqrt(out$avar / (n - k - 3)), NA_real_)
    out$rmse <- sqrt(out$bias^2 + out$se^2)
  }
  rownames(out) <- NULL
  attr(out, "optimal") <- optimal
  out
}


# Internal helpers --------------------------------------------------------------

#' Validate the arguments of fs_adjustment()
#' @noRd
#' @keywords internal
.check_fs_adjustment_args <- function(regime, sets, n, max_controls) {
  if (!inherits(regime, "fs_regime")) {
    stop(call. = FALSE, "fs_adjustment(): `regime` must be an fs_regime or ",
      "the name of a preset.")
  }
  if (!is.null(sets)) {
    controls <- .fs_adjustment_controls(regime)
    ok <- is.list(sets) && all(vapply(sets, function(s) {
      is.character(s) && !anyNA(s) && all(s %in% controls)
    }, logical(1L)))
    if (!ok) {
      stop(call. = FALSE, "fs_adjustment(): `sets` must be a list of sets ",
        "of observed controls, from ", paste(controls, collapse = ", "), ".")
    }
  }
  if (!is.null(n) && !.fs_is_count(n, 1L)) {
    stop(call. = FALSE, "fs_adjustment(): `n` must be a whole number.")
  }
  if (!.fs_is_count(max_controls, 0L)) {
    stop(call. = FALSE, "fs_adjustment(): `max_controls` must be a whole ",
      "number.")
  }
  invisible(TRUE)
}


#' Observed controls of a regime, in causal order, less any selection node
#' @noRd
#' @keywords internal
.fs_adjustment_controls <- function(r) {
  setdiff(r$roles$node, r$select$node)
}


#' Asymptotic variance of the treatment's coefficient given a set of controls
#'
#' sigma2_{Y.XS} / sigma2_{X.S} from the implied covariance (Henckel et al.
#' 2022). The variance at n rows is this over n - |S| - 3.
#' @noRd
#' @keywords internal
.fs_regime_avar <- function(r, set = character(0L)) {
  s <- r$sigma
  .fs_resid_var(s, r$outcome, c(r$treatment, set)) /
    .fs_resid_var(s, r$treatment, set)
}


#' Residual variance of one node given others in a covariance matrix
#' @noRd
#' @keywords internal
.fs_resid_var <- function(s, target, given) {
  if (!length(given)) {
    return(s[target, target])
  }
  s[target, target] - as.vector(s[target, given, drop = FALSE] %*%
    solve(s[given, given, drop = FALSE], s[given, target]))
}


#' Whether a set of observed nodes is a valid adjustment set (total effect)
#' @noRd
#' @keywords internal
.fs_adjustment_valid <- function(r, set) {
  isTRUE(dagitty::isAdjustmentSet(r$graph, Z = set, exposure = r$treatment,
    outcome = r$outcome))
}


#' Henckel's optimal set O(X, Y) read from the regime's edges, or NULL
#'
#' cn: nodes other than X on a causal path from X to Y; forb: the
#' descendants of cn, and X; O = pa(cn) minus forb. Taken from the edge
#' list so that an edge with coefficient 0 still counts. Without a causal
#' path cn is empty and O is not defined. An edge X -> Y of coefficient 0
#' then changes neither the covariance nor, when no descendant of Y is
#' observed, the valid sets, and it makes cn = Y. NULL when a descendant of
#' Y is observed.
#' @noRd
#' @keywords internal
.fs_optimal_graph <- function(r) {
  parts <- strsplit(names(r$coef), "->", fixed = TRUE)
  from <- vapply(parts, `[[`, character(1L), 1L)
  to <- vapply(parts, `[[`, character(1L), 2L)
  reach <- function(v, a, b) {
    out <- v
    frontier <- v
    while (length(frontier)) {
      nxt <- setdiff(b[a %in% frontier], out)
      out <- c(out, nxt)
      frontier <- nxt
    }
    out
  }
  x <- r$treatment
  cn <- intersect(setdiff(reach(x, from, to), x), reach(r$outcome, to, from))
  if (!length(cn)) {
    if (any(setdiff(reach(r$outcome, from, to), r$outcome) %in% r$observed)) {
      return(NULL)
    }
    cn <- r$outcome
  }
  forb <- union(reach(cn, from, to), x)
  o <- setdiff(unique(from[to %in% cn]), forb)
  r$nodes[r$nodes %in% o]
}


#' The optimal set the graph alone gives, or NULL when a search is needed
#' @noRd
#' @keywords internal
.fs_optimal_from_graph <- function(r) {
  if (!is.null(r$select)) {
    return(NULL)
  }
  o <- .fs_optimal_graph(r)
  if (all(o %in% r$observed)) o else NULL
}


#' Whether the optimal set of a total effect can be determined: FALSE when
#' the graph does not give it and the controls are too many to search
#' @noRd
#' @keywords internal
.fs_optimal_searched <- function(r, max_controls) {
  !r$identified || length(.fs_adjustment_controls(r)) <= max_controls ||
    !is.null(.fs_optimal_from_graph(r))
}


#' The optimal valid set of a regime for its total effect, or NULL
#' @noRd
#' @keywords internal
.fs_adjustment_optimal <- function(r, max_controls) {
  if (r$estimand != "total" || !r$identified) {
    return(NULL)
  }
  o <- .fs_optimal_from_graph(r)
  if (!is.null(o)) {
    return(o)
  }
  always <- r$select$node
  controls <- .fs_adjustment_controls(r)
  if (length(controls) > max_controls) {
    return(NULL)
  }
  best <- NULL
  best_avar <- Inf
  for (s in .fs_subsets(controls)) {
    fit <- union(s, always)
    if (.fs_adjustment_valid(r, fit)) {
      v <- .fs_regime_avar(r, fit)
      if (v < best_avar - 1e-12) {
        best <- s
        best_avar <- v
      }
    }
  }
  best
}


#' Every subset of a character vector, smallest first
#' @noRd
#' @keywords internal
.fs_subsets <- function(v) {
  out <- list(character(0L))
  for (k in seq_along(v)) {
    out <- c(out, lapply(utils::combn(length(v), k, simplify = FALSE),
      function(i) v[i]))
  }
  out
}


#' Label a set of controls as "{A, B}"
#' @noRd
#' @keywords internal
.fs_set_label <- function(s) {
  paste0("{", paste(s, collapse = ", "), "}")
}
