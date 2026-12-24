# fs_nested.R -- selection among nested refitted models round any method
# that orders the columns: the base method supplies the order (the first
# entry along its path, or its scores), the nested candidates are the
# intercept-only model, the first column, the first two and so on, each
# candidate is refitted by maximum
# likelihood with the problem's random structure, and a criterion over the
# refits chooses one. The base method orders; the criterion stops.
#
# Moldovan, M. and Taylor, J. (2022). Elastic Net (Model Selection). Wiley
# StatsRef: Statistics Reference Online. doi:10.1002/9781118445112.stat08369
# (section 2.2: nested post-regularisation models over a grid of mixing
# values, chosen by a regression model-selection criterion).

#' Choose among nested refits of a method's ordering
#'
#' @description
#' Wraps a method that orders the columns (along a path or by scores) so
#' that the stopping point is chosen by a model-selection criterion over
#' maximum-likelihood refits, following section 2.2 of Moldovan and Taylor
#' (2022): the ordering gives nested candidates, each candidate is refitted
#' without penalty, and the criterion picks one.
#'
#' @details
#' The ordering is the order of first entry along the base method's `path`
#' when it returns one, and otherwise the order of its `scores`. A column
#' that leaves the path and re-enters keeps its first entry, and each exit is
#' counted as a step that is not nested. Columns that enter at the same step
#' (or share a score) enter together, and the candidate adds them as one;
#' such joint entries are counted too. A base method that returns neither a
#' path nor scores is declined.
#'
#' With `alpha` given, the base method is run once per mixing value (it
#' must have an `alpha` tuning parameter), the candidates of all runs are
#' pooled, a support met under several values is refitted once, and the
#' criterion chooses across the pool. The grid is the wrapped method's
#' `alpha` tuning value, so it is recorded with the result and `alpha` given
#' to [fs_select()] replaces it.
#'
#' Refits: `stats::lm()` or `stats::glm()` without random effects;
#' `lme4::lmer(REML = FALSE)` or `lme4::glmer()` with grouped intercepts (and
#' random slopes for the problem's `slopes`); `glmmTMB::glmmTMB()` with the
#' `nbinom2` family for a negative-binomial response. REML is never used,
#' because REML likelihoods of models with different fixed effects are not
#' comparable. A problem with a relationship matrix is declined. A refit that
#' does not converge enters the curve with a missing value and is never
#' chosen.
#'
#' The first candidate is the intercept-only model (with the problem's
#' random structure), so a design with no signal can return the empty set.
#' Candidates stop at `min(max_size, floor((n - 1 - r) / 2))` columns, with
#' `n` the number of rows refitted (the training rows of the smallest fold
#' for the criteria that use folds) and `r` the number of random-effect
#' variance and covariance parameters. A refit so has at least as many
#' residual degrees of freedom as columns. Close to `n` columns the residual
#' variance goes to zero and the likelihood to infinity, and any information
#' criterion would choose the largest refit. A problem whose cap is below
#' zero leaves no candidate, not even the intercept-only model, and is
#' declined. Where the cap removed candidates and the criterion chooses the
#' largest one left, the curve was still falling at the cap: the run warns,
#' and the size is that of the cap and not a choice of the criterion. This is
#' common with `"aic"` when the columns are as many as the rows, and with
#' `"bic"` after an ordering that is itself fitted to the response, such as
#' forward selection; `"ebic"` is the criterion for such designs.
#'
#' Criteria, by `maturity`:
#'
#'   * established: `"aic"`; `"bic"`, whose sample size is the number of rows
#'     (as `stats::BIC()` of an lme4 fit); `"ebic"`, the extended BIC of Chen
#'     and Chen (2008) with weight `gamma` on `2 * log(choose(p, k))`, the
#'     choice when the number of columns is near or above the number of rows;
#'     `"caic"`, the corrected conditional AIC of Greven and Kneib (2010)
#'     from `cAIC4::cAIC()`, for Gaussian, Poisson and Bernoulli responses
#'     (it refits once per observation for the last two, and is slow), equal
#'     to `"aic"` for a refit without random effects; `"cv_min"` and
#'     `"cv_1se"`, the K-fold cross-validated deviance (folds by
#'     whole groups when the problem has groups, predictions at population
#'     level) at its minimum and under the one-standard-error rule.
#'   * experimental: `"size_stability"`, the candidate of the size the BIC
#'     chooses most often across the training rows of the K folds;
#'     `"alpha_agreement"`, the
#'     support the BIC chooses under the most mixing values of `alpha`.
#'
#' A method wrapped with an experimental criterion is experimental.
#'
#' The three criteria that use folds run the base method again on the
#' training rows of each fold, so the held-out rows take no part in the
#' ordering they judge. A candidate of `k` columns is judged in a fold by the
#' largest nested set of that fold with at most `k` columns, and a support
#' that several mixing values give by the best of them. The base method runs
#' `1 + cv_folds` times per mixing value. Where it stops with an error on the
#' training rows of a fold, the wrapped method declines.
#'
#' The information criteria ignore that the ordering was chosen from the
#' same data, and the cross-validated deviance of the chosen candidate is the
#' smallest of several. The values choose a model; they are not a test of
#' one, nor an estimate of its error on new data.
#'
#' Scores are the inverse entry rank (`1` for the first entry, `1 / 2` for
#' the second, `0` for a column that never enters), so the ordering is scored
#' on its own. Estimates are the coefficients of the chosen refit, on the
#' linear-predictor scale. The run also returns, under `nested`, the
#' criterion curve, the chosen size, the size cap (`size_cap`) and whether
#' the choice sits at it with larger candidates removed (`at_cap`), the
#' counts of exits, joint entries and refits that did not converge, and the
#' sample size the BIC used.
#'
#' @param method An [fs_method()] or the identifier of a method listed by
#'   [fs_methods()], returning a `path` or `scores`.
#' @param criterion One of `"bic"` (the default), `"aic"`, `"ebic"`,
#'   `"caic"`, `"cv_min"`, `"cv_1se"`, `"size_stability"` or
#'   `"alpha_agreement"`.
#' @param alpha Optional numeric vector of elastic-net mixing values in
#'   `(0, 1]`, one base run per value. `NULL` runs the base method once.
#' @param max_size Largest number of columns in a candidate. The cap set by
#'   the number of rows (see Details) holds whatever its value.
#' @param cv_folds Number of folds for `"cv_min"`, `"cv_1se"` and
#'   `"size_stability"`.
#' @param gamma Weight of the model-space term of `"ebic"`, at least 0. It is
#'   the wrapped method's tuning value `gamma`, or `ebic_gamma` when the base
#'   method has a `gamma` of its own (as `mcp` and `scad` do), which then
#'   keeps its name.
#'
#' @returns An object of class `fs_method`, with identifier
#'   `"<base id>_nested_<criterion>"` and output `"ranking"`.
#'
#' @references
#' Moldovan, M. and Taylor, J. (2022). Elastic Net (Model Selection).
#' *Wiley StatsRef: Statistics Reference Online*.
#' \doi{10.1002/9781118445112.stat08369}
#'
#' Greven, S. and Kneib, T. (2010). On the behaviour of marginal and
#' conditional AIC in linear mixed models. *Biometrika*, 97(4), 773-789.
#'
#' Chen, J. and Chen, Z. (2008). Extended Bayesian information criteria for
#' model selection with large model spaces. *Biometrika*, 95(3), 759-771.
#'
#' @seealso [fs_stabilise()], the other wrapper; [fs_select()] runs the
#'   wrapped method.
#'
#' @examples
#' sim <- fs_design(n = 150L, p = 12L, n_true = 3L, r2 = 0.5, seed = 1L)
#' nested <- fs_nested("marginal_bh", criterion = "bic")
#' res <- fs_select(sim$problem, nested, seed = 1L)
#' res$selected
#'
#' @export
fs_nested <- function(
  method,
  criterion = "bic",
  alpha = NULL,
  max_size = Inf,
  cv_folds = 5L,
  gamma = 1
) {
  base <- .fs_resolve_method(method)
  table <- .fs_criteria()
  if (!is.character(criterion) || length(criterion) != 1L ||
      !criterion %in% table$criterion) {
    stop(call. = FALSE, "`criterion` must be one of ",
      paste0("\"", table$criterion, "\"", collapse = ", "), ".")
  }
  grid <- !is.null(alpha)
  if (grid && !"alpha" %in% names(base$tuning)) {
    stop(call. = FALSE, "`alpha` needs a base method with an `alpha` ",
      "tuning parameter; method `", base$id, "` has none.")
  }
  if (grid || identical(criterion, "alpha_agreement")) {
    .check_fs_nested_alpha(alpha, criterion)
  }
  .check_fs_nested_tuning(max_size, cv_folds, gamma)
  tuning <- list(max_size = max_size, cv_folds = cv_folds, gamma = gamma)
  if ("gamma" %in% names(base$tuning)) {
    names(tuning)[[3L]] <- "ebic_gamma"
  }
  own <- names(tuning)
  clash <- intersect(names(base$tuning), own)
  if (length(clash)) {
    stop(call. = FALSE, "Method `", base$id, "` has its own tuning ",
      "parameter ", paste0("`", clash, "`", collapse = ", "), ", which the ",
      "nested wrapper also uses.")
  }
  maturity <- if (identical(base$maturity, "experimental") ||
    table$maturity[table$criterion == criterion] == "experimental") {
    "experimental"
  } else {
    "established"
  }
  families <- base$families
  if (identical(criterion, "caic")) {
    families <- setdiff(families, "negbin")
  }
  carries <- intersect(base$carries, c("groups", "slopes"))
  base_tuning <- base$tuning
  if (grid) {
    base_tuning$alpha <- alpha
  }
  wrapped <- fs_method(
    id = paste0(base$id, "_nested_", criterion),
    name = paste0("Nested refits chosen by ", criterion, " of: ", base$name),
    run = function(problem, tuning) {
      .fs_run_nested(base, criterion, grid, own, problem, tuning)
    },
    families = families,
    route = base$route,
    output = "ranking",
    backend = unique(c(base$backend,
      if (identical(criterion, "caic")) "cAIC4")),
    tuning = c(base_tuning, tuning),
    carries = carries,
    requires = intersect(base$requires, carries),
    maturity = maturity
  )
  .fs_with_base(wrapped, base)
}


#' Check a grid of mixing values
#' @noRd
#' @keywords internal
.check_fs_nested_alpha <- function(alpha, criterion) {
  if (identical(criterion, "alpha_agreement") && length(alpha) < 2L) {
    stop(call. = FALSE, "Criterion \"alpha_agreement\" needs at least two ",
      "mixing values in `alpha`.")
  }
  if (!is.numeric(alpha) || !length(alpha) || anyNA(alpha) ||
      any(alpha <= 0 | alpha > 1) || anyDuplicated(alpha)) {
    stop(call. = FALSE, "`alpha` must be NULL or distinct numbers in ",
      "(0, 1].")
  }
  invisible(TRUE)
}


#' Check the wrapper's own tuning values; `gamma_name` names the weight
#' @noRd
#' @keywords internal
.check_fs_nested_tuning <- function(max_size, cv_folds, gamma,
                                    gamma_name = "gamma") {
  m <- max_size
  if (!is.numeric(m) || length(m) != 1L || is.na(m) || m < 1 ||
      (is.finite(m) && m != round(m))) {
    stop(call. = FALSE, "`max_size` must be a whole number of at least 1, ",
      "or Inf.")
  }
  if (!.fs_is_count(cv_folds, 2L)) {
    stop(call. = FALSE, "`cv_folds` must be a whole number of at least 2.")
  }
  g <- gamma
  if (!is.numeric(g) || length(g) != 1L || is.na(g) || g < 0) {
    stop(call. = FALSE, "`", gamma_name, "` must be a single number of at ",
      "least 0.")
  }
  invisible(TRUE)
}


#' Entry groups from a path: first entry, exits and joint entries counted
#'
#' Returns `groups`, a list of column-index vectors in order of entry (a
#' column appears once, at its first entry), `n_exits`, the number of times a
#' column in the support leaves it at the next step, and `n_joint`, the
#' number of steps at which more than one column first enters.
#' @noRd
#' @keywords internal
.fs_order_from_path <- function(path) {
  groups <- list()
  entered <- integer(0L)
  previous <- integer(0L)
  n_exits <- 0L
  for (step in path) {
    step <- unique(as.integer(step))
    n_exits <- n_exits + length(setdiff(previous, step))
    new <- setdiff(step, entered)
    if (length(new)) {
      groups[[length(groups) + 1L]] <- sort(new)
      entered <- c(entered, new)
    }
    previous <- step
  }
  list(groups = groups, n_exits = n_exits,
    n_joint = sum(lengths(groups) > 1L))
}


#' Entry groups from scores: descending order, tied scores entering together
#' @noRd
#' @keywords internal
.fs_order_from_scores <- function(scores) {
  keep <- which(!is.na(scores))
  values <- sort(unique(scores[keep]), decreasing = TRUE)
  groups <- lapply(values, function(v) keep[scores[keep] == v])
  list(groups = groups, n_exits = 0L, n_joint = sum(lengths(groups) > 1L))
}


#' Number of random-effect variance and covariance parameters of a refit
#' @noRd
#' @keywords internal
.fs_nested_re_count <- function(problem) {
  if (is.null(problem$groups)) {
    return(0L)
  }
  q <- 1L + length(problem$slopes)
  as.integer(q * (q + 1L) / 2L)
}


#' Refit a candidate by maximum likelihood on some rows of the problem
#'
#' Returns `fit` and `converged`. Without groups: lm() or glm(), or
#' glmmTMB(nbinom2). With groups: lmer(REML = FALSE), glmer(), or
#' glmmTMB(nbinom2), with random slopes for the problem's `slopes`.
#' @noRd
#' @keywords internal
.fs_nested_refit <- function(problem, cols, rows = seq_along(problem$y)) {
  x <- problem$x[rows, , drop = FALSE]
  colnames(x) <- paste0(".x", seq_len(ncol(x)))
  d <- data.frame(.y = problem$y[rows], x)
  fixed <- if (length(cols)) colnames(x)[cols] else "1"
  family <- problem$family
  grouped <- !is.null(problem$groups)
  rhs <- fixed
  if (grouped) {
    d$.group <- droplevels(problem$groups[rows])
    slope_terms <- if (length(problem$slopes)) {
      paste0(" + ", paste(colnames(x)[match(problem$slopes,
        colnames(problem$x))], collapse = " + "))
    } else {
      ""
    }
    rhs <- c(fixed, paste0("(1", slope_terms, " | .group)"))
  }
  form <- stats::reformulate(rhs, response = ".y")
  needed <- if (family == "negbin") "glmmTMB" else if (grouped) "lme4"
  if (length(needed) && !requireNamespace(needed, quietly = TRUE)) {
    stop(.fb_refusal_condition(
      "selection_method_backend_absent",
      paste0("fs_select(): method `fs_nested` needs package `", needed,
        "`, which is not installed. Install it with install.packages(\"",
        needed, "\").")
    ))
  }
  glm_family <- switch(family, binomial = stats::binomial(),
    poisson = stats::poisson(), NULL)
  if (family == "negbin") {
    fit <- glmmTMB::glmmTMB(form, data = d, family = glmmTMB::nbinom2())
    ok <- fit$fit$convergence == 0L && isTRUE(fit$sdr$pdHess)
  } else if (grouped && family == "gaussian") {
    fit <- lme4::lmer(form, data = d, REML = FALSE)
    ok <- .fs_mer_converged(fit)
  } else if (grouped) {
    fit <- lme4::glmer(form, data = d, family = glm_family)
    ok <- .fs_mer_converged(fit)
  } else if (family == "gaussian") {
    fit <- stats::lm(form, data = d)
    ok <- TRUE
  } else {
    fit <- stats::glm(form, data = d, family = glm_family)
    ok <- isTRUE(fit$converged)
  }
  list(fit = fit, converged = ok)
}


#' Whether an lme4 fit converged: optimiser code 0 and no lme4 code
#' @noRd
#' @keywords internal
.fs_mer_converged <- function(fit) {
  conv <- fit@optinfo$conv
  identical(as.numeric(conv$opt), 0) &&
    all(as.numeric(unlist(conv$lme4$code)) == 0)
}


#' Fixed-effect coefficients of a refit, named by candidate column
#' @noRd
#' @keywords internal
.fs_nested_coef <- function(fit) {
  if (inherits(fit, "glmmTMB")) {
    return(glmmTMB::fixef(fit)$cond)
  }
  if (inherits(fit, "merMod")) {
    return(lme4::fixef(fit))
  }
  stats::coef(fit)
}


#' Population-level mean of a refit on new rows
#' @noRd
#' @keywords internal
.fs_nested_predict <- function(fit, newdata) {
  if (inherits(fit, "glmmTMB") || inherits(fit, "merMod")) {
    return(as.numeric(stats::predict(fit, newdata = newdata, re.form = NA,
      type = "response")))
  }
  as.numeric(stats::predict(fit, newdata = newdata, type = "response"))
}


#' The base method's ordering of the columns, one per mixing value
#'
#' `alphas` is `NA` when the base method runs once at its own tuning.
#' @noRd
#' @keywords internal
.fs_nested_orders <- function(base, problem, base_tuning, alphas) {
  lapply(alphas, function(a) {
    if (!is.na(a)) {
      base_tuning$alpha <- a
    }
    out <- base$run(problem, base_tuning)
    .check_fs_method_output(out, ncol(problem$x), base$id)
    if (length(out[["path"]])) {
      .fs_order_from_path(out[["path"]])
    } else if (!is.null(out[["scores"]])) {
      .fs_order_from_scores(out[["scores"]])
    } else {
      stop(.fb_refusal_condition(
        "selection_nested_ordering_absent",
        paste0("fs_select(): method `", base$id, "` returned neither a ",
          "path nor scores, so it gives no order to nest candidates by.")
      ))
    }
  })
}


#' The nested candidate sets of an ordering, the empty set first
#' @noRd
#' @keywords internal
.fs_nested_sets <- function(order) {
  groups <- order$groups
  c(list(integer(0L)), lapply(seq_along(groups), function(k) {
    sort(unlist(groups[seq_len(k)]))
  }))
}


#' Run the nested wrapper
#'
#' `grid` is whether `tuning$alpha` is a grid of mixing values, and `own` the
#' names of the wrapper's own tuning values, the EBIC weight last.
#' @noRd
#' @keywords internal
.fs_run_nested <- function(base, criterion, grid, own, problem, tuning) {
  gamma <- tuning[[own[[3L]]]]
  .check_fs_nested_tuning(tuning$max_size, tuning$cv_folds, gamma, own[[3L]])
  base_tuning <- tuning[setdiff(names(tuning), own)]
  n <- length(problem$y)
  p <- ncol(problem$x)
  kind <- .fs_criteria()$kind[.fs_criteria()$criterion == criterion]
  by_fold <- kind == "cv" || identical(criterion, "size_stability")

  # One ordering per mixing value --------------------------------------------
  alphas <- NA_real_
  if (grid) {
    alphas <- base_tuning[["alpha"]]
    .check_fs_nested_alpha(alphas, criterion)
  }
  orders <- .fs_nested_orders(base, problem, base_tuning, alphas)
  fold <- if (by_fold) .fs_nested_folds(problem, tuning$cv_folds)

  # Nested candidates under the size cap, duplicates pooled -----------------
  n_refit <- if (by_fold) n - max(tabulate(fold)) else n
  row_cap <- floor((n_refit - 1L - .fs_nested_re_count(problem)) / 2)
  cap <- min(tuning$max_size, row_cap)
  cand <- do.call(rbind, lapply(seq_along(orders), function(i1) {
    sets <- .fs_nested_sets(orders[[i1]])
    data.frame(order = i1, alpha = alphas[[i1]], size = lengths(sets),
      key = vapply(sets, paste, character(1L), collapse = ","),
      stringsAsFactors = FALSE)
  }))
  cut_by_rows <- any(cand$size > row_cap & cand$size <= tuning$max_size)
  cand <- cand[cand$size <= cap, , drop = FALSE]
  if (!nrow(cand)) {
    stop(.fb_refusal_condition(
      "selection_nested_size_cap",
      paste0("fs_select(): the column cap of method `", base$id,
        "` is ", cap, " (the smaller of max_size and half of n - 1 less ",
        "the random-effect parameters), which leaves no candidate to refit, ",
        "not even the intercept-only model.")
    ))
  }
  keys <- unique(cand$key)
  supports <- lapply(strsplit(keys, ",", fixed = TRUE), as.integer)

  # Refit each distinct support on all rows -------------------------------------
  refits <- lapply(supports, function(cols) .fs_nested_refit(problem, cols))
  converged <- vapply(refits, `[[`, logical(1L), "converged")
  bic_all <- vapply(seq_along(refits), function(i1) {
    if (!converged[[i1]]) {
      return(NA_real_)
    }
    .fs_ic_value(refits[[i1]]$fit, "bic", n, p, length(supports[[i1]]),
      gamma)
  }, numeric(1L))

  # The criterion curve over the distinct supports ----------------------------
  curve <- data.frame(key = keys, size = lengths(supports),
    converged = converged, value = NA_real_, se = NA_real_,
    stringsAsFactors = FALSE)
  if (kind == "ic") {
    curve$value <- vapply(seq_along(refits), function(i1) {
      if (!converged[[i1]]) {
        return(NA_real_)
      }
      .fs_ic_value(refits[[i1]]$fit, criterion, n, p,
        length(supports[[i1]]), gamma)
    }, numeric(1L))
    chosen <- .fs_choose_candidate(curve, criterion)
  } else if (by_fold) {
    cv <- .fs_nested_cv(base, base_tuning, alphas, problem, fold, cand, keys,
      converged, criterion, gamma)
    curve$converged <- cv$converged
    if (kind == "cv") {
      curve$value <- cv$mean
      curve$se <- cv$se
      chosen <- .fs_choose_candidate(curve, criterion)
    } else {
      curve$value <- bic_all
      sizes <- cv$chosen_size[!is.na(cv$chosen_size)]
      chosen <- if (!length(sizes)) {
        NA_integer_
      } else {
        size <- .fs_modal(sizes, sizes)
        at <- which(curve$size == size & curve$converged &
          !is.na(curve$value))
        if (length(at)) at[order(curve$value[at])][[1L]] else NA_integer_
      }
    }
  } else {
    curve$value <- bic_all
    per_alpha <- vapply(alphas, function(a) {
      at <- which(keys %in% cand$key[cand$alpha == a])
      sub <- curve[at, , drop = FALSE]
      k <- .fs_choose_candidate(sub, "bic")
      if (is.na(k)) NA_character_ else sub$key[[k]]
    }, character(1L))
    voted <- per_alpha[!is.na(per_alpha)]
    chosen <- if (!length(voted)) {
      NA_integer_
    } else {
      at <- match(voted, keys)
      tie_order <- integer(length(at))
      tie_order[order(curve$size[at], curve$value[at])] <- seq_along(at)
      match(.fs_modal(voted, tie_order), keys)
    }
  }
  if (is.na(chosen)) {
    stop(call. = FALSE, "fs_nested(): no candidate refit of method `",
      base$id, "` converged, so the criterion has nothing to choose from.")
  }

  # Selected set, inverse entry rank and the chosen refit's estimates -------
  selected <- supports[[chosen]]
  at_cap <- cut_by_rows && length(selected) > 0L &&
    length(selected) == max(curve$size)
  if (at_cap) {
    warning(call. = FALSE, "fs_nested(): \"", criterion, "\" chose the ",
      "largest candidate that ", n_refit, " rows allow (",
      .fs_count(length(selected), "column"), "), so the size is set by the ",
      "cap and not by the criterion. See ?fs_nested.")
  }
  rank <- rep(NA_real_, p)
  for (o in rev(orders)) {
    for (k in rev(seq_along(o$groups))) {
      g <- o$groups[[k]]
      rank[g] <- pmin(rank[g], k, na.rm = TRUE)
    }
  }
  scores <- ifelse(is.na(rank), 0, 1 / rank)
  co <- .fs_nested_coef(refits[[chosen]]$fit)
  estimates <- numeric(p)
  terms <- paste0(".x", selected)
  # A column that repeats others of the refit has no coefficient of its own
  estimates[selected] <- ifelse(is.na(co[terms]), 0, unname(co[terms]))
  list(
    selected = selected,
    scores = scores,
    score_type = "ranking",
    estimates = estimates,
    nested = list(
      criterion = criterion,
      curve = curve,
      candidates = cand[c("alpha", "size", "key")],
      chosen_size = length(selected),
      size_cap = cap,
      at_cap = at_cap,
      n_exits = sum(vapply(orders, `[[`, integer(1L), "n_exits")),
      n_joint = sum(vapply(orders, `[[`, integer(1L), "n_joint")),
      n_not_converged = sum(!curve$converged),
      bic_sample_size = n
    )
  )
}


#' The fold of each row, drawn by whole groups when the problem has groups
#' @noRd
#' @keywords internal
.fs_nested_folds <- function(problem, k) {
  units <- if (is.null(problem$groups)) {
    seq_along(problem$y)
  } else {
    as.integer(droplevels(problem$groups))
  }
  n_units <- max(units)
  if (n_units < k) {
    stop(call. = FALSE, "`cv_folds` is ", k, ", and the problem has only ",
      n_units, if (is.null(problem$groups)) " rows." else " groups.")
  }
  sample(rep_len(seq_len(k), n_units))[units]
}


#' The orderings on the training rows of one fold
#'
#' A refusal of the base method passes; any other error is a refusal of the
#' criterion, which cannot be computed without the fold.
#' @noRd
#' @keywords internal
.fs_nested_fold_orders <- function(base, problem, base_tuning, alphas, f,
                                   criterion) {
  tryCatch(
    .fs_nested_orders(base, problem, base_tuning, alphas),
    flexybayes_refusal = function(e) stop(e),
    error = function(e) {
      stop(.fb_refusal_condition(
        "selection_nested_fold_ordering_failed",
        paste0("fs_select(): criterion \"", criterion, "\" orders the ",
          "columns inside each fold, and method `", base$id, "` failed on ",
          "the training rows of fold ", f, ": ", conditionMessage(e))
      ))
    }
  )
}


#' K-fold assessment of the candidates, the ordering repeated in each fold
#'
#' `cand` has one row per ordering and size, and `keys` holds the distinct
#' supports. In each fold the base method orders the columns on the training
#' rows, and a candidate of k columns is refitted there as the largest nested
#' set of the fold with at most k columns. `mean` and `se` are, per support,
#' the mean held-out deviance over folds and its standard error, from the
#' best of the orderings that give the support; `chosen_size` is the size the
#' BIC picks on each fold. A candidate whose refit fails on any fold is left
#' out, and a support with no candidate left is marked not converged.
#' @noRd
#' @keywords internal
.fs_nested_cv <- function(base, base_tuning, alphas, problem, fold, cand,
                          keys, converged, criterion, gamma) {
  p <- ncol(problem$x)
  k <- max(fold)
  at_key <- match(cand$key, keys)
  held_out <- criterion %in% c("cv_min", "cv_1se")
  ok <- converged[at_key]
  value <- matrix(NA_real_, nrow(cand), k)
  for (f in seq_len(k)) {
    train <- which(fold != f)
    test <- which(fold == f)
    sub <- .fs_problem_rows(problem, train, NULL)
    orders <- .fs_nested_fold_orders(base, sub, base_tuning, alphas, f,
      criterion)
    sets <- lapply(orders, .fs_nested_sets)
    newdata <- data.frame(problem$x[test, , drop = FALSE])
    colnames(newdata) <- paste0(".x", seq_len(p))
    if (!is.null(problem$groups)) {
      newdata$.group <- problem$groups[test]
    }

    # Refit each distinct set of the fold once --------------------------------
    done <- list()
    for (i1 in which(ok)) {
      nested <- sets[[cand$order[[i1]]]]
      cols <- nested[[sum(lengths(nested) <= cand$size[[i1]])]]
      key <- paste0("k", paste(cols, collapse = ","))
      if (is.null(done[[key]])) {
        rf <- .fs_nested_refit(problem, cols, train)
        done[[key]] <- if (!rf$converged) {
          NA_real_
        } else if (held_out) {
          phi <- if (problem$family == "negbin") stats::sigma(rf$fit)
          .fs_heldout_deviance(problem$y[test],
            .fs_nested_predict(rf$fit, newdata), problem$family, phi)
        } else {
          .fs_ic_value(rf$fit, "bic", length(train), p, length(cols), gamma)
        }
      }
      value[i1, f] <- done[[key]]
      ok[[i1]] <- !is.na(done[[key]])
    }
  }
  value[!ok, ] <- NA_real_

  # Per fold the size of the smallest BIC, per support the best ordering ------
  chosen_size <- vapply(seq_len(k), function(f) {
    at <- which(ok)
    if (!length(at)) {
      return(NA_integer_)
    }
    cand$size[at[order(value[at, f], cand$size[at])][[1L]]]
  }, integer(1L))
  mean <- rowMeans(value)
  se <- apply(value, 1L, stats::sd) / sqrt(k)
  best <- vapply(seq_along(keys), function(i1) {
    at <- which(at_key == i1)
    at[order(mean[at])][[1L]]
  }, integer(1L))
  list(mean = mean[best], se = se[best], converged = ok[best],
    chosen_size = chosen_size)
}
