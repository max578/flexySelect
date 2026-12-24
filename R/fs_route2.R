# fs_route2.R -- the penalised selectors of the whitened route as registry
# methods: the lasso, the elastic net, the group lasso and the sparse group
# lasso. Each runs the package's own fold-wise path (.fb_sel_cv() then
# .fb_sel_glmnet_path()): every fold's training rows are rotated by a
# plug-in covariance of the grouped intercepts, the path is walked on the
# rotated rows, and the one-standard-error rule picks one point s on the
# out-of-fold score. The selected set is the union of the fold supports at
# that point, as the path reports it; there is no refit on all rows. The
# returned `path` is that union at every point, from the largest penalty.
# Protected columns of the problem enter the path's protected formula, so
# every fold keeps them unpenalised.

#' The lasso on the whitened route
#' @noRd
#' @keywords internal
.fs_method_lasso <- function() {
  fs_method(
    id = "lasso",
    name = "Lasso on the whitened response, fold-wise path",
    run = function(problem, tuning) {
      .fs_run_route2(problem, tuning, "laplace", list(scale = 1))
    },
    families = "gaussian",
    route = "whitened",
    output = "path",
    backend = "glmnet",
    tuning = .fs_route2_tuning(),
    carries = "groups",
    protects = TRUE
  )
}


#' The elastic net on the whitened route
#' @noRd
#' @keywords internal
.fs_method_elastic_net <- function() {
  fs_method(
    id = "elastic_net",
    name = "Elastic net on the whitened response, fold-wise path",
    run = function(problem, tuning) {
      .fs_run_route2(problem, tuning, "elastic_net",
        list(lambda = 1, alpha = tuning$alpha))
    },
    families = "gaussian",
    route = "whitened",
    output = "path",
    backend = "glmnet",
    tuning = c(list(alpha = 0.5), .fs_route2_tuning()),
    carries = "groups",
    protects = TRUE
  )
}


#' The group lasso over the problem's column blocks
#' @noRd
#' @keywords internal
.fs_method_group_lasso <- function() {
  fs_method(
    id = "group_lasso",
    name = "Group lasso over column blocks, whitened response",
    run = function(problem, tuning) {
      .fs_run_route2(problem, tuning, "group_lasso",
        list(scale = 1, group = "block"), grouped = TRUE)
    },
    families = "gaussian",
    route = "whitened",
    output = "path",
    tuning = .fs_route2_tuning(),
    carries = "groups",
    protects = TRUE
  )
}


#' The sparse group lasso over the problem's column blocks
#' @noRd
#' @keywords internal
.fs_method_sparse_group_lasso <- function() {
  fs_method(
    id = "sparse_group_lasso",
    name = "Sparse group lasso over column blocks, whitened response",
    run = function(problem, tuning) {
      .fs_run_route2(problem, tuning, "sparse_group_lasso",
        list(scale = 1, alpha = tuning$alpha, group = "block"),
        grouped = TRUE)
    },
    families = "gaussian",
    route = "whitened",
    output = "path",
    tuning = c(list(alpha = 0.5), .fs_route2_tuning()),
    carries = "groups",
    protects = TRUE
  )
}


#' Tuning shared by the whitened-route methods
#' @noRd
#' @keywords internal
.fs_route2_tuning <- function() {
  list(v = 5L, n_lambda = 20L, rule = "one_se")
}


#' Run a penalised path on the whitened route
#'
#' The fold seed is drawn from the random-number stream in force, so
#' fs_select(seed = ) fixes the folds. Scores are the share of folds whose
#' support holds the column at the chosen point; the selected set is the
#' columns with a positive share. Estimates are the mean over folds of the
#' coefficient at that point, on the original scale of the column.
#' @noRd
#' @keywords internal
.fs_run_route2 <- function(problem, tuning, family, hyper, grouped = FALSE) {
  # Positional names inside the route: the user's names reach a formula, where
  # `age:sex` would be read as an interaction and `y` would meet the response.
  # Results leave by column index, so the user's names are not needed here.
  x <- problem$x
  columns <- paste0(".x", seq_len(ncol(x)))
  colnames(x) <- columns
  block <- problem$meta$block

  # A grouping must group something --------------------------------------------
  if (grouped && !anyDuplicated(block)) {
    stop(.fb_refusal_condition(
      "selection_method_grouping_absent",
      paste0("fs_select(): method `", family, "` penalises column blocks, ",
        "and every block of the problem holds one column.")
    ))
  }

  # Folds by whole group when the problem has groups ---------------------------
  # The two parts of the elastic net scale differently with the response, so
  # its solution depends on the unit of `y`; the other penalties' do not.
  y_scale <- if (family == "elastic_net") .fs_d_y_scale(problem) else 1
  d <- data.frame(y = problem$y / y_scale, x, check.names = FALSE)
  protected <- ~1
  if (!is.null(problem$protect)) {
    kept <- paste0(".p", seq_len(ncol(problem$protect)))
    d[kept] <- as.data.frame(unname(problem$protect))
    protected <- stats::reformulate(kept)
  }
  random <- character(0L)
  resamples <- fb_resamples(v = tuning$v)
  if (!is.null(problem$groups)) {
    d$.group <- problem$groups
    random <- ".group"
    resamples <- fb_resamples(unit = ~.group, v = tuning$v)
  }
  cv_seed <- sample.int(.Machine$integer.max, 1L)
  cv <- .fb_sel_cv(d, "y", protected, stats::reformulate(columns),
    random = random, resamples = resamples, seed = cv_seed)

  # The path, one block per column block for a grouped penalty ----------------
  blocks <- if (grouped) {
    lapply(split(seq_along(block), block), function(cols) {
      list(family = family, columns = cols, hyperparameters = hyper)
    })
  } else {
    list(list(family = family, columns = seq_along(columns),
      hyperparameters = hyper))
  }
  path <- .fb_sel_glmnet_path(cv$substrates, blocks, folds = cv$folds,
    decision = list(rule = tuning$rule, n_lambda = tuning$n_lambda),
    seed = cv_seed)

  # Fold shares and mean estimates at the chosen point --------------------------
  chosen <- path$selection$selected_lambda_index
  h <- path$support_by_resolution$history
  h <- h[h$lambda_index == chosen, ]
  share <- tapply(h$in_support, h$column, mean)[columns]
  share[is.na(share)] <- 0
  co <- path$coefficients_original_scale
  co <- co[co$arm == "benchmark" & co$lambda_index == chosen &
    co$role == "candidate", ]
  est <- tapply(co$estimate, co$term, mean)[columns]
  est[is.na(est)] <- 0
  scores <- unname(as.numeric(share))

  # The path: the union of the fold supports at each point, largest first ----
  all_h <- path$support_by_resolution$history
  in_h <- all_h[all_h$in_support, ]
  steps <- sort(unique(all_h$lambda_index))
  support_path <- lapply(steps, function(k) {
    sort(unique(match(in_h$column[in_h$lambda_index == k], columns)))
  })
  list(
    selected = which(scores > 0),
    scores = scores,
    score_type = "ranking",
    estimates = unname(as.numeric(est)) * y_scale,
    path = support_path
  )
}
