# fs_implant.R -- truth planted into real or cloned predictors. Four modes:
# Simulate keeps the predictors and draws a new outcome from a stated truth,
# calibrated to the real outcome's null fit; Spike adds signal to the real
# outcome; Null permutes the outcome within units; Decoys appends known-null
# columns. Each returns an fs_sim, so fs_score() and fs_benchmark() read it
# as they read a draw from fs_design().

#' Plant a known truth into real or cloned data
#'
#' @description
#' Builds a selection problem with a known truth from a table of predictors,
#' real or cloned, so selectors can be scored on data shaped like the data
#' in hand.
#'
#' @details
#' Four modes:
#'
#'   * `"simulate"` keeps the predictors and draws a new outcome. With a
#'     Gaussian `y`, the outcome's mean, its group variance and its total
#'     variance are those of the null fit of `y` (one-way analysis of
#'     variance by `groups`), and the planted signal takes the share `r2` of
#'     that total from the residual. Without `y`, the total is one and the
#'     group share is `r2_group`. For a binomial or Poisson outcome, `y`
#'     sets the intercept only, and the shares are of the latent variance
#'     as in [fs_design()]. The truth is complete.
#'   * `"spike"` adds the planted signal to the real Gaussian `y`, scaled so
#'     that it explains the share `r2` of the new outcome's variance. Only
#'     the implants are labelled: any signal already in `y` counts against a
#'     method as a false positive.
#'   * `"null"` permutes `y` within groups (or over all rows without
#'     groups). Nothing is true.
#'   * `"decoys"` appends `n_decoys` columns made by permuting the rows of
#'     randomly chosen columns of `x` together, so the decoys keep the
#'     correlation among themselves and lose any relation to `y`. The
#'     original columns are left unlabelled and out of scoring, and every
#'     decoy a method selects is a false positive.
#'
#' `outcome` sets the outcome model of the first two modes: `"sparse"`
#' plants `n_true` effects placed by `support`, and `"dense"` gives every
#' column a Gaussian effect. Schreck et al. (2024) warn that a sparse
#' outcome model favours sparse methods in the comparisons made on it, so a
#' benchmark that runs both gives each kind of selector its own case.
#'
#' With `resample = TRUE`, rows are first drawn with replacement by whole
#' groups (or by row without groups), and each drawn group is a new group.
#'
#' @param x Numeric matrix or data frame of the predictors.
#' @param y The real outcome, one value per row of `x`. Needed by every mode
#'   except `"simulate"`, which uses it for calibration when given.
#' @param mode `"simulate"`, `"spike"`, `"null"` or `"decoys"`.
#' @param family Response family of the planted outcome in `"simulate"`, and
#'   of `y` otherwise: `"gaussian"`, `"binomial"` or `"poisson"`.
#'   `"spike"` takes `"gaussian"` only.
#' @param groups Optional grouping of the rows, one value per row.
#' @param outcome `"sparse"` or `"dense"`.
#' @param n_true Number of true predictors under `"sparse"`.
#' @param support Placement of the true predictors, as in [fs_design()].
#' @param block Optional integer block of each column, used by `support` and
#'   by grouped selectors. Each column is its own block when `NULL`.
#' @param effects `"equal"`, `"gaussian"` or `"decreasing"`, as in
#'   [fs_design()].
#' @param signs `"random"` or `"positive"`.
#' @param r2 Share of variance the planted signal explains.
#' @param r2_group Share of variance of the group intercepts in
#'   `"simulate"` when it is not calibrated from `y`.
#' @param n_decoys Number of decoy columns in `"decoys"`, by default the
#'   number of columns of `x`.
#' @param resample Whether to draw the rows by whole groups first.
#' @param seed Integer seed. The caller's random-number state is put back.
#'
#' @returns An object of class `fs_sim`, as from [fs_design()], whose truth
#'   records the mode in `spec$mode`.
#'
#' @references
#' Schreck, N., Slynko, A., Saadati, M., & Benner, A. (2024). Statistical
#' plasmode simulations: Potentials, challenges and recommendations.
#' *Statistics in Medicine*, 43(9), 1804-1825. \doi{10.1002/sim.10012}
#'
#' @seealso [fs_accept()] asks whether a clone is close enough to the real
#'   data for scores on it to mean anything.
#'
#' @examples
#' real <- fs_design(n = 150L, p = 12L, n_true = 0L, n_groups = 10L,
#'   r2 = 0, r2_group = 0.3, seed = 1L)$problem
#' sim <- fs_implant(real$x, real$y, groups = real$groups, n_true = 3L,
#'   r2 = 0.4, seed = 2L)
#' sim$truth$support
#' fs_score(sim, sim$truth$support[-1L])
#'
#' @export
fs_implant <- function(
  x,
  y = NULL,
  mode = c("simulate", "spike", "null", "decoys"),
  family = c("gaussian", "binomial", "poisson"),
  groups = NULL,
  outcome = c("sparse", "dense"),
  n_true = 5L,
  support = c("random", "one_per_block", "within_block", "spaced", "first"),
  block = NULL,
  effects = c("equal", "gaussian", "decreasing"),
  signs = c("random", "positive"),
  r2 = 0.3,
  r2_group = 0,
  n_decoys = NULL,
  resample = FALSE,
  seed
) {
  mode <- match.arg(mode)
  family <- match.arg(family)
  outcome <- match.arg(outcome)
  support <- match.arg(support)
  effects <- match.arg(effects)
  signs <- match.arg(signs)
  x <- .check_fs_implant_x(x)
  n <- nrow(x)
  p <- ncol(x)
  if (is.null(block)) {
    block <- seq_len(p)
  }
  .check_fs_implant_args(mode, family, y, n, groups, block, p, n_true,
    outcome, r2, r2_group, n_decoys, seed)
  if (!is.null(groups)) {
    groups <- factor(groups)
  }
  spec <- list(mode = mode, family = family, outcome = outcome,
    n_true = n_true, support = support, effects = effects, signs = signs,
    r2 = r2, r2_group = r2_group, n_decoys = n_decoys, resample = resample,
    predictors = "user", seed = seed, rng_kind = RNGkind())

  .fb_sel_with_seed(seed, {

    # Rows by whole units ----------------------------------------------------
    if (resample) {
      rows <- .fs_resample_units(n, groups)
      x <- x[rows$index, , drop = FALSE]
      y <- if (is.null(y)) NULL else y[rows$index]
      groups <- rows$groups
      n <- nrow(x)
    }

    # The mode -------------------------------------------------------------------
    built <- switch(mode,
      simulate = .fs_implant_simulate(x, y, family, groups, outcome, n_true,
        support, block, effects, signs, r2, r2_group),
      spike = .fs_implant_spike(x, y, outcome, n_true, support, block,
        effects, signs, r2),
      null = .fs_implant_null(x, y, groups),
      decoys = .fs_implant_decoys(x, y, n_decoys)
    )
    truth <- .new_fs_truth(
      support = built$support,
      beta = built$beta,
      intercept = built$intercept,
      variance = built$variance,
      spec = spec,
      weak = built$weak %||% integer(0L),
      random = built$random %||% list(),
      eta = built$eta
    )
    x_out <- built$x %||% x
    # Each decoy is a block of its own, after the blocks of x.
    block_out <- c(block, max(block) + seq_len(ncol(x_out) - p))
    problem <- fs_problem(as.numeric(built$y), x_out, family = family,
      groups = groups, block = block_out)
    .new_fs_sim(problem, truth)
  })
}


#' Check and return the predictors as a numeric matrix with names
#' @noRd
#' @keywords internal
.check_fs_implant_x <- function(x) {
  if (is.data.frame(x)) {
    if (!all(vapply(x, is.numeric, logical(1L)))) {
      stop(call. = FALSE, "`x` must hold numeric columns only.")
    }
    x <- as.matrix(x)
  }
  if (!is.matrix(x) || !is.numeric(x) || anyNA(x) || ncol(x) < 1L ||
      nrow(x) < 3L) {
    stop(call. = FALSE, "`x` must be a numeric matrix or data frame with ",
      "no missing values, at least three rows and one column.")
  }
  if (is.null(colnames(x))) {
    colnames(x) <- paste0("x", seq_len(ncol(x)))
  }
  x
}


#' Check the arguments of fs_implant()
#' @noRd
#' @keywords internal
.check_fs_implant_args <- function(
  mode,
  family,
  y,
  n,
  groups,
  block,
  p,
  n_true,
  outcome,
  r2,
  r2_group,
  n_decoys,
  seed
) {
  if (missing(seed) || !.fs_is_count(seed, -.Machine$integer.max)) {
    stop(call. = FALSE, "`seed` must be a single whole number.")
  }
  if (is.null(y) && mode != "simulate") {
    stop(call. = FALSE, "Mode \"", mode, "\" needs the real outcome `y`.")
  }
  if (!is.null(y) && (!is.numeric(y) || length(y) != n || anyNA(y))) {
    stop(call. = FALSE, "`y` must be numeric with one value per row of `x` ",
      "and no missing values.")
  }
  if (mode == "spike" && family != "gaussian") {
    stop(call. = FALSE, "Mode \"spike\" adds signal to a Gaussian outcome ",
      "only.")
  }
  if (!is.null(groups) && (length(groups) != n || anyNA(groups))) {
    stop(call. = FALSE, "`groups` must have one value per row of `x` and ",
      "no missing values.")
  }
  if (!is.numeric(block) || length(block) != p || anyNA(block)) {
    stop(call. = FALSE, "`block` must give one block to each column of `x`.")
  }
  if (outcome == "sparse" && !.fs_is_count(n_true, 1L)) {
    stop(call. = FALSE, "`n_true` must be a positive whole number.")
  }
  if (outcome == "sparse" && n_true > p) {
    stop(call. = FALSE, "`n_true` cannot exceed the number of columns (", p,
      ").")
  }
  if (!is.numeric(r2) || length(r2) != 1L || is.na(r2) || r2 <= 0 ||
      r2 >= 1) {
    stop(call. = FALSE, "`r2` must be a number in (0, 1).")
  }
  if (!is.numeric(r2_group) || length(r2_group) != 1L || is.na(r2_group) ||
      r2_group < 0 || r2 + r2_group >= 1) {
    stop(call. = FALSE, "`r2_group` must be at least zero, with `r2` + ",
      "`r2_group` below one.")
  }
  if (r2_group > 0 && is.null(groups)) {
    stop(call. = FALSE, "`r2_group` above zero needs `groups`.")
  }
  if (!is.null(n_decoys) && !.fs_is_count(n_decoys, 1L)) {
    stop(call. = FALSE, "`n_decoys` must be a positive whole number.")
  }
  invisible(TRUE)
}


#' Rows drawn with replacement by whole units, each draw a new unit
#' @noRd
#' @keywords internal
.fs_resample_units <- function(n, groups) {
  if (is.null(groups)) {
    return(list(index = sample.int(n, n, replace = TRUE), groups = NULL))
  }
  levels_drawn <- sample(levels(groups), nlevels(groups), replace = TRUE)
  members <- split(seq_len(n), groups)[levels_drawn]
  list(
    index = unlist(members, use.names = FALSE),
    groups = factor(rep(seq_along(members), lengths(members)))
  )
}


#' Coefficients of the outcome model, before scaling
#' @noRd
#' @keywords internal
.fs_implant_raw_beta <- function(p, outcome, n_true, support, block, effects,
                                 signs) {
  beta <- numeric(p)
  if (outcome == "dense") {
    beta[] <- stats::rnorm(p)
    return(list(beta = beta, support = seq_len(p)))
  }
  set <- .fs_place_support(p, n_true, support, block)
  beta[set] <- .fs_effect_sizes(n_true, effects) *
    .fs_draw_signs(n_true, signs)
  list(beta = beta, support = set)
}


#' Variance components of a one-way random-effects fit, by moments
#'
#' Returns the group and residual variances of y by the unbalanced one-way
#' analysis-of-variance estimator, the group variance floored at zero.
#' Without groups, the group variance is zero and the residual variance is
#' var(y).
#' @noRd
#' @keywords internal
.fs_oneway_components <- function(y, groups) {
  if (is.null(groups) || nlevels(groups) < 2L) {
    return(c(group = 0, residual = stats::var(y)))
  }
  n <- length(y)
  k <- nlevels(groups)
  sizes <- tabulate(as.integer(groups), k)
  means <- tapply(y, groups, mean)
  msb <- sum(sizes * (means - mean(y))^2) / (k - 1L)
  msw <- sum((y - means[as.integer(groups)])^2) / (n - k)
  n0 <- (n - sum(sizes^2) / n) / (k - 1L)
  c(group = max(0, (msb - msw) / n0), residual = msw)
}


#' Simulate: a new outcome from a planted truth, calibrated to y
#' @noRd
#' @keywords internal
.fs_implant_simulate <- function(x, y, family, groups, outcome, n_true,
                                 support, block, effects, signs, r2,
                                 r2_group) {
  n <- nrow(x)
  raw <- .fs_implant_raw_beta(ncol(x), outcome, n_true, support, block,
    effects, signs)

  # Variance budget ------------------------------------------------------------
  if (family == "gaussian" && !is.null(y)) {
    null_fit <- .fs_oneway_components(y, groups)
    total <- sum(null_fit)
    var_group <- null_fit[["group"]]
    var_residual <- total - r2 * total - var_group
    if (!(var_residual > 0)) {
      stop(call. = FALSE, "The group variance of `y` leaves no residual ",
        "variance once `r2` is planted; lower `r2`.")
    }
    centre <- mean(y)
  } else {
    var_residual <- if (family == "gaussian") {
      1
    } else {
      .fs_residual_variance(family,
        count_mean = if (family == "poisson") {
          if (is.null(y)) 5 else mean(y)
        } else {
          5
        },
        theta = Inf)
    }
    total <- var_residual / (1 - r2 - r2_group)
    var_group <- r2_group * total
    centre <- switch(family,
      gaussian = 0,
      binomial = if (is.null(y)) 0 else stats::qlogis(mean(y)),
      poisson = log(if (is.null(y)) 5 else mean(y)) -
        (r2 + r2_group) * total / 2
    )
  }

  # Signal, group intercepts and response ------------------------------------
  raw_fixed <- drop(x %*% raw$beta)
  scale <- .fs_part_scale(raw_fixed, r2 * total,
    "The planted columns are constant over the rows")
  beta <- raw$beta * scale
  fixed <- drop(x %*% beta)
  random <- list(group = NULL)
  eta_random <- numeric(n)
  if (!is.null(groups) && var_group > 0) {
    random$group <- sqrt(var_group) * stats::rnorm(nlevels(groups))
    eta_random <- random$group[as.integer(groups)]
  }
  intercept <- centre - mean(fixed)
  eta <- intercept + fixed + eta_random
  y_new <- switch(family,
    gaussian = eta + stats::rnorm(n, sd = sqrt(var_residual)),
    binomial = stats::rbinom(n, 1L, stats::plogis(eta)),
    poisson = stats::rpois(n, exp(eta))
  )
  list(
    y = y_new, support = raw$support, beta = beta, intercept = intercept,
    variance = c(fixed = r2 * total, group = var_group,
      residual = var_residual),
    random = random, eta = eta
  )
}


#' Spike: planted signal added to the real outcome
#' @noRd
#' @keywords internal
.fs_implant_spike <- function(x, y, outcome, n_true, support, block, effects,
                              signs, r2) {
  raw <- .fs_implant_raw_beta(ncol(x), outcome, n_true, support, block,
    effects, signs)
  var_y <- stats::var(y)
  target <- r2 / (1 - r2) * var_y
  raw_fixed <- drop(x %*% raw$beta)
  scale <- .fs_part_scale(raw_fixed, target,
    "The planted columns are constant over the rows")
  beta <- raw$beta * scale
  fixed <- drop(x %*% beta)
  list(
    y = y + fixed - mean(fixed), support = raw$support, beta = beta,
    intercept = 0, variance = c(fixed = target, residual = var_y),
    eta = NULL
  )
}


#' Null: the real outcome permuted within groups
#' @noRd
#' @keywords internal
.fs_implant_null <- function(x, y, groups) {
  units <- if (is.null(groups)) {
    list(seq_along(y))
  } else {
    split(seq_along(y), groups)
  }
  y_new <- y
  for (rows in units) {
    y_new[rows] <- y[rows[sample.int(length(rows))]]
  }
  list(
    y = y_new, support = integer(0L), beta = numeric(ncol(x)),
    intercept = mean(y), variance = c(fixed = 0, residual = stats::var(y))
  )
}


#' Decoys: row-permuted copies of columns of x appended as known nulls
#' @noRd
#' @keywords internal
.fs_implant_decoys <- function(x, y, n_decoys) {
  p <- ncol(x)
  k <- n_decoys %||% p
  source <- sample.int(p, k, replace = k > p)
  decoys <- x[sample.int(nrow(x)), source, drop = FALSE]
  colnames(decoys) <- paste0("decoy", seq_len(k))
  list(
    x = cbind(x, decoys), y = y, support = integer(0L),
    beta = c(rep(NA_real_, p), numeric(k)), weak = seq_len(p),
    intercept = mean(y), variance = c(fixed = 0, residual = stats::var(y))
  )
}
