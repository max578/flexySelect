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
#'     that total from the residual. Without `y`, a Gaussian outcome has
#'     residual variance one and the group share is `r2_group`, so with
#'     planted and group shares that sum to \eqn{s} the total is
#'     \eqn{1 / (1 - s)}. For a binomial or count outcome, `y`
#'     sets the intercept only, and the shares are of the latent variance
#'     as in [fs_design()]. The intercept keeps the prevalence of a binomial
#'     `y`, and approximately the mean of a count `y`. The truth is complete.
#'   * `"spike"` adds the planted signal to the real Gaussian `y`, scaled so
#'     that it explains the share `r2` of the new outcome's variance when it
#'     is uncorrelated with `y`. Columns that drive `y` make it correlated,
#'     and the share is then larger or smaller. [summary.fs_sim()] gives the
#'     realised share. Only
#'     the implants are labelled: any signal already in `y` counts against a
#'     method as a false positive.
#'   * `"null"` permutes `y` within groups (or over all rows without
#'     groups). Nothing is true. Permuting within groups keeps the group
#'     means of `y`, and with them any relation of those means to the
#'     columns. A column that is constant within every group is therefore
#'     left unlabelled and out of scoring. A column that varies within the
#'     groups is unrelated to `y` given the group, so score a method that
#'     fits the groups, or leave `groups` out to remove every relation.
#'   * `"decoys"` appends `n_decoys` columns made by permuting the rows of
#'     randomly chosen columns of `x` together, so the decoys keep the
#'     correlation among themselves and lose any relation to `y`. Each
#'     column of `x` is used once before any is used again, and every pass
#'     over the columns has a row permutation of its own. The
#'     original columns are left unlabelled and out of scoring, and every
#'     decoy a method selects is a false positive.
#'
#' `outcome` sets the outcome model of the first two modes: `"sparse"`
#' plants `n_true` effects placed by `support`, and `"dense"` gives every
#' column a Gaussian effect. Schreck et al. (2024) warn that a sparse
#' outcome model favours sparse methods in the comparisons made on it, so a
#' benchmark that runs both gives each kind of selector its own case.
#'
#' **Size of the effects.** The size a true predictor gets from `effects` is
#' per unit of its column, and `r2` scales all of them by one factor. Equal
#' effects on columns with unequal standard deviations therefore explain
#' unequal shares of the variance: a true predictor on a scale 100 times
#' smaller than another explains a share 10,000 times smaller, and no
#' selector can find it. Printing the result, or its [summary.fs_sim()],
#' gives the share of each. When the terms differ more than tenfold in
#' standard deviation per unit of effect, a warning of class
#' `fs_unequal_scales` says so. Give `scale(x)` for `x` to plant effects per
#' standard deviation. A column that is constant over the rows is never a
#' true predictor.
#'
#' With `resample = TRUE`, rows are first drawn with replacement by whole
#' groups (or by row without groups), and each drawn group is a new group.
#'
#' **Further ingredients.** Four more parts of the truth can be planted in
#' `"simulate"` and `"spike"` (random slopes in `"simulate"` only). Each is
#' off by default.
#'
#'   * *Interacting pairs* on the real columns, as in [fs_design()]:
#'     `n_pairs` pairs chosen under `heredity`, each adding one standardised
#'     term of form `pair_form`, with share `r2_pair`.
#'   * *Non-linear main effects*: `n_nonlinear` of the `n_true` true columns
#'     enter through `shape` in place of a linear term: the centred square
#'     (`"quadratic"`), a sine over one period of the column's range
#'     (`"sine"`), or the indicator above the median (`"threshold"`). Each
#'     term is standardised over the rows and shares `r2` with the linear
#'     effects. The shaped columns are drawn from the true columns whose term
#'     is not constant and not linear, which leaves out every two-valued
#'     column, such as an indicator. A shaped column stays in the support,
#'     its `beta` is `NA`, and `truth$shapes` records its shape and coefficient. A quadratic
#'     term of a symmetric column has almost no linear correlation with the
#'     outcome.
#'   * *A hidden confounder* U with share `r2_confounder`, built from the
#'     columns in hand and left out of `x`: `n_proxies` columns off the
#'     support and outside the pairs are its proxies, and it is tied to
#'     `confound` of the true columns. U is the standardised sum of three
#'     equal parts: the mean of the standardised confounded columns, the
#'     mean of the standardised proxies, and independent noise.
#'     `truth$confounder` holds U, its coefficient, the proxies, the
#'     confounded columns, the correlation of each column with U, and the
#'     omitted-variable bias of each column's coefficient when U is left
#'     out, \eqn{\beta_U (X^\top X)^{-1} X^\top U} with an intercept in the
#'     fit. [fs_score()] scores a selected proxy under `proxy_rule`.
#'   * *A random slope* on column `slope` across `groups`, which
#'     contributes population variance `r2_slope` times the total to the
#'     linear predictor, as in [fs_design()]. The
#'     problem's `slopes` names it, so methods that do not carry slopes
#'     decline.
#'
#' The planted parts (main effects with their shapes, pairs and U) are
#' scaled together, so that their sum has the requested total share. When
#' two parts are correlated over the rows, as U is with the columns it
#' confounds, each part's own share moves away from its request and the
#' total stays exact. In `"spike"`, the shares are of the new outcome's
#' variance, the planted parts taken as independent of `y`.
#'
#' @param x Numeric matrix or data frame of the predictors. In a data frame,
#'   factor, character and logical columns become indicator columns with
#'   treatment contrasts (the first level is the reference), named by the
#'   column and the level, as `siteB`. Numeric columns keep their names. No
#'   two resulting columns may share a name. Values must be finite. The
#'   indicators from one column share a block (see `block`), and `truth$sources` records the column each came
#'   from.
#' @param y The real outcome, one finite value per row of `x`, coded for
#'   `family` as in [fs_problem()], or the name of a
#'   column of the data frame `x`, which is then left out of the predictors.
#'   Required except in mode `"simulate"`, where it is optional and calibrates
#'   the new outcome.
#' @param mode `"simulate"`, `"spike"`, `"null"` or `"decoys"`.
#' @param family Response family of the planted outcome in `"simulate"`, and
#'   of `y` otherwise: `"gaussian"`, `"binomial"`, `"poisson"` or
#'   `"negbin"`. `"spike"` takes `"gaussian"` only.
#' @param groups Optional grouping of the rows, one value per row, or the
#'   name of a column of the data frame `x`, which is then left out of the
#'   predictors.
#' @param outcome `"sparse"` or `"dense"`.
#' @param n_true Number of true predictors (with `outcome = "sparse"`, in
#'   modes `"simulate"` and `"spike"`). In `"simulate"`, `n_true = 0` with
#'   `r2 = 0` gives an outcome with no true predictors.
#' @param support Placement of the true predictors, as in [fs_design()].
#' @param block Optional integer block of each column, used by `support` and
#'   by grouped selectors. Each column is its own block when `NULL`. For a
#'   data frame, one block per column before expansion.
#' @param effects `"equal"`, `"gaussian"` or `"decreasing"`, as in
#'   [fs_design()], per unit of each column (see Details).
#' @param signs `"random"` or `"positive"`.
#' @param r2 Share of variance the true predictors explain, in modes
#'   `"simulate"` and `"spike"`; ignored in modes `"null"` and `"decoys"`.
#'   Default 0.3 ([fs_design()] uses 0.5).
#' @param r2_group Share of variance of the group intercepts in
#'   `"simulate"` when it is not calibrated from `y`.
#' @param n_decoys Number of decoy columns in `"decoys"`, by default the
#'   number of columns of `x`.
#' @param resample Whether to draw the rows by whole groups first.
#' @param n_pairs Number of interacting pairs.
#' @param heredity `"strong"`, `"weak"` or `"none"`, as in [fs_design()].
#' @param pair_form `"product"`, `"threshold"` or `"xor"`, as in
#'   [fs_design()].
#' @param r2_pair Share of variance of the pair terms. Above zero exactly
#'   when `n_pairs` is.
#' @param n_nonlinear Number of true columns entering through `shape`.
#' @param shape `"quadratic"`, `"sine"` or `"threshold"`.
#' @param r2_confounder Share of variance of the hidden confounder.
#' @param n_proxies Number of proxy columns of the confounder.
#' @param confound Number of true columns the confounder is tied to.
#' @param slope Column of `x`, as an index or a name, whose slope varies
#'   across `groups`. For a data frame, both refer to the columns after
#'   expansion.
#' @param r2_slope Share of variance of the random slope. Above zero exactly
#'   when `slope` is given.
#' @param seed Integer seed. The caller's random-number state is put back.
#'   Use another seed than the one `x` was simulated under: the noise is
#'   drawn under `seed`, and under one seed it can repeat the numbers of `x`.
#'   A Gaussian outcome whose noise is a copy of a column is refused.
#' @param beta Optional named vector of main effects in modes `"simulate"`
#'   and `"spike"`, as in `c(nitro_x_LO = 0.3, bv = 0)`. The names are columns
#'   of `x` (after a data frame is expanded), and the columns given a non-zero
#'   value are the true predictors. Cannot be combined with `n_true`,
#'   `support`, `effects`, `signs`, `outcome`, `r2`, pairs, shapes or a
#'   confounder. The other variance components are those of the outcome
#'   simulated without main effects, and the main effects are added on top.
#'   With a Gaussian `y`, the residual and group variances are estimated from
#'   `y` (intercept-only model, with group intercepts if `groups` is given);
#'   in mode `"spike"` they are those of `y` itself. Stored in `truth$beta` on
#'   the linear-predictor scale.
#' @param scale How a coefficient in `beta` is read, as in [fs_design()].
#' @param prevalence Optional proportion of 1s in a binomial outcome drawn
#'   in mode `"simulate"` without `y`, in (0, 1). The intercept is chosen to
#'   make the mean success probability equal `prevalence`. Not allowed when
#'   `y` is given, because `y` sets the intercept.
#' @param theta Size parameter of a negative binomial outcome, with variance
#'   \eqn{\mu + \mu^2 / \theta}; family `"negbin"` only.
#'
#' @returns An object of class `fs_sim`, as from [fs_design()], whose truth
#'   records the mode in `spec$mode`, and `shapes` and `confounder` when
#'   those ingredients are planted.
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
  family = c("gaussian", "binomial", "poisson", "negbin"),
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
  n_pairs = 0L,
  heredity = c("strong", "weak", "none"),
  pair_form = c("product", "threshold", "xor"),
  r2_pair = 0,
  n_nonlinear = 0L,
  shape = c("quadratic", "sine", "threshold"),
  r2_confounder = 0,
  n_proxies = 2L,
  confound = 1L,
  slope = NULL,
  r2_slope = 0,
  seed,
  beta = NULL,
  scale = c("raw", "sd"),
  prevalence = NULL,
  theta = 2
) {
  given <- c(n_true = !missing(n_true), support = !missing(support),
    effects = !missing(effects), signs = !missing(signs), r2 = !missing(r2),
    outcome = !missing(outcome))
  scale_given <- !missing(scale)
  theta_given <- !missing(theta)
  mode <- .fs_match_arg(mode)
  family <- .fs_match_arg(family)
  outcome <- .fs_match_arg(outcome)
  support <- .fs_match_arg(support)
  effects <- .fs_match_arg(effects)
  signs <- .fs_match_arg(signs)
  heredity <- .fs_match_arg(heredity)
  pair_form <- .fs_match_arg(pair_form)
  shape <- .fs_match_arg(shape)
  .fs_check_flag(resample, "resample")
  tab <- .fs_table_x(x, list(y = y, groups = groups), block, "fs_implant()")
  x <- .check_fs_implant_x(tab$x)
  y <- tab$roles$y
  groups <- tab$roles$groups
  block <- tab$block
  n <- nrow(x)
  p <- ncol(x)
  if (is.null(block)) {
    block <- seq_len(p)
  }
  scale <- .fs_match_arg(scale)
  stated <- !is.null(beta)
  if (stated) {
    .fs_refuse_with_beta(given, "fs_implant()")
    if (mode %in% c("null", "decoys")) {
      stop(call. = FALSE, "fs_implant(): mode \"", mode, "\" plants ",
        "nothing, so `beta` cannot be given. Use `mode = \"simulate\"` or ",
        "`\"spike\"`, or drop `beta`.")
    }
    if (isTRUE(n_pairs > 0) || isTRUE(n_nonlinear > 0) ||
        isTRUE(r2_confounder > 0)) {
      stop(call. = FALSE, "fs_implant(): `beta` does not combine with ",
        "pairs, shapes or a confounder in this version. Set `n_pairs`, ",
        "`n_nonlinear` and `r2_confounder` to 0, or drop `beta` and give ",
        "`r2`.")
    }
    beta <- .fs_check_beta(beta, colnames(x), "fs_implant()")
    n_true <- sum(beta != 0)
  } else if (scale_given) {
    stop(call. = FALSE, "fs_implant(): `scale` applies to `beta`. Give ",
      "`beta`, or drop `scale`.")
  }
  .check_fs_implant_args(mode, family, y, n, groups, block, p, n_true,
    outcome, r2, r2_group, n_decoys, seed, stated)
  .fs_check_prevalence(prevalence, family, "fs_implant()")
  if (theta_given && family != "negbin") {
    stop(call. = FALSE, "fs_implant(): `theta` applies to a negative ",
      "binomial outcome. Set `family = \"negbin\"`, or drop `theta`.")
  }
  if (family == "negbin" && (!is.numeric(theta) || length(theta) != 1L ||
      is.na(theta) || !is.finite(theta) || theta <= 0)) {
    stop(call. = FALSE, "fs_implant(): `theta` must be one positive number.")
  }
  if (!is.null(prevalence) && (mode != "simulate" || !is.null(y))) {
    stop(call. = FALSE, "fs_implant(): `prevalence` sets the intercept of ",
      "a new outcome drawn without `y`; ", if (!is.null(y)) {
        "`y` already sets it. Drop `y` or `prevalence`."
      } else {
        "use `mode = \"simulate\"`, or drop `prevalence`."
      })
  }
  slope <- .check_fs_implant_extra(mode, outcome, n_true, groups, p,
    colnames(x), n_pairs, r2_pair, n_nonlinear, r2_confounder, n_proxies,
    confound, slope, r2_slope, r2, r2_group, stated)
  if (!is.null(groups)) {
    groups <- factor(groups)
  }
  # A real outcome is recorded, and lends its prevalence, as it was given.
  real_y <- if (!is.null(y) && mode %in% c("simulate", "spike")) {
    .fs_outcome_numbers(y, family)
  }
  extra <- list(n_pairs = n_pairs, heredity = heredity,
    pair_form = pair_form, r2_pair = r2_pair, n_nonlinear = n_nonlinear,
    shape = shape, r2_confounder = r2_confounder, n_proxies = n_proxies,
    confound = confound, slope = slope, r2_slope = r2_slope)
  spec <- c(list(mode = mode, family = family, outcome = outcome,
    n_true = n_true, support = support, effects = effects, signs = signs,
    r2 = r2, r2_group = r2_group, n_decoys = n_decoys, resample = resample,
    predictors = "user", seed = seed,
    rng_kind = .fb_sel_with_seed(seed, RNGkind())), extra)
  if (mode %in% c("null", "decoys")) {
    spec[c("n_true", "r2")] <- NULL
  } else if (outcome == "dense") {
    spec$n_true <- NULL
  }
  if (stated) {
    spec[c("n_true", "support", "effects", "signs", "r2", "outcome")] <- NULL
    spec$beta <- beta
    spec$scale <- scale
  }
  if (!is.null(prevalence)) {
    spec$prevalence <- prevalence
  }
  if (family == "negbin") {
    spec$theta <- theta
  }
  if (family == "binomial" && !is.null(real_y)) {
    prevalence <- real_y[["prevalence"]]
  }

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
    built <- if (stated) {
      .fs_implant_stated(x, y, mode, family, groups, beta, scale, r2_group,
        extra, prevalence, theta)
    } else {
      switch(mode,
        simulate = .fs_implant_simulate(x, y, family, groups, outcome,
          n_true, support, block, effects, signs, r2, r2_group, extra,
          prevalence, theta),
        spike = .fs_implant_spike(x, y, outcome, n_true, support, block,
          effects, signs, r2, extra),
        null = .fs_implant_null(x, y, groups),
        decoys = .fs_implant_decoys(x, y, n_decoys)
      )
    }
    truth <- .new_fs_truth(
      support = built$support,
      beta = built$beta,
      intercept = built$intercept,
      variance = built$variance,
      spec = spec,
      weak = built$weak %||% integer(0L),
      pairs = built$pairs %||% data.frame(j = integer(0L), k = integer(0L)),
      random = built$random %||% list(),
      eta = built$eta,
      shapes = built$shapes,
      confounder = built$confounder
    )
    if (!is.null(tab$sources)) {
      truth$sources <- tab$sources
    }
    truth$real_y <- real_y
    x_out <- built$x %||% x
    # Each decoy is a block of its own, after the blocks of x.
    block_out <- c(block, max(block) + seq_len(ncol(x_out) - p))
    problem <- fs_problem(as.numeric(built$y), x_out, family = family,
      groups = groups, block = block_out,
      slopes = if (is.null(slope)) NULL else colnames(x)[slope])
    .new_fs_sim(problem, truth)
  })
}


#' Turn a data frame of predictors into the candidate matrix
#'
#' A role argument (`y`, `groups`, `treatment`) given as one column name of
#' the data frame is replaced by that column, which leaves the candidates.
#' Numeric columns pass as they are. Factor, character and logical columns
#' become indicators with treatment contrasts, the first level the
#' reference, and the indicators of one column form one block; `sources`
#' then names the column each indicator came from. A matrix passes
#' untouched.
#' @noRd
#' @keywords internal
.fs_table_x <- function(x, roles, block, who) {
  if (!is.data.frame(x)) {
    return(list(x = x, roles = roles, block = block, sources = NULL))
  }
  for (r in names(roles)) {
    v <- roles[[r]]
    if (is.character(v) && length(v) == 1L) {
      if (!v %in% names(x)) {
        stop(call. = FALSE, who, ": `", r, "` = \"", v, "\" names no ",
          "column of `x`. Give one of its column names, or one value per ",
          "row.")
      }
      roles[[r]] <- x[[v]]
      x[[v]] <- NULL
    }
  }
  numeric_col <- vapply(x, is.numeric, logical(1L))
  if (all(numeric_col)) {
    return(list(x = as.matrix(x), roles = roles, block = block,
      sources = NULL))
  }
  missing_col <- names(x)[vapply(x, anyNA, logical(1L))]
  if (length(missing_col)) {
    one <- length(missing_col) == 1L
    stop(call. = FALSE, who, ": ", if (one) "column " else "columns ",
      paste0("`", missing_col, "`", collapse = ", "), " of `x` ",
      if (one) "has" else "have", " missing values. Remove or impute those ",
      "rows first.")
  }
  for (j in which(!numeric_col)) {
    v <- x[[j]]
    if (!is.factor(v) && !is.character(v) && !is.logical(v)) {
      stop(call. = FALSE, who, ": column `", names(x)[j], "` of `x` is of ",
        "class ", class(v)[[1L]], ". Give it as a number or a factor.")
    }
    v <- droplevels(if (is.logical(v)) {
      factor(v, levels = c(FALSE, TRUE))
    } else {
      as.factor(v)
    })
    if (nlevels(v) < 2L) {
      stop(call. = FALSE, who, ": column `", names(x)[j], "` of `x` has ",
        "one level, so it cannot separate rows. Drop it from `x`.")
    }
    x[[j]] <- v
  }
  if (!is.null(block) && length(block) != ncol(x)) {
    stop(call. = FALSE, who, ": `block` must give one block to each ",
      "column of the data frame `x` (", ncol(x), ").")
  }
  contrasts <- lapply(x[!numeric_col], function(v) "contr.treatment")
  mm <- stats::model.matrix(~ ., data = x, contrasts.arg = contrasts)
  assign <- attr(mm, "assign")
  out <- mm[, assign > 0L, drop = FALSE]
  assign <- assign[assign > 0L]
  attr(out, "assign") <- NULL
  attr(out, "contrasts") <- NULL
  # model.matrix() quotes the names a formula could not hold.
  colnames(out) <- unlist(lapply(seq_along(x), function(j) {
    if (numeric_col[[j]]) names(x)[j] else {
      paste0(names(x)[j], levels(x[[j]])[-1L])
    }
  }))
  rownames(out) <- if (.row_names_info(x) < 0L) NULL else row.names(x)
  list(x = out, roles = roles,
    block = if (is.null(block)) assign else block[assign],
    sources = stats::setNames(names(x)[assign], colnames(out)))
}


#' Check and return the predictors as a numeric matrix with names
#' @noRd
#' @keywords internal
.check_fs_implant_x <- function(x) {
  if (!is.matrix(x) || !is.numeric(x) || anyNA(x) || ncol(x) < 1L ||
      nrow(x) < 3L) {
    stop(call. = FALSE, "`x` must be a numeric matrix or data frame with ",
      "no missing values, at least three rows and one column.")
  }
  if (any(!is.finite(x))) {
    stop(call. = FALSE, "`x` must hold finite numbers.")
  }
  if (is.null(colnames(x))) {
    colnames(x) <- paste0("x", seq_len(ncol(x)))
  }
  .fs_check_distinct_names(colnames(x))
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
  seed,
  stated = FALSE
) {
  if (missing(seed) || !.fs_is_count(seed, -.Machine$integer.max)) {
    stop(call. = FALSE, "`seed` must be a single whole number.")
  }
  if (is.null(y) && mode != "simulate") {
    stop(call. = FALSE, "Mode \"", mode, "\" needs the real outcome `y`. ",
      "Give `y`, or use `mode = \"simulate\"`, which draws a new outcome.")
  }
  if (!is.null(y) && (!is.numeric(y) || length(y) != n || anyNA(y))) {
    stop(call. = FALSE, "`y` must be numeric with one value per row of `x` ",
      "and no missing values.")
  }
  if (mode == "spike" && family != "gaussian") {
    stop(call. = FALSE, "Mode \"spike\" adds signal to a Gaussian outcome ",
      "only. Use `family = \"gaussian\"`, or `mode = \"simulate\"` for a ",
      "new outcome of another family.")
  }
  if (!is.null(y)) {
    .check_fs_implant_y(y, mode, family)
  }
  if (!is.null(groups) && (length(groups) != n || anyNA(groups))) {
    stop(call. = FALSE, "`groups` must have one value per row of `x` and ",
      "no missing values.")
  }
  if (!is.numeric(block) || length(block) != p || anyNA(block)) {
    stop(call. = FALSE, "`block` must give one block to each column of `x`.")
  }
  # "null" and "decoys" plant nothing, so `n_true` and `r2` are not theirs;
  # a stated `beta` sets both.
  plants <- mode %in% c("simulate", "spike") && !stated
  # "simulate" may plant nothing, with `n_true` and `r2` both zero.
  empty_ok <- plants && mode == "simulate" && outcome == "sparse"
  if (empty_ok && .fs_is_count(n_true, 0L) && is.numeric(r2) &&
      length(r2) == 1L && !is.na(r2)) {
    .fs_check_coupled(n_true > 0L, r2, "r2", 0.3, "`n_true` is",
      "set `n_true` to 1 or more")
  }
  if (plants && outcome == "sparse" &&
      !.fs_is_count(n_true, if (empty_ok) 0L else 1L)) {
    stop(call. = FALSE, "`n_true` must be a positive whole number.")
  }
  if (plants && outcome == "sparse" && n_true > p) {
    stop(call. = FALSE, "`n_true` cannot exceed the number of columns (", p,
      "). Set `n_true` to ", p, " or fewer.")
  }
  if (plants && (!is.numeric(r2) || length(r2) != 1L || is.na(r2) ||
      r2 < 0 || (r2 == 0 && !empty_ok) || r2 >= 1)) {
    stop(call. = FALSE, "`r2` must be a number in (0, 1).")
  }
  if (!is.numeric(r2_group) || length(r2_group) != 1L || is.na(r2_group) ||
      r2_group < 0 || (if (plants) r2 else 0) + r2_group >= 1) {
    stop(call. = FALSE, "`r2_group` must be at least zero, with `r2` + ",
      "`r2_group` below one.")
  }
  if (r2_group > 0 && is.null(groups)) {
    stop(call. = FALSE, "`r2_group` above zero needs `groups`. Give ",
      "`groups`, one value per row of `x`, or set `r2_group = 0`.")
  }
  if (!is.null(n_decoys) && !.fs_is_count(n_decoys, 1L)) {
    stop(call. = FALSE, "`n_decoys` must be a positive whole number.")
  }
  invisible(TRUE)
}


#' Check that the real outcome is finite, coded for its family, and holds
#' what the mode reads from it
#' @noRd
#' @keywords internal
.check_fs_implant_y <- function(y, mode, family) {
  if (any(!is.finite(y))) {
    stop(call. = FALSE, "`y` must hold finite numbers.")
  }
  if (family == "binomial") {
    if (!all(y %in% c(0, 1))) {
      stop(call. = FALSE, "A binomial `y` must be coded 0 and 1.")
    }
    if (mode == "simulate" && length(unique(y)) < 2L) {
      stop(call. = FALSE, "A binomial `y` must hold both 0 and 1 to set the ",
        "prevalence of a new outcome. Drop `y`, or give `prevalence` in ",
        "its place.")
    }
  }
  if (family %in% c("poisson", "negbin")) {
    if (any(y < 0) || any(y != round(y))) {
      stop(call. = FALSE, "A count `y` must hold non-negative whole numbers.")
    }
    if (mode == "simulate" && all(y == 0)) {
      stop(call. = FALSE, "`y` holds no count above 0, so it cannot set the ",
        "mean of a new outcome. Drop `y`.")
    }
  }
  invisible(TRUE)
}


#' Check the further ingredients and return the slope column as an index
#' @noRd
#' @keywords internal
.check_fs_implant_extra <- function(
  mode,
  outcome,
  n_true,
  groups,
  p,
  names,
  n_pairs,
  r2_pair,
  n_nonlinear,
  r2_confounder,
  n_proxies,
  confound,
  slope,
  r2_slope,
  r2,
  r2_group,
  stated = FALSE
) {
  share_ok <- function(v) {
    is.numeric(v) && length(v) == 1L && !is.na(v) && v >= 0 && v < 1
  }
  if (!.fs_is_count(n_pairs, 0L)) {
    stop(call. = FALSE, "`n_pairs` must be a whole number from 0.")
  }
  if (!share_ok(r2_pair)) {
    stop(call. = FALSE, "`r2_pair` must be a number in [0, 1).")
  }
  if (!.fs_is_count(n_nonlinear, 0L)) {
    stop(call. = FALSE, "`n_nonlinear` must be a whole number from 0.")
  }
  if (!share_ok(r2_confounder)) {
    stop(call. = FALSE, "`r2_confounder` must be a number in [0, 1).")
  }
  planted <- n_pairs > 0L || n_nonlinear > 0L || r2_confounder > 0
  if (planted && mode %in% c("null", "decoys")) {
    stop(call. = FALSE, "Mode \"", mode, "\" plants no signal, so pairs, ",
      "shapes and a confounder cannot be added to it. Use ",
      "`mode = \"simulate\"` or `\"spike\"`, or set `n_pairs`, ",
      "`n_nonlinear` and `r2_confounder` to 0.")
  }
  .fs_check_coupled(n_pairs > 0L, r2_pair, "r2_pair", 0.05, "`n_pairs` is",
    "set `n_pairs` to 1 or more")
  if (n_nonlinear > 0L && outcome == "dense") {
    stop(call. = FALSE, "`n_nonlinear` needs `outcome = \"sparse\"`. ",
      "Set `outcome = \"sparse\"`, or `n_nonlinear = 0`.")
  }
  if (n_nonlinear > 0L && n_nonlinear > n_true) {
    stop(call. = FALSE, "`n_nonlinear` cannot exceed `n_true` (", n_true,
      "). Set `n_true` to ", n_nonlinear, " or more, or lower `n_nonlinear`.")
  }
  if (r2_confounder > 0) {
    if (outcome == "dense") {
      stop(call. = FALSE, "A hidden confounder needs proxy columns off the ",
        "support, and `outcome = \"dense\"` leaves none. Set ",
        "`outcome = \"sparse\"`, or `r2_confounder = 0`.")
    }
    if (!.fs_is_count(n_proxies, 1L)) {
      stop(call. = FALSE, "`n_proxies` must be a positive whole number.")
    }
    if (!.fs_is_count(confound, 0L) || confound > n_true) {
      stop(call. = FALSE, "`confound` must be a whole number from 0 to ",
        "`n_true` (", n_true, "). Lower `confound`, or raise `n_true`.")
    }
  }
  if (!share_ok(r2_slope)) {
    stop(call. = FALSE, "`r2_slope` must be a number in [0, 1).")
  }
  .fs_check_coupled(!is.null(slope), r2_slope, "r2_slope", 0.05,
    "`slope` is given", "name a column in `slope`")
  if (!is.null(slope)) {
    if (mode != "simulate") {
      stop(call. = FALSE, "A random slope is planted in mode \"simulate\" ",
        "only. Use `mode = \"simulate\"`, or drop `slope`.")
    }
    if (is.null(groups)) {
      stop(call. = FALSE, "A random `slope` needs `groups`. Give `groups`, ",
        "one value per row of `x`, or drop `slope`.")
    }
    if (is.character(slope) && length(slope) == 1L) {
      slope <- match(slope, names)
    }
    if (!.fs_is_count(slope, 1L) || slope > p) {
      stop(call. = FALSE, "`slope` must name one column of `x`, as an index ",
        "or a name.")
    }
  }
  r2_used <- if (mode %in% c("simulate", "spike") && !stated) r2 else 0
  if (r2_used + r2_pair + r2_confounder + r2_slope + r2_group >= 1) {
    stop(call. = FALSE, "`r2`, `r2_pair`, `r2_confounder`, `r2_slope` and ",
      "`r2_group` must sum below one, to leave residual variance. Lower ",
      "one or more of them.")
  }
  if (is.null(slope)) NULL else as.integer(slope)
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
#'
#' Only columns that vary over the rows can be true predictors.
#' @noRd
#' @keywords internal
.fs_implant_raw_beta <- function(x, outcome, n_true, support, block, effects,
                                 signs) {
  p <- ncol(x)
  beta <- numeric(p)
  varies <- which(!.fs_constant_columns(x))
  if (outcome == "dense") {
    beta[varies] <- stats::rnorm(p)[varies]
    return(list(beta = beta, support = varies))
  }
  if (n_true > length(varies)) {
    stop(call. = FALSE, "`n_true` (", n_true, ") is more than the ",
      .fs_count(length(varies), "column"), " that vary over the rows. ",
      "Lower `n_true`.")
  }
  set <- varies[.fs_place_support(length(varies), n_true, support,
    block[varies])]
  beta[set] <- .fs_effect_sizes(n_true, effects) *
    .fs_draw_signs(n_true, signs)
  list(beta = beta, support = set)
}


#' Warn when equal effects per unit give the true terms very unequal sizes
#'
#' A shaped term is standardised, so its standard deviation is one.
#' @noRd
#' @keywords internal
.fs_warn_unequal_scales <- function(x, support, shaped) {
  if (length(support) < 2L) {
    return(invisible(NULL))
  }
  sds <- apply(x[, support, drop = FALSE], 2L, stats::sd)
  sds[support %in% shaped] <- 1
  if (max(sds) <= 10 * min(sds)) {
    return(invisible(NULL))
  }
  at <- c(which.min(sds), which.max(sds))
  warning(warningCondition(paste0("fs_implant(): the true predictors have ",
    "standard deviations from ", signif(sds[[at[1L]]], 2L), " (`",
    colnames(x)[support[at[1L]]], "`) to ", signif(sds[[at[2L]]], 2L), " (`",
    colnames(x)[support[at[2L]]], "`), and their effects are sized per unit ",
    "of the column, so some carry almost none of the planted variance. See ",
    "the shares in summary(), or give `scale(x)` for `x`."),
    class = "fs_unequal_scales", call = NULL))
}


#' Refuse Gaussian noise that repeats a column of x
#'
#' Under one seed the first normal draws are the same numbers wherever they
#' are made, so a column simulated under `seed` can come back as the noise.
#' @noRd
#' @keywords internal
.fs_check_noise <- function(noise, x) {
  r <- suppressWarnings(abs(stats::cor(x, noise)))
  copied <- which(r > 1 - 1e-10)
  if (length(copied)) {
    stop(call. = FALSE, "fs_implant(): under this `seed` the noise is a copy ",
      "of column `", colnames(x)[copied[1L]], "`. `x` was simulated under ",
      "the same seed. Give another `seed`.")
  }
  invisible(TRUE)
}


#' Refuse groups of one row each, which cannot split the variance of y
#' @noRd
#' @keywords internal
.fs_check_group_rows <- function(groups) {
  if (!is.null(groups) && nlevels(groups) == length(groups)) {
    stop(call. = FALSE, "`groups` has one row in every group, so the group ",
      "variance of `y` cannot be told from its residual variance. Drop ",
      "`groups`, or give groups with two rows or more.")
  }
  invisible(TRUE)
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
                                 r2_group, extra, prevalence = NULL,
                                 theta = Inf) {
  n <- nrow(x)
  raw <- .fs_implant_raw_beta(x, outcome, n_true, support, block,
    effects, signs)
  parts <- .fs_implant_raw_parts(x, raw, signs, extra)
  shares <- r2 + extra$r2_pair + extra$r2_confounder + extra$r2_slope

  # Variance budget ------------------------------------------------------------
  if (family == "gaussian" && !is.null(y)) {
    .fs_check_group_rows(groups)
    null_fit <- .fs_oneway_components(y, groups)
    total <- sum(null_fit)
    var_group <- null_fit[["group"]]
    var_residual <- total - shares * total - var_group
    if (!(var_residual > 0)) {
      stop(call. = FALSE, "The group variance of `y` leaves no residual ",
        "variance once the requested shares are planted; lower them.")
    }
    centre <- mean(y)
  } else {
    var_residual <- if (family == "gaussian") {
      1
    } else {
      .fs_residual_variance(family,
        count_mean = if (family %in% c("poisson", "negbin")) {
          if (is.null(y)) 5 else mean(y)
        } else {
          5
        },
        theta = if (family == "negbin") theta else Inf)
    }
    total <- var_residual / (1 - shares - r2_group)
    var_group <- r2_group * total
    centre <- switch(family,
      gaussian = 0,
      binomial = 0,
      poisson = ,
      negbin = log(if (is.null(y)) 5 else mean(y)) -
        (shares + r2_group) * total / 2
    )
  }

  # Signal, group intercepts and response ------------------------------------
  targets <- c(fixed = r2, pair = extra$r2_pair,
    confounder = extra$r2_confounder) * total
  planted <- .fs_implant_scale_parts(x, raw, parts, targets)
  fixed <- planted$fixed
  random <- list(group = NULL)
  eta_random <- numeric(n)
  if (!is.null(groups) && var_group > 0) {
    random$group <- sqrt(var_group) * stats::rnorm(nlevels(groups))
    eta_random <- random$group[as.integer(groups)]
  }
  var_slope <- extra$r2_slope * total
  if (!is.null(extra$slope)) {
    xs <- x[, extra$slope]
    random$slope <- sqrt(var_slope / mean(xs^2)) *
      stats::rnorm(nlevels(groups))
    eta_random <- eta_random + random$slope[as.integer(groups)] * xs
  }
  intercept <- if (is.null(prevalence)) {
    centre - mean(fixed)
  } else {
    .fs_solve_prevalence(fixed + eta_random, prevalence)
  }
  eta <- intercept + fixed + eta_random
  y_new <- switch(family,
    gaussian = {
      noise <- stats::rnorm(n, sd = sqrt(var_residual))
      .fs_check_noise(noise, x)
      eta + noise
    },
    binomial = stats::rbinom(n, 1L, stats::plogis(eta)),
    poisson = stats::rpois(n, exp(eta)),
    negbin = stats::rnbinom(n, size = theta, mu = exp(eta))
  )
  variance <- c(fixed = r2 * total, group = var_group,
    residual = var_residual)
  extra_var <- c(targets[c("pair", "confounder")], slope = var_slope)
  variance <- c(variance, extra_var[extra_var > 0])
  c(
    list(y = y_new, intercept = intercept, variance = variance,
      random = random, eta = eta),
    .fs_implant_truth_parts(x, planted, sum(variance))
  )
}


#' Spike: planted signal added to the real outcome
#' @noRd
#' @keywords internal
.fs_implant_spike <- function(x, y, outcome, n_true, support, block, effects,
                              signs, r2, extra) {
  raw <- .fs_implant_raw_beta(x, outcome, n_true, support, block,
    effects, signs)
  parts <- .fs_implant_raw_parts(x, raw, signs, extra)
  var_y <- stats::var(y)
  shares <- r2 + extra$r2_pair + extra$r2_confounder
  target <- shares / (1 - shares) * var_y
  targets <- c(fixed = r2, pair = extra$r2_pair,
    confounder = extra$r2_confounder) / shares * target
  planted <- .fs_implant_scale_parts(x, raw, parts, targets)
  fixed <- planted$fixed
  variance <- c(fixed = targets[["fixed"]], residual = var_y)
  extra_var <- targets[c("pair", "confounder")]
  variance <- c(variance, extra_var[extra_var > 0])
  c(
    list(y = y + fixed - mean(fixed), intercept = 0, variance = variance,
      eta = NULL),
    .fs_implant_truth_parts(x, planted, target + var_y)
  )
}


#' Simulate or spike with stated main effects
#'
#' The main effects add to the outcome without them: the one-way null fit
#' of `y` (Gaussian with `y`), `y` itself in "spike", and otherwise the
#' group, slope and residual parts on the latent scale. Under
#' `scale = "sd"` a coefficient is in standard deviations of that outcome
#' per standard deviation of its column.
#' @noRd
#' @keywords internal
.fs_implant_stated <- function(x, y, mode, family, groups, beta, scale,
                               r2_group, extra, prevalence = NULL,
                               theta = Inf) {
  n <- nrow(x)
  support <- unname(which(beta != 0))
  beta <- unname(beta)
  flat <- support[.fs_constant_columns(x[, support, drop = FALSE])]
  if (length(flat)) {
    stop(call. = FALSE, "fs_implant(): ",
      paste0("`", colnames(x)[flat], "`", collapse = ", "),
      if (length(flat) == 1L) " is" else " are", " constant over the rows, ",
      "so a coefficient has no effect. Drop it from `beta`.")
  }
  if (mode == "spike") {
    var_group <- 0
    var_residual <- stats::var(y)
    total <- var_residual
  } else if (family == "gaussian" && !is.null(y)) {
    .fs_check_group_rows(groups)
    null_fit <- .fs_oneway_components(y, groups)
    total <- sum(null_fit)
    var_group <- null_fit[["group"]]
    var_residual <- total - extra$r2_slope * total - var_group
    if (!(var_residual > 0)) {
      stop(call. = FALSE, "The group variance of `y` leaves no residual ",
        "variance once the requested shares are planted; lower them.")
    }
  } else {
    var_residual <- if (family == "gaussian") {
      1
    } else {
      .fs_residual_variance(family,
        count_mean = if (family %in% c("poisson", "negbin") && !is.null(y)) {
          mean(y)
        } else {
          5
        },
        theta = if (family == "negbin") theta else Inf)
    }
    total <- var_residual / (1 - extra$r2_slope - r2_group)
    var_group <- r2_group * total
  }
  if (scale == "sd") {
    beta[support] <- beta[support] * sqrt(total) /
      .fs_stated_sd(x, support, "fs_implant()")
  }
  fixed <- drop(x %*% beta)
  var_fixed <- stats::var(fixed)
  planted <- list(beta = beta, shapes = .fs_empty_shapes(),
    pairs = data.frame(j = integer(0L), k = integer(0L)), confounder = NULL,
    main = fixed, fixed = fixed, support = support)

  if (mode == "spike") {
    variance <- c(fixed = var_fixed, residual = var_residual)
    return(c(
      list(y = y + fixed - mean(fixed), intercept = 0, variance = variance,
        eta = NULL),
      .fs_implant_truth_parts(x, planted, sum(variance))
    ))
  }
  var_slope <- extra$r2_slope * total
  centre <- switch(family,
    gaussian = if (is.null(y)) 0 else mean(y),
    binomial = 0,
    poisson = ,
    negbin = log(if (is.null(y)) 5 else mean(y)) -
      (var_fixed + var_slope + var_group) / 2
  )
  random <- list(group = NULL)
  eta_random <- numeric(n)
  if (!is.null(groups) && var_group > 0) {
    random$group <- sqrt(var_group) * stats::rnorm(nlevels(groups))
    eta_random <- random$group[as.integer(groups)]
  }
  if (!is.null(extra$slope)) {
    xs <- x[, extra$slope]
    random$slope <- sqrt(var_slope / mean(xs^2)) *
      stats::rnorm(nlevels(groups))
    eta_random <- eta_random + random$slope[as.integer(groups)] * xs
  }
  intercept <- if (is.null(prevalence)) {
    centre - mean(fixed)
  } else {
    .fs_solve_prevalence(fixed + eta_random, prevalence)
  }
  eta <- intercept + fixed + eta_random
  y_new <- switch(family,
    gaussian = {
      noise <- stats::rnorm(n, sd = sqrt(var_residual))
      .fs_check_noise(noise, x)
      eta + noise
    },
    binomial = stats::rbinom(n, 1L, stats::plogis(eta)),
    poisson = stats::rpois(n, exp(eta)),
    negbin = stats::rnbinom(n, size = theta, mu = exp(eta))
  )
  variance <- c(fixed = var_fixed, group = var_group,
    residual = var_residual)
  if (var_slope > 0) {
    variance <- c(variance, slope = var_slope)
  }
  c(
    list(y = y_new, intercept = intercept, variance = variance,
      random = random, eta = eta),
    .fs_implant_truth_parts(x, planted, sum(variance))
  )
}


#' Raw planted parts beyond the linear main effects, before scaling
#'
#' Draws, in this order and only when asked for, the shaped columns, the
#' interacting pairs and the hidden confounder, so a call without them
#' makes no draw beyond those it made before they existed.
#' @noRd
#' @keywords internal
.fs_implant_raw_parts <- function(x, raw, signs, extra) {
  beta_lin <- raw$beta
  shapes <- .fs_empty_shapes()
  if (extra$n_nonlinear > 0L) {
    bends <- raw$support[.fs_shape_bends(x[, raw$support, drop = FALSE],
      extra$shape)]
    if (length(bends) < extra$n_nonlinear) {
      stop(call. = FALSE, "`n_nonlinear` (", extra$n_nonlinear, ") is more ",
        "than the ", .fs_count(length(bends), "true column"), " with a \"",
        extra$shape, "\" term that is neither constant nor linear. A ",
        "two-valued column has none. Lower `n_nonlinear`, or leave such ",
        "columns out of `x`.")
    }
    pick <- bends[sample.int(length(bends), extra$n_nonlinear)]
    shapes <- .fs_shape_cuts(x, sort(pick), extra$shape)
    shapes$coef <- raw$beta[shapes$j]
    beta_lin[shapes$j] <- 0
  }
  pairs <- data.frame(j = integer(0L), k = integer(0L))
  if (extra$n_pairs > 0L) {
    # A product with a constant column is a main effect of the other one.
    constant <- which(.fs_constant_columns(x))
    pairs <- .fs_draw_pairs(ncol(x), raw$support, constant,
      extra$n_pairs, extra$heredity)
    pairs <- .fs_pair_cuts(x, pairs, extra$pair_form)
    pairs$coef <- .fs_draw_signs(nrow(pairs), signs)
  }
  confounder <- NULL
  if (extra$r2_confounder > 0) {
    confounder <- .fs_draw_confounder(x, raw$support, pairs,
      extra$n_proxies, extra$confound)
  }
  .fs_warn_unequal_scales(x, raw$support, shapes$j)
  list(beta_lin = beta_lin, shapes = shapes, pairs = pairs,
    confounder = confounder)
}


#' Scale the planted parts to their target variances over the rows
#'
#' Each part is scaled to its own target. When two or more parts are
#' planted, all are then scaled by one factor so that their sum has the
#' total target, as [fs_design()] does for main effects and pairs. With one
#' part no joint factor is applied, which keeps the result of a call that
#' plants linear main effects only exactly as it was.
#' @noRd
#' @keywords internal
.fs_implant_scale_parts <- function(x, raw, parts, targets) {
  raw_main <- drop(x %*% parts$beta_lin) + .fs_shape_part(x, parts$shapes)
  raw_pair <- .fs_pair_part(x, parts$pairs)
  raw_u <- if (is.null(parts$confounder)) {
    numeric(nrow(x))
  } else {
    parts$confounder$u
  }
  s_main <- .fs_part_scale(raw_main, targets[["fixed"]],
    "The planted columns are constant over the rows")
  s_pair <- .fs_part_scale(raw_pair, targets[["pair"]],
    "The pair terms cancel over the rows")
  s_u <- .fs_part_scale(raw_u, targets[["confounder"]],
    "The confounder is constant over the rows")
  joint <- 1
  if (sum(targets > 0) > 1L) {
    sum_scaled <- s_main * raw_main + s_pair * raw_pair + s_u * raw_u
    joint <- sqrt(sum(targets) / stats::var(sum_scaled))
  }
  beta <- raw$beta * s_main * joint
  beta[parts$shapes$j] <- 0
  shapes <- parts$shapes
  shapes$coef <- shapes$coef * s_main * joint
  pairs <- parts$pairs
  if (nrow(pairs)) {
    pairs$coef <- pairs$coef * s_pair * joint
  }
  confounder <- parts$confounder
  u_part <- numeric(nrow(x))
  if (!is.null(confounder)) {
    confounder$coef <- s_u * joint
    u_part <- confounder$coef * confounder$u
  }
  main <- drop(x %*% beta) + .fs_shape_part(x, shapes) +
    .fs_pair_part(x, pairs)
  list(beta = beta, shapes = shapes, pairs = pairs, confounder = confounder,
    main = main, fixed = main + u_part, support = raw$support)
}


#' The truth's record of the planted parts
#' @noRd
#' @keywords internal
.fs_implant_truth_parts <- function(x, planted, var_total) {
  beta <- planted$beta
  beta[planted$shapes$j] <- NA_real_
  pairs <- planted$pairs
  if (nrow(pairs)) {
    pairs <- .fs_pair_shares(x, pairs, planted$beta, planted$main,
      var_total)
  }
  confounder <- planted$confounder
  if (!is.null(confounder)) {
    fit <- stats::lm.fit(cbind(1, x), confounder$u)
    confounder$bias <- confounder$coef * unname(fit$coefficients[-1L])
  }
  list(
    support = planted$support, beta = beta, pairs = pairs,
    shapes = if (nrow(planted$shapes)) planted$shapes else NULL,
    confounder = confounder
  )
}


#' Shaped-column table with no rows
#' @noRd
#' @keywords internal
.fs_empty_shapes <- function() {
  data.frame(j = integer(0L), shape = character(0L), cut = numeric(0L),
    width = numeric(0L), centre = numeric(0L), scale = numeric(0L),
    coef = numeric(0L), stringsAsFactors = FALSE)
}


#' Fix the cut point, width, centre and scale of each shaped column
#' @noRd
#' @keywords internal
.fs_shape_cuts <- function(x, j, shape) {
  cols <- x[, j, drop = FALSE]
  shapes <- data.frame(j = as.integer(j), shape = rep(shape, length(j)),
    cut = switch(shape,
      quadratic = colMeans(cols),
      sine = apply(cols, 2L, min),
      threshold = apply(cols, 2L, stats::median)
    ),
    width = if (shape == "sine") {
      apply(cols, 2L, function(v) diff(range(v)))
    } else {
      rep(NA_real_, length(j))
    },
    centre = 0, scale = 1, coef = 0, stringsAsFactors = FALSE)
  rownames(shapes) <- NULL
  raw <- .fs_shape_raw(x, shapes)
  shapes$centre <- colMeans(raw)
  shapes$scale <- apply(raw, 2L, stats::sd)
  shapes
}


#' TRUE for each column whose shaped term is neither constant nor linear
#'
#' A sine that is zero at every value of a column comes back as rounding
#' error, and a square of a symmetric two-valued column as a constant, so a
#' term counts as constant below a tolerance on the scale of the term.
#' @noRd
#' @keywords internal
.fs_shape_bends <- function(cols, shape) {
  if (!ncol(cols)) {
    return(logical(0L))
  }
  raw <- .fs_shape_raw(cols, .fs_shape_cuts(cols, seq_len(ncol(cols)), shape))
  size <- if (shape == "quadratic") apply(cols, 2L, stats::var) else 1
  values <- apply(cols, 2L, function(v) length(unique(v)))
  unname(values > 2L & apply(raw, 2L, stats::sd) > 1e-8 * size)
}


#' Raw shaped terms, one column per shaped column
#' @noRd
#' @keywords internal
.fs_shape_raw <- function(x, shapes) {
  out <- matrix(0, nrow = nrow(x), ncol = nrow(shapes))
  for (i in seq_len(nrow(shapes))) {
    v <- x[, shapes$j[i]] - shapes$cut[i]
    out[, i] <- switch(shapes$shape[i],
      quadratic = v^2,
      sine = sin(2 * pi * v / shapes$width[i]),
      threshold = (v > 0) * 1
    )
  }
  out
}


#' The shaped columns' contribution to the linear predictor
#' @noRd
#' @keywords internal
.fs_shape_part <- function(x, shapes) {
  if (is.null(shapes) || nrow(shapes) == 0L) {
    return(numeric(nrow(x)))
  }
  raw <- .fs_shape_raw(x, shapes)
  std <- sweep(sweep(raw, 2L, shapes$centre), 2L, shapes$scale, `/`)
  drop(std %*% shapes$coef)
}


#' A hidden confounder built from the columns in hand
#'
#' U is the standardised sum of three standardised parts: the mean of the
#' standardised confounded true columns, the mean of the standardised
#' proxies, and independent normal noise. Without confounded columns it is
#' the proxies and the noise.
#' @noRd
#' @keywords internal
.fs_draw_confounder <- function(x, support, pairs, n_proxies, confound) {
  pool <- setdiff(which(!.fs_constant_columns(x)),
    c(support, pairs$j, pairs$k))
  if (length(pool) < n_proxies) {
    stop(call. = FALSE, "A hidden confounder needs `n_proxies` (",
      n_proxies, ") columns off the support and outside the pairs; ",
      length(pool), " are available.")
  }
  proxies <- sort(pool[sample.int(length(pool), n_proxies)])
  confounded <- if (confound > 0L) {
    sort(support[sample.int(length(support), confound)])
  } else {
    integer(0L)
  }
  standard <- function(v) (v - mean(v)) / stats::sd(v)
  block_mean <- function(cols) {
    standard(rowMeans(apply(x[, cols, drop = FALSE], 2L, standard)))
  }
  u <- block_mean(proxies) + stats::rnorm(nrow(x))
  if (length(confounded)) {
    u <- u + block_mean(confounded)
  }
  u <- standard(u)
  list(u = u, coef = 1, proxies = proxies, confounded = confounded,
    cor = drop(stats::cor(x, u)))
}


#' Null: the real outcome permuted within groups
#'
#' A column constant within every group keeps its relation to the group means
#' of y, so it is left unlabelled, as the original columns are in "decoys".
#' @noRd
#' @keywords internal
.fs_implant_null <- function(x, y, groups) {
  units <- if (is.null(groups)) {
    list(seq_along(y))
  } else {
    split(seq_along(y), groups)
  }
  unlabelled <- integer(0L)
  if (!is.null(groups)) {
    first <- match(groups, groups)
    unlabelled <- unname(which(colSums(x != x[first, , drop = FALSE]) == 0 &
      !.fs_constant_columns(x)))
    if (length(unlabelled) == ncol(x)) {
      stop(call. = FALSE, "fs_implant(): every column of `x` is constant ",
        "within every group, and permuting `y` within groups keeps its ",
        "relation to such columns. Drop `groups` to permute over all rows.")
    }
  }
  beta <- numeric(ncol(x))
  beta[unlabelled] <- NA_real_
  y_new <- y
  for (rows in units) {
    y_new[rows] <- y[rows[sample.int(length(rows))]]
  }
  list(
    y = y_new, support = integer(0L), beta = beta, weak = unlabelled,
    intercept = mean(y), variance = c(fixed = 0, residual = stats::var(y))
  )
}


#' Decoys: row-permuted copies of columns of x appended as known nulls
#'
#' Each pass takes up to all the columns of x once, under one row permutation.
#' @noRd
#' @keywords internal
.fs_implant_decoys <- function(x, y, n_decoys) {
  p <- ncol(x)
  k <- n_decoys %||% p
  passes <- lapply(seq_len(ceiling(k / p)), function(i) {
    source <- sample.int(p, min(p, k - (i - 1L) * p))
    x[sample.int(nrow(x)), source, drop = FALSE]
  })
  decoys <- do.call(cbind, passes)
  colnames(decoys) <- make.unique(
    c(colnames(x), paste0("decoy", seq_len(k))))[p + seq_len(k)]
  list(
    x = cbind(x, decoys), y = y, support = integer(0L),
    beta = c(rep(NA_real_, p), numeric(k)), weak = seq_len(p),
    intercept = mean(y), variance = c(fixed = 0, residual = stats::var(y))
  )
}
