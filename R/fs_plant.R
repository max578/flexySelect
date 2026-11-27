# fs_plant.R -- the causal arm's simulator: a planted effect of a kept
# treatment on one outcome, or on two outcomes with correlated residuals,
# over the predictors of a null clone or any numeric matrix. A numeric dose
# with three or more levels takes a dose-response shape. The treatment is
# never redrawn.


#' Plant a known treatment effect on kept predictors
#'
#' @description
#' Draws an outcome, or two jointly, whose dependence on a kept treatment is
#' known, over predictors taken as they are. The result is an `fs_sim`, so
#' selectors run on it as on any other draw, and [fs_effect()] estimates
#' the planted effect under a chosen adjustment.
#'
#' @details
#' **Outcome.** For outcome \eqn{k}, row \eqn{i} in group \eqn{g},
#' \deqn{y_{ik} = \delta_k f_k(t_i) + b_{gk} + e_{ik},}
#' with \eqn{b_{gk} \sim N(0, r)} and \eqn{e_{ik} \sim N(0, 1 - r)}, where
#' \eqn{r} is `r2_group`. With no treatment effect the outcome has unit
#' variance, so `effect` is in outcome standard deviations. Group effects
#' are drawn separately for each outcome, and the two residuals of a row
#' have correlation `rho`. The predictors in `x` have no effect: the truth's
#' support is empty, and every column is a candidate control.
#'
#' **Treatment.** A treatment with two values plants a shift of `effect`
#' from the lower value (or first level) to the other. A numeric treatment
#' with three or more values is a dose. With \eqn{u} the dose rescaled to
#' \[0, 1\] over its range, `shape` gives
#'   * `"rise"`: \eqn{f(u) = u}, a steady rise;
#'   * `"plateau"`: \eqn{f(u) = (1 - e^{-5u}) / (1 - e^{-5})}, a rise that
#'     levels off;
#'   * `"optimum"`: \eqn{f(u) = 1 - ((u - 0.6) / 0.6)^2}, highest at 60% of
#'     the range;
#'   * `"none"`: \eqn{f(u) = 0}.
#'
#' Every shape is 0 at the lowest dose and at most 1, so `effect` is the
#' largest gain over the lowest dose. A factor with more than two levels is
#' declined: in a null clone its codes are a random permutation and carry
#' no order.
#'
#' **Truth.** `truth$causal` holds the treatment, its levels, the planted
#' contrast of every level against the lowest for each outcome, the shapes,
#' `rho`, the outcome matrix and the clone's complete-case set.
#'
#' @param x A numeric matrix of predictors, or an `fs_clone_data` from
#'   [fs_from_clone()], which also supplies the treatment, the groups and
#'   the complete-case set.
#' @param treatment The treatment, one value per row of `x`. Taken from `x`
#'   when it is an `fs_clone_data`.
#' @param effect Planted effect in outcome standard deviations: one value
#'   for one outcome, or two for two outcomes planted jointly. Names, when
#'   given, name the outcomes.
#' @param shape Dose-response shape, one per outcome or one for both:
#'   `"rise"`, `"plateau"`, `"optimum"` or `"none"`. A two-valued treatment
#'   takes `"rise"` or `"none"`.
#' @param groups Optional grouping of the rows. Taken from `x` when it is an
#'   `fs_clone_data`.
#' @param r2_group Share of the outcome variance between groups, in \[0, 1).
#' @param rho Correlation of the two outcomes' residuals. Zero for one
#'   outcome.
#' @param seed Integer seed. The caller's random-number state is put back.
#'
#' @returns An object of class `fs_sim` whose problem holds the first
#'   outcome, and whose truth carries `causal` as described in Details.
#'
#' @seealso [fs_effect()] estimates the planted effect, and
#'   [fs_effect_ademp()] summarises the estimates over replicates.
#'
#' @examples
#' x <- matrix(stats::rnorm(400L), ncol = 2L)
#' dose <- rep(c(0, 40, 80, 120), each = 50L)
#' sim <- fs_plant(x, dose, effect = c(yield = 0.5, protein = 0.3),
#'   shape = c("optimum", "rise"), rho = -0.4, seed = 1L)
#' sim$truth$causal$contrast
#'
#' @export
fs_plant <- function(
  x,
  treatment = NULL,
  effect = 0,
  shape = c("rise", "plateau", "optimum", "none"),
  groups = NULL,
  r2_group = 0,
  rho = 0,
  seed
) {
  complete <- NULL
  if (inherits(x, "fs_clone_data")) {
    if (!is.null(treatment) || !is.null(groups)) {
      stop(call. = FALSE, "fs_plant(): `treatment` and `groups` are taken ",
        "from the fs_clone_data and must not be given.")
    }
    treatment <- x$treatment
    groups <- x$groups
    complete <- x$complete
    x <- x$x
  }
  if (!is.matrix(x) || !is.numeric(x) || anyNA(x)) {
    stop(call. = FALSE, "fs_plant(): `x` must be a numeric matrix without ",
      "missing values, or an fs_clone_data.")
  }
  n <- nrow(x)
  if (is.null(treatment) || length(treatment) != n || anyNA(treatment)) {
    stop(call. = FALSE, "fs_plant(): `treatment` must have one non-missing ",
      "value per row of `x`.")
  }
  if (!is.null(groups) && (length(groups) != n || anyNA(groups))) {
    stop(call. = FALSE, "fs_plant(): `groups` must have one non-missing ",
      "value per row of `x`.")
  }
  if (missing(seed) || !is.numeric(seed) || length(seed) != 1L ||
      is.na(seed)) {
    stop(call. = FALSE, "fs_plant(): `seed` must be one whole number.")
  }
  shape <- if (missing(shape)) "rise" else shape
  plan <- .fs_plant_plan(treatment, effect, shape, r2_group, rho)
  if (is.null(colnames(x))) {
    colnames(x) <- paste0("x", seq_len(ncol(x)))
  }
  if (!is.null(groups)) {
    groups <- droplevels(as.factor(groups))
  }

  # The outcomes ---------------------------------------------------------------
  k <- length(plan$effect)
  mu <- vapply(seq_len(k), function(j) {
    plan$effect[[j]] * .fs_dose_shape(plan$u, plan$shape[[j]])
  }, numeric(n))
  mu <- matrix(mu, nrow = n)
  y <- .fb_sel_with_seed(seed, {
    e <- matrix(stats::rnorm(n * k), nrow = n)
    if (k == 2L) {
      e[, 2L] <- rho * e[, 1L] + sqrt(1 - rho^2) * e[, 2L]
    }
    e <- e * sqrt(1 - r2_group)
    if (!is.null(groups) && r2_group > 0) {
      b <- matrix(stats::rnorm(nlevels(groups) * k, sd = sqrt(r2_group)),
        ncol = k)
      e <- e + b[as.integer(groups), , drop = FALSE]
    }
    mu + e
  })
  colnames(y) <- plan$outcomes

  # The truth ------------------------------------------------------------------
  lev_u <- plan$level_u
  contrast <- do.call(rbind, lapply(seq_len(k), function(j) {
    f <- plan$effect[[j]] * .fs_dose_shape(lev_u, plan$shape[[j]])
    data.frame(outcome = plan$outcomes[[j]], level = plan$levels[-1L],
      truth = f[-1L], stringsAsFactors = FALSE)
  }))
  p <- ncol(x)
  truth <- .new_fs_truth(
    support = integer(0L),
    beta = rep(0, p),
    intercept = 0,
    variance = list(group = r2_group, residual = 1 - r2_group),
    spec = list(mode = "causal", effect = plan$effect, shape = plan$shape,
      r2_group = r2_group, rho = rho, seed = seed),
    eta = mu[, 1L]
  )
  truth$causal <- list(
    treatment = treatment,
    levels = plan$levels,
    dose = plan$dose,
    contrast = contrast,
    shape = stats::setNames(plan$shape, plan$outcomes),
    rho = rho,
    y = y,
    complete = complete
  )
  problem <- fs_problem(y = y[, 1L], x = x, groups = groups)
  .new_fs_sim(problem, truth)
}


#' The dose-response shapes, on the dose rescaled to [0, 1]
#' @noRd
#' @keywords internal
.fs_dose_shape <- function(u, shape) {
  switch(shape,
    rise = u,
    plateau = (1 - exp(-5 * u)) / (1 - exp(-5)),
    optimum = 1 - ((u - 0.6) / 0.6)^2,
    none = 0 * u
  )
}


#' Check the treatment and the effect grid of fs_plant(); return the plan
#' @noRd
#' @keywords internal
.fs_plant_plan <- function(treatment, effect, shape, r2_group, rho) {
  invalid <- function(msg) {
    stop(.fb_refusal_condition("causal_effect_grid_invalid",
      paste0("fs_plant(): ", msg)))
  }
  if (!is.numeric(effect) || !length(effect) %in% 1:2 ||
      any(!is.finite(effect))) {
    invalid("`effect` must be one or two finite numbers.")
  }
  k <- length(effect)
  outcomes <- names(effect)
  if (is.null(outcomes) || anyNA(outcomes) || any(!nzchar(outcomes)) ||
      anyDuplicated(outcomes)) {
    outcomes <- if (k == 1L) "y" else c("y1", "y2")
  }
  shapes <- c("rise", "plateau", "optimum", "none")
  if (!is.character(shape) || !length(shape) %in% c(1L, k) ||
      !all(shape %in% shapes)) {
    invalid(paste0("`shape` must be one of \"",
      paste(shapes, collapse = "\", \""), "\", once or once per outcome."))
  }
  shape <- rep_len(shape, k)
  if (!is.numeric(r2_group) || length(r2_group) != 1L || is.na(r2_group) ||
      r2_group < 0 || r2_group >= 1) {
    invalid("`r2_group` must be one number in [0, 1).")
  }
  if (!is.numeric(rho) || length(rho) != 1L || is.na(rho) ||
      abs(rho) >= 1 || (k == 1L && rho != 0)) {
    invalid("`rho` must be in (-1, 1), and zero for one outcome.")
  }

  values <- sort(unique(treatment))
  n_values <- length(values)
  if (n_values < 2L || (!is.numeric(treatment) && n_values > 2L)) {
    stop(.fb_refusal_condition(
      "causal_treatment_levels_unsupported",
      paste0("fs_plant(): the treatment takes ", n_values, " distinct ",
        "value(s). An effect needs two, or a numeric dose with three or ",
        "more: a factor's codes in a null clone carry no order.")
    ))
  }
  dose <- is.numeric(treatment) && n_values > 2L
  if (!dose && any(!shape %in% c("rise", "none"))) {
    invalid("a two-valued treatment takes the shape \"rise\" or \"none\".")
  }
  if (dose) {
    rng <- range(values)
    level_u <- (values - rng[1L]) / (rng[2L] - rng[1L])
    u <- (treatment - rng[1L]) / (rng[2L] - rng[1L])
  } else {
    level_u <- c(0, 1)
    u <- as.numeric(match(as.character(treatment), as.character(values))) - 1
  }
  list(effect = unname(effect), outcomes = outcomes, shape = shape,
    levels = as.character(values), level_u = level_u, u = u, dose = dose)
}
