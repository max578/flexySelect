# fs_plant.R -- the causal arm's simulator: a planted effect of a kept
# treatment on one outcome, or on two outcomes with correlated residuals,
# over the predictors of a null clone or any numeric matrix. A numeric dose
# with three or more levels takes a dose-response shape. The treatment is
# kept as given, unless a regime or a confounding pattern draws it.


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
#' largest gain of the curve over the lowest dose. `"optimum"` reaches it at
#' 60% of the range only: when no dose lies there, the largest planted
#' contrast is smaller, and `truth$causal$contrast` states it. A factor with
#' more than two levels is
#' declined: in a null clone its codes are a random permutation and carry
#' no order.
#'
#' **Truth.** `truth$causal` holds the treatment, its levels, the planted
#' contrast of every level against the lowest for each outcome, the shapes,
#' `rho`, the outcome matrix and the clone's complete-case set.
#'
#' **A generated regime.** With `regime`, from [fs_regime()] or a preset
#' name, and `x` and `treatment` left `NULL`, every node of the regime is
#' drawn in causal order: the treatment is a generated node here, the one
#' case in which it is drawn. The observed nodes other than the treatment
#' and the outcome become the columns of `x`, the candidate controls. The
#' truth's support is the controls with an edge into the outcome, with
#' their coefficients as `beta`, so selectors and [fs_score()] run as on
#' any draw. `truth$causal` holds the continuous treatment, the estimand
#' and its value as the planted `"slope"`, the regime, the role table, the
#' first valid adjustment set (or `NULL`) and any node on which the sample
#' is selected. With a selection, rows are drawn until `n` of them have the
#' node within the band the regime states, and that node is always
#' adjusted for by [fs_effect()].
#'
#' **The treatment in the selection problem.** By default the problem of a
#' regime draw carries the treatment as a protected column (see
#' [fs_problem()]). A penalised selector then keeps the treatment in every
#' fit. A pure instrument is independent of the outcome given the
#' treatment, so such a selector tends to drop it. The selectors
#' `post_double` and `outcome_adaptive_lasso` read the treatment from the
#' protected column and model it (see [fs_methods()]). Methods that cannot
#' keep a protected column decline. With `protect = FALSE` the treatment is
#' left out, and the methods that do not need it choose controls that
#' predict the outcome over the treatment, instruments included.
#'
#' A two-valued treatment planted on predictors of your own is protected
#' with `protect = TRUE`, and one drawn with `confounding` by default.
#'
#' **A confounded treatment.** On a null clone the treatment is unrelated to
#' the covariates, so every adjustment looks right. With `confounding`, from
#' [fs_confounding()] or a list, a two-valued treatment is drawn in place of
#' the clone's. Its probability follows a logistic model in the columns of
#' the pattern, solved so that the expected share treated and the expected
#' difference between the arms in every column are those of the pattern. The
#' outcome is
#' \deqn{y_i = \alpha + \delta t_i + x_i^\top \beta + \sigma e_i,}
#' with \eqn{\alpha}, \eqn{\beta} and \eqn{\sigma} from the pattern and
#' \eqn{\delta} the `effect`, here in the units of the pattern's outcome. The
#' truth's support is the columns with a coefficient. `truth$causal` adds the
#' probabilities as `propensity`, and `crude_bias`, the bias expected without
#' adjustment. This is a plasmode simulation (Franklin et al., 2014).
#'
#'   * Only the share treated and the differences between the arms are
#'     matched. The distribution of each covariate and the relations between
#'     covariates are those of `x`. A null clone loses those relations, so
#'     adjusting is easier there than in the real table. A method that fails
#'     on the clone is in doubt, and one that succeeds is not proven on the
#'     real data.
#'   * A null clone codes the levels of a factor. Its levels take the
#'     pattern's numbers in order. A factor with another number of levels, or
#'     one masked with the action `alias`, whose codes are in random order, is
#'     declined.
#'   * A pattern the rows cannot carry is declined, and so is a clone's
#'     treatment with the role `design`, which was randomised.
#'   * A factor level is common enough with a share `min_level` of the rows
#'     and 3 expected rows in each arm. A warning names a rarer one. The
#'     rows are those of `x`. A null clone draws the levels about equally
#'     often, and [fs_confounding()] checks the real table.
#'
#' @param x A numeric matrix or data frame of predictors (a data frame is
#'   expanded as in [fs_implant()]), or an `fs_clone_data` from
#'   [fs_from_clone()], which also supplies the treatment, the groups and
#'   the complete-case set. `NULL` with `regime`.
#' @param treatment The treatment, one value per row of `x`, or the name of
#'   a column of the data frame `x`, which is then left out of the predictors.
#'   Taken from `x` when `x` is an `fs_clone_data`.
#' @param effect Planted effect in outcome standard deviations: one value
#'   for one outcome, or two for two outcomes planted jointly. Names, when
#'   given, name the outcomes.
#' @param shape Dose-response shape, one per outcome or one for both:
#'   `"rise"`, `"plateau"`, `"optimum"` or `"none"`. A two-valued treatment
#'   takes `"rise"` or `"none"`.
#' @param groups Optional grouping of the rows, or the name of a column of
#'   the data frame `x`, which is then left out of the predictors. Taken from
#'   `x` when `x` is an `fs_clone_data`.
#' @param r2_group Share of the outcome variance between groups, in \[0, 1).
#'   Above zero it needs `groups`.
#' @param rho Correlation of the two outcomes' residuals. Zero for one
#'   outcome.
#' @param seed Integer seed. The caller's random-number state is put back.
#'   Use a seed other than the one `x` or `treatment` was drawn under:
#'   under the same seed the outcome's noise can be a copy of a predictor. A
#'   draw whose noise repeats a column of `x`, or a numeric treatment, is
#'   refused.
#' @param regime An `fs_regime`, or the name of a preset of [fs_regimes()],
#'   to draw every node of. The other arguments except `n` and `seed` are
#'   then left at their defaults.
#' @param n Number of rows to draw from `regime`.
#' @param protect Whether the selection problem carries the treatment as a
#'   protected column. The default is `TRUE` with `regime` and `FALSE`
#'   otherwise. A treatment given in `treatment` must then take two values,
#'   and its column, `treatment`, is 1 at the higher level and 0 at the
#'   lower. With `confounding` the default is `TRUE`.
#' @param confounding An `fs_confounding` from [fs_confounding()], or a list
#'   of its elements, to draw a confounded treatment. `treatment` is then
#'   optional and gives only the two values and the name, `effect` is one
#'   number, and `groups`, `shape`, `r2_group` and `rho` must not be given.
#' @param min_level With `confounding`, the smallest share of the rows a
#'   factor level needs to pass without a warning.
#'
#' @returns An object of class `fs_sim` whose problem holds the first
#'   outcome, and whose truth carries `causal` as described in Details.
#'   `as.data.frame()` gives the rows as one table (see
#'   [as.data.frame.fs_sim()]).
#'
#' @references
#' Franklin, J. M., Schneeweiss, S., Polinski, J. M., & Rassen, J. A. (2014).
#' Plasmode simulation for the evaluation of pharmacoepidemiologic methods in
#' complex healthcare databases. *Computational Statistics & Data Analysis*,
#' 72, 219--226. \doi{10.1016/j.csda.2013.10.018}
#'
#' @seealso [fs_effect()] estimates the planted effect, and
#'   [fs_effect_ademp()] summarises the estimates over replicates.
#'   [fs_confounding()] reads a confounding pattern from a table.
#'
#' @examples
#' set.seed(100L)
#' x <- matrix(stats::rnorm(400L), ncol = 2L)
#' dose <- rep(c(0, 40, 80, 120), each = 50L)
#' sim <- fs_plant(x, dose, effect = c(yield = 0.5, protein = 0.3),
#'   shape = c("optimum", "rise"), rho = -0.4, seed = 1L)
#' sim$truth$causal$contrast
#'
#' @export
fs_plant <- function(
  x = NULL,
  treatment = NULL,
  effect = 0,
  shape = c("rise", "plateau", "optimum", "none"),
  groups = NULL,
  r2_group = 0,
  rho = 0,
  seed,
  regime = NULL,
  n = NULL,
  protect = TRUE,
  confounding = NULL,
  min_level = 0.05
) {
  if (missing(seed) || !is.numeric(seed) || length(seed) != 1L ||
      is.na(seed)) {
    stop(call. = FALSE, "fs_plant(): `seed` must be one whole number.")
  }
  if (!is.logical(protect) || length(protect) != 1L || is.na(protect)) {
    stop(call. = FALSE, "fs_plant(): `protect` must be TRUE or FALSE.")
  }
  if (!is.null(confounding)) {
    if (!is.null(regime) || !is.null(n) || !missing(shape) ||
        !missing(r2_group) || !missing(rho)) {
      stop(call. = FALSE, "fs_plant(): `confounding` takes only `x`, ",
        "`treatment`, `effect`, `min_level`, `protect` and `seed`.")
    }
    return(.fs_plant_confounded(x, treatment, effect, groups, seed,
      confounding, min_level, protect))
  }
  if (!missing(min_level)) {
    stop(call. = FALSE, "fs_plant(): `min_level` belongs to `confounding`.")
  }
  if (!is.null(regime)) {
    if (!is.null(x) || !is.null(treatment) || !is.null(groups) ||
        !missing(effect) || !missing(shape) || !missing(r2_group) ||
        !missing(rho)) {
      stop(call. = FALSE, "fs_plant(): a generated regime takes only ",
        "`regime`, `n`, `protect` and `seed`.")
    }
    if (is.character(regime)) {
      regime <- fs_regime(regime)
    }
    if (!inherits(regime, "fs_regime")) {
      stop(call. = FALSE, "fs_plant(): `regime` must be an fs_regime or the ",
        "name of a preset.")
    }
    if (!.fs_is_count(n, 2L)) {
      stop(call. = FALSE, "fs_plant(): `n` must be a whole number of at ",
        "least 2.")
    }
    return(.fs_plant_regime(regime, as.integer(n), seed, protect))
  }
  if (!is.null(n)) {
    stop(call. = FALSE, "fs_plant(): `n` belongs to a generated regime.")
  }
  # A treatment planted on given predictors is protected only when asked for
  protect <- !missing(protect) && protect
  src <- .fs_plant_source(x, treatment, groups)
  x <- src$x
  treatment <- src$treatment
  groups <- src$groups
  n <- nrow(x)
  if (is.null(treatment)) {
    stop(call. = FALSE, "fs_plant(): `treatment` must have one non-missing ",
      "value per row of `x`.")
  }
  shape <- if (missing(shape)) "rise" else shape
  plan <- .fs_plant_plan(treatment, effect, shape, r2_group, rho,
    has_groups = !is.null(groups))
  if (protect && plan$dose) {
    stop(call. = FALSE, "fs_plant(): `protect = TRUE` keeps a two-valued ",
      "treatment, and this one takes ", length(plan$levels), " values.")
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
    .check_fs_plant_noise(e, x, treatment)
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
    complete = src$complete
  )
  if (!is.null(src$sources)) {
    truth$sources <- src$sources
  }
  problem <- fs_problem(y = y[, 1L], x = x, groups = groups,
    block = src$block, protect = if (protect) cbind(treatment = plan$u))
  sim <- .new_fs_sim(problem, truth)
  sim$table <- src[c("covariates", "names")]
  sim
}


#' Read the predictors, treatment and groups that fs_plant() is given
#'
#' `covariates` keeps the predictors as columns of a table, factors whole,
#' and is NULL for a matrix; `names` holds the treatment's and the groups'
#' own names.
#' @noRd
#' @keywords internal
.fs_plant_source <- function(x, treatment, groups) {
  own <- c(treatment = "treatment", groups = "groups")
  clone <- inherits(x, "fs_clone_data")
  if (clone) {
    if (!is.null(treatment) || !is.null(groups)) {
      stop(call. = FALSE, "fs_plant(): `treatment` and `groups` are taken ",
        "from the fs_clone_data and must not be given.")
    }
    cd <- x
    x <- cd$x
    tab <- list(roles = cd[c("treatment", "groups")], block = cd$block,
      sources = cd$sources)
    covariates <- cd$covariates
    own[names(cd$names)] <- cd$names
  } else {
    cd <- NULL
    tab <- .fs_table_x(x, list(treatment = treatment, groups = groups), NULL,
      "fs_plant()")
    covariates <- NULL
    if (is.data.frame(x)) {
      given <- list(treatment = treatment, groups = groups)
      named <- vapply(given, function(v) is.character(v) && length(v) == 1L,
        logical(1L))
      own[named] <- unlist(given[named])
      covariates <- .fs_as_factors(x[setdiff(names(x), own[named])])
    }
    x <- tab$x
  }
  treatment <- tab$roles$treatment
  groups <- tab$roles$groups

  # Checks ---------------------------------------------------------------------
  if (!is.matrix(x) || !is.numeric(x) || anyNA(x)) {
    stop(call. = FALSE, "fs_plant(): `x` must be a numeric matrix or data ",
      "frame without missing values, or an fs_clone_data.")
  }
  n <- nrow(x)
  if (!is.null(treatment) && (length(treatment) != n || anyNA(treatment))) {
    stop(call. = FALSE, "fs_plant(): `treatment` must have one non-missing ",
      "value per row of `x`.")
  }
  if (!is.null(groups) && (length(groups) != n || anyNA(groups))) {
    stop(call. = FALSE, "fs_plant(): `groups` must have one non-missing ",
      "value per row of `x`.")
  }
  if (is.null(colnames(x))) {
    colnames(x) <- paste0("x", seq_len(ncol(x)))
  }
  list(x = x, treatment = treatment, groups = groups, block = tab$block,
    sources = tab$sources, complete = cd$complete, covariates = covariates,
    names = own, role = cd$role, shuffled = cd$shuffled, clone = clone)
}


#' The dose-response shapes, on the dose rescaled to the unit interval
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
.fs_plant_plan <- function(treatment, effect, shape, r2_group, rho,
                           has_groups) {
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
  if (r2_group > 0 && !has_groups) {
    invalid(paste0("`r2_group` above zero needs `groups`. Give `groups`, ",
      "one value per row of `x`, or set `r2_group = 0`."))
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


#' Refuse noise that repeats a predictor or a numeric treatment
#'
#' A generator started at the seed the data were drawn under returns the
#' same normal values. Fewer than 10 rows are not checked: a correlation of
#' 0.999 can arise there by chance.
#' @noRd
#' @keywords internal
.check_fs_plant_noise <- function(e, x, treatment) {
  if (nrow(x) < 10L) {
    return(invisible(TRUE))
  }
  if (is.numeric(treatment)) {
    x <- cbind(x, "the treatment" = treatment)
  }
  # A constant column has no correlation and cannot repeat the noise.
  r <- suppressWarnings(stats::cor(x, e))
  same <- which(rowSums(abs(r) > 0.999, na.rm = TRUE) > 0)
  if (length(same)) {
    stop(call. = FALSE, "fs_plant(): the noise drawn under `seed` repeats ",
      paste(colnames(x)[same], collapse = ", "), ", which was drawn under ",
      "the same seed. Give another `seed`.")
  }
  invisible(TRUE)
}


#' Draw every node of a regime; keep rows in a selection band if it has one
#' @noRd
#' @keywords internal
.fs_plant_regime <- function(r, n, seed, protect = TRUE) {
  nodes <- r$nodes
  B <- r$B
  noise_sd <- sqrt(r$resid)
  sel <- r$select
  draw <- function(m) {
    z <- matrix(stats::rnorm(m * length(nodes)), nrow = m,
      dimnames = list(NULL, nodes))
    for (v in nodes) {
      pa <- which(B[, v] != 0)
      z[, v] <- noise_sd[[v]] * z[, v]
      if (length(pa)) {
        z[, v] <- z[, v] + drop(z[, pa, drop = FALSE] %*% B[pa, v])
      }
    }
    z
  }
  data <- .fb_sel_with_seed(seed, {
    if (is.null(sel)) {
      draw(n)
    } else {
      # Every node has variance 1, so the share of rows in the band is known.
      p_keep <- stats::pnorm(sel$value + sel$width) -
        stats::pnorm(sel$value - sel$width)
      kept <- NULL
      while (is.null(kept) || nrow(kept) < n) {
        z <- draw(ceiling(1.2 * (n - NROW(kept)) / p_keep) + 100L)
        z <- z[abs(z[, sel$node] - sel$value) < sel$width, , drop = FALSE]
        kept <- rbind(kept, z)
      }
      kept[seq_len(n), , drop = FALSE]
    }
  })

  cand <- r$roles$node
  y <- unname(data[, r$outcome])
  beta <- unname(B[cand, r$outcome])
  pa_y <- which(B[, r$outcome] != 0)
  eta <- if (length(pa_y)) {
    drop(data[, pa_y, drop = FALSE] %*% B[pa_y, r$outcome])
  } else {
    rep(0, n)
  }
  truth <- .new_fs_truth(
    support = which(beta != 0),
    beta = beta,
    intercept = 0,
    variance = list(residual = r$resid[[r$outcome]]),
    spec = c(
      list(mode = "regime", regime = r$name %||% "graph", coef = r$coef),
      if (length(r$latent)) list(latent = r$latent),
      list(n = n, seed = seed)
    ),
    eta = unname(eta)
  )
  truth$causal <- list(
    treatment = unname(data[, r$treatment]),
    levels = character(0L),
    dose = FALSE,
    continuous = TRUE,
    contrast = data.frame(outcome = r$outcome, level = "slope",
      truth = r$effect, stringsAsFactors = FALSE),
    shape = NULL,
    rho = 0,
    y = matrix(y, ncol = 1L, dimnames = list(NULL, r$outcome)),
    complete = NULL,
    regime = r,
    roles = r$roles,
    estimand = r$estimand,
    valid = if (r$identified) r$sets[[1L]] else NULL,
    always = sel$node
  )
  x <- data[, cand, drop = FALSE]
  kept <- if (protect) data[, r$treatment, drop = FALSE]
  .new_fs_sim(fs_problem(y = y, x = x, protect = kept), truth)
}
