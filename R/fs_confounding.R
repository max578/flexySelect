# fs_confounding.R -- the confounding pattern of a real table, and its
# planting on other rows: the numbers read from the table, the treatment
# model that meets them on a given matrix, and the check of rare levels.


#' Read the confounding pattern of a table
#'
#' @description
#' Summarises how a two-valued treatment and an outcome depend on the
#' covariates of a table. Given to [fs_plant()] as `confounding`, the summary
#' plants the same pattern on a null clone of the table, with a treatment
#' effect you choose.
#'
#' @details
#' The covariate columns are expanded as in [fs_implant()]: a factor becomes
#' one indicator for each level after the first. The pattern holds, for each
#' column, the difference in means between the arms and the coefficient of the
#' column in the least-squares fit of the outcome on the treatment and all
#' columns. The fitted treatment coefficient is not part of it, since
#' [fs_plant()] plants an effect of your choice.
#'
#' The higher value of the treatment, or the last level of a factor, is the
#' treated arm. Rows with a missing value in any column used are left out,
#' and a message counts them. A warning names a factor level with under 5% of
#' the rows used or under 3 rows in an arm.
#'
#' **A pattern written by hand.** [fs_plant()] also takes a plain list with
#' any of the elements `treated`, `difference`, `coef`, `intercept` and
#' `sigma`, as described under Value. `difference` and `coef` are named by the
#' columns of `x`. A column named in one of them only has the value 0 in the
#' other. The defaults are 0.5 treated, an intercept of 0 and a `sigma` of 1.
#'
#' @param data A data frame, one row per unit.
#' @param treatment Name of the treatment column, which must take two values.
#' @param outcome Name of the numeric outcome column.
#' @param covariates Names of the covariate columns. `NULL` takes every
#'   column other than `treatment` and `outcome`.
#'
#' @returns A list of class `fs_confounding`:
#'   \describe{
#'     \item{treated}{Share of the rows in the treated arm.}
#'     \item{difference}{Named by column: the mean in the treated arm less
#'       the mean in the other.}
#'     \item{coef}{Named by column: the coefficients of the outcome model.}
#'     \item{intercept}{Intercept of the outcome model.}
#'     \item{sigma}{Residual standard deviation of the outcome model.}
#'     \item{n}{Rows used.}
#'     \item{outcome}{Name of the outcome column.}
#'     \item{factors}{The levels of each factor covariate.}
#'   }
#'
#' @seealso [fs_plant()] plants the pattern, and [fs_from_clone()] reads the
#'   null clone to plant it on.
#'
#' @examples
#' set.seed(1L)
#' d <- data.frame(age = stats::rnorm(200L, 50, 10),
#'   smoker = factor(sample(c("no", "yes"), 200L, replace = TRUE)))
#' d$treated <- stats::rbinom(200L, 1L, stats::plogis((d$age - 50) / 10))
#' d$weight <- 70 + 0.2 * d$age + 2 * d$treated + stats::rnorm(200L)
#' pattern <- fs_confounding(d, "treated", "weight")
#' pattern
#'
#' # The same pattern on other rows, with a planted effect of 1
#' x <- data.frame(age = stats::rnorm(300L, 50, 10),
#'   smoker = factor(sample(c("no", "yes"), 300L, replace = TRUE)))
#' sim <- fs_plant(x, effect = 1, confounding = pattern, seed = 2L)
#' sim
#' fs_effect(sim, adjust = "none")[c("truth", "estimate")]
#' fs_effect(sim, adjust = "all")[c("truth", "estimate")]
#' @export
fs_confounding <- function(data, treatment, outcome, covariates = NULL) {
  covariates <- .check_fs_confounding_names(data, treatment, outcome,
    covariates)
  used <- as.data.frame(data)[c(treatment, outcome, covariates)]
  keep <- stats::complete.cases(used)
  if (any(!keep)) {
    message("fs_confounding(): ", sum(!keep), " of ", length(keep),
      " rows have a missing value and are left out.")
  }
  used <- used[keep, , drop = FALSE]
  y <- used[[outcome]]
  arm <- .fs_two_arms(used[[treatment]], "fs_confounding()")
  covs <- .fs_as_factors(used[covariates])
  x <- .fs_table_x(covs, list(), NULL, "fs_confounding()")$x
  twice <- unique(colnames(x)[duplicated(colnames(x))])
  if (length(twice)) {
    stop(call. = FALSE, "fs_confounding(): two covariates give a column ",
      paste0("`", twice, "`", collapse = ", "), ", since a factor's columns ",
      "are named by the factor and the level. Rename one of them.")
  }
  if (!all(is.finite(x)) || !all(is.finite(y))) {
    stop(call. = FALSE, "fs_confounding(): the outcome and the covariates ",
      "must hold finite numbers.")
  }
  .fs_warn_rare_levels(covs, arm$t, 0.05, "fs_confounding()")

  # The outcome model --------------------------------------------------------
  design <- cbind(1, arm$t, x)
  fit <- stats::lm.fit(design, y)
  if (fit$rank < ncol(design)) {
    out <- c("(Intercept)", treatment, colnames(x))[
      fit$qr$pivot[-seq_len(fit$rank)]]
    stop(call. = FALSE, "fs_confounding(): ",
      paste0("`", out, "`", collapse = ", "), " can be written as a sum of ",
      "the other columns. Leave out one of the columns involved.")
  }
  if (fit$df.residual < 1L) {
    stop(call. = FALSE, "fs_confounding(): ", length(y), " rows are too few ",
      "for the ", ncol(design), " coefficients of the outcome model.")
  }
  b <- unname(fit$coefficients)
  treated <- arm$t == 1
  structure(list(
    treated = mean(treated),
    difference = colMeans(x[treated, , drop = FALSE]) -
      colMeans(x[!treated, , drop = FALSE]),
    coef = stats::setNames(b[-(1:2)], colnames(x)),
    intercept = b[[1L]],
    sigma = sqrt(sum(fit$residuals^2) / fit$df.residual),
    n = length(y),
    outcome = outcome,
    factors = lapply(covs[!vapply(covs, is.numeric, logical(1L))],
      function(v) levels(droplevels(as.factor(v))))
  ), class = "fs_confounding")
}


#' @export
print.fs_confounding <- function(x, ...) {
  cat("<fs_confounding> ", .fs_count(length(x$difference), "column"), ", ",
    format(100 * x$treated, digits = 3L), "% treated",
    if (!is.null(x$n)) paste0(", ", x$n, " rows"), "\n", sep = "")
  print(data.frame(difference = x$difference, coef = x$coef,
    row.names = names(x$difference)), digits = 3L)
  cat("Expected bias without adjustment: ",
    format(sum(x$difference * x$coef), digits = 3L), "\n", sep = "")
  invisible(x)
}


#' The elements of a confounding pattern written by hand
#' @noRd
#' @keywords internal
.fs_pattern_elements <- c("treated", "difference", "coef", "intercept",
  "sigma")


# Internal helpers: reading ----------------------------------------------------

#' Check the arguments of fs_confounding(); return the covariate names
#' @noRd
#' @keywords internal
.check_fs_confounding_names <- function(data, treatment, outcome,
                                        covariates) {
  if (!is.data.frame(data)) {
    stop(call. = FALSE, "fs_confounding(): `data` must be a data frame.")
  }
  one_name <- function(v) is.character(v) && length(v) == 1L && !is.na(v)
  if (!one_name(treatment) || !one_name(outcome) || treatment == outcome) {
    stop(call. = FALSE, "fs_confounding(): `treatment` and `outcome` must be ",
      "the names of two different columns.")
  }
  if (is.null(covariates)) {
    covariates <- setdiff(names(data), c(treatment, outcome))
  }
  if (!is.character(covariates) || !length(covariates) || anyNA(covariates) ||
      anyDuplicated(covariates)) {
    stop(call. = FALSE, "fs_confounding(): `covariates` must be one or more ",
      "different column names.")
  }
  absent <- setdiff(c(treatment, outcome, covariates), names(data))
  if (length(absent)) {
    stop(call. = FALSE, "fs_confounding(): `data` has no column ",
      paste0("`", absent, "`", collapse = ", "), ".")
  }
  if (any(c(treatment, outcome) %in% covariates)) {
    stop(call. = FALSE, "fs_confounding(): the treatment and the outcome ",
      "cannot be covariates.")
  }
  if (!is.numeric(data[[outcome]])) {
    stop(call. = FALSE, "fs_confounding(): the outcome `", outcome,
      "` must be numeric.")
  }
  covariates
}


#' The two levels of a treatment, and its 0/1 coding with the higher as 1
#' @noRd
#' @keywords internal
.fs_two_arms <- function(treatment, who) {
  values <- sort(unique(treatment))
  if (length(values) != 2L) {
    stop(.fb_refusal_condition(
      "causal_treatment_levels_unsupported",
      paste0(who, ": the treatment takes ", length(values), " distinct ",
        "value(s), and a confounding pattern needs exactly two.")
    ))
  }
  levels <- as.character(values)
  list(levels = levels, values = values,
    t = as.numeric(as.character(treatment) == levels[2L]))
}


#' Turn character and logical columns into factors and drop unused levels
#' @noRd
#' @keywords internal
.fs_as_factors <- function(tab) {
  for (nm in names(tab)) {
    v <- tab[[nm]]
    if (is.logical(v)) {
      v <- factor(v, levels = c(FALSE, TRUE))
    }
    if (is.factor(v) || is.character(v)) {
      tab[[nm]] <- droplevels(as.factor(v))
    }
  }
  tab
}


#' Read a confounding pattern, from fs_confounding() or a list, and check it
#' @noRd
#' @keywords internal
.fs_confounding_pattern <- function(pattern) {
  bad <- function(...) {
    stop(call. = FALSE, "fs_plant(): `confounding` ", ...)
  }
  if (!is.list(pattern) || is.data.frame(pattern)) {
    bad("must come from fs_confounding() or be a list of its elements.")
  }
  if (!inherits(pattern, "fs_confounding")) {
    extra <- setdiff(names(pattern), .fs_pattern_elements)
    if (is.null(names(pattern)) || length(extra)) {
      bad("takes the named elements ",
        paste(.fs_pattern_elements, collapse = ", "), ".")
    }
  }
  number <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  by_column <- function(nm) {
    v <- pattern[[nm]]
    if (is.null(v)) {
      return(numeric(0L))
    }
    if (!is.numeric(v) || any(!is.finite(v)) || is.null(names(v)) ||
        anyNA(names(v)) || any(!nzchar(names(v))) || anyDuplicated(names(v))) {
      bad("needs `", nm, "` as finite numbers named by the columns of `x`.")
    }
    v
  }
  difference <- by_column("difference")
  coef <- by_column("coef")
  cols <- union(names(difference), names(coef))
  if (!length(cols)) {
    bad("names no column. Give `difference`, `coef` or both.")
  }
  fill <- function(v) {
    out <- stats::setNames(numeric(length(cols)), cols)
    out[names(v)] <- v
    out
  }
  treated <- pattern[["treated"]] %||% 0.5
  intercept <- pattern[["intercept"]] %||% 0
  sigma <- pattern[["sigma"]] %||% 1
  if (!number(treated) || treated <= 0 || treated >= 1) {
    bad("needs `treated` as one number between 0 and 1.")
  }
  if (!number(intercept)) {
    bad("needs `intercept` as one finite number.")
  }
  if (!number(sigma) || sigma <= 0) {
    bad("needs `sigma` as one positive number.")
  }
  list(treated = treated, difference = fill(difference), coef = fill(coef),
    intercept = intercept, sigma = sigma, outcome = pattern[["outcome"]],
    factors = pattern[["factors"]])
}


# Internal helpers: planting ---------------------------------------------------

#' Name the columns of a pattern as the clone names them
#'
#' A null clone replaces the level names of a factor by codes, numbered in
#' the order of the levels unless the factor is among `shuffled`.
#' @noRd
#' @keywords internal
.fs_confounding_recode <- function(pattern, covariates, shuffled) {
  unreachable <- function(...) {
    stop(.fb_refusal_condition("causal_confounding_unreachable",
      paste0("fs_plant(): the rows of `x` cannot carry this pattern: ", ...)))
  }
  cols <- names(pattern$difference)
  new <- cols
  for (v in names(pattern$factors)) {
    from <- pattern$factors[[v]]
    to <- levels(covariates[[v]])
    if (is.null(to) || identical(to, from)) {
      next
    }
    if (v %in% shuffled) {
      unreachable("the levels of `", v, "` were coded in random order, so ",
        "they cannot be told apart. Mask it with the action \"noise\", the ",
        "default of a null clone.")
    }
    if (length(to) != length(from)) {
      unreachable("`", v, "` has ", length(from), " levels in the pattern ",
        "and ", length(to), " in the clone. Drop unused levels before ",
        "masking, and read the pattern from the same rows.")
    }
    at <- match(paste0(v, from[-1L]), cols)
    here <- !is.na(at)
    new[at[here]] <- paste0(v, to[-1L])[here]
  }
  names(pattern$difference) <- names(pattern$coef) <- new
  pattern
}


#' Probabilities of treatment under which the arms differ as a pattern states
#'
#' The probabilities follow a logistic model in the columns of `x`. Its
#' coefficients make the expected share treated `share` and the expected
#' total of every column in the treated arm the one that gives `difference`,
#' the score equations of a logistic likelihood, which is concave.
#' @noRd
#' @keywords internal
.fs_confounding_solve <- function(x, difference, share) {
  unreachable <- function(...) {
    stop(.fb_refusal_condition("causal_confounding_unreachable",
      paste0("fs_plant(): the rows of `x` cannot carry this pattern: ", ...)))
  }
  n <- nrow(x)
  centre <- colMeans(x)
  spread <- sqrt(colMeans(sweep(x, 2L, centre)^2))
  flat <- spread <= 1e-12 * pmax(1, abs(centre))
  if (any(flat)) {
    unreachable(paste0("`", colnames(x)[flat], "`", collapse = ", "),
      " takes one value.")
  }
  z <- cbind(1, sweep(sweep(x, 2L, centre), 2L, spread, "/"))
  q <- qr(z)
  if (q$rank < ncol(z)) {
    unreachable(paste0("`", c("(Intercept)", colnames(x))[
      q$pivot[-seq_len(q$rank)]], "`", collapse = ", "),
      " can be written as a sum of the other columns named.")
  }

  # Each column alone ----------------------------------------------------------
  goal <- (1 - share) * difference / spread
  size <- n * share
  whole <- floor(size)
  top_mean <- function(v) {
    v <- sort(v, decreasing = TRUE)
    (sum(v[seq_len(whole)]) + (size - whole) * v[min(whole + 1L, n)]) / size
  }
  for (j in seq_along(goal)) {
    v <- z[, j + 1L]
    most <- c(-top_mean(-v), top_mean(v))
    if (goal[[j]] <= most[1L] || goal[[j]] >= most[2L]) {
      lim <- signif(most * spread[[j]] / (1 - share), 3L)
      unreachable("the difference of ", signif(difference[[j]], 3L), " in `",
        colnames(x)[j], "` is outside (", lim[1L], ", ", lim[2L],
        "), the range these rows allow with ", signif(100 * share, 3L),
        "% treated.")
    }
  }

  # Newton steps, halved until the likelihood rises ----------------------------
  target <- size * c(1, goal)
  value <- function(g) {
    eta <- drop(z %*% g)
    sum(target * g) - sum(pmax(eta, 0) + log1p(exp(-abs(eta))))
  }
  g <- c(stats::qlogis(share), numeric(length(goal)))
  now <- value(g)
  for (iter in seq_len(100L)) {
    p <- stats::plogis(drop(z %*% g))
    score <- target - drop(crossprod(z, p))
    if (max(abs(score)) <= 1e-11 * n) {
      break
    }
    root <- tryCatch(chol(crossprod(z, p * (1 - p) * z)),
      error = function(e) NULL)
    if (is.null(root)) {
      break
    }
    step <- backsolve(root, forwardsolve(t(root), score))
    size_step <- 1
    repeat {
      new <- value(g + size_step * step)
      if (new >= now - 1e-12 * abs(now) || size_step < 1e-6) {
        break
      }
      size_step <- size_step / 2
    }
    g <- g + size_step * step
    now <- new
  }
  p <- stats::plogis(drop(z %*% g))
  miss <- drop(crossprod(z, p)) / size - c(1, goal)
  if (!all(is.finite(miss)) || max(abs(miss)) > 1e-8) {
    worst <- which.max(abs(miss[-1L]))
    unreachable("each difference can be met alone, but not all together. ",
      "The largest miss is in `", colnames(x)[worst], "`.")
  }
  p
}


#' Warn about factor levels too rare for an adjusted comparison of the arms
#'
#' A level is common enough with a share `min_level` of the rows and three
#' expected rows in each arm. `p` holds the probabilities of treatment, or the
#' treatment itself.
#' @noRd
#' @keywords internal
.fs_warn_rare_levels <- function(covariates, p, min_level, who) {
  n <- length(p)
  arm_rows <- 3
  short <- character(0L)
  for (nm in names(covariates)) {
    v <- covariates[[nm]]
    if (is.numeric(v)) {
      next
    }
    v <- as.factor(v)
    for (l in levels(v)) {
      on <- which(v == l)
      expected <- min(sum(p[on]), sum(1 - p[on]))
      if (length(on) >= min_level * n - 1e-9 && expected >= arm_rows) {
        next
      }
      needed <- max(min_level * n, arm_rows * length(on) / expected)
      short <- c(short, paste0("`", nm, "` level \"", l, "\" has ",
        .fs_count(length(on), "row"), if (is.finite(needed)) {
          paste0(" and needs ", ceiling(needed - 1e-9))
        } else {
          ", none of them in one arm"
        }))
    }
  }
  if (length(short)) {
    warning(call. = FALSE, who, ": rare factor levels: ",
      paste(short, collapse = "; "), ". Such a level can be missing from one ",
      "arm. Consider merging it with another level.")
  }
  invisible(short)
}


#' Draw a confounded treatment and its outcome on given predictors
#' @noRd
#' @keywords internal
.fs_plant_confounded <- function(x, treatment, effect, groups, seed,
                                 confounding, min_level, protect) {
  pattern <- .fs_confounding_pattern(confounding)
  if (!is.numeric(min_level) || length(min_level) != 1L ||
      is.na(min_level) || min_level < 0 || min_level >= 1) {
    stop(call. = FALSE, "fs_plant(): `min_level` must be one number in ",
      "[0, 1).")
  }
  if (!is.numeric(effect) || length(effect) != 1L || !is.finite(effect)) {
    stop(.fb_refusal_condition("causal_effect_grid_invalid",
      "fs_plant(): with `confounding`, `effect` must be one finite number."))
  }
  src <- .fs_plant_source(x, treatment, groups)
  x <- src$x
  if (!all(is.finite(x))) {
    stop(call. = FALSE, "fs_plant(): `x` must hold finite numbers.")
  }
  if (!is.null(src$groups)) {
    stop(call. = FALSE, "fs_plant(): `confounding` draws the treatment row ",
      "by row and takes no `groups`.")
  }
  if (identical(src$role, "design")) {
    stop(.fb_refusal_condition("causal_treatment_randomised",
      paste0("fs_plant(): the treatment `", src$names[["treatment"]], "` is ",
        "part of the design of the trial, so it is not confounded and is ",
        "not redrawn. Plant on it without `confounding`.")))
  }
  arm <- if (is.null(src$treatment)) {
    list(levels = c("0", "1"), values = c(0, 1))
  } else {
    .fs_two_arms(src$treatment, "fs_plant()")
  }
  if (src$clone) {
    pattern <- .fs_confounding_recode(pattern, src$covariates, src$shuffled)
  }
  cols <- names(pattern$difference)
  absent <- setdiff(cols, colnames(x))
  if (length(absent)) {
    stop(.fb_refusal_condition("causal_confounding_unreachable",
      paste0("fs_plant(): the rows of `x` cannot carry this pattern: `x` ",
        "has no column ", paste0("`", absent, "`", collapse = ", "),
        ". Its columns are ", paste0("`", colnames(x), "`",
          collapse = ", "), ".")))
  }
  prob <- .fs_confounding_solve(x[, cols, drop = FALSE], pattern$difference,
    pattern$treated)
  .fs_warn_rare_levels(src$covariates, prob, min_level, "fs_plant()")

  # The treatment and the outcome ----------------------------------------------
  n <- nrow(x)
  beta <- stats::setNames(numeric(ncol(x)), colnames(x))
  beta[cols] <- pattern$coef
  drawn <- .fb_sel_with_seed(seed, {
    e <- matrix(stats::rnorm(n), ncol = 1L)
    .check_fs_plant_noise(e, x, NULL)
    list(e = e[, 1L], t = as.numeric(stats::runif(n) < prob))
  })
  t <- drawn$t
  if (length(unique(t)) < 2L) {
    stop(call. = FALSE, "fs_plant(): all ", n, " rows were drawn into one ",
      "arm under this `seed`. Give another `seed` or more rows.")
  }
  covariate_part <- drop(x %*% beta)
  eta <- unname(pattern$intercept + effect * t + covariate_part)
  outcome <- names(effect) %||% pattern$outcome %||% "y"
  y <- matrix(eta + pattern$sigma * drawn$e, ncol = 1L,
    dimnames = list(NULL, outcome))

  # The truth ------------------------------------------------------------------
  truth <- .new_fs_truth(
    support = unname(which(beta != 0)),
    beta = unname(beta),
    intercept = pattern$intercept,
    variance = list(fixed = stats::var(covariate_part),
      residual = pattern$sigma^2),
    spec = list(mode = "causal", effect = unname(effect), shape = "rise",
      r2_group = 0, rho = 0, seed = seed,
      confounding = pattern[.fs_pattern_elements]),
    eta = eta
  )
  truth$causal <- list(
    treatment = arm$values[t + 1],
    levels = arm$levels,
    dose = FALSE,
    contrast = data.frame(outcome = outcome, level = arm$levels[2L],
      truth = unname(effect), stringsAsFactors = FALSE),
    shape = stats::setNames("rise", outcome),
    rho = 0,
    y = y,
    complete = src$complete,
    propensity = prob,
    crude_bias = sum(pattern$difference * pattern$coef)
  )
  if (!is.null(src$sources)) {
    truth$sources <- src$sources
  }
  problem <- fs_problem(y = y[, 1L], x = x, block = src$block,
    protect = if (protect) cbind(treatment = t))
  sim <- .new_fs_sim(problem, truth)
  sim$table <- src[c("covariates", "names")]
  sim
}
