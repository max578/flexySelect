# fs_effect.R -- the planted effect estimated under a chosen adjustment, and
# its performance over replicates: bias, empirical SE, MSE, coverage and
# rejection, each with its Monte Carlo SE (Morris, White and Crowther 2019,
# Table 6).


#' Estimate a planted treatment effect
#'
#' @description
#' Fits each outcome of each simulation from [fs_plant()] on the treatment,
#' the covariates an adjustment names and, when the problem has groups, a
#' random intercept, and returns the estimated contrast of every treatment
#' level against the lowest beside its planted value.
#'
#' @details
#' The treatment enters as a factor, so every level has its own contrast
#' whatever the planted shape. The continuous treatment of a generated
#' regime (see [fs_regime()]) enters as a number, and its one estimate is
#' the slope, at level `"slope"`, against the regime's estimand. The
#' reference fit is [stats::lm()], or
#' `lme4::lmer()` (REML) with a random intercept for the groups. Intervals
#' are \eqn{t} intervals for `lm()` and Wald intervals for `lmer()`. The
#' global test of no treatment effect is the Wald test on all contrasts
#' together: an \eqn{F} test for `lm()`, \eqn{\chi^2} for `lmer()`.
#'
#' `adjust` chooses the covariates: `"none"`, `"all"` the columns of `x`,
#' `"selected"` those in `selections`, one element per simulation, as
#' column indices, names, a logical vector over the columns or the result of
#' [fs_select()], or, for a generated regime, `"valid"`, the first of the
#' regime's minimal adjustment sets (`sets` of [fs_regime()]). A regime whose
#' estimand has no valid set is declined under `"valid"`. A node on which a
#' regime's sample is selected is adjusted for under every choice.
#' A method that declined has selected no columns, and its `selected` alone
#' cannot be told from an empty selection. Give the result itself, and a
#' declined one is refused.
#' `rows = "complete"` fits on the clone's complete cases only, for the
#' sensitivity analysis of imputed covariates.
#'
#' An estimate is returned only when every contrast is estimable beside the
#' covariates and residual degrees of freedom remain. Covariates that
#' determine the treatment, or as many coefficients as rows (a numeric
#' treatment with one value per row, or more covariates than rows), stop the
#' call.
#'
#' With two outcomes, the correlation of their fitted residuals in each
#' simulation is returned in the columns `resid_outcomes` (the two names),
#' `resid_cor` and `rho` (the planted value), repeated on every row of the
#' simulation, and once per simulation in the attribute `"resid_cor"`.
#'
#' @param sims An `fs_sim` from [fs_plant()], or a list of them.
#' @param adjust `"none"`, `"all"`, `"selected"` or `"valid"`.
#' @param selections With `adjust = "selected"`, a list with one element per
#'   simulation: the selected columns, or the `fs_result` of [fs_select()].
#' @param rows `"all"`, or `"complete"` for the complete cases recorded by
#'   [fs_from_clone()].
#' @param level Confidence level of the intervals.
#'
#' @returns A data frame with one row per simulation, outcome and treatment
#'   level other than the lowest: `sim`, `outcome`, `level`, `truth`,
#'   `estimate`, `se`, `lower`, `upper`, `p_global`, `n`, `adjust`, `rows`
#'   and `estimator`, and with two outcomes `resid_outcomes`, `resid_cor`
#'   and `rho`.
#'
#' @references
#' Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#' studies to evaluate statistical methods. *Statistics in Medicine*,
#' 38(11), 2074--2102. \doi{10.1002/sim.8086}
#'
#' @examples
#' set.seed(100L)
#' x <- matrix(stats::rnorm(400L), ncol = 2L)
#' trt <- rep(c("a", "b"), 100L)
#' sims <- lapply(1:20, function(s) fs_plant(x, trt, effect = 0.3, seed = s))
#' est <- fs_effect(sims, adjust = "all")
#' fs_effect_ademp(est)
#'
#' @export
fs_effect <- function(
  sims,
  adjust = c("none", "all", "selected", "valid"),
  selections = NULL,
  rows = c("all", "complete"),
  level = 0.95
) {
  adjust <- match.arg(adjust)
  rows <- match.arg(rows)
  if (inherits(sims, "fs_sim")) {
    sims <- list(sims)
  }
  if (!is.list(sims) || !length(sims) ||
      !all(vapply(sims, function(s) {
        inherits(s, "fs_sim") && !is.null(s$truth$causal)
      }, logical(1L)))) {
    stop(call. = FALSE, "fs_effect(): `sims` must be an fs_sim from ",
      "fs_plant(), or a list of them.")
  }
  if (inherits(selections, "fs_result")) {
    selections <- list(selections)
  }
  if (adjust == "selected" &&
      (!is.list(selections) || length(selections) != length(sims))) {
    stop(call. = FALSE, "fs_effect(): `adjust = \"selected\"` needs ",
      "`selections`, a list with one element per simulation.")
  }
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) {
    stop(call. = FALSE, "fs_effect(): `level` must be one number in (0, 1).")
  }

  fits <- lapply(seq_along(sims), function(i) {
    .fs_effect_one(sims[[i]], i, adjust, selections[[i]], rows, level)
  })
  out <- do.call(rbind, lapply(fits, `[[`, "est"))
  rownames(out) <- NULL
  rc <- do.call(rbind, lapply(fits, `[[`, "resid_cor"))
  if (!is.null(rc)) {
    rownames(rc) <- NULL
    attr(out, "resid_cor") <- rc
  }
  out
}


#' Fit every outcome of one simulation
#' @noRd
#' @keywords internal
.fs_effect_one <- function(sim, i, adjust, selected, rows, level) {
  causal <- sim$truth$causal
  x <- sim$problem$x
  keep <- rep(TRUE, nrow(x))
  if (rows == "complete") {
    if (is.null(causal$complete)) {
      stop(call. = FALSE, "fs_effect(): `rows = \"complete\"` needs a ",
        "simulation planted on an fs_clone_data.")
    }
    keep <- causal$complete
  }
  continuous <- isTRUE(causal$continuous)
  if (adjust == "valid") {
    r <- causal$regime
    if (is.null(r)) {
      stop(call. = FALSE, "fs_effect(): `adjust = \"valid\"` needs a ",
        "simulation drawn from a regime.")
    }
    if (!r$identified) {
      stop(.fb_refusal_condition("causal_effect_not_identified",
        paste0("fs_effect(): the ", r$estimand, " effect in regime `",
          r$name %||% "graph", "` has no valid adjustment set.")))
    }
  }
  cols <- switch(adjust,
    none = character(0L),
    all = colnames(x),
    selected = .fs_effect_columns(selected, colnames(x), i),
    valid = causal$valid
  )
  cols <- union(causal$always, cols)
  d <- data.frame(x[keep, cols, drop = FALSE], check.names = FALSE)
  names(d) <- make.names(names(d), unique = TRUE)
  d$.trt <- if (continuous) {
    as.numeric(causal$treatment[keep])
  } else {
    factor(as.character(causal$treatment[keep]), levels = causal$levels)
  }
  levs <- if (continuous) "slope" else causal$levels[-1L]
  groups <- sim$problem$groups
  rhs <- paste(c(".trt", names(d)[seq_along(cols)]), collapse = " + ")
  if (!is.null(groups)) {
    if (!requireNamespace("lme4", quietly = TRUE)) {
      stop(call. = FALSE, "fs_effect(): a problem with groups is fitted ",
        "with 'lme4', which is not installed.")
    }
    d$.grp <- droplevels(groups[keep])
    rhs <- paste(rhs, "+ (1 | .grp)")
  }
  .check_fs_effect_design(d[c(".trt", names(d)[seq_along(cols)])],
    length(levs), i)

  est <- list()
  resid <- list()
  for (o in colnames(causal$y)) {
    d$.y <- causal$y[keep, o]
    f <- stats::as.formula(paste(".y ~", rhs))
    if (is.null(groups)) {
      fit <- stats::lm(f, data = d)
      b <- stats::coef(fit)
      v <- stats::vcov(fit)
      df <- fit$df.residual
    } else {
      fit <- lme4::lmer(f, data = d, REML = TRUE)
      b <- lme4::fixef(fit)
      v <- as.matrix(stats::vcov(fit))
      df <- Inf
    }
    terms <- if (continuous) ".trt" else paste0(".trt", levs)
    bt <- b[terms]
    vt <- v[terms, terms, drop = FALSE]
    se <- sqrt(diag(vt))
    q <- if (is.finite(df)) stats::qt((1 + level) / 2, df) else
      stats::qnorm((1 + level) / 2)
    w <- drop(crossprod(bt, solve(vt, bt)))
    m <- length(terms)
    p_global <- if (is.finite(df)) {
      stats::pf(w / m, m, df, lower.tail = FALSE)
    } else {
      stats::pchisq(w, m, lower.tail = FALSE)
    }
    tr <- causal$contrast[causal$contrast$outcome == o, ]
    est[[o]] <- data.frame(
      sim = i, outcome = o, level = levs,
      truth = tr$truth[match(levs, tr$level)],
      estimate = unname(bt), se = unname(se),
      lower = unname(bt - q * se), upper = unname(bt + q * se),
      p_global = p_global, n = sum(keep), adjust = adjust, rows = rows,
      estimator = if (is.null(groups)) "lm" else "lmer",
      stringsAsFactors = FALSE
    )
    resid[[o]] <- stats::residuals(fit)
  }
  est <- do.call(rbind, est)
  rc <- NULL
  if (length(resid) == 2L) {
    rc <- data.frame(sim = i, outcomes = paste(names(resid), collapse = ":"),
      estimate = stats::cor(resid[[1L]], resid[[2L]]), truth = causal$rho,
      stringsAsFactors = FALSE)
    est$resid_outcomes <- rc$outcomes
    est$resid_cor <- rc$estimate
    est$rho <- rc$truth
  }
  list(est = est, resid_cor = rc)
}


#' Check that every treatment contrast is estimable beside the covariates
#'
#' `d` holds the treatment, as `.trt`, and the covariates; `m` is the number
#' of contrasts. lm() and lmer() drop the later of two collinear terms, the
#' covariate, so the fitted coefficients do not show the problem.
#' @noRd
#' @keywords internal
.check_fs_effect_design <- function(d, m, i) {
  mm <- stats::model.matrix(~ ., data = d)
  on_trt <- attr(mm, "assign") == 1L
  rank_all <- qr(mm)$rank
  if (rank_all >= nrow(mm)) {
    stop(call. = FALSE, "fs_effect(): simulation ", i, ": the treatment and ",
      "the covariates take ", rank_all, " coefficients on ", nrow(mm),
      " rows, so no residual degrees of freedom remain. Adjust for fewer ",
      "columns, or plant a treatment with fewer levels.")
  }
  if (rank_all - qr(mm[, !on_trt, drop = FALSE])$rank < m) {
    stop(call. = FALSE, "fs_effect(): simulation ", i, ": a treatment ",
      "contrast is not estimable on the rows used. A treatment level is ",
      "absent from them, or the covariates determine the treatment.")
  }
  invisible(TRUE)
}


#' The selected columns of one simulation, as names
#' @noRd
#' @keywords internal
.fs_effect_columns <- function(selected, names_x, i) {
  if (inherits(selected, "fs_result")) {
    if (!identical(selected$status, "selected")) {
      stop(call. = FALSE, "fs_effect(): simulation ", i, ": method `",
        selected$method, "` made no selection (status \"", selected$status,
        "\"), so there is no adjustment to fit.")
    }
    selected <- selected$selected
  }
  if (is.null(selected) || !length(selected)) {
    return(character(0L))
  }
  if (is.logical(selected)) {
    if (length(selected) != length(names_x) || anyNA(selected)) {
      stop(call. = FALSE, "fs_effect(): a logical selection must have one ",
        "value per column of `x`.")
    }
    return(names_x[selected])
  }
  if (is.numeric(selected)) {
    if (any(!selected %in% seq_along(names_x))) {
      stop(call. = FALSE, "fs_effect(): a selection names a column index ",
        "outside `x`.")
    }
    return(names_x[selected])
  }
  if (!is.character(selected) || any(!selected %in% names_x)) {
    stop(call. = FALSE, "fs_effect(): a selection names a column not in `x`.")
  }
  selected
}


#' Performance of a planted-effect estimator over replicates
#'
#' @description
#' Summarises the estimates of [fs_effect()] for each outcome, treatment
#' level, adjustment, row set and planted value: bias, empirical SE, mean
#' squared error,
#' coverage of the intervals and the rejection rate of the global test, each
#' with its Monte Carlo SE.
#'
#' @details
#' With \eqn{\hat\theta_i} the estimate in replicate \eqn{i} of
#' \eqn{n_{sim}}, \eqn{\theta} the planted value and \eqn{\bar\theta} the
#' mean estimate, the Monte Carlo SEs are those of Morris, White and
#' Crowther (2019, Table 6): for the bias
#' \eqn{\sqrt{\sum(\hat\theta_i - \bar\theta)^2 / (n_{sim}(n_{sim} - 1))}},
#' for the empirical SE \eqn{\widehat{EmpSE} / \sqrt{2(n_{sim} - 1)}}, for
#' the MSE \eqn{\sqrt{\sum[(\hat\theta_i - \theta)^2 - \widehat{MSE}]^2 /
#' (n_{sim}(n_{sim} - 1))}}, and for coverage and rejection
#' \eqn{\sqrt{\hat p(1 - \hat p) / n_{sim}}}. The rejection rate is of the
#' global test at `alpha`, so it is the same on every level of an outcome.
#'
#' The RMSE is \eqn{\sqrt{\widehat{MSE}}}. Table 6 gives no Monte Carlo SE
#' for it, so its SE is the first-order delta-method value
#' \eqn{\widehat{SE}(\widehat{MSE}) / (2\sqrt{\widehat{MSE}})}, reported as
#' `NA` when \eqn{\widehat{MSE}} is less than twice its own Monte Carlo SE,
#' where that approximation fails. The square root of a mean underestimates
#' the true RMSE slightly, by about \eqn{\mathrm{Var}(\widehat{MSE}) /
#' (8\,MSE^{3/2})}. With normal errors and no bias that is a relative
#' \eqn{1/(4 n_{sim})}, 0.125% at 200 replicates.
#'
#' When `effects` holds two outcomes, rows with `level`
#' `"residual correlation"` give the bias and empirical SE of their residual
#' correlation, one row for each adjustment, row set and planted value.
#'
#' @param effects A data frame from [fs_effect()], or several stacked with
#'   `rbind()`.
#' @param alpha Level of the global test for the rejection rate.
#'
#' @returns A data frame with one row per outcome, level, adjustment, row
#'   set and planted value: `outcome`, `level`, `adjust`, `rows`, `n_sim`,
#'   `truth`, `bias`,
#'   `bias_mcse`, `emp_se`, `emp_se_mcse`, `mse`, `mse_mcse`, `rmse`,
#'   `rmse_mcse`, `coverage`,
#'   `coverage_mcse`, `rejection` and `rejection_mcse`.
#'
#' @references
#' Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#' studies to evaluate statistical methods. *Statistics in Medicine*,
#' 38(11), 2074--2102. \doi{10.1002/sim.8086}
#'
#' @inherit fs_effect examples
#' @export
fs_effect_ademp <- function(effects, alpha = 0.05) {
  need <- c("outcome", "level", "adjust", "rows", "truth", "estimate",
    "lower", "upper", "p_global")
  if (!is.data.frame(effects) || !all(need %in% names(effects))) {
    stop(call. = FALSE, "fs_effect_ademp(): `effects` must come from ",
      "fs_effect().")
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !(alpha > 0 && alpha < 1)) {
    stop(call. = FALSE, "fs_effect_ademp(): `alpha` must be in (0, 1).")
  }
  planted <- match(effects$truth, sort(unique(effects$truth), na.last = TRUE))
  cell <- interaction(effects$outcome, effects$level, effects$adjust,
    effects$rows, planted, drop = TRUE, lex.order = TRUE)
  out <- do.call(rbind, lapply(split(effects, cell), function(e) {
    th <- e$estimate
    n <- length(th)
    cover <- mean(e$lower <= e$truth & e$truth <= e$upper)
    reject <- mean(e$p_global < alpha)
    data.frame(
      outcome = e$outcome[1L], level = e$level[1L], adjust = e$adjust[1L],
      rows = e$rows[1L], n_sim = n, truth = e$truth[1L],
      .fs_perf_continuous(th, e$truth[1L]),
      coverage = cover, coverage_mcse = sqrt(cover * (1 - cover) / n),
      rejection = reject, rejection_mcse = sqrt(reject * (1 - reject) / n),
      stringsAsFactors = FALSE
    )
  }))
  out <- rbind(out, .fs_effect_cor_rows(effects))
  rownames(out) <- NULL
  out
}


#' Performance rows of the residual correlation, or NULL
#'
#' The correlation is repeated on every row of a simulation, so each
#' simulation is counted once. Stacked tables can hold one simulation number
#' several times: its first rows for each outcome and level are one
#' simulation, its second rows the next, and simulations planted with
#' different effects are summarised apart. A table cut down to one of the two outcomes
#' has no such row.
#' @noRd
#' @keywords internal
.fs_effect_cor_rows <- function(effects) {
  if (is.null(effects$resid_cor)) {
    return(NULL)
  }
  key <- interaction(effects$resid_outcomes, effects$adjust, effects$rows,
    match(effects$rho, sort(unique(effects$rho))), drop = TRUE,
    lex.order = TRUE)
  do.call(rbind, lapply(split(effects, key), function(e) {
    if (length(unique(e$outcome)) < 2L) {
      return(NULL)
    }
    sim <- e$sim %||% rep(1L, nrow(e))
    copy <- stats::ave(seq_len(nrow(e)), sim, e$outcome, e$level,
      FUN = seq_along)
    one <- split(seq_len(nrow(e)), interaction(sim, copy, drop = TRUE,
      lex.order = TRUE))
    planted <- vapply(one, function(i) {
      i <- i[order(e$outcome[i], e$level[i])]
      paste(match(e$truth[i], unique(e$truth)), collapse = " ")
    }, character(1L))
    cors <- vapply(one, function(i) e$resid_cor[i[1L]], numeric(1L))
    do.call(rbind, lapply(split(unname(cors),
      factor(planted, unique(planted))), function(rc) {
      data.frame(
        outcome = e$resid_outcomes[1L], level = "residual correlation",
        adjust = e$adjust[1L], rows = e$rows[1L],
        n_sim = length(rc), truth = e$rho[1L],
        .fs_perf_continuous(rc, e$rho[1L]),
        coverage = NA_real_, coverage_mcse = NA_real_,
        rejection = NA_real_, rejection_mcse = NA_real_,
        stringsAsFactors = FALSE
      )
    }))
  }))
}


#' Bias, empirical SE and MSE with their Monte Carlo SEs (Morris et al.
#' 2019, Table 6), and the RMSE with a delta-method SE
#' @noRd
#' @keywords internal
.fs_perf_continuous <- function(th, truth) {
  n <- length(th)
  if (n < 2L) {
    stop(call. = FALSE, "fs_effect_ademp(): a cell (outcome, level, ",
      "adjustment, row set and planted value) needs at least two ",
      "replicates for its Monte Carlo SEs.")
  }
  dev2 <- (th - mean(th))^2
  emp_se <- sqrt(sum(dev2) / (n - 1))
  sq_err <- (th - truth)^2
  mse <- mean(sq_err)
  mse_mcse <- sqrt(sum((sq_err - mse)^2) / (n * (n - 1)))
  rmse <- sqrt(mse)
  # First-order delta method; not reported where it is not reliable.
  rmse_mcse <- if (mse > 0 && mse >= 2 * mse_mcse) {
    mse_mcse / (2 * rmse)
  } else {
    NA_real_
  }
  data.frame(
    bias = mean(th) - truth,
    bias_mcse = sqrt(sum(dev2) / (n * (n - 1))),
    emp_se = emp_se,
    emp_se_mcse = emp_se / sqrt(2 * (n - 1)),
    mse = mse,
    mse_mcse = mse_mcse,
    rmse = rmse,
    rmse_mcse = rmse_mcse
  )
}
