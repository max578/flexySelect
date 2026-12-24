# fs_waveb_interactions.R -- hierarchical interaction models (glinternet,
# hierNet) and iterative sure independence screening (SIS).
#
# Lim, M. and Hastie, T. (2013), Learning interactions via hierarchical
#   group-lasso regularization, arXiv:1308.2719 (the reference printed in
#   the help of glinternet 1.0.13; citation("glinternet") prints the
#   package only: Lim M, Hastie T, doi:10.32614/CRAN.package.glinternet).
# Bien, J., Taylor, J. and Tibshirani, R. (2013), A lasso for hierarchical
#   interactions, Ann. Statist. 41(3), 1111-1141 (the reference printed in
#   the help of hierNet 1.10.1; citation("hierNet") prints the package
#   only: Bien J, Tibshirani R, doi:10.32614/CRAN.package.hierNet).
# Saldana, D. F. and Feng, Y. (2018), SIS: an R package for sure
#   independence screening in ultrahigh-dimensional statistical models,
#   J. Stat. Softw. 83(2), 1-25, doi:10.18637/jss.v083.i02 (from
#   citation("SIS")).
# Fan, J. and Lv, J. (2008), Sure independence screening for ultrahigh
#   dimensional feature space, JRSS B 70, 849-911 (listed in the help of
#   SIS 1.5, not printed by citation()).
#
# Interactions. fs_select() keeps column-level output only, so for
# glinternet and hierNet the pairs are not returned. A column is selected
# when it appears in a selected main effect or in any selected interaction
# (a pure quadratic term counts as an interaction of the column with itself).
# Scores are the absolute main-effect coefficient plus the summed absolute
# coefficients of the interactions the column is in. Estimates are the
# main-effect coefficients only, per unit of the column, in the model whose
# interactions are products of centred columns: the slope of the column at
# the mean of its partners, which is how a planted pair enters. hierNet
# fits that model. glinternet reports the model of the raw products, whose
# main effect is the slope where the partners are zero, and is converted.

#' Group-lasso interactions (glinternet), cross-validated lambda
#'
#' All columns are continuous, so `numLevels` is 1 for every column (the
#' help of glinternet: "Set to 1 for continuous variables"). The lambda is
#' the one glinternet.cv picks: `lambdaHat` (rule "min") or `lambdaHat1Std`
#' (rule "1se"). The 1se rule is the default because the interaction
#' search is liberal at the minimum. Families: gaussian and binomial.
#' @noRd
#' @keywords internal
.fs_method_glinternet <- function() {
  fs_method(
    id = "glinternet",
    name = "Group-lasso interactions (glinternet)",
    run = .fs_run_glinternet,
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "ranking",
    backend = "glinternet",
    tuning = list(rule = "1se", nFolds = 5L),
    carries = character(0L)
  )
}


#' Run glinternet.cv and read the active set at the chosen lambda
#' @noRd
#' @keywords internal
.fs_run_glinternet <- function(problem, tuning) {
  rule <- .fs_wbi_rule(tuning$rule)
  n_folds <- .fs_wbi_folds(tuning$nFolds, "nFolds", length(problem$y))
  p <- ncol(problem$x)
  utils::capture.output(fit <- glinternet::glinternet.cv(problem$x,
    problem$y, numLevels = rep(1L, p), nFolds = n_folds,
    family = problem$family))
  eff <- stats::coef(fit,
    lambdaType = if (rule == "min") "lambdaHat" else "lambdaHat1Std")
  # All columns are continuous: the continuous index is the column index.
  # The main-effect coefficients already carry the main parts of the
  # selected interaction groups (glinternet's own unstandardised read-out).
  # An empty fit returns NULL for every part; as.integer() and as.numeric()
  # turn those into empty vectors.
  pairs <- eff$interactions$contcont
  if (is.null(pairs)) {
    pairs <- matrix(0L, 0L, 2L)
  }
  pair_coef <- as.numeric(unlist(eff$interactionsCoef$contcont))
  main_idx <- as.integer(eff$mainEffects$cont)

  # b x_j x_k = b (x_j - m_j)(x_k - m_k) + b m_k x_j + b m_j x_k + constant ---
  main <- numeric(p)
  main[main_idx] <- as.numeric(unlist(eff$mainEffectsCoef$cont))
  centre <- colMeans(problem$x)
  for (r in seq_len(nrow(pairs))) {
    j <- pairs[r, 1L]
    k <- pairs[r, 2L]
    main[j] <- main[j] + pair_coef[[r]] * centre[[k]]
    main[k] <- main[k] + pair_coef[[r]] * centre[[j]]
  }
  main_idx <- union(main_idx, as.vector(pairs))
  .fs_wbi_collect(p, main_idx = main_idx, main_coef = main[main_idx],
    pairs = pairs, pair_coef = pair_coef)
}


#' Lasso for hierarchical interactions (hierNet), cross-validated lambda
#'
#' hierNet.path then hierNet.cv. Weak hierarchy and no pure quadratic terms
#' are the defaults: strong hierarchy (ADMM) took about 7 s at n = 200 and
#' p = 20 against about 0.5 s for the weak form. The lambda is `lamhat`
#' (rule "min") or `lamhat.1se` (rule "1se"), read from the path fitted on
#' the full data. Families: gaussian, and binomial through
#' hierNet.logistic.path, which hierNet.cv documents as accepted.
#' @noRd
#' @keywords internal
.fs_method_hiernet <- function() {
  fs_method(
    id = "hiernet",
    name = "Lasso for hierarchical interactions (hierNet)",
    # hierNet scales by the standard deviation, 0 for a constant column
    run = .fs_on_varying(.fs_run_hiernet),
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "ranking",
    backend = "hierNet",
    tuning = list(rule = "1se", nfolds = 5L, strong = FALSE,
      diagonal = FALSE),
    carries = character(0L)
  )
}


#' Run hierNet.path and hierNet.cv, read the path column at the chosen lambda
#' @noRd
#' @keywords internal
.fs_run_hiernet <- function(problem, tuning) {
  rule <- .fs_wbi_rule(tuning$rule)
  n_folds <- .fs_wbi_folds(tuning$nfolds, "nfolds", length(problem$y))
  for (nm in c("strong", "diagonal")) {
    v <- tuning[[nm]]
    if (!is.logical(v) || length(v) != 1L || is.na(v)) {
      stop(call. = FALSE, "`", nm, "` must be TRUE or FALSE.")
    }
  }
  x <- problem$x
  y <- problem$y
  p <- ncol(x)
  .fs_need_columns(p, "hiernet")
  path_fun <- if (problem$family == "binomial") {
    hierNet::hierNet.logistic.path
  } else {
    hierNet::hierNet.path
  }
  utils::capture.output({
    path <- path_fun(x, y, diagonal = tuning$diagonal, strong = tuning$strong)
    cv <- hierNet::hierNet.cv(path, x, y, nfolds = n_folds)
  })
  lam <- if (rule == "min") cv$lamhat else cv$lamhat.1se
  i <- match(lam, path$lamlist)
  # The path is fitted on standardised columns (stand.main = TRUE), so the
  # coefficients are divided by the column standard deviations to put them
  # on the raw scale. The model is 0.5 * sum_jk th_jk z_j z_k, so the pair
  # (j, k) carries (th_jk + th_kj) / 2 and a pure quadratic th_jj / 2.
  sx <- path$sx
  main <- (path$bp[, i] - path$bn[, i]) / sx
  th <- path$th[, , i]
  idx <- which(upper.tri(th, diag = TRUE) & (th + t(th) != 0), arr.ind = TRUE)
  pair_coef <- ifelse(idx[, 1L] == idx[, 2L], th[idx] / 2,
    (th[idx] + t(th)[idx]) / 2) / (sx[idx[, 1L]] * sx[idx[, 2L]])
  .fs_wbi_collect(p,
    main_idx = which(main != 0), main_coef = main[main != 0],
    pairs = unname(idx), pair_coef = pair_coef)
}


#' Iterative sure independence screening, SCAD penalty, BIC tuning
#'
#' `SIS::SIS()` with `iter = TRUE`. SIS calls `set.seed(seed)` on every
#' call, and `set.seed(NULL)` re-seeds the generator from the system, so
#' the runner draws a seed from R's stream, passes it, and puts the
#' caller's stream back after the call. Sample splitting
#' (used by `varISIS = "aggr"` and "cons", and seen in the vanilla path
#' when no variable survives) and cross-validation (`tune = "cv"`) draw
#' random numbers; the seed makes them reproducible. `parallel = FALSE`
#' keeps the run in this process. Families: gaussian, binomial, poisson.
#' Scores are the absolute final coefficients (zero for dropped columns).
#' @noRd
#' @keywords internal
.fs_method_sis <- function() {
  fs_method(
    id = "sis",
    name = "Iterative sure independence screening",
    # SIS stops on a constant column
    run = .fs_on_varying(.fs_on_unit_scale(.fs_run_sis)),
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "SIS",
    tuning = list(penalty = "SCAD", tune = "bic", iter = TRUE,
      varISIS = "vanilla"),
    carries = character(0L)
  )
}


#' Run SIS and read the final indices (`ix`) and coefficients (`coef.est`)
#' @noRd
#' @keywords internal
.fs_run_sis <- function(problem, tuning) {
  penalty <- tuning$penalty
  if (!is.character(penalty) || length(penalty) != 1L ||
      !penalty %in% c("SCAD", "MCP", "lasso")) {
    stop(call. = FALSE, "`penalty` must be \"SCAD\", \"MCP\" or \"lasso\".")
  }
  tune <- tuning$tune
  if (!is.character(tune) || length(tune) != 1L ||
      !tune %in% c("bic", "ebic", "aic", "cv")) {
    stop(call. = FALSE,
      "`tune` must be \"bic\", \"ebic\", \"aic\" or \"cv\".")
  }
  iter <- tuning$iter
  if (!is.logical(iter) || length(iter) != 1L || is.na(iter)) {
    stop(call. = FALSE, "`iter` must be TRUE or FALSE.")
  }
  var_isis <- tuning$varISIS
  if (!is.character(var_isis) || length(var_isis) != 1L ||
      !var_isis %in% c("vanilla", "aggr", "cons")) {
    stop(call. = FALSE,
      "`varISIS` must be \"vanilla\", \"aggr\" or \"cons\".")
  }
  seed <- sample.int(.Machine$integer.max, 1L)
  # SIS resets the generator with set.seed(); the caller's stream is put
  # back afterwards.
  .fb_sel_with_seed(seed, utils::capture.output(fit <- SIS::SIS(problem$x,
    problem$y, family = problem$family, penalty = penalty, tune = tune,
    iter = iter, varISIS = var_isis, parallel = FALSE, seed = seed)))
  # coef.est is the intercept then one coefficient per index in ix, in the
  # order of ix, on the raw scale of the columns.
  ix <- as.integer(fit$ix)
  est <- numeric(ncol(problem$x))
  est[ix] <- unname(fit$coef.est)[-1L]
  list(selected = ix, scores = abs(est), score_type = "ranking",
    estimates = est)
}


#' Column-level selection, scores and estimates from main effects and pairs
#'
#' `pairs` is a two-column matrix of column indices (a pair with equal
#' indices is a quadratic term), `pair_coef` one coefficient per row.
#' @noRd
#' @keywords internal
.fs_wbi_collect <- function(p, main_idx, main_coef, pairs, pair_coef) {
  est <- numeric(p)
  scores <- numeric(p)
  est[main_idx] <- main_coef
  scores[main_idx] <- abs(main_coef)
  for (r in seq_len(nrow(pairs))) {
    cols <- unique(pairs[r, ])
    scores[cols] <- scores[cols] + abs(pair_coef[[r]])
  }
  list(selected = sort(unique(c(main_idx, as.vector(pairs)))),
    scores = scores, score_type = "ranking", estimates = est)
}


#' Check the CV rule: "min" or "1se"
#' @noRd
#' @keywords internal
.fs_wbi_rule <- function(rule) {
  if (!is.character(rule) || length(rule) != 1L || !rule %in% c("min", "1se")) {
    stop(call. = FALSE, "`rule` must be \"min\" or \"1se\".")
  }
  rule
}


#' Check a fold count: a whole number from 2 to the sample size
#' @noRd
#' @keywords internal
.fs_wbi_folds <- function(k, arg, n) {
  if (!is.numeric(k) || length(k) != 1L || is.na(k) || k != round(k) ||
      k < 2 || k > n) {
    stop(call. = FALSE, "`", arg,
      "` must be a whole number from 2 to the number of rows.")
  }
  as.integer(k)
}
