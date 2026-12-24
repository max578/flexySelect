# fs_wavee_errorcontrol.R -- selection with a stated error rate: stability
# selection with the per-family error rate (PFER) bound of stabs, stability
# selection calibrated by sharp, and model-X knockoffs with a false
# discovery rate (FDR) target.
#
# References are taken from citation() and the backends' help pages.
# stabs 0.7.1, from citation("stabs") and ?stabsel:
#   Hofner, B., Boccuto, L. and Goeker, M. (2015), BMC Bioinformatics 16:144,
#   doi:10.1186/s12859-015-0575-3.
#   Meinshausen, N. and Buehlmann, P. (2010), Journal of the Royal
#   Statistical Society B 72, 417-473 (stability selection).
#   Shah, R.D. and Samworth, R.J. (2013), Journal of the Royal Statistical
#   Society B 75, 55-80 (the error bound used with complementary pairs).
# sharp 1.4.8, from citation("sharp") and ?VariableSelection:
#   Bodinier, B., Rodrigues, S., Karimi, M., Filippi, S., Chiquet, J. and
#   Chadeau-Hyam, M. (2025), Journal of Statistical Software 112(5), 1-27,
#   doi:10.18637/jss.v112.i05.
#   Bodinier, B., Filippi, S., Nost, T.H., Chiquet, J. and Chadeau-Hyam, M.
#   (2023), Journal of the Royal Statistical Society C, qlad058,
#   doi:10.1093/jrsssc/qlad058 (calibration; from ?VariableSelection).
# knockoff 0.3.6, from citation("knockoff") and ?knockoff.filter:
#   Patterson, E. and Sesia, M. (2022), knockoff: The Knockoff Filter for
#   Controlled Variable Selection, R package, doi:10.32614/CRAN.package.knockoff.
#   Candes, E., Fan, Y., Janson, L. and Lv, J., Panning for Gold:
#   Model-free Knockoffs for High-dimensional Controlled Variable Selection,
#   arXiv:1610.02351 (2016) (model-X knockoffs; from ?knockoff.filter).
#   Barber, R.F. and Candes, E.J. (2015), Annals of Statistics 43(5),
#   2055-2085 (knockoff and knockoff+; from ?knockoff.filter).
#
# Signatures read from the installed packages:
#   stabs 0.7.1: stabsel(x, y, fitfun = lars.lasso, args.fitfun = list(),
#     cutoff, q, PFER, folds = subsample(rep(1, nrow(x)), B = B),
#     B = ifelse(sampling.type == "MB", 100, 50),
#     assumption = c("unimodal", "r-concave", "none"),
#     sampling.type = c("SS", "MB"), papply = mclapply,
#     mc.preschedule = FALSE, verbose = TRUE, FWER, eval = TRUE, ...);
#     glmnet.lasso(x, y, q, type = c("conservative", "anticonservative"), ...).
#     stabs has no seed argument: the subsamples come from R's stream, and
#     mc.cores = 1L keeps the work in this process so the seed reaches them.
#   sharp 1.4.8: VariableSelection(xdata, ydata, Lambda, pi_list, K, tau,
#     seed, n_cat, family, implementation, resampling, cpss, PFER_method,
#     PFER_thr, FDP_thr, ...); SelectedVariables(stability, argmax_id);
#     ArgmaxId(stability). sharp sets its own seed, so one is drawn here
#     from R's stream and passed.
#   knockoff 0.3.6: knockoff.filter(X, y, knockoffs = create.second_order,
#     statistic = stat.glmnet_coefdiff, fdr = 0.1, offset = 1);
#     stat.glmnet_coefdiff(X, X_k, y, family = "gaussian", cores = 2, ...).
#
# Families. All three methods fit penalised regression through glmnet.
# stabs forwards `...` to glmnet::glmnet() (family is passed in
# args.fitfun) and sharp's help lists "gaussian" and "binomial" among the
# glmnet families, so sharp declares those two. The knockoff statistic's
# help states gaussian, poisson and binomial responses.

#' Stability selection with the stabs error bound
#'
#' The lasso path is fitted on complementary-pair subsamples (glmnet, through
#' stabs::glmnet.lasso). The cutoff and the PFER target fix the number of
#' variables q taken per subsample, as the help of stabsel() describes. The
#' stabs bound holds for the "conservative" glmnet.lasso, which takes at most
#' q variables per fit. Scores are the maximum selection proportion along the
#' path (stabs `max`), a ranking and not a calibrated probability.
#' @noRd
#' @keywords internal
.fs_method_stability_stabs <- function() {
  fs_method(
    id = "stability_stabs",
    name = "Stability selection (stabs, PFER bound)",
    run = .fs_run_stability_stabs,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = c("stabs", "glmnet"),
    # cutoff 0.75 sits in the 0.6 to 0.9 range the help recommends; PFER = 1
    # tolerates one false selection on average; B = 50 is the default number
    # of complementary pairs for sampling.type = "SS"
    tuning = list(PFER = 1, cutoff = 0.75, B = 50L),
    controls = "PFER"
  )
}


#' @noRd
#' @keywords internal
.fs_run_stability_stabs <- function(problem, tuning) {
  PFER <- tuning$PFER
  if (!is.numeric(PFER) || length(PFER) != 1L || is.na(PFER) ||
      !is.finite(PFER) || PFER <= 0) {
    stop(call. = FALSE, "`PFER` must be a single positive number.")
  }
  cutoff <- tuning$cutoff
  # stabsel(): "cutoff between 0.5 and 1" under the default unimodal bound
  if (!is.numeric(cutoff) || length(cutoff) != 1L || is.na(cutoff) ||
      cutoff < 0.5 || cutoff >= 1) {
    stop(call. = FALSE,
      "`cutoff` must be a single number from 0.5 up to, but not including, 1.")
  }
  B <- tuning$B
  if (!is.numeric(B) || length(B) != 1L || is.na(B) || B != round(B) ||
      B < 1) {
    stop(call. = FALSE, "`B` must be a single whole number of at least 1.")
  }

  # The number of columns per subsample follows from PFER, cutoff and p. With
  # few columns, or a strict PFER, no such number exists and stabs stops.
  p <- ncol(problem$x)
  tryCatch(
    stabs::stabsel_parameters(p = p, cutoff = cutoff, PFER = PFER,
      B = as.integer(B)),
    error = function(e) {
      stop(.fb_refusal_condition(
        "selection_method_columns_too_few",
        paste0("fs_select(): method `stability_stabs` finds no number of ",
          "columns to take per subsample that gives `PFER` = ", PFER,
          " at `cutoff` = ", cutoff, " with ", p, " column",
          if (p == 1L) "" else "s", ".")
      ))
    }
  )

  fit <- stabs::stabsel(problem$x, problem$y,
    fitfun = stabs::glmnet.lasso,
    args.fitfun = list(family = problem$family),
    cutoff = cutoff, PFER = PFER, B = as.integer(B),
    verbose = FALSE, mc.cores = 1L)

  list(selected = as.integer(unname(fit$selected)),
    scores = as.numeric(unname(fit$max)), score_type = "ranking")
}


#' Stability selection calibrated by sharp, with a PFER constraint
#'
#' sharp calibrates the lasso penalty and the selection-proportion threshold
#' jointly by the stability score, restricted to parameter pairs whose upper
#' bound on the PFER is at most `PFER` (argument `PFER_thr`, bound of
#' Meinshausen and Buehlmann (2010), `PFER_method = "MB"`, the default).
#' Selected columns are those sharp's SelectedVariables() returns at the
#' calibrated pair. Scores are the selection proportions at the calibrated
#' penalty, a ranking.
#' @noRd
#' @keywords internal
.fs_method_stability_sharp <- function() {
  fs_method(
    id = "stability_sharp",
    name = "Calibrated stability selection (sharp)",
    run = .fs_run_stability_sharp,
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "ranking",
    backend = c("sharp", "glmnet"),
    # K = 100 is the sharp default; tau = 0.5 the default subsample share
    tuning = list(PFER = 1, K = 100L, tau = 0.5),
    controls = "PFER"
  )
}


#' @noRd
#' @keywords internal
.fs_run_stability_sharp <- function(problem, tuning) {
  PFER <- tuning$PFER
  if (!is.numeric(PFER) || length(PFER) != 1L || is.na(PFER) ||
      !is.finite(PFER) || PFER <= 0) {
    stop(call. = FALSE, "`PFER` must be a single positive number.")
  }
  K <- tuning$K
  if (!is.numeric(K) || length(K) != 1L || is.na(K) || K != round(K) ||
      K < 2) {
    stop(call. = FALSE, "`K` must be a single whole number of at least 2.")
  }
  tau <- tuning$tau
  if (!is.numeric(tau) || length(tau) != 1L || is.na(tau) || tau <= 0 ||
      tau >= 1) {
    stop(call. = FALSE, "`tau` must be a single number between 0 and 1.")
  }

  .fs_need_columns(ncol(problem$x), "stability_sharp")
  # sharp calls set.seed() itself, so the seed is drawn from R's stream
  seed <- sample.int(.Machine$integer.max, 1L)
  fit <- sharp::VariableSelection(xdata = problem$x, ydata = problem$y,
    family = problem$family, K = as.integer(K), tau = tau, seed = seed,
    PFER_thr = PFER, verbose = FALSE)

  chosen <- sharp::SelectedVariables(fit)
  at <- sharp::ArgmaxId(fit)[1L, 1L]
  list(selected = which(as.vector(chosen) == 1),
    scores = as.numeric(fit$selprop[at, ]), score_type = "ranking")
}


#' Model-X knockoffs with the knockoff+ threshold
#'
#' Second-order approximate Gaussian knockoffs (knockoff::create.second_order,
#' the default of knockoff.filter) and the statistic
#' knockoff::stat.glmnet_coefdiff, W_j = |Z_j| - |Z~_j| from a
#' cross-validated glmnet fit on the columns and their knockoffs. The
#' threshold uses `offset = 1` (knockoff+), which the help states controls
#' the false discovery rate at `fdr`. Scores are the W statistics, larger
#' meaning more likely true, a ranking. There are no estimates: W is a
#' difference of absolute coefficients, not an effect.
#'
#' With n <= p, create.second_order() shrinks the singular sample covariance
#' with corpcor, which must then be installed.
#' @noRd
#' @keywords internal
.fs_method_knockoff <- function() {
  fs_method(
    id = "knockoff",
    name = "Model-X knockoffs (knockoff+)",
    # a knockoff of a constant column is undefined
    run = .fs_on_varying(.fs_run_knockoff),
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = c("knockoff", "glmnet"),
    # fdr = 0.1 and offset = 1 are the knockoff.filter defaults; knockoff+
    # needs at least 1 / fdr positive statistics to select anything
    tuning = list(fdr = 0.1, offset = 1L),
    controls = "FDR"
  )
}


#' @noRd
#' @keywords internal
.fs_run_knockoff <- function(problem, tuning) {
  fdr <- tuning$fdr
  if (!is.numeric(fdr) || length(fdr) != 1L || is.na(fdr) || fdr <= 0 ||
      fdr >= 1) {
    stop(call. = FALSE, "`fdr` must be a single number between 0 and 1.")
  }
  offset <- tuning$offset
  if (!is.numeric(offset) || length(offset) != 1L || is.na(offset) ||
      !offset %in% c(0, 1)) {
    stop(call. = FALSE, "`offset` must be 0 or 1.")
  }
  n <- nrow(problem$x)
  p <- ncol(problem$x)
  if (n <= p && !requireNamespace("corpcor", quietly = TRUE)) {
    stop(call. = FALSE, "knockoffs with n <= p need the package corpcor ",
      "to shrink the covariance estimate, and it is not installed.")
  }

  # The statistic wants a two-level factor for a binomial response
  y <- if (problem$family == "binomial") factor(problem$y) else problem$y
  family <- problem$family
  # cores = 1L keeps the statistic's cross-validation in this process, so
  # the folds come from R's stream
  statistic <- function(X, X_k, y) {
    knockoff::stat.glmnet_coefdiff(X, X_k, y, family = family, cores = 1L)
  }
  fit <- knockoff::knockoff.filter(problem$x, y, statistic = statistic,
    fdr = fdr, offset = as.integer(offset))

  list(selected = as.integer(unname(fit$selected)),
    scores = as.numeric(fit$statistic), score_type = "ranking")
}
