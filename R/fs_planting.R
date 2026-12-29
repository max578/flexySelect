#' Planting a truth: which function?
#'
#' @description
#' A selector is tested by simulating data with a known true model and
#' scoring which predictors it keeps.
#'
#' * **A standard benchmark.** [fs_design()] simulates predictors and
#'   outcome from `n`, `p`, the correlation of the predictors, the number of
#'   true predictors and their share of variance.
#' * **Which selector to trust on your own data.** [fs_implant()] keeps your
#'   predictors (a matrix or a data frame) and simulates a new outcome with
#'   the mean and variance of your outcome `y`, the prevalence of a binary
#'   `y`, or about the mean of a count. Give `n_true` and `r2`, or
#'   name the coefficients in `beta`.
#' * **Which controls to keep for a treatment effect.** [fs_plant()] plants
#'   a treatment effect in your data, and with [fs_confounding()] the
#'   confounding of a real table as well. With a causal graph from
#'   [fs_regime()], it simulates every variable from the graph.
#'   `fs_score(by = "role")` then reports how often a selector keeps each
#'   role: confounder, instrument, mediator or collider.
#' * **A simulation study over several settings.** [fs_grid()] crosses
#'   argument values of any of these functions. [fs_study()] sets the
#'   replicates and the seed. [fs_run()] runs the study and reports Monte
#'   Carlo standard errors.
#'
#' Each function returns an `fs_sim`. Print it to see the true predictors,
#' use [summary.fs_sim()] to compare the requested and realised variance
#' shares, and pass it with a selection to [fs_score()].
#'
#' @examples
#' # A standard benchmark
#' fs_design(n = 200L, p = 50L, predictors = "ar1", rho = 0.5, n_true = 5L,
#'   r2 = 0.4, seed = 1L)
#'
#' # Stated effects planted in a table with a factor
#' tab <- data.frame(a = stats::rnorm(100L), b = stats::rnorm(100L),
#'   site = factor(rep(c("A", "B", "C", "D"), 25L)))
#' sim <- fs_implant(tab, beta = c(a = 0.5, siteC = -0.4), seed = 2L)
#' sim
#' summary(sim)
#'
#' @name fs_planting
NULL
