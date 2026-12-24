#' flexySelect: select predictors and test selectors against a planted truth
#'
#' Selects predictors from a candidate set with many methods behind one
#' interface, and tests the methods on data where the true predictors are
#' known. Every function whose name starts with `fs_` works on a response and
#' a matrix or data frame of candidates. The functions whose names start with
#' `fb_` select fixed effects of a mixed model fitted with 'flexyBayes'.
#'
#' @section Selecting predictors:
#' [fs_problem()] holds a response and its candidate predictors, and
#' [fs_select()] runs one method on it. [fs_methods()] lists the methods, and
#' [fs_method()] wraps one of your own. [fs_stabilise()] repeats a method on
#' subsamples and [fs_stability()] measures how much its selections agree.
#' [fs_nested()] chooses the number of predictors by an information
#' criterion, and [fs_lift()] carries a Gaussian method to binomial and count
#' responses.
#'
#' @section Data with a known truth:
#' [fs_design()] simulates predictors and a response, [fs_implant()] plants
#' effects into your own data, and [fs_plant()] plants a treatment effect.
#' [fs_score()] compares a selection with the truth, and [fs_benchmark()]
#' runs several methods on the same simulations. [fs_planting] says which
#' generator suits which question.
#'
#' @section Simulation studies:
#' [fs_grid()] crosses settings, [fs_study()] writes the plan of a study and
#' [fs_run()] runs it. [fs_ademp()] summarises the results.
#'
#' @section Choosing controls for a causal effect:
#' [fs_regime()] builds a linear model from a causal graph, [fs_regimes()]
#' lists the published examples, and [fs_adjustment()] gives the bias and
#' the standard error of each set of controls. [fs_effect()] estimates a
#' planted effect given a selection, and [fs_effect_ademp()] summarises its
#' performance.
#'
#' @section Fixed effects of a mixed model:
#' [fb_select()] chooses among candidate fixed effects of a model fitted with
#' 'flexyBayes', which stay beside the fixed effects already in it.
#' [fb_penalty()] states the shrinkage prior on the candidates,
#' [fb_resamples()] the folds they are scored on, and [fb_decision()] the
#' rule that chooses.
#'
#' @section Stability:
#' The package is experimental, and a function, an argument or a default can
#' change between minor versions. `NEWS.md` lists every such change under
#' "Changed behaviour". Methods whose `maturity` in [fs_methods()] is
#' `"experimental"` can also be withdrawn.
#'
#' @section Vignettes:
#' `browseVignettes("flexySelect")` lists worked examples of selecting for a
#' mixed model, of testing selectors on a field trial's design, and of
#' choosing controls for a treatment effect.
#'
#' @keywords internal
"_PACKAGE"
