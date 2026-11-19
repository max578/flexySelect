# fs_criteria.R -- the criteria fs_nested() compares nested refits by: the
# marginal information criteria (AIC, BIC, the extended BIC), the corrected
# conditional AIC of a mixed refit, K-fold cross-validated error at its
# minimum and under the one-standard-error rule, and two experimental rules
# the package proposes (the size chosen most often across folds, and the
# support chosen under the most elastic-net mixing values).
#
# Akaike, H. (1974), IEEE Trans. Automat. Control 19(6), 716-723.
# Schwarz, G. (1978), Ann. Statist. 6(2), 461-464.
# Chen, J. and Chen, Z. (2008), Biometrika 95(3), 759-771 (the extended
#   BIC). The paper is not in the project's literature folder; the formula
#   is checked against the EBIC of SIS::tune.fit() (SIS 1.5 source), and
#   the default gamma = 1 is the documented default of that function.
# Greven, S. and Kneib, T. (2010), Biometrika 97(4), 773-789, through
#   cAIC4::cAIC(); references as printed in the cAIC4 1.1 manual.
# Moldovan, M. and Taylor, J. (2022), Elastic Net (Model Selection), Wiley
#   StatsRef, doi:10.1002/9781118445112.stat08369, section 2.2 (the grid of
#   mixing values the alpha_agreement rule votes over).

#' The criteria fs_nested() offers, with their maturity
#'
#' `kind` says how a criterion is computed: `"ic"` from one refit on all
#' rows, `"cv"` from refits on the training rows of K folds, `"rule"` from
#' the BIC of refits (on folds or per mixing value).
#' @noRd
#' @keywords internal
.fs_criteria <- function() {
  data.frame(
    criterion = c("aic", "bic", "ebic", "caic", "cv_min", "cv_1se",
      "size_stability", "alpha_agreement"),
    maturity = c(rep("established", 6L), rep("experimental", 2L)),
    kind = c("ic", "ic", "ic", "ic", "cv", "cv", "rule", "rule"),
    stringsAsFactors = FALSE
  )
}


#' An information criterion of one refit
#'
#' `-2 log L + penalty`, with `log L` the maximised log-likelihood of the
#' refit and `df` its number of estimated parameters as logLik() reports
#' them. BIC uses the number of rows as its sample size. The extended BIC
#' adds `2 * gamma * log(choose(p, k))`, with `k` the number of candidate
#' columns in the refit and `p` the number of candidate columns of the
#' problem. `caic` is cAIC4::cAIC() of a mixed refit; a refit without random
#' effects has no conditional part, and its `caic` is its AIC.
#' @noRd
#' @keywords internal
.fs_ic_value <- function(fit, criterion, n, p, k, gamma) {
  if (identical(criterion, "caic") && inherits(fit, "merMod")) {
    return(cAIC4::cAIC(fit)$caic)
  }
  ll <- stats::logLik(fit)
  minus2 <- -2 * as.numeric(ll)
  df <- attr(ll, "df")
  switch(criterion,
    aic = ,
    caic = minus2 + 2 * df,
    bic = minus2 + log(n) * df,
    ebic = minus2 + log(n) * df + 2 * gamma * lchoose(p, k)
  )
}


#' Mean deviance of held-out rows under a refit's population-level mean
#'
#' Gaussian: squared error. Binomial and Poisson: the unit deviance of the
#' family. Negative binomial: twice the log-likelihood ratio of the
#' saturated mean to the fitted mean, at the refit's dispersion `phi`.
#' @noRd
#' @keywords internal
.fs_heldout_deviance <- function(y, mu, family, phi = NULL) {
  dev <- switch(family,
    gaussian = (y - mu)^2,
    binomial = stats::binomial()$dev.resids(y, mu, rep(1, length(y))),
    poisson = stats::poisson()$dev.resids(y, mu, rep(1, length(y))),
    negbin = 2 * (stats::dnbinom(y, size = phi, mu = y, log = TRUE) -
      stats::dnbinom(y, size = phi, mu = mu, log = TRUE))
  )
  mean(dev)
}


#' Choose a candidate from a criterion curve
#'
#' `curve` has one row per candidate with `size`, `value`, `converged` and,
#' for the cross-validated criteria, `se`. A candidate whose refit did not
#' converge has `value` NA and is never chosen. The information criteria
#' and `cv_min` take the smallest value (ties to the smaller size);
#' `cv_1se` takes the smallest size whose mean error is within one standard
#' error of the minimum. Returns the row index, or NA when no candidate has
#' a value.
#' @noRd
#' @keywords internal
.fs_choose_candidate <- function(curve, criterion) {
  ok <- which(curve$converged & !is.na(curve$value))
  if (!length(ok)) {
    return(NA_integer_)
  }
  ord <- ok[order(curve$value[ok], curve$size[ok])]
  best <- ord[[1L]]
  if (!identical(criterion, "cv_1se")) {
    return(best)
  }
  within <- ok[curve$value[ok] <= curve$value[[best]] + curve$se[[best]]]
  within[order(curve$size[within], curve$value[within])][[1L]]
}


#' The most frequent element, ties to the first in `order_by`
#' @noRd
#' @keywords internal
.fs_modal <- function(keys, order_by) {
  counts <- table(keys)
  top <- names(counts)[counts == max(counts)]
  cand <- which(keys %in% top)
  keys[cand[order(order_by[cand])][[1L]]]
}
