#' flexySelect: penalised selection over flexyBayes mixed models
#'
#' Selects among candidate fixed effects of a model fitted with flexyBayes:
#' a penalised path on the design whitened by each fold's covariance
#' ([fb_select()]), the joint shrinkage priors it is declared with
#' ([fb_penalty()]), the resampling scheme it is scored on
#' ([fb_resamples()]) and the decision rule ([fb_decision()]). It reads the
#' fit only through the extension API of flexyBayes.
#'
#' @keywords internal
"_PACKAGE"
