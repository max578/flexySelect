# fs_wavec_buildmer.R -- stepwise term elimination by buildmer, on the
# native route. Source: Voeten CC (2026). buildmer: Stepwise Elimination and
# Term Reordering for Mixed-Effects Regression. R package version 2.13.
# doi:10.32614/CRAN.package.buildmer (from citation("buildmer")).
#
# buildmer::buildmer() fits with lme4 (lmer for a Gaussian response, glmer
# for the other families; a plain lm or glm when the problem has no groups).
# It selects terms by ordering and then backward elimination, not by
# penalisation. Here the fixed-effect columns of the problem are the
# candidate terms. The random part is fixed by the problem and is passed
# through `include`, which the buildmerControl() help describes as terms
# "included in the model at all times and not subject to testing for
# elimination". The intercept is included the same way. With
# direction = "backward" alone buildmer drops the included random terms, so
# the direction is the default c("order", "backward"), which keeps them; the
# runner stops if a final model has lost a random term it was asked to keep.
#
# A mixed fit whose variance estimate is zero, or on another boundary, is a
# maximum-likelihood fit like any other, and the random part is not a
# candidate, so `singular.ok = TRUE` is set. With buildmer's default, FALSE,
# such a fit counts as not converged: buildmer then stops when the starting
# model is singular, and otherwise passes over the terms whose fits are,
# which can leave a strong column out.
#
# The random structure written into the formula is what the method carries:
# a grouped intercept (1 | groups) and, for each name in problem$slopes, an
# independent random slope (0 + column | groups). A relationship matrix
# cannot be written in an lme4 formula, so it is not carried.

#' The buildmer stepwise method
#' @noRd
#' @keywords internal
.fs_method_buildmer <- function() {
  fs_method(
    id = "buildmer_step",
    name = "Stepwise term elimination by buildmer (lme4)",
    run = .fs_run_buildmer,
    families = c("gaussian", "binomial", "poisson"),
    route = "native",
    carries = c("groups", "slopes"),
    output = "set",
    backend = "buildmer",
    tuning = list(criterion = "LRT")
  )
}


#' Run buildmer on the fixed-effect columns
#'
#' `criterion` is the rule for ordering and eliminating terms: `"LRT"`
#' (buildmer's default, a likelihood-ratio test), `"AIC"` or `"BIC"`. The
#' method returns a set only, so there are no scores. Estimates are the
#' fixed-effect coefficients of the final model on the linear-predictor
#' scale, zero for columns outside it. `converged` is buildmer's own check of
#' the final model, a singular fit accepted.
#' @noRd
#' @keywords internal
.fs_run_buildmer <- function(problem, tuning) {
  criterion <- tuning$criterion
  if (!is.character(criterion) || length(criterion) != 1L ||
      !criterion %in% c("LRT", "AIC", "BIC")) {
    stop(call. = FALSE, "`criterion` must be \"LRT\", \"AIC\" or \"BIC\".")
  }
  x <- problem$x
  p <- ncol(x)
  # Syntactic names that cannot clash with the problem's own -----------------
  xnames <- paste0("fs_x", seq_len(p))
  dat <- data.frame(fs_y = problem$y, stats::setNames(as.data.frame(x), xnames))
  kept <- "1"
  if (!is.null(problem$groups)) {
    dat$fs_g <- problem$groups
    kept <- c(kept, "(1 | fs_g)")
    slope_cols <- match(problem$slopes, colnames(x))
    for (s in slope_cols) {
      kept <- c(kept, paste0("(0 + ", xnames[s], " | fs_g)"))
    }
  }
  rhs <- paste(xnames, collapse = " + ")
  fit <- buildmer::buildmer(
    stats::as.formula(paste("fs_y ~", rhs)),
    data = dat,
    family = switch(problem$family,
      gaussian = stats::gaussian(),
      binomial = stats::binomial(),
      poisson = stats::poisson()
    ),
    buildmerControl = buildmer::buildmerControl(
      direction = c("order", "backward"),
      crit = criterion,
      include = paste(kept, collapse = " + "),
      quiet = TRUE,
      calc.summary = FALSE,
      singular.ok = TRUE
    )
  )

  # Fixed effects of the final model, never the random ones -------------------
  model <- fit@model
  if (!is.null(problem$groups)) {
    asked <- c("(Intercept)", xnames[slope_cols])
    fitted <- if (inherits(model, "merMod")) {
      unlist(lapply(lme4::VarCorr(model), colnames), use.names = FALSE)
    }
    if (!all(asked %in% fitted)) {
      stop(call. = FALSE, "buildmer returned a model without the random ",
        "structure of the problem.")
    }
  }
  coefs <- if (inherits(model, "merMod")) lme4::fixef(model) else
    stats::coef(model)
  coefs <- coefs[!is.na(coefs)]
  pos <- match(names(coefs), xnames)
  keep <- !is.na(pos)
  estimates <- numeric(p)
  estimates[pos[keep]] <- coefs[keep]
  list(selected = sort(pos[keep]), estimates = estimates,
    converged = isTRUE(as.logical(buildmer::converged(model,
      singular.ok = TRUE))))
}
