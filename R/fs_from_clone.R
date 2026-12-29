# fs_from_clone.R -- the entry of the causal arm: a masque null clone read
# into the predictors, treatment and groups that the truth engine plants
# on. Missing predictor values are imputed by the column median or the most
# frequent level, and the rows with nothing imputed are marked as the
# complete-case set.


#' Read a masque null clone for planting a causal truth
#'
#' @description
#' Turns a null clone made by `masque::mask()` into the parts a planted
#' outcome needs: a numeric matrix of predictors, the treatment column and,
#' optionally, the groups of a random intercept. Factors become indicator
#' columns, and other columns are read as they are.
#'
#' @details
#' Only a clone made in `"null"` mode is read: in that mode no value of the
#' real table survives, so whatever is planted on the clone is the whole
#' truth.
#'
#' **Missing values.** A null clone keeps the missing-value pattern of the
#' real table. A missing predictor value is replaced by the median of its
#' column, or by the most frequent level of a factor (the first of them in a
#' tie), and `complete` marks the rows in which no value was replaced.
#' Fitting an effect on all rows and again on the `complete` rows gives the
#' imputed and the complete-case estimates, and both are reported. A row
#' with a missing treatment or group is dropped, since neither can be
#' imputed without changing what is planted, and the number dropped is
#' returned.
#'
#' **Treatment.** In null mode masque codes a treatment by a random
#' permutation, so a numeric dose arrives as unordered codes unless it was
#' given the role `design` with the action `keep` in masque, which null
#' mode leaves as it is. The treatment is returned as the clone holds it.
#'
#' **Factor covariates.** A factor, character or logical column becomes one
#' indicator for each level after the first, named by the column and the
#' level, as in [fs_implant()]. A null clone replaces the level names by codes
#' (`sex_L001`). With `covariates = NULL`, a column of another type, or one of
#' these with under two levels, is left out and a message names it.
#'
#' @param clone A `masque` object made by `masque::mask()` with
#'   `mode = "null"`.
#' @param treatment Name of the treatment column, a single string.
#' @param groups Name of the column whose levels are the groups, or `NULL`
#'   for a problem without groups.
#' @param covariates Names of the columns to keep as predictors. `NULL`
#'   keeps every column whose role in the clone is `"covariate"`, other than
#'   `treatment` and `groups`.
#'
#' @returns A list of class `fs_clone_data`:
#'   \describe{
#'     \item{x}{Numeric matrix of the predictors, missing values imputed.}
#'     \item{complete}{Logical, one per row of `x`: `TRUE` where no value
#'       was imputed.}
#'     \item{imputed}{Integer, named by covariate: the values imputed.}
#'     \item{treatment}{The treatment column.}
#'     \item{groups}{Factor of the groups, or `NULL`.}
#'     \item{rows}{Integer: the rows of the clone kept.}
#'     \item{dropped}{Integer: the rows dropped for a missing treatment or
#'       group.}
#'     \item{covariates}{Data frame of the covariates before the expansion of
#'       factors, missing values imputed.}
#'     \item{names}{The names of the treatment and groups columns.}
#'     \item{role}{The role of the treatment column in the clone.}
#'     \item{shuffled}{The factors whose codes 'masque' numbered in random
#'       order (its action `alias`).}
#'     \item{block, sources}{With a factor among the covariates, the block and
#'       the covariate that each column of `x` belongs to.}
#'   }
#'
#' @references
#' Cinelli, C., Forney, A., & Pearl, J. (2024). A crash course in good and
#' bad controls. *Sociological Methods & Research*, 53(3), 1071-1104.
#' \doi{10.1177/00491241221099552}
#'
#' @examplesIf requireNamespace("masque", quietly = TRUE) && requireNamespace("agridat", quietly = TRUE)
#' d <- agridat::besag.met
#' roles <- masque::propose_roles(d, mode = "null")
#' roles <- masque::set_role(roles, c("row", "col"), role = "covariate")
#' clone <- masque::mask(d, roles, mode = "null", seed = 1, quiet = TRUE)
#' cd <- fs_from_clone(clone, treatment = "gen", groups = "county")
#' dim(cd$x)
#' table(cd$complete)
#' @export
fs_from_clone <- function(
  clone,
  treatment,
  groups = NULL,
  covariates = NULL
) {
  .check_fs_from_clone_clone(clone)
  .check_fs_from_clone_names(treatment, groups, covariates)
  tab <- as.data.frame(masque::synthetic(clone))
  .check_fs_from_clone_columns(tab, treatment, groups)
  roles <- masque::roles(clone)
  chosen <- is.null(covariates)
  covariates <- .fs_clone_covariates(tab, roles, treatment, groups,
    covariates)

  # Rows with a missing treatment or group -----------------------------------
  keep <- !is.na(tab[[treatment]])
  if (!is.null(groups)) {
    keep <- keep & !is.na(tab[[groups]])
  }
  rows <- which(keep)
  tab <- tab[rows, , drop = FALSE]
  trt <- tab[[treatment]]
  if (is.factor(trt)) {
    trt <- droplevels(trt)
  }
  if (length(unique(trt)) < 2L) {
    stop(.fb_refusal_condition(
      "causal_treatment_levels_unsupported",
      paste0("fs_from_clone(): the treatment `", treatment, "` takes ",
        length(unique(trt)), " distinct value(s) on the rows kept, and an ",
        "effect needs at least two.")
    ))
  }

  # Imputation and the complete-case set -------------------------------------
  covs <- .fs_as_factors(tab[covariates])
  if (chosen) {
    covs <- .fs_drop_constant_factors(covs)
  }
  miss <- is.na(covs)
  imputed <- colSums(miss)
  storage.mode(imputed) <- "integer"
  empty <- names(covs)[imputed == nrow(covs)]
  if (length(empty)) {
    stop(call. = FALSE, "fs_from_clone(): covariate ",
      paste0("`", empty, "`", collapse = ", "),
      " has no observed value on the rows kept.")
  }
  is_num <- vapply(covs, is.numeric, logical(1L))
  for (j in which(imputed > 0L)) {
    v <- covs[[j]]
    covs[[j]][miss[, j]] <- if (is_num[[j]]) {
      stats::median(v, na.rm = TRUE)
    } else {
      levels(v)[which.max(tabulate(v, nlevels(v)))]
    }
  }
  complete <- rowSums(miss) == 0L
  if (any(imputed > 0L)) {
    how <- unique(ifelse(is_num[imputed > 0L], "median", "most frequent level"))
    warning(call. = FALSE, "fs_from_clone(): ", sum(imputed),
      " missing value(s) in ", sum(imputed > 0L), " covariate(s) imputed ",
      "by the column ", paste(how, collapse = " or "), ". ", sum(complete),
      " of ", nrow(covs), " rows are complete cases. Report the effect on ",
      "both.")
  }

  # Factors as indicators ----------------------------------------------------
  expanded <- .fs_table_x(covs, list(), NULL, "fs_from_clone()")
  x <- expanded$x
  storage.mode(x) <- "double"
  out <- list(
    x = x,
    complete = complete,
    imputed = imputed,
    treatment = trt,
    groups = if (is.null(groups)) NULL else droplevels(as.factor(tab[[groups]])),
    rows = rows,
    dropped = sum(!keep),
    covariates = covs,
    names = c(treatment = treatment, groups = groups),
    role = as.character(roles$role[match(treatment, roles$col)]),
    shuffled = intersect(roles$col[roles$action %in% "alias"],
      names(covs)[vapply(covs, is.factor, logical(1L))])
  )
  if (!is.null(expanded$sources)) {
    out$block <- expanded$block
    out$sources <- expanded$sources
  }
  structure(out, class = "fs_clone_data")
}


#' Leave out factors with under two levels, and say which
#' @noRd
#' @keywords internal
.fs_drop_constant_factors <- function(covs) {
  constant <- vapply(covs, function(v) is.factor(v) && nlevels(v) < 2L,
    logical(1L))
  if (any(constant)) {
    message("fs_from_clone(): left out of the predictors, under two levels: ",
      paste0("`", names(covs)[constant], "`", collapse = ", "), ".")
  }
  if (all(constant)) {
    stop(call. = FALSE, "fs_from_clone(): no covariate of the clone takes ",
      "more than one level.")
  }
  covs[!constant]
}


#' Check that the clone is a masque null clone
#' @noRd
#' @keywords internal
.check_fs_from_clone_clone <- function(clone) {
  if (!requireNamespace("masque", quietly = TRUE)) {
    stop(call. = FALSE, "fs_from_clone() reads a clone made by 'masque', ",
      "which is not installed. Install it with install.packages(\"masque\", ",
      "repos = c(\"https://max578.r-universe.dev\", getOption(\"repos\"))).")
  }
  if (!inherits(clone, "masque::masque")) {
    stop(call. = FALSE, "`clone` must be a masque object made by ",
      "masque::mask().")
  }
  mode <- clone@mode
  if (!identical(mode, "null")) {
    stop(.fb_refusal_condition(
      "causal_clone_mode_not_null",
      paste0("fs_from_clone(): the clone was made in \"", mode, "\" mode. ",
        "Only a \"null\" clone keeps no value of the real table, so only ",
        "on one is a planted truth the whole truth.")
    ))
  }
  invisible(NULL)
}


#' Check the column-name arguments of fs_from_clone()
#' @noRd
#' @keywords internal
.check_fs_from_clone_names <- function(treatment, groups, covariates) {
  one_name <- function(v) is.character(v) && length(v) == 1L && !is.na(v)
  if (!one_name(treatment)) {
    stop(call. = FALSE, "`treatment` must be one column name.")
  }
  if (!is.null(groups) && !one_name(groups)) {
    stop(call. = FALSE, "`groups` must be one column name or NULL.")
  }
  if (identical(groups, treatment)) {
    stop(call. = FALSE, "`groups` and `treatment` must be different columns.")
  }
  if (!is.null(covariates) &&
      (!is.character(covariates) || !length(covariates) ||
       anyNA(covariates))) {
    stop(call. = FALSE, "`covariates` must be column names or NULL.")
  }
  invisible(NULL)
}


#' Check that the treatment and groups columns are in the clone
#' @noRd
#' @keywords internal
.check_fs_from_clone_columns <- function(tab, treatment, groups) {
  if (!treatment %in% names(tab)) {
    stop(.fb_refusal_condition(
      "causal_treatment_not_found",
      paste0("fs_from_clone(): the clone has no column `", treatment, "`.")
    ))
  }
  if (!is.null(groups) && !groups %in% names(tab)) {
    stop(call. = FALSE, "fs_from_clone(): the clone has no column `",
      groups, "`.")
  }
  invisible(NULL)
}


#' The covariate columns of a clone: the named ones checked, or the default
#' @noRd
#' @keywords internal
.fs_clone_covariates <- function(tab, roles, treatment, groups, covariates) {
  usable <- function(cols) {
    vapply(tab[cols], function(v) {
      is.numeric(v) || is.factor(v) || is.character(v) || is.logical(v)
    }, logical(1L))
  }
  if (is.null(covariates)) {
    covariates <- setdiff(roles$col[roles$role == "covariate"],
      c(treatment, groups))
    ok <- usable(covariates)
    if (any(!ok)) {
      message("fs_from_clone(): left out of the predictors, neither a number ",
        "nor a factor: ", paste0("`", covariates[!ok], "`", collapse = ", "),
        ".")
    }
    covariates <- covariates[ok]
    if (!length(covariates)) {
      stop(call. = FALSE, "fs_from_clone(): the clone has no usable ",
        "column with the role \"covariate\". Name the predictors in ",
        "`covariates`.")
    }
    return(covariates)
  }
  absent <- setdiff(covariates, names(tab))
  if (length(absent)) {
    stop(call. = FALSE, "fs_from_clone(): the clone has no column ",
      paste0("`", absent, "`", collapse = ", "), ".")
  }
  clash <- intersect(covariates, c(treatment, groups))
  if (length(clash)) {
    stop(call. = FALSE, "fs_from_clone(): ",
      paste0("`", clash, "`", collapse = ", "),
      " cannot be both a covariate and the treatment or groups.")
  }
  bad <- covariates[!usable(covariates)]
  if (length(bad)) {
    stop(call. = FALSE, "fs_from_clone(): covariates must be numbers or ",
      "factors, and ", paste0("`", bad, "`", collapse = ", "), " is not. ",
      "Leave it out.")
  }
  covariates
}
