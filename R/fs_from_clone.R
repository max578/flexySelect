# fs_from_clone.R -- the entry of the causal arm: a masque null clone read
# into the predictors, treatment and groups that the truth engine plants
# on. Missing predictor values are imputed by the column median, and the
# rows with nothing imputed are marked as the complete-case set.


#' Read a masque null clone for planting a causal truth
#'
#' @description
#' Turns a null clone made by `masque::mask()` into the parts a planted
#' outcome needs: a numeric matrix of predictors, the treatment column and,
#' optionally, the groups of a random intercept. The clone's columns are
#' read as they are.
#'
#' @details
#' Only a clone made in `"null"` mode is read: in that mode no value of the
#' real table survives, so whatever is planted on the clone is the whole
#' truth.
#'
#' **Missing values.** A null clone keeps the missing-value pattern of the
#' real table. A missing predictor value is replaced by the median of its
#' column, and `complete` marks the rows in which no value was replaced.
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
#' **Factor covariates.** Only numeric columns become predictors. With
#' `covariates = NULL`, a covariate column of another type is left out and a
#' message names it. To plant on factors as well, give the clone's table as a
#' data frame to [fs_plant()], which expands them to indicator columns.
#'
#' @param clone A `masque` object made by `masque::mask()` with
#'   `mode = "null"`.
#' @param treatment Name of the treatment column, a single string.
#' @param groups Name of the column whose levels are the groups, or `NULL`
#'   for a problem without groups.
#' @param covariates Names of the numeric columns to keep as predictors.
#'   `NULL` keeps every numeric column whose role in the clone is
#'   `"covariate"`, other than `treatment` and `groups`.
#'
#' @returns A list of class `fs_clone_data`:
#'   \describe{
#'     \item{x}{Numeric matrix of the predictors, missing values imputed.}
#'     \item{complete}{Logical, one per row of `x`: `TRUE` where no value
#'       was imputed.}
#'     \item{imputed}{Integer, named by column: the values imputed.}
#'     \item{treatment}{The treatment column.}
#'     \item{groups}{Factor of the groups, or `NULL`.}
#'     \item{rows}{Integer: the rows of the clone kept.}
#'     \item{dropped}{Integer: the rows dropped for a missing treatment or
#'       group.}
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
  covariates <- .fs_clone_covariates(tab, masque::roles(clone), treatment,
    groups, covariates)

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

  # Median imputation and the complete-case set ------------------------------
  x <- as.matrix(tab[covariates])
  storage.mode(x) <- "double"
  miss <- is.na(x)
  imputed <- colSums(miss)
  storage.mode(imputed) <- "integer"
  empty <- colnames(x)[imputed == nrow(x)]
  if (length(empty)) {
    stop(call. = FALSE, "fs_from_clone(): covariate ",
      paste0("`", empty, "`", collapse = ", "),
      " has no observed value on the rows kept.")
  }
  for (j in which(imputed > 0L)) {
    x[miss[, j], j] <- stats::median(x[, j], na.rm = TRUE)
  }
  complete <- rowSums(miss) == 0L
  if (any(imputed > 0L)) {
    warning(call. = FALSE, "fs_from_clone(): ", sum(imputed),
      " missing value(s) in ", sum(imputed > 0L), " covariate(s) imputed ",
      "by the column median. ", sum(complete), " of ", nrow(x),
      " rows are complete cases. Report the effect on both.")
  }

  structure(list(
    x = x,
    complete = complete,
    imputed = imputed,
    treatment = trt,
    groups = if (is.null(groups)) NULL else droplevels(as.factor(tab[[groups]])),
    rows = rows,
    dropped = sum(!keep)
  ), class = "fs_clone_data")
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
  numeric_col <- function(cols) vapply(tab[cols], is.numeric, logical(1L))
  if (is.null(covariates)) {
    covariates <- setdiff(roles$col[roles$role == "covariate"],
      c(treatment, groups))
    is_num <- numeric_col(covariates)
    if (any(!is_num)) {
      message("fs_from_clone(): left out of the predictors, not numeric: ",
        paste0("`", covariates[!is_num], "`", collapse = ", "), ".")
    }
    covariates <- covariates[is_num]
    if (!length(covariates)) {
      stop(call. = FALSE, "fs_from_clone(): the clone has no numeric ",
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
  not_num <- covariates[!numeric_col(covariates)]
  if (length(not_num)) {
    stop(call. = FALSE, "fs_from_clone(): covariates must be numeric, and ",
      paste0("`", not_num, "`", collapse = ", "), " is not. Leave it out, ",
      "or give the clone's table, as.data.frame(masque::synthetic(clone)), ",
      "to fs_plant() as `x`: it expands a factor to indicator columns and ",
      "needs rows without missing values.")
  }
  covariates
}
