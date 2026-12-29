# A masque null clone read for the causal arm: treatment and groups carried
# as the clone holds them, median imputation with the complete-case set,
# and the three refusals.

skip_if_no_masque <- function() {
  skip_if_not_installed("agridat")
  if (!requireNamespace("masque", quietly = TRUE) ||
      utils::packageVersion("masque") < "0.18.0") {
    skip("masque >= 0.18.0 is needed: earlier versions do not keep the ",
      "missing-value pattern of the real table.")
  }
}

# besag.met with missing values planted at known rows: covariate `row` in
# rows 5 and 9, covariate `col` in row 9 and 40, treatment `gen` in row 12
# and group `county` in row 30.
clone_fixture <- function(mode = "null", extra = NULL, missing = TRUE) {
  d <- agridat::besag.met
  d$row <- as.numeric(d$row)
  d$col <- as.numeric(d$col)
  if (missing) {
    d$row[c(5L, 9L)] <- NA
    d$col[c(9L, 40L)] <- NA
    d$gen[12L] <- NA
    d$county[30L] <- NA
  }
  if (!is.null(extra)) d <- cbind(d, extra)
  roles <- masque::propose_roles(d, mode = mode)
  roles <- masque::set_role(roles, c("row", "col"), role = "covariate")
  suppressMessages(masque::mask(d, roles, mode = mode, seed = 11L,
    quiet = TRUE))
}

test_that("a null clone's treatment and groups are carried as the clone holds them", {
  skip_if_no_masque()
  clone <- clone_fixture()
  syn <- as.data.frame(masque::synthetic(clone))
  expect_warning(
    cd <- fs_from_clone(clone, treatment = "gen", groups = "county"),
    "4 missing value\\(s\\) in 2 covariate\\(s\\).*1183 of 1186 rows"
  )
  expect_s3_class(cd, "fs_clone_data")
  kept <- setdiff(seq_len(nrow(syn)), c(12L, 30L))
  expect_identical(cd$rows, kept)
  expect_identical(cd$dropped, 2L)
  expect_identical(as.character(cd$treatment), as.character(syn$gen[kept]))
  expect_identical(as.character(cd$groups), as.character(syn$county[kept]))
  expect_identical(colnames(cd$x), c("row", "col"))
  # The clone redrew the covariates, so they differ from the real table.
  expect_false(isTRUE(all.equal(cd$x[, "row"],
    as.numeric(agridat::besag.met$row[kept]))))
})

test_that("missing covariates are imputed by the median and the complete cases marked", {
  skip_if_no_masque()
  clone <- clone_fixture()
  syn <- as.data.frame(masque::synthetic(clone))
  # The clone keeps the planted missing-value pattern.
  expect_identical(which(is.na(syn$row)), c(5L, 9L))
  expect_identical(which(is.na(syn$col)), c(9L, 40L))
  cd <- suppressWarnings(fs_from_clone(clone, "gen", groups = "county"))
  kept <- cd$rows
  expect_identical(cd$imputed, c(row = 2L, col = 2L))
  expect_false(anyNA(cd$x))
  incomplete <- match(c(5L, 9L, 40L), kept)
  expect_identical(unname(which(!cd$complete)), incomplete)
  expect_identical(sum(cd$complete), length(kept) - 3L)
  med_row <- stats::median(syn$row[kept], na.rm = TRUE)
  expect_identical(unname(cd$x[match(c(5L, 9L), kept), "row"]),
    c(med_row, med_row))
  # Observed values pass through untouched.
  obs <- cd$complete
  expect_identical(unname(cd$x[obs, "col"]), as.numeric(syn$col[kept][obs]))
})

test_that("a clone without missing covariates is read silently", {
  skip_if_no_masque()
  cd <- expect_silent(fs_from_clone(clone_fixture(missing = FALSE), "gen"))
  expect_true(all(cd$complete))
  expect_identical(cd$imputed, c(row = 0L, col = 0L))
  expect_identical(cd$dropped, 0L)
  expect_null(cd$groups)
})

test_that("only a null clone is read", {
  skip_if_no_masque()
  clone <- clone_fixture(mode = "local")
  err <- tryCatch(fs_from_clone(clone, "gen"), error = function(e) e)
  expect_identical(err$reason_code, "causal_clone_mode_not_null")
})

test_that("a treatment column absent from the clone is refused", {
  skip_if_no_masque()
  err <- tryCatch(fs_from_clone(clone_fixture(), "dose"),
    error = function(e) e)
  expect_identical(err$reason_code, "causal_treatment_not_found")
})

test_that("a treatment with one value on the rows kept is refused", {
  skip_if_no_masque()
  clone <- clone_fixture(extra = data.frame(
    one = factor(rep("a", nrow(agridat::besag.met)))))
  err <- tryCatch(suppressWarnings(fs_from_clone(clone, "one")),
    error = function(e) e)
  expect_identical(err$reason_code, "causal_treatment_levels_unsupported")
})

test_that("covariates named by the caller are checked", {
  skip_if_no_masque()
  clone <- clone_fixture()
  expect_error(fs_from_clone(clone, "gen", covariates = "nope"),
    "no column `nope`")
  expect_error(fs_from_clone(clone, "gen", covariates = c("row", "gen")),
    "both a covariate and the treatment")
  # A factor is read as indicators of its levels after the first.
  cd <- suppressWarnings(fs_from_clone(clone, "gen", covariates = "block"))
  syn <- as.data.frame(masque::synthetic(clone))
  lev <- levels(droplevels(as.factor(syn$block)))
  expect_identical(colnames(cd$x), paste0("block", lev[-1L]))
  expect_identical(unname(cd$x[, 1L]),
    as.numeric(syn$block[cd$rows] == lev[2L]))
  expect_error(fs_from_clone(clone, "gen", groups = "gen"),
    "must be different columns")
  expect_error(fs_from_clone(masque::synthetic(clone), "gen"),
    "must be a masque object")
})
