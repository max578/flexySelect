# fs_from_clone() on a stored clone table, on machines without 'masque'. The
# function runs with the two readers of 'masque' it calls replaced by ones
# that return the stored table and its roles.

stored_table <- data.frame(
  dose = c("a", "b", NA, "a", "b", "a", "b", "a"),
  farm = c("f1", "f1", "f2", "f2", NA, "f3", "f3", "f3"),
  age = c(10, NA, 99, 14, 99, 20, 12, 30),
  height = c(1L, 2L, 3L, 4L, 5L, NA, 7L, 8L),
  note = letters[1:8]
)
stored_roles <- data.frame(
  col = names(stored_table),
  role = c("treatment", "group", "covariate", "covariate", "id")
)

from_stored <- function(..., tab = stored_table, clone = "stored") {
  readers <- list(synthetic = function(clone) tab,
                  roles = function(clone) stored_roles)
  read <- fs_from_clone
  environment(read) <- list2env(
    list(
      `::` = function(pkg, name) {
        pkg <- as.character(substitute(pkg))
        name <- as.character(substitute(name))
        if (pkg == "masque") readers[[name]] else getExportedValue(pkg, name)
      },
      .check_fs_from_clone_clone = function(clone) NULL
    ),
    parent = environment(fs_from_clone)
  )
  read(clone, ...)
}

test_that("a stored clone is read into predictors, treatment and groups", {
  expect_warning(
    cd <- from_stored("dose", groups = "farm"),
    "2 missing value(s) in 2 covariate(s)", fixed = TRUE
  )
  expect_s3_class(cd, "fs_clone_data")
  # Rows 3 and 5 have no treatment or no group.
  expect_identical(cd$rows, c(1L, 2L, 4L, 6L, 7L, 8L))
  expect_identical(cd$dropped, 2L)
  expect_identical(cd$treatment, c("a", "b", "a", "a", "b", "a"))
  expect_identical(cd$groups, factor(c("f1", "f1", "f2", "f3", "f3", "f3")))
  # The medians of 10, 14, 20, 12, 30 and of 1, 2, 4, 7, 8: the dropped rows
  # do not enter them.
  expect_identical(unname(cd$x),
    cbind(c(10, 14, 14, 20, 12, 30), c(1, 2, 4, 4, 7, 8)))
  expect_identical(colnames(cd$x), c("age", "height"))
  expect_identical(cd$imputed, c(age = 1L, height = 1L))
  expect_identical(unname(cd$complete),
    c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE))
})

test_that("the predictors named are the ones kept", {
  cd <- suppressWarnings(from_stored("dose", covariates = "height"))
  expect_identical(colnames(cd$x), "height")
  expect_null(cd$groups)
  expect_identical(cd$dropped, 1L)
  expect_error(from_stored("dose", covariates = "note"), "must be numeric")
  err <- tryCatch(from_stored("rate"), error = identity)
  expect_identical(err$reason_code, "causal_treatment_not_found")
})

test_that("an effect planted on a stored clone is fitted on its complete rows", {
  tab <- withr::with_seed(3L, data.frame(
    dose = rep(c("a", "b"), 20L), farm = "f1",
    age = replace(stats::rnorm(40L), 1:5, NA), height = stats::rnorm(40L),
    note = "n"
  ))
  cd <- suppressWarnings(from_stored("dose", tab = tab))
  sim <- fs_plant(cd, effect = 0.5, seed = 1L)
  got <- fs_effect(sim, adjust = "all", rows = "complete")
  expect_identical(got$n, 35L)
  d <- data.frame(y = sim$truth$causal$y[, 1L], tab)[-(1:5), ]
  want <- stats::lm(y ~ dose + age + height, d)
  expect_equal(got$estimate, stats::coef(want)[["doseb"]])
})
