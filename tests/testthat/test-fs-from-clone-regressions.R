# What fs_from_clone() says about the columns it cannot use, and about a
# missing 'masque'. None of these needs 'masque' itself.

clone_table <- data.frame(age = c(20, 31, 25), race = factor(c("a", "b", "a")),
  ht = c(TRUE, FALSE, TRUE), seen = as.Date("2020-01-01") + 0:2,
  trt = c("u", "v", "u"))
clone_roles <- data.frame(col = names(clone_table),
  role = c(rep("covariate", 4L), "treatment"))

test_that("covariates left out for their type are named", {
  expect_message(
    kept <- .fs_clone_covariates(clone_table, clone_roles, "trt", NULL, NULL),
    "factor: `seen`", fixed = TRUE
  )
  expect_identical(kept, c("age", "race", "ht"))
})

test_that("a named column that is neither number nor factor is refused", {
  expect_error(.fs_clone_covariates(clone_table, clone_roles, "trt", NULL,
    c("age", "seen")), "`seen` is not")
})

test_that("a missing 'masque' is installed from the repository that has it", {
  check <- .check_fs_from_clone_clone
  environment(check) <- list2env(
    list(requireNamespace = function(...) FALSE), parent = environment(check))
  msg <- conditionMessage(tryCatch(check(NULL), error = identity))
  call <- regmatches(msg, regexpr("install\\.packages\\(.*\\)", msg))
  repos <- eval(str2lang(call), list(install.packages = function(pkg, repos) {
    expect_identical(pkg, "masque")
    repos
  }))
  expect_true("https://max578.r-universe.dev" %in% repos)
})
