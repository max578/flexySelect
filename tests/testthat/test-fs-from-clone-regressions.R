# What fs_from_clone() says about the columns it cannot use, and about a
# missing 'masque'. None of these needs 'masque' itself.

clone_table <- data.frame(age = c(20, 31, 25), race = factor(c("a", "b", "a")),
  ht = c(TRUE, FALSE, TRUE), trt = c("u", "v", "u"))
clone_roles <- data.frame(col = names(clone_table),
  role = c("covariate", "covariate", "covariate", "treatment"))

test_that("covariates left out for their type are named", {
  expect_message(
    kept <- .fs_clone_covariates(clone_table, clone_roles, "trt", NULL, NULL),
    "`race`, `ht`", fixed = TRUE
  )
  expect_identical(kept, "age")
})

test_that("the refusal of a named factor says what to do", {
  err <- tryCatch(.fs_clone_covariates(clone_table, clone_roles, "trt", NULL,
    c("age", "race")), error = identity)
  expect_match(conditionMessage(err), "`race` is not", fixed = TRUE)
  expect_match(conditionMessage(err), "fs_plant()", fixed = TRUE)
  # The route it names works: a factor becomes indicator columns.
  d <- data.frame(age = sin(1:30), race = factor(rep(c("a", "b", "c"), 10L)))
  sim <- fs_plant(d, rep(0:1, 15L), effect = 0.3, seed = 1L)
  expect_identical(colnames(sim$problem$x), c("age", "raceb", "racec"))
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
