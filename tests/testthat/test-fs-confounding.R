# A confounding pattern read from a table and planted on other rows. The
# oracles are lm() on the real table, the arm totals computed from the
# probabilities directly, and the omitted-variable formula for the bias.

pattern_table <- function(n = 300L) {
  set.seed(11L)
  d <- data.frame(age = stats::rnorm(n, 50, 10),
    edu = factor(sample(c("lo", "mid", "hi"), n, replace = TRUE),
      levels = c("lo", "mid", "hi")),
    dose = stats::rexp(n))
  d$quit <- stats::rbinom(n, 1L,
    stats::plogis(-1 + (d$age - 50) / 12 + 0.8 * (d$edu == "hi")))
  d$gain <- 3 + 0.2 * d$age - 1.5 * (d$edu == "mid") + 2 * d$quit +
    stats::rnorm(n, sd = 4)
  d
}

arm_difference <- function(x, p) {
  colSums(p * x) / sum(p) - colSums((1 - p) * x) / sum(1 - p)
}


# Reading a table --------------------------------------------------------------

test_that("the pattern is the outcome model and the arm means of the table", {
  d <- pattern_table()
  pat <- fs_confounding(d, "quit", "gain")
  fit <- stats::lm(gain ~ quit + age + edu + dose, d)
  expect_named(pat$difference, c("age", "edumid", "eduhi", "dose"))
  expect_equal(pat$coef, stats::coef(fit)[-(1:2)], tolerance = 1e-10)
  expect_equal(pat$intercept, stats::coef(fit)[[1L]], tolerance = 1e-10)
  expect_equal(pat$sigma, stats::sigma(fit), tolerance = 1e-10)
  expect_equal(pat$treated, mean(d$quit))
  mm <- stats::model.matrix(fit)[, -(1:2)]
  expect_equal(pat$difference, colMeans(mm[d$quit == 1, ]) -
    colMeans(mm[d$quit == 0, ]))
  # Least squares: the crude effect is the adjusted one plus the bias.
  crude <- stats::coef(stats::lm(gain ~ quit, d))[[2L]]
  expect_equal(crude, stats::coef(fit)[[2L]] +
    sum(pat$difference * pat$coef), tolerance = 1e-10)
  expect_output(print(pat), "4 columns.*300 rows.*Expected bias")
})

test_that("rows with a missing value are left out and counted", {
  d <- pattern_table()
  d$age[1:3] <- NA
  d$gain[3:5] <- NA
  expect_message(pat <- fs_confounding(d, "quit", "gain"),
    "5 of 300 rows have a missing value")
  expect_equal(pat, fs_confounding(d[-(1:5), ], "quit", "gain"))
})

test_that("tables that give no pattern are refused", {
  d <- pattern_table()
  expect_error(fs_confounding(as.matrix(d$age), "a", "b"), "data frame")
  expect_error(fs_confounding(d, "quit", "quit"), "two different columns")
  expect_error(fs_confounding(d, "quit", "nope"), "no column `nope`")
  expect_error(fs_confounding(d, "quit", "gain", c("age", "quit")),
    "cannot be covariates")
  expect_error(fs_confounding(d, "quit", "edu"), "must be numeric")
  err <- tryCatch(fs_confounding(d, "dose", "gain"), error = identity)
  expect_identical(err$reason_code, "causal_treatment_levels_unsupported")
  d$twice <- 2 * d$age
  expect_error(fs_confounding(d, "quit", "gain"), "sum of")
  # Four rows for four coefficients: an exact fit has no residual spread.
  few <- data.frame(t = c(0, 1, 0, 1), y = c(1, 3, 2, 7), a = c(1, 2, 4, 3),
    b = c(2, 1, 1, 5))
  expect_error(fs_confounding(few, "t", "y"), "4 rows are too few")
})


# Meeting the targets ----------------------------------------------------------

test_that("random patterns are met to 1e-8 in every column", {
  for (s in 1:40) {
    set.seed(s)
    n <- sample(60:300, 1L)
    k <- sample(1:6, 1L)
    x <- matrix(stats::rnorm(n * k), n,
      dimnames = list(NULL, paste0("w", seq_len(k))))
    x[, 1L] <- as.numeric(x[, 1L] > 0.5)
    # Differences that some treatment model gives, so they can be reached.
    true <- stats::plogis(drop(x %*% stats::rnorm(k, sd = 0.7)) - 0.5)
    want <- arm_difference(x, true)
    p <- .fs_confounding_solve(x, want, mean(true))
    expect_lt(max(abs(arm_difference(x, p) - want)), 1e-8)
    expect_lt(abs(mean(p) - mean(true)), 1e-8)
    expect_true(all(p > 0 & p < 1))
  }
})

test_that("a pattern out of reach is declined by name", {
  x <- cbind(a = c(rep(0, 50), rep(1, 50)), b = sin(1:100))
  code <- function(expr) {
    err <- tryCatch(expr, error = identity)
    expect_identical(err$reason_code, "causal_confounding_unreachable")
    conditionMessage(err)
  }
  # With half treated the two arms of a balanced 0/1 column differ by 1 at most.
  msg <- code(fs_plant(x, confounding = list(difference = c(a = 1.2)),
    seed = 1L))
  expect_match(msg, "`a` is outside (-1, 1)", fixed = TRUE)
  msg <- code(fs_plant(x, confounding = list(coef = c(zz = 1)), seed = 1L))
  expect_match(msg, "no column `zz`")
  msg <- code(fs_plant(cbind(x, c = 1), confounding = list(coef = c(c = 1)),
    seed = 1L))
  expect_match(msg, "`c` takes one value")
  msg <- code(fs_plant(cbind(x, d = 2 * x[, "a"]),
    confounding = list(coef = c(a = 1, d = 1)), seed = 1L))
  expect_match(msg, "sum of the other columns")
  # Each alone is possible, but the two columns are nearly the same.
  y <- cbind(a = x[, "b"], e = x[, "b"] + 0.01 * cos(1:100))
  msg <- code(fs_plant(y, confounding = list(difference = c(a = 0.5,
    e = -0.5)), seed = 1L))
  expect_match(msg, "not all together")
})


# The planted draw -------------------------------------------------------------

test_that("the draw follows the pattern and records its truth", {
  d <- pattern_table()
  pat <- fs_confounding(d, "quit", "gain")
  covs <- d[c("age", "edu", "dose")]
  sim <- fs_plant(covs, effect = 5, confounding = pat, seed = 3L)
  causal <- sim$truth$causal
  expect_equal(arm_difference(sim$problem$x, causal$propensity),
    pat$difference, tolerance = 1e-8)
  expect_equal(causal$crude_bias, sum(pat$difference * pat$coef))
  expect_identical(causal$contrast$truth, 5)
  expect_identical(sim$truth$support, 1:4)
  # The outcome less its stated mean is the residual, on its own scale.
  e <- sim$problem$y - pat$intercept - 5 * causal$treatment -
    drop(sim$problem$x %*% pat$coef)
  expect_equal(e, sim$problem$y - sim$truth$eta)
  expect_lt(abs(stats::sd(e) / pat$sigma - 1), 4 / sqrt(2 * nrow(d)))
  # The treatment is protected unless declined.
  expect_identical(sim$problem$protect, cbind(treatment = causal$treatment))
  open <- fs_plant(covs, effect = 5, confounding = pat, seed = 3L,
    protect = FALSE)
  expect_null(open$problem$protect)
  expect_identical(open$problem$y, sim$problem$y)
  expect_identical(as.data.frame(sim)[c("age", "edu", "dose")], covs)
  expect_named(as.data.frame(sim), c("treatment", "age", "edu", "dose", "gain"))
  expect_output(print(sim), "expected bias without adjustment")
  expect_s3_class(summary(sim), "summary.fs_sim")
})

test_that("crude fits carry the stated bias and adjusted fits do not", {
  x <- cbind(a = sin(1:200), b = cos((1:200)^2))
  pat <- list(treated = 0.4, difference = c(a = 0.6), coef = c(a = 1.5, b = 1))
  sims <- lapply(1:300, function(s) {
    fs_plant(x, effect = 2, confounding = pat, seed = s)
  })
  bias <- 0.6 * 1.5
  expect_equal(sims[[1L]]$truth$causal$crude_bias, bias)
  for (adjust in c("none", "all")) {
    perf <- fs_effect_ademp(fs_effect(sims, adjust = adjust))
    want <- if (adjust == "none") bias else 0
    expect_lt(abs(perf$bias - want), 4 * perf$bias_mcse)
  }
})

test_that("a treatment given lends its values and its name only", {
  d <- data.frame(arm = rep(c("no", "yes"), 40L), age = sin(1:80))
  sim <- fs_plant(d, "arm", effect = 1,
    confounding = list(difference = c(age = 0.5)), seed = 1L)
  out <- as.data.frame(sim)
  expect_named(out, c("arm", "age", "y"))
  expect_setequal(out$arm, c("no", "yes"))
  expect_false(identical(out$arm, d$arm))
  expect_identical(unname(sim$problem$protect[, 1L]),
    as.numeric(out$arm == "yes"))
  expect_identical(sim$truth$causal$contrast$level, "yes")
})

test_that("a clone's coded levels take the pattern's numbers in order", {
  pat <- fs_confounding(pattern_table(), "quit", "gain", c("age", "edu"))
  coded <- data.frame(age = 50 + 10 * sin(1:240),
    edu = factor(rep(c("edu_L001", "edu_L002", "edu_L003"), 80L)))
  cd <- structure(list(
    x = .fs_table_x(coded, list(), NULL, "test")$x,
    complete = rep(TRUE, 240L), treatment = rep(c("t1", "t2"), 120L),
    covariates = coded, names = c(treatment = "quit"), role = "treatment"
  ), class = "fs_clone_data")
  sim <- fs_plant(cd, effect = 1, confounding = pat, seed = 1L)
  expect_equal(unname(sim$truth$beta), unname(pat$coef))
  expect_equal(unname(arm_difference(sim$problem$x,
    sim$truth$causal$propensity)), unname(pat$difference), tolerance = 1e-8)
  # Codes in random order, or another number of levels, are declined.
  mixed <- cd
  mixed$shuffled <- "edu"
  expect_error(fs_plant(mixed, effect = 1, confounding = pat, seed = 1L),
    "`edu` were coded in random order")
  other <- cd
  other$covariates$edu <- factor(rep(1:4, 60L))
  expect_error(fs_plant(other, effect = 1, confounding = pat, seed = 1L),
    "`edu` has 3 levels in the pattern and 4 in the clone", fixed = TRUE)
  # Another table with other level names is not matched by position.
  expect_error(fs_plant(coded, effect = 1, confounding = pat, seed = 1L),
    "no column `edumid`, `eduhi`")
  cd$role <- "design"
  err <- tryCatch(fs_plant(cd, effect = 1, confounding = pat, seed = 1L),
    error = identity)
  expect_identical(err$reason_code, "causal_treatment_randomised")
})

test_that("arguments that do not combine are refused", {
  x <- cbind(a = sin(1:50))
  ok <- list(difference = c(a = 0.1))
  bad <- function(...) fs_plant(x, confounding = list(...), seed = 1L)
  expect_error(fs_plant(x, confounding = ok, rho = 0, seed = 1L), "takes only")
  expect_error(fs_plant(x, confounding = ok, groups = rep(1:5, 10L),
    seed = 1L), "takes no `groups`")
  expect_error(fs_plant(x, rep(0:1, 25L), min_level = 0.1, seed = 1L),
    "belongs to `confounding`")
  expect_error(fs_plant(x, confounding = ok, min_level = 1, seed = 1L),
    "`min_level`")
  expect_error(fs_plant(x, confounding = ok, effect = 1:2, seed = 1L),
    "one finite number")
  expect_error(fs_plant(x, rep(1:5, 10L), confounding = ok, seed = 1L),
    "exactly two")
  expect_error(bad(diff = c(a = 1)), "named elements")
  expect_error(bad(difference = 0.1), "named by the columns")
  expect_error(bad(treated = 0.4), "names no column")
  expect_error(bad(coef = c(a = 1), treated = 1), "between 0 and 1")
  expect_error(bad(coef = c(a = 1), sigma = 0), "positive")
  expect_error(bad(coef = c(a = 1), intercept = NA), "`intercept`")
  expect_error(fs_plant(x, confounding = "a", seed = 1L), "fs_confounding()")
})


test_that("masque's codes are read in order, and its aliases declined", {
  skip_if_not_installed("masque", "0.18.0")
  d <- pattern_table()
  pat <- fs_confounding(d, "quit", "gain")
  roles <- masque::propose_roles(d, mode = "null")
  roles <- masque::set_role(roles, "quit", role = "treatment")
  roles <- masque::set_role(roles, "gain", role = "outcome")
  roles <- masque::set_role(roles, c("age", "edu", "dose"), role = "covariate")
  clone <- masque::mask(d, roles, mode = "null", seed = 1L, quiet = TRUE)
  cd <- fs_from_clone(clone, "quit")
  expect_length(cd$shuffled, 0L)
  sim <- fs_plant(cd, effect = 1, confounding = pat, seed = 2L)
  expect_equal(unname(arm_difference(sim$problem$x,
    sim$truth$causal$propensity)), unname(pat$difference), tolerance = 1e-8)
  roles <- masque::set_role(roles, "edu", role = "covariate",
    action = "alias")
  clone <- masque::mask(d, roles, mode = "null", seed = 1L, quiet = TRUE)
  cd <- fs_from_clone(clone, "quit")
  expect_identical(cd$shuffled, "edu")
  expect_error(fs_plant(cd, effect = 1, confounding = pat, seed = 2L),
    "random order")
})

test_that("infinite values and names that collide are refused", {
  d <- pattern_table()
  d$dose[1L] <- Inf
  expect_error(fs_confounding(d, "quit", "gain"), "finite numbers")
  expect_error(fs_plant(cbind(a = c(Inf, 1:20)),
    confounding = list(coef = c(a = 1)), seed = 1L), "finite numbers")
  d <- pattern_table()
  d$eduhi <- d$dose
  expect_error(fs_confounding(d, "quit", "gain"),
    "two covariates give a column `eduhi`")
})


# Rare levels ------------------------------------------------------------------

test_that("a rare level is named with its rows and the rows needed", {
  d <- data.frame(age = sin(1:200),
    edu = factor(rep(c("a", "b", "c"), c(150L, 42L, 8L))))
  pat <- list(treated = 0.5, difference = c(age = 0.2))
  # 8 rows of 200 are under 5%, which is 10.
  expect_warning(fs_plant(d, confounding = pat, seed = 1L),
    "`edu` level \"c\" has 8 rows and needs 10. Such", fixed = TRUE)
  expect_silent(fs_plant(d, confounding = pat, min_level = 0.02, seed = 1L))
  # Enough rows but too few expected in the smaller arm: 42 * 0.05 = 2.1.
  pat <- list(treated = 0.05, coef = c(age = 1))
  expect_warning(fs_plant(d, confounding = pat, seed = 1L),
    "level \"b\" has 42 rows and needs 6", fixed = TRUE)
})


# In a study -------------------------------------------------------------------

test_that("a level rare in the real table is named on reading", {
  d <- pattern_table()
  d$edu <- as.character(d$edu)
  d$edu[1:4] <- "none"
  d$quit[1:4] <- c(0, 0, 1, 1)
  expect_warning(fs_confounding(d, "quit", "gain"),
    "fs_confounding(): rare factor levels: `edu` level \"none\" has 4 rows",
    fixed = TRUE)
  d$quit[1:4] <- 0
  expect_warning(fs_confounding(d, "quit", "gain"), "none of them in one arm")
})

test_that("fs_grid() takes a pattern as one value and a list as several", {
  x <- cbind(a = sin(1:50), b = cos(1:50))
  one <- list(difference = c(a = 0.2), coef = c(a = 1))
  two <- list(difference = c(a = 0.6), coef = c(a = 1))
  expect_identical(nrow(fs_grid(fs_plant, x = x, effect = 1,
    confounding = one)), 1L)
  expect_identical(nrow(fs_grid(fs_plant, x = x, effect = 1,
    confounding = list(one, two))), 2L)
  expect_identical(nrow(fs_grid(fs_plant, x = x, effect = 1,
    confounding = list(weak = one, strong = two))), 2L)
  study <- fs_study(aims = "Adjust or not.",
    data = fs_grid(fs_plant, x = x, effect = 1, confounding = two),
    methods = "marginal_bh", target = "effect", references = c("none", "all"),
    n_sim = 3L, seed = 5L)
  run <- fs_run(study)
  expect_setequal(run$performance$arm, c("none", "all"))
})
