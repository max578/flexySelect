# as.data.frame() on an fs_sim: the rows under their own column names.

test_that("a planted data frame comes back with its columns and factors whole", {
  d <- data.frame(dose = rep(c("low", "high"), 20L),
    farm = rep(c("f1", "f2", "f3", "f4"), each = 10L),
    age = sin(1:40), site = factor(rep(c("A", "B", "C", "D"), 10L)))
  sim <- fs_plant(d, "dose", effect = c(yield = 1), groups = "farm",
    r2_group = 0.2, seed = 1L)
  out <- as.data.frame(sim)
  expect_named(out, c("dose", "farm", "age", "site", "yield"))
  expect_identical(out$dose, d$dose)
  expect_identical(as.character(out$farm), d$farm)
  expect_identical(out[c("age", "site")], d[c("age", "site")])
  expect_identical(out$yield, sim$problem$y)
})

test_that("two outcomes give two columns, and a matrix keeps its names", {
  x <- cbind(a = sin(1:30), b = cos(1:30))
  sim <- fs_plant(x, rep(0:1, 15L), effect = c(y1 = 1, y2 = 0), rho = 0.5,
    seed = 1L)
  out <- as.data.frame(sim)
  expect_named(out, c("treatment", "a", "b", "y1", "y2"))
  expect_equal(as.matrix(out[c("a", "b")]), x)
  expect_equal(as.matrix(out[c("y1", "y2")]), sim$truth$causal$y)
})

test_that("a regime gives the names of its nodes", {
  skip_if_not_installed("dagitty")
  sim <- fs_plant(regime = "cinelli_1", n = 30L, seed = 1L)
  out <- as.data.frame(sim)
  expect_named(out, c("X", "Z", "Y"))
  expect_identical(out$X, sim$truth$causal$treatment)
})

test_that("draws without a treatment give predictors and outcome", {
  sim <- fs_design(n = 20L, p = 3L, n_true = 1L, r2 = 0.3, seed = 1L)
  out <- as.data.frame(sim)
  expect_named(out, c(colnames(sim$problem$x), "y"))
  expect_identical(nrow(out), 20L)
})

test_that("a name used twice is refused", {
  d <- data.frame(y = sin(1:20), age = cos(1:20))
  sim <- fs_plant(d, rep(0:1, 10L), effect = 1, seed = 1L)
  expect_error(as.data.frame(sim), "two columns would be named `y`")
  sim <- fs_plant(d, rep(0:1, 10L), effect = c(gain = 1), seed = 1L)
  expect_named(as.data.frame(sim), c("treatment", "y", "age", "gain"))
})

test_that("a column called `treatment` survives a treatment given by value", {
  d <- data.frame(treatment = sin(1:20), age = cos(1:20))
  sim <- fs_plant(d, rep(0:1, 10L), effect = 1, seed = 1L)
  expect_identical(colnames(sim$problem$x), c("treatment", "age"))
  expect_error(as.data.frame(sim), "`treatment`")
})
