# Data frames in fs_implant() and fs_plant().

table_frame <- function(n = 60L) {
  i <- seq_len(n)
  data.frame(
    a = sin(i * 1.3),
    b = cos(i * 0.7),
    topo = factor(rep(c("E", "HT", "LO", "W"), length.out = n)),
    yield = sin(i * 0.4) + cos(i * 2.9),
    rep = factor(rep(seq_len(6L), each = n / 6L)),
    dose = rep(c(0, 40, 80, 120), length.out = n)
  )
}

test_that("a factor column becomes one block of treatment-contrast indicators", {
  d <- table_frame()[c("a", "b", "topo")]
  sim <- fs_implant(d, n_true = 1L, seed = 1L)
  expect_identical(colnames(sim$problem$x),
    c("a", "b", "topoHT", "topoLO", "topoW"))
  expect_identical(sim$problem$meta$block, c(1L, 2L, 3L, 3L, 3L))
  expect_identical(unname(sim$problem$x[, "topoLO"]),
    as.numeric(d$topo == "LO"))
  expect_identical(sim$truth$sources,
    c(a = "a", b = "b", topoHT = "topo", topoLO = "topo", topoW = "topo"))
})

test_that("characters and logicals expand, and unused levels are dropped", {
  d <- table_frame()[c("a", "topo")]
  d$site <- as.character(d$topo)
  d$wet <- d$a > 0
  d$topo <- factor(d$topo, levels = c("E", "HT", "LO", "W", "unused"))
  sim <- fs_implant(d, n_true = 1L, seed = 1L)
  expect_identical(colnames(sim$problem$x), c("a", "topoHT", "topoLO",
    "topoW", "siteHT", "siteLO", "siteW", "wetTRUE"))
  expect_identical(sim$problem$meta$block, c(1L, 2L, 2L, 2L, 3L, 3L, 3L, 4L))
})

test_that("the contrasts do not depend on options(contrasts)", {
  d <- table_frame()[c("a", "topo")]
  a <- fs_implant(d, n_true = 1L, seed = 1L)
  withr::local_options(contrasts = c("contr.sum", "contr.poly"))
  b <- fs_implant(d, n_true = 1L, seed = 1L)
  expect_identical(a$problem$x, b$problem$x)
})

test_that("a numeric data frame gives the draw of its matrix", {
  d <- table_frame()[c("a", "b", "yield")]
  m <- as.matrix(d)
  expect_identical(fs_implant(d, n_true = 2L, seed = 3L),
    fs_implant(m, n_true = 2L, seed = 3L))
  x <- as.matrix(d[c("a", "b")])
  dose <- table_frame()$dose
  drawn <- c("problem", "truth")
  expect_identical(
    fs_plant(d[c("a", "b")], dose, effect = 0.5, seed = 3L)[drawn],
    fs_plant(x, dose, effect = 0.5, seed = 3L)[drawn])
})

test_that("y, groups and treatment may name columns, which leave x", {
  d <- table_frame()
  by_name <- fs_implant(d[c("a", "b", "yield", "rep")], y = "yield",
    groups = "rep", n_true = 1L, seed = 2L)
  by_value <- fs_implant(d[c("a", "b")], y = d$yield, groups = d$rep,
    n_true = 1L, seed = 2L)
  expect_identical(by_name, by_value)
  expect_identical(colnames(by_name$problem$x), c("a", "b"))

  by_name <- fs_plant(d[c("a", "topo", "dose", "rep")], treatment = "dose",
    groups = "rep", effect = 0.4, shape = "optimum", r2_group = 0.2,
    seed = 4L)
  by_value <- fs_plant(d[c("a", "topo")], treatment = d$dose,
    groups = d$rep, effect = 0.4, shape = "optimum", r2_group = 0.2,
    seed = 4L)
  drawn <- c("problem", "truth")
  expect_identical(by_name[drawn], by_value[drawn])
  expect_identical(unname(by_name$table$names), c("dose", "rep"))
  expect_identical(colnames(by_name$problem$x),
    c("a", "topoHT", "topoLO", "topoW"))
  expect_identical(by_name$problem$meta$block, c(1L, 2L, 2L, 2L))
})

test_that("a block per data frame column is expanded with it", {
  d <- table_frame()[c("a", "b", "topo")]
  sim <- fs_implant(d, n_true = 1L, block = c(1L, 1L, 2L), seed = 1L)
  expect_identical(sim$problem$meta$block, c(1L, 1L, 2L, 2L, 2L))
})

test_that("tables that cannot be expanded are refused with the fix", {
  d <- table_frame()[c("a", "topo")]
  expect_error(fs_implant(d, y = "yield", seed = 1L),
    "names no column of `x`")
  d_na <- d
  d_na$topo[3L] <- NA
  expect_error(fs_implant(d_na, n_true = 1L, seed = 1L),
    "column `topo` of `x` has missing values. Remove or impute")
  d_na$a[5L] <- NA
  expect_error(fs_implant(d_na, n_true = 1L, seed = 1L),
    "columns `a`, `topo` of `x` have missing values")
  d_one <- d
  d_one$flat <- "same"
  expect_error(fs_implant(d_one, n_true = 1L, seed = 1L),
    "`flat` of `x` has one level")
  d_date <- d
  d_date$day <- as.Date("2026-01-01") + seq_len(nrow(d))
  expect_error(fs_implant(d_date, n_true = 1L, seed = 1L),
    "class Date. Give it as a number or a factor")
  expect_error(fs_implant(d, n_true = 1L, block = 1L, seed = 1L),
    "one block to each column of the data frame")
})
