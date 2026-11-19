# Hierarchical interaction methods (glinternet, hierNet) and iterative sure
# independence screening (SIS), checked against direct calls to each backend.

wbi_sim <- function(family = "gaussian", n = 150L, p = 10L) {
  fs_design(n = n, p = p, n_true = 3L, r2 = 0.5, family = family,
    seed = 11L)$problem
}

wbi_quiet <- function(expr) {
  utils::capture.output(val <- expr)
  val
}

test_that("glinternet matches a direct glinternet.cv call", {
  skip_if_not_installed("glinternet")
  pr <- wbi_sim()
  res <- fs_select(pr, .fs_method_glinternet(), seed = 7L)
  set.seed(7L)
  fit <- wbi_quiet(glinternet::glinternet.cv(pr$x, pr$y,
    numLevels = rep(1, 10), nFolds = 5))
  eff <- stats::coef(fit, lambdaType = "lambdaHat1Std")
  main <- eff$mainEffects$cont
  prs <- eff$interactions$contcont
  sel <- sort(unique(c(main, as.vector(prs))))
  est <- numeric(10L)
  est[main] <- unlist(eff$mainEffectsCoef$cont)
  expect_identical(res$status, "selected")
  expect_identical(res$selected, as.integer(sel))
  expect_equal(res$estimates, est)
})

test_that("hierNet matches a direct hierNet.path and hierNet.cv call", {
  skip_if_not_installed("hierNet")
  pr <- wbi_sim()
  res <- fs_select(pr, .fs_method_hiernet(), seed = 7L)
  set.seed(7L)
  path <- NULL
  cv <- NULL
  utils::capture.output({
    path <- hierNet::hierNet.path(pr$x, pr$y, diagonal = FALSE,
      strong = FALSE)
    cv <- hierNet::hierNet.cv(path, pr$x, pr$y, nfolds = 5)
  })
  i <- which(path$lamlist == cv$lamhat.1se)
  main <- unname((path$bp[, i] - path$bn[, i]) / path$sx)
  th <- path$th[, , i]
  in_pair <- which(rowSums(th != 0) + colSums(th != 0) > 0)
  expect_identical(res$status, "selected")
  expect_identical(res$selected, as.integer(sort(union(which(main != 0),
    in_pair))))
  expect_equal(res$estimates, main)
})

test_that("SIS matches a direct SIS call under the seed the runner draws", {
  skip_if_not_installed("SIS")
  # SIS::SIS() switches the generator to L'Ecuyer-CMRG; hand the caller's
  # generator and stream back when this test ends.
  withr::local_preserve_seed()
  pr <- wbi_sim()
  res <- fs_select(pr, .fs_method_sis(), seed = 7L)
  set.seed(7L)
  seed <- sample.int(.Machine$integer.max, 1L)
  fit <- wbi_quiet(SIS::SIS(pr$x, pr$y, family = "gaussian",
    penalty = "SCAD", tune = "bic", iter = TRUE, parallel = FALSE,
    seed = seed))
  est <- numeric(10L)
  est[fit$ix] <- unname(fit$coef.est)[-1L]
  expect_identical(res$status, "selected")
  expect_identical(res$selected, sort(as.integer(fit$ix)))
  expect_equal(res$estimates, est)
  expect_equal(res$scores, abs(est))
})

test_that("a run is reproducible under one seed", {
  skip_if_not_installed("SIS")
  pr <- wbi_sim()
  a <- fs_select(pr, .fs_method_sis(), varISIS = "aggr", seed = 3L)
  b <- fs_select(pr, .fs_method_sis(), varISIS = "aggr", seed = 3L)
  expect_identical(a$selected, b$selected)
  expect_equal(a$estimates, b$estimates)
})

test_that("tuning values are validated, each naming its argument", {
  skip_if_not_installed("glinternet")
  skip_if_not_installed("hierNet")
  skip_if_not_installed("SIS")
  pr <- wbi_sim(n = 60L, p = 5L)
  gl <- .fs_method_glinternet()
  hn <- .fs_method_hiernet()
  sis <- .fs_method_sis()
  expect_error(fs_select(pr, gl, rule = "best"), "rule")
  expect_error(fs_select(pr, gl, nFolds = 1), "nFolds")
  expect_error(fs_select(pr, gl, nFolds = 2.5), "nFolds")
  expect_error(fs_select(pr, hn, rule = 1), "rule")
  expect_error(fs_select(pr, hn, nfolds = 1000), "nfolds")
  expect_error(fs_select(pr, hn, strong = "yes"), "strong")
  expect_error(fs_select(pr, hn, diagonal = NA), "diagonal")
  expect_error(fs_select(pr, sis, penalty = "ridge"), "penalty")
  expect_error(fs_select(pr, sis, tune = "gcv"), "tune")
  expect_error(fs_select(pr, sis, iter = "yes"), "iter")
  expect_error(fs_select(pr, sis, varISIS = "wild"), "varISIS")
})

test_that("each declared family runs and returns a selection", {
  skip_if_not_installed("glinternet")
  skip_if_not_installed("hierNet")
  skip_if_not_installed("SIS")
  for (m in list(.fs_method_glinternet(), .fs_method_hiernet(),
      .fs_method_sis())) {
    for (fam in m$families) {
      pr <- wbi_sim(family = fam, n = 200L, p = 8L)
      res <- fs_select(pr, m, seed = 1L)
      expect_identical(res$status, "selected", label = paste(m$id, fam))
      expect_length(res$scores, 8L)
      expect_length(res$estimates, 8L)
    }
  }
})

test_that("an interaction-only signal: do glinternet and hierNet find columns 1 and 2", {
  skip_if_not_installed("glinternet")
  skip_if_not_installed("hierNet")
  set.seed(21L)
  x <- matrix(stats::rnorm(300L * 10L), 300L, 10L)
  colnames(x) <- paste0("X", 1:10)
  y <- 2 * x[, 1] * x[, 2] + stats::rnorm(300L, sd = 0.5)
  pr <- fs_problem(y = y, x = x, family = "gaussian")
  for (m in list(.fs_method_glinternet(), .fs_method_hiernet())) {
    res <- fs_select(pr, m, seed = 5L)
    expect_identical(res$status, "selected", label = m$id)
    expect_true(all(1:2 %in% res$selected), label = m$id)
    expect_true(all(res$scores[1:2] > max(res$scores[-(1:2)])),
      label = paste(m$id, "scores rank columns 1 and 2 first"))
  }
})
