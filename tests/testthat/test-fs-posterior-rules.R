# The rules that turn a posterior into a selected set, checked against
# closed forms worked by hand.

test_that("the median probability model keeps inclusion probabilities of a half or more", {
  pip <- c(0.9, 0.5, 0.49, 0, 1)
  expect_identical(.fs_posterior_set("median", pip = pip), c(1L, 2L, 5L))
  expect_identical(.fs_posterior_set("median", pip = rep(0.1, 3L)),
    integer(0L))
})

test_that("the credible-interval rule keeps intervals that exclude zero", {
  draws <- cbind(
    a = seq(1, 2, length.out = 101L),     # all positive
    b = seq(-1, 1, length.out = 101L),    # straddles zero
    c = seq(-3, -0.5, length.out = 101L), # all negative
    d = c(rep(-1, 2L), seq(0.1, 1, length.out = 99L)) # 2 of 101 below zero
  )
  expect_identical(.fs_posterior_set("credible", draws = draws, level = 0.95),
    c(1L, 3L, 4L))
  # type-7 quantiles: at 0.95 the 2.5% point of d lies between its 3rd and
  # 4th draws (both positive); at 0.99 the 0.5% point is between the 1st and
  # 2nd (both -1), so its interval holds zero
  expect_identical(.fs_posterior_set("credible", draws = draws, level = 0.99),
    c(1L, 3L))
})

test_that("Bayesian FDR takes the largest top set whose mean null probability is within q", {
  pip <- c(0.99, 0.95, 0.9, 0.6, 0.2)
  # sorted null probabilities 0.01, 0.05, 0.1, 0.4, 0.8; running means
  # 0.01, 0.03, 0.0533, 0.14, 0.272
  expect_identical(.fs_posterior_set("bfdr", pip = pip, q = 0.1), 1:3)
  expect_identical(.fs_posterior_set("bfdr", pip = pip, q = 0.15), 1:4)
  expect_identical(.fs_posterior_set("bfdr", pip = pip, q = 0.005),
    integer(0L))
  # order of the columns does not matter
  expect_identical(.fs_posterior_set("bfdr", pip = rev(pip), q = 0.1), 3:5)
})

test_that("SAVS matches equation 2 of Ray and Bhattacharya", {
  x <- cbind(c(1, 1, 1, 1), c(2, 0, 0, 0), c(0.5, 0.5, 0, 0))
  # squared norms 4, 4, 0.5
  beta <- c(0.8, -0.4, 2)
  # |b| * ||x||^2 against mu = 1 / b^2:
  # 3.2 vs 1.5625 -> kept; 1.6 vs 6.25 -> zero; 1.0 vs 0.25 -> kept
  est <- .fs_savs(beta, x)
  expect_equal(est, c((3.2 - 1.5625) / 4, 0, (1 - 0.25) / 0.5))
  # the rule reads equation 2 on columns centred and scaled to squared norm
  # 4: the first is constant, the others have sd 0.866 and 0.25, and
  # |b sd|^3 against 1 / 4 is 41.6 and 1.95, then 0.042 and 0.125
  expect_identical(.fs_posterior_set("savs", beta = c(0.8, -4, 5), x = x),
    c(2L, 3L))
  expect_identical(.fs_posterior_set("savs", beta = beta, x = x),
    integer(0L))
  expect_identical(.fs_savs(c(0, 1, 1), x)[[1L]], 0)
})

test_that("a rule given the wrong inputs stops with a message naming them", {
  expect_error(.fs_posterior_set("median"), "`pip`")
  expect_error(.fs_posterior_set("credible", pip = 0.5), "`draws`")
  expect_error(.fs_posterior_set("savs", beta = 1), "`x`")
  expect_error(.fs_posterior_set("bfdr", pip = 1.2), "`pip`")
  expect_error(.fs_posterior_set("lottery", pip = 0.5), "rule")
})
