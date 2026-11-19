# Leader check on layer 3 (brief section 4, check 2): a clone whose method
# labels are shuffled carries no transfer, so d must sit near 1; the same
# clone with its labels intact must give d = 0.

transfer_obs <- function(values, methods) {
  data.frame(
    observable = rep(colnames(values), each = nrow(values)),
    method = rep(methods, times = ncol(values)),
    value = as.vector(values),
    stringsAsFactors = FALSE
  )
}

test_that("shuffled method labels on the clone push d to about 1", {
  set.seed(20L)
  methods <- paste0("m", seq_len(8L))
  values <- matrix(stats::rnorm(8L * 5L), 8L, 5L,
    dimnames = list(NULL, paste0("obs", seq_len(5L))))
  real <- transfer_obs(values, methods)
  same <- .fs_transfer_distance(.fs_transfer_tau(real, real))
  expect_equal(same, 0)
  d <- vapply(seq_len(500L), function(i1) {
    clone <- transfer_obs(values, sample(methods))
    .fs_transfer_distance(.fs_transfer_tau(real, clone))
  }, numeric(1L))
  # Under random labels each tau has mean 0, so d has mean 1; 500 draws of
  # a mean over five taus put the Monte Carlo SE near 0.01.
  expect_lt(abs(mean(d) - 1), 0.05)
  expect_gt(stats::quantile(d, 0.05), 0.5)
})
