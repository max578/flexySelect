# A fold worker keeps the INLA thread plan of the session.

.th_data <- function(seed = 20260926L, n = 120L) {
  set.seed(seed)
  d <- data.frame(
    g = factor(rep(sprintf("g%02d", 1:10), length.out = n)),
    h = factor(rep(c("A", "B", "C"), length.out = n))
  )
  d$y <- 1 + c(0, 0.4, -0.3)[as.integer(d$h)] + stats::rnorm(10L, sd = 0.8)[as.integer(d$g)] +
    stats::rnorm(n, sd = 0.6)
  d$cnt <- stats::rpois(n, exp(0.5 + stats::rnorm(10L, sd = 0.4)[as.integer(d$g)]))
  d
}

.th_fit <- function(d, family = "gaussian", route = "per_row") {
  response <- if (identical(family, "gaussian")) "y" else "cnt"
  fixed <- stats::as.formula(paste(response, "~ h"))
  suppressMessages(suppressWarnings(switch(
    route,
    per_row = flexybayes(fixed, random = ~g, data = d, family = family,
      backend = "inla", aggregate = FALSE, verbose = FALSE),
    aggregated = flexybayes(fixed, random = ~g, data = d, family = family,
      backend = "inla", aggregate = TRUE, verbose = FALSE),
    stream = flexybayes_stream(fixed, random = ~g, source = d, family = family,
      backend = "inla", chunk_rows = 50000, verbose = FALSE)
  )))
}

test_that("a fold worker keeps the caller's INLA plan", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = NULL,
    flexySelect.workers = 4L,
    mc.cores = getOption("mc.cores")
  )
  withr::local_envvar(OMP_NUM_THREADS = NA)
  old <- INLA::inla.getOption("num.threads")
  withr::defer(INLA::inla.setOption(num.threads = old))
  plan <- .fb_sel_worker_plan(22L, provider = "inla")
  skip_if(plan$workers < 2L, "this host runs one worker")
  before <- INLA::inla.getOption("num.threads")
  .fb_sel_pin_worker_threads(plan)
  expect_identical(INLA::inla.getOption("num.threads"), before)
  expect_identical(Sys.getenv("OMP_NUM_THREADS"), as.character(plan$threads_per_worker))
  expect_identical(.th_fit(.th_data())$extras$reproducibility$threads$num_threads, "1:1")
})

