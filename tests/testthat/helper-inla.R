# INLA's R package can be installed without the binary it runs (r-universe
# macOS oldrel, 0.3.1). Every INLA call then stops with "INLA installation
# error", so the tests that fit INLA, and the helpers that set its threads,
# first check, once per session, that the binary is there. Only that error
# is read as "not here"; any other error is raised again.

inla_state <- new.env(parent = emptyenv())

inla_usable <- function() {
  if (is.null(inla_state$ok)) {
    inla_state$ok <- requireNamespace("INLA", quietly = TRUE) && tryCatch(
      {
        INLA::inla.getOption("inla.call")
        TRUE
      },
      error = function(e) {
        if (!grepl("INLA installation error", conditionMessage(e),
          fixed = TRUE)) {
          stop(e)
        }
        FALSE
      }
    )
  }
  inla_state$ok
}

skip_if_no_inla <- function() {
  skip_if_not_installed("INLA")
  if (!inla_usable()) {
    skip("INLA is installed without its binary")
  }
}
