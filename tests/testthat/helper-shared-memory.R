# glmmPen keeps its posterior draws in a shared bigmemory matrix. Where
# shared memory is refused (some sandboxes), a fit blocks for good instead of
# failing, so the tests that fit glmmPen first check, once per session and in
# a separate process with a time limit, that a shared matrix can be made and
# attached.
#
# The fits also take hours: the recorded run of test-fs-wavec-glmmpen.R took
# more than seven. They run only when FLEXYSELECT_RUN_GLMMPEN is "true".

shared_memory_state <- new.env(parent = emptyenv())

skip_if_no_shared_memory <- function() {
  if (!identical(Sys.getenv("FLEXYSELECT_RUN_GLMMPEN"), "true")) {
    skip("FLEXYSELECT_RUN_GLMMPEN != \"true\"; fits of glmmPen take hours")
  }
  if (is.null(shared_memory_state$ok)) {
    shared_memory_state$ok <- requireNamespace("callr", quietly = TRUE) &&
      requireNamespace("bigmemory", quietly = TRUE) &&
      isTRUE(tryCatch(
        callr::r(function() {
          m <- bigmemory::big.matrix(2L, 2L, shared = TRUE)
          m2 <- bigmemory::attach.big.matrix(bigmemory::describe(m))
          m2[1L, 1L] <- 1
          TRUE
        }, timeout = 15),
        callr_timeout_error = function(e) FALSE
      ))
  }
  if (!shared_memory_state$ok) {
    skip("shared memory for bigmemory is not available here")
  }
}
