test_that("a development version says on attach that it is experimental", {
  note <- .fs_attach_note(package_version("0.4.1.9000"))
  expect_match(note, "flexySelect 0.4.1.9000", fixed = TRUE)
  expect_match(note, "all exports are experimental", fixed = TRUE)
  local_mocked_bindings(.fs_attach_note = function(version) note)
  expect_message(
    .onAttach(NULL, "flexySelect"),
    "all exports are experimental",
    class = "packageStartupMessage"
  )
  expect_silent(suppressPackageStartupMessages(.onAttach(NULL, "flexySelect")))
})

test_that("a release attaches without a message", {
  expect_null(.fs_attach_note(package_version("0.5.0")))
  local_mocked_bindings(.fs_attach_note = function(version) NULL)
  expect_silent(.onAttach(NULL, "flexySelect"))
})
