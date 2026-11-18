# The tests call flexyBayes's exported functions as a user does.
# Under load_all() the helpers live in package:flexySelect, whose lookup only
# reaches packages attached below it, so flexyBayes is attached there.
local({
  pos <- match("package:flexySelect", search())
  suppressPackageStartupMessages(
    library(flexyBayes, pos = if (is.na(pos)) 2L else pos + 1L)
  )
})
