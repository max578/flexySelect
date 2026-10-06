# The layout flexybayes(known_variance = ) gives a model, for bases built
# without a fit: each row's variance in a data column, a covariance matrix
# also as each row's index into it, and the record on the model description.
# test-extension-contract.R checks the layout against a fit.
fb_test_known_attach <- function(fb, data, known) {
  term <- list(type = "known_variance", column = "flexybayes_known_variance")
  covariance <- NULL
  if (is.matrix(known) && ncol(known) > 1L) {
    covariance <- (known + t(known)) / 2
    dimnames(covariance) <- NULL
    known <- diag(covariance)
  }
  data$flexybayes_known_variance <- as.numeric(known)
  term$values <- as.numeric(known)
  if (!is.null(covariance)) {
    data$flexybayes_known_row <- seq_len(nrow(data))
    term$matrix <- covariance
    term$row_column <- "flexybayes_known_row"
  }
  fb$addition_terms <- c(fb$addition_terms, list(term))
  list(fb = fb, data = data)
}
