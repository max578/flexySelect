# fs_wavef_vgate.R -- the variational Bayesian sparsity gate: a selection
# layer x = m * v in front of a feed-forward network, with each gate weight
# v_i given a hierarchical sparse prior and a Gaussian variational posterior,
# fitted natively in torch.
#
# Yan, Q., Fruzangohar, M., Taylor, J., Gong, D., Walter, J., Norman, A.,
#   Shi, J. Q. and Coram, T. (2023) Improved genomic prediction using
#   machine learning with Variational Bayesian sparsity. Plant Methods 19:96.
#   doi:10.1186/s13007-023-01073-3. (Reference as printed on the first page
#   of the paper.)
# Liu, Y., Dong, W., Zhang, L., Gong, D. and Shi, Q. (2019) Variational
#   Bayesian Dropout with a Hierarchical Prior. 2019 IEEE/CVF Conference on
#   Computer Vision and Pattern Recognition (CVPR), 7117-7126 (pages from
#   the paper's page numbers). doi:10.1109/CVPR.2019.00729. (As printed on
#   its first page.) Yan et al. take the prior and the KL term from it.
#
# Torch functions read from torch 0.17.0 (torch_tensor, torch_manual_seed,
# torch_randn, nnf_relu, nnf_binary_cross_entropy_with_logits, optim_adam).
#
# Model (Yan et al., equations (5) to (9)). The gate is x = m * v; the
# prior is v_i ~ N(0, gamma_i), gamma_i ~ U(a, b); the variational
# posterior is q(v_i) = N(mu_i, alpha_i mu_i^2). With the hyperprior's
# delta posterior the KL term is sum_i 0.5 log(1 + 1 / alpha_i) (Liu et
# al., Proposition 3, equation (17)). Yan et al. print the posterior
# variance as alpha_i mu_i; the KL term they use is the one Liu et al.
# derive for alpha_i mu_i^2, so that is the variance used here. The gate
# is sampled with the reparameterisation v = mu + sigma * eps, one draw of
# eps per row and column at each step, with sigma^2 = alpha mu^2 held as
# its logarithm (Liu et al., section 4.1). The prediction module is a
# feed-forward ReLU network (`hidden` units per layer) with an L1 penalty
# `l1` on its weights, the paper's Laplace prior on theta; `hidden = 0`
# makes it a linear predictor.
#
# Where this departs from the paper, and why. (1) Yan et al. fit the mean
# absolute error plus the KL term undivided by n (their equation (9)). That
# weighting depends on the scale of y, so the data term here is the
# expected log-likelihood of the variational lower bound: the Gaussian
# negative log-likelihood with a fitted residual variance, or the binomial
# deviance over two, averaged over rows, plus the KL term over n, which is
# the lower bound divided by n. (2) The paper states that no threshold is
# needed; a gate is kept when its fitted dropout rate alpha/(1 + alpha) is
# below `max_dropout` (0.5 by default, alpha < 1), using the relation
# alpha = p/(1 - p) of Liu et al., section 3.1. (3) The network is small
# (the paper uses layers of 256 and 128 units on thousands of markers) and
# its L1 penalty is larger (see the tuning). Neither paper gives a
# simulation study of selection, so these settings are the package's; the
# method is therefore marked experimental.
#
# Scores are 1/(1 + alpha_i), one minus the fitted dropout rate: larger
# means the column is kept with less noise. They rank columns and are not
# posterior inclusion probabilities. The network has no coefficient per
# column, so no estimates are returned. `converged` is FALSE when a score was
# still moving over the last fifth of the steps (.fs_gates_settled()).
# Columns of x are standardised and a Gaussian response is centred and scaled
# to standard deviation 1.5, because the network starts at a mean of zero and
# a residual standard deviation of one, trains for a fixed number of steps of
# a fixed size, and pays the L1 penalty on weights that grow with the
# response. The value 1.5 is the spread of the simulated responses on which
# the default `l1` was set. On 29 designs drawn afterwards (n = 200, p = 12,
# three true columns, r2 = 0.6) it kept 0.17 null columns on average against
# 0.48 at standard deviation 1 (paired difference 0.31, standard error 0.10),
# and the same true columns. The torch generator is seeded from R's stream,
# so fs_select(seed =) repeats the run.

#' The variational Bayesian sparsity gate method
#' @noRd
#' @keywords internal
.fs_method_vgate <- function() {
  fs_method(
    id = "vgate",
    name = "Variational Bayesian sparsity gate in front of a network",
    run = .fs_run_vgate,
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "ranking",
    backend = "torch",
    # The paper sets l1 (its theta) to 1e-3 on a mean-absolute-error scale
    # with thousands of rows. At a few hundred rows a penalty that small
    # leaves the network free to fit noise columns through the gate. In a
    # trial on simulated designs (n = 200, p = 10 and 20, three true
    # columns) the null gates moved to a high dropout rate from 0.03 for a
    # Gaussian response, while 0.03 shut every gate for a binomial one,
    # whose deviance gives smaller gradients; 0.01 separated them there.
    # So l1 is given per family. lr is larger than the paper's 1e-4
    # because the fit is full batch over 1000 steps.
    tuning = list(hidden = 16L, l1 = c(gaussian = 0.03, binomial = 0.01),
      epochs = 1000L, lr = 0.02,
      max_dropout = 0.5),
    maturity = "experimental"
  )
}


#' Check the vgate tuning values
#' @noRd
#' @keywords internal
.fs_check_vgate_tuning <- function(tuning) {
  h <- tuning$hidden
  if (!is.numeric(h) || length(h) != 1L || !is.finite(h) || h < 0 ||
      h != round(h)) {
    stop(call. = FALSE, "`hidden` must be a whole number of at least 0.")
  }
  l1 <- tuning$l1
  named <- !is.null(names(l1)) &&
    setequal(names(l1), c("gaussian", "binomial"))
  if (!is.numeric(l1) || !(length(l1) == 1L || named) ||
      any(!is.finite(l1)) || any(l1 < 0)) {
    stop(call. = FALSE, "`l1` must be one non-negative number, or one per ",
      "family named \"gaussian\" and \"binomial\".")
  }
  e <- tuning$epochs
  if (!is.numeric(e) || length(e) != 1L || !is.finite(e) || e < 1 ||
      e != round(e)) {
    stop(call. = FALSE, "`epochs` must be a whole number of at least 1.")
  }
  lr <- tuning$lr
  if (!is.numeric(lr) || length(lr) != 1L || !is.finite(lr) || lr <= 0) {
    stop(call. = FALSE, "`lr` must be a single positive number.")
  }
  md <- tuning$max_dropout
  if (!is.numeric(md) || length(md) != 1L || !is.finite(md) || md <= 0 ||
      md >= 1) {
    stop(call. = FALSE, "`max_dropout` must be a number in (0, 1).")
  }
  invisible(tuning)
}


#' Run the gate: fit, then keep the columns with a low dropout rate
#' @noRd
#' @keywords internal
.fs_run_vgate <- function(problem, tuning) {
  .fs_check_vgate_tuning(tuning)
  sx <- apply(problem$x, 2L, stats::sd)
  if (any(sx == 0)) {
    stop(call. = FALSE, "A column of `x` is constant, so it cannot be ",
      "standardised.")
  }
  x <- sweep(sweep(problem$x, 2L, colMeans(problem$x)), 2L, sx, "/")
  torch::torch_manual_seed(sample.int(.Machine$integer.max, 1L))
  y <- as.numeric(.fs_d_standardise_y(problem))
  if (problem$family == "gaussian") {
    y <- 1.5 * y
  }
  fit <- .fs_vgate_fit(x, y, problem$family,
    hidden = tuning$hidden, l1 = .fs_vgate_l1(tuning$l1, problem$family),
    epochs = tuning$epochs,
    lr = tuning$lr)
  dropout <- fit$alpha / (1 + fit$alpha)
  list(selected = which(dropout < tuning$max_dropout),
    scores = 1 / (1 + fit$alpha), score_type = "ranking",
    converged = fit$settled)
}


#' The L1 penalty in force for a family
#' @noRd
#' @keywords internal
.fs_vgate_l1 <- function(l1, family) {
  if (length(l1) == 1L) unname(l1) else unname(l1[[family]])
}


#' The KL term of the gate: sum_i 0.5 log(1 + 1 / alpha_i)
#'
#' Liu et al. (2019), Proposition 3 with the optimal gamma of equation (16).
#' `alpha` is a tensor; the result is a scalar tensor.
#' @noRd
#' @keywords internal
.fs_vgate_kl <- function(alpha) {
  0.5 * torch::torch_sum(torch::torch_log1p(1 / alpha))
}


#' Fit the gate and the network; return the fitted mu and alpha, and whether
#' the scores 1 / (1 + alpha) had settled
#' @noRd
#' @keywords internal
.fs_vgate_fit <- function(x, y, family, hidden, l1, epochs, lr) {
  dt <- torch::torch_float64()
  n <- nrow(x)
  p <- ncol(x)
  X <- torch::torch_tensor(unname(x), dtype = dt)
  Y <- torch::torch_tensor(y, dtype = dt)
  uniform <- function(fan_in, ...) {
    (torch::torch_rand(..., dtype = dt) * 2 - 1) / sqrt(fan_in)
  }
  mu <- torch::torch_ones(p, dtype = dt)$requires_grad_(TRUE)
  log_s2 <- torch::torch_full(p, -8, dtype = dt)$requires_grad_(TRUE)
  width <- if (hidden > 0L) hidden else 1L
  W1 <- uniform(p, p, width)$requires_grad_(TRUE)
  b1 <- uniform(p, width)$requires_grad_(TRUE)
  W2 <- uniform(width, width)$requires_grad_(TRUE)
  b2 <- torch::torch_zeros(1L, dtype = dt)$requires_grad_(TRUE)
  log_sd <- torch::torch_zeros(1L, dtype = dt)$requires_grad_(TRUE)
  params <- if (hidden > 0L) {
    list(mu, log_s2, W1, b1, W2, b2, log_sd)
  } else {
    list(mu, log_s2, W1, b2, log_sd)
  }
  weights <- if (hidden > 0L) list(W1, W2) else list(W1)
  predict <- function(G) {
    if (hidden > 0L) {
      torch::nnf_relu(G$matmul(W1) + b1)$matmul(W2) + b2
    } else {
      G$matmul(W1)$squeeze(2L) + b2
    }
  }
  opt <- torch::optim_adam(params, lr = lr)
  watched <- epochs - .fs_gates_window(epochs)
  trace <- list()
  for (e in seq_len(epochs)) {
    opt$zero_grad()
    eps <- torch::torch_randn(n, p, dtype = dt)
    v <- mu + torch::torch_exp(0.5 * log_s2) * eps
    eta <- predict(X * v)
    nll <- if (family == "binomial") {
      torch::nnf_binary_cross_entropy_with_logits(eta, Y)
    } else {
      torch::torch_mean(log_sd + 0.5 * (Y - eta)^2 /
        torch::torch_exp(2 * log_sd))
    }
    alpha <- torch::torch_exp(log_s2) / mu^2
    pen <- Reduce(`+`, lapply(weights, function(w) w$abs()$sum()))
    loss <- nll + .fs_vgate_kl(alpha) / n + l1 * pen
    loss$backward()
    opt$step()
    if (e > watched) {
      trace[[length(trace) + 1L]] <- as.numeric(
        1 / (1 + torch::torch_exp(log_s2$detach()) / mu$detach()^2))
    }
  }
  alpha <- as.numeric((torch::torch_exp(log_s2) / mu^2)$detach())
  list(mu = as.numeric(mu$detach()), alpha = alpha,
    settled = .fs_gates_settled(do.call(rbind, trace), epochs))
}
