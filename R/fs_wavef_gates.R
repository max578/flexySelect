# fs_wavef_gates.R -- stochastic gates (STG) and hard-concrete L0 gates:
# selection by a gate on each column of a generalised linear model, the
# gates trained with the coefficients by gradient descent on the loss plus
# a penalty on the expected number of open gates. Native torch code; no
# backend beyond torch.
#
# Yamada, Y., Lindenbaum, O., Negahban, S. and Kluger, Y. Feature selection
# using stochastic gates. arXiv:1810.04247v7 [cs.LG], 26 July 2020.
# Louizos, C., Welling, M. and Kingma, D.P. Learning sparse neural networks
# through L0 regularization. Published as a conference paper at ICLR 2018;
# arXiv:1712.01312v2 [stat.ML], 22 June 2018.
# (Both references as printed on the first page of the papers.)
#
# Backend read: torch 0.17.0 (torch::optim_adam, torch::torch_manual_seed,
# torch::nnf_binary_cross_entropy_with_logits).
#
# Model. The linear predictor is b + sum_d x_d * z_d * theta_d, the gated
# linear model of Yamada et al. (section 8, their equation 9 with the noise
# kept) and of Louizos et al. (equation 2, theta = theta-tilde * z). No
# hidden layer: the method selects main effects on the linear-predictor
# scale, which is what the package scores.
#
# Gates. STG (Yamada et al., section 3.1): z = min(1, max(0, mu + e)), e
# drawn from N(0, sigma^2), sigma fixed (0.5, their supplement S3); the
# expected number of open gates is sum Phi(mu / sigma) (S3), and after
# training z-hat = min(1, max(0, mu)) (section 3.1). Hard concrete (Louizos
# et al., section 2.2, equations 10 to 13): u from U(0, 1), s =
# Sigmoid((log u - log(1 - u) + log alpha) / beta), s-bar = s (zeta -
# gamma) + gamma, z = min(1, max(0, s-bar)); the expected number of open
# gates is sum Sigmoid(log alpha - beta log(-gamma / zeta)) (equation 12),
# and z-hat = min(1, max(0, Sigmoid(log alpha) (zeta - gamma) + gamma))
# (equation 13). Defaults beta = 2/3, gamma = -0.1, zeta = 1.1 are those of
# their section 4. A column is selected when its z-hat is above zero.
#
# Initial values. STG: mu = 0.5 (Yamada et al., algorithm 1). Hard concrete:
# log alpha from N(0, 0.01^2) (Louizos et al., section 4, with the mean at
# which alpha / (alpha + 1) is one half). Coefficients from N(0, 0.1^2)
# (Yamada et al., S7.5), the intercept at the null fit.
#
# Loss and penalty. The objective is the mean negative log-likelihood per
# observation plus lambda times the expected number of open gates, one
# Monte Carlo draw of the gates per step (Yamada et al., S7.5: K = 1;
# Louizos et al., section 4: one sample per minibatch); every step uses all
# rows. For a Gaussian response the variance is profiled out, so the loss
# is half the log of the mean squared residual; for a binomial response it
# is the mean binary cross-entropy. Louizos et al. (section 2) note that AIC
# and BIC are the L0 penalty at particular values of lambda: on this scale
# BIC is lambda = log(n) / (2 n) and AIC is lambda = 1 / n. `lambda =
# "bic"` (default) and `"aic"` take those values; a positive number is used
# as given. The papers choose lambda on a validation set; the information
# criterion avoids a refit per candidate.
#
# Optimiser. Adam (as in Louizos et al., section 4.1) with learning rate
# `learning_rate` for `epochs` full-batch steps. Columns of x are
# standardised and a Gaussian response is centred and scaled before
# fitting; estimates are mapped back to the original scale.
#
# Randomness. The torch generator is seeded from R's stream
# (torch_manual_seed() of one draw of sample.int()), so a run under
# fs_select(seed =) repeats exactly.
#
# Scores are the probability that each gate is open at the trained
# parameters, P(z > 0) (Phi(mu / sigma) for STG, equation 12 for the hard
# concrete): a ranking, not a posterior probability. Estimates are theta *
# z-hat on the original scale of x, zero for columns not selected.
# `converged` is FALSE when a gate's probability was still moving over the
# last fifth of the steps (.fs_gates_settled()), as after too few `epochs`.

#' The stochastic-gates method
#' @noRd
#' @keywords internal
.fs_method_stg <- function() {
  fs_method(
    id = "stg",
    name = "Stochastic gates (Gaussian-based relaxed L0)",
    run = .fs_run_stg,
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "ranking",
    backend = "torch",
    tuning = list(lambda = "bic", sigma = 0.5, epochs = 2000L,
      learning_rate = 0.05),
    maturity = "established"
  )
}


#' The hard-concrete L0 gates method
#' @noRd
#' @keywords internal
.fs_method_l0_hard_concrete <- function() {
  fs_method(
    id = "l0_hard_concrete",
    name = "Hard-concrete L0 gates",
    run = .fs_run_l0_hard_concrete,
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "ranking",
    backend = "torch",
    tuning = list(lambda = "bic", beta = 2 / 3, gamma = -0.1, zeta = 1.1,
      epochs = 2000L, learning_rate = 0.05),
    maturity = "established"
  )
}


#' Run stochastic gates
#' @noRd
#' @keywords internal
.fs_run_stg <- function(problem, tuning) {
  sigma <- tuning$sigma
  if (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) ||
      sigma <= 0) {
    stop(call. = FALSE, "`sigma` must be a single positive number.")
  }
  .fs_gates_run(problem, tuning, list(gate = "stg", sigma = sigma))
}


#' Run hard-concrete L0 gates
#' @noRd
#' @keywords internal
.fs_run_l0_hard_concrete <- function(problem, tuning) {
  beta <- tuning$beta
  if (!is.numeric(beta) || length(beta) != 1L || !is.finite(beta) ||
      beta <= 0) {
    stop(call. = FALSE, "`beta` must be a single positive number.")
  }
  gamma <- tuning$gamma
  if (!is.numeric(gamma) || length(gamma) != 1L || !is.finite(gamma) ||
      gamma >= 0) {
    stop(call. = FALSE, "`gamma` must be a single negative number.")
  }
  zeta <- tuning$zeta
  if (!is.numeric(zeta) || length(zeta) != 1L || !is.finite(zeta) ||
      zeta <= 1) {
    stop(call. = FALSE, "`zeta` must be a single number above 1.")
  }
  .fs_gates_run(problem, tuning,
    list(gate = "hard_concrete", beta = beta, gamma = gamma, zeta = zeta))
}


#' Shared runner: check the common tuning, fit, map back to the data scale
#' @noRd
#' @keywords internal
.fs_gates_run <- function(problem, tuning, gate) {
  # Common tuning ------------------------------------------------------------
  n <- length(problem$y)
  lambda <- tuning$lambda
  if (identical(lambda, "bic")) {
    lambda <- log(n) / (2 * n)
  } else if (identical(lambda, "aic")) {
    lambda <- 1 / n
  } else if (!is.numeric(lambda) || length(lambda) != 1L ||
      !is.finite(lambda) || lambda < 0) {
    stop(call. = FALSE, "`lambda` must be \"bic\", \"aic\" or a single ",
      "non-negative number.")
  }
  epochs <- tuning$epochs
  if (!is.numeric(epochs) || length(epochs) != 1L || !is.finite(epochs) ||
      epochs < 1 || epochs != round(epochs)) {
    stop(call. = FALSE, "`epochs` must be a whole number of at least 1.")
  }
  lr <- tuning$learning_rate
  if (!is.numeric(lr) || length(lr) != 1L || !is.finite(lr) || lr <= 0) {
    stop(call. = FALSE, "`learning_rate` must be a single positive number.")
  }

  # Standardise, fit, map back -------------------------------------------------
  sx <- apply(problem$x, 2L, stats::sd)
  if (any(sx == 0)) {
    stop(call. = FALSE, "A column of `x` is constant, so it cannot be ",
      "standardised.")
  }
  x <- sweep(sweep(problem$x, 2L, colMeans(problem$x)), 2L, sx, "/")
  gaussian <- problem$family == "gaussian"
  sy <- if (gaussian) stats::sd(problem$y) else 1
  y <- if (gaussian) (problem$y - mean(problem$y)) / sy else problem$y

  fit <- .fs_gates_fit(x, y, problem$family, gate, lambda,
    as.integer(epochs), lr)
  # z-hat is zero for a closed gate, so its estimate is zero already
  est <- fit$theta * fit$z_hat * sy / sx
  list(selected = which(fit$z_hat > 0), scores = fit$open_prob,
    score_type = "ranking", estimates = unname(est),
    converged = fit$settled)
}


#' The number of last training steps the stopping check looks at
#'
#' A fifth of the steps, and at least 100.
#' @noRd
#' @keywords internal
.fs_gates_window <- function(epochs) {
  max(100L, as.integer(ceiling(epochs / 5)))
}


#' Whether the gates had stopped moving when training ended
#'
#' `trace` holds the score of every gate at each step of the last window, one
#' row per step. Training runs for a fixed number of steps and the gradient
#' is noisy, so the check compares each gate's mean score over the first and
#' the second half of the window: training has settled when no mean moved by
#' more than `tol`. A run shorter than two windows has not.
#' @noRd
#' @keywords internal
.fs_gates_settled <- function(trace, epochs, tol = 0.05) {
  window <- .fs_gates_window(epochs)
  if (epochs < 2L * window || anyNA(trace)) {
    return(FALSE)
  }
  early <- seq_len(window %/% 2L)
  moved <- colMeans(trace[-early, , drop = FALSE]) -
    colMeans(trace[early, , drop = FALSE])
  all(abs(moved) <= tol)
}


#' Train the gated model; return theta, z-hat and P(z > 0) as R vectors, and
#' whether the gates had settled
#' @noRd
#' @keywords internal
.fs_gates_fit <- function(x, y, family, gate, lambda, epochs, lr) {
  # Seed from R's stream, data and starting values -----------------------------
  torch::torch_manual_seed(sample.int(.Machine$integer.max, 1L))
  p <- ncol(x)
  f64 <- torch::torch_float64()
  xt <- torch::torch_tensor(unname(x), dtype = f64)
  yt <- torch::torch_tensor(as.numeric(y), dtype = f64)
  b0 <- if (family == "gaussian") 0 else stats::qlogis(mean(y))
  b <- torch::torch_tensor(b0, dtype = f64, requires_grad = TRUE)
  theta <- (torch::torch_randn(p, dtype = f64) * 0.1)$requires_grad_(TRUE)
  par <- if (gate$gate == "stg") {
    torch::torch_full(p, 0.5, dtype = f64)
  } else {
    torch::torch_randn(p, dtype = f64) * 0.01
  }
  par$requires_grad_(TRUE)

  # Full-batch Adam steps, one draw of the gates each --------------------------
  opt <- torch::optim_adam(list(b, theta, par), lr = lr)
  watched <- epochs - .fs_gates_window(epochs)
  trace <- list()
  for (step in seq_len(epochs)) {
    opt$zero_grad()
    noise <- .fs_gates_noise(p, gate)
    loss <- .fs_gates_objective(b, theta, par, xt, yt, family, gate, noise,
      lambda)
    loss$backward()
    opt$step()
    if (step > watched) {
      trace[[length(trace) + 1L]] <- as.numeric(
        .fs_gates_open_prob(par$detach(), gate))
    }
  }

  # The gates with the noise removed -------------------------------------------
  torch::with_no_grad({
    z_hat <- .fs_gates_point(par, gate)
    open <- .fs_gates_open_prob(par, gate)
  })
  list(theta = as.numeric(theta$detach()), z_hat = as.numeric(z_hat),
    open_prob = as.numeric(open),
    settled = .fs_gates_settled(do.call(rbind, trace), epochs))
}


#' One draw of the gate noise: N(0, 1) for STG, U(0, 1) for the hard concrete
#' @noRd
#' @keywords internal
.fs_gates_noise <- function(p, gate) {
  f64 <- torch::torch_float64()
  if (gate$gate == "stg") {
    torch::torch_randn(p, dtype = f64)
  } else {
    # kept inside (0, 1) so the logit of u is finite
    torch::torch_clamp(torch::torch_rand(p, dtype = f64), 1e-6, 1 - 1e-6)
  }
}


#' Gate values from their parameters and one draw of the noise
#' @noRd
#' @keywords internal
.fs_gates_sample <- function(par, gate, noise) {
  if (gate$gate == "stg") {
    s <- par + gate$sigma * noise
  } else {
    s <- torch::torch_sigmoid(
      (torch::torch_log(noise) - torch::torch_log(1 - noise) + par) /
        gate$beta) * (gate$zeta - gate$gamma) + gate$gamma
  }
  torch::torch_clamp(s, 0, 1)
}


#' The gates after training, with the noise removed
#' @noRd
#' @keywords internal
.fs_gates_point <- function(par, gate) {
  if (gate$gate == "stg") {
    s <- par
  } else {
    s <- torch::torch_sigmoid(par) * (gate$zeta - gate$gamma) + gate$gamma
  }
  torch::torch_clamp(s, 0, 1)
}


#' Probability that each gate is open, P(z > 0), in closed form
#' @noRd
#' @keywords internal
.fs_gates_open_prob <- function(par, gate) {
  if (gate$gate == "stg") {
    (1 + torch::torch_erf(par / (gate$sigma * sqrt(2)))) * 0.5
  } else {
    torch::torch_sigmoid(par - gate$beta * log(-gate$gamma / gate$zeta))
  }
}


#' The objective at one draw of the gates: mean loss + lambda E||z||_0
#' @noRd
#' @keywords internal
.fs_gates_objective <- function(
  b,
  theta,
  par,
  xt,
  yt,
  family,
  gate,
  noise,
  lambda
) {
  z <- .fs_gates_sample(par, gate, noise)
  eta <- torch::torch_matmul(xt, theta * z) + b
  loss <- if (family == "gaussian") {
    torch::torch_log(torch::torch_mean((yt - eta)^2)) * 0.5
  } else {
    torch::nnf_binary_cross_entropy_with_logits(eta, yt)
  }
  # an R number on the left of a zero-dimensional tensor makes the result
  # single precision in torch 0.17.0, so every constant is on the right
  loss + torch::torch_sum(.fs_gates_open_prob(par, gate)) * lambda
}
