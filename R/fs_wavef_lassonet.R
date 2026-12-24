# fs_wavef_lassonet.R -- LassoNet: a residual network whose input layer is
# tied to a lasso on a linear skip layer, fitted natively in torch along a
# path from dense to sparse.
#
# Lemhadri, I., Ruan, F., Abraham, L. and Tibshirani, R. LassoNet: A Neural
#   Network with Feature Sparsity. arXiv:1907.12207v10 [stat.ML], 16 June
#   2021. (Reference as printed on the first page of the paper.)
#
# Torch functions read from torch 0.17.0 (torch_tensor, torch_manual_seed,
# torch_sort, torch_cumsum, torch_cat, torch_argmax, torch_gather,
# torch_minimum, torch_full, torch_arange, torch_stack, nnf_relu,
# nnf_binary_cross_entropy_with_logits, optim_adam, and optim_sgd, whose
# dampening defaults to 0, so the momentum buffer is v = 0.9 v + g).
#
# Model (section 3 of the paper). f(x) = theta' x + g_W(x), with g_W a
# network of one hidden ReLU layer of `hidden` units whose first-layer
# weights W are held to |W_jk| <= M |theta_j| (problem (2) of the paper).
# A column with theta_j = 0 therefore leaves the whole network. With M = 0
# every hidden unit is cut off and the fit is the lasso (section 3.2); the
# lasso-reduction test checks this against glmnet.
#
# Loss. Gaussian: half the mean squared error; binomial: the mean binomial
# deviance over two (cross-entropy with logits). These are the per-row
# losses glmnet minimises, so lambda here is on glmnet's scale.
#
# Algorithm 1 of the paper, full batch. The network is first trained dense
# (lambda = 0) with Adam, as section 5.2 does; then lambda starts at
# `lambda_start` times the lasso's lambda_max and grows by a factor
# (1 + `path_step`) until no column is left. At each lambda, up to `epochs`
# gradient steps with momentum 0.9 (section 5.2) are each followed by the
# hierarchical proximal operator (Algorithm 2, .fs_hier_prox()) on
# (theta, W); the inner loop stops early once no coefficient moves by more
# than `tol`. Warm starts run from dense to sparse (section 4.1).
#
# Choice of lambda. The paper chooses on a validation set (section 5.2):
# a share `val_frac` of rows, drawn from R's stream, is held out; the path
# is fitted on the rest, and the lambda with the smallest held-out loss is
# chosen. Torch's generator is seeded from R's stream, so fs_select(seed =)
# repeats the run.
#
# Scaling. Columns of x are standardised on the training rows, and a Gaussian
# response is centred and scaled there: the step sizes are fixed, so on a
# response with a large spread the weights diverge. lambda is on the
# standardised scale.
#
# Estimates. None are returned. theta is the coefficient of the linear skip
# layer only: with M = 10 the hidden layer carries almost all of a column's
# effect, so theta is a small part of it and often has the other sign, and
# the network part has no coefficient per column.
#
# Scores are the largest lambda at which the column is still active (later
# exit from the dense-to-sparse path means larger). `path` is the support
# at each lambda, dense to sparse, with repeats of the same support dropped.

#' The LassoNet method
#' @noRd
#' @keywords internal
.fs_method_lassonet <- function() {
  fs_method(
    id = "lassonet",
    name = "LassoNet: residual network with a hierarchical lasso",
    run = .fs_run_lassonet,
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "path",
    backend = "torch",
    # M = 10 is the paper's default (section 9 and appendix D.1). The paper
    # varies the hidden width within d/3 to 4d/3; 16 units sit in that range
    # for 12 to 48 columns.
    tuning = list(hidden = 16L, M = 10, lambda_start = 0.1,
      path_step = 0.2, lr = 0.01, epochs = 50L, dense_epochs = 300L,
      tol = 1e-5, val_frac = 0.2),
    maturity = "established"
  )
}


#' Check the LassoNet tuning values
#' @noRd
#' @keywords internal
.fs_check_lassonet_tuning <- function(tuning) {
  count <- function(v, arg, low) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < low ||
        v != round(v)) {
      stop(call. = FALSE, "`", arg, "` must be a whole number of at least ",
        low, ".")
    }
  }
  positive <- function(v, arg, zero_ok = FALSE) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) ||
        v < 0 || (!zero_ok && v == 0)) {
      stop(call. = FALSE, "`", arg, "` must be a single ",
        if (zero_ok) "non-negative" else "positive", " number.")
    }
  }
  count(tuning$hidden, "hidden", 1L)
  positive(tuning$M, "M", zero_ok = TRUE)
  positive(tuning$lambda_start, "lambda_start")
  positive(tuning$path_step, "path_step")
  positive(tuning$lr, "lr")
  count(tuning$epochs, "epochs", 1L)
  count(tuning$dense_epochs, "dense_epochs", 0L)
  positive(tuning$tol, "tol")
  vf <- tuning$val_frac
  if (!is.numeric(vf) || length(vf) != 1L || !is.finite(vf) || vf <= 0 ||
      vf >= 0.5) {
    stop(call. = FALSE, "`val_frac` must be a number in (0, 0.5).")
  }
  invisible(tuning)
}


#' Run LassoNet: dense fit, path to empty, lambda chosen on held-out rows
#' @noRd
#' @keywords internal
.fs_run_lassonet <- function(problem, tuning) {
  .fs_check_lassonet_tuning(tuning)
  n <- length(problem$y)
  p <- ncol(problem$x)
  val <- sort(sample.int(n, max(1L, round(tuning$val_frac * n))))
  train <- setdiff(seq_len(n), val)
  torch::torch_manual_seed(sample.int(.Machine$integer.max, 1L))

  mx <- colMeans(problem$x[train, , drop = FALSE])
  sx <- apply(problem$x[train, , drop = FALSE], 2L, stats::sd)
  if (any(sx == 0)) {
    stop(call. = FALSE, "A column of `x` is constant on the training rows, ",
      "so it cannot be standardised.")
  }
  x <- sweep(sweep(problem$x, 2L, mx), 2L, sx, "/")
  y <- as.numeric(problem$y)
  if (problem$family == "gaussian") {
    sy <- stats::sd(y[train])
    y <- (y - mean(y[train])) / if (isTRUE(sy > 0)) sy else 1
  }

  lambda_max <- .fs_lasso_lambda_max(x[train, , drop = FALSE], y[train])
  fit <- .fs_lassonet_path(x[train, , drop = FALSE], y[train],
    problem$family, hidden = tuning$hidden, M = tuning$M,
    lambda_start = tuning$lambda_start * lambda_max,
    path_step = tuning$path_step, lr = tuning$lr, epochs = tuning$epochs,
    dense_epochs = tuning$dense_epochs, tol = tuning$tol,
    x_val = x[val, , drop = FALSE], y_val = y[val])

  best <- which.min(fit$val_loss)
  active <- fit$theta != 0
  scores <- vapply(seq_len(p), function(j) {
    if (any(active[j, ])) max(fit$lambda[active[j, ]]) else 0
  }, numeric(1L))
  supports <- lapply(seq_along(fit$lambda), function(k) which(active[, k]))
  keep <- c(TRUE, !vapply(seq_along(supports)[-1L], function(k) {
    identical(supports[[k]], supports[[k - 1L]])
  }, logical(1L)))
  list(selected = supports[[best]], scores = scores,
    score_type = "ranking", path = supports[keep])
}


#' The lasso's lambda_max on glmnet's scale: max_j |x_j'(y - mean(y))| / n
#' @noRd
#' @keywords internal
.fs_lasso_lambda_max <- function(x, y) {
  max(abs(crossprod(x, y - mean(y)))) / length(y)
}


#' The hierarchical proximal operator (Algorithm 2 of the paper)
#'
#' Solves, for each feature j separately, min over (b, w) of
#' (1/2)(theta_j - b)^2 + (1/2)||W_j - w||^2 + lambda |b| subject to
#' ||w||_inf <= M |b|. `theta` is a length-d tensor, `W` a d x K tensor
#' (one row per feature). With M = 0 the operator is soft-thresholding of
#' theta and W is set to zero.
#' @noRd
#' @keywords internal
.fs_hier_prox <- function(theta, W, lambda, M) {
  if (M == 0) {
    return(list(theta = torch::torch_sign(theta) *
      torch::nnf_relu(theta$abs() - lambda), W = torch::torch_zeros_like(W)))
  }
  d <- W$size(1L)
  K <- W$size(2L)
  dt <- W$dtype
  sorted <- torch::torch_sort(W$abs(), dim = 2L, descending = TRUE)[[1L]]
  zero <- torch::torch_zeros(d, 1L, dtype = dt)
  cs <- torch::torch_cat(list(zero, torch::torch_cumsum(sorted, dim = 2L)),
    dim = 2L)
  m <- torch::torch_arange(0, K, dtype = dt)$unsqueeze(1L)
  w <- (M / (1 + m * M^2)) *
    torch::nnf_relu(theta$abs()$unsqueeze(2L) + M * cs - lambda)
  upper <- torch::torch_cat(list(torch::torch_full(c(d, 1L), Inf,
    dtype = dt), sorted), dim = 2L)
  lower <- torch::torch_cat(list(sorted, zero), dim = 2L)
  ok <- (lower <= w) & (w <= upper)
  # the first m that satisfies the condition: weight earlier m higher
  rank <- ok$to(dtype = dt) * (K + 1 - m)
  first <- torch::torch_argmax(rank, dim = 2L, keepdim = TRUE)
  wm <- torch::torch_gather(w, 2L, first)
  list(theta = torch::torch_sign(theta) * wm$squeeze(2L) / M,
    W = torch::torch_sign(W) * torch::torch_minimum(W$abs(), wm))
}


#' Whether (theta, W) and the other weights are stationary at lambda
#'
#' The gradients must be in place. The proximal-gradient residual of
#' (theta, W) and the largest gradient of the other weights are compared
#' with `tol`.
#' @noRd
#' @keywords internal
.fs_lassonet_stationary <- function(theta, W, others, step, lam, M, tol) {
  torch::with_no_grad({
    z <- .fs_hier_prox(theta - step * theta$grad, W - step * W$grad,
      step * lam, M)
    resid <- torch::torch_stack(c(list((z$theta - theta)$abs()$max() / step,
      (z$W - W)$abs()$max() / step),
      lapply(others, function(t) t$grad$abs()$max())))
    as.numeric(resid$max()) < tol
  })
}


#' Fit LassoNet along its dense-to-sparse path
#'
#' Returns the lambda values, theta at each (a d x L matrix), the largest
#' |W_jk| over k at each (d x L) and, when held-out rows are given, the
#' held-out loss at each lambda. `lambda` may be given to fit a fixed
#' sequence instead of growing from `lambda_start` until no column is left.
#' @noRd
#' @keywords internal
.fs_lassonet_path <- function(x, y, family, hidden, M, lambda_start = NULL,
                              path_step = NULL, lr, epochs, dense_epochs, tol,
                              x_val = NULL, y_val = NULL, lambda = NULL) {
  dt <- torch::torch_float64()
  d <- ncol(x)
  X <- torch::torch_tensor(unname(x), dtype = dt)
  Y <- torch::torch_tensor(y, dtype = dt)
  init <- function(...) {
    (torch::torch_rand(..., dtype = dt) * 2 - 1) / sqrt(d)
  }
  theta <- init(d)$requires_grad_(TRUE)
  W <- init(d, hidden)$requires_grad_(TRUE)
  b1 <- init(hidden)$requires_grad_(TRUE)
  W2 <- (init(hidden) * sqrt(d) / sqrt(hidden))$requires_grad_(TRUE)
  b0 <- torch::torch_zeros(1L, dtype = dt)$requires_grad_(TRUE)
  params <- list(theta, W, b1, W2, b0)
  predict <- function(Xm) {
    Xm$matmul(theta) + torch::nnf_relu(Xm$matmul(W) + b1)$matmul(W2) + b0
  }
  loss_fn <- function(eta, target) {
    if (family == "binomial") {
      torch::nnf_binary_cross_entropy_with_logits(eta, target)
    } else {
      0.5 * torch::torch_mean((target - eta)^2)
    }
  }

  # Dense fit, no penalty --------------------------------------------------------
  if (dense_epochs > 0L) {
    opt <- torch::optim_adam(params, lr = lr)
    for (e in seq_len(dense_epochs)) {
      opt$zero_grad()
      loss_fn(predict(X), Y)$backward()
      opt$step()
    }
  }
  # The hierarchy holds from the first path point on
  torch::with_no_grad({
    pr <- .fs_hier_prox(theta, W, 0, M)
    theta$copy_(pr$theta)
    W$copy_(pr$W)
  })

  # Path from dense to sparse ---------------------------------------------------
  # Momentum 0.9 as in section 5.2. At a fixed point the update moves by
  # lr / (1 - momentum) times the gradient, so the proximal threshold uses
  # that step: a converged point then solves problem (2) at lambda itself.
  momentum <- 0.9
  step <- lr / (1 - momentum)
  opt <- torch::optim_sgd(params, lr = lr, momentum = momentum)
  Xv <- if (!is.null(x_val)) torch::torch_tensor(unname(x_val), dtype = dt)
  Yv <- if (!is.null(y_val)) torch::torch_tensor(y_val, dtype = dt)
  lam_out <- numeric(0L)
  th_out <- list()
  wmax_out <- list()
  val_out <- numeric(0L)
  k <- 0L
  lam <- if (is.null(lambda)) lambda_start else lambda[[1L]]
  repeat {
    k <- k + 1L
    for (b in seq_len(epochs)) {
      opt$zero_grad()
      loss_fn(predict(X), Y)$backward()
      # Every tenth step, stop when the proximal-gradient map no longer
      # moves (theta, W) and the other weights have no gradient left: a
      # stationary point at lam.
      if (b %% 10L == 1L && .fs_lassonet_stationary(theta, W,
          list(b1, W2, b0), step, lam, M, tol)) {
        break
      }
      opt$step()
      torch::with_no_grad({
        pr <- .fs_hier_prox(theta, W, step * lam, M)
        theta$copy_(pr$theta)
        W$copy_(pr$W)
      })
    }
    th <- as.numeric(theta$detach())
    if (!all(is.finite(th))) {
      stop(call. = FALSE, "The LassoNet weights are no longer finite: ",
        "training diverged. A smaller `lr` may help.")
    }
    lam_out[[k]] <- lam
    th_out[[k]] <- th
    wmax_out[[k]] <- as.numeric(W$detach()$abs()$max(dim = 2L)[[1L]])
    if (!is.null(Xv)) {
      val_out[[k]] <- torch::with_no_grad(
        as.numeric(loss_fn(predict(Xv), Yv)))
    }
    if (is.null(lambda)) {
      if (all(th == 0)) break
      lam <- lam * (1 + path_step)
    } else {
      if (k == length(lambda)) break
      lam <- lambda[[k + 1L]]
    }
  }
  list(lambda = lam_out, theta = do.call(cbind, th_out),
    wmax = do.call(cbind, wmax_out), val_loss = val_out)
}
