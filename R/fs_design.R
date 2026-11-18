# fs_design.R -- simulate a selection problem whose truth is known.
#
# fs_design() draws candidate predictors under a stated law, places the true
# predictors, draws their effects, scales the linear predictor to a requested
# share of variance on the linear-predictor scale, and draws the response in
# one of four families. The latent residual variance of each family follows
# Nakagawa, Johnson and Schielzeth (2017): 1 for the Gaussian (by
# convention), pi^2 / 3 for the binomial with logit link, and the lognormal
# approximations log(1 + 1 / mu) for the Poisson and log(1 + 1 / mu + 1 /
# theta) for the negative binomial.

#' Simulate a selection problem with known truth
#'
#' @description
#' Draws a dataset in which the true predictors, their effects and the share
#' of variance they explain are fixed in advance, and returns it together with
#' that truth so that any selector can be scored against it.
#'
#' @details
#' Predictors are drawn under one of four laws: independent standard normal,
#' a first-order autoregression along the column order (`rho` between
#' neighbours), exchangeable blocks of `block_size` columns (`rho` within a
#' block, zero between blocks), or a user covariance `sigma`. With
#' `markers = TRUE` each predictor becomes a 0/1/2 count: two latent copies
#' are drawn under the same law and each is thresholded so that its allele
#' frequency, drawn uniformly between the two values of `maf`, is met.
#'
#' Columns are grouped into consecutive blocks of `block_size` under every
#' law. `support` places the `n_true` true predictors at random, one in each
#' of `n_true` blocks, or all in one block. Effects are equal in size with
#' random signs, or standard normal, before scaling.
#'
#' Signal is stated as variance explained on the linear-predictor scale. With
#' latent residual variance \eqn{\sigma^2_e} for the family, the fixed part
#' is scaled so that its variance over the drawn rows is
#' \eqn{r^2 T}, and the group intercepts have variance \eqn{r^2_g T}, where
#' \eqn{T = \sigma^2_e / (1 - r^2 - r^2_g)}. The same `r2` therefore means
#' the same share of latent variance in every family. For count families the
#' intercept is set so that the mean count is about `count_mean`.
#'
#' The draw is made under `seed` and the caller's random-number state is put
#' back as it was found.
#'
#' @param n Number of rows.
#' @param p Number of candidate predictors.
#' @param predictors Law of the predictors: `"independent"`, `"ar1"`,
#'   `"block"` or `"user"`.
#' @param rho Correlation between neighbouring columns (`"ar1"`, between -1
#'   and 1) or within a block (`"block"`, between 0 and 1). Ignored by the
#'   other laws.
#' @param block_size Number of consecutive columns in a block.
#' @param sigma A `p` by `p` positive-definite correlation matrix, used when
#'   `predictors = "user"`.
#' @param markers If `TRUE`, predictors are 0/1/2 marker counts.
#' @param maf Lower and upper bound of the minor-allele frequencies, each
#'   between 0 and 0.5.
#' @param n_true Number of true predictors. Zero gives a null design and
#'   needs `r2 = 0`.
#' @param support Placement of the true predictors: `"random"`,
#'   `"one_per_block"` or `"within_block"`.
#' @param effects Effect pattern before scaling: `"equal"` or `"gaussian"`.
#' @param r2 Share of latent variance explained by the true predictors.
#' @param family Response family: `"gaussian"`, `"binomial"` (logit link),
#'   `"poisson"` or `"negbin"` (log link).
#' @param n_groups Number of groups for a random intercept. Zero for none.
#' @param r2_group Share of latent variance explained by the group
#'   intercepts. Must be zero when `n_groups` is zero.
#' @param intercept Intercept of the linear predictor for the Gaussian and
#'   binomial families, at the mean of the fixed part.
#' @param count_mean Approximate mean count for the Poisson and negative
#'   binomial families.
#' @param theta Size parameter of the negative binomial, whose variance is
#'   \eqn{\mu + \mu^2 / \theta}.
#' @param seed Integer seed for the draw.
#'
#' @returns An object of class `fs_sim`: a list holding `problem`, an
#'   [fs_problem()], and `truth`, an object of class `fs_truth` with the
#'   column indices of the true predictors (`support`), their effects on the
#'   linear-predictor scale (`beta`, zero elsewhere), the `intercept`, the
#'   fixed, group and residual `variance` on that scale, and the arguments of
#'   the call (`spec`), including the seed and the random-number kind.
#'
#' @references
#' Nakagawa, S., Johnson, P. C. D. and Schielzeth, H. (2017). The coefficient
#' of determination R2 and intra-class correlation coefficient from
#' generalized linear mixed-effects models revisited and expanded. *Journal of
#' the Royal Society Interface*, 14(134), 20170213. \doi{10.1098/rsif.2017.0213}
#'
#' @examples
#' sim <- fs_design(n = 200L, p = 50L, predictors = "ar1", rho = 0.5,
#'   n_true = 5L, r2 = 0.4, seed = 1L)
#' sim
#' sim$truth$support
#'
#' @export
fs_design <- function(
  n,
  p,
  predictors = c("independent", "ar1", "block", "user"),
  rho = 0,
  block_size = 10L,
  sigma = NULL,
  markers = FALSE,
  maf = c(0.05, 0.5),
  n_true = 5L,
  support = c("random", "one_per_block", "within_block"),
  effects = c("equal", "gaussian"),
  r2 = 0.5,
  family = c("gaussian", "binomial", "poisson", "negbin"),
  n_groups = 0L,
  r2_group = 0,
  intercept = 0,
  count_mean = 5,
  theta = 2,
  seed
) {
  predictors <- match.arg(predictors)
  support <- match.arg(support)
  effects <- match.arg(effects)
  family <- match.arg(family)
  if (missing(seed)) {
    stop(call. = FALSE, "`seed` must be supplied, so that the draw repeats.")
  }
  .check_fs_design_sizes(n, p, n_true, block_size, n_groups, seed)
  .check_fs_design_signal(n_true, r2, n_groups, r2_group)
  .check_fs_design_law(predictors, rho, p, sigma, maf)
  .check_fs_design_family(count_mean, theta)
  block <- (seq_len(p) - 1L) %/% block_size + 1L
  spec <- list(
    n = n, p = p, predictors = predictors, rho = rho,
    block_size = block_size, sigma = sigma, markers = markers, maf = maf,
    n_true = n_true, support = support, effects = effects, r2 = r2,
    family = family, n_groups = n_groups, r2_group = r2_group,
    intercept = intercept, count_mean = count_mean, theta = theta,
    seed = seed, rng_kind = RNGkind()
  )

  .fb_sel_with_seed(seed, {

    # Predictors and truth --------------------------------------------------
    x <- .fs_draw_predictors(n, p, predictors, rho, block_size, sigma,
      markers, maf)
    colnames(x) <- paste0("x", seq_len(p))
    true_set <- .fs_place_support(p, n_true, support, block)
    raw_effects <- switch(effects,
      equal = sample(c(-1, 1), n_true, replace = TRUE),
      gaussian = stats::rnorm(n_true)
    )
    groups <- NULL
    group_effects <- numeric(0L)
    if (n_groups > 0L) {
      groups <- factor(sample(rep_len(seq_len(n_groups), n)))
      group_effects <- stats::rnorm(n_groups)
    }

    # Scale to the requested shares of latent variance ----------------------
    var_residual <- .fs_residual_variance(family, count_mean, theta)
    var_total <- var_residual / (1 - r2 - r2_group)
    var_fixed <- r2 * var_total
    var_group <- r2_group * var_total
    beta <- numeric(p)
    if (n_true > 0L) {
      raw_fixed <- drop(x[, true_set, drop = FALSE] %*% raw_effects)
      if (!(stats::var(raw_fixed) > 0)) {
        stop(call. = FALSE, "The true predictors are constant over the ",
          "drawn rows, so no signal can be scaled; raise `n` or `maf`.")
      }
      beta[true_set] <- raw_effects * sqrt(var_fixed / stats::var(raw_fixed))
    }
    fixed <- drop(x %*% beta)
    centre <- if (family %in% c("poisson", "negbin")) {
      log(count_mean) - (var_fixed + var_group) / 2
    } else {
      intercept
    }
    alpha <- centre - mean(fixed)
    eta <- alpha + fixed
    if (n_groups > 0L) {
      eta <- eta + sqrt(var_group) * group_effects[as.integer(groups)]
    }

    # Response ---------------------------------------------------------------
    y <- switch(family,
      gaussian = eta + stats::rnorm(n),
      binomial = stats::rbinom(n, 1L, stats::plogis(eta)),
      poisson = stats::rpois(n, exp(eta)),
      negbin = stats::rnbinom(n, size = theta, mu = exp(eta))
    )

    truth <- .new_fs_truth(
      support = true_set,
      beta = beta,
      intercept = alpha,
      variance = c(fixed = var_fixed, group = var_group,
        residual = var_residual),
      spec = spec
    )
    problem <- fs_problem(as.numeric(y), x, family = family,
      groups = groups, block = block)
    .new_fs_sim(problem, truth)
  })
}


# Argument checks ------------------------------------------------------------

#' Check the counts and the seed of an fs_design() call
#' @noRd
#' @keywords internal
.check_fs_design_sizes <- function(n, p, n_true, block_size, n_groups, seed) {
  is_count <- function(v, lower) {
    is.numeric(v) && length(v) == 1L && !is.na(v) && v == round(v) &&
      v >= lower
  }
  if (!is_count(n, 2L) || !is_count(p, 1L)) {
    stop(call. = FALSE, "`n` must be at least 2 and `p` at least 1.")
  }
  if (!is_count(n_true, 0L) || n_true > p) {
    stop(call. = FALSE, "`n_true` must be a whole number from 0 to `p`.")
  }
  if (!is_count(block_size, 1L)) {
    stop(call. = FALSE, "`block_size` must be a positive whole number.")
  }
  if (!is_count(n_groups, 0L) || n_groups == 1L || n_groups > n) {
    stop(call. = FALSE, "`n_groups` must be 0, or from 2 to `n`.")
  }
  if (!is_count(seed, -.Machine$integer.max)) {
    stop(call. = FALSE, "`seed` must be a single whole number.")
  }
  invisible(TRUE)
}


#' Check the variance shares of an fs_design() call
#' @noRd
#' @keywords internal
.check_fs_design_signal <- function(n_true, r2, n_groups, r2_group) {
  share <- function(v) is.numeric(v) && length(v) == 1L && !is.na(v) &&
    v >= 0 && v < 1
  if (!share(r2) || !share(r2_group) || r2 + r2_group >= 1) {
    stop(call. = FALSE,
      "`r2` and `r2_group` must be in [0, 1) and sum to less than 1.")
  }
  if ((n_true == 0L) != (r2 == 0)) {
    stop(call. = FALSE, "`r2` must be 0 exactly when `n_true` is 0.")
  }
  if ((n_groups == 0L) && r2_group > 0) {
    stop(call. = FALSE, "`r2_group` above 0 needs `n_groups` of 2 or more.")
  }
  invisible(TRUE)
}


#' Check the predictor law of an fs_design() call
#' @noRd
#' @keywords internal
.check_fs_design_law <- function(predictors, rho, p, sigma, maf) {
  if (!is.numeric(rho) || length(rho) != 1L || is.na(rho)) {
    stop(call. = FALSE, "`rho` must be a single number.")
  }
  if (predictors == "ar1" && abs(rho) >= 1) {
    stop(call. = FALSE, "`rho` must be between -1 and 1 for \"ar1\".")
  }
  if (predictors == "block" && (rho < 0 || rho >= 1)) {
    stop(call. = FALSE, "`rho` must be in [0, 1) for \"block\".")
  }
  if (predictors == "user") {
    if (!is.matrix(sigma) || !all(dim(sigma) == p) ||
        !isSymmetric(unname(sigma)) || any(abs(diag(sigma) - 1) > 1e-8)) {
      stop(call. = FALSE,
        "`sigma` must be a symmetric `p` by `p` matrix with unit diagonal.")
    }
  }
  if (!is.numeric(maf) || length(maf) != 2L || anyNA(maf) ||
      maf[1L] <= 0 || maf[2L] > 0.5 || maf[1L] > maf[2L]) {
    stop(call. = FALSE,
      "`maf` must be two increasing values in (0, 0.5].")
  }
  invisible(TRUE)
}


#' Check the count-family parameters of an fs_design() call
#' @noRd
#' @keywords internal
.check_fs_design_family <- function(count_mean, theta) {
  positive <- function(v) is.numeric(v) && length(v) == 1L && !is.na(v) &&
    is.finite(v) && v > 0
  if (!positive(count_mean) || !positive(theta)) {
    stop(call. = FALSE, "`count_mean` and `theta` must be positive numbers.")
  }
  invisible(TRUE)
}


# Draws ----------------------------------------------------------------------

#' Draw an n by p predictor matrix under the stated law
#' @noRd
#' @keywords internal
.fs_draw_predictors <- function(
  n,
  p,
  predictors,
  rho,
  block_size,
  sigma,
  markers,
  maf
) {
  if (!markers) {
    return(.fs_draw_gaussian(n, p, predictors, rho, block_size, sigma))
  }
  freq <- stats::runif(p, maf[1L], maf[2L])
  cut <- stats::qnorm(1 - freq)
  copy_1 <- .fs_draw_gaussian(n, p, predictors, rho, block_size, sigma)
  copy_2 <- .fs_draw_gaussian(n, p, predictors, rho, block_size, sigma)
  (sweep(copy_1, 2L, cut, `>`) + sweep(copy_2, 2L, cut, `>`)) * 1
}


#' Draw standard-normal columns with the law's correlation
#' @noRd
#' @keywords internal
.fs_draw_gaussian <- function(n, p, predictors, rho, block_size, sigma) {
  z <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
  switch(predictors,
    independent = z,
    ar1 = {
      if (p > 1L) {
        for (j in seq_len(p)[-1L]) {
          z[, j] <- rho * z[, j - 1L] + sqrt(1 - rho^2) * z[, j]
        }
      }
      z
    },
    block = {
      block <- (seq_len(p) - 1L) %/% block_size + 1L
      shared <- matrix(stats::rnorm(n * max(block)), nrow = n)
      sqrt(rho) * shared[, block, drop = FALSE] + sqrt(1 - rho) * z
    },
    user = z %*% chol(sigma)
  )
}


#' Choose the column indices of the true predictors
#' @noRd
#' @keywords internal
.fs_place_support <- function(p, n_true, support, block) {
  if (n_true == 0L) {
    return(integer(0L))
  }
  members <- split(seq_len(p), block)
  pick_one <- function(v) v[sample.int(length(v), 1L)]
  chosen <- switch(support,
    random = sample.int(p, n_true),
    one_per_block = {
      if (n_true > length(members)) {
        stop(call. = FALSE, "\"one_per_block\" needs `n_true` no larger ",
          "than the number of blocks (", length(members), ").")
      }
      vapply(members[sample.int(length(members), n_true)], pick_one,
        integer(1L))
    },
    within_block = {
      roomy <- which(lengths(members) >= n_true)
      if (length(roomy) == 0L) {
        stop(call. = FALSE, "\"within_block\" needs `n_true` no larger ",
          "than `block_size`.")
      }
      home <- members[[roomy[sample.int(length(roomy), 1L)]]]
      home[sample.int(length(home), n_true)]
    }
  )
  sort(unname(chosen))
}


#' Latent residual variance on the linear-predictor scale for a family
#' @noRd
#' @keywords internal
.fs_residual_variance <- function(family, count_mean, theta) {
  switch(family,
    gaussian = 1,
    binomial = pi^2 / 3,
    poisson = log1p(1 / count_mean),
    negbin = log1p(1 / count_mean + 1 / theta)
  )
}
