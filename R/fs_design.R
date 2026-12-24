# fs_design.R -- simulate a selection problem whose truth is known.
#
# fs_design() draws candidate predictors under a stated law, places the true
# predictors, draws their effects and any interacting pairs, scales the
# linear predictor to requested shares of variance on the linear-predictor
# scale, adds grouped intercepts, random slopes and a relationship-matrix
# background, and draws the response in one of four families. The latent
# residual variance of each family follows Nakagawa, Johnson and Schielzeth
# (2017): 1 for the Gaussian (by convention), pi^2 / 3 for the binomial with
# logit link, and the lognormal approximations log(1 + 1 / mu) for the
# Poisson and log(1 + 1 / mu + 1 / theta) for the negative binomial.

#' Simulate a selection problem with known truth
#'
#' @description
#' Draws a dataset in which the true predictors, their effects, any
#' interacting pairs and the share of variance each part explains are fixed
#' in advance, and returns it together with that truth.
#'
#' @details
#' **Predictors.** Six laws are offered.
#' * `"independent"`: standard normal columns.
#' * `"ar1"`: a first-order autoregression along the column order, with
#'   correlation `rho` between neighbours.
#' * `"block"`: exchangeable blocks of `block_size` columns, with correlation
#'   `rho` within a block and zero between blocks.
#' * `"factor"`: column \eqn{j} has unit-length loadings \eqn{\lambda_j} on
#'   `n_factors` common factors and correlation \eqn{\rho \lambda_j^\top
#'   \lambda_k} with column \eqn{k}.
#' * `"banded"`: correlation \eqn{\rho (b + 1 - d) / (b + 1)} at distance
#'   \eqn{d \le b}, where \eqn{b} is `bandwidth`, and zero beyond.
#' * `"user"`: the correlation matrix `sigma`.
#'
#'  With `markers = TRUE` each predictor becomes a 0/1/2 count: two
#' latent copies are drawn under the same law and each is cut at the normal
#' quantile of its allele frequency, drawn uniformly between the two values
#' of `maf`.
#'
#' **Support and effects.** Columns are grouped into consecutive blocks of
#' `block_size` under every law. `support` places the `n_true` true
#' predictors at random, one in each of `n_true` blocks, all in one block, at
#' roughly equally spaced columns from the first to the last (`"spaced"`), or
#' in the first `n_true` columns (`"first"`). Effects before scaling are
#' equal, absolute standard normal, or equally spaced from 10 down to 0.5
#' (`"decreasing"`), with random or positive signs. A `tail` above zero gives
#' every column after the support the weak effect \eqn{tail^{i - s}}, as in
#' beta-type 5 of Hastie, Tibshirani and Tibshirani (2020). Those columns are
#' returned as `weak`, apart from the support. Their beta-types 1, 2, 3 and 5
#' are `support = "spaced"`, `"first"`, `"first"` with `effects =
#' "decreasing"`, and `"first"` with `tail = 0.5`, each with `signs =
#' "positive"`. Their paper leaves out beta-type 4 of Bertsimas, King and
#' Mazumder (2016), and so does this function.
#'
#' **Interacting pairs.** `n_pairs` pairs of columns each add one term to the
#' linear predictor. Under `heredity = "strong"` both members of a pair are
#' true predictors, under `"weak"` exactly one is, and under `"none"`
#' neither is. The term is the product of the centred members
#' (`"product"`), the indicator that both exceed their medians
#' (`"threshold"`), or the indicator that exactly one does (`"xor"`). Each
#' term is standardised over the drawn rows. A product or exclusive-or pair
#' whose members are not true predictors carries no marginal signal, so the
#' two columns are invisible one at a time and strong together. A member
#' that is not a true predictor is outside `support`, and [fs_score()] counts
#' it as a false positive when it is selected, beside the credit it gives in
#' `member_tpr`.
#'
#' **Signal.** Signal is stated as shares of latent variance. With latent
#' residual variance \eqn{\sigma^2_e} for the family, the total is
#' \eqn{T = \sigma^2_e / (1 - r^2 - r^2_{pair} - r^2_g - r^2_{slope} -
#' r^2_{rel})}. The main effects and the pair terms are scaled together so
#' that their sum has variance \eqn{(r^2 + r^2_{pair}) T} over the drawn rows,
#' split between them in the ratio of the two shares. When the two parts are
#' correlated over the drawn rows, as a threshold pair is with its members,
#' each part's own variance moves away from its nominal share and the total
#' stays exact. The same `r2` therefore means the same share of latent
#' variance in every family. For count families the intercept gives a mean
#' count of about `count_mean`.
#'
#' **Random structure.** Group intercepts have population variance
#' \eqn{r^2_g T}. A random slope on column `slope` across the same groups
#' contributes population variance \eqn{r^2_{slope} T} to the linear
#' predictor, given the drawn values \eqn{x} of that column. The slopes
#' themselves have variance \eqn{r^2_{slope} T / m}, with \eqn{m} the mean of
#' \eqn{x^2}. A relationship background is drawn from a normal distribution with
#' covariance proportional to `relmat`, scaled to give variance \eqn{r^2_{rel}
#' T} at the mean of its diagonal. With `relmat = "linear"` the matrix is the
#' cross-product of the centred candidate columns, which for marker columns
#' is the genomic relationship of VanRaden (2008) up to scale. That
#' background is a dense combination of every candidate column. It is
#' returned as a random effect, and `beta` holds the sparse effects only.
#'
#' The draw is made under `seed` and the caller's random-number state is put
#' back as it was found.
#'
#' @param n Number of rows.
#' @param p Number of candidate predictors.
#' @param predictors Law of the predictors: `"independent"`, `"ar1"`,
#'   `"block"`, `"factor"`, `"banded"` or `"user"`.
#' @param rho Correlation between neighbouring columns (`"ar1"`, between -1
#'   and 1), within a block (`"block"`, in \[0, 1)), the share of each
#'   column's variance from the common factors (`"factor"`, in \[0, 1)), or
#'   the correlation of neighbours scaled by the band (`"banded"`, in \[0,
#'   1\]). Ignored by the other laws.
#' @param block_size Number of consecutive columns in a block.
#' @param n_factors Number of common factors under `"factor"`.
#' @param bandwidth Largest distance between correlated columns under
#'   `"banded"`.
#' @param sigma A `p` by `p` positive-definite correlation matrix, used when
#'   `predictors = "user"`.
#' @param markers If `TRUE`, predictors are 0/1/2 marker counts.
#' @param maf Lower and upper bound of the minor-allele frequencies, each
#'   between 0 and 0.5.
#' @param n_true Number of true predictors. Zero gives a design with no main
#'   effects and needs `r2 = 0`.
#' @param support Placement of the true predictors: `"random"`,
#'   `"one_per_block"`, `"within_block"`, `"spaced"` or `"first"`.
#' @param effects Effect sizes before scaling: `"equal"`, `"gaussian"` or
#'   `"decreasing"`.
#' @param signs Signs of the effects: `"random"` or `"positive"`.
#' @param tail Rate of the weak geometric tail after the support, in \[0,
#'   1). Above zero it needs `support = "first"`.
#' @param r2 Share of latent variance explained by the main effects. Default
#'   0.5 ([fs_implant()] uses 0.3).
#' @param n_pairs Number of interacting pairs.
#' @param heredity How many members of each pair are true predictors:
#'   `"strong"` (both), `"weak"` (one) or `"none"`.
#' @param pair_form Form of each pair's term: `"product"`, `"threshold"` or
#'   `"xor"`.
#' @param r2_pair Share of latent variance explained by the pair terms. Above
#'   zero exactly when `n_pairs` is.
#' @param family Response family: `"gaussian"`, `"binomial"` (logit link),
#'   `"poisson"` or `"negbin"` (log link).
#' @param n_groups Number of groups for a random intercept. Zero for none.
#' @param r2_group Share of latent variance explained by the group
#'   intercepts. Must be zero when `n_groups` is zero.
#' @param slope Column index or name of the predictor whose slope varies
#'   across the groups, or `NULL` for none.
#' @param r2_slope Share of latent variance explained by the random slope.
#'   Above zero exactly when `slope` is given.
#' @param relmat `NULL`, `"linear"`, or an `n` by `n` positive semi-definite
#'   relationship matrix for a background random effect.
#' @param r2_relmat Share of latent variance explained by the background.
#'   Above zero exactly when `relmat` is given.
#' @param intercept Intercept of the linear predictor for the Gaussian and
#'   binomial families, at the mean of the fixed part.
#' @param count_mean Approximate mean count for the Poisson and negative
#'   binomial families.
#' @param theta Size parameter of the negative binomial, whose variance is
#'   \eqn{\mu + \mu^2 / \theta}.
#' @param seed Integer seed for the draw.
#' @param beta Optional named vector of main effects, as in
#'   `c(x2 = 0.5, x5 = -0.3)`. The names are columns `x1` to `xp`, and the
#'   columns given a non-zero value are the true predictors. Cannot be
#'   combined with `n_true`, `support`, `effects`, `signs`, `tail`, `r2` or
#'   pairs. The other variance components are as for `r2 = 0`, and the main
#'   effects are added on top. Stored in `truth$beta` on the linear-predictor
#'   scale.
#' @param scale How a coefficient in `beta` is read. `"raw"`: change in the
#'   linear predictor per unit of the column. `"sd"`: change, in standard
#'   deviations of the latent outcome before main effects, per standard
#'   deviation of the column.
#' @param prevalence Optional proportion of 1s in a binomial outcome, in
#'   (0, 1). The intercept is chosen to make the mean success probability
#'   equal `prevalence`. Cannot be combined with `intercept`.
#'
#' @returns An object of class `fs_sim`: a list holding `problem`, an
#'   [fs_problem()], and `truth`, an object of class `fs_truth` with
#'   * `support`: column indices of the true predictors;
#'   * `weak`: column indices of the weak tail (empty without one);
#'   * `beta`: main effects on the linear-predictor scale, zero off the
#'     support and the tail;
#'   * `pairs`: one row per pair with the member columns `j` and `k`, the
#'     `form`, the cut points or centres of the members, the `centre`,
#'     `scale` and coefficient `coef` of the term, and the shares of latent
#'     variance explained by each member alone (`r2_marginal_j`,
#'     `r2_marginal_k`) and by the pair's own terms together (`r2_joint`);
#'   * `intercept`, and `eta`, the linear predictor of every row;
#'   * `variance`: the requested fixed, pair, group, slope, relationship and
#'     residual variance on the linear-predictor scale;
#'   * `random`: the drawn group intercepts and slopes (one per group) and
#'     the relationship background (one per row);
#'   * `law`: the factor loadings under `"factor"`;
#'   * `spec`: the arguments of the call, with the seed and the
#'     random-number kind.
#'
#' @references
#' Hastie, T., Tibshirani, R. and Tibshirani, R. (2020). Best subset, forward
#' stepwise or lasso? Analysis and recommendations based on extensive
#' comparisons. *Statistical Science*, 35(4), 579--592.
#' \doi{10.1214/19-STS733}
#'
#' Nakagawa, S., Johnson, P. C. D. and Schielzeth, H. (2017). The coefficient
#' of determination R2 and intra-class correlation coefficient from
#' generalized linear mixed-effects models revisited and expanded. *Journal of
#' the Royal Society Interface*, 14(134), 20170213. \doi{10.1098/rsif.2017.0213}
#'
#' VanRaden, P. M. (2008). Efficient methods to compute genomic predictions.
#' *Journal of Dairy Science*, 91(11), 4414--4423. \doi{10.3168/jds.2007-0980}
#'
#' @examples
#' sim <- fs_design(n = 200L, p = 50L, predictors = "ar1", rho = 0.5,
#'   n_true = 5L, r2 = 0.4, seed = 1L)
#' sim
#' sim$truth$support
#'
#' # Two weak predictors that are strong together
#' syn <- fs_design(n = 500L, p = 20L, n_true = 2L, r2 = 0.1, n_pairs = 1L,
#'   heredity = "none", pair_form = "xor", r2_pair = 0.4, seed = 2L)
#' syn$truth$pairs
#'
#' @export
fs_design <- function(
  n,
  p,
  predictors = c("independent", "ar1", "block", "factor", "banded", "user"),
  rho = 0,
  block_size = 10L,
  n_factors = 2L,
  bandwidth = 2L,
  sigma = NULL,
  markers = FALSE,
  maf = c(0.05, 0.5),
  n_true = 5L,
  support = c("random", "one_per_block", "within_block", "spaced", "first"),
  effects = c("equal", "gaussian", "decreasing"),
  signs = c("random", "positive"),
  tail = 0,
  r2 = 0.5,
  n_pairs = 0L,
  heredity = c("strong", "weak", "none"),
  pair_form = c("product", "threshold", "xor"),
  r2_pair = 0,
  family = c("gaussian", "binomial", "poisson", "negbin"),
  n_groups = 0L,
  r2_group = 0,
  slope = NULL,
  r2_slope = 0,
  relmat = NULL,
  r2_relmat = 0,
  intercept = 0,
  count_mean = 5,
  theta = 2,
  seed,
  beta = NULL,
  scale = c("raw", "sd"),
  prevalence = NULL
) {
  given <- c(n_true = !missing(n_true), support = !missing(support),
    effects = !missing(effects), signs = !missing(signs), r2 = !missing(r2),
    tail = !missing(tail))
  scale_given <- !missing(scale)
  intercept_given <- !missing(intercept)
  predictors <- .fs_match_arg(predictors)
  support <- .fs_match_arg(support)
  effects <- .fs_match_arg(effects)
  signs <- .fs_match_arg(signs)
  heredity <- .fs_match_arg(heredity)
  pair_form <- .fs_match_arg(pair_form)
  family <- .fs_match_arg(family)
  .fs_check_flag(markers, "markers")
  if (missing(seed)) {
    stop(call. = FALSE, "`seed` must be supplied, so that the draw repeats.")
  }
  scale <- .fs_match_arg(scale)
  stated <- !is.null(beta)
  if (stated) {
    .fs_refuse_with_beta(given, "fs_design()")
    n_true <- 0L
    r2 <- 0
  } else if (scale_given) {
    stop(call. = FALSE, "fs_design(): `scale` applies to `beta`. Give ",
      "`beta`, or drop `scale`.")
  }
  .check_fs_design_sizes(n, p, n_true, block_size, n_groups, n_pairs, seed)
  shares <- list(fixed = r2, pair = r2_pair, group = r2_group,
    slope = r2_slope, relmat = r2_relmat)
  .check_fs_design_shares(shares)
  shares <- unlist(shares)
  .check_fs_design_signal(shares, n_true, n_pairs, n_groups, slope, relmat)
  .check_fs_design_law(predictors, rho, p, sigma, maf, n_factors, bandwidth)
  .check_fs_design_effects(tail, support)
  .check_fs_design_family(count_mean, theta)
  slope <- .check_fs_design_slope(slope, p, n_groups)
  .check_fs_design_relmat(relmat, n)
  .fs_check_prevalence(prevalence, family, "fs_design()")
  if (!is.null(prevalence) && intercept_given) {
    stop(call. = FALSE, "fs_design(): `prevalence` sets the intercept, so ",
      "`intercept` cannot be given with it. Drop one of them.")
  }
  if (stated) {
    if (n_pairs > 0L) {
      stop(call. = FALSE, "fs_design(): `beta` does not combine with ",
        "pairs in this version. Set `n_pairs = 0`, or drop `beta` and ",
        "give `r2`.")
    }
    beta <- .fs_check_beta(beta, paste0("x", seq_len(p)), "fs_design()")
  }
  block <- (seq_len(p) - 1L) %/% block_size + 1L
  spec <- list(
    n = n, p = p, predictors = predictors, rho = rho,
    block_size = block_size, n_factors = n_factors, bandwidth = bandwidth,
    sigma = sigma, markers = markers, maf = maf, n_true = n_true,
    support = support, effects = effects, signs = signs, tail = tail,
    r2 = r2, n_pairs = n_pairs, heredity = heredity, pair_form = pair_form,
    r2_pair = r2_pair, family = family, n_groups = n_groups,
    r2_group = r2_group, slope = slope, r2_slope = r2_slope,
    relmat = relmat, r2_relmat = r2_relmat, intercept = intercept,
    count_mean = count_mean, theta = theta, seed = seed,
    rng_kind = .fb_sel_with_seed(seed, RNGkind())
  )
  if (stated) {
    spec[c("n_true", "support", "effects", "signs", "tail", "r2")] <- NULL
    spec$beta <- beta
    spec$scale <- scale
  }
  if (!is.null(prevalence)) {
    spec$intercept <- NULL
    spec$prevalence <- prevalence
  }

  .fb_sel_with_seed(seed, {

    # Predictors and main effects -------------------------------------------
    law <- .fs_draw_law(p, predictors, n_factors)
    x <- .fs_draw_predictors(n, p, predictors, rho, block_size, sigma,
      markers, maf, law, bandwidth)
    colnames(x) <- paste0("x", seq_len(p))
    if (stated) {
      true_set <- unname(which(beta != 0))
      weak_set <- integer(0L)
      raw_main <- unname(beta[true_set])
    } else {
      true_set <- .fs_place_support(p, n_true, support, block)
      weak_set <- if (tail > 0 && n_true < p) {
        seq.int(n_true + 1L, p)
      } else {
        integer(0L)
      }
      raw_main <- c(
        .fs_effect_sizes(n_true, effects),
        tail^seq_along(weak_set)
      )
      raw_main <- raw_main * .fs_draw_signs(length(raw_main), signs)
    }
    groups <- NULL
    group_effects <- numeric(0L)
    if (n_groups > 0L) {
      groups <- factor(sample(rep_len(seq_len(n_groups), n)))
      group_effects <- stats::rnorm(n_groups)
    }

    # Interacting pairs -----------------------------------------------------
    pairs <- .fs_draw_pairs(p, true_set, weak_set, n_pairs, heredity)
    pairs <- .fs_pair_cuts(x, pairs, pair_form)
    pair_signs <- .fs_draw_signs(nrow(pairs), signs)

    # Scale to the requested shares of latent variance ----------------------
    var_residual <- .fs_residual_variance(family, count_mean, theta)
    var_total <- var_residual / (1 - sum(shares))
    var_parts <- c(shares * var_total, residual = var_residual)
    main_cols <- c(true_set, weak_set)
    if (stated) {
      # The stated main effects sit on top of the unplanted outcome, whose
      # variance is var_total; "sd" is per SD of the column and of it.
      if (scale == "sd") {
        raw_main <- raw_main * sqrt(var_total) /
          .fs_stated_sd(x, main_cols, "fs_design()")
      }
      beta <- numeric(p)
      beta[main_cols] <- raw_main
      pairs$coef <- pair_signs
      fixed <- drop(x %*% beta)
      var_parts[["fixed"]] <- stats::var(fixed)
    } else {
      raw_fixed <- drop(x[, main_cols, drop = FALSE] %*% raw_main)
      pairs$coef <- pair_signs
      raw_pair <- .fs_pair_part(x, pairs)
      scale_main <- .fs_part_scale(raw_fixed, var_parts[["fixed"]],
        "The true predictors are constant over the drawn rows")
      scale_pair <- .fs_part_scale(raw_pair, var_parts[["pair"]],
        "The pair terms cancel over the drawn rows")
      joint <- scale_main * raw_fixed + scale_pair * raw_pair
      joint_scale <- if (var_parts[["fixed"]] + var_parts[["pair"]] > 0) {
        sqrt((var_parts[["fixed"]] + var_parts[["pair"]]) / stats::var(joint))
      } else {
        1
      }
      beta <- numeric(p)
      beta[main_cols] <- raw_main * scale_main * joint_scale
      pairs$coef <- pair_signs * scale_pair * joint_scale
      fixed <- drop(x %*% beta) + .fs_pair_part(x, pairs)
    }

    # Random structure ------------------------------------------------------
    random <- list(group = NULL, slope = NULL, relmat = NULL)
    eta_random <- numeric(n)
    if (n_groups > 0L) {
      random$group <- sqrt(var_parts[["group"]]) * group_effects
      eta_random <- eta_random + random$group[as.integer(groups)]
    }
    if (!is.null(slope)) {
      size <- sqrt(var_parts[["slope"]] / mean(x[, slope]^2))
      random$slope <- size * stats::rnorm(n_groups)
      eta_random <- eta_random + random$slope[as.integer(groups)] * x[, slope]
    }
    if (!is.null(relmat)) {
      random$relmat <- .fs_draw_background(x, relmat, var_parts[["relmat"]])
      eta_random <- eta_random + random$relmat
    }

    # Intercept and response ------------------------------------------------
    centre <- if (family %in% c("poisson", "negbin") && stated) {
      log(count_mean) - (sum(var_parts) - var_residual) / 2
    } else if (family %in% c("poisson", "negbin")) {
      log(count_mean) - sum(shares) * var_total / 2
    } else {
      intercept
    }
    alpha <- if (is.null(prevalence)) {
      centre - mean(fixed)
    } else {
      .fs_solve_prevalence(fixed + eta_random, prevalence)
    }
    eta <- alpha + fixed + eta_random
    y <- switch(family,
      gaussian = eta + stats::rnorm(n),
      binomial = stats::rbinom(n, 1L, stats::plogis(eta)),
      poisson = stats::rpois(n, exp(eta)),
      negbin = stats::rnbinom(n, size = theta, mu = exp(eta))
    )

    pairs <- .fs_pair_shares(x, pairs, beta, fixed, sum(var_parts))
    truth <- .new_fs_truth(
      support = true_set,
      beta = beta,
      intercept = alpha,
      variance = var_parts,
      spec = spec,
      weak = weak_set,
      pairs = pairs,
      random = random,
      eta = eta,
      law = law
    )
    problem <- fs_problem(as.numeric(y), x, family = family,
      groups = groups, block = block,
      slopes = if (is.null(slope)) NULL else colnames(x)[slope],
      relmat = relmat)
    .new_fs_sim(problem, truth)
  })
}


# Argument checks ------------------------------------------------------------

#' TRUE when v is one whole number from lower to the largest integer
#' @noRd
#' @keywords internal
.fs_is_count <- function(v, lower) {
  is.numeric(v) && length(v) == 1L && !is.na(v) && v == round(v) &&
    v >= lower && v <= .Machine$integer.max
}


#' match.arg() for an argument of the calling function, refused by its name
#' @noRd
#' @keywords internal
.fs_match_arg <- function(value) {
  arg <- deparse(substitute(value))
  choices <- eval(formals(sys.function(sys.parent()))[[arg]])
  if (is.null(value) || identical(value, choices)) {
    return(choices[[1L]])
  }
  hit <- if (is.character(value) && length(value) == 1L) {
    pmatch(value, choices, nomatch = 0L)
  } else {
    0L
  }
  if (hit == 0L) {
    stop(call. = FALSE, "`", arg, "` must be one of ",
      paste0("\"", choices, "\"", collapse = ", "), ".")
  }
  choices[[hit]]
}


#' Check a TRUE or FALSE argument
#' @noRd
#' @keywords internal
.fs_check_flag <- function(value, arg) {
  if (!is.logical(value) || length(value) != 1L || is.na(value)) {
    stop(call. = FALSE, "`", arg, "` must be TRUE or FALSE.")
  }
  invisible(TRUE)
}


#' Check a stated coefficient vector and return it over all columns
#' @noRd
#' @keywords internal
.fs_check_beta <- function(beta, columns, who) {
  nm <- names(beta)
  if (!is.numeric(beta) || !length(beta) || anyNA(beta) ||
      any(!is.finite(beta)) || is.null(nm) || anyNA(nm) || any(nm == "")) {
    stop(call. = FALSE, who, ": `beta` must be a named numeric vector of ",
      "finite coefficients, for example c(", columns[[1L]], " = 0.5).")
  }
  if (anyDuplicated(nm)) {
    stop(call. = FALSE, who, ": `beta` names `", nm[anyDuplicated(nm)],
      "` twice. Give each column once.")
  }
  unknown <- setdiff(nm, columns)
  if (length(unknown)) {
    shown <- utils::head(columns, 5L)
    stop(call. = FALSE, who, ": `beta` names ",
      paste0("`", unknown, "`", collapse = ", "), ", not ",
      if (length(unknown) == 1L) "a column" else "columns", " of `x`. ",
      "Its columns are ", paste(shown, collapse = ", "),
      if (length(columns) > 5L) paste0(" and ", length(columns) - 5L,
        " more"), ".")
  }
  if (!any(beta != 0)) {
    stop(call. = FALSE, who, ": `beta` has no non-zero coefficient. State ",
      "at least one.")
  }
  full <- stats::setNames(numeric(length(columns)), columns)
  full[nm] <- beta
  full
}


#' Check a target prevalence of a binomial outcome
#' @noRd
#' @keywords internal
.fs_check_prevalence <- function(prevalence, family, who) {
  if (is.null(prevalence)) {
    return(invisible(TRUE))
  }
  if (!is.numeric(prevalence) || length(prevalence) != 1L ||
      is.na(prevalence) || prevalence <= 0 || prevalence >= 1) {
    stop(call. = FALSE, who, ": `prevalence` must be one number in (0, 1).")
  }
  if (family != "binomial") {
    stop(call. = FALSE, who, ": `prevalence` applies to a binomial ",
      "outcome. Set `family = \"binomial\"`, or drop `prevalence`.")
  }
  invisible(TRUE)
}


#' The intercept at which the mean of plogis() over the rows is `prevalence`
#'
#' The mean is increasing in the intercept, and the two ends of the bracket
#' put every row's probability below and above the target.
#' @noRd
#' @keywords internal
.fs_solve_prevalence <- function(lin, prevalence) {
  base <- stats::qlogis(prevalence)
  lower <- base - max(lin)
  upper <- base - min(lin)
  if (upper - lower < 1e-12) {
    return(lower)
  }
  stats::uniroot(function(a) mean(stats::plogis(a + lin)) - prevalence,
    c(lower, upper), tol = 1e-13)$root
}


#' Stop when arguments that size the main effects come with `beta`
#' @noRd
#' @keywords internal
.fs_refuse_with_beta <- function(given, who) {
  if (!any(given)) {
    return(invisible(TRUE))
  }
  args <- paste0("`", names(given)[given], "`")
  listed <- if (length(args) == 1L) {
    args
  } else {
    paste(paste(args[-length(args)], collapse = ", "), "and",
      args[length(args)])
  }
  stop(call. = FALSE, who, ": `beta` states the coefficients, so ", listed,
    " cannot be given with it. ",
    "Drop ", if (length(args) == 1L) "it" else "them", ", or drop `beta`.")
}


#' Standard deviation of each stated column, refused when one is constant
#' @noRd
#' @keywords internal
.fs_stated_sd <- function(x, cols, who) {
  sds <- apply(x[, cols, drop = FALSE], 2L, stats::sd)
  if (any(!(sds > 0))) {
    stop(call. = FALSE, who, ": ",
      paste0("`", colnames(x)[cols][!(sds > 0)], "`", collapse = ", "),
      " is constant over the rows, so a coefficient per standard ",
      "deviation has no meaning. Use `scale = \"raw\"`, or drop it.")
  }
  sds
}


#' Stop when a share and the ingredient it sizes disagree, naming the fix
#' @noRd
#' @keywords internal
.fs_check_coupled <- function(on, share, name, example, when, turn_on) {
  if (on == (share > 0)) {
    return(invisible(TRUE))
  }
  stop(call. = FALSE, "`", name, "` must be above 0 exactly when ", when,
    ". ", if (on) {
      paste0("Set `", name, "` above 0, for example ", example, ".")
    } else {
      paste0("Set `", name, " = 0`, or ", turn_on, ".")
    })
}


#' Check the counts and the seed of an fs_design() call
#' @noRd
#' @keywords internal
.check_fs_design_sizes <- function(
  n,
  p,
  n_true,
  block_size,
  n_groups,
  n_pairs,
  seed
) {
  if (!.fs_is_count(n, 2L) || !.fs_is_count(p, 1L)) {
    stop(call. = FALSE, "`n` must be at least 2 and `p` at least 1.")
  }
  if (!.fs_is_count(n_true, 0L) || n_true > p) {
    stop(call. = FALSE, "`n_true` must be a whole number from 0 to `p` (",
      p, "). Its default is 5.")
  }
  if (!.fs_is_count(block_size, 1L)) {
    stop(call. = FALSE, "`block_size` must be a positive whole number.")
  }
  if (!.fs_is_count(n_groups, 0L) || n_groups == 1L || n_groups > n) {
    stop(call. = FALSE, "`n_groups` must be 0, or from 2 to `n`.")
  }
  if (!.fs_is_count(n_pairs, 0L)) {
    stop(call. = FALSE, "`n_pairs` must be a whole number from 0.")
  }
  if (!.fs_is_count(seed, -.Machine$integer.max)) {
    stop(call. = FALSE, "`seed` must be a single whole number.")
  }
  invisible(TRUE)
}


#' Check that each variance share is one number in [0, 1)
#' @noRd
#' @keywords internal
.check_fs_design_shares <- function(shares) {
  ok <- vapply(shares, function(v) {
    is.numeric(v) && length(v) == 1L && !is.na(v) && v >= 0 && v < 1
  }, logical(1L))
  if (!all(ok)) {
    stop(call. = FALSE, "`r2`, `r2_pair`, `r2_group`, `r2_slope` and ",
      "`r2_relmat` must each be one number in [0, 1).")
  }
  invisible(TRUE)
}


#' Check the variance shares of an fs_design() call against its parts
#' @noRd
#' @keywords internal
.check_fs_design_signal <- function(
  shares,
  n_true,
  n_pairs,
  n_groups,
  slope,
  relmat
) {
  if (sum(shares) >= 1) {
    stop(call. = FALSE, "`r2`, `r2_pair`, `r2_group`, `r2_slope` and ",
      "`r2_relmat` must be in [0, 1) and sum to less than 1.")
  }
  if ((n_true == 0L) != (shares[["fixed"]] == 0)) {
    stop(call. = FALSE, "`r2` must be 0 exactly when `n_true` is 0. ",
      if (n_true == 0L) {
        "Set `r2 = 0`, or `n_true` to 1 or more."
      } else {
        "Set `r2` above 0, for example 0.3, or `n_true = 0`."
      })
  }
  .fs_check_coupled(n_pairs > 0L, shares[["pair"]], "r2_pair", 0.05,
    "`n_pairs` is", "set `n_pairs` to 1 or more")
  if ((n_groups == 0L) && shares[["group"]] > 0) {
    stop(call. = FALSE, "`r2_group` above 0 needs `n_groups` of 2 or more. ",
      "Set `n_groups`, for example 10, or `r2_group = 0`.")
  }
  .fs_check_coupled(!is.null(slope), shares[["slope"]], "r2_slope", 0.05,
    "`slope` is given", "name a column in `slope`")
  .fs_check_coupled(!is.null(relmat), shares[["relmat"]], "r2_relmat", 0.1,
    "`relmat` is given", "give `relmat`")
  invisible(TRUE)
}


#' Check the predictor law of an fs_design() call
#' @noRd
#' @keywords internal
.check_fs_design_law <- function(
  predictors,
  rho,
  p,
  sigma,
  maf,
  n_factors,
  bandwidth
) {
  if (!is.numeric(rho) || length(rho) != 1L || is.na(rho)) {
    stop(call. = FALSE, "`rho` must be a single number.")
  }
  if (predictors == "ar1" && abs(rho) >= 1) {
    stop(call. = FALSE, "`rho` must be between -1 and 1 for \"ar1\".")
  }
  if (predictors %in% c("block", "factor") && (rho < 0 || rho >= 1)) {
    stop(call. = FALSE, "`rho` must be in [0, 1) for \"", predictors, "\".")
  }
  if (predictors == "banded" && (rho < 0 || rho > 1)) {
    stop(call. = FALSE, "`rho` must be in [0, 1] for \"banded\".")
  }
  if (predictors == "factor" && !.fs_is_count(n_factors, 1L)) {
    stop(call. = FALSE, "`n_factors` must be a positive whole number.")
  }
  if (predictors == "banded" && !.fs_is_count(bandwidth, 0L)) {
    stop(call. = FALSE, "`bandwidth` must be a whole number from 0.")
  }
  if (predictors == "user") {
    if (!is.matrix(sigma) || !is.numeric(sigma) || anyNA(sigma) ||
        !all(dim(sigma) == p) || !isSymmetric(unname(sigma)) ||
        any(abs(diag(sigma) - 1) > 1e-8)) {
      stop(call. = FALSE,
        "`sigma` must be a symmetric `p` by `p` matrix with unit diagonal.")
    }
    if (is.null(tryCatch(chol(sigma), error = function(e) NULL))) {
      stop(call. = FALSE, "`sigma` must be positive definite.")
    }
  }
  if (!is.numeric(maf) || length(maf) != 2L || anyNA(maf) ||
      maf[1L] <= 0 || maf[2L] > 0.5 || maf[1L] > maf[2L]) {
    stop(call. = FALSE,
      "`maf` must be two increasing values in (0, 0.5].")
  }
  invisible(TRUE)
}


#' Check the weak tail of an fs_design() call
#' @noRd
#' @keywords internal
.check_fs_design_effects <- function(tail, support) {
  if (!is.numeric(tail) || length(tail) != 1L || is.na(tail) ||
      tail < 0 || tail >= 1) {
    stop(call. = FALSE, "`tail` must be a single number in [0, 1).")
  }
  if (tail > 0 && support != "first") {
    stop(call. = FALSE, "A weak `tail` needs support = \"first\". ",
      "Set `support = \"first\"`, or `tail = 0`.")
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


#' Check the random-slope column and return it as an index
#' @noRd
#' @keywords internal
.check_fs_design_slope <- function(slope, p, n_groups) {
  if (is.null(slope)) {
    return(NULL)
  }
  if (n_groups == 0L) {
    stop(call. = FALSE, "A random `slope` needs `n_groups` of 2 or more. ",
      "Set `n_groups`, for example 10, or drop `slope`.")
  }
  if (is.character(slope) && length(slope) == 1L &&
      grepl("^x[0-9]+$", slope)) {
    slope <- as.integer(sub("^x", "", slope))
  }
  if (!.fs_is_count(slope, 1L) || slope > p) {
    stop(call. = FALSE, "`slope` must name one column, as an index from 1 ",
      "to `p` or as \"x<index>\".")
  }
  as.integer(slope)
}


#' Check a relationship-matrix argument
#' @noRd
#' @keywords internal
.check_fs_design_relmat <- function(relmat, n) {
  if (is.null(relmat) || identical(relmat, "linear")) {
    return(invisible(TRUE))
  }
  if (!is.matrix(relmat) || !is.numeric(relmat) || !all(dim(relmat) == n) ||
      anyNA(relmat) || !isSymmetric(unname(relmat))) {
    stop(call. = FALSE, "`relmat` must be NULL, \"linear\", or a symmetric ",
      "`n` by `n` numeric matrix.")
  }
  values <- eigen(relmat, symmetric = TRUE, only.values = TRUE)$values
  if (min(values) < -1e-8 * max(abs(values)) || !(mean(diag(relmat)) > 0)) {
    stop(call. = FALSE, "`relmat` must be positive semi-definite with a ",
      "positive diagonal.")
  }
  invisible(TRUE)
}


# Draws ----------------------------------------------------------------------

#' Draw the parameters of a predictor law that both marker copies share
#' @noRd
#' @keywords internal
.fs_draw_law <- function(p, predictors, n_factors) {
  if (predictors != "factor") {
    return(list())
  }
  lam <- matrix(stats::rnorm(p * n_factors), nrow = p, ncol = n_factors)
  list(loadings = lam / sqrt(rowSums(lam^2)))
}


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
  maf,
  law,
  bandwidth
) {
  draw <- function() {
    .fs_draw_gaussian(n, p, predictors, rho, block_size, sigma, law,
      bandwidth)
  }
  if (!markers) {
    return(draw())
  }
  freq <- stats::runif(p, maf[1L], maf[2L])
  cut <- stats::qnorm(1 - freq)
  copy_1 <- draw()
  copy_2 <- draw()
  (sweep(copy_1, 2L, cut, `>`) + sweep(copy_2, 2L, cut, `>`)) * 1
}


#' Draw standard-normal columns with the law's correlation
#' @noRd
#' @keywords internal
.fs_draw_gaussian <- function(
  n,
  p,
  predictors,
  rho,
  block_size,
  sigma,
  law,
  bandwidth
) {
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
    factor = {
      lam <- law$loadings
      common <- matrix(stats::rnorm(n * ncol(lam)), nrow = n)
      sqrt(rho) * tcrossprod(common, lam) + sqrt(1 - rho) * z
    },
    banded = {
      e <- matrix(stats::rnorm(n * (p + bandwidth)), nrow = n)
      moving <- e[, seq_len(p), drop = FALSE]
      for (lag in seq_len(bandwidth)) {
        moving <- moving + e[, seq_len(p) + lag, drop = FALSE]
      }
      sqrt(rho / (bandwidth + 1)) * moving + sqrt(1 - rho) * z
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
    },
    spaced = as.integer(round(seq(1, p, length.out = n_true))),
    first = seq_len(n_true)
  )
  sort(unname(chosen))
}


#' Effect sizes of the true predictors before signs and scaling
#' @noRd
#' @keywords internal
.fs_effect_sizes <- function(n_true, effects) {
  if (n_true == 0L) {
    return(numeric(0L))
  }
  switch(effects,
    equal = rep(1, n_true),
    gaussian = abs(stats::rnorm(n_true)),
    decreasing = seq(10, 0.5, length.out = n_true)
  )
}


#' Signs of k effects: random or all positive
#' @noRd
#' @keywords internal
.fs_draw_signs <- function(k, signs) {
  if (k == 0L || signs == "positive") {
    return(rep(1, k))
  }
  sample(c(-1, 1), k, replace = TRUE)
}


#' Draw distinct interacting pairs under a heredity rule
#'
#' Returns a data frame with integer columns j and k. Under "weak", j is the
#' true predictor and k the other member.
#' @noRd
#' @keywords internal
.fs_draw_pairs <- function(p, true_set, weak_set, n_pairs, heredity) {
  empty <- data.frame(j = integer(0L), k = integer(0L))
  if (n_pairs == 0L) {
    return(empty)
  }
  other <- setdiff(seq_len(p), c(true_set, weak_set))
  pool <- switch(heredity,
    strong = list(a = true_set, b = true_set, same = TRUE),
    weak = list(a = true_set, b = other, same = FALSE),
    none = list(a = other, b = other, same = TRUE)
  )
  na <- length(pool$a)
  size <- if (pool$same) na * (na - 1) / 2 else na * length(pool$b)
  if (n_pairs > size) {
    stop(call. = FALSE, "Heredity \"", heredity, "\" allows ", size,
      " distinct pairs among the columns available; `n_pairs` is ", n_pairs,
      ".")
  }
  if (size <= 1e5) {
    all_pairs <- if (pool$same) {
      t(utils::combn(pool$a, 2L))
    } else {
      as.matrix(expand.grid(pool$a, pool$b))
    }
    if (pool$same && length(pool$a) == 2L) {
      all_pairs <- matrix(pool$a, nrow = 1L)
    }
    chosen <- all_pairs[sample.int(nrow(all_pairs), n_pairs), , drop = FALSE]
  } else {
    chosen <- matrix(integer(0L), ncol = 2L)
    pick <- function(v) v[sample.int(length(v), 1L)]
    while (nrow(chosen) < n_pairs) {
      j <- pick(pool$a)
      k <- pick(pool$b)
      if (pool$same) {
        if (j == k) next
        jk <- sort(c(j, k))
        j <- jk[1L]
        k <- jk[2L]
      }
      if (!any(chosen[, 1L] == j & chosen[, 2L] == k)) {
        chosen <- rbind(chosen, c(j, k))
      }
    }
  }
  data.frame(j = as.integer(chosen[, 1L]), k = as.integer(chosen[, 2L]))
}


#' Fix the cut points, centre and scale of each pair term on the drawn rows
#' @noRd
#' @keywords internal
.fs_pair_cuts <- function(x, pairs, pair_form) {
  pairs$form <- rep(pair_form, nrow(pairs))
  if (nrow(pairs) == 0L) {
    empty <- numeric(0L)
    return(cbind(pairs, cut_j = empty, cut_k = empty, centre = empty,
      scale = empty))
  }
  cut_at <- function(m) {
    if (pair_form == "product") {
      return(colMeans(m))
    }
    apply(m, 2L, stats::median)
  }
  pairs$cut_j <- cut_at(x[, pairs$j, drop = FALSE])
  pairs$cut_k <- cut_at(x[, pairs$k, drop = FALSE])
  raw <- .fs_pair_raw(x, pairs)
  pairs$centre <- colMeans(raw)
  pairs$scale <- apply(raw, 2L, stats::sd)
  flat <- which(!(pairs$scale > 0))
  if (length(flat)) {
    stop(call. = FALSE, "The pair term of x", pairs$j[flat[1L]], " and x",
      pairs$k[flat[1L]], " is constant over the drawn rows; raise `n` or ",
      "`maf`.")
  }
  pairs
}


#' Raw pair terms, one column per pair, from the stored cut points
#' @noRd
#' @keywords internal
.fs_pair_raw <- function(x, pairs) {
  if (nrow(pairs) == 0L) {
    return(matrix(0, nrow = nrow(x), ncol = 0L))
  }
  xj <- sweep(x[, pairs$j, drop = FALSE], 2L, pairs$cut_j)
  xk <- sweep(x[, pairs$k, drop = FALSE], 2L, pairs$cut_k)
  out <- xj * xk
  for (i in seq_len(nrow(pairs))) {
    out[, i] <- switch(pairs$form[i],
      product = out[, i],
      threshold = (xj[, i] > 0) * (xk[, i] > 0),
      xor = ((xj[, i] > 0) != (xk[, i] > 0)) * 1
    )
  }
  out
}


#' The pairs' contribution to the linear predictor of each row of x
#' @noRd
#' @keywords internal
.fs_pair_part <- function(x, pairs) {
  if (is.null(pairs) || nrow(pairs) == 0L) {
    return(numeric(nrow(x)))
  }
  raw <- .fs_pair_raw(x, pairs)
  std <- sweep(sweep(raw, 2L, pairs$centre), 2L, pairs$scale, `/`)
  drop(std %*% pairs$coef)
}


#' Factor that scales a raw part to a target variance over the drawn rows
#' @noRd
#' @keywords internal
.fs_part_scale <- function(raw, target, flat_message) {
  if (target == 0) {
    return(0)
  }
  if (!(stats::var(raw) > 0)) {
    stop(call. = FALSE, flat_message, ", so no signal can be scaled; ",
      "raise `n` or `maf`.")
  }
  sqrt(target / stats::var(raw))
}


#' Record the shares of latent variance each pair explains
#'
#' Marginal: the share a member explains alone by linear regression of the
#' fixed part on it over the drawn rows. Joint: the variance of the pair's
#' own terms (the members' main effects and the pair term) over the total.
#' @noRd
#' @keywords internal
.fs_pair_shares <- function(x, pairs, beta, fixed, var_total) {
  marginal <- function(cols) {
    vapply(cols, function(j) {
      stats::cov(x[, j], fixed)^2 / (stats::var(x[, j]) * var_total)
    }, numeric(1L))
  }
  pairs$r2_marginal_j <- marginal(pairs$j)
  pairs$r2_marginal_k <- marginal(pairs$k)
  pairs$r2_joint <- vapply(seq_len(nrow(pairs)), function(i) {
    own <- beta[pairs$j[i]] * x[, pairs$j[i]] +
      beta[pairs$k[i]] * x[, pairs$k[i]] +
      .fs_pair_part(x, pairs[i, , drop = FALSE])
    stats::var(own) / var_total
  }, numeric(1L))
  pairs
}


#' Draw a relationship background with population variance `variance`
#' @noRd
#' @keywords internal
.fs_draw_background <- function(x, relmat, variance) {
  if (identical(relmat, "linear")) {
    z <- sweep(x, 2L, colMeans(x))
    mean_diag <- sum(z^2) / nrow(z)
    return(sqrt(variance / mean_diag) * drop(z %*% stats::rnorm(ncol(z))))
  }
  e <- eigen(relmat, symmetric = TRUE)
  root <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow = nrow(relmat))
  sqrt(variance / mean(diag(relmat))) *
    drop(root %*% stats::rnorm(nrow(relmat)))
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
