# fs_regime.R -- the causal arm's graph engine: a linear Gaussian structural
# model read from a dagitty graph with standardised path coefficients, its
# population answers (the estimand, and the coefficient of the treatment
# under any adjustment set), its causal roles, and a library of presets: the
# models of Cinelli, Forney and Pearl (2024) and the cells of Pearl (2010),
# Ding and Miratrix (2015), VanderWeele (2010) and Hahn et al. (2018).


#' A causal regime: a linear structural model on a graph
#'
#' @description
#' Reads a directed acyclic graph and a standardised path coefficient for
#' each edge, and returns the regime's population answers: the causal
#' estimand, whether it is identified by adjustment, and the coefficient of
#' the treatment under any set of controls. [fs_plant()] draws data from a
#' regime, and [fs_score()] with `by = "role"` scores selections against its
#' causal roles.
#'
#' @details
#' **Model.** Every node is a linear combination of its parents plus normal
#' noise, with the noise variance set so that the node has variance 1. A
#' coefficient is therefore a standardised path coefficient, and the
#' covariance of two nodes is the sum of the products of the coefficients
#' along the paths that join them (Wright's rules), which is the algebra
#' Cinelli et al. (2024) use. A node whose parents would explain a variance
#' of 1 or more has no such scaling, and the regime is declined.
#'
#' **Answers.** With \eqn{B} the matrix of coefficients (row the parent,
#' column the child), the total effect is the treatment-outcome entry of
#' \eqn{(I - B)^{-1}} and the direct effect is the treatment-outcome entry of
#' \eqn{B}. The population coefficient of the treatment given a set \eqn{S}
#' is the first entry of \eqn{\Sigma_{AA}^{-1} \Sigma_{AY}}, with \eqn{A} the
#' treatment followed by \eqn{S} and \eqn{\Sigma} the implied covariance.
#' The estimand is identified when `dagitty::adjustmentSets()` returns a set;
#' `sets` holds the minimal ones. When a regime's sample is selected on a
#' node, that node is in every fit, and `sets` holds the controls that are
#' valid together with it.
#'
#' **Roles.** Each observed node other than the treatment and the outcome
#' carries a causal role, and each role a verdict under two label sets:
#' `"disjunctive"`, which drops an instrument as the modified disjunctive
#' cause criterion does (VanderWeele 2019), and
#' `"hahn"`, which keeps it among the confounders (Hahn et al. 2018). A
#' mediator is dropped for the total effect and kept for the direct effect.
#' That label reads the role alone and takes no account of an unobserved
#' common cause of the mediator and the outcome. With one, as in the presets
#' `"cinelli_11v"` and `"vanderweele_moc"`, the direct effect is not
#' identified, and keeping the mediator, though labelled `"keep"`, leaves
#' bias: read `identified` and `verdict` beside the label.
#' The roles of a preset are those of its source. For a graph of your own,
#' give them in `roles`; nodes left out are `"unlabelled"`.
#'
#' **Presets.** `dag` may name a preset; [fs_regimes()] lists them with
#' their sources, verdicts and default coefficients. Every edge into the
#' treatment or the outcome defaults to 0.5 and every other edge to 0.4.
#' Taking the nodes in causal order, a node whose parents would explain 0.8
#' of its variance or more has its incoming coefficients scaled down
#' together until they explain 0.75. The preset `"near_instrument"` departs
#' from this rule: its coefficients are 0.8 on `Z->X`, 0.1 on `Z->Y` and 0.5
#' on `X->Y`. `coef` may replace some or all of a
#' preset's coefficients. The preset `"hahn_ric"` is built from the
#' parameters `rho2`, `kappa2`, `phi2`, `k`, `p` and `seed`, passed in
#' `...` (Hahn et al. 2018, section 3.2).
#'
#' @param dag A dagitty graph, as a string or a `dagitty` object, with its
#'   unobserved nodes marked `[latent]`; or the name of a preset.
#' @param coef A named numeric vector of path coefficients, one per edge,
#'   named `"A->B"`. With a preset, the coefficients to replace.
#' @param treatment,outcome Names of the treatment and outcome nodes.
#' @param estimand `"total"` or `"direct"`. A preset brings its own when
#'   this is not given.
#' @param roles Optional named character vector: the causal role of each
#'   observed node, from `"confounder"`, `"outcome_cause"`, `"instrument"`,
#'   `"mediator"`, `"mediator_descendant"`, `"collider"`, `"butterfly"`,
#'   `"outcome_descendant"`, `"post_treatment"`, `"selection_blocker"`,
#'   `"selection"` and `"spurious"`.
#' @param ... Parameters of the preset `"hahn_ric"`.
#'
#' @returns An object of class `fs_regime`: a list holding the graph, the
#'   nodes in causal order, the coefficient matrix `B`, the residual
#'   variances, the implied covariance `sigma`, the estimand and its value
#'   `effect`, `identified`, the adjustment sets `sets`, the role table
#'   `roles`, and, for a preset, its name, source, verdict, the control the
#'   verdict is about and any selection on a node.
#'
#' @references
#' Cinelli, C., Forney, A., & Pearl, J. (2024). A crash course in good and
#' bad controls. *Sociological Methods & Research*, 53(3), 1071--1104.
#' \doi{10.1177/00491241221099552}
#'
#' Ding, P., & Miratrix, L. W. (2015). To adjust or not to adjust?
#' Sensitivity analysis of M-bias and butterfly-bias. *Journal of Causal
#' Inference*, 3(1), 41--57. \doi{10.1515/jci-2013-0021}
#'
#' Hahn, P. R., Carvalho, C. M., Puelz, D., & He, J. (2018). Regularization
#' and confounding in linear regression for treatment effect estimation.
#' *Bayesian Analysis*, 13(1), 163--182. \doi{10.1214/16-BA1044}
#'
#' Pearl, J. (2010). On a class of bias-amplifying variables that endanger
#' effect estimates. In *Proceedings of the Twenty-Sixth Conference on
#' Uncertainty in Artificial Intelligence* (pp. 417--424). AUAI Press.
#' <https://arxiv.org/abs/1203.3503>
#'
#' VanderWeele, T. J. (2010). Bias formulas for sensitivity analysis for
#' direct and indirect effects. *Epidemiology*, 21(4), 540--551.
#' \doi{10.1097/EDE.0b013e3181df191c}
#'
#' VanderWeele, T. J. (2019). Principles of confounder selection.
#' *European Journal of Epidemiology*, 34(3), 211--219.
#' \doi{10.1007/s10654-019-00494-6}
#'
#' @seealso [fs_regimes()] for the presets, [fs_plant()] to draw from a
#'   regime.
#'
#' @examples
#' if (requireNamespace("dagitty", quietly = TRUE)) {
#'   r <- fs_regime("cinelli_7")
#'   r$effect
#'   r$identified
#'   r$roles
#' }
#'
#' @export
fs_regime <- function(
  dag,
  coef = NULL,
  treatment = "X",
  outcome = "Y",
  estimand = c("total", "direct"),
  roles = NULL,
  ...
) {
  extra <- list(...)
  meta <- NULL
  if (is.character(dag) && length(dag) == 1L &&
      grepl("^[A-Za-z0-9_.]+$", dag) &&
      !dag %in% names(.fs_regime_presets)) {
    .fs_regime_invalid(paste0("`", dag, "` is not a preset. fs_regimes() ",
      "lists the presets; a graph is written \"dag { X -> Y }\"."))
  }
  if (is.character(dag) && length(dag) == 1L &&
      dag %in% names(.fs_regime_presets)) {
    meta <- .fs_regime_preset(dag, extra)
    if (!is.null(roles)) {
      .fs_regime_invalid("a preset brings its own roles.")
    }
    if (!identical(treatment, "X") || !identical(outcome, "Y")) {
      .fs_regime_invalid("a preset's treatment is X and its outcome Y.")
    }
    if (missing(estimand)) {
      estimand <- meta$estimand
    }
    if (!is.null(coef)) {
      if (!is.numeric(coef) || is.null(names(coef)) ||
          any(!names(coef) %in% names(meta$coef))) {
        .fs_regime_invalid(paste0("`coef` must be named by edges of the ",
          "preset: ", paste(names(meta$coef), collapse = ", "), "."))
      }
      meta$coef[names(coef)] <- coef
    }
    coef <- meta$coef
    roles <- meta$roles
    dag <- meta$dag
  } else if (length(extra)) {
    .fs_regime_invalid("parameters in `...` belong to the preset \"hahn_ric\".")
  }
  estimand <- match.arg(estimand)
  r <- .fs_regime_build(dag, coef, treatment, outcome, estimand, roles)
  r$name <- meta$name
  r$source <- meta$source
  r$verdict <- meta$verdict
  r$control <- meta$control
  r$select <- meta$select
  if (!is.null(r$select)) {
    r$sets <- .fs_regime_sets(r$graph, treatment, outcome, estimand,
      r$select$node)
    r$identified <- length(r$sets) > 0L
  }
  r
}


#' The preset causal regimes
#'
#' @description
#' Lists the 27 presets [fs_regime()] accepts by name: the 18 models and
#' two variations of Cinelli, Forney and Pearl (2024), and the cells of
#' Pearl (2010), Ding and Miratrix (2015), VanderWeele (2010), Hahn et
#' al. (2018) and Brookhart et al. (2006), with their sources, verdicts and
#' default coefficients.
#'
#' @details
#' `verdict` is the source's verdict on adjusting for `control`: `"good"`,
#' `"bad"`, `"neutral"`, or `"undecidable"` where no adjustment set exists.
#' `select` names a node on which the sample is selected, with the value
#' and the half-width of the band kept around it. The default coefficients
#' follow the rule in [fs_regime()], except those of `"near_instrument"`,
#' which are set to a strong effect of the control on the treatment and a
#' weak one on the outcome; `"hahn_ric"` lists its parameters instead.
#'
#' @returns A data frame with one row per preset: `name`, `source`,
#'   `estimand`, `control`, `verdict`, `select` and `coef`.
#'
#' @examples
#' fs_regimes()[, c("name", "verdict", "control")]
#'
#' @export
fs_regimes <- function() {
  rows <- lapply(names(.fs_regime_presets), function(nm) {
    p <- .fs_regime_presets[[nm]]
    coef <- if (identical(nm, "hahn_ric")) {
      "parameters rho2 = 0.5, kappa2 = 0.05, phi2 = 0.7, k = 3, p = 30, seed = 1"
    } else {
      cf <- p$coef %||% .fs_regime_default_coef(p$edges)
      paste0(names(cf), " = ", round(cf, 4L), collapse = "; ")
    }
    data.frame(
      name = nm, source = p$source, estimand = p$estimand,
      control = p$control, verdict = p$verdict,
      select = if (is.null(p$select)) NA_character_ else
        sprintf("%s = %s +/- %s", p$select$node, p$select$value,
          p$select$width),
      coef = coef, stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}


#' @export
print.fs_regime <- function(x, ...) {
  cat("<fs_regime>", if (!is.null(x$name)) x$name else "", "\n")
  cat("  ", length(x$nodes), " nodes (", length(x$latent), " latent), ",
    sum(x$B != 0), " edges; ", x$estimand, " effect of ", x$treatment,
    " on ", x$outcome, " = ", signif(x$effect, 4L), "\n", sep = "")
  if (x$identified) {
    sets <- vapply(x$sets, function(s) {
      paste0("{", paste(s, collapse = ", "), "}")
    }, character(1L))
    cat("  identified by adjusting for ", paste(sets, collapse = " or "),
      if (!is.null(x$select)) {
        paste0(", with ", x$select$node, " (the sample is selected on it) ",
          "in every fit")
      }, "\n", sep = "")
  } else {
    cat("  not identified by adjustment\n")
  }
  if (!is.null(x$verdict)) {
    cat("  source verdict on ", x$control, ": ", x$verdict, "\n", sep = "")
  }
  invisible(x)
}


# Population answers ----------------------------------------------------------

#' The regime's estimand: total or direct effect of the treatment
#' @noRd
#' @keywords internal
.fs_regime_effect <- function(r) {
  r$effect
}


#' Population coefficient of the treatment given a set of observed controls
#' @noRd
#' @keywords internal
.fs_regime_slope <- function(r, set = character(0L)) {
  set <- unique(as.character(set))
  allowed <- setdiff(r$observed, c(r$treatment, r$outcome))
  if (any(!set %in% allowed)) {
    stop(call. = FALSE, "A control set must name observed nodes other than ",
      "the treatment and the outcome.")
  }
  a <- c(r$treatment, set)
  s <- r$sigma
  drop(solve(s[a, a, drop = FALSE], s[a, r$outcome]))[[1L]]
}


# Building a regime -----------------------------------------------------------

#' Decline a regime that cannot be read
#' @noRd
#' @keywords internal
.fs_regime_invalid <- function(msg) {
  stop(.fb_refusal_condition("causal_regime_invalid",
    paste0("fs_regime(): ", msg)))
}


#' Order nodes so that every parent precedes its children; NULL on a cycle
#' @noRd
#' @keywords internal
.fs_regime_order <- function(nodes, from, to) {
  out <- character(0L)
  left <- nodes
  while (length(left)) {
    ready <- left[vapply(left, function(v) {
      all(from[to == v] %in% out)
    }, logical(1L))]
    if (!length(ready)) {
      return(NULL)
    }
    out <- c(out, ready)
    left <- setdiff(left, ready)
  }
  out
}


#' Implied covariance of a unit-variance linear model, node by node
#'
#' B is square, named, with nodes in causal order. Returns the covariance
#' and the variance each node's parents explain. The covariance is valid
#' only while every explained variance is below 1.
#' @noRd
#' @keywords internal
.fs_regime_moments <- function(B) {
  p <- nrow(B)
  s <- diag(p)
  dimnames(s) <- dimnames(B)
  explained <- stats::setNames(numeric(p), rownames(B))
  for (i in seq_len(p)) {
    pa <- which(B[, i] != 0)
    if (!length(pa)) {
      next
    }
    b <- B[pa, i]
    explained[[i]] <- drop(crossprod(b, s[pa, pa, drop = FALSE] %*% b))
    if (i > 1L) {
      prev <- seq_len(i - 1L)
      s[prev, i] <- s[i, prev] <- drop(s[prev, pa, drop = FALSE] %*% b)
    }
  }
  list(sigma = s, explained = explained)
}


#' Read a graph and its coefficients into a regime
#' @noRd
#' @keywords internal
.fs_regime_build <- function(dag, coef, treatment, outcome, estimand, roles) {
  if (!requireNamespace("dagitty", quietly = TRUE)) {
    stop(call. = FALSE, "fs_regime(): reading a graph needs 'dagitty', ",
      "which is not installed.")
  }
  g <- if (inherits(dag, "dagitty")) {
    dag
  } else if (is.character(dag) && length(dag) == 1L) {
    tryCatch(dagitty::dagitty(dag), error = function(e) {
      .fs_regime_invalid(paste0("the graph does not parse: ",
        conditionMessage(e)))
    })
  } else {
    .fs_regime_invalid("`dag` must be a dagitty string or object, or a preset.")
  }
  ed <- dagitty::edges(g)
  if (nrow(ed) && any(as.character(ed$e) != "->")) {
    .fs_regime_invalid("every edge must be directed (->).")
  }
  from <- as.character(ed$v)
  to <- as.character(ed$w)
  nodes <- names(g)
  latent <- as.character(dagitty::latents(g))
  observed <- setdiff(nodes, latent)
  if (!is.character(treatment) || length(treatment) != 1L ||
      !is.character(outcome) || length(outcome) != 1L ||
      !treatment %in% observed || !outcome %in% observed ||
      identical(treatment, outcome)) {
    .fs_regime_invalid(paste0("the treatment and the outcome must be two ",
      "distinct observed nodes of the graph."))
  }
  order <- .fs_regime_order(nodes, from, to)
  if (is.null(order)) {
    .fs_regime_invalid("the graph has a cycle.")
  }
  edge_names <- paste0(from, "->", to)
  if (!is.numeric(coef) || is.null(names(coef)) || anyNA(names(coef)) ||
      anyDuplicated(names(coef)) || !setequal(names(coef), edge_names) ||
      any(!is.finite(coef))) {
    .fs_regime_invalid(paste0("`coef` must hold one finite coefficient for ",
      "each edge, named ", paste(edge_names, collapse = ", "), "."))
  }
  coef <- coef[edge_names]

  B <- matrix(0, length(order), length(order), dimnames = list(order, order))
  B[cbind(from, to)] <- coef
  mom <- .fs_regime_moments(B)
  over <- names(mom$explained)[mom$explained >= 1 - 1e-8]
  if (length(over)) {
    stop(.fb_refusal_condition("causal_regime_infeasible",
      paste0("fs_regime(): the parents of ", paste(over, collapse = ", "),
        " explain a variance of 1 or more, so no unit-variance scaling ",
        "exists. Use smaller coefficients on the edges into ",
        paste(over, collapse = ", "), ".")))
  }
  effect <- if (estimand == "total") {
    solve(diag(length(order)) - B)[treatment, outcome]
  } else {
    B[treatment, outcome]
  }
  sets <- .fs_regime_sets(g, treatment, outcome, estimand)

  candidates <- setdiff(observed, c(treatment, outcome))
  candidates <- order[order %in% candidates]
  role <- stats::setNames(rep("unlabelled", length(candidates)), candidates)
  if (!is.null(roles)) {
    if (!is.character(roles) || is.null(names(roles)) ||
        any(!names(roles) %in% candidates) ||
        any(!roles %in% names(.fs_role_verdicts))) {
      .fs_regime_invalid(paste0("`roles` must name observed nodes other ",
        "than the treatment and outcome, with roles from ",
        paste(names(.fs_role_verdicts), collapse = ", "), "."))
    }
    role[names(roles)] <- roles
  }
  role_table <- data.frame(
    node = candidates, role = unname(role),
    disjunctive = .fs_role_verdict(role, "disjunctive", estimand),
    hahn = .fs_role_verdict(role, "hahn", estimand),
    stringsAsFactors = FALSE
  )

  structure(list(
    dag = if (is.character(dag)) dag else as.character(g),
    graph = g, nodes = order, latent = latent,
    observed = order[order %in% observed],
    treatment = treatment, outcome = outcome, estimand = estimand,
    coef = coef, B = B, resid = 1 - mom$explained, sigma = mom$sigma,
    effect = effect, identified = length(sets) > 0L, sets = sets,
    roles = role_table
  ), class = "fs_regime")
}


#' Minimal adjustment sets, less a node that is in every fit
#'
#' dagitty puts a node marked as adjusted in every set it returns.
#' @noRd
#' @keywords internal
.fs_regime_sets <- function(g, treatment, outcome, estimand, always = NULL) {
  if (!is.null(always)) {
    dagitty::adjustedNodes(g) <- always
  }
  sets <- dagitty::adjustmentSets(g, treatment, outcome, type = "minimal",
    effect = estimand)
  lapply(sets, function(s) setdiff(as.character(s), always))
}


# Roles -----------------------------------------------------------------------

# Verdict of each role under the two label sets, for the total effect. A
# mediator is kept for the direct effect (see .fs_role_verdict()).
.fs_role_verdicts <- list(
  confounder = c(disjunctive = "keep", hahn = "keep"),
  outcome_cause = c(disjunctive = "keep", hahn = "keep"),
  instrument = c(disjunctive = "drop", hahn = "keep"),
  mediator = c(disjunctive = "drop", hahn = "drop"),
  mediator_descendant = c(disjunctive = "drop", hahn = "drop"),
  collider = c(disjunctive = "drop", hahn = "drop"),
  butterfly = c(disjunctive = "none", hahn = "none"),
  outcome_descendant = c(disjunctive = "drop", hahn = "drop"),
  post_treatment = c(disjunctive = "neutral", hahn = "neutral"),
  selection_blocker = c(disjunctive = "keep", hahn = "keep"),
  selection = c(disjunctive = "keep", hahn = "keep"),
  spurious = c(disjunctive = "drop", hahn = "drop"),
  unlabelled = c(disjunctive = NA_character_, hahn = NA_character_)
)


#' Verdict on keeping a node of each role, under one label set
#' @noRd
#' @keywords internal
.fs_role_verdict <- function(role, label_set, estimand) {
  v <- vapply(role, function(r) .fs_role_verdicts[[r]][[label_set]],
    character(1L))
  if (estimand == "direct") {
    v[role == "mediator"] <- "keep"
  }
  unname(v)
}


# Presets ---------------------------------------------------------------------

#' One preset with its default coefficients, or the hahn_ric cell
#' @noRd
#' @keywords internal
.fs_regime_preset <- function(name, extra) {
  p <- .fs_regime_presets[[name]]
  if (identical(name, "hahn_ric")) {
    p <- do.call(.fs_regime_hahn, extra)
  } else if (length(extra)) {
    .fs_regime_invalid("parameters in `...` belong to the preset \"hahn_ric\".")
  }
  coef <- p$coef %||% .fs_regime_default_coef(p$edges)
  stmt <- c(sub("->", " -> ", p$edges, fixed = TRUE),
    if (length(p$latent)) paste(p$latent, "[latent]"),
    p$isolated)
  list(
    name = name,
    dag = paste0("dag {\n", paste(stmt, collapse = "\n"), "\n}"),
    coef = coef, roles = p$roles, estimand = p$estimand,
    verdict = p$verdict, control = p$control, select = p$select,
    source = p$source
  )
}


#' Default coefficients: 0.5 into X and Y, 0.4 elsewhere, scaled down at a
#' node whose parents would explain 0.8 or more of its variance
#' @noRd
#' @keywords internal
.fs_regime_default_coef <- function(edges) {
  parts <- strsplit(edges, "->", fixed = TRUE)
  from <- vapply(parts, `[[`, character(1L), 1L)
  to <- vapply(parts, `[[`, character(1L), 2L)
  order <- .fs_regime_order(unique(c(from, to)), from, to)
  coef <- stats::setNames(ifelse(to %in% c("X", "Y"), 0.5, 0.4), edges)
  B <- matrix(0, length(order), length(order), dimnames = list(order, order))
  for (v in order) {
    into <- to == v
    if (!any(into)) {
      next
    }
    B[cbind(from[into], to[into])] <- coef[into]
    explained <- .fs_regime_moments(B)$explained[[v]]
    if (explained >= 0.8) {
      coef[into] <- coef[into] * sqrt(0.75 / explained)
      B[cbind(from[into], to[into])] <- coef[into]
    }
  }
  coef
}


#' The regularisation-induced confounding cell of Hahn et al. (2018, 3.2)
#'
#' Controls W1..Wp are independent. The first 2k drive the treatment with
#' equal weights, ||beta_c||^2 = rho2; controls k+1..3k drive the outcome
#' directly with N(0, 1) weights drawn under `seed`, rescaled so that
#' ||beta_d||^2 = phi2. The outcome is alpha X + W (beta_d - alpha beta_c)
#' plus noise, with alpha^2 (1 - rho2) = kappa2.
#' @noRd
#' @keywords internal
.fs_regime_hahn <- function(rho2 = 0.5, kappa2 = 0.05, phi2 = 0.7, k = 3L,
                            p = 30L, seed = 1L) {
  ok <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!ok(rho2) || !ok(kappa2) || !ok(phi2) || rho2 <= 0 || rho2 >= 1 ||
      kappa2 <= 0 || phi2 < 0 || kappa2 + phi2 >= 1 ||
      !.fs_is_count(k, 1L) || !.fs_is_count(p, 3L * k) || !ok(seed)) {
    .fs_regime_invalid(paste0("hahn_ric needs rho2 in (0, 1), kappa2 > 0, ",
      "phi2 >= 0 with kappa2 + phi2 < 1, a whole k >= 1, p >= 3k and a seed."))
  }
  k <- as.integer(k)
  p <- as.integer(p)
  w <- paste0("W", seq_len(p))
  alpha <- sqrt(kappa2 / (1 - rho2))
  beta_c <- numeric(p)
  beta_c[seq_len(2L * k)] <- sqrt(rho2 / (2L * k))
  beta_d <- numeric(p)
  idx_d <- (k + 1L):(3L * k)
  draw <- .fb_sel_with_seed(seed, stats::rnorm(2L * k))
  beta_d[idx_d] <- draw * sqrt(phi2 / sum(draw^2))
  to_y <- beta_d - alpha * beta_c
  into_x <- which(beta_c != 0)
  into_y <- which(to_y != 0)
  edges <- c(paste0(w[into_x], "->X"), paste0(w[into_y], "->Y"), "X->Y")
  coef <- stats::setNames(c(beta_c[into_x], to_y[into_y], alpha), edges)
  roles <- stats::setNames(rep("spurious", p), w)
  roles[seq_len(2L * k)] <- "confounder"
  roles[(2L * k + 1L):(3L * k)] <- "outcome_cause"
  list(
    edges = edges, coef = coef, latent = character(0L),
    isolated = setdiff(w, c(w[into_x], w[into_y])),
    roles = roles, estimand = "total", control = "W1",
    verdict = "good", select = NULL,
    source = .fs_regime_presets$hahn_ric$source
  )
}


.fs_cinelli <- function(model, figure, page) {
  sprintf("Cinelli, Forney and Pearl (2024), %s, %s, %s", model, figure, page)
}

# The 18 models and two variations of Cinelli, Forney and Pearl (2024),
# with edges and verdicts as printed in the paper, then the literature
# cells. `control` is the node the verdict is about.
.fs_regime_presets <- list(
  cinelli_1 = list(edges = c("Z->X", "Z->Y", "X->Y"),
    roles = c(Z = "confounder"), estimand = "total", control = "Z",
    verdict = "good", source = .fs_cinelli("Model 1", "Fig. 1a", "p.1075")),
  cinelli_2 = list(edges = c("Z->X", "U->Z", "U->Y", "X->Y"), latent = "U",
    roles = c(Z = "confounder"), estimand = "total", control = "Z",
    verdict = "good", source = .fs_cinelli("Model 2", "Fig. 1b", "p.1075")),
  cinelli_3 = list(edges = c("U->X", "U->Z", "Z->Y", "X->Y"), latent = "U",
    roles = c(Z = "confounder"), estimand = "total", control = "Z",
    verdict = "good", source = .fs_cinelli("Model 3", "Fig. 1c", "p.1075")),
  cinelli_4 = list(edges = c("Z->X", "Z->M", "X->M", "M->Y"),
    roles = c(Z = "confounder", M = "mediator"), estimand = "total",
    control = "Z", verdict = "good",
    source = .fs_cinelli("Model 4", "Fig. 2a", "p.1076")),
  cinelli_5 = list(edges = c("Z->X", "U->Z", "U->M", "X->M", "M->Y"),
    latent = "U", roles = c(Z = "confounder", M = "mediator"),
    estimand = "total", control = "Z", verdict = "good",
    source = .fs_cinelli("Model 5", "Fig. 2b", "p.1076")),
  cinelli_6 = list(edges = c("U->X", "U->Z", "Z->M", "X->M", "M->Y"),
    latent = "U", roles = c(Z = "confounder", M = "mediator"),
    estimand = "total", control = "Z", verdict = "good",
    source = .fs_cinelli("Model 6", "Fig. 2c", "p.1076")),
  cinelli_7 = list(edges = c("U1->X", "U1->Z", "U2->Z", "U2->Y", "X->Y"),
    latent = c("U1", "U2"), roles = c(Z = "collider"), estimand = "total",
    control = "Z", verdict = "bad",
    source = .fs_cinelli("Model 7", "Fig. 3", "p.1076")),
  cinelli_7v = list(
    edges = c("U1->X", "U1->Z", "U2->Z", "U2->Y", "X->Y", "Z->Y"),
    latent = c("U1", "U2"), roles = c(Z = "butterfly"), estimand = "total",
    control = "Z", verdict = "undecidable",
    source = .fs_cinelli("Model 7 variation", "Fig. 4", "p.1077")),
  cinelli_8 = list(edges = c("X->Y", "Z->Y"),
    roles = c(Z = "outcome_cause"), estimand = "total", control = "Z",
    verdict = "neutral", source = .fs_cinelli("Model 8", "Fig. 5", "p.1078")),
  cinelli_9 = list(edges = c("Z->X", "X->Y"),
    roles = c(Z = "instrument"), estimand = "total", control = "Z",
    verdict = "neutral", source = .fs_cinelli("Model 9", "Fig. 6", "p.1078")),
  cinelli_10 = list(edges = c("Z->X", "U->X", "U->Y", "X->Y"), latent = "U",
    roles = c(Z = "instrument"), estimand = "total", control = "Z",
    verdict = "bad", source = .fs_cinelli("Model 10", "Fig. 7", "p.1079")),
  cinelli_11 = list(edges = c("X->Z", "Z->Y"),
    roles = c(Z = "mediator"), estimand = "total", control = "Z",
    verdict = "bad", source = .fs_cinelli("Model 11", "Fig. 8a", "p.1079")),
  cinelli_11v = list(edges = c("X->Z", "Z->Y", "U->Z", "U->Y"), latent = "U",
    roles = c(Z = "mediator"), estimand = "direct", control = "Z",
    verdict = "bad",
    source = .fs_cinelli("Model 11 variation", "Fig. 9", "p.1080")),
  cinelli_12 = list(edges = c("X->M", "M->Y", "M->Z"),
    roles = c(M = "mediator", Z = "mediator_descendant"), estimand = "total",
    control = "Z", verdict = "bad",
    source = .fs_cinelli("Model 12", "Fig. 8b", "p.1079")),
  cinelli_13 = list(edges = c("X->M", "M->Y", "Z->M"),
    roles = c(M = "mediator", Z = "outcome_cause"), estimand = "total",
    control = "Z", verdict = "neutral",
    source = .fs_cinelli("Model 13", "Fig. 10", "p.1080")),
  cinelli_14 = list(edges = c("X->Y", "X->Z"),
    roles = c(Z = "post_treatment"), estimand = "total", control = "Z",
    verdict = "neutral",
    source = .fs_cinelli("Model 14", "Fig. 11a", "p.1081")),
  cinelli_15 = list(edges = c("X->Y", "X->Z", "Z->W", "U->W", "U->Y"),
    latent = "U", roles = c(Z = "selection_blocker", W = "selection"),
    estimand = "total", control = "Z", verdict = "neutral",
    select = list(node = "W", value = 0, width = 0.1),
    source = .fs_cinelli("Model 15", "Fig. 11b", "p.1081")),
  cinelli_16 = list(edges = c("X->Y", "X->Z", "U->Z", "U->Y"), latent = "U",
    roles = c(Z = "collider"), estimand = "total", control = "Z",
    verdict = "bad", source = .fs_cinelli("Model 16", "Fig. 12a", "p.1082")),
  cinelli_17 = list(edges = c("X->Y", "X->Z", "Y->Z"),
    roles = c(Z = "collider"), estimand = "total", control = "Z",
    verdict = "bad", source = .fs_cinelli("Model 17", "Fig. 12b", "p.1082")),
  cinelli_18 = list(edges = c("X->Y", "Y->Z"),
    roles = c(Z = "outcome_descendant"), estimand = "total", control = "Z",
    verdict = "bad", source = .fs_cinelli("Model 18", "Fig. 13", "p.1082")),
  pearl_2010_fig2 = list(edges = c("Z->X", "U->X", "U->Y", "X->Y", "Z->Y"),
    latent = "U", roles = c(Z = "confounder"), estimand = "total",
    control = "Z", verdict = "undecidable",
    source = "Pearl (2010), Fig. 2, eqs. (8) and (9)"),
  near_instrument = list(edges = c("Z->X", "Z->Y", "X->Y"),
    coef = c("Z->X" = 0.8, "Z->Y" = 0.1, "X->Y" = 0.5),
    roles = c(Z = "confounder"), estimand = "total", control = "Z",
    verdict = "good",
    source = paste0("Brookhart et al. (2006), experiment 2, in linear form: ",
      "a confounder with a strong effect on the treatment and a weak one ",
      "on the outcome")),
  ding_miratrix_m = list(
    edges = c("U->X", "U->M", "W->M", "W->Y"),
    latent = c("U", "W"), roles = c(M = "collider"), estimand = "total",
    control = "M", verdict = "bad",
    source = "Ding and Miratrix (2015), Fig. 2 with rho = 0"),
  ding_miratrix_m_rho = list(
    edges = c("C->U", "C->W", "U->X", "U->M", "W->M", "W->Y"),
    latent = c("C", "U", "W"), roles = c(M = "collider"), estimand = "total",
    control = "M", verdict = "undecidable",
    source = paste0("Ding and Miratrix (2015), Fig. 2; corr(U, W) = rho is ",
      "the product of the coefficients on C->U and C->W")),
  ding_miratrix_butterfly = list(
    edges = c("U->M", "W->M", "U->X", "M->X", "W->Y", "M->Y"),
    latent = c("U", "W"), roles = c(M = "butterfly"), estimand = "total",
    control = "M", verdict = "undecidable",
    source = "Ding and Miratrix (2015), Fig. 6"),
  vanderweele_moc = list(edges = c("X->M", "M->Y", "U->M", "U->Y", "X->Y"),
    latent = "U", roles = c(M = "mediator"), estimand = "direct",
    control = "M", verdict = "bad",
    source = "VanderWeele (2010), Fig. 1, Theorem 1 and Corollary 1"),
  hahn_ric = list(roles = NULL, estimand = "total", control = "W1",
    verdict = "good",
    source = "Hahn, Carvalho, Puelz and He (2018), section 3.2")
)
