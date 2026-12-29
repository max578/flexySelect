# fs_refusals.R -- the refusal codes of the method registry: a method asked
# for a response family it does not fit, a method whose backend package is
# not installed, a method whose route cannot carry the problem's random
# effects, a method that requires a random structure the problem lacks, a
# method that cannot fit two of the problem's structures together, and a
# grouped penalty on a problem with no column blocks. The first four have
# triggering tests in test-fs-select.R, the combined-structures code in
# test-fs-wavec-plmmr.R, the grouping code in test-fs-route2.R.

.populate_refusal_registry_fs <- function() {
  .register_selection_refusal(
    reason_code = "selection_method_family_unsupported",
    description = paste0(
      "fs_select(): the problem's response family is not among the families ",
      "the method declares. The method is not run."
    ),
    message_template = paste0(
      "fs_select(): method `%s` fits %s responses, and the problem's ",
      "response is %s."
    ),
    plan_field = "fs_method",
    since_version = "0.2.0"
  )

  .register_selection_refusal(
    reason_code = "selection_method_backend_absent",
    description = paste0(
      "fs_select(): a package the method declares as its backend is not ",
      "installed. The refusal names the package and the line that installs ",
      "it, and no other backend is substituted."
    ),
    message_template = paste0(
      "fs_select(): method `%s` needs package `%s`, which is not installed. ",
      "Install it with install.packages(\"%s\")."
    ),
    plan_field = "fs_method",
    since_version = "0.2.0"
  )

  .register_selection_refusal(
    reason_code = "selection_method_route_unavailable",
    description = paste0(
      "fs_select(): the problem has random effects (groups, random slopes ",
      "or a relationship matrix) that the method does not carry. On every ",
      "route, a method runs only when it declares every structure the ",
      "problem has in `carries`."
    ),
    message_template = paste0(
      "fs_select(): method `%s` is on the %s route and does not carry ",
      "these random effects of the fs_problem: %s."
    ),
    plan_field = "fs_method",
    since_version = "0.2.0"
  )

  .register_selection_refusal(
    reason_code = "selection_method_structure_absent",
    description = paste0(
      "fs_select(): the method declares in `requires` a random structure ",
      "(groups, random slopes or a relationship matrix) it cannot run ",
      "without, and the problem lacks it. The method is not run."
    ),
    message_template = paste0(
      "fs_select(): method `%s` needs these random effects, which the ",
      "fs_problem lacks: %s."
    ),
    plan_field = "fs_method",
    since_version = "0.2.0"
  )

  .register_selection_refusal(
    reason_code = "selection_method_structures_combined",
    description = paste0(
      "fs_select(): the method fits each of two random structures of the ",
      "problem on its own, but not both together, and the problem has ",
      "both. The method raises the refusal before fitting."
    ),
    message_template = paste0(
      "fs_select(): method `%s` fits one of these random effects at a ",
      "time, and the fs_problem has all of them: %s."
    ),
    plan_field = "fs_method",
    since_version = "0.2.0"
  )

  .register_selection_refusal(
    reason_code = "selection_method_cannot_protect",
    description = paste0(
      "fs_select(): the problem has protected columns, such as the ",
      "treatment of a causal problem, that every fit must keep unpenalised, ",
      "and the method does not declare `protects`. Selecting without them ",
      "would answer a different question, so the method is not run."
    ),
    message_template = paste0(
      "fs_select(): method `%s` cannot keep the protected columns of the ",
      "fs_problem (%s) in its fits."
    ),
    plan_field = "fs_method",
    since_version = "0.3.0"
  )

  .register_selection_refusal(
    reason_code = "selection_method_treatment_undefined",
    description = paste0(
      "fs_select(): the method selects covariates for the effect of one ",
      "treatment, which it reads from the problem's protected column, and ",
      "the problem has none or several. The method is not run."
    ),
    message_template = paste0(
      "fs_select(): method `%s` reads the treatment from the one protected ",
      "column of the fs_problem, and this problem has %s. Give the treatment ",
      "as `protect` in fs_problem()."
    ),
    plan_field = "fs_method",
    since_version = "0.6.0"
  )

  .register_selection_refusal(
    reason_code = "selection_method_treatment_not_two_valued",
    description = paste0(
      "fs_select(): the method models the probability of treatment, and the ",
      "problem's treatment takes more than two values. The method is not run."
    ),
    message_template = paste0(
      "fs_select(): method `%s` models a treatment with two values, and ",
      "this one has %s."
    ),
    plan_field = "fs_method",
    since_version = "0.6.0"
  )

  .register_selection_refusal(
    reason_code = "selection_method_rows_too_few",
    description = paste0(
      "fs_select(): the method fits every candidate column unpenalised in a ",
      "first model, and the problem has too few rows for it. The method is ",
      "not run."
    ),
    message_template = paste0(
      "fs_select(): method `%s` fits the response on all %s candidates ",
      "unpenalised, which needs at least %s rows, and the problem has %s."
    ),
    plan_field = "fs_method",
    since_version = "0.6.0"
  )

  .register_selection_refusal(
    reason_code = "selection_method_grouping_absent",
    description = paste0(
      "fs_select(): a grouped penalty was asked of a problem whose column ",
      "blocks are all single columns. Such a grouping groups nothing and ",
      "the penalty would be the ungrouped one under the grouped name, so ",
      "the method is not run."
    ),
    message_template = paste0(
      "fs_select(): method `%s` penalises column blocks, and every block ",
      "of the problem holds one column."
    ),
    plan_field = "fs_method",
    since_version = "0.2.0"
  )

  .register_selection_refusal(
    reason_code = "selection_method_columns_too_few",
    description = paste0(
      "fs_select(): the problem has fewer candidate columns than the ",
      "method can work with: the backend needs at least two, or no number ",
      "of columns per subsample meets the error target. The method is not ",
      "run."
    ),
    message_template = paste0(
      "fs_select(): method `%s` needs at least %s columns, and it was ",
      "given %s."
    ),
    plan_field = "fs_method",
    since_version = "0.5.0"
  )

  .register_selection_refusal(
    reason_code = "selection_method_columns_constant",
    description = paste0(
      "fs_select(): every candidate column of the problem holds a single ",
      "value, so no column can explain the response. No method is run."
    ),
    message_template = paste0(
      "fs_select(): method `%s` has nothing to select from: each of the %s ",
      "candidate columns of the fs_problem holds a single value."
    ),
    plan_field = "fs_problem",
    since_version = "0.5.0"
  )

  .register_selection_refusal(
    reason_code = "selection_nested_fold_ordering_failed",
    description = paste0(
      "fs_nested(): a criterion that uses folds orders the columns again on ",
      "the training rows of each fold, and the base method stopped with an ",
      "error on one of them. No error is estimated from the other folds."
    ),
    message_template = paste0(
      "fs_select(): criterion \"%s\" orders the columns inside each fold, ",
      "and method `%s` failed on the training rows of fold %s: %s"
    ),
    plan_field = "fs_nested",
    since_version = "0.5.0"
  )

  .register_selection_refusal(
    reason_code = "selection_nested_ordering_absent",
    description = paste0(
      "fs_nested(): the base method returned neither a path nor scores, so ",
      "it gives no order by which to nest candidate sets. No candidate is ",
      "refitted."
    ),
    message_template = paste0(
      "fs_select(): method `%s` returned neither a path nor scores, so it ",
      "gives no order to nest candidates by."
    ),
    plan_field = "fs_nested",
    since_version = "0.2.0"
  )

  .register_selection_refusal(
    reason_code = "selection_nested_size_cap",
    description = paste0(
      "fs_nested(): every nested candidate is larger than the size cap, the ",
      "smaller of max_size and half of n - 1 less the random-effect ",
      "parameters, so no candidate can be refitted."
    ),
    message_template = paste0(
      "fs_select(): the nested candidates of method `%s` stop at %s ",
      "columns, which leaves no candidate to refit."
    ),
    plan_field = "fs_nested",
    since_version = "0.2.0"
  )

  .register_selection_refusal(
    reason_code = "causal_clone_mode_not_null",
    description = paste0(
      "fs_from_clone(): the masque clone was made in a mode other than ",
      "\"null\", so values of the real table may survive in it and a ",
      "truth planted on it is not the whole truth. The clone is not read."
    ),
    message_template = paste0(
      "fs_from_clone(): the clone was made in \"%s\" mode. Only a \"null\" ",
      "clone keeps no value of the real table."
    ),
    plan_field = "fs_from_clone",
    since_version = "0.3.0"
  )

  .register_selection_refusal(
    reason_code = "causal_treatment_not_found",
    description = paste0(
      "fs_from_clone(): the column named as the treatment is not in the ",
      "clone."
    ),
    message_template = "fs_from_clone(): the clone has no column `%s`.",
    plan_field = "fs_from_clone",
    since_version = "0.3.0"
  )

  .register_selection_refusal(
    reason_code = "causal_treatment_levels_unsupported",
    description = paste0(
      "fs_from_clone(): the treatment takes fewer than two distinct values ",
      "on the rows kept, so no effect of it can be planted or estimated."
    ),
    message_template = paste0(
      "fs_from_clone(): the treatment `%s` takes %s distinct value(s) on ",
      "the rows kept, and an effect needs at least two."
    ),
    plan_field = "fs_from_clone",
    since_version = "0.3.0"
  )

  .register_selection_refusal(
    reason_code = "causal_effect_grid_invalid",
    description = paste0(
      "fs_plant(): the planted effect, its shape, the group share or the ",
      "residual correlation is outside what can be planted: one or two ",
      "finite effects, a known shape (\"rise\" or \"none\" for a ",
      "two-valued treatment), r2_group in [0, 1) and zero without groups, ",
      "and rho in (-1, 1) and zero for one outcome."
    ),
    message_template = "fs_plant(): %s",
    plan_field = "fs_plant",
    since_version = "0.3.0"
  )

  .register_selection_refusal(
    reason_code = "causal_regime_invalid",
    description = paste0(
      "fs_regime(): the graph cannot be read as a causal regime: it does ",
      "not parse, has an undirected edge or a cycle, lacks the treatment or ",
      "outcome as observed nodes, or its coefficients are missing, extra or ",
      "not finite."
    ),
    message_template = "fs_regime(): %s",
    plan_field = "fs_regime",
    since_version = "0.3.0"
  )

  .register_selection_refusal(
    reason_code = "causal_regime_infeasible",
    description = paste0(
      "fs_regime(): the parents of a node would explain a variance of 1 or ",
      "more, so the node cannot be scaled to unit variance and the ",
      "coefficients are not standardised path coefficients."
    ),
    message_template = paste0(
      "fs_regime(): the parents of %s explain a variance of 1 or more."
    ),
    plan_field = "fs_regime",
    since_version = "0.3.0"
  )

  .register_selection_refusal(
    reason_code = "causal_effect_not_identified",
    description = paste0(
      "fs_effect(): `adjust = \"valid\"` asks for an adjustment set, and ",
      "the regime's estimand has none, so no adjusted fit estimates it. ",
      "Such a cell is generated and scored but never ranked."
    ),
    message_template = paste0(
      "fs_effect(): the %s effect in regime `%s` has no valid adjustment set."
    ),
    plan_field = "fs_effect",
    since_version = "0.3.0"
  )

  .register_selection_refusal(
    reason_code = "causal_optimal_set_not_determined",
    description = paste0(
      "fs_run(): the reference \"optimal\" was asked for in a regime whose ",
      "estimand is identified but whose optimal set is not determined: the ",
      "estimand is a direct effect, or the graph does not give the set and ",
      "the regime has more observed controls than are searched."
    ),
    message_template = "fs_run(): mechanism `%s` has %s",
    plan_field = "fs_run",
    since_version = "0.5.0"
  )

  .register_selection_refusal(
    reason_code = "causal_confounding_unreachable",
    description = paste0(
      "fs_plant(): the rows given cannot carry the confounding pattern: a ",
      "column of the pattern is absent or takes one value, or no treatment ",
      "probabilities strictly between 0 and 1 give the stated differences."
    ),
    message_template = paste0(
      "fs_plant(): the rows of `x` cannot carry this pattern: %s"
    ),
    plan_field = "fs_plant",
    since_version = "0.7.0"
  )

  .register_selection_refusal(
    reason_code = "causal_treatment_randomised",
    description = paste0(
      "fs_plant(): a confounding pattern was asked for on a clone whose ",
      "treatment has the role \"design\". It was randomised, so it is not ",
      "confounded and is not redrawn."
    ),
    message_template = paste0(
      "fs_plant(): the treatment `%s` is part of the design of the trial."
    ),
    plan_field = "fs_plant",
    since_version = "0.7.0"
  )
}
