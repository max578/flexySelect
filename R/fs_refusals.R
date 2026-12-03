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
    registered_in_adr = "selection zoo plan v0.3 section 4",
    plan_field = "fs_method",
    since_version = "0.1.0.9000"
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
    registered_in_adr = "selection zoo plan v0.1 section 7, adapter check 4",
    plan_field = "fs_method",
    since_version = "0.1.0.9000"
  )

  .register_selection_refusal(
    reason_code = "selection_method_route_unavailable",
    description = paste0(
      "fs_select(): the problem has random effects (groups, random slopes ",
      "or a relationship matrix) that the method's route does not carry. ",
      "Native methods fit any of them; a method on another route runs only ",
      "when it declares every structure the problem has in `carries`."
    ),
    message_template = paste0(
      "fs_select(): method `%s` is on the %s route, which does not carry ",
      "the random effects of an fs_problem in this version (%s)."
    ),
    registered_in_adr = "selection zoo plan v0.3 section 4",
    plan_field = "fs_method",
    since_version = "0.1.0.9000"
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
    registered_in_adr = "selection zoo plan v0.3 section 4",
    plan_field = "fs_method",
    since_version = "0.1.0.9000"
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
    registered_in_adr = "selection zoo plan v0.3 section 4",
    plan_field = "fs_method",
    since_version = "0.1.0.9000"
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
    registered_in_adr = "plan/study_layer_build_plan_v0.1_2026-12-01.md B-c",
    plan_field = "fs_method",
    since_version = "0.2.2.9000"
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
    registered_in_adr = "selection zoo plan v0.3 section 4",
    plan_field = "fs_method",
    since_version = "0.1.0.9000"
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
    registered_in_adr = "plan/fs_nested_criteria_v0.1_2026-11-19.md section 2",
    plan_field = "fs_nested",
    since_version = "0.1.0.9000"
  )

  .register_selection_refusal(
    reason_code = "selection_nested_size_cap",
    description = paste0(
      "fs_nested(): every nested candidate is larger than the size cap, the ",
      "smaller of max_size and n - 1 less the random-effect parameters, so ",
      "no candidate can be refitted."
    ),
    message_template = paste0(
      "fs_select(): the nested candidates of method `%s` stop at %s ",
      "columns, which leaves no candidate to refit."
    ),
    registered_in_adr = "plan/fs_nested_criteria_v0.1_2026-11-19.md section 2",
    plan_field = "fs_nested",
    since_version = "0.1.0.9000"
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
    registered_in_adr = "plan/causal_regimes_plan_v0.1_2026-11-26.md section 3",
    plan_field = "fs_from_clone",
    since_version = "0.2.0.9000"
  )

  .register_selection_refusal(
    reason_code = "causal_treatment_not_found",
    description = paste0(
      "fs_from_clone(): the column named as the treatment is not in the ",
      "clone."
    ),
    message_template = "fs_from_clone(): the clone has no column `%s`.",
    registered_in_adr = "plan/causal_regimes_plan_v0.1_2026-11-26.md section 3",
    plan_field = "fs_from_clone",
    since_version = "0.2.0.9000"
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
    registered_in_adr = "plan/causal_regimes_plan_v0.2_2026-11-27.md section 0",
    plan_field = "fs_from_clone",
    since_version = "0.2.0.9000"
  )

  .register_selection_refusal(
    reason_code = "causal_effect_grid_invalid",
    description = paste0(
      "fs_plant(): the planted effect, its shape, the group share or the ",
      "residual correlation is outside what can be planted: one or two ",
      "finite effects, a known shape (\"rise\" or \"none\" for a ",
      "two-valued treatment), r2_group in [0, 1), and rho in (-1, 1) and ",
      "zero for one outcome."
    ),
    message_template = "fs_plant(): %s",
    registered_in_adr = "plan/causal_regimes_plan_v0.1_2026-11-26.md section 3",
    plan_field = "fs_plant",
    since_version = "0.2.0.9000"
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
    registered_in_adr = "plan/causal_m2m3_plan_v0.1_2026-11-28.md section 2",
    plan_field = "fs_regime",
    since_version = "0.2.0.9000"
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
    registered_in_adr = "plan/causal_m2m3_plan_v0.1_2026-11-28.md section 2",
    plan_field = "fs_regime",
    since_version = "0.2.0.9000"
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
    registered_in_adr = "plan/causal_m2m3_plan_v0.1_2026-11-28.md section 2",
    plan_field = "fs_effect",
    since_version = "0.2.0.9000"
  )
}
