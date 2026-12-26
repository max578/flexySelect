# flexySelect -- known issues

This file ships with the package (`system.file("KNOWN_ISSUES.md", package =
"flexySelect")`).

## The shrinkage priors

| Model class | Spelling | INLA | brms | Notes |
|---|---|:-:|:-:|---|
| Ridge shrinkage prior on candidate fixed effects | `fb_penalty(term(...) ~ ridge(scale))` | n/a | fits | A joint shrinkage prior over a declared block of candidate fixed effects: one `normal` prior row per candidate, so the block is targeted exactly and no protected coefficient is touched. Only `fb_select()` takes a shrinkage prior, and it fits its reference model on brms whatever engine fitted the base, carrying the base's structure and priors through and recording this on the certificate. flexyBayes has no INLA route for the block. |
| Laplace shrinkage prior on candidate fixed effects | `fb_penalty(term(...) ~ laplace(scale))` | n/a | fits | One `double_exponential` prior row per candidate. The posterior mean is not a lasso estimate, and the draws carry no exact zeros; the alias `lasso()` says so once per session. Fitted on brms, as for ridge. |
| Elastic-net shrinkage prior on candidate fixed effects | `fb_penalty(term(...) ~ elastic_net(lambda, alpha))` | n/a | fits | The elastic-net density added to the Stan program over the candidate coefficients, so the block is targeted exactly while a protected coefficient keeps its own prior. The hyperparameters are fixed, so the normalising constant does not matter. Fitted on brms, as for ridge. |
| Regularised horseshoe shrinkage prior on candidate fixed effects | `fb_penalty(term(...) ~ regularized_horseshoe(p0))` | n/a | fits | brms's `horseshoe()`, with `par_ratio` set from `p0` and calibrated against the number of resampling units rather than rows. It is a prior on the whole coefficient class, and brms refuses a coefficient prior beside it, so it targets the block exactly only when the base's fixed part is the intercept alone; otherwise it refuses by name. Three ways forward: `laplace()`, `ridge()` or `elastic_net()`, which target the block exactly; `scope = "block"`, which fits the candidates as their own non-linear part beside the protected effects, carries a known variance per row, and is read with the full or posterior-threshold decision; or `scope = "all_fixed"`, under which the protected coefficients also take the horseshoe, the projection search keeps them in every submodel, and the certificate records the approximation. With the default scaling, a candidate column the reference cannot standardise refuses by name: a factor contrast, an interaction product, or a numeric column that another term of the model also reads. `scaling = "none"` accepts them on the scale supplied. Fitted on brms, as for ridge. |
| R2D2 shrinkage prior on candidate fixed effects | `fb_penalty(term(...) ~ r2d2(mean_R2, prec_R2, cons_D2))` | n/a | fits | brms's `R2D2()`, whose scales are stated as explained variance rather than on a coefficient scale, so `p0` is refused for it. It covers the whole coefficient class, with the same rule as the horseshoe: exact only when the base's fixed part is the intercept alone; otherwise `laplace()`, `ridge()` or `elastic_net()`, `scope = "block"`, or `scope = "all_fixed"`. Unstandardised candidate columns refuse as for the horseshoe. Fitted on brms, as for ridge. |

## Issues

1. **Closed: held-out clusters under `prediction = "new_cluster"` are
   relabelled for every grouping term, or the term refuses by name.**
   `fb_select()` gives the assessment rows new labels for every column a
   random term's effect is indexed by: the group of a random intercept, of
   a random slope and of an `ide()` term, every factor of a two-way or
   multi-way interaction, and the inner factor of `diag(f):g`. A `vm()`,
   `ped()` or autoregressive term cannot take a new level and refuses with
   `selection_new_cluster_not_representable`; `prediction = "known_cluster"`
   keeps its levels. A base carrying `us(f):g` or `fa(f, k):g` never
   reaches relabelling: `fb_select()` refuses it by name at the base gate,
   before any fold runs (`selection_base_not_allowlisted`). A base written
   in the brms grammar, such as `y ~ x + (x || g)`, carries its random
   terms into every fold refit. On the benchmark route a two-way
   interaction is one covariance term. With the default
   `covariance = "reml_plugin"` every random term other than an intercept or
   a two-way interaction (a random slope, a multi-way interaction,
   `diag(f):g`, `vm()`) refuses with `selection_covariance_not_buildable`.
   `covariance = "base_model"` reads the fold covariance from a refit of the
   base model and builds random slopes, `diag(f):g`, a single-trial
   `ar1(row):ar1(col)` field and `vm()` or `ped()` known covariances; the
   last three need `prediction = "known_cluster"`. A multi-way interaction still refuses with that code.
2. **Closed: on INLA, a fold refit's default priors read its training
   rows.** Each INLA fold refit in `fb_select()` receives the training rows
   and the assessment rows with the response set to missing. The default
   scale on an uncorrelated random slope's standard deviation and the
   default fixed-effect prior are scaled by covariate standard deviations
   taken over the rows with an observed response, which in a fold refit are
   its training rows, the rows the response-scaled defaults already read. A
   fit with `na_action = "augment"` reads the same rows, so the covariates
   of rows without a response leave its defaults unchanged.
3. **Closed: the selection certificate identifies the values it scored.**
   The score contract that decides whether two arms' out-of-fold scores
   are comparable hashes the values of the response and of every design
   column the arms were scored on. The response is read through the
   model's own transformation, with its offsets, and the design columns
   over all rows before fold-local preprocessing. The values pass through
   a canonical byte encoding that reads the same under every R version,
   and the contract carries a version field. Rescaling a covariate between
   arms (`x1` to `1000 * x1 + 17`), or transforming the response under an
   unchanged name, gives a different contract, and a contract whose hash
   cannot be verified refuses with `selection_score_contract_unverifiable`.
4. **Formula transforms that read other rows are refused on the Bayesian
   selection route.** `fb_select()` refits the model formula on every fold,
   and INLA evaluates it over the fold's training and assessment rows
   together, so `scale(z1)` in a candidate formula was centred and scaled
   with the assessment rows included: in one fold refit a single assessment
   value moved the coefficient of `scale(z1)` from 0.10 to 0.52. The
   Bayesian route (the penalty-free fold refits, the out-of-fold score of
   `benchmark = TRUE`, and the projection's k-fold search) now refuses any
   formula variable whose value on a row depends on other rows with
   `selection_formula_transform_not_fold_local`, before anything is fitted.
   The benchmark workflows learn `scale()`, `poly()`, `splines::ns()` and
   `splines::bs()` on each fold's training rows and apply them to its
   assessment rows, and refuse any other such transform, such as
   `I(x - mean(x))`. *Workaround*: name the untransformed column (a
   penalty's candidate standardisation is learned inside each fold), or
   write the transform as a rule of one row at a time, such as `I(x^2)`.
   *What is open*: carrying the training rows' transform parameters into
   the INLA and brms fold refits.
5. **A fold drop the route cannot write is refused.** `fb_select()` fixes
   each fold's candidate space from the covariates on its training rows
   and drops a candidate column those rows leave unidentified, with `NA`
   for its coefficient and the drop on the certificate. Two routes cannot
   drop a single column, and refuse with
   `selection_fold_candidate_drop_not_representable` before anything is
   fitted. The Bayesian fold refits write the model as formula text, so a
   factor or interaction term with only some of its columns unidentified
   on a fold is refused. The penalised reference's out-of-fold score
   (`benchmark = TRUE` with a penalty) compiles its prior over the whole
   candidate block, so any drop there is refused. The Bayesian refit of a
   frozen support (`fb_select(refit = )`) writes each support column as a
   design column of its own, so it refits such a fold on the columns the
   fold kept. *Workaround*: score the
   candidates with `workflow = "unpenalized_benchmark"` or the `glmnet`
   arm, which drop single columns; cut the folds on a unit whose training
   rows identify every candidate; or remove the unidentified columns from
   `candidates`. *What is open*: single-column drops in the formula
   refits, and a reference prior compiled over each fold's kept columns.
6. **`mirror_ds` and `mirror_mds` do not hold their false discovery rate
   target in small samples or with few true predictors.** The published
   control is asymptotic. With 200 rows, 40 independent columns, slopes of
   0.5 and a target of 0.1, the rate measured for `mirror_mds` was 0.67 with
   no true predictor, 0.17 with 5 and 0.08 with 12. The published rule for
   combining the splits of `mirror_mds` can also return nothing when every
   split selects the same columns. *Workaround*: give `mirror_mds` both
   `plus1 = TRUE` and `ties = "keep"`. In eight simulated settings with a
   target of 0.1 the measured rate was then at most 0.03, and power was at
   least 0.99 with 12 or 20 true predictors. With 5 it was under 0.1, because
   a split must select at least `1 / fdr` columns or none. `ties = "keep"`
   without `plus1 = TRUE` leaves the rate as high as under the published rule.
7. **`slope` can stop before it converges on Poisson counts with strong
   effects.** The solver of the 'SLOPE' package can stall on such data. The
   fit is stopped at 1000 passes and `converged` is `FALSE`. Treat such a
   selection with caution.
8. **The posterior rule `"savs"` depends on the scale of the data.** Its
   source states the threshold without a scale. The package applies the rule
   to standardised columns and, for a Gaussian response, to a response with
   standard deviation 1. Software that standardises differently can select
   other columns.
9. **A penalised path's log predictive density uses the protected model's
   covariance.** Every point of the path shares one fold covariance,
   estimated without the candidates, so variation the selected candidates
   explain is counted in the variances. With strong candidates a path point's
   `nlpd` is higher than under a covariance estimated for the selected model.
   The models of the unpenalised benchmark are scored under their own
   covariance with `covariance = "reml_plugin"`; with
   `covariance = "base_model"` every model shares the refit of the base.
   *Workaround*: with `covariance = "reml_plugin"` and
   `keep_fold_data = TRUE`, `fb_select_refit()` on the selected columns scores
   that model under its own estimate.
10. **A candidate that another term reads is not standardised.** On the
    Bayesian route `x1` beside `x1:x2`, `I(x1^2)`, an offset in `x1` or a
    random slope on `x1` keeps its own scale, and so does its prior. The
    certificate names it. *Workaround*: centre and scale the column in the
    data before the base is fitted.
11. **`fs_nested()` with `"aic"` can run to its size cap** when the columns
    are as many as the rows or more, and so can `"bic"` after an ordering
    fitted to the response, such as `forward_stepwise`. The run warns.
    *Workaround*: use `"ebic"` for such designs.
12. **`fs_accept()` rejects slightly more sound clones than `level` says**
    when the table has many predictors for its rows. With 20 predictors, 60
    real rows and a clone of 300, it rejected 8% at level 0.05.
13. **A base fitted with the scalar argument `prior_vc_sd` cannot be refitted
    on folds.** `fb_refit()` of flexyBayes 0.21.2 stops with "`prior` must be
    an fb_prior() object or NULL", so the Bayesian workflow without a penalty
    and `covariance = "base_model"` stop with it. *Workaround*: state the
    prior with `fb_prior()`, for example
    `prior = fb_prior(sigma ~ half_normal(5), sd(group = "site") ~ half_normal(5))`,
    with scales in the units of the response. On INLA it accepts
    `half_normal()`, `exponential()`, `pc()` and `uniform()`, so the lognormal
    prior of `prior_vc_sd` has no exact equivalent.
14. **Closed in 0.5.1: two kinds of candidate formula gave wrong results in
    `fb_select()` 0.5.0.** They are formulas with a term already in the base,
    as `~ f * g` has when `g` is in the base, and formulas that use a
    variable that is not in the data. `NEWS.md` describes both. Rerun
    analyses that used either.
15. **The projection ranks the candidates on all rows.** Cross-validation
    chooses how many terms to keep, and the ranking fitted to all rows says
    which. The held-out sites therefore influence which terms are reported.
