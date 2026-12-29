# flexySelect 0.7.0

A clone of your table can now carry the confounding of the real one, with a
treatment effect you choose, so methods of adjustment can be compared on it.

## Changes in behaviour

* `fs_from_clone()` reads factor, character and logical covariates, as
  indicator columns. Earlier versions left them out with a message, so the
  same call can now return more columns. Name the covariates in `covariates`
  to keep the earlier set. A missing level is replaced by the most frequent
  one.

## New features

* `fs_confounding()` reads from a table how the two arms of a treatment
  differ in each covariate and how each covariate relates to the outcome.
* `fs_plant(confounding = )` draws a treatment with those differences and an
  outcome with those relations, and records the planted effect and the bias
  expected without adjustment. The pattern can also be written by hand. A
  pattern that the rows cannot carry is declined, and the message names the
  column.
* `fs_confounding()` on the real table, and `fs_plant(confounding = )` on the
  rows it is given, warn about a factor level with under 5% of the rows or
  under 3 rows in an arm. `min_level` changes the share in `fs_plant()`.
* `as.data.frame()` gives the rows of a simulation as one table. After
  `fs_plant()` on a clone or a data frame, the columns have their own names
  and factors are whole.
* The vignette "Choosing controls for a treatment effect" has a worked
  example on birth weights.

# flexySelect 0.6.0

Two selectors choose the covariates to adjust for when the aim is a treatment
effect.

## New features

* `post_double` keeps every candidate chosen by a lasso of the treatment or by
  a lasso of the response, with the plug-in penalty of Belloni, Chernozhukov
  and Hansen (2014).
* `outcome_adaptive_lasso` models a two-valued treatment and penalises each
  candidate by its weakness in the response model (Shortreed and Ertefaie,
  2017). It selects fewer unneeded candidates than the authors' code, which
  counts very small coefficients as selected.
* Both read the treatment from the protected column of `fs_problem()`, and
  decline problems outside their setting by name. `?fs_methods` states their
  limits.
* `mirror_mds` has two options, off by default. `plus1 = TRUE` uses the more
  cautious cutoff of the knockoff+ filter, and `ties = "keep"` stops splits
  that all agree from giving an empty selection. In eight simulated settings
  the two together held the false discovery rate under its target, and with
  few true predictors they usually selected nothing. See `KNOWN_ISSUES.md`,
  item 6.
* `fs_plant()` accepts `protect = TRUE` for a two-valued treatment planted on
  your own predictors. The default is unchanged.

# flexySelect 0.5.1

Two kinds of candidate formula gave wrong results in `fb_select()` 0.5.0.
Rerun analyses that used either.

## Fixed

* `fb_select()` stops when `candidates` includes a term already in the base,
  and gives the formula to use instead. With `g` in the base and candidates
  `~ f * g`, 0.5.0 could force a column of `f:g` into every model,
  unpenalised, without reporting it.
* The penalty applies to the right columns of `f:g` when `g` is in the base
  and `candidates` uses a variable that is not in the data, such as `cut` in
  `~ I(x - cut) + f + f:g`. If that variable was local to a function, 0.5.0
  stopped with "object not found". It is now found.

## Documentation

* The README and the package description say that cross-validation chooses
  only the number of candidates. Projection ranks them on all rows.
* `marginal_bh` tests the correlation of each column with the response by a
  t-test, for every family. The 0.5.0 news called this a score test.

# flexySelect 0.5.0

Several results were wrong and are corrected. Results from the functions
named below can differ from those of 0.4.1.

## Fixed

Simulated truth and scoring:

* `fs_implant()` and `fs_plant()` refuse a `seed` under which the noise is a
  copy of a column of `x`. This happens when `x` was drawn under the same
  seed.
* `fs_implant()` warns when the true predictors differ more than tenfold in
  standard deviation, because effects are sized per unit of each column. The
  remedy is `scale(x)`. `summary()` gives the variance share of each term.
* `fs_score()`, `fs_effect()`, `fs_problem()`, `fs_design()` and
  `fs_implant()` refuse more kinds of malformed input, and name the argument.
  `fs_score()` and `fs_effect()` take the result of `fs_select()` directly.

Causal effects:

* `fs_adjustment()` marks the valid set with the smallest variance as optimal
  when the graph has no path from the treatment to the outcome. It marked the
  empty set, which was not valid.
* When a sample is selected on a node (preset `"cinelli_15"`), the valid sets
  hold together with that node. The empty set was used before.
* With more controls than `max_controls`, `fs_adjustment()` gives `NA` where
  it did not determine the optimal set, and `fs_run()` declines that arm.
* `fs_effect()` stops when the covariates determine the treatment or leave no
  residual degrees of freedom. `fs_effect_ademp()` reports one row per planted
  value, where it pooled different values.
* `fs_plant()` refuses `r2_group` above zero without `groups`.

Selection methods:

* `sparsegl` penalises the stated blocks when their columns are not adjacent.
* `slope` chooses its penalty by the deviance for binomial and Poisson
  responses. It often selected nothing before.
* `marginal_bh` holds its false discovery rate for Poisson responses when
  other predictors also act on the count.
* `glmm_lasso` scores each penalty by the BIC of a refitted mixed model. It
  selected columns from data without signal.
* `buildmer_step` keeps strong columns when the group variance is estimated
  at zero.
* `mcp`, `scad`, `group_mcp` and `group_scad` return the coefficients of the
  chosen penalty when the backend skips points of its error curve.
* Selections by `sis`, `l0_learn`, `adaptive_lasso`, `elastic_net`,
  `ss_lasso`, `sparse_vb`, `varbvs`, `vgate`, `lassonet`, `glmm_lasso`,
  `bayes_b`, `bayes_c` and `spike_slab` no longer depend on the unit or origin
  of the data. With a yield in kg/ha, `sis` could keep every column. Rule `"savs"` is applied to standardised data.
* Constant columns, and problems with too few columns for a method, no longer
  stop with a backend error. More methods report `converged`.

`fb_select()`:

* `tidy()` reports the selected columns of a factor or an interaction as
  retained, and finds the estimates of coefficients that brms renames.
* The penalised optimiser keeps column names that contain a comma, honours
  `fb_penalty(scaling = "none")`, and accepts `term(x) ~ none()`.
* `fb_decision(rule = "tolerance")` allows a loss up to the minimum plus
  `tolerance`. It multiplied the minimum before.
* `plan = TRUE` never runs the analysis, and `budget` is checked first.
* A base without an intercept, such as `y ~ 0 + z`, keeps none in any fold or
  refit. Its candidates are scaled and not centred, and a first candidate
  factor has a coefficient for every level.
* `covariance = "reml_plugin"` scores the full benchmark model under variances
  estimated with its candidates. They were estimated without them, which
  understated the gain in `nlpd` from strong candidates.
* `rmse` is a root mean squared error. It was a mean over units of each unit's
  own root, which with row folds is the mean absolute error.
* The projection is cross-validated on the folds `fb_resamples()` declares.
  Rows were split at random, so held-out sites were partly seen in training.
* The Bayesian workflow reports the right coefficients when a candidate is
  also part of another term, such as `x1` beside `x1:x2` or `I(x1^2)`.
* The projection search reaches every candidate when the base has a random
  slope. `"posterior_threshold"` judges a candidate no penalty names.
* Rows with a missing response are left out by the Bayesian workflow. One such
  row made every score `NA`. A missing value in a candidate, or a row without
  a unit, is refused by row. The projection refuses a missing response before
  it fits.
* Candidates are coded beside the base's own terms on every route. With a base
  `y ~ g` and candidates `f + f:g`, the penalised path left a column
  unpenalised.
* A base with a residual variance per section is refused where the folds would
  use one variance.
* Stratified folds number `v` and differ by at most one unit.
* The intercept of a penalised path is on the scale of the data, as its slopes
  are.
* The plan and `budget` count every fit the call makes.

Wrappers and studies:

* `fs_nested()` does not choose a refit with as many coefficients as rows. With
  50 rows and 100 columns it returned 49 columns. Its fold-based criteria order
  the columns again inside each fold.
* `fs_nested()` can wrap a method that has a tuning value named `gamma`, and
  records its grid of mixing values as `alpha`.
* `fs_stabilise()` declines where its base method would.
* A plan's hash sees the method inside a wrapper, and is the same for `60` and
  `60L`. A study is no longer resumed from another one's results.
* One seed gives one result whatever `RNGkind()` the caller uses. Results under
  R's default generator are unchanged.
* One method's missing score, or one data set that cannot be drawn, is recorded
  as an error or `"failed"` and the rest of the study runs.
* `fs_run()` reports fits that did not converge, in `status`, `cells` and
  print.
* `fs_study()` refuses a method named as one of its reference arms when
  `target = "effect"`.
* `fs_accept()` compares sides of different sizes with splits in the same
  ratio. With 20 predictors, 60 real rows and a sound clone of 300 it rejected
  53% of clones at level 0.05, and now rejects 8%.
* `fs_accept()` leaves a column out of the comparison of moments, with a
  warning, when some splits of the real data hold one value of it.
* `fs_transfer()` keeps groups, slopes, relationship matrix and protected
  columns in every run. Its threshold comes from splits in the ratio of the
  two sides. With 60 real rows and a sound clone of 300, or the reverse, it
  rejected 20% of clones at level 0.05, and now rejects 12% and 3% (standard
  errors 4% and 2%).
* `fs_select()` declines a problem whose candidate columns are all constant.

## Changed behaviour

* `fs_implant()` with a binomial `y` keeps the prevalence of `y`.
* `fs_score()` gives `f1` 0 when nothing is selected although true predictors
  exist, and `mcc` 0 when nothing or everything is selected. Both were
  missing. A selected proxy counts as a false positive under
  `proxy_rule = "causal"`. With a weak tail, `fdp`, `precision` and `f1` are
  missing.
* `fs_implant()` never makes a constant column a true predictor, and leaves
  columns that are constant within groups out of scoring in mode `"null"`.
  Names of columns made from a data frame have no backticks.
* `mirror_mds` no longer declares false discovery rate control. See
  `KNOWN_ISSUES.md` for the measured rates.
* `marginal_bh` uses the t-test of the correlation for binomial and Poisson
  responses too. Their scores change, and Gaussian results do not.
* `lassonet` returns no `estimates`, `glmm_lasso` needs 'lme4', and the
  methods that now standardise give slightly different numbers.
  `glinternet` reports each slope at the mean of the other columns.
* `fs_effect()` with two outcomes returns three more columns:
  `resid_outcomes`, `resid_cor` and `rho`.
* `print()` and `glance()` of a penalised optimiser run give the loss of the
  chosen point. `tidy()` gains `folds_selected`.
* The package needs R 4.2.0 or later, as its import 'S7' does.
* Attaching a development version prints a message that all exports are
  experimental. A release prints nothing.
* A checkpoint directory of `fs_run()` made by an earlier version cannot be
  resumed. Start a new directory.
* Under `covariance = "base_model"`, a base with a `vm()`, `ped()` or
  single-trial autoregressive term needs `prediction = "known_cluster"`.
* A numeric candidate that another term reads keeps its own scale on the
  Bayesian workflow, and so does its prior. A horseshoe or R2D2 prior over it
  is refused.
* Penalties tuned on `rmse`, projection results and stratified folds can
  change. `fb_select()` warns when there are fewer units than folds.
* `fs_nested()` offers sizes up to about half the number of rows, and runs the
  base method once more per fold.
* The statistic `outcome_fit` of `fs_accept()` uses adjusted shares of
  variance.
* New columns: `chosen_candidates` in `glance()`, `controls` and `tuning` in
  `fs_methods()`, `converged` and `n_warnings` in the `status` of `fs_run()`,
  and `not_converged` in its `cells`.

# flexySelect 0.4.1

* `fs_study()` no longer loads the package of every registered selector.
  It loaded about 90 packages to check two columns of `fs_methods()`, which
  took 2.5 s or more before the first replicate ran. It now reads the
  registry, and a study loads only the packages of the selectors it runs.

# flexySelect 0.4.0

Every call that worked in 0.3.2 draws the same data.

* `fs_implant()` and `fs_plant()` take a data frame. Factor, character and
  logical columns become indicators with treatment contrasts, the first
  level the reference, and the indicators of one column form one block.
  `truth$sources` names the column each indicator came from. `y` and
  `groups`, and `treatment` in `fs_plant()`, may name columns of the data
  frame, which are then left out of the predictors.
* `fs_design()` and `fs_implant()` take coefficients through `beta`, as
  in `beta = c(nitro_x_LO = 0.3, bv = 0)`. With `scale = "raw"`, the default,
  a coefficient is per unit of its column; with `scale = "sd"`, it is in
  standard deviations of the outcome without main effects per standard
  deviation of the column. `beta` cannot yet be combined with pairs,
  shapes or a confounder.
* New argument `prevalence` sets the proportion of 1s in a binomial
  outcome, in `fs_design()` and in `fs_implant(mode = "simulate")` without
  `y`.
* `fs_implant()` plants negative binomial outcomes (`family = "negbin"`,
  with `theta`). In `mode = "simulate"`, `n_true = 0` with `r2 = 0` gives
  an outcome with no true predictors.
* `summary()` of a simulated dataset compares each requested variance
  share with the share realised in the draw. It also summarises the
  outcome, the correlations among the true predictors and, for
  `fs_implant()` with a real outcome `y`, that outcome.
* Printing a simulated dataset lists up to ten true predictors by name,
  with their coefficients and the share of variance each explains alone.
  `truth$terms` holds the names.
* In `fs_implant()`, modes `"null"` and `"decoys"` ignore `n_true` and `r2`,
  and now work on data with fewer than five columns.
* Errors for conflicting arguments now say what to change, for
  example "Set `r2_pair` above 0, for example 0.05."
* `fs_grid()` treats a vector `beta` as one setting; pass a list to cross
  several.
* New help page `?fs_planting`: which function to use for which job.
  The planted-truth vignette now gives `fs_implant()` the Las Rosas
  candidates as a data frame.

# flexySelect 0.3.2

* Printing the result of `fs_plant()` failed with "invalid 'type' (list) of
  argument". It now prints, with the planted treatment effect. Counts of one
  print in the singular ("1 block").

The tests now pass on the platforms where 0.3.1's failed:

* Tests that need torch skip when its Lantern library is not installed, and
  tests that need INLA skip when INLA is installed without its binary.
* On a platform that cannot fork, the worker-plan test expects the folds to
  run one at a time, as the package does there.
* The stored `fs_implant()` baseline is matched to 1e-10, since other BLAS
  builds differ from it in the last bits.
* The random-number-kind test reads the kind back from R, which in R-devel
  includes a binomial kind.

# flexySelect 0.3.1

* New vignette *Choosing controls for a treatment effect*. It builds a causal
  graph with a confounder, an instrument, an outcome cause, a mediator and a
  collider, lists the exact bias and standard error of every set of controls
  with `fs_adjustment()`, and runs a study in which two selectors choose the
  controls. Offered every variable, they keep the mediator and the collider
  and lose most of the effect. Offered only the variables measured before the
  treatment, their estimates are close to unbiased.

# flexySelect 0.3.0

* Requires 'flexyBayes' (>= 0.21.2), released together with this version.
  The source repository is https://github.com/max578/flexySelect.
* 'orchestraManifest' moves from Imports to Suggests, and flexySelect no
  longer re-exports `as_orchestra_manifest()`. The method for a selection
  result is registered when 'orchestraManifest' is loaded; call it as
  `orchestraManifest::as_orchestra_manifest()`.
* The vignette *Handing a selection to the orchestra* is replaced by
  *Which selector to trust: planted truth at several effect sizes*, which
  plants effects into the Las Rosas design at three effect sizes and scores
  two selectors on them.
* `fs_grid()` takes data as one value: a matrix, data frame or other
  classed object, and the vectors given as `y`, `groups`, `block`,
  `treatment` or `maf`. Before, a matrix given as `x` was crossed cell by
  cell. Several data sets are crossed by giving them as a list.
* `fs_grid()` crosses the arguments of a regime preset or a generator
  (`fs_design`, `fs_implant`, `fs_plant`) into mechanisms, and an
  argument named by an edge (`"Z->Y"`) sets that regime coefficient. `fs_study()`
  states a study before it runs: aims, mechanisms, estimand, methods and
  reference sets, measures, replicates and seed, printed as a plan with a
  hash of its content. For regimes it holds the exact bias and SE of each
  reference set, and `mcse =` sets the replicates from the largest exact
  variance. Each mechanism draws from its own L'Ecuyer-CMRG stream, so
  adding a method changes no simulated data.
* `fs_run()` runs an `fs_study()`: every selector and reference
  adjustment set (`"none"`, `"valid"`, `"all"`, `"optimal"`) on the same
  replicates, with one status row per mechanism, arm and replicate.
  Declined and failed cells stay in the table. Each method runs under
  a seed of its own, so adding a method leaves the others' numbers as
  they were. In a regime, each reference's simulated bias and SE are
  checked against their exact values (a gap of more than four Monte Carlo
  SEs marks its rows `"generator_flag"`), and each selector's population
  RMSE of the sets it chose is reported beside its simulated RMSE.
  `summary()` gives the cell counts and the measures with their Monte
  Carlo SEs.
* `fs_run(dir =)` writes the plan and each finished mechanism to a
  directory, so an interrupted run picks up where it stopped: run again
  with the same study and directory, and only the unfinished mechanisms
  run. The result equals that of an uninterrupted run except for
  `runtime`. A directory holding another plan's run is refused.
* `fs_study(methods =)` takes your own `fs_method()` objects beside
  registered ids, so a selector from another package, wrapped in one
  call, runs in a study. Its declarations and the code of its `run`
  function enter the plan hash. Registered experimental methods are now
  taken by id too; before, they were refused as not registered.
* `fs_benchmark()` takes a single `fs_method()` as well as a list of
  them. Before, a lone method object failed with a misleading message.
* A selection problem can carry protected columns,
  `fs_problem(protect =)`: columns every fit keeps, unpenalised, beside
  the candidates. A regime draw from `fs_plant()` now carries its treatment
  this way, so selectors choose controls with the treatment in the model
  and drop a pure instrument. `protect = FALSE` leaves it out, and
  `fs_grid(protect = c(TRUE, FALSE))` runs both. Ten methods keep
  protected columns: `lasso`, `elastic_net`, `group_lasso`,
  `sparse_group_lasso`, `adaptive_lasso`, `relaxed_lasso`, `mcp`, `scad`,
  `group_mcp` and `group_scad` (`fs_methods()$protects`). The others
  decline with the new refusal code `selection_method_cannot_protect`, and
  the plan of an `fs_study()` prints how many will.
* `mcp` and `scad` no longer report columns at the first point of their
  path, where every penalised coefficient is zero by definition but
  'ncvreg' could leave values of order 1e-5 when an unpenalised column
  explains most of the response.
* `fs_from_clone()` reads a 'masque' null clone into the predictors,
  treatment and groups on which a causal truth is planted. A missing
  predictor value is imputed by its column median, and `complete` marks
  the rows with nothing imputed, so an effect can be reported on all rows
  and on the complete cases. New refusal codes:
  `causal_clone_mode_not_null`, `causal_treatment_not_found` and
  `causal_treatment_levels_unsupported`.
* `fs_plant()` plants a known treatment effect on kept predictors: a
  shift for a two-valued treatment, or a dose curve (rise, plateau,
  optimum or none) for a numeric dose with three or more levels, on one
  outcome or on two outcomes with correlated residuals, such as yield and
  grain protein. `fs_effect()` estimates the planted contrasts with `lm()`
  or `lme4::lmer()` under no adjustment, all covariates or a selection, on
  all rows or the complete cases, and `fs_effect_ademp()` reports bias,
  empirical SE, MSE, RMSE, coverage and rejection with their Monte Carlo
  SEs. The RMSE's SE is a delta-method value and is `NA` where the MSE is
  under twice its own SE.
  New refusal code: `causal_effect_grid_invalid`.
* `fs_regime()` reads a dagitty graph with standardised path coefficients
  as a linear Gaussian model, and returns its estimand (total or direct
  effect), whether adjustment identifies it, the population coefficient of
  the treatment under any set of controls, and the causal role of each
  observed node under two label sets. `fs_regimes()` lists 26 presets:
  the 18 models and two variations of Cinelli, Forney and Pearl (2024),
  Pearl's (2010) bias amplifier, the M- and butterfly structures of Ding
  and Miratrix (2015), VanderWeele's (2010) mediator-outcome confounder,
  and the regularisation-induced confounding cell of Hahn et al. (2018).
  `fs_plant(regime =)` draws every node of a regime, `fs_effect()` gains a
  continuous treatment and `adjust = "valid"`, and `fs_score(by = "role")`
  reports how often a selection keeps each role, its nominal
  false-discovery proportion and its harmful selections. 'dagitty' is
  suggested. New refusal codes: `causal_regime_invalid`,
  `causal_regime_infeasible` and `causal_effect_not_identified`.
* `fs_adjustment()` gives the population cost of adjusting for each set of
  controls in a regime: the treatment's coefficient and its bias, whether
  the set is valid, and the variance of the least-squares estimate,
  asymptotic and exact at a stated sample size, with the RMSE. It marks
  the optimal valid set of Henckel, Perkovic and Maathuis (2022). The
  preset `near_instrument` is a confounder with a strong effect on the
  treatment and a weak one on the outcome, the linear form of Brookhart et
  al. (2006, experiment 2). `fs_score(by = "role")` adds the exact cost of
  each replicate's choice, its bias and its variance relative to the
  optimal set, so a kept instrument shows as lost precision, or as bias
  when a confounder is hidden.

# flexySelect 0.2.2

* The tests pass against 'flexyBayes' 0.21.0 and later, which refuses a
  rank-2 `fa()` term on four environments.
* The `fs_methods()` example no longer runs during `R CMD check`.

# flexySelect 0.2.1

* `as_orchestra_manifest()` is callable again after `library(flexySelect)`
  under 'S7' 1.0.0, which left a placeholder in place of the re-exported
  generic. 'S7' (>= 1.0.0) is now required.

# flexySelect 0.2.0

* `as_orchestra_manifest()` emits an `fs_select()` result as an
  'orchestraManifest' `orchestra_manifest` with target `"parameters"`: one
  row per candidate term, the selected term names in the summary, and the
  tuning, seed and backend versions in the metadata. A declined or failed
  selection is emitted as an abstention carrying its reason code. The new
  vignette *Handing a selection to the orchestra* runs it on the Las Rosas
  nitrogen trial from 'agridat'. `fs_result` gains `terms`, the column
  names that `selected` indexes.

* A method whose backend reports a fit that did not converge still returns
  its selection, now flagged: `fs_result` carries `converged`,
  `fs_benchmark()` a `converged` column and `fs_ademp()` an
  `n_not_converged` count per cell. `glmm_pen` is the first method to
  report it. Methods whose backend does not report convergence give `NA`.

* `fs_ademp()` reports a benchmark in the ADEMP structure of Morris, White
  and Crowther (2019): aims, data-generating mechanisms, estimands, methods,
  and performance (true- and false-positive rates, exact-support rate,
  model size, failures and declines) with Monte Carlo standard errors.

* `fs_transfer()` compares how a panel of selectors behaves on the real
  data and on a clone, using quantities observable without truth
  (cross-validated prediction error, stability, model size, agreement
  between selectors, decoys selected). It returns Kendall's tau per
  quantity and a distance with a threshold set from random half-splits of
  the real data.

* `fs_design()` simulates a selection problem whose truth is known: six
  predictor laws, marker columns, five support placements, the coefficient
  patterns of Hastie, Tibshirani and Tibshirani (2020), interacting pairs
  under strong, weak or no heredity, group intercepts, random slopes and a
  relationship background, in the Gaussian, binomial, Poisson and negative
  binomial families. Signal is set as shares of variance on the
  linear-predictor scale. `fs_problem()` holds the data any selector reads.

* `fs_score()` scores selections against that truth under four definitions
  of a true positive and summarises replicates with Monte Carlo standard
  errors. `fs_stability()` measures agreement across resamples.

* `fs_method()` defines a selection method by what it fits, and
  `fs_methods()` lists the methods the package ships. `fs_select()` runs
  one method on one problem and declines, with a registered reason code,
  when the family, a backend package or the random effects rule the method
  out. `fs_benchmark()` runs every method on every simulation and returns
  one status row per cell, including the cells that declined or failed.
  The first shipped method, `marginal_bh`, screens each column on its own
  and selects under Benjamini-Hochberg or Benjamini-Yekutieli control of
  the false-discovery rate.

* `forward_stepwise` adds, from the intercept-only GLM, the column that
  lowers AIC or BIC most until none lowers it, and so takes the path of
  `stats::step(direction = "forward")`. Its scores rank the columns by
  order of entry.

* `fs_stabilise()` wraps any method in complementary-pairs stability
  selection (Shah and Samworth 2013). The method runs on both halves of
  random splits of the data, drawn by whole groups when the problem has
  them, and a column is selected when the share of halves that selected it
  reaches the cutoff.

* `lasso`, `elastic_net`, `group_lasso` and `sparse_group_lasso` run the
  package's fold-wise penalised path as registry methods. Each fold's
  training rows are rotated by a plug-in covariance of the group
  intercepts, so these methods run on a problem with groups. The grouped
  two penalise the problem's column blocks. The selected set is the union
  of the fold supports at the point the one-standard-error rule picks, and
  a column's score is the share of folds whose support holds it.
  `fs_method()` gains `carries`, the random structures a method fits. On
  every route, native included, `fs_select()` declines a problem with a
  structure the method does not carry, and `fs_stabilise()` keeps the base
  method's `carries`. `fs_select()` also returns a refusal raised while a
  method runs as a decline.

* `fs_implant()` plants a known truth into real or cloned predictors, in
  four modes. Simulate draws a new outcome calibrated to the real
  outcome's mean, group variance and total variance. Spike adds signal to
  the real outcome. Null permutes the outcome within groups. Decoys
  appends permuted copies of columns as known nulls. The planted outcome
  is sparse or dense, and rows can be drawn by whole groups first. The
  result is an `fs_sim`, scored as a draw from `fs_design()` is.

* `fs_implant()` can also plant interacting pairs on the real columns,
  non-linear main effects (quadratic, sine or threshold), a hidden
  confounder built from the real columns and left out of the data, and a
  random slope. Each is off by default, and a call without them returns
  the same object as before. `fs_score()` scores a selected proxy of the
  confounder under a causal rule, a predictive rule or both
  (`proxy_rule`), and reports `proxy_rate` and `nonlinear_tpr`.

* `fs_accept()` decides whether a clone is close enough to the real data:
  margins, moments, correlation and its spectrum for the predictors, and
  the outcome's margin, moments, linear fit, residual shape and group
  share. Each statistic's threshold is drawn from splits of the real data
  into halves by whole groups.

* Thirteen penalised and screening selectors join the registry, each a
  wrapper round a maintained package in Suggests: `adaptive_lasso` and
  `relaxed_lasso` (glmnet), `mcp` and `scad` (ncvreg), `group_mcp` and
  `group_scad` (grpreg), `sparsegl`, `slope` (SLOPE), `l0_learn`
  (L0Learn), `best_subset` (abess), `glinternet`, `hiernet` (hierNet) and
  `sis` (SIS). They fit fixed effects only and decline problems with
  random effects.

* Five selectors that fit the random effects themselves join the registry,
  each a wrapper round a maintained package in Suggests: `glmm_lasso`
  (glmmLasso), `glmm_pen` (glmmPen, tuned by BIC-ICQ), `rpql` (regularised
  penalised quasi-likelihood), `plmm` (plmmr, a penalised linear mixed
  model) and `buildmer_step` (buildmer, ordering then backward elimination
  on lme4). The
  random structure is fitted and left unpenalised. `plmm` hands plmmr a
  similarity matrix scaled to trace n with a small ridge, because plmmr's
  estimate of the variance ratio is a maximum-likelihood one only at that
  scale and otherwise sits at its upper bound.
  `fs_method()` gains `requires`, the random structures a method cannot run
  without, so `rpql` and `glmm_pen` decline a problem with no groups, and
  `plmm` declines a problem with both groups and a relationship matrix.

* Sixteen selectors from Bayesian, error-controlling and tree-based
  packages join the registry, each a wrapper round a maintained package in
  Suggests, fitting fixed effects only: `horseshoe`, `horseshoe_plus` and
  `bayes_lasso` (bayesreg); `bayes_b` and `bayes_c` (BGLR); `bas_mpm`
  (BAS); `ss_lasso` (SSLASSO); `susie` (susieR); `spike_slab`
  (BoomSpikeSlab); `varbvs`; `sparse_vb` (sparsevb); `stability_stabs`
  (stabs, with its bound on expected false positives); `stability_sharp`
  (sharp); `knockoff` (model-X knockoffs with false-discovery control);
  `rf_importance` (ranger permutation importance with Altmann p-values);
  and `boruta` (Boruta). A Bayesian method turns its posterior into a set
  by a rule named in its tuning: the median probability model, a credible
  interval, the Bayesian false-discovery rate or the signal adaptive
  variable selector.
  `fs_method()` gains `maturity` (`"established"` or `"experimental"`),
  listed by `fs_methods()`, and a method may return its `path`.

* Six selectors written in the package join the registry. `mirror_ds` and
  `mirror_mds` select by data splitting and mirror statistics (Dai, Lin,
  Xing and Liu 2023), with one split or many. Only `mirror_mds` claims
  false-discovery-rate control: with one split the control is asymptotic,
  and the measured rate sat above the nominal level.
  `stg` (stochastic gates, Yamada et al. 2020), `l0_hard_concrete` (Louizos,
  Welling and Kingma 2018), `lassonet` (Lemhadri et al. 2021) and the
  experimental `vgate` (the variational gate of Yan et al. 2023) are
  fitted in torch.

* `fs_nested()` wraps a method that orders the columns and chooses among
  its nested sets by refitting each by maximum likelihood and scoring it by
  AIC, BIC, extended BIC, conditional AIC (cAIC4), cross-validation or one
  of two experimental rules. The intercept-only model is always a
  candidate, so a design with no signal can return the empty set. `lasso` and `elastic_net` now return their
  `path`, and `fs_select()` keeps a method's `path` and `nested` record.

* `fs_lift()` carries a Gaussian method into binomial, Poisson and negative
  binomial mixed models by a working response round a null mixed-model fit
  (experimental, approximate; its estimates are one-step values and
  attenuated).

* `fs_methods()` lists the established methods unless `maturity = "all"`.

# flexySelect 0.1.0

* First version. `fb_select()`, `fb_select_path()`, `fb_select_refit()`,
  `fb_select_fold_data()`, `fb_penalty()`, `fb_resamples()` and
  `fb_decision()` come from flexyBayes 0.15.0, where they were part of the
  package, and read a fit through the extension API of flexyBayes. The
  package refuses to load against a flexyBayes whose `fb_extension_api()` is
  not 1.

* Options are renamed `flexySelect.selection_dense_gb`,
  `flexySelect.grouped_solver` and `flexySelect.workers`. The flexyBayes
  0.15.0 names `flexyBayes.selection_dense_gb`,
  `flexyBayes.selection_grouped_solver` and `flexyBayes.selection_workers`
  are still read when the new name is unset.
