
# flexySelect <img src="man/figures/logo.png" align="right" height="139" alt="flexySelect logo" />

<!-- badges: start -->
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

`flexySelect` selects predictors from a candidate set and tests selection
methods on data where the true predictors are known. `fs_select()` runs
any of the methods listed by `fs_methods()` through one interface, and
`fs_score()` reports how well a selection recovered the truth.

The simulated truth can include:

| Feature | Set with |
|---|---|
| Correlated predictors (AR(1), block, factor, banded, or your own matrix) | `fs_design(predictors =, rho =)` |
| Non-linear effects (quadratic, sine, threshold) | `fs_implant(n_nonlinear =, shape =)` |
| Interacting pairs, with or without heredity | `n_pairs =`, `pair_form =`, `heredity =` |
| A hidden confounder seen through proxies | `fs_implant(r2_confounder =, n_proxies =)` |
| Confounders, instruments, mediators and colliders in a causal graph | `fs_regime()`, with published examples in `fs_regimes()` |
| Random intercepts and slopes, kinship, marker counts | `fs_design(n_groups =, slope =, relmat =, markers =)` |
| Effects planted into your own data | `fs_implant()`, `fs_plant()` |
| The confounding of a real table, planted on a clone of it | `fs_confounding()`, `fs_from_clone()`, `fs_plant()` |

`fs_study()` sets out a simulation study (mechanisms, methods, measures,
replicates and seed) before it runs, and `fs_run()` runs it and can resume
after an interruption. `fs_grid()` crosses settings such as effect size.

For a mixed model fitted with 'flexyBayes', `fb_select()` chooses which
candidate fixed effects to add. Fixed effects already in the model are
always kept. The number of candidates added is chosen by cross-validation
that holds out whole sites. With projection, their order comes from all the
data.

## Installation

Neither 'flexyBayes' nor flexySelect is on CRAN yet. Install both from GitHub:

``` r
# install.packages("pak")
pak::pak(c("max578/flexyBayes", "max578/flexySelect"))
```

## Example

Simulate 120 rows with 20 candidate predictors, 3 of them true. Select
by marginal screening with a Benjamini-Hochberg false discovery rate of
5%, and score the selection against the truth.

``` r
library(flexySelect)

sim <- fs_design(n = 120L, p = 20L, n_true = 3L, r2 = 0.5, seed = 1L)
sim$truth$support
#> [1]  5 10 19

res <- fs_select(sim, "marginal_bh", q = 0.05)
res
#> <fs_result> marginal_bh: 3 columns selected (5, 10, 19)

fs_score(sim, res$selected)
#> <fs_score> 1 replicate
#>  truth_def metric mean mcse n
#>      exact    tpr    1   NA 1
#>      exact    fdp    0   NA 1
#>      exact     f1    1   NA 1
#>      exact    mcc    1   NA 1
#>      exact  auprc   NA   NA 0
```

## Vignettes

- *Selecting over a candidate block* selects covariates for a fitted
  mixed model.
- *Which selector to trust: planted truth at several effect sizes*
  plants known effects into a field trial's design and scores two
  selectors on them.
- *Choosing controls for a treatment effect* shows which variables two
  selectors keep when they choose the controls for a causal effect, and
  how much that biases the estimate.

## License

MIT + file LICENSE.
