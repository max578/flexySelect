
# flexySelect <img src="man/figures/logo.png" align="right" height="139" alt="flexySelect logo" />

`flexySelect` chooses which candidate covariates belong in a mixed model
fitted with 'flexyBayes'. Fixed effects already in the model are always
kept. The candidates share one shrinkage prior, and the selection is
cross-validated with whole sites held out. The result records the
decision rule behind each selection.

The package also compares selection methods. `fs_select()` runs any
method listed by `fs_methods()`. `fs_design()` simulates data with a
known set of true predictors, and `fs_score()` reports how well a
selection recovered them. `as_orchestra_manifest()` converts a selection
to an 'orchestraManifest' object, the result format read by the
crop-analytics packages of the ORCHESTRA framework.

## Installation

'flexyBayes' and 'orchestraManifest' are not on CRAN. Install them
first, then install flexySelect from its source tarball:

``` r
install.packages("flexySelect_0.2.1.tar.gz", repos = NULL, type = "source")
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
- *Handing a selection to the orchestra* converts the selection to an
  'orchestraManifest' object.

## License

MIT + file LICENSE.
