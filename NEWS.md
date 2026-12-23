# csdR 1.14.0

Inference and labeling changes:

* `run_csd()` now reports observed correlations and a Fisher z-test of
  equal correlation (`zDiff`, `pDiff`, `fdrDiff`) for each gene pair.
  Spearman tests use the Bonett-Wright variance.
* `classify_csd_pairs()` / `annotate_csd()` assign C/S/D labels only when
  effect-size thresholds and the differential-correlation FDR support them.
  Pairs that meet neither pattern are labeled `none` or `changed`.
* Optional `covariates_1` / `covariates_2` residualize confounders before
  correlation. `method` may be `spearman`, `pearson`, or `bicor`.
* `csd_permutation_fdr()` now returns pair-level permutation p-values and
  BH FDR for the Fisher statistic.
* `shrink_correlation()` estimates a Schäfer-Strimmer intensity from the
  data. Shrinkage is kept separate from the differential-correlation test.
* `run_csd()` warns when `n_it < 100`.

# csdR 1.5.1

Fixed segfault issue which did occur in `partial_argsort()` when the `n_elements`
argument was larger than the length of the input vector. In order to ensure equivalence with
`order(x, decreasing = TRUE)[1:n_elements]`, the additional elements, if any, are padded at the 
end of the answer as `NA` values.

# csdR 1.1.3

Added citation to the `csdR` article which is now printed.

# csdR 1.1.2

Made it explicit in the documentation that missing values are not allows and
wrote a test for this case.

# csdR 1.1.1

Made some minor modifications to the `README` and the vignette.

# csdR 0.99.6

* Bugfix: Open MP was not working correctly because of missing compiler flags. For this reason, the `Makevars` file has been created.
* Calculation of column ranks now uses `matrixStats::colRanks` instead of an apply statement with `base::rank`.


# csdR 0.99.0

* Added a `NEWS.md` file to track changes to the package. This is the first public version of the package.
