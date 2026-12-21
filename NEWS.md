# estimatrTools (development version)

## Breaking changes

* `lm_bootstrap()` is now `np_bootstrap()`, which takes the estimator as an
  argument (`estimator = estimatr::lm_robust` reproduces the old function) and
  works with `difference_in_means()`, `lm_lin()`, and `iv_robust()` as well.
  With `clusters` it resamples whole clusters, and with `blocks` it resamples
  within blocks; `lm_bootstrap()` resampled rows only.

## Bug fixes

* `np_bootstrap()` resamples vectors from outside `data` with the rows. Weights,
  blocks, and subsets supplied that way kept their original order while the rows
  moved, which gave wrong standard errors. A formula that uses such a vector
  (the model, `fixed_effects`, or `covariates`) is now an error.

## New features

* `prep_dis()` appends a linearized outcome, `.dis`, whose difference in means
  between arms estimates the treatment slope of `Y` on `X` minus the control
  slope, each over the full finite population, when both `X` and `Y` may
  respond to treatment. Estimate with `lm_robust()`, `lm_lin()`, or
  `difference_in_means()` on `.dis`; with `blocks`, units are weighted by block
  size over cell size and `.dis_block` is added for blocked estimation.
  Repeated-sampling coverage has not yet been simulated.

* `lasso_select_covariates()` and `lasso_select_one()` take `clusters`, which
  forms the cross-validation folds from whole clusters. With row-level folds,
  members of one cluster sit on both sides of every split, so covariates that
  are constant within clusters predict the held-out rows through their shared
  cluster mean and are over-selected: in simulation with 40 clusters, row-level
  folds kept 14 or 15 of 15 pure-noise cluster-level covariates in every draw,
  cluster folds a median of one. `lm_lin_lasso()`, `lm_robust_lasso()`, and
  `lm_moderator_lasso()` pass their own `clusters` to selection (opt out with
  `lasso_args = list(clusters = NULL)`), and `check_attrition_lasso()` passes a
  `clusters` argument given through `...` to its selection equations. A
  clustered fit can therefore select a different, usually smaller, covariate set
  than it did before.

* `wild_bootstrap()` replaces the normal critical value of an estimatr
  estimator (`difference_in_means()`, `lm_robust()`, `lm_lin()`,
  `horvitz_thompson()`, or `iv_robust()`) with a studentized wild bootstrap
  critical value (Gerber and Green, *Field Experiments*, second edition,
  Section 3.6); with `clusters`, the wild cluster bootstrap. The estimate and
  standard error are the estimator's own. For the OLS-based estimators at their
  default `se_type` the draws are computed in closed form; otherwise each draw
  refits the estimator. `times = NULL` enumerates every sequence of flips.
  Moved here from *Reading FEDAI with DeclareDesign*.

## Bug fixes

* `lm_lin_lasso()` and `lm_robust_lasso()` now fall back to the unadjusted fit
  when any arm of a multi-arm treatment has a non-finite standard error. The
  check previously looked only at the first treatment term, so a non-finite
  standard error on a later arm passed through.

# estimatrTools 0.1.0

First release.

`estimatrTools` collects the estimators and diagnostics that kept being
reimplemented alongside `estimatr`, so that several projects share one
implementation instead of four.

## Post-double-selection LASSO

* `lasso_select_covariates()` and `lasso_select_one()` perform the selection
  step.
* `lm_lin_lasso()`, `lm_robust_lasso()` and `lm_moderator_lasso()` fit the
  corresponding models.
* Folds are seeded, so a run is reproducible and does not leave the caller's RNG
  repositioned. Covariates are standardised before the penalty is applied.
  Factor and `NA` candidates are handled rather than dropped.

## Diagnostics

* `check_attrition_lasso()` applies the same selection machinery to a
  differential-attrition test.
* `fallback_log()`, `fallback_reason()`, `fallback_summary()` and
  `reset_fallback_log()` record when an estimator fell back to a simpler form
  and why, so a corpus-wide run can be audited afterwards rather than trusted.
* `lm_bootstrap()` and `adjustment()` cover the remaining shared needs.

## A caution carried over from the code this replaces

The interacted post-double-selection p-value is not a stable quantity. On the
same data, varying only the fold seed, one study-outcome pair gave `NA`, 0.031
and 0.423, which crosses any threshold one might set. Fixing the seed makes a
run reproducible without making the answer stable. Where a single criterion is
wanted, the simple form is the one to act on.
