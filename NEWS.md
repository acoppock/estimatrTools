# estimatrTools (development version)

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
