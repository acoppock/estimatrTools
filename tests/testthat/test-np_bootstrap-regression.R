test_that("external weights follow sampled rows and repeated clusters", {
  d <- data.frame(y = c(1:5, 20), w = c(rep(1, 5), 20), g = c(1, 1, 2, 3, 3, 3))
  outside <- d$w
  draws <- function(...) {
    set.seed(343)
    np_bootstrap(y ~ 1, d, estimatr::lm_robust, ..., times = 20)$boot_results$estimate
  }
  reference <- function(groups) {
    set.seed(343)
    replicate(20, {
      k <- length(groups)
      i <- unlist(groups[sample.int(k, k, replace = TRUE)], use.names = FALSE)
      stats::weighted.mean(d$y[i], d$w[i])
    })
  }
  rows <- reference(as.list(seq_len(nrow(d))))
  expect_equal(draws(weights = w), rows)
  expect_equal(draws(weights = outside), rows)
  expect_equal(draws(weights = outside, clusters = g), reference(split(1:6, d$g)))
  expect_error(draws(weights = outside[-1]), "one value per row")
})

test_that("every outside vector follows the sampled rows or is refused", {
  set.seed(343)
  n <- 60
  d <- data.frame(b = sample(rep(1:6, each = 10)), Z = rep(0:1, n / 2), x = rnorm(n))
  d$keep <- d$b < 4
  d$Y <- d$b * (2 + d$Z) + 2 * d$x + rnorm(n)
  draws <- function(formula, estimator, ...) {
    set.seed(343)
    suppressWarnings(
      np_bootstrap(formula, d, estimator, ..., times = 20)
    )$boot_results$estimate
  }
  B <- d$b
  X <- d$x
  K <- d$keep
  W <- d
  dim_fit <- estimatr::difference_in_means
  ols <- estimatr::lm_robust
  expect_equal(draws(Y ~ Z, dim_fit, blocks = B), draws(Y ~ Z, dim_fit, blocks = b))
  expect_equal(draws(Y ~ Z, ols, subset = K), draws(Y ~ Z, ols, subset = keep))
  expect_equal(draws(Y ~ Z, ols, weights = W$b), draws(Y ~ Z, ols, weights = b))
  expect_equal(draws(Y ~ Z, ols, weights = b / mean(B)), draws(Y ~ Z, ols, weights = b))
  expect_error(draws(Y ~ Z + X, ols), "formula.*X.*not a column")
  expect_error(draws(Y ~ Z, ols, fixed_effects = ~B), "fixed_effects.*not a column")
  expect_error(draws(Y ~ Z, estimatr::lm_lin, covariates = ~X), "covariates.*not a column")
  degree <- 2
  expect_length(draws(Y ~ Z + poly(x, degree), ols), 80)
})
