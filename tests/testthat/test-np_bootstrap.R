make_boot_data <- function(n = 200) {
  dat <- data.frame(Z = rep(0:1, n / 2), X = rnorm(n), w = runif(n, 0.5, 2))
  dat$Y <- 0.5 * dat$Z + dat$X + rnorm(n)
  dat
}

test_that("np_bootstrap returns the original fit and one row per replicate per term", {
  set.seed(123)
  dat <- make_boot_data()
  boot_fit <- np_bootstrap(Y ~ Z + X, data = dat, estimator = estimatr::lm_robust, times = 50)

  expect_s3_class(boot_fit, "np_bootstrap")
  expect_s3_class(boot_fit$original_mod, "lm_robust")
  expect_equal(nrow(boot_fit$boot_results), 50 * 3)
  expect_equal(
    levels(boot_fit$boot_results$term),
    c("(Intercept)", "Z", "X")
  )
  expect_equal(max(boot_fit$boot_results$replicate), 50)
  expect_false(any(is.na(boot_fit$boot_results$estimate)))
})

test_that("replicates differ from each other and from the original fit", {
  set.seed(123)
  dat <- make_boot_data()
  boot_fit <- np_bootstrap(Y ~ Z + X, data = dat, estimator = estimatr::lm_robust, times = 50)
  z_draws <- boot_fit$boot_results$estimate[boot_fit$boot_results$term == "Z"]

  expect_gt(length(unique(z_draws)), 1)
  expect_gt(stats::sd(z_draws), 0)
})

test_that("tidy reports the original estimate with bootstrap uncertainty", {
  set.seed(123)
  dat <- make_boot_data()
  boot_fit <- np_bootstrap(Y ~ Z + X, data = dat, estimator = estimatr::lm_robust, times = 200)
  tidied <- broom::tidy(boot_fit)

  expect_named(
    tidied, c("term", "estimate", "std.error", "conf.low", "conf.high")
  )
  expect_equal(tidied$term, c("(Intercept)", "Z", "X"))
  # The point estimate is the fit on the original data, not the bootstrap mean.
  expect_equal(tidied$estimate, unname(coef(boot_fit$original_mod)))
  expect_true(all(tidied$conf.low < tidied$conf.high))

  # A row bootstrap of an independent sample should land near the HC2 answer.
  hc2 <- estimatr::lm_robust(Y ~ Z + X, data = dat)
  expect_equal(tidied$std.error, unname(hc2$std.error), tolerance = 0.2)
})

test_that("alpha widens the interval", {
  set.seed(123)
  dat <- make_boot_data()
  boot_fit <- np_bootstrap(Y ~ Z + X, data = dat, estimator = estimatr::lm_robust, times = 200)

  wide <- broom::tidy(boot_fit, alpha = 0.01)
  narrow <- broom::tidy(boot_fit, alpha = 0.10)
  expect_true(all(wide$conf.high - wide$conf.low > narrow$conf.high - narrow$conf.low))
})

test_that("arguments naming columns are evaluated inside each resample", {
  set.seed(123)
  dat <- make_boot_data()
  boot_fit <- np_bootstrap(Y ~ Z + X, data = dat, estimator = estimatr::lm_robust, times = 20, weights = w)

  expect_equal(
    coef(boot_fit$original_mod),
    coef(estimatr::lm_robust(Y ~ Z + X, data = dat, weights = w, se_type = "none"))
  )
  expect_false(any(is.na(boot_fit$boot_results$estimate)))

  # Weights travelling with the drawn rows is the point: a replicate paired with
  # the original ordering of `w` would give different draws.
  set.seed(123)
  unweighted <- np_bootstrap(Y ~ Z + X, data = dat, estimator = estimatr::lm_robust, times = 20)
  weighted_z <- boot_fit$boot_results$estimate[boot_fit$boot_results$term == "Z"]
  unweighted_z <- unweighted$boot_results$estimate[unweighted$boot_results$term == "Z"]
  expect_false(isTRUE(all.equal(weighted_z, unweighted_z)))
})

test_that("a replicate that cannot be fitted contributes NA and is reported", {
  set.seed(2)
  # One treated unit means many resamples draw none of it, so Z drops out.
  dat <- data.frame(Z = c(1, rep(0, 29)), X = rnorm(30))
  dat$Y <- rnorm(30)

  expect_warning(
    boot_fit <- np_bootstrap(Y ~ Z + X, data = dat, estimator = estimatr::lm_robust, times = 50),
    "replicates could not be fitted"
  )
  expect_true(any(is.na(boot_fit$boot_results$estimate)))

  # The summary still comes back, computed from the replicates that survived.
  tidied <- broom::tidy(boot_fit)
  expect_equal(nrow(tidied), 3)
  expect_true(all(is.finite(tidied$std.error)))
})

test_that("a rank-deficient resample warns once, not once per replicate", {
  # estimatr 2.0 warns when a resample drops a collinear coefficient. That is
  # the ordinary outcome of resampling a sparse factor, and the count below is
  # the report; the per-replicate warnings are noise.
  set.seed(9)
  dat <- data.frame(
    Y = rnorm(40),
    Z = rep(0:1, each = 20),
    rare = c(rep("a", 38), "b", "b")
  )
  w <- testthat::capture_warnings(
    np_bootstrap(Y ~ Z + rare, data = dat, estimator = estimatr::lm_robust, times = 50)
  )
  expect_length(w, 1L)
  expect_match(w, "replicates could not be fitted", fixed = TRUE)
})

test_that("with clusters whole clusters are resampled", {
  # Outcomes nearly constant within villages: a row bootstrap understates the
  # uncertainty, and a cluster bootstrap lands near the CR2 answer
  set.seed(343)
  dat <- data.frame(village = rep(1:60, each = 5))
  dat$Z <- rep(0:1, 30)[dat$village]
  dat$Y <- rnorm(60)[dat$village] + rnorm(300, sd = 0.1)
  clustered <- np_bootstrap(Y ~ Z, data = dat,
                            estimator = estimatr::difference_in_means,
                            clusters = village, times = 500) |>
    broom::tidy()
  rows <- np_bootstrap(Y ~ Z, data = dat,
                       estimator = estimatr::difference_in_means,
                       times = 500) |>
    broom::tidy()
  cr2 <- estimatr::lm_robust(Y ~ Z, data = dat, clusters = village)
  expect_equal(clustered$std.error, unname(cr2$std.error[["Z"]]),
               tolerance = 0.2)
  expect_lt(rows$std.error, clustered$std.error / 1.5)
})

test_that("with blocks every replicate keeps each block's size", {
  # Treated units in block 2 score 1 and everyone else 0, so the blocked
  # difference-in-means is block 2's share of the subjects. Resampling within
  # blocks holds that share at 0.75 in every replicate
  dat <- data.frame(block = rep(1:2, c(20, 60)), Z = rep(0:1, 40))
  dat$Y <- as.numeric(dat$block == 2 & dat$Z == 1)
  set.seed(343)
  boot_fit <- np_bootstrap(Y ~ Z, data = dat,
                           estimator = estimatr::difference_in_means,
                           blocks = block, times = 50)
  expect_equal(boot_fit$boot_results$estimate, rep(0.75, 50))
})

test_that("estimators that cannot be resampled are refused", {
  dat <- make_boot_data()
  expect_error(
    np_bootstrap(Y ~ Z, data = dat, estimator = estimatr::horvitz_thompson,
                 condition_prs = rep(0.5, nrow(dat))),
    "does not support horvitz_thompson"
  )
  dat$block <- rep(1:2, each = 100)
  dat$pair <- rep(1:100, each = 2)
  dat$pair[100:101] <- 0
  expect_error(
    np_bootstrap(Y ~ Z, data = dat, estimator = estimatr::difference_in_means,
                 clusters = pair, blocks = block),
    "within one block"
  )
})
