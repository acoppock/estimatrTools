wild_data <- function(n = 40, seed = 343) {
  set.seed(seed)
  d <- data.frame(
    block = rep(1:2, each = n / 2),
    village = rep(seq_len(n / 2), each = 2),
    X = rnorm(n)
  )
  d$Z <- rep(rep(0:1, each = 2), n / 4)
  d$Y <- d$Z * (1 + d$block) + d$X + rnorm(n, sd = 1 + d$Z)
  d
}

# Closed form: the estimator's own estimate and SE ----

test_that("without blocks or clusters the SE is the Neyman SE", {
  d <- wild_data()
  wild <- wild_bootstrap(Y ~ Z, data = d,
    estimator = estimatr::difference_in_means, times = 99)
  dim <- estimatr::difference_in_means(Y ~ Z, data = d)
  expect_equal(wild$estimate, unname(dim$coefficients))
  expect_equal(wild$std.error, unname(dim$std.error))
  expect_equal(wild$path, "closed form")
})

test_that("with blocks the estimate and SE are the blocked difference-in-means", {
  d <- wild_data()[-c(1, 2, 7), ]
  wild <- wild_bootstrap(Y ~ Z, data = d,
    estimator = estimatr::difference_in_means, blocks = block, times = 99)
  dim <- estimatr::difference_in_means(Y ~ Z, data = d, blocks = block)
  expect_equal(wild$estimate, unname(dim$coefficients))
  expect_equal(wild$std.error, unname(dim$std.error))
  expect_equal(wild$path, "closed form")
})

test_that("with clusters the SE is the CR2 SE", {
  d <- wild_data()[-c(5, 9, 10), ]
  wild <- wild_bootstrap(Y ~ Z, data = d,
    estimator = estimatr::difference_in_means, clusters = village, times = 99)
  cr2 <- estimatr::lm_robust(Y ~ Z, data = d, clusters = village)
  expect_equal(wild$estimate, unname(cr2$coefficients[["Z"]]))
  expect_equal(wild$std.error, unname(cr2$std.error[["Z"]]))
  expect_equal(wild$path, "closed form")
})

# c* against outside computations ----

test_that("enumerated c* matches explicit refits over every sequence of flips", {
  d <- wild_data(n = 12)
  d$Y[d$Z == 1][1] <- 20
  wild <- wild_bootstrap(Y ~ Z, data = d,
    estimator = estimatr::difference_in_means, blocks = block, times = NULL)

  # Simulated outcomes built explicitly and the blocked estimator refitted on
  # each, sharing no code with the function
  cell_key <- paste(d$block, d$Z)
  fitted <- ave(d$Y, cell_key)
  inflated <- (d$Y - fitted) / sqrt(1 - 1 / ave(d$Y, cell_key, FUN = length))
  flips <- as.matrix(expand.grid(rep(list(c(-1, 1)), nrow(d))))
  fit <- function(y) {
    est <- estimatr::difference_in_means(Y ~ Z, data = transform(d, Y = y),
                                         blocks = block)
    c(est$coefficients, est$std.error)
  }
  observed <- fit(d$Y)
  t_star <- apply(flips, 1, function(f) {
    draw <- fit(fitted + f * inflated)
    (draw[1] - observed[1]) / draw[2]
  })
  expect_equal(wild$c_star, unname(quantile(abs(t_star), 0.95)))
  expect_equal(wild$conf.low, wild$estimate - wild$c_star * wild$std.error)
  expect_equal(wild$draws, 2^12)
})

test_that("Horvitz-Thompson c* matches explicit refits", {
  d <- wild_data(n = 12)
  declaration <- randomizr::declare_ra(N = 12, m = 6)
  wild <- wild_bootstrap(Y ~ Z, data = d,
                         estimator = estimatr::horvitz_thompson,
                         condition_prs = declaration, times = NULL)
  expect_equal(wild$path, "refit")

  fitted <- ave(d$Y, d$Z)
  inflated <- (d$Y - fitted) / sqrt(1 - 1 / 6)
  flips <- as.matrix(expand.grid(rep(list(c(-1, 1)), nrow(d))))
  fit <- function(y) {
    est <- estimatr::horvitz_thompson(Y ~ Z, data = transform(d, Y = y),
                                      condition_prs = declaration)
    c(est$coefficients, est$std.error)
  }
  observed <- fit(d$Y)
  expect_equal(wild$estimate, unname(observed[1]))
  expect_equal(wild$std.error, unname(observed[2]))
  t_star <- apply(flips, 1, function(f) {
    draw <- fit(fitted + f * inflated)
    (draw[1] - observed[1]) / draw[2]
  })
  expect_equal(wild$c_star, unname(quantile(abs(t_star), 0.95)))
})

closed_and_refit <- function(...) {
  set.seed(343)
  closed <- wild_bootstrap(..., times = 199)
  set.seed(343)
  refit <- wild_bootstrap(..., times = 199, refit = TRUE)
  list(closed = closed, refit = refit)
}

test_that("the closed form equals refits on the same flips", {
  d <- wild_data()
  cases <- list(
    closed_and_refit(Y ~ Z, data = d,
                     estimator = estimatr::difference_in_means,
                     blocks = block, clusters = village),
    closed_and_refit(Y ~ Z + X, data = d,
                     estimator = estimatr::lm_robust, clusters = village),
    closed_and_refit(Y ~ Z + X, data = d, estimator = estimatr::lm_robust),
    closed_and_refit(Y ~ Z, covariates = ~ X, data = d,
                     estimator = estimatr::lm_lin)
  )
  for (case in cases) {
    expect_equal(case$closed$path, "closed form")
    expect_equal(case$refit$path, "refit")
    expect_equal(case$closed$c_star, case$refit$c_star)
    expect_equal(case$closed$std.error, case$refit$std.error)
  }
})

test_that("without a fit, the closed form's estimate and SE are estimatr's", {
  d <- wild_data()
  cases <- list(
    list(Y ~ Z, estimatr::difference_in_means),
    list(Y ~ Z, estimatr::difference_in_means, blocks = quote(block)),
    list(Y ~ Z, estimatr::difference_in_means, clusters = quote(village)),
    list(Y ~ Z, estimatr::difference_in_means, blocks = quote(block),
         clusters = quote(village)),
    list(Y ~ Z + X, estimatr::lm_robust),
    list(Y ~ Z + X, estimatr::lm_robust, clusters = quote(village)),
    list(Y ~ Z, estimatr::lm_lin, covariates = ~ X),
    list(Y ~ Z, estimatr::lm_lin, covariates = ~ X, clusters = quote(village))
  )
  for (case in cases) {
    args <- c(list(case[[1]], data = d), case[-(1:2)])
    wild <- do.call(wild_bootstrap, c(args, estimator = case[[2]], times = 9))
    fit <- broom::tidy(do.call(case[[2]], args))
    fit <- fit[fit$term == "Z", ]
    expect_equal(wild$path, "closed form")
    expect_equal(wild$estimate, fit$estimate)
    expect_equal(wild$std.error, fit$std.error)
  }
})

test_that("a se_type the closed form does not reproduce falls back to refits", {
  d <- wild_data()
  wild <- wild_bootstrap(Y ~ Z + X, data = d, estimator = estimatr::lm_robust,
                         se_type = "HC1", times = 99)
  hc1 <- estimatr::lm_robust(Y ~ Z + X, data = d, se_type = "HC1")
  expect_equal(wild$path, "refit")
  expect_equal(wild$std.error, unname(hc1$std.error[["Z"]]))
})

test_that("with full compliance the IV bootstrap is the OLS bootstrap", {
  d <- wild_data()
  d$D <- d$Z
  set.seed(343)
  iv <- wild_bootstrap(Y ~ D + X | Z + X, data = d,
                       estimator = estimatr::iv_robust, clusters = village,
                       times = 199)
  set.seed(343)
  ols <- wild_bootstrap(Y ~ Z + X, data = d, estimator = estimatr::lm_robust,
                        clusters = village, times = 199, refit = TRUE)
  expect_equal(iv$term, "D")
  expect_equal(iv$c_star, ols$c_star)
})

test_that("IV c* matches explicit refits that flip both stages", {
  d <- wild_data(n = 12)
  set.seed(343)
  d$D <- d$Z * rbinom(12, 1, 0.7)
  d$D[d$Z == 1][1:2] <- c(0, 1)
  wild <- wild_bootstrap(Y ~ D | Z, data = d, estimator = estimatr::iv_robust,
                         times = NULL)
  expect_equal(wild$path, "refit")

  # First stage on the instrument, structural residuals at the 2SLS
  # coefficients, both inflated by the instrument hat values and flipped by
  # the same coin
  W <- cbind(1, d$Z)
  h <- rowSums((W %*% solve(crossprod(W))) * W)
  D_hat <- drop(W %*% solve(crossprod(W), crossprod(W, d$D)))
  fit <- function(y, dd) {
    est <- estimatr::iv_robust(Y ~ D | Z, data = transform(d, Y = y, D = dd))
    c(est$coefficients, est$std.error[["D"]])
  }
  observed <- fit(d$Y, d$D)
  u <- (d$Y - observed[1] - observed[2] * d$D) / sqrt(1 - h)
  v <- (d$D - D_hat) / sqrt(1 - h)
  flips <- as.matrix(expand.grid(rep(list(c(-1, 1)), nrow(d))))
  t_star <- apply(flips, 1, function(f) {
    d_star <- D_hat + f * v
    draw <- fit(observed[1] + observed[2] * d_star + f * u, d_star)
    (draw[2] - observed[2]) / draw[3]
  })
  expect_equal(wild$estimate, unname(observed[2]))
  expect_equal(wild$c_star, unname(quantile(abs(t_star), 0.95)))
})

# Interface ----

test_that("sampled flips are reproducible under a seed", {
  d <- wild_data()
  set.seed(343)
  a <- wild_bootstrap(Y ~ Z, data = d,
    estimator = estimatr::difference_in_means, clusters = village, times = 199)
  set.seed(343)
  b <- wild_bootstrap(Y ~ Z, data = d,
    estimator = estimatr::difference_in_means, clusters = village, times = 199)
  expect_identical(a, b)
})

test_that("arguments resolve from data or from the calling frame", {
  d <- wild_data()
  village_ids <- d$village
  set.seed(343)
  a <- wild_bootstrap(Y ~ Z, data = d,
    estimator = estimatr::difference_in_means, clusters = village, times = 99)
  set.seed(343)
  b <- wild_bootstrap(Y ~ Z, data = d,
    estimator = estimatr::difference_in_means, clusters = village_ids, times = 99)
  expect_identical(a, b)
})

test_that("tidy returns the row as a plain tibble", {
  wild <- wild_bootstrap(Y ~ Z, data = wild_data(),
    estimator = estimatr::difference_in_means, times = 99)
  tidied <- broom::tidy(wild)
  expect_false(inherits(tidied, "wild_bootstrap"))
  expect_s3_class(tidied, "tbl_df")
  expect_named(
    tidied,
    c("term", "estimate", "std.error", "c_star", "conf.low", "conf.high",
      "outcome", "draws", "path")
  )
})

test_that("designs the procedure cannot handle are refused", {
  d <- wild_data()
  one_cluster <- d[d$Z == 0 | d$village == 2, ]
  expect_error(
    wild_bootstrap(Y ~ Z, data = one_cluster,
    estimator = estimatr::difference_in_means, clusters = village, times = 99),
    "leverage one"
  )
  expect_error(
    wild_bootstrap(Y ~ Z, data = transform(d, Z = 2 * Z),
    estimator = estimatr::difference_in_means, times = 99),
    "coded 0 and 1"
  )
  expect_error(
    wild_bootstrap(Y ~ Z, data = d,
    estimator = estimatr::difference_in_means, weights = X, times = 99),
    "does not support `weights`"
  )
  expect_error(
    wild_bootstrap(Y ~ Z, data = d, estimator = estimatr::lm_robust,
                   fixed_effects = ~ block, times = 99),
    "does not support `fixed_effects`"
  )
  expect_error(wild_bootstrap(log(Y + 10) ~ Z, data = d,
    estimator = estimatr::difference_in_means, times = 99), "column")
  expect_error(
    wild_bootstrap(Y ~ Z, data = d, estimator = estimatr::horvitz_thompson,
                   times = 99),
    "randomizr declaration"
  )
  expect_error(wild_bootstrap(Y ~ Z, data = d, estimator = stats::lm), "one of")
  d$Y[3] <- NA
  expect_error(wild_bootstrap(Y ~ Z, data = d,
    estimator = estimatr::difference_in_means, times = 99), "missing values")
  big <- data.frame(Z = rep(0:1, 20), Y = rnorm(40))
  expect_error(wild_bootstrap(Y ~ Z, data = big,
    estimator = estimatr::difference_in_means, times = NULL), "infeasible")
})
