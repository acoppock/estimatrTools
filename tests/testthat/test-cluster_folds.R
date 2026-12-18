# Outcomes share a cluster effect; W1..W15 are constant within cluster and pure
# noise; X_ind is an individual-level predictor.
clustered_data <- function(seed, n_clusters = 40, m = 25, k = 15) {
  set.seed(seed)
  cl <- rep(seq_len(n_clusters), each = m)
  z_cluster <- sample(rep(0:1, n_clusters / 2))
  w <- matrix(rnorm(n_clusters * k), n_clusters, k, dimnames = list(NULL, paste0("W", seq_len(k))))
  dat <- data.frame(cl = cl, Z = z_cluster[cl], w[cl, , drop = FALSE], X_ind = rnorm(n_clusters * m))
  dat$Y <- 0.3 * dat$Z + rnorm(n_clusters)[cl] + dat$X_ind + rnorm(n_clusters * m)
  dat
}
candidates <- c(paste0("W", 1:15), "X_ind")
n_noise <- function(sel) sum(startsWith(sel, "W"))

test_that("cluster_folds keeps every cluster in one fold", {
  set.seed(1)
  cl <- rep(letters[1:13], times = 1:13)
  folds <- cluster_folds(cl)
  expect_length(folds, length(cl))
  expect_true(all(tapply(folds, cl, function(f) length(unique(f))) == 1))
  expect_setequal(unique(folds), 1:10)
  expect_setequal(unique(cluster_folds(rep(1:4, 5))), 1:4)
  expect_null(cluster_folds(c(1, 1, 2, 2)))
})

test_that("row-level folds admit cluster-level noise and cluster folds do not", {
  row_level <- 0
  clustered <- 0
  for (s in c(1, 3, 7)) {
    dat <- clustered_data(s)
    a <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat))
    b <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl))
    expect_true("X_ind" %in% a)
    expect_true("X_ind" %in% b)
    row_level <- row_level + n_noise(a)
    clustered <- clustered + n_noise(b)
  }
  expect_gte(row_level, 40)
  expect_lte(clustered, 5)
})

test_that("clusters may be a column name or a vector", {
  dat <- clustered_data(1)
  ids <- dat$cl
  expect_equal(
    all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl)),
    all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = ids))
  )
  expect_error(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = ids[-1]),
               "one entry per row")
})

test_that("rows with a missing cluster are left out of selection", {
  dat <- clustered_data(1)
  dat$cl_na <- dat$cl
  dat$cl_na[dat$cl == 1] <- NA
  expect_equal(
    all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl_na)),
    all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat[dat$cl != 1, ], clusters = cl))
  )
})

test_that("fewer than three clusters selects nothing", {
  dat <- clustered_data(1)
  dat$two <- ifelse(dat$cl <= 20, 1, 2)
  expect_length(all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = two)), 0)
})

test_that("the fitting functions select with their own clusters", {
  dat <- clustered_data(1)
  clustered_sel <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl))
  row_sel <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat))
  expect_false(setequal(clustered_sel, row_sel))

  fit_lin <- suppressWarnings(lm_lin_lasso(Y ~ Z, candidates, data = dat, clusters = cl))
  expect_setequal(selected_covariates(fit_lin), clustered_sel)
  expect_equal(fit_lin$se_type, "CR2")

  fit_add <- lm_robust_lasso(Y ~ Z, candidates, data = dat, clusters = cl)
  expect_setequal(selected_covariates(fit_add), clustered_sel)

  opt_out <- suppressWarnings(lm_lin_lasso(Y ~ Z, candidates, data = dat, clusters = cl,
                                           lasso_args = list(clusters = NULL)))
  expect_setequal(selected_covariates(opt_out), row_sel)
})

test_that("lasso_select_one folds by cluster, after subset", {
  dat <- clustered_data(1)
  a <- lasso_select_one(Y, candidates, data = dat)
  b <- lasso_select_one(Y, candidates, data = dat, clusters = cl)
  expect_gt(n_noise(a), n_noise(b))
  keep <- dat$Z == 1
  expect_equal(
    lasso_select_one(Y, candidates, data = dat, subset = keep, clusters = cl),
    lasso_select_one(Y, candidates, data = dat[keep, ], clusters = cl)
  )
})

test_that("check_attrition_lasso hands its clusters to selection", {
  dat <- clustered_data(1)
  set.seed(2)
  dat$Y[rbinom(nrow(dat), 1, 0.3) == 1] <- NA
  res <- check_attrition_lasso(dat, Z, outcomes = "Y", covariates = candidates,
                               clusters = cl, se_type = "CR2")
  dat$.miss <- as.integer(is.na(dat$Y))
  expected <- union(
    lasso_select_one("Y", candidates, data = dat, subset = !is.na(dat$Y), clusters = cl),
    lasso_select_one(".miss", candidates, data = dat, clusters = cl)
  )
  expect_setequal(strsplit(res$selected_covariates, ", ")[[1]], expected)
})

test_that("a data column named 'clusters' does not switch on cluster folds", {
  dat <- clustered_data(1)
  trap <- dat
  trap$clusters <- trap$cl
  row_sel <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat))
  expect_equal(all.vars(lasso_select_covariates(Y ~ Z, candidates, data = trap)), row_sel)
  expect_setequal(selected_covariates(suppressWarnings(lm_lin_lasso(Y ~ Z, candidates, data = trap))),
                  row_sel)
  expect_equal(lasso_select_one(Y, candidates, data = trap), lasso_select_one(Y, candidates, data = dat))
})

test_that("clusters held in a local variable reach selection from inside a function", {
  dat <- clustered_data(1)
  expected <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl))
  run_inside <- function(d) {
    ids <- d$cl
    suppressWarnings(lm_lin_lasso(Y ~ Z, candidates, data = d, clusters = ids))
  }
  expect_setequal(selected_covariates(run_inside(dat)), expected)
})

test_that("character and factor cluster ids give the same folds as their integer codes", {
  dat <- clustered_data(1)
  dat$cl_chr <- sprintf("village_%02d", dat$cl)
  dat$cl_fct <- factor(dat$cl_chr)
  expected <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl))
  expect_equal(all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl_chr)), expected)
  expect_equal(all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl_fct)), expected)
})

test_that("clustered selection is reproducible and leaves the caller's RNG alone", {
  dat <- clustered_data(5)
  set.seed(123)
  before <- runif(1)
  set.seed(123)
  a <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl))
  after <- runif(1)
  b <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl))
  expect_equal(a, b)
  expect_equal(before, after)
})

test_that("lambda.min with cluster folds keeps the individual predictor", {
  dat <- clustered_data(1)
  sel <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl,
                                          lambda_rule = "lambda.min"))
  expect_true("X_ind" %in% sel)
})

test_that("lm_moderator_lasso selects with its clusters", {
  dat <- clustered_data(1)
  dat$X_mod <- rep(0:1, length.out = nrow(dat))
  expected <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = cl))
  fit <- lm_moderator_lasso(Y ~ Z, moderator = "X_mod", data = dat, covariates = candidates,
                            clusters = cl)
  expect_setequal(selected_covariates(fit), expected)
  expect_equal(fit$se_type, "CR2")
})

test_that("clusters named in lasso_args override the fit's clusters for selection only", {
  dat <- clustered_data(1)
  dat$pair <- (dat$cl + 1) %/% 2
  expected <- all.vars(lasso_select_covariates(Y ~ Z, candidates, data = dat, clusters = dat$pair))
  fit <- suppressWarnings(lm_lin_lasso(Y ~ Z, candidates, data = dat, clusters = cl,
                                       lasso_args = list(clusters = dat$pair)))
  expect_setequal(selected_covariates(fit), expected)
  expect_equal(fit$nclusters, 40)
})

test_that("a regression whose rows span fewer than three clusters selects nothing", {
  set.seed(9)
  n <- 200
  x <- cbind(X_sig = rnorm(n), X_noise = rnorm(n))
  y <- 3 * x[, "X_sig"] + rnorm(n)
  expect_true("X_sig" %in% lasso_nonzero(x, y, "lambda.1se", clusters = rep(1:3, length.out = n)))
  expect_length(lasso_nonzero(x, y, "lambda.1se", clusters = rep(1:2, length.out = n)), 0)
})

test_that("check_attrition_lasso without clusters selects with row-level folds as before", {
  dat <- clustered_data(1)
  set.seed(2)
  dat$Y[rbinom(nrow(dat), 1, 0.3) == 1] <- NA
  res <- check_attrition_lasso(dat, Z, outcomes = "Y", covariates = candidates)
  dat$.miss <- as.integer(is.na(dat$Y))
  expected <- union(
    lasso_select_one("Y", candidates, data = dat, subset = !is.na(dat$Y)),
    lasso_select_one(".miss", candidates, data = dat)
  )
  expect_setequal(strsplit(res$selected_covariates, ", ")[[1]], expected)
})

test_that("lasso_select_one rejects clusters of the wrong length", {
  dat <- clustered_data(1)
  expect_error(lasso_select_one(Y, candidates, data = dat, clusters = dat$cl[-1]), "length nrow")
})
