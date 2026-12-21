dis_data <- function(sizes = c(60, 80, 100), fractions = c(1 / 3, 1 / 2, 3 / 4),
                     block_shift = 0, seed = 343) {
  set.seed(seed)
  site <- rep(seq_along(sizes), sizes)
  Z <- unlist(Map(function(n, p) sample(rep(0:1, c(n - round(n * p), round(n * p)))),
                  sizes, fractions))
  W <- rnorm(length(site))
  X <- W + 0.5 * Z + block_shift * site + rnorm(length(site))
  Y <- (1 + 0.5 * Z) * X + W + block_shift * site^2 + rnorm(length(site))
  tibble::tibble(id = seq_along(site), site = letters[site], Z, W, X, Y)
}

# Weights N_h / n_hz, computed independently of prep_dis().
dis_weights <- function(d, blocks) {
  n_h <- ave(rep(1, nrow(d)), blocks, FUN = length)
  n_hz <- ave(rep(1, nrow(d)), blocks, d$Z, FUN = length)
  n_h / n_hz
}

# Formula forms and output ----

test_that("Y ~ Z + X and Y ~ Z with slope give the same result", {
  d <- dis_data()
  a <- prep_dis(Y ~ Z + X, data = d, blocks = site)
  b <- prep_dis(Y ~ Z, data = d, slope = X, blocks = site)
  s <- prep_dis(Y ~ Z, data = d, slope = "X", blocks = "site")
  blk <- "site"
  i <- prep_dis(Y ~ Z + X, data = d, blocks = !!blk)
  expect_identical(a, b)
  expect_identical(a, s)
  expect_identical(a, i)
})

test_that("the output keeps rows, columns, and order, and adds .dis and .dis_block", {
  d <- dis_data()
  d$site <- factor(d$site, levels = c("z", "a", "b", "c"))
  out <- prep_dis(Y ~ Z + X, data = d, blocks = site)
  expect_s3_class(out, "tbl_df")
  expect_identical(names(out), c(names(d), ".dis", ".dis_block"))
  expect_identical(out[names(d)], d)
  expect_identical(levels(out$.dis_block), c("a", "b", "c"))

  unblocked <- prep_dis(Y ~ Z + X, data = as.data.frame(d))
  expect_identical(names(unblocked), c(names(d), ".dis"))
})

test_that("the native pipe placeholder works", {
  d <- dis_data()
  expect_identical(d |> prep_dis(Y ~ Z + X, data = _, blocks = site),
                   prep_dis(Y ~ Z + X, data = d, blocks = site))
})

test_that("incoming grouping is ignored and dropped", {
  skip_if_not_installed("dplyr")
  d <- dis_data()
  g <- dplyr::group_by(d, site, Z)
  out <- prep_dis(Y ~ Z + X, data = g, blocks = site)
  expect_false(dplyr::is_grouped_df(out))
  expect_equal(out$.dis, prep_dis(Y ~ Z + X, data = d, blocks = site)$.dis)
})

test_that("shuffling rows permutes .dis with them", {
  d <- dis_data()
  set.seed(343)
  shuffled <- d[sample(nrow(d)), ]
  a <- prep_dis(Y ~ Z + X, data = d, blocks = site)
  b <- prep_dis(Y ~ Z + X, data = shuffled, blocks = site)
  expect_equal(b$.dis[order(b$id)], a$.dis)
})

test_that("relabeling blocks changes nothing but the labels", {
  d <- dis_data()
  relabeled <- d
  relabeled$site <- c(a = "q", b = "m", c = "b")[d$site]
  a <- prep_dis(Y ~ Z + X, data = d, blocks = site)
  b <- prep_dis(Y ~ Z + X, data = relabeled, blocks = site)
  expect_equal(b$.dis, a$.dis)
  fit_a <- estimatr::lm_lin(.dis ~ Z, covariates = ~ .dis_block, data = a, se_type = "HC2")
  fit_b <- estimatr::lm_lin(.dis ~ Z, covariates = ~ .dis_block, data = b, se_type = "HC2")
  expect_equal(fit_b$coefficients[["Z"]], fit_a$coefficients[["Z"]])
  expect_equal(fit_b$std.error[["Z"]], fit_a$std.error[["Z"]])
})

# Estimates and standard errors ----

test_that("unblocked: coefficient is the OLS interaction, SE is the Neyman formula", {
  d <- dis_data()
  out <- prep_dis(Y ~ Z + X, data = d)
  fit <- estimatr::lm_robust(.dis ~ Z, data = out, se_type = "HC2")
  ols <- stats::lm(Y ~ Z * X, data = d)
  expect_equal(fit$coefficients[["Z"]], stats::coef(ols)[["Z:X"]])

  neyman <- sqrt(stats::var(out$.dis[out$Z == 1]) / sum(out$Z == 1) +
                 stats::var(out$.dis[out$Z == 0]) / sum(out$Z == 0))
  expect_equal(fit$std.error[["Z"]], neyman)
})

test_that("arm means of .dis are the arm slopes", {
  d <- dis_data()
  out <- prep_dis(Y ~ Z + X, data = d)
  for (z in 0:1) {
    slope <- stats::coef(stats::lm(Y ~ X, data = d[d$Z == z, ]))[["X"]]
    expect_equal(mean(out$.dis[out$Z == z]), slope)
  }
})

blocked_check <- function(d) {
  out <- prep_dis(Y ~ Z + X, data = d, blocks = site)
  fit <- estimatr::lm_lin(.dis ~ Z, covariates = ~ .dis_block, data = out, se_type = "HC2")
  w <- dis_weights(d, d$site)
  wls <- stats::lm(Y ~ Z * X, data = d, weights = w)
  expect_equal(fit$coefficients[["Z"]], stats::coef(wls)[["Z:X"]])

  N <- nrow(out)
  manual_var <- sum(vapply(split(out, out$site), function(blk) {
    (nrow(blk) / N)^2 * sum(vapply(0:1, function(z) {
      stats::var(blk$.dis[blk$Z == z]) / sum(blk$Z == z)
    }, numeric(1)))
  }, numeric(1)))
  expect_equal(fit$std.error[["Z"]], sqrt(manual_var))

  dim <- estimatr::difference_in_means(.dis ~ Z, blocks = .dis_block, data = out)
  expect_equal(dim$coefficients[["Z"]], fit$coefficients[["Z"]])
  expect_equal(dim$std.error[["Z"]], fit$std.error[["Z"]])
  list(fit = fit, ols = stats::coef(stats::lm(Y ~ Z * X, data = d))[["Z:X"]])
}

test_that("blocked, equal allocation: WLS interaction, block variance, and OLS agree", {
  res <- blocked_check(dis_data(fractions = c(1 / 2, 1 / 2, 1 / 2)))
  expect_equal(res$fit$coefficients[["Z"]], res$ols)
})

test_that("blocked, unequal allocation: WLS interaction and block variance", {
  blocked_check(dis_data())
})

test_that("blocked, strong between-block association: OLS no longer agrees", {
  res <- blocked_check(dis_data(block_shift = 3))
  expect_gt(abs(res$fit$coefficients[["Z"]] - res$ols), 0.01)
})

test_that("adjusted blocked fit aggregates separate block fits by population shares", {
  out <- prep_dis(Y ~ Z + X, data = dis_data(block_shift = 1), blocks = site)
  pooled <- estimatr::lm_lin(.dis ~ Z, covariates = ~ .dis_block * W, data = out,
                             se_type = "HC2")
  N <- nrow(out)
  per_block <- lapply(split(out, out$site), function(blk) {
    fit <- estimatr::lm_lin(.dis ~ Z, covariates = ~ W, data = blk, se_type = "HC2")
    c(share = nrow(blk) / N, est = fit$coefficients[["Z"]], se = fit$std.error[["Z"]])
  })
  per_block <- do.call(rbind, per_block)
  expect_equal(pooled$coefficients[["Z"]],
               sum(per_block[, "share"] * per_block[, "est"]))
  expect_equal(pooled$std.error[["Z"]],
               sqrt(sum(per_block[, "share"]^2 * per_block[, "se"]^2)))
})

# Refusals ----

test_that("malformed formulas are refused", {
  d <- dis_data()
  expect_error(prep_dis(Y ~ Z, data = d), "slope predictor")
  expect_error(prep_dis(Y ~ Z + X, data = d, slope = X), "given twice")
  expect_error(prep_dis(Y ~ Z + X + W, data = d), "at most two")
  expect_error(prep_dis(Y ~ Z * X, data = d), "bare column name")
  expect_error(prep_dis(Y ~ Z + log(X), data = d), "bare column name")
  expect_error(prep_dis(log(Y) ~ Z + X, data = d), "bare column name")
  expect_error(prep_dis(Y ~ Z + X - 1, data = d), "bare column name")
  expect_error(prep_dis(Y ~ 0 + Z + X, data = d), "bare column name")
  expect_error(prep_dis(Y ~ ., data = d), "bare column name")
  expect_error(prep_dis(~ Z + X, data = d), "two-sided")
  expect_error(prep_dis(Y ~ Z + Z, data = d), "three different")
  expect_error(prep_dis(Y ~ Z, data = d, slope = Y), "three different")
  expect_error(prep_dis(Y ~ Z + nope, data = d), "Not columns.*nope")
  expect_error(prep_dis(Y ~ Z + X, data = d, blocks = nope), "Not columns.*nope")
  expect_error(prep_dis(Y ~ Z + X, data = d, blocks = c("a", "b")), "bare column name")
  expect_error(prep_dis(Y ~ Z + X, data = d, blocks = Z), "must differ")
})

test_that("non-finite, missing, and miscoded values are refused, not dropped", {
  d <- dis_data()
  bad <- d; bad$X[3] <- NA
  expect_error(prep_dis(Y ~ Z + X, data = bad), "`X` must be numeric")
  bad <- d; bad$Y[3] <- Inf
  expect_error(prep_dis(Y ~ Z + X, data = bad), "`Y` must be numeric")
  bad <- d; bad$X <- as.character(bad$X)
  expect_error(prep_dis(Y ~ Z + X, data = bad), "`X` must be numeric")
  bad <- d; bad$Z[3] <- 2
  expect_error(prep_dis(Y ~ Z + X, data = bad), "coded 0 and 1")
  bad <- d; bad$Z[3] <- NA
  expect_error(prep_dis(Y ~ Z + X, data = bad), "coded 0 and 1")
  bad <- d; bad$Z <- bad$Z == 1
  expect_error(prep_dis(Y ~ Z + X, data = bad), "coded 0 and 1")
  bad <- d; bad$site[3] <- NA
  expect_error(prep_dis(Y ~ Z + X, data = bad, blocks = site), "missing values")
})

test_that("thin or empty cells are refused and named", {
  d <- dis_data()
  one_treated <- d[!(d$site == "b" & d$Z == 1) | d$id == min(d$id[d$site == "b" & d$Z == 1]), ]
  expect_error(prep_dis(Y ~ Z + X, data = one_treated, blocks = site),
               "block 'b' treated \\(1\\)")
  no_control <- d[!(d$site == "c" & d$Z == 0), ]
  expect_error(prep_dis(Y ~ Z + X, data = no_control, blocks = site),
               "block 'c' control \\(0\\)")
  tiny <- d[c(which(d$Z == 0)[1], which(d$Z == 1)[1:5]), ]
  expect_error(prep_dis(Y ~ Z + X, data = tiny), "control \\(1\\)")
})

test_that("a predictor constant within an arm is refused", {
  d <- dis_data()
  d$X[d$Z == 1] <- 3
  expect_error(prep_dis(Y ~ Z + X, data = d), "no variance in the treated arm")
  d$X[d$Z == 1] <- 0
  expect_error(prep_dis(Y ~ Z + X, data = d), "no variance in the treated arm")
})

test_that("existing output columns are refused", {
  d <- dis_data()
  d$.dis <- 1
  expect_error(prep_dis(Y ~ Z + X, data = d), "already has column.*\\.dis")
  d <- dis_data()
  d$.dis_block <- 1
  expect_error(prep_dis(Y ~ Z + X, data = d, blocks = site), "\\.dis_block")
  expect_no_error(prep_dis(Y ~ Z + X, data = d))
})

test_that("translation preserves the linearized outcomes", {
  d <- data.frame(Z = rep(0:1, each = 4), X = rep(1:4, 2),
                  Y = c(1, 3, 2, 4, 2, 5, 5, 8))
  ref <- prep_dis(Y ~ Z + X, d)$.dis
  d$X <- d$X + 1e7
  expect_equal(prep_dis(Y ~ Z + X, d)$.dis, ref)
})

test_that("a slope predictor constant up to rounding has no variance", {
  d <- data.frame(Z = rep(0:1, each = 4), X = rep(c(0.3, 0.1 + 0.2), 4),
                  Y = c(1, 3, 2, 4, 2, 5, 5, 8))
  expect_gt(length(unique(d$X)), 1)
  expect_error(prep_dis(Y ~ Z + X, d), "no variance in the control arm")
  d$X <- 1e7
  expect_error(prep_dis(Y ~ Z + X, d), "no variance in the control arm")
})
