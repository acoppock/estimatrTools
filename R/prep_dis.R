#' Prepare an outcome for estimating a difference in slopes
#'
#' Appends to \code{data} a linearized outcome, \code{.dis}, whose difference
#' in means between treatment arms estimates the difference in slopes: the
#' slope of \code{Y} on \code{X} among all units under treatment, minus the
#' slope of \code{Y} on \code{X} among all units under control. Both \code{X}
#' and \code{Y} may respond to treatment. Estimation and inference are left to
#' the \pkg{estimatr} estimators, fitted with \code{.dis} as the outcome.
#'
#' @section The prepared outcome:
#' Each unit is weighted by \eqn{w = N_h / n_{hz}}, the size of its block over
#' the size of its block-by-arm cell (an unblocked sample is one block). Within
#' each arm, with \eqn{M} the weighted mean with weights \eqn{w},
#' \deqn{x = X - M(X), \quad y = Y - M(Y), \quad v = M(x^2), \quad
#'   \beta = M(xy) / v,}
#' \deqn{\mathtt{.dis} = \beta + x (y - \beta x) / v.}
#' The weighted mean of \code{.dis} in each arm is that arm's slope
#' \eqn{\beta}, since the weighted mean of the second term is zero by the
#' slope's normal equation. Moments are taken over the whole arm, not within
#' blocks: centering within blocks would remove the between-block information
#' the population slope contains. The weights make each block count in
#' proportion to its size whatever its allocation fraction.
#'
#' @section Estimation:
#' Read the coefficient and standard error on \code{Z}. No second-stage
#' weights are needed. Under complete randomization:
#' \preformatted{
#' d <- prep_dis(Y ~ Z + X, data = trial)
#' lm_robust(.dis ~ Z, data = d, se_type = "HC2")
#' lm_lin(.dis ~ Z, covariates = ~ W, data = d, se_type = "HC2")
#' }
#' Under complete randomization within blocks, without and with adjustment:
#' \preformatted{
#' b <- prep_dis(Y ~ Z + X, data = trial, blocks = site)
#' lm_lin(.dis ~ Z, covariates = ~ .dis_block, data = b, se_type = "HC2")
#' lm_lin(.dis ~ Z, covariates = ~ .dis_block * W, data = b, se_type = "HC2")
#' }
#' The centered block indicators and their interactions with treatment give
#' each block contrast the weight \eqn{N_h / N}. The unadjusted blocked fit
#' equals \code{difference_in_means(.dis ~ Z, blocks = .dis_block, data = b)}.
#' A plain regression of \code{.dis} on \code{Z} ignores the blocking and can
#' change the estimate when allocation fractions differ across blocks. The
#' adjusted blocked fit has separate adjustment slopes in every cell, so HC2
#' needs full rank and leverage below one in every cell; with sparse cells use
#' the unadjusted fit.
#'
#' Adjustment covariates enter only at estimation. Drop rows with missing
#' covariates \emph{before} calling \code{prep_dis()}, so that both stages use
#' the same rows: \code{.dis} depends on every row of the analysis sample.
#'
#' @section What the estimate and standard error are:
#' Without adjustment, the coefficient on \code{Z} equals the \code{X}-by-
#' \code{Z} interaction from weighted least squares of \code{Y} on \code{X},
#' \code{Z}, and their interaction with weights \eqn{w}; without blocks, or
#' with equal allocation fractions in every block, ordinary least squares gives
#' the same coefficient. The HC2 standard error generally differs from HC2 on
#' that interaction regression, because the leverage corrections differ.
#'
#' The blocked HC2 variance without adjustment is
#' \eqn{\sum_h (N_h / N)^2 \sum_z s^2_{hz} / n_{hz}}, with \eqn{s^2_{hz}} the
#' sample variance of \code{.dis} in cell \eqn{(h, z)}. It estimates a
#' first-order bound on the randomization variance that omits the
#' unidentified negative term for within-block variation in unit-level effects
#' on the influence score. Adjustment subtracts the fitted contribution of
#' chance covariate imbalance from each arm mean within each block; these
#' corrections vanish asymptotically (fixed number of growing blocks, stable
#' block shares and arm fractions), so the target is unchanged though the
#' estimate can move. No exact coverage claim follows from the regression
#' output, and coverage in small samples has not been checked by simulation.
#' Cluster assignment and matched pairs are not covered.
#'
#' @section Resampling:
#' \code{.dis} depends on the arm moments of the full sample. A bootstrap of
#' the slope difference itself must recompute \code{.dis} inside each
#' resample; resampling a fixed \code{.dis} column bootstraps the linearization
#' instead. Neither \code{\link{np_bootstrap}} nor \code{\link{wild_bootstrap}}
#' has been verified for this procedure.
#'
#' @param formula \code{Y ~ Z + X} or \code{Y ~ Z}: the outcome, then the
#'   treatment indicator (numeric, coded 0 and 1), then the slope predictor.
#'   Every term must be a bare column name; transformations, interactions, and
#'   further terms are refused.
#' @param data A data frame. Any grouping is ignored.
#' @param blocks Optional bare column name (or string) of the blocking
#'   variable. Names are resolved in \code{data}; inject one held in a
#'   variable with \code{!!}.
#' @param slope The slope predictor as a bare column name (or string), when
#'   the formula has no second right-hand term. Given in both places, it is
#'   refused.
#'
#' @return An ungrouped tibble with the rows of \code{data} in their original
#'   order, all of its columns, and \code{.dis}; with \code{blocks}, also
#'   \code{.dis_block}, the blocks as a factor with unused levels removed.
#'
#' @examples
#' set.seed(343)
#' n <- 300
#' trial <- data.frame(
#'   site = rep(c("a", "b", "c"), each = n / 3),
#'   Z = c(rep(0:1, 50), rep(0:1, c(30, 70)), rep(0:1, c(70, 30))),
#'   W = rnorm(n)
#' )
#' trial$X <- trial$W + 0.5 * trial$Z + rnorm(n)
#' trial$Y <- (1 + 0.5 * trial$Z) * trial$X + trial$W + rnorm(n)
#'
#' d <- prep_dis(Y ~ Z + X, data = trial)
#' estimatr::lm_robust(.dis ~ Z, data = d, se_type = "HC2")
#'
#' b <- trial |> prep_dis(Y ~ Z, data = _, slope = X, blocks = site)
#' estimatr::lm_lin(.dis ~ Z, covariates = ~ .dis_block * W, data = b,
#'                  se_type = "HC2")
#'
#' @export
prep_dis <- function(formula, data, blocks = NULL, slope = NULL) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }
  vars <- dis_formula_vars(formula, slope_name = dis_column_name(rlang::enquo(slope), "slope"))
  block_name <- dis_column_name(rlang::enquo(blocks), "blocks")

  missing_cols <- setdiff(c(unlist(vars), block_name), names(data))
  if (length(missing_cols) > 0) {
    stop("Not columns of `data`: ", paste(missing_cols, collapse = ", "), ".",
         call. = FALSE)
  }
  if (!is.null(block_name) && block_name %in% unlist(vars)) {
    stop("`blocks` must differ from the outcome, treatment, and slope columns.",
         call. = FALSE)
  }
  new_cols <- c(".dis", if (!is.null(block_name)) ".dis_block")
  taken <- intersect(new_cols, names(data))
  if (length(taken) > 0) {
    stop("`data` already has column(s) ", paste(taken, collapse = ", "),
         "; rename before preparing.", call. = FALSE)
  }

  out <- tibble::new_tibble(as.list(data), nrow = nrow(data))
  Y <- out[[vars$outcome]]
  Z <- out[[vars$treatment]]
  X <- out[[vars$slope]]

  for (v in c(vars$outcome, vars$slope)) {
    if (!is.numeric(out[[v]]) || !all(is.finite(out[[v]]))) {
      stop("`", v, "` must be numeric with no missing or non-finite values.",
           call. = FALSE)
    }
  }
  if (!is.numeric(Z) || anyNA(Z) || !all(Z %in% c(0, 1))) {
    stop("The treatment `", vars$treatment, "` must be numeric, coded 0 and 1, ",
         "with no missing values.", call. = FALSE)
  }

  if (is.null(block_name)) {
    block <- factor(rep(1L, nrow(out)))
  } else {
    if (anyNA(out[[block_name]])) {
      stop("The blocks `", block_name, "` have missing values.", call. = FALSE)
    }
    block <- droplevels(as.factor(out[[block_name]]))
  }

  # Cell counts and weights ----
  b <- as.integer(block)
  n_blocks <- nlevels(block)
  cell <- (b - 1L) * 2L + Z + 1L
  cell_n <- matrix(tabulate(cell, nbins = 2L * n_blocks), ncol = 2, byrow = TRUE,
                   dimnames = list(levels(block), c("control", "treated")))
  thin <- which(cell_n < 2, arr.ind = TRUE)
  if (nrow(thin) > 0) {
    where <- if (is.null(block_name)) {
      paste0(colnames(cell_n)[thin[, 2]], " (", cell_n[thin], ")")
    } else {
      paste0("block '", rownames(cell_n)[thin[, 1]], "' ",
             colnames(cell_n)[thin[, 2]], " (", cell_n[thin], ")")
    }
    need <- if (is.null(block_name)) {
      "Each arm needs at least two units."
    } else {
      "Each block needs at least two units in each arm."
    }
    stop(need, " Too few in: ", paste(where, collapse = ", "), ".", call. = FALSE)
  }
  w <- tabulate(b, nbins = n_blocks)[b] / tabulate(cell, nbins = 2L * n_blocks)[cell]

  # Linearized outcome within each arm ----
  dis <- numeric(nrow(out))
  for (z in 0:1) {
    arm <- Z == z
    wz <- w[arm]
    # Remove the common offset before computing the weighted mean.
    x <- X[arm]
    x <- x - x[1L]
    x <- x - stats::weighted.mean(x, wz)
    y <- Y[arm] - stats::weighted.mean(Y[arm], wz)
    v <- stats::weighted.mean(x^2, wz)
    if (!is.finite(v) || (v == 0 && any(x != 0))) {
      stop("Rescale the slope predictor to compute its variance.", call. = FALSE)
    }
    # A spread this small relative to the values themselves is rounding error.
    if (sqrt(v) <= 8 * .Machine$double.eps * max(abs(X[arm]))) {
      stop("`", vars$slope, "` has no variance in the ",
           if (z == 1) "treated" else "control", " arm, so its slope is undefined.",
           call. = FALSE)
    }
    beta <- stats::weighted.mean(x * y, wz) / v
    dis[arm] <- beta + x * (y - beta * x) / v
  }

  out$.dis <- dis
  if (!is.null(block_name)) out$.dis_block <- block
  out
}

# The outcome, treatment, and slope names from `formula` (and `slope_name`).
dis_formula_vars <- function(formula, slope_name) {
  if (!inherits(formula, "formula") || length(formula) != 3) {
    stop("`formula` must be two-sided: Y ~ Z + X or Y ~ Z.", call. = FALSE)
  }
  split_plus <- function(e) {
    if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3) {
      c(split_plus(e[[2]]), list(e[[3]]))
    } else {
      list(e)
    }
  }
  pieces <- c(list(formula[[2]]), split_plus(formula[[3]]))
  if (!all(vapply(pieces, is.name, logical(1))) ||
      any(vapply(pieces, identical, logical(1), as.name(".")))) {
    stop("Every term of `formula` must be a bare column name, with no ",
         "transformations, interactions, or intercept terms.", call. = FALSE)
  }
  names_in <- vapply(pieces, as.character, character(1))
  rhs_n <- length(names_in) - 1
  if (rhs_n > 2) {
    stop("`formula` takes at most two right-hand terms: treatment, then slope ",
         "predictor. Adjustment covariates belong in the estimation step.",
         call. = FALSE)
  }
  if (rhs_n == 2 && !is.null(slope_name)) {
    stop("The slope predictor is given twice, in `formula` and in `slope`.",
         call. = FALSE)
  }
  if (rhs_n == 1 && is.null(slope_name)) {
    stop("Name the slope predictor, as Y ~ Z + X or with `slope`.", call. = FALSE)
  }
  all_names <- c(names_in, slope_name)
  if (anyDuplicated(all_names)) {
    stop("The outcome, treatment, and slope predictor must be three different ",
         "columns.", call. = FALSE)
  }
  list(outcome = all_names[1], treatment = all_names[2], slope = all_names[3])
}

# A captured bare name or string as a column name; NULL when not supplied.
dis_column_name <- function(quo, arg) {
  expr <- rlang::quo_get_expr(quo)
  if (is.null(expr)) return(NULL)
  if (rlang::is_symbol(expr)) return(rlang::as_string(expr))
  if (rlang::is_string(expr)) return(expr)
  stop("`", arg, "` must be a bare column name or a string.", call. = FALSE)
}
