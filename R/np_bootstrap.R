#' Nonparametric bootstrap of an estimatr estimator
#'
#' Refits one of the \pkg{estimatr} estimators on \code{times} resamples of the
#' data and returns the fit on the original data alongside the coefficients from
#' every resample. Summarize it with \code{\link[broom]{tidy}}, which reports the
#' bootstrap standard deviation as a standard error and percentile confidence
#' bounds.
#'
#' Every fit, the original included, uses \code{se_type = "none"}, since no
#' fit's own standard errors are used: the spread across replicates is the
#' standard error.
#'
#' @section What gets resampled:
#' Without \code{clusters} or \code{blocks}, rows, \code{nrow(data)} of them
#' with replacement. With \code{clusters}, whole clusters, so the dependence
#' within a cluster is kept; a cluster drawn twice enters the replicate twice.
#' With \code{blocks}, the draw is made separately within each block, so every
#' replicate holds each block's original number of rows (or clusters) and the
#' blocks keep their weights. Clusters must be nested in blocks. The
#' \code{clusters} and \code{blocks} arguments are the estimator's own, passed
#' through \code{...}, so resampling within blocks is available only for
#' \code{difference_in_means}, the one estimator that takes \code{blocks}.
#'
#' @section What the point estimate is:
#' The coefficient from the fit on the original data, not the mean of the
#' bootstrap draws. Only the uncertainty comes from the resamples. The interval
#' is the plain percentile interval, with no bias correction or acceleration, so
#' it is not centered on the point estimate when the bootstrap distribution is
#' skewed.
#'
#' @section Replicates that cannot be fitted:
#' A resample can be rank deficient, or miss a treatment arm in some block,
#' even when the original data does not. Such a replicate contributes
#' \code{NA} for the terms it lacks rather than being silently redrawn, and
#' \code{np_bootstrap} warns with the count so a summary computed from fewer
#' replicates than requested is visible rather than hidden. That single count
#' is the whole report: warnings raised by an individual replicate are
#' suppressed, since the replicate's own inference is discarded and a
#' per-replicate warning would fire a thousand times on a default call.
#'
#' @section Estimators:
#' \code{\link[estimatr]{difference_in_means}},
#' \code{\link[estimatr]{lm_robust}}, \code{\link[estimatr]{lm_lin}}, and
#' \code{\link[estimatr]{iv_robust}}. Not
#' \code{\link[estimatr]{horvitz_thompson}}: its assignment probabilities
#' belong to the original rows, and a resample no longer matches them.
#'
#' @param formula The estimator's formula.
#' @param data A data frame.
#' @param estimator The estimator, as for \code{\link{wild_bootstrap}}.
#' @param ... Further arguments for \code{estimator}, such as \code{blocks},
#'   \code{clusters}, \code{covariates}, or \code{weights}. Arguments naming
#'   columns are evaluated inside each resample, so a weight travels with the
#'   rows that were drawn. A vector from outside \code{data} is evaluated once
#'   and resampled with the rows. A formula that uses one is an error: add the
#'   variable to \code{data}.
#' @param times Number of bootstrap replicates.
#'
#' @return An object of class \code{np_bootstrap}: a list with
#'   \code{original_mod}, the fit on the original data, and
#'   \code{boot_results}, a tibble with one row per replicate per term
#'   (\code{replicate}, \code{term}, \code{estimate}).
#'
#' @examples
#' set.seed(343)
#' n <- 200
#' dat <- data.frame(Z = rep(0:1, n / 2), X = rnorm(n),
#'                   village = rep(1:50, each = 4))
#' dat$Y <- 0.5 * dat$Z + dat$X + rnorm(n)
#'
#' boot_fit <- np_bootstrap(Y ~ Z + X, data = dat,
#'                          estimator = estimatr::lm_robust, times = 200)
#' broom::tidy(boot_fit)
#'
#' # Resampling villages rather than rows
#' np_bootstrap(Y ~ Z, data = dat, estimator = estimatr::difference_in_means,
#'              clusters = village, times = 200) |>
#'   broom::tidy()
#'
#' @seealso \code{\link{tidy.np_bootstrap}} for the summary, and
#'   \code{\link{wild_bootstrap}} for a bootstrap that keeps the design fixed.
#' @importFrom stats complete.cases setNames
#' @export
np_bootstrap <- function(formula, data, estimator, ..., times = 1000) {
  dots <- rlang::enquos(...)
  if (estimator_kind(estimator) == "horvitz_thompson") {
    stop("np_bootstrap() does not support horvitz_thompson: a resample no ",
         "longer matches the declaration's assignment probabilities.",
         call. = FALSE)
  }
  # Sampling units (rows or clusters) and the blocks they are drawn within
  arg <- function(name) {
    if (name %in% names(dots)) rlang::eval_tidy(dots[[name]], data)
  }
  n <- nrow(data)
  cluster <- arg("clusters")
  block <- arg("blocks")
  if (is.null(cluster)) cluster <- seq_len(n)
  if (is.null(block)) block <- rep(1, n)
  unit <- match(cluster, unique(cluster))
  rows_by_unit <- split(seq_len(n), unit)
  unit_block <- block[match(seq_along(rows_by_unit), unit)]
  if (any(block != unit_block[unit])) {
    stop("Every cluster must lie within one block.", call. = FALSE)
  }
  units_by_block <- split(seq_along(rows_by_unit), unit_block)

  fit <- function(d, args) {
    rlang::eval_tidy(rlang::call2(estimator, formula, data = d, !!!args))
  }
  # No fit needs clusters (they affect only the SE) or an SE: the spread
  # across replicates is the standard error
  replicate_dots <- c(
    dots[setdiff(names(dots), c("clusters", "se_type"))],
    rlang::quos(se_type = "none")
  )
  # A vector from outside `data` does not move with the resampled rows. An
  # argument that uses one is evaluated here and indexed by the drawn rows; a
  # formula that uses one cannot be, so it is refused.
  refuse_outside_rows(formula, data, "formula")
  outside <- list()
  for (name in setdiff(names(replicate_dots), "se_type")) {
    value <- rlang::eval_tidy(replicate_dots[[name]], data)
    if (rlang::is_formula(value)) {
      refuse_outside_rows(value, data, name)
    } else if (length(outside_rows(replicate_dots[[name]], data)) > 0) {
      if (!is.atomic(value) || !is.null(dim(value)) || length(value) != n) {
        stop("`", name, "` must have one value per row of `data`.",
             call. = FALSE)
      }
      outside[[name]] <- value
    }
  }
  original_mod <- fit(data, replicate_dots)
  term_levels <- broom::tidy(original_mod)$term

  draws <- lapply(seq_len(times), function(b) {
    drawn <- unlist(lapply(units_by_block, function(u) {
      u[sample.int(length(u), length(u), replace = TRUE)]
    }))
    idx <- unlist(rows_by_unit[drawn], use.names = FALSE)
    resample <- data[idx, , drop = FALSE]
    for (name in names(outside)) {
      replicate_dots[[name]] <- rlang::quo(!!outside[[name]][idx])
    }
    # Warnings from the replicate itself are suppressed. estimatr 2.0 warns
    # when a resample is rank deficient and a coefficient is dropped, which is
    # the ordinary outcome of resampling a sparse factor and is exactly what
    # the count below reports once.
    fit_b <- tryCatch(
      suppressWarnings(broom::tidy(fit(resample, replicate_dots))),
      error = function(e) NULL
    )
    if (is.null(fit_b)) {
      stats::setNames(rep(NA_real_, length(term_levels)), term_levels)
    } else {
      # Index by name: a rank-deficient resample can drop a term entirely, and
      # positional indexing would then shift every later coefficient onto the
      # wrong term.
      stats::setNames(fit_b$estimate, fit_b$term)[term_levels]
    }
  })

  boot_matrix <- do.call(rbind, draws)
  n_failed <- sum(!stats::complete.cases(boot_matrix))
  if (n_failed > 0) {
    warning(
      "np_bootstrap: ", n_failed, " of ", times,
      " replicates could not be fitted for every term and contribute NA.",
      call. = FALSE
    )
  }

  boot_results <- tibble::tibble(
    replicate = rep(seq_len(times), each = length(term_levels)),
    term = factor(rep(term_levels, times = times), levels = term_levels),
    # Row-major, so each replicate's terms stay together in the order above.
    estimate = unname(as.vector(t(boot_matrix)))
  )

  structure(
    list(original_mod = original_mod, boot_results = boot_results),
    class = "np_bootstrap"
  )
}

# Names used in a formula or quosure that are not columns of data and hold one
# value (or one row) per row of data
outside_rows <- function(expr, data) {
  env <- if (rlang::is_quosure(expr)) rlang::quo_get_env(expr) else environment(expr)
  if (rlang::is_quosure(expr)) expr <- rlang::quo_get_expr(expr)
  if (is.atomic(expr) && length(expr) == nrow(data)) return("an inlined vector")
  candidates <- setdiff(all.vars(expr), c(names(data), ".", ".data"))
  Filter(function(v) {
    v == ".env" || NROW(get0(v, envir = env)) == nrow(data)
  }, candidates)
}

refuse_outside_rows <- function(formula, data, name) {
  found <- outside_rows(formula, data)
  if (length(found) > 0) {
    stop("`", name, "` uses ", paste(found, collapse = ", "), ", which is not ",
         "a column of `data` and would not be resampled with the rows. Add it ",
         "to `data` first.", call. = FALSE)
  }
}

#' Summarize a nonparametric bootstrap
#'
#' Reduces the replicates held by \code{\link{np_bootstrap}} to one row per
#' term: the estimate from the original fit, the standard deviation across
#' replicates as its standard error, and percentile confidence bounds.
#'
#' Replicates that could not be fitted are excluded term by term, so a term that
#' survived every resample uses every replicate even when another term did not.
#' \code{np_bootstrap} has already warned about the count.
#'
#' @param x An object of class \code{np_bootstrap}.
#' @param alpha One minus the confidence level, so \code{0.05} gives a 95
#'   percent interval.
#' @param ... Ignored.
#'
#' @return A tibble with columns \code{term}, \code{estimate},
#'   \code{std.error}, \code{conf.low}, and \code{conf.high}, in the term order
#'   of the original fit.
#'
#' @examples
#' set.seed(343)
#' n <- 200
#' dat <- data.frame(Z = rep(0:1, n / 2), X = rnorm(n))
#' dat$Y <- 0.5 * dat$Z + dat$X + rnorm(n)
#'
#' boot_fit <- np_bootstrap(Y ~ Z + X, data = dat,
#'                          estimator = estimatr::lm_robust, times = 200)
#' broom::tidy(boot_fit)
#' broom::tidy(boot_fit, alpha = 0.10)
#'
#' @importFrom broom tidy
#' @importFrom stats quantile sd
#' @export
tidy.np_bootstrap <- function(x, alpha = 0.05, ...) {
  point <- broom::tidy(x$original_mod)
  by_term <- split(x$boot_results$estimate, x$boot_results$term)
  usable <- lapply(by_term, function(e) e[is.finite(e)])

  tibble::tibble(
    term = point$term,
    estimate = point$estimate,
    std.error = vapply(usable, stats::sd, numeric(1), USE.NAMES = FALSE),
    conf.low = vapply(
      usable, stats::quantile, numeric(1), probs = alpha / 2, names = FALSE,
      USE.NAMES = FALSE
    ),
    conf.high = vapply(
      usable, stats::quantile, numeric(1), probs = 1 - alpha / 2,
      names = FALSE, USE.NAMES = FALSE
    )
  )
}
