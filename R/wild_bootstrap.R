#' Studentized wild bootstrap interval for an estimatr estimator
#'
#' Fits one of the \pkg{estimatr} estimators and replaces its normal critical
#' value with one from the studentized wild bootstrap: the procedure of Gerber
#' and Green, \emph{Field Experiments}, second edition, Section 3.6, extended
#' from the difference-in-means to \code{\link[estimatr]{lm_robust}},
#' \code{\link[estimatr]{lm_lin}}, \code{\link[estimatr]{horvitz_thompson}}, and
#' \code{\link[estimatr]{iv_robust}}. With \code{clusters}, every subject in a
#' cluster shares one coin flip, which is the wild cluster bootstrap.
#'
#' @section The procedure:
#' A residual model supplies fitted values and residuals. Each cluster's
#' residuals are inflated by \eqn{(I - H_{gg})^{-1/2}}, where \eqn{H_{gg}} is
#' the cluster's block of the residual model's hat matrix (the CR2 adjustment;
#' without clusters each subject is its own cluster, and the factor is
#' \eqn{1 / \sqrt{1 - h_{ii}}}). A draw flips one coin per cluster, adds or
#' subtracts the inflated residuals from the fitted values, and records
#' \eqn{t^* = (\hat\tau^* - \hat\tau) / \widehat{SE}^*}. The interval is
#' \eqn{\hat\tau \pm c^* \widehat{SE}}, where \eqn{c^*} is the \eqn{1 - \alpha}
#' quantile of \eqn{|t^*|}, so it is symmetric around the estimate. The
#' estimate and standard error are the estimator's own; only \eqn{c^*} comes
#' from the bootstrap.
#'
#' @section The residual model:
#' \describe{
#'   \item{\code{difference_in_means}, \code{horvitz_thompson}}{Cell means,
#'   where a cell is one treatment arm within one block. For
#'   \code{horvitz_thompson}, blocks and clusters are read from the
#'   \code{randomizr} declaration passed as \code{condition_prs}.}
#'   \item{\code{lm_robust}}{The regression itself.}
#'   \item{\code{lm_lin}}{The regression itself: treatment, centered
#'   covariates, and their interactions.}
#'   \item{\code{iv_robust}}{The structural equation for the outcome, and a
#'   first stage (each endogenous regressor on the instruments) for the
#'   endogenous regressors. One coin per cluster flips both sets of residuals,
#'   so the bootstrap keeps the correlation between them, as in Davidson and
#'   MacKinnon (2010). The inflation uses the hat matrix of the instruments.}
#' }
#'
#' @section Closed form or refits:
#' For \code{difference_in_means}, \code{lm_robust}, and \code{lm_lin}, the
#' estimate is a fixed linear contrast of an OLS fit, so a draw's estimate and
#' CR2 (or HC2) standard error follow from matrix products and the estimator is
#' never refitted. When the only further arguments are \code{blocks},
#' \code{clusters}, and \code{covariates}, the estimator's default standard
#' error is the CR2 (or HC2) one the closed form computes, so the observed
#' estimate and standard error come from the closed form too and the estimator
#' is not called at all. With other arguments the estimator is fitted once, and
#' the closed form is used only when it reproduces that fit's estimate and
#' standard error, as it does at the default \code{se_type}. Otherwise, and
#' always for
#' \code{horvitz_thompson} and \code{iv_robust}, every draw refits the
#' estimator, which costs one fit per draw. The \code{path} column of the
#' result says which was used, and \code{refit = TRUE} forces refits.
#'
#' @section Enumerating the flips:
#' With \code{times = NULL}, every one of the \eqn{2^G} sequences of flips for
#' \eqn{G} clusters is used, which makes \eqn{c^*} exact rather than simulated.
#' The function refuses when \eqn{G > 25} in closed form and when \eqn{G > 16}
#' with refits.
#'
#' @section What is refused:
#' \code{weights}, \code{subset}, \code{fixed_effects} (put the factor in the
#' formula instead), \code{condition1}, and \code{condition2}; an outcome or
#' endogenous regressor that is an expression rather than a column; missing
#' values in the variables of the model; and a residual model in which a
#' cluster has leverage one, such as a cluster alone in its arm of a block,
#' since its residuals cannot be inflated.
#'
#' @param formula The estimator's formula.
#' @param data A data frame.
#' @param estimator One of \code{\link[estimatr]{difference_in_means}},
#'   \code{\link[estimatr]{lm_robust}}, \code{\link[estimatr]{lm_lin}},
#'   \code{\link[estimatr]{horvitz_thompson}}, or
#'   \code{\link[estimatr]{iv_robust}}.
#' @param ... Further arguments for \code{estimator}, such as \code{blocks},
#'   \code{clusters}, \code{covariates}, \code{se_type}, or
#'   \code{condition_prs}. Bare column names resolve against \code{data} as
#'   they would in the estimator. The flips are drawn at the level of
#'   \code{clusters}.
#' @param term The term whose interval is wanted. Defaults to the first term
#'   other than the intercept.
#' @param times The number of sequences of flips to sample, or \code{NULL} to
#'   use all of them.
#' @param alpha One minus the confidence level, as in \pkg{estimatr}.
#' @param refit If \code{TRUE}, refit the estimator on every draw even when the
#'   closed form is available.
#'
#' @return A one-row tibble of class \code{wild_bootstrap} with columns
#'   \code{term}, \code{estimate}, \code{std.error}, \code{c_star},
#'   \code{conf.low}, \code{conf.high}, \code{outcome}, \code{draws}, and
#'   \code{path}. Its \code{\link{tidy}} method returns the same row as a plain
#'   tibble, so the function can serve as the \code{.method} of
#'   \code{DeclareDesign::declare_estimator}.
#'
#' @references Gerber, Alan S., and Donald P. Green. \emph{Field Experiments:
#'   Design, Analysis, and Interpretation}. Second edition, forthcoming.
#'
#'   Davidson, Russell, and James G. MacKinnon (2010). Wild Bootstrap Tests for
#'   IV Regression. \emph{Journal of Business and Economic Statistics} 28(1):
#'   128-144. \doi{10.1198/jbes.2009.07221}
#'
#'   Roodman, David, Morten Orregaard Nielsen, James G. MacKinnon, and Matthew
#'   D. Webb (2019). Fast and Wild: Bootstrap Inference in Stata Using
#'   boottest. \emph{The Stata Journal} 19(1): 4-60.
#'   \doi{10.1177/1536867X19830877}
#'
#' @examples
#' set.seed(343)
#' dat <- data.frame(
#'   Z = rep(0:1, each = 10),
#'   X = rnorm(20),
#'   village = rep(1:10, each = 2)
#' )
#' dat$Y <- dat$Z + dat$X + rnorm(20, sd = 1 + dat$Z)
#'
#' # Difference-in-means, all 2^20 sequences of flips
#' wild_bootstrap(Y ~ Z, data = dat, estimator = estimatr::difference_in_means,
#'                times = NULL)
#'
#' # Covariate-adjusted, clustered, 1,999 sampled sequences
#' wild_bootstrap(Y ~ Z + X, data = dat, estimator = estimatr::lm_robust,
#'                clusters = village, times = 1999)
#'
#' @importFrom stats model.matrix quantile
#' @export
wild_bootstrap <- function(formula, data, estimator, ...,
                           term = NULL, times = 9999, alpha = 0.05,
                           refit = FALSE) {
  dots <- rlang::enquos(...)
  kind <- estimator_kind(estimator)
  refused <- intersect(
    names(dots),
    c("weights", "subset", "fixed_effects", "condition1", "condition2")
  )
  if (length(refused) > 0) {
    stop("wild_bootstrap() does not support ",
         paste0("`", refused, "`", collapse = ", "), ".", call. = FALSE)
  }
  if (!is.name(formula[[2]])) {
    stop("The outcome must be a column of data; create it as one first.",
         call. = FALSE)
  }
  outcome <- as.character(formula[[2]])
  arg <- function(name) {
    if (name %in% names(dots)) rlang::eval_tidy(dots[[name]], data)
  }
  covariates <- arg("covariates")
  used <- intersect(c(all.vars(formula), all.vars(covariates)), names(data))
  if (anyNA(data[used])) {
    stop("Drop the rows with missing values in ",
         paste(used, collapse = ", "), " first.", call. = FALSE)
  }

  if (kind == "horvitz_thompson") {
    declaration <- arg("condition_prs")
    if (!inherits(declaration, "ra_declaration")) {
      stop("With horvitz_thompson, pass the randomizr declaration as ",
           "`condition_prs`, so that the blocks and clusters are known.",
           call. = FALSE)
    }
    block <- declaration$blocks
    cluster <- declaration$clusters
  } else {
    block <- arg("blocks")
    cluster <- arg("clusters")
  }

  fit <- function(d) {
    broom::tidy(rlang::eval_tidy(
      rlang::call2(estimator, formula, data = d, !!!dots)
    ))
  }
  # At the default standard errors of the OLS family, the closed form below
  # is the estimator (the tests hold it to estimatr), so the observed fit is
  # skipped: on 10,000 clustered subjects it costs more than 1,000 draws
  default_term <- if (kind == "difference_in_means") {
    all.vars(formula[[3]])[1]
  } else if (kind %in% c("lm_robust", "lm_lin")) {
    setdiff(colnames(model.matrix(formula, data)), "(Intercept)")[1]
  }
  trusted <- !refit &&
    kind %in% c("difference_in_means", "lm_robust", "lm_lin") &&
    all(names(dots) %in% c("blocks", "clusters", "covariates")) &&
    (is.null(term) || identical(term, default_term))
  if (trusted) {
    term <- default_term
  } else {
    observed <- fit(data)
    if (is.null(term)) term <- setdiff(observed$term, "(Intercept)")[1]
    observed_row <- observed[observed$term == term, ]
    if (nrow(observed_row) != 1) {
      stop("`term` must be one of ", paste(observed$term, collapse = ", "),
           ".", call. = FALSE)
    }
    estimate <- observed_row$estimate
    std_error <- observed_row$std.error
  }

  y <- data[[outcome]]
  n <- length(y)
  if (is.null(cluster)) cluster <- seq_len(n)
  g <- match(cluster, unique(cluster))

  # Residual model ----
  # X is the residual model's design and contrast the weights on its
  # coefficients that give the estimate (used by the closed form only)
  model <- switch(
    kind,
    difference_in_means = ,
    horvitz_thompson = cell_model(formula, data, block),
    lm_robust = list(X = model.matrix(formula, data)),
    lm_lin = lin_model(formula, covariates, data),
    iv_robust = list(X = model.matrix(iv_parts(formula)$instruments, data))
  )
  X <- model$X
  Q <- qr(X)
  if (Q$rank < ncol(X)) {
    stop("The residual model is rank deficient.", call. = FALSE)
  }
  inflate <- function(x) cr2_inflate(x, qr.Q(Q), g)

  # Draws ----
  if (kind == "iv_robust") {
    parts <- iv_parts(formula)
    regressors <- function(d) model.matrix(parts$regressors, d)
    beta <- stats::setNames(observed$estimate, observed$term)
    beta <- beta[colnames(regressors(data))]
    u_tilde <- inflate(y - drop(regressors(data) %*% beta))
    D <- as.matrix(data[parts$endogenous])
    D_hat <- D - qr.resid(Q, D)
    v_tilde <- inflate(D - D_hat)
    simulate <- function(flip) {
      d <- data
      for (j in seq_along(parts$endogenous)) {
        d[[parts$endogenous[j]]] <- D_hat[, j] + v_tilde[, j] * flip[g]
      }
      d[[outcome]] <- drop(regressors(d) %*% beta) + u_tilde[, 1] * flip[g]
      d
    }
  } else {
    e <- qr.resid(Q, y)
    fitted <- y - e
    e_tilde <- inflate(e)[, 1]
    simulate <- function(flip) {
      d <- data
      d[[outcome]] <- fitted + e_tilde * flip[g]
      d
    }
  }
  t_refit <- function(flips) {
    apply(flips, 2, function(flip) {
      draw <- fit(simulate(flip))
      draw <- draw[draw$term == term, ]
      (draw$estimate - estimate) / draw$std.error
    })
  }

  # The closed form: estimate = a'y, and the CR2 variance is the sum over
  # clusters of (w_g'e_g)^2 with w_g = (I - H_gg)^{-1/2} a_g
  closed <- FALSE
  if (!refit && kind %in% c("difference_in_means", "lm_robust", "lm_lin")) {
    contrast <- model$contrast
    if (is.null(contrast)) contrast <- as.numeric(colnames(X) == term)
    a <- drop(X %*% solve(crossprod(X), contrast))
    w <- inflate(a)[, 1]
    if (trusted) {
      estimate <- sum(a * y)
      std_error <- sqrt(sum(rowsum(w * e, g)^2))
    }
    closed <- any(contrast != 0) &&
      isTRUE(all.equal(sum(a * y), estimate)) &&
      isTRUE(all.equal(sqrt(sum(rowsum(w * e, g)^2)), std_error))
  }
  # A draw's residuals are U = e_tilde * flips[g, ], so every sum the closed
  # form needs is a cluster-level sum times the flips: G rows, not n
  if (closed) {
    Q_mat <- qr.Q(Q)
    a_e <- as.vector(rowsum(a * e_tilde, g))
    w_e <- as.vector(rowsum(w * e_tilde, g))
    Q_e <- rowsum(Q_mat * e_tilde, g)
    w_Q <- rowsum(w * Q_mat, g)
  }
  t_closed <- function(flips) {
    w_resid <- w_e * flips - w_Q %*% crossprod(Q_e, flips)
    colSums(a_e * flips) / sqrt(colSums(w_resid^2))
  }
  t_stars <- if (closed) t_closed else t_refit

  G <- max(g)
  chunk <- max(1, floor(2^22 / n))
  if (is.null(times)) {
    limit <- if (closed) 25 else 16
    if (G > limit) {
      stop("Enumerating all 2^", G, " sequences of flips is infeasible",
           if (!closed) " with refits", "; set `times` to sample them.",
           call. = FALSE)
    }
    # Every sequence, as the bits of 0 to 2^G - 1
    flip_sets <- lapply(
      split(0:(2^G - 1), ceiling(seq_len(2^G) / chunk)),
      function(k) {
        1 - 2 * outer(seq_len(G) - 1, k, function(bit, x) (x %/% 2^bit) %% 2)
      }
    )
  } else {
    flips <- matrix(sample(c(-1, 1), G * times, replace = TRUE), nrow = G)
    flip_sets <- lapply(
      split(seq_len(times), ceiling(seq_len(times) / chunk)),
      function(k) flips[, k, drop = FALSE]
    )
  }
  t_all <- unlist(lapply(flip_sets, t_stars))
  c_star <- quantile(abs(t_all), 1 - alpha, names = FALSE)

  out <- tibble::tibble(
    term = term,
    estimate = estimate,
    std.error = std_error,
    c_star = c_star,
    conf.low = estimate - c_star * std_error,
    conf.high = estimate + c_star * std_error,
    outcome = outcome,
    draws = length(t_all),
    path = if (closed) "closed form" else "refit"
  )
  class(out) <- c("wild_bootstrap", class(out))
  out
}

#' Summarize a wild bootstrap
#'
#' @param x An object of class \code{wild_bootstrap}.
#' @param ... Ignored.
#'
#' @return The one-row result of \code{\link{wild_bootstrap}} as a plain
#'   tibble.
#'
#' @export
tidy.wild_bootstrap <- function(x, ...) {
  class(x) <- setdiff(class(x), "wild_bootstrap")
  x
}

estimator_kind <- function(estimator) {
  kinds <- list(
    difference_in_means = estimatr::difference_in_means,
    horvitz_thompson = estimatr::horvitz_thompson,
    lm_robust = estimatr::lm_robust,
    lm_lin = estimatr::lm_lin,
    iv_robust = estimatr::iv_robust
  )
  kind <- names(kinds)[vapply(kinds, identical, logical(1), estimator)]
  if (length(kind) != 1) {
    stop("`estimator` must be one of estimatr's difference_in_means, ",
         "horvitz_thompson, lm_robust, lm_lin, or iv_robust.", call. = FALSE)
  }
  kind
}

# Cell-means model for the difference-in-means and Horvitz-Thompson
# estimators: one indicator per arm within block, and a contrast that weights
# each block's difference by its share of the subjects
cell_model <- function(formula, data, block) {
  if (length(all.vars(formula[[3]])) != 1) {
    stop("formula must have the form outcome ~ treatment.", call. = FALSE)
  }
  z <- eval(formula[[3]], data, environment(formula))
  if (!all(z %in% c(0, 1))) {
    stop("The treatment must be coded 0 and 1.", call. = FALSE)
  }
  if (is.null(block)) block <- rep(1, length(z))
  cell <- interaction(z, block, drop = TRUE)
  first <- match(levels(cell), cell)
  if (any(table(block[first]) != 2)) {
    stop("Every block must hold treated and control subjects.", call. = FALSE)
  }
  block_share <- vapply(block[first], function(b) mean(block == b), numeric(1))
  list(
    X = model.matrix(~ 0 + cell),
    contrast = block_share * ifelse(z[first] == 1, 1, -1)
  )
}

# The Lin (2013) design: treatment, covariates centered at their means, and
# every treatment-by-covariate interaction
lin_model <- function(formula, covariates, data) {
  X_t <- model.matrix(formula, data)
  X_c <- model.matrix(covariates, data)[, -1, drop = FALSE]
  X_c <- sweep(X_c, 2, colMeans(X_c))
  interactions <- lapply(colnames(X_t)[-1], function(z) X_t[, z] * X_c)
  list(X = cbind(X_t, X_c, do.call(cbind, interactions)))
}

# The two sides of an iv_robust formula, y ~ regressors | instruments, and the
# endogenous regressors: those not among the instruments
iv_parts <- function(formula) {
  rhs <- formula[[3]]
  if (!is.call(rhs) || !identical(rhs[[1]], as.name("|"))) {
    stop("An iv_robust formula has the form y ~ regressors | instruments.",
         call. = FALSE)
  }
  endogenous <- setdiff(all.vars(rhs[[2]]), all.vars(rhs[[3]]))
  if (length(endogenous) == 0) {
    stop("No endogenous regressor: every regressor is also an instrument.",
         call. = FALSE)
  }
  list(
    regressors = stats::reformulate(paste(deparse(rhs[[2]]), collapse = " ")),
    instruments = stats::reformulate(paste(deparse(rhs[[3]]), collapse = " ")),
    endogenous = endogenous
  )
}

# Multiply each cluster's rows of x by (I - H_gg)^{-1/2}, where H_gg is that
# cluster's block of the hat matrix Q Q'
cr2_inflate <- function(x, Q, g) {
  x <- as.matrix(x)
  h <- rowSums(Q^2)
  if (any(h > 1 - 1e-10)) stop(leverage_one, call. = FALSE)
  singleton <- tabulate(g)[g] == 1
  x[singleton, ] <- x[singleton, , drop = FALSE] / sqrt(1 - h[singleton])
  # H_gg has rank at most ncol(Q). With Q_g = U S V', the inverse root of
  # I - U S^2 U' is I + U diag((1 - s^2)^(-1/2) - 1) U', which costs O(n_g p^2)
  # where an eigendecomposition of the n_g x n_g block costs O(n_g^3)
  for (idx in split(which(!singleton), g[!singleton])) {
    s <- svd(Q[idx, , drop = FALSE], nv = 0)
    if (max(s$d^2) > 1 - 1e-10) stop(leverage_one, call. = FALSE)
    scale <- 1 / sqrt(1 - s$d^2) - 1
    x[idx, ] <- x[idx, , drop = FALSE] +
      s$u %*% (scale * crossprod(s$u, x[idx, , drop = FALSE]))
  }
  x
}

leverage_one <- paste(
  "A cluster has leverage one in the residual model (for example, it is the",
  "only cluster in its arm of a block), so its residuals cannot be inflated."
)
