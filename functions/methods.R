.model_label <- function(model) c(RW = "RWMove-SCR", OU = "OUMove-SCR", CT = "CT-SCR")[[model]]

print.movescr_fit <- function(x, digits = 4, ...) {
  cat(sprintf("%s fit: %d individuals, %d detections\n", .model_label(x$model), x$n, x$n_detections))
  if (!is.null(x$grid))
    cat(sprintf("Grid: %d cells of spacing %g; detection radius %g\n", x$grid$S, x$grid$spacing, x$radius))
  cat("\nEstimates:\n")
  print(x$estimates, digits = digits)
  cat(sprintf("\nPopulation size: %.1f (SE %.1f; 95%% CI %.1f to %.1f)\n",
              x$N[["estimate"]], x$N[["SE"]], x$N[["lcl"]], x$N[["ucl"]]))
  cat(sprintf("Density: %.4g (SE %.4g) per unit area, over an area of %g\n",
              x$density[["estimate"]], x$density[["SE"]], x$density[["area"]]))
  cat(sprintf("Negative log-likelihood: %.4f; AIC: %.2f\n", x$nll, 2 * x$k + 2 * x$nll))
  invisible(x)
}

#' Summarise a Move-SCR or CT-SCR fit
#'
#' @param object A fit from [fit_movescr()] or [fit_ctscr()].
#' @param ... Not used.
#' @return An object of class `"summary.movescr_fit"`, printed with the
#'   estimates, the population size and density, and the fits from every
#'   starting value. For OUMove-SCR, it also gives the standard deviation of
#'   the stationary distribution around the activity centre,
#'   \eqn{\sqrt{\sigma^2 / (2\alpha)}}, along each axis, and the time scale
#'   of attraction \eqn{1/\alpha}.
summary.movescr_fit <- function(object, ...) {
  out <- object
  if (object$model == "OU") {
    s2 <- object$estimates["sigma2", "estimate"]
    a <- object$estimates["alpha", "estimate"]
    out$derived <- c(home_range_sd = sqrt(s2 / (2 * a)), attraction_time = 1 / a)
  }
  class(out) <- c("summary.movescr_fit", class(object))
  out
}

print.summary.movescr_fit <- function(x, digits = 4, ...) {
  print.movescr_fit(x, digits = digits)
  if (!is.null(x$derived))
    cat(sprintf("Home-range SD (per axis): %.4g; attraction time scale 1/alpha: %.4g\n",
                x$derived[["home_range_sd"]], x$derived[["attraction_time"]]))
  cat(sprintf("Probability of detection: %.4f\n", x$p_det))
  if (!is.null(x$starts) && nrow(x$starts) > 1) {
    cat("\nFits from each starting value:\n")
    print(x$starts, digits = digits, row.names = FALSE)
  }
  if (x$convergence != 0) cat("\nWarning: the optimiser did not converge:", x$message, "\n")
  invisible(x)
}

coef.movescr_fit <- function(object, ...) setNames(object$estimates$estimate, rownames(object$estimates))

#' Covariance matrix of the parameter estimates
#'
#' @param object A fit from [fit_movescr()] or [fit_ctscr()].
#' @param scale `"natural"` for the covariance of the estimates in [coef()]
#'   (delta method), or `"log"` for the log-scale parameters used in the
#'   optimisation.
#' @param ... Not used.
#' @return A covariance matrix.
vcov.movescr_fit <- function(object, scale = c("natural", "log"), ...) {
  scale <- match.arg(scale)
  if (scale == "log") return(object$cov_log)
  e <- exp(object$par)
  object$cov_log * outer(e, e)
}

logLik.movescr_fit <- function(object, ...) {
  structure(-object$nll, df = object$k, nobs = object$n, class = "logLik")
}

#' Results of a fit as a one-row data frame
#'
#' Useful to collect the results of several fits, for example in a simulation
#' study.
#'
#' @param x A fit from [fit_movescr()] or [fit_ctscr()].
#' @param row.names,optional Not used.
#' @param ... Not used.
#' @return A data frame with one row: the model, settings, estimates and
#'   standard errors, population size and density, negative log-likelihood,
#'   AIC, convergence and computation time.
as.data.frame.movescr_fit <- function(x, row.names = NULL, optional = FALSE, ...) {
  e <- x$estimates
  get <- function(p, col) if (p %in% rownames(e)) e[p, col] else NA_real_
  data.frame(
    model = .model_label(x$model),
    d = if (is.null(x$grid)) NA else x$grid$spacing,
    b = if (is.null(x$radius)) NA else x$radius,
    S = if (is.null(x$grid)) NA else x$grid$S,
    N = x$N[["estimate"]], SE_N = x$N[["SE"]], lcl_N = x$N[["lcl"]], ucl_N = x$N[["ucl"]],
    p_det = x$p_det,
    density = x$density[["estimate"]], SE_density = x$density[["SE"]], area = x$density[["area"]],
    sigma2 = get("sigma2", "estimate"), SE_sigma2 = get("sigma2", "SE"),
    alpha = get("alpha", "estimate"), SE_alpha = get("alpha", "SE"),
    lambda0 = get("lambda0", "estimate"), SE_lambda0 = get("lambda0", "SE"),
    h0 = get("h0", "estimate"), SE_h0 = get("h0", "SE"),
    nll = x$nll, AIC = 2 * x$k + 2 * x$nll,
    converged = x$convergence == 0, minutes = x$minutes,
    row.names = NULL)
}
