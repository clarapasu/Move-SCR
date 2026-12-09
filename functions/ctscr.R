#' Fit the continuous-time SCR model (CT-SCR)
#'
#' Fits the continuous-time spatial capture-recapture model of Borchers et al.
#' (2014), which does not model movement: given its activity centre \eqn{s},
#' an individual is detected by camera \eqn{k} as a Poisson process with
#' constant rate given by the half-normal hazard
#' \deqn{h_k(s) = h_0 \exp\{-\|x_k - s\|^2 / (2\sigma^2)\},}
#' independently of its previous detections. It is used in the paper as the
#' standard model that Move-SCR is compared with.
#'
#' @param data Detection data from [movescr_data()].
#' @param ac Points over which activity centres are integrated: a grid from
#'   [make_grid()] or a mask from [secr::make.mask()]. \eqn{N} is the number
#'   of individuals with activity centres in this region.
#' @param start Starting values on the natural scale: a named vector with
#'   elements `h0` and `sigma2`, or a list of such vectors. If `NULL`, two
#'   default starting values are used.
#' @param area Area used to convert \eqn{\hat N} to a density; by default the
#'   area of the region covered by `ac`.
#' @param trace If `TRUE`, prints a line after the fit from each starting
#'   value.
#'
#' @return An object of class `"movescr_fit"` (see [fit_movescr()]), with
#'   parameters `h0` and `sigma2`.
#' @references Borchers, D., Distiller, G., Foster, R., Harmsen, B. and
#'   Milazzo, L. (2014). Continuous-time spatially explicit capture-recapture
#'   models, with an application to a jaguar camera-trap survey. *Methods in
#'   Ecology and Evolution*, 5, 656-665.
#' @examples
#' dat <- movescr_data(martens$detections, martens$traps, martens$survey_length)
#' ac <- make_grid(martens$traps, spacing = 1, buffer = 3)
#' fit_ct <- fit_ctscr(dat, ac)
#' fit_ct
fit_ctscr <- function(data, ac, start = NULL, area = NULL, trace = FALSE) {
  call <- match.call()
  if (!inherits(data, "movescr_data")) stop("`data` must be made with movescr_data()")
  mesh <- .as_mesh(ac)
  if (is.null(area)) area <- mesh$area
  pnames <- c("h0", "sigma2")
  if (is.null(start)) start <- list(c(h0 = 1, sigma2 = 1), c(h0 = 0.3, sigma2 = 0.3))
  starts <- .check_start(start, pnames)
  traps <- data$traps
  Tsurv <- data$survey_length
  n <- data$n
  nll <- function(theta) .ctscr_nll_cpp(theta, traps, data$n_det, data$tt, data$kk, mesh$xy, Tsurv)
  grad <- function(theta) numDeriv::grad(nll, theta)
  p_det <- function(theta) {
    h0 <- exp(theta[1])
    sigma2 <- exp(theta[2])
    H <- numeric(nrow(mesh$xy))
    for (k in seq_len(nrow(traps)))
      H <- H + h0 * exp(-((traps[k, 1] - mesh$xy[, 1])^2 + (traps[k, 2] - mesh$xy[, 2])^2) / (2 * sigma2))
    mean(1 - exp(-Tsurv * H))
  }

  fits <- lapply(seq_along(starts), function(j) {
    t0 <- Sys.time()
    f <- tryCatch(nlminb(log(starts[[j]]), nll, grad), error = function(e) {
      warning(sprintf("start %d failed: %s", j, conditionMessage(e)), call. = FALSE)
      NULL
    })
    if (!is.null(f)) {
      f$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
      if (trace) message(sprintf("start %d: nll = %.4f", j, f$objective))
    }
    f
  })
  ok <- !vapply(fits, is.null, logical(1))
  if (!any(ok)) stop("the fit failed from every starting value")
  start_tab <- do.call(rbind, lapply(which(ok), function(j)
    data.frame(start = j, t(setNames(exp(fits[[j]]$par), pnames)), nll = fits[[j]]$objective,
               converged = fits[[j]]$convergence == 0, minutes = fits[[j]]$minutes)))
  best <- fits[[which(ok)[which.min(vapply(fits[ok], `[[`, numeric(1), "objective"))]]]
  if (best$convergence != 0) warning("nlminb did not converge: ", best$message, call. = FALSE)

  t0 <- Sys.time()
  H <- numDeriv::hessian(nll, best$par)
  cov_log <- tryCatch(solve(H), error = function(e) matrix(NA_real_, 2, 2))
  dimnames(cov_log) <- list(pnames, pnames)
  est <- exp(best$par)
  se_log <- suppressWarnings(sqrt(diag(cov_log)))
  z <- qnorm(0.975)
  p <- p_det(best$par)
  g <- numDeriv::grad(function(theta) n / p_det(theta), best$par)
  SE_N <- sqrt(as.numeric(t(g) %*% cov_log %*% g) + n * (1 - p) / p^2)
  N_hat <- n / p
  ci <- .lognormal_ci(N_hat, SE_N, n)

  structure(list(call = call, model = "CT", n = n, n_detections = sum(data$n_det),
                 survey_length = Tsurv, n_ac = nrow(mesh$xy), starts = start_tab,
                 par = setNames(best$par, pnames), cov_log = cov_log,
                 estimates = data.frame(estimate = est, SE = est * se_log,
                                        lcl = exp(best$par - z * se_log), ucl = exp(best$par + z * se_log),
                                        row.names = pnames),
                 nll = best$objective, k = 2L, convergence = best$convergence, message = best$message,
                 p_det = p,
                 N = c(estimate = N_hat, SE = SE_N, lcl = ci[[1]], ucl = ci[[2]]),
                 density = c(estimate = N_hat / area, SE = SE_N / area, area = area),
                 minutes = best$minutes + as.numeric(difftime(Sys.time(), t0, units = "mins"))),
            class = "movescr_fit")
}
