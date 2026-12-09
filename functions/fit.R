#' Fit RWMove-SCR or OUMove-SCR
#'
#' Fits a Move-SCR model to camera-trap detection data by maximum likelihood.
#'
#' @section Model:
#' The location of each individual is a continuous-time Markov chain on the
#' cells of `grid`, moving between neighbouring cells. The individual starts
#' from the stationary distribution of its movement process, and is reflected
#' at the boundary of the grid.
#' \describe{
#'   \item{`model = "RW"`}{(RWMove-SCR) a random walk: the rate of moving to
#'     each neighbouring cell is \eqn{\sigma^2 / (2 d^2)}, which approximates a
#'     Brownian motion with variance \eqn{\sigma^2} per unit time along each
#'     axis. Parameters: \eqn{\sigma^2}, \eqn{\lambda_0}.}
#'   \item{`model = "OU"`}{(OUMove-SCR) a discretised Ornstein-Uhlenbeck
#'     process, with attraction of strength \eqn{\alpha} towards an individual
#'     activity centre. The activity centres are unknown and integrated out
#'     over the points of `ac`. \eqn{\alpha = 0} gives RWMove-SCR. Parameters:
#'     \eqn{\sigma^2}, \eqn{\alpha}, \eqn{\lambda_0}.}
#' }
#' Camera \eqn{k} detects an individual at rate \eqn{\lambda_0} while the
#' individual is within distance \eqn{b} (`radius`) of it (see
#' [disc_weights()]). The likelihood is conditional on detection, and the
#' population size is estimated by \eqn{\hat N = n / p(\hat\theta)}, where
#' \eqn{p(\theta)} is the probability that an individual is detected at least
#' once.
#'
#' @section Population size and density:
#' For OUMove-SCR, \eqn{N} is the number of individuals with activity centres
#' in the region covered by `ac`, and the density is \eqn{\hat N} divided by
#' the area of that region. For RWMove-SCR, which has no activity centres,
#' \eqn{N} is the number of individuals moving over the grid, and the density
#' is \eqn{\hat N} divided by the area of the grid. The argument `area` can be
#' used to give another area. The standard error of \eqn{\hat N} combines the
#' uncertainty in the parameters (delta method) and the binomial variation of
#' \eqn{n} given \eqn{N}; the confidence interval is log-normal, with lower
#' limit at least \eqn{n} (Chao, 1987).
#'
#' @section Starting values and computation time:
#' Optimisation is done with [stats::nlminb()] on the log scale, from each
#' starting value in turn; the fit with the largest likelihood is returned,
#' and all fits are summarised in the `starts` element of the result. The
#' likelihood of OUMove-SCR can be flat in \eqn{\alpha} near \eqn{\alpha = 0},
#' and can have local optima, so we recommend using several starting values,
#' including one with \eqn{\alpha} close to 0.
#'
#' The computation time increases with the number of grid cells and of
#' activity-centre points, and with the movement and detection rates relative
#' to the grid spacing. Fitting RWMove-SCR usually takes seconds, and
#' OUMove-SCR minutes to hours. The `lower` and `upper` bounds can prevent the
#' optimiser from trying extreme parameter values, at which one evaluation of
#' the likelihood can be very slow.
#'
#' @param data Detection data from [movescr_data()].
#' @param model `"RW"` for RWMove-SCR or `"OU"` for OUMove-SCR.
#' @param grid Grid of cells from [make_grid()]. All cameras must be inside it.
#' @param radius Radius \eqn{b} of the detection disc around each camera, in
#'   the units of the coordinates. It is fixed, not estimated.
#' @param ac For OUMove-SCR, the points over which activity centres are
#'   integrated: a grid from [make_grid()] (usually coarser than `grid`) or a
#'   mask from [secr::make.mask()]. Ignored for RWMove-SCR.
#' @param start Starting values on the natural scale: a named vector with
#'   elements `sigma2`, `lambda0` and, for OUMove-SCR, `alpha`, or a list of
#'   such vectors to use several starting values. If `NULL`, default starting
#'   values are used (see Details).
#' @param lower,upper Optional bounds on the parameters (natural scale), as
#'   named vectors like `start`.
#' @param init Initial distribution of the location of each individual:
#'   `"stationary"` (the stationary distribution of its movement process) or
#'   `"uniform"` (uniform over the grid). They are the same for RWMove-SCR.
#' @param area Area used to convert \eqn{\hat N} to a density (see Details).
#' @param n_threads Number of threads used to compute the likelihood; 0 uses
#'   all available threads.
#' @param trace If `TRUE`, prints a line after the fit from each starting
#'   value.
#'
#' @details
#' The default starting values are \eqn{\lambda_0 = 1}, a value of
#' \eqn{\sigma^2} computed from the distances between the cameras of successive
#' detections of the same individual, and, for OUMove-SCR, two starting values
#' of \eqn{\alpha}: \eqn{0.01/T} and \eqn{1/T}, where \eqn{T} is the survey
#' length.
#'
#' @return An object of class `"movescr_fit"`, with methods [print()],
#'   [summary()], [coef()], [vcov()], [logLik()] (and so [AIC()]), and
#'   [as.data.frame()]. It is a list including
#'   \item{estimates}{data frame of the parameter estimates, standard errors
#'     and 95% confidence intervals;}
#'   \item{N}{estimate of the population size, with standard error and 95%
#'     confidence interval;}
#'   \item{density}{estimated density and standard error, and the `area` used;}
#'   \item{p_det}{estimated probability that an individual is detected;}
#'   \item{par, cov_log}{estimates and their covariance matrix on the log
#'     scale;}
#'   \item{nll}{minimised negative log-likelihood;}
#'   \item{starts}{one row per starting value, with the estimates and
#'     negative log-likelihood reached from it;}
#'   \item{minutes}{computation time of the retained fit.}
#'
#' @references
#' Borchers, D., Distiller, G., Foster, R., Harmsen, B. and Milazzo, L. (2014).
#' Continuous-time spatially explicit capture-recapture models, with an
#' application to a jaguar camera-trap survey. *Methods in Ecology and
#' Evolution*, 5, 656-665.
#'
#' Chao, A. (1987). Estimating the population size for capture-recapture data
#' with unequal catchability. *Biometrics*, 43, 783-791.
#'
#' @examples
#' dat <- movescr_data(martens$detections, martens$traps, martens$survey_length)
#' grid <- make_grid(martens$traps, spacing = 0.5, buffer = 3)
#'
#' # RWMove-SCR (a few seconds)
#' fit_rw <- fit_movescr(dat, model = "RW", grid = grid, radius = 0.3)
#' fit_rw
#' summary(fit_rw)
#'
#' \donttest{
#' # OUMove-SCR, with activity centres integrated over a 1 km mesh (minutes)
#' ac <- make_grid(martens$traps, spacing = 1, buffer = 3)
#' fit_ou <- fit_movescr(dat, model = "OU", grid = grid, radius = 0.3, ac = ac,
#'                       start = list(c(sigma2 = 0.3, alpha = 1e-3, lambda0 = 5),
#'                                    c(sigma2 = 0.3, alpha = 0.2, lambda0 = 5)))
#' AIC(fit_rw, fit_ou)
#' }
fit_movescr <- function(data, model = c("RW", "OU"), grid, radius, ac = NULL, start = NULL,
                        lower = NULL, upper = NULL, init = c("stationary", "uniform"),
                        area = NULL, n_threads = getOption("movescr.threads", 0L), trace = FALSE) {
  call <- match.call()
  model <- match.arg(model)
  init <- match.arg(init)
  if (!inherits(data, "movescr_data")) stop("`data` must be made with movescr_data()")
  if (!inherits(grid, "movescr_grid")) stop("`grid` must be made with make_grid()")
  if (model == "OU" && is.null(ac))
    stop("OUMove-SCR needs the activity-centre points `ac`, e.g. make_grid(traps, spacing = 1, buffer = ...)")

  lik <- .movescr_likelihood(data, model, grid, radius, ac, init, n_threads)
  pnames <- lik$pnames
  if (is.null(area)) area <- lik$area
  if (!is.numeric(area) || length(area) != 1 || !is.finite(area) || area <= 0)
    stop("`area` must be a positive number")

  starts <- .check_start(if (is.null(start)) .default_start(data, grid, model) else start, pnames)
  lo <- log(.check_bound(lower, pnames, 0))
  up <- log(.check_bound(upper, pnames, Inf))

  fits <- vector("list", length(starts))
  for (j in seq_along(starts)) {
    fits[[j]] <- tryCatch(.fit_one(lik, log(starts[[j]]), lo, up, data$n, area),
                          error = function(e) {
                            warning(sprintf("start %d failed: %s", j, conditionMessage(e)), call. = FALSE)
                            NULL
                          })
    if (trace && !is.null(fits[[j]]))
      message(sprintf("start %d: nll = %.4f, N = %.1f, %.1f min", j, fits[[j]]$nll,
                      fits[[j]]$N[["estimate"]], fits[[j]]$minutes))
  }
  ok <- !vapply(fits, is.null, logical(1))
  if (!any(ok)) stop("the fit failed from every starting value")
  start_tab <- do.call(rbind, lapply(which(ok), function(j) {
    f <- fits[[j]]
    data.frame(start = j, t(setNames(exp(f$par), pnames)), nll = f$nll, N = f$N[["estimate"]],
               converged = f$convergence == 0, minutes = f$minutes)
  }))
  best <- fits[[which(ok)[which.min(vapply(fits[ok], `[[`, numeric(1), "nll"))]]]
  if (best$convergence != 0) warning("nlminb did not converge: ", best$message, call. = FALSE)

  structure(c(list(call = call, model = model, init = init, radius = radius,
                   grid = list(S = grid$S, spacing = grid$spacing, area = grid$area),
                   n_ac = nrow(lik$ac_xy), n = data$n, n_detections = sum(data$n_det),
                   survey_length = data$survey_length, starts = start_tab),
              best),
            class = "movescr_fit")
}

# ------------------------------------------------------------------------------
# Likelihood of Move-SCR for given data and settings.
# Returns the negative log-likelihood and the detection probability as
# functions of the log-scale parameters.
# ------------------------------------------------------------------------------
.movescr_likelihood <- function(data, model, grid, radius, ac, init, n_threads) {
  wts <- disc_weights(grid, data$traps, radius)
  if (any(abs(wts$area_check - 1) > 0.02))
    warning("the detection disc of some camera(s) extends beyond the grid: ",
            "the grid should extend further around the cameras", call. = FALSE)
  if (model == "OU") {
    mesh <- .as_mesh(ac)
    ac_xy <- mesh$xy
    area <- mesh$area
  } else {
    ac_xy <- matrix(colMeans(grid$cells), 1, 2)  # RW: rates do not depend on the activity centre
    area <- grid$area
  }
  storage.mode(ac_xy) <- "double"
  init_code <- c(uniform = 0L, stationary = 1L)[[init]]
  n_threads <- as.integer(n_threads)
  pnames <- if (model == "OU") c("sigma2", "alpha", "lambda0") else c("sigma2", "lambda0")
  # C++ parameters: c(log sigma^2, log alpha, log lambda0), alpha = 0 for the RW
  expand <- if (model == "OU") identity else function(theta) c(theta[1], -Inf, theta[2])
  cells <- grid$cells
  nll <- function(theta)
    .movescr_nll_cpp(expand(theta), cells, ac_xy, grid$row_ptr, grid$col_idx,
                     wts$w_ptr, wts$w_cell, wts$w_val, grid$spacing, data$survey_length, 0,
                     data$n_det, data$tt, data$kk, init_code, n_threads)
  p_det <- function(theta)
    max(mean(.movescr_pdet_cpp(expand(theta), cells, ac_xy, grid$row_ptr, grid$col_idx,
                               wts$w_ptr, wts$w_cell, wts$w_val, grid$spacing,
                               data$survey_length, 0, init_code, n_threads)), 1e-12)
  list(nll = nll, p_det = p_det, pnames = pnames, ac_xy = ac_xy, area = area, weights = wts)
}

# One fit from one starting value (log scale), with standard errors and N
.fit_one <- function(lik, theta0, lower, upper, n, area) {
  t_start <- Sys.time()
  nll <- lik$nll
  grad <- function(theta, eps = 1e-4)                      # central differences
    vapply(seq_along(theta), function(i) {
      up <- dn <- theta
      up[i] <- up[i] + eps
      dn[i] <- dn[i] - eps
      (nll(up) - nll(dn)) / (2 * eps)
    }, numeric(1))
  opt <- nlminb(theta0, nll, grad, lower = lower, upper = upper)

  k <- length(opt$par)
  H <- numDeriv::hessian(nll, opt$par)
  cov_log <- tryCatch(solve(H), error = function(e) matrix(NA_real_, k, k))
  dimnames(cov_log) <- list(lik$pnames, lik$pnames)
  est <- exp(opt$par)
  se_log <- suppressWarnings(sqrt(diag(cov_log)))
  z <- qnorm(0.975)
  estimates <- data.frame(estimate = est, SE = est * se_log,       # delta method
                          lcl = exp(opt$par - z * se_log), ucl = exp(opt$par + z * se_log),
                          row.names = lik$pnames)

  # Population size: N = n / p, SE from the delta method and binomial variation
  p <- lik$p_det(opt$par)
  N_fun <- function(theta) n / lik$p_det(theta)
  g <- numDeriv::grad(N_fun, opt$par)
  var_par <- as.numeric(t(g) %*% cov_log %*% g)
  var_n <- n * (1 - p) / p^2
  N_hat <- n / p
  SE_N <- sqrt(var_par + var_n)
  ci <- .lognormal_ci(N_hat, SE_N, n)

  list(par = setNames(opt$par, lik$pnames), cov_log = cov_log, estimates = estimates,
       nll = opt$objective, k = k, convergence = opt$convergence, message = opt$message,
       p_det = p,
       N = c(estimate = N_hat, SE = SE_N, lcl = ci[[1]], ucl = ci[[2]]),
       density = c(estimate = N_hat / area, SE = SE_N / area, area = area),
       minutes = as.numeric(difftime(Sys.time(), t_start, units = "mins")))
}

# Log-normal confidence interval for N with lower limit n (Chao, 1987)
.lognormal_ci <- function(N, SE, n, level = 0.95) {
  f0 <- pmax(N - n, 1e-8)
  C <- exp(qnorm(1 - (1 - level) / 2) * sqrt(log(1 + SE^2 / f0^2)))
  c(lcl = n + f0 / C, ucl = n + f0 * C)
}

.default_start <- function(data, grid, model) {
  d <- data$detections
  same <- d$id[-1] == d$id[-nrow(d)]
  xy <- data$traps[d$trap, , drop = FALSE]
  dist2 <- rowSums((xy[-1, , drop = FALSE] - xy[-nrow(xy), , drop = FALSE])^2)[same]
  dt <- diff(d$time)[same]
  sigma2 <- if (length(dt) && sum(dt) > 0) sum(dist2) / (2 * sum(dt)) else NA
  if (!is.finite(sigma2) || sigma2 <= 0) sigma2 <- grid$spacing^2
  T <- data$survey_length
  if (model == "RW") return(list(c(sigma2 = sigma2, lambda0 = 1)))
  list(c(sigma2 = sigma2, alpha = 0.01 / T, lambda0 = 1),
       c(sigma2 = sigma2, alpha = 1 / T, lambda0 = 1))
}

.check_start <- function(start, pnames) {
  if (is.numeric(start)) start <- list(start)
  if (!is.list(start) || !length(start)) stop("`start` must be a named vector or a list of named vectors")
  lapply(start, function(s) {
    if (!is.numeric(s) || length(s) != length(pnames))
      stop("each starting value must have elements ", paste(pnames, collapse = ", "))
    if (!is.null(names(s))) {
      if (!setequal(names(s), pnames))
        stop("each starting value must have elements ", paste(pnames, collapse = ", "))
      s <- s[pnames]
    }
    if (any(!is.finite(s)) || any(s <= 0)) stop("starting values must be positive")
    setNames(as.numeric(s), pnames)
  })
}

.check_bound <- function(b, pnames, default) {
  out <- setNames(rep(default, length(pnames)), pnames)
  if (is.null(b)) return(out)
  if (is.null(names(b))) {
    if (length(b) != length(pnames)) stop("bounds must have elements ", paste(pnames, collapse = ", "))
    names(b) <- pnames
  }
  if (!all(names(b) %in% pnames)) stop("bounds must have elements among ", paste(pnames, collapse = ", "))
  out[names(b)] <- b
  out
}
