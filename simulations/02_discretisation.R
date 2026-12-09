# ==============================================================================
# APPENDIX B: DISCRETISATION ERROR
# Truth in CONTINUOUS space and time, fitted with Move-SCR on grids of spacing d
# ==============================================================================
# Truth (no spatial grid anywhere), same settings as the main simulation (Section 4):
#   * region M = points within `buffer` km of the cameras (continuous), reflecting
#     boundary (a step that would leave M is rejected: the individual stays put)
#   * alpha = 0:  Brownian motion, start uniform over M
#   * alpha > 0:  OU process dX = -alpha (X - mu) dt + sigma dW along each axis (exact
#                 Gaussian transition over a step dt), start from N(mu, sigma^2 / (2 alpha))
#                 truncated to M; activity centres mu drawn from the activity-centre mesh,
#                 as in Section 4, so that only the MOVEMENT is discretised (the mesh is
#                 studied in Appendix C)
#   * detection: camera k detects at rate lambda0 whenever |X - c_k| < b
#
# Fits at each d: alpha = 0 data -> RWMove-SCR; alpha > 0 data -> OUMove-SCR (at the
# values of d in ou_d) and RWMove-SCR. Any change of the estimates with d is
# discretisation error of the grid model.
# Computation time: about 1.5 days on 8 threads, mostly for OUMove-SCR at d <= 0.25 km.
#
# Run from the top folder of the repository:
#   caffeinate -i Rscript simulations/02_discretisation.R run \
#     >> results/simulations/discretisation/run_log.txt 2>&1
# Modes: pilot (one data set, timed), run (resumes where it stopped), summary.
# ==============================================================================
mode <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(mode)) mode <- "pilot"
stopifnot(mode %in% c("pilot", "run", "summary"))

source("setup.R")


# ==============================================================================
# SETTINGS
# ==============================================================================
n_sim  <- 50                       # data sets per alpha
Time   <- 11                       # days
dt     <- 0.001                    # simulation time step (days); step SD = 0.016 km
b      <- 0.3                      # detection disc radius (km)
buffer <- 3                        # M = R = points within `buffer` km of a camera
ac_spacing <- 1                    # AC integration mesh (km), fixed for all fits

sigma2_true  <- 0.265              # as Section 4
lambda0_true <- 4.73
D_true       <- 0.162              # N = 22 over the 135 km^2 AC region
alpha_values <- c(0, 0.25)
# Grid spacings to fit (km), in passes: all data sets at the coarse-to-fine sequence first,
# then the expensive d = 0.25 (about 5 min per OU fit) as a convergence check
d_passes     <- list(c(0.5, 0.75, 1, 1.5), 0.25, c(0.2, 0.15))
ou_d         <- c(0.2, 0.25, 0.5, 0.75, 1, 1.5)   # OUMove-SCR fitted (alpha > 0 data) at these d
# Fits planned for a data set: RW at every d; OU (alpha > 0 only) at d in ou_d
planned <- function(alpha, ds) {
  do.call(rbind, lapply(ds, function(d) data.frame(
    d = d, model = c(if (alpha > 0 && d %in% ou_d) "OU", "RW"))))
}
d_values     <- unlist(d_passes)

starts_OU <- list(c(sigma2 = 0.3, alpha = 1e-3, lambda0 = 5),   # close to the boundary alpha = 0
                  c(sigma2 = 0.3, alpha = 0.2,  lambda0 = 5))   # interior
starts_RW <- list(c(sigma2 = 0.3, lambda0 = 5), c(sigma2 = 1, lambda0 = 2))
bounds <- list(RW = list(lower = c(sigma2 = 1e-3, lambda0 = 1e-2),
                         upper = c(sigma2 = 10,   lambda0 = 200)),
               OU = list(lower = c(sigma2 = 1e-3, alpha = 1e-8, lambda0 = 1e-2),
                         upper = c(sigma2 = 10,   alpha = 10,   lambda0 = 200)))

out_dir  <- file.path(results_dir, "simulations", "discretisation")
out_file <- file.path(out_dir, if (mode == "pilot") "pilot_results.csv" else "results.csv")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# ==============================================================================
# CAMERAS AND ACTIVITY-CENTRE MESH
# ==============================================================================
traps_xy <- as.matrix(traps[, c("x", "y")])
K <- nrow(traps_xy)

mask_ac <- paper_mask(buffer, ac_spacing)
ac_xy <- as.matrix(mask_ac)[, 1:2]; storage.mode(ac_xy) <- "double"
L <- nrow(ac_xy)
A <- L * ac_spacing^2
N_true <- round(D_true * A)
cat(sprintf("AC mesh: L = %d (A = %.0f km^2); N = %d; alpha in {%s}; d in {%s}\n",
            L, A, N_true, paste(alpha_values, collapse = ", "), paste(d_values, collapse = ", ")))


# ==============================================================================
# CONTINUOUS-SPACE SIMULATOR (all animals at once)
# ==============================================================================
d2_cams <- function(X) {                            # n x K squared distances to cameras
  dx <- outer(X[, 1], traps_xy[, 1], "-"); dy <- outer(X[, 2], traps_xy[, 2], "-")
  dx * dx + dy * dy
}
in_M <- function(X) apply(d2_cams(X), 1, min) < buffer^2
bbox <- apply(traps_xy, 2, range) + c(-buffer, buffer)

start_positions <- function(mu, alpha) {             # stationary start, truncated to M
  n <- nrow(mu); X <- matrix(NA_real_, n, 2); todo <- seq_len(n)
  while (length(todo)) {
    if (alpha == 0) {
      prop <- cbind(runif(length(todo), bbox[1, 1], bbox[2, 1]),
                    runif(length(todo), bbox[1, 2], bbox[2, 2]))
    } else {
      prop <- mu[todo, , drop = FALSE] +
        matrix(rnorm(2 * length(todo), 0, sqrt(sigma2_true / (2 * alpha))), ncol = 2)
    }
    ok <- in_M(prop)
    X[todo[ok], ] <- prop[ok, ]
    todo <- todo[!ok]
  }
  X
}

sim_population_cont <- function(alpha) {
  mu <- if (alpha > 0) ac_xy[sample(L, N_true, replace = TRUE), , drop = FALSE]
        else matrix(0, N_true, 2)
  X <- start_positions(mu, alpha)
  if (alpha > 0) {
    a <- exp(-alpha * dt); sd_step <- sqrt(sigma2_true / (2 * alpha) * (1 - a^2))
  } else {
    a <- 1; sd_step <- sqrt(sigma2_true * dt)
  }
  p_det <- 1 - exp(-lambda0_true * dt)
  D2 <- d2_cams(X)
  ids <- integer(0); cams <- integer(0); times <- numeric(0)
  for (k in seq_len(ceiling(Time / dt))) {
    inside <- D2 < b^2
    if (any(inside)) {
      w <- which(inside, arr.ind = TRUE)
      hit <- runif(nrow(w)) < p_det
      if (any(hit)) {
        ids   <- c(ids, w[hit, 1]); cams <- c(cams, w[hit, 2])
        times <- c(times, (k - 1) * dt + runif(sum(hit), 0, dt))
      }
    }
    prop <- mu + (X - mu) * a + matrix(rnorm(2 * N_true, 0, sd_step), N_true, 2)
    D2p  <- d2_cams(prop)
    ok   <- apply(D2p, 1, min) < buffer^2         # reflecting boundary: reject exits
    X[ok, ] <- prop[ok, ]; D2[ok, ] <- D2p[ok, ]
  }
  keep <- times < Time
  if (!any(keep)) return(NULL)
  out <- data.frame(id = ids[keep], y = cams[keep], Time = times[keep])
  out <- out[order(out$id, out$Time), ]
  out$id <- match(out$id, unique(out$id))
  out
}


# ==============================================================================
# FITTING
# ==============================================================================
grids <- list()                                    # one grid per spacing d
get_grid <- function(d) {
  key <- as.character(d)
  if (is.null(grids[[key]])) grids[[key]] <<- paper_grid(buffer, d)
  grids[[key]]
}

# One model at one grid spacing, best of several starting values
fit_move <- function(model, dat, d) {
  f <- tryCatch(suppressWarnings(
    fit_movescr(dat, model, get_grid(d), radius = b, ac = if (model == "OU") mask_ac else NULL,
                start = if (model == "OU") starts_OU else starts_RW,
                lower = bounds[[model]]$lower, upper = bounds[[model]]$upper,
                init = "stationary", area = A, n_threads = n_threads)), error = function(e) NULL)
  if (is.null(f)) return(NULL)
  row <- as.data.frame(f)
  row$model <- model
  row$minutes <- sum(f$starts$minutes)
  row$nll_spread <- diff(range(f$starts$nll))
  row
}

keep_cols <- c("model", "N", "SE_N", "sigma2", "SE_sigma2", "alpha", "SE_alpha",
               "lambda0", "SE_lambda0", "nll", "converged", "minutes", "nll_spread")

one_replicate <- function(alpha, sc, j, fits) {
  set.seed(20000 * sc + j)
  data <- sim_population_cont(alpha)
  if (is.null(data)) return(NULL)
  dat <- movescr_data(data, traps, Time, trap = "y", time = "Time")
  info <- data.frame(alpha_true = alpha, sim = j, N_true = N_true, sigma2_true = sigma2_true,
                     lambda0_true = lambda0_true, n_obs = dat$n, n_det = sum(dat$n_det))
  rows <- list()
  for (k in seq_len(nrow(fits))) {
    d <- fits$d[k]; m <- fits$model[k]
    f <- fit_move(m, dat, d)
    if (is.null(f)) { cat(sprintf("  d = %.2f %s fit failed\n", d, m)); next }
    if (is.null(f$alpha)) { f$alpha <- NA; f$SE_alpha <- NA }
    rows[[length(rows) + 1]] <- cbind(info, d = d, f[, keep_cols])
    cat(sprintf("  alpha = %.2f sim %2d (n = %2d, det = %3d): d = %.2f %s N = %5.1f, sigma2 = %.3f, alpha = %s (%.1f min)\n",
                alpha, j, info$n_obs, info$n_det, d, m, f$N, f$sigma2,
                if (is.na(f$alpha)) "-" else sprintf("%.3f", f$alpha), f$minutes))
  }
  do.call(rbind, rows)
}


# ==============================================================================
# RUN
# ==============================================================================
if (mode %in% c("pilot", "run")) {
  n_run <- if (mode == "pilot") 1 else n_sim
  done <- if (mode == "run" && file.exists(out_file)) read.csv(out_file) else NULL
  for (ds in d_passes) for (j in seq_len(n_run)) for (sc in seq_along(alpha_values)) {
    todo <- planned(alpha_values[sc], ds)           # resume: skip fits already saved
    if (!is.null(done)) {
      dj <- done[done$alpha_true == alpha_values[sc] & done$sim == j, ]
      todo <- todo[!paste(todo$d, todo$model) %in% paste(dj$d, dj$model), , drop = FALSE]
    }
    if (!nrow(todo)) next
    r <- tryCatch(one_replicate(alpha_values[sc], sc, j, todo),   # same seed -> same data set
                  error = function(e) { cat("  replicate failed:", conditionMessage(e), "\n"); NULL })
    if (is.null(r)) next
    done <- rbind(done, r)
    write.csv(done, out_file, row.names = FALSE)
  }
  if (mode == "pilot") {
    tm <- aggregate(minutes ~ alpha_true + model + d, done, sum)
    print(tm, digits = 3, row.names = FALSE)
    cat(sprintf("Estimated full run (%d per alpha): %.1f hours\n", n_sim, n_sim * sum(tm$minutes) / 60))
  }
  if (mode == "run") mode <- "summary"
}

if (mode == "summary") {
  res <- read.csv(out_file)
  f0 <- pmax(res$N - res$n_obs, 1e-8)                # Chao (1987) log-normal CI
  C  <- exp(1.96 * sqrt(log(1 + res$SE_N^2 / f0^2)))
  res$cover_N <- res$n_obs + f0 / C <= res$N_true & res$N_true <= res$n_obs + f0 * C
  grp <- split(res, list(res$alpha_true, res$model, res$d), drop = TRUE)
  tab <- do.call(rbind, lapply(grp, function(g) data.frame(
    alpha_true = g$alpha_true[1], model = g$model[1], d = g$d[1], n_fits = nrow(g),
    mean_N = mean(g$N), pct_bias_N = 100 * (mean(g$N) - g$N_true[1]) / g$N_true[1],
    mcse_pct = 100 * sd(g$N) / sqrt(nrow(g)) / g$N_true[1],
    RMSE_N = sqrt(mean((g$N - g$N_true)^2)), mean_SE_N = mean(g$SE_N, na.rm = TRUE),
    sd_N = sd(g$N), cover_N = mean(g$cover_N, na.rm = TRUE),
    mean_sigma2 = mean(g$sigma2), median_alpha = median(g$alpha),
    mean_lambda0 = mean(g$lambda0), mean_minutes = mean(g$minutes))))
  tab <- tab[order(tab$alpha_true, tab$model, -tab$d), ]
  print(tab, digits = 3, row.names = FALSE)
  write.csv(tab, file.path(out_dir, "summary.csv"), row.names = FALSE)
}
