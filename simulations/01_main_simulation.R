# ==============================================================================
# MAIN SIMULATION STUDY (Section 4, Appendices A.1 and A.2)
# RWMove-SCR vs OUMove-SCR vs CT-SCR
# ==============================================================================
# Data are simulated from OUMove-SCR for several values of alpha (alpha = 0 is
# RWMove-SCR), and every data set is fitted with RWMove-SCR, OUMove-SCR and CT-SCR.
#
# Data are simulated exactly from the fitted grid model (same grid, rates and
# detection weights), with movement and detections simulated by the Gillespie
# algorithm. True activity centres are drawn uniformly from the activity-centre
# mesh, so that differences between the models reflect the movement model only.
# Discretisation error is studied separately in 02_discretisation.R (Appendix B).
# Camera layout: the 30 marten cameras.
#
# Two scenarios:
#   N22   Section 4 and Appendices A.1-A.2: N = 22 (the marten density over the
#         3 km region), alpha in {0, 0.25, 0.5}, 100 data sets each.
#         About 5 hours on 8 threads.
#   N150  additional check (not reported in the paper): N = 150, alpha = 0.25,
#         30 data sets, to check that the bias of OUMove-SCR at N = 22 is a
#         small-sample effect. About 3 hours.
#
# Modes:
#   check    simulate 50 data sets per alpha without fitting: numbers of
#            individuals and detections, to compare with the marten data
#   pilot    one data set per alpha, all fits, timed
#   run      the full study; saves after every data set and resumes where it stopped
#   summary  tables from the saved results
#
# Run from the top folder of the repository, for example
#   caffeinate -i Rscript simulations/01_main_simulation.R N22 run \
#     > results/simulations/main_N22/sim_run_log.txt 2>&1
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
scenario <- if (length(args) >= 1) args[1] else "N22"
mode <- if (length(args) >= 2) args[2] else "check"
stopifnot(scenario %in% c("N22", "N150"), mode %in% c("check", "pilot", "run", "summary"))

source("setup.R")

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------
Time   <- 11                       # days
h      <- 0.5                      # grid spacing d, for simulation and fitting (km)
b      <- 0.3                      # detection disc radius (km)
buffer <- 3                        # M = R = points within `buffer` km of the cameras
ac_spacing <- 1                    # activity-centre mesh spacing (km); true ACs drawn from it

# Marten RWMove-SCR fit (Table 2): sigma2 = 0.265, lambda0 = 4.73, D = 0.162
sigma2_true  <- 0.265              # km^2 / day
lambda0_true <- 4.73               # per day, inside a detection disc
D_true       <- 0.162              # individuals per km^2

if (scenario == "N22") {
  n_sim <- 100                     # data sets per alpha
  alpha_values <- c(0, 0.25, 0.5)  # 1/day; home-range SD sqrt(sigma2 / (2 alpha)) =
                                   # Inf, 0.73, 0.51 km; time scale 1/alpha = Inf, 4, 2 days
  out_dir <- file.path(results_dir, "simulations", "main_N22")
} else {
  n_sim <- 30
  alpha_values <- 0.25             # is the bias of OUMove-SCR at N = 22 a small-sample effect?
  out_dir <- file.path(results_dir, "simulations", "large_N150")
}
out_file <- file.path(out_dir, "sim_main_disc_results.csv")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

starts_OU <- list(c(sigma2 = 0.3, alpha = 1e-3, lambda0 = 5),   # close to the boundary alpha = 0
                  c(sigma2 = 0.3, alpha = 0.2,  lambda0 = 5))   # interior
starts_RW <- list(c(sigma2 = 0.3, lambda0 = 5), c(sigma2 = 1, lambda0 = 2))
starts_CT <- list(c(h0 = 1, sigma2 = 1), c(h0 = 0.3, sigma2 = 0.3))
# Bounds for the optimiser: without them, the line search once tried alpha ~ 1e9,
# where one likelihood evaluation takes hours (the cost grows with the rates).
bounds <- list(RW = list(lower = c(sigma2 = 1e-3, lambda0 = 1e-2),
                         upper = c(sigma2 = 10,   lambda0 = 200)),
               OU = list(lower = c(sigma2 = 1e-3, alpha = 1e-8, lambda0 = 1e-2),
                         upper = c(sigma2 = 10,   alpha = 10,   lambda0 = 200)))

# ------------------------------------------------------------------------------
# Grid and activity-centre mesh
# ------------------------------------------------------------------------------
grid <- paper_grid(buffer, h)
ac <- paper_mask(buffer, ac_spacing)
A <- nrow(ac) * ac_spacing^2                       # area of R represented by the mesh
N_true <- if (scenario == "N22") round(D_true * A) else 150

cat(sprintf("Grid: S = %d cells (d = %.2f km, %.1f km^2); AC mesh: L = %d (%.2f km, A = %.1f km^2)\n",
            grid$S, h, grid$area, nrow(ac), ac_spacing, A))
cat(sprintf("Truth: N = %d (D = %.3f), sigma2 = %.3f, lambda0 = %.2f, b = %.2f, alpha in {%s}\n",
            N_true, N_true / A, sigma2_true, lambda0_true, b, paste(alpha_values, collapse = ", ")))

simulate_data <- function(alpha)
  simulate_movescr(grid, traps, Time, N_true, sigma2_true, lambda0_true, b, alpha, ac)$data

# ------------------------------------------------------------------------------
# Fitting
# ------------------------------------------------------------------------------
keep_cols <- c("model", "N", "SE_N", "density", "SE_density", "sigma2", "SE_sigma2",
               "alpha", "SE_alpha", "lambda0", "SE_lambda0", "h0", "SE_h0",
               "nll", "AIC", "converged", "minutes", "n_starts_ok", "nll_spread")

# One model, best of several starting values; NULL if every start fails
fit_one_model <- function(model, dat) {
  f <- tryCatch(suppressWarnings(
    if (model == "CT") {
      fit_ctscr(dat, ac, start = starts_CT, area = A)
    } else {
      fit_movescr(dat, model, grid, radius = b, ac = if (model == "OU") ac else NULL,
                  start = if (model == "OU") starts_OU else starts_RW,
                  lower = bounds[[model]]$lower, upper = bounds[[model]]$upper,
                  init = "stationary", area = A, n_threads = n_threads)
    }), error = function(e) NULL)
  if (is.null(f)) return(NULL)
  row <- as.data.frame(f)
  row$model <- model
  row$n_starts_ok <- nrow(f$starts)
  if (model == "CT") {
    row$nll_spread <- NA
  } else {
    row$minutes <- sum(f$starts$minutes)           # total over starting values
    row$nll_spread <- diff(range(f$starts$nll))    # > 0: local optima
  }
  row[, keep_cols]
}

one_replicate <- function(alpha, sc, j) {
  set.seed(10000 * sc + j)
  dat <- simulate_data(alpha)
  if (is.null(dat)) return(NULL)
  info <- data.frame(alpha_true = alpha, sim = j, N_true = N_true, sigma2_true = sigma2_true,
                     lambda0_true = lambda0_true, n_obs = dat$n, n_det = sum(dat$n_det))
  rows <- Filter(Negate(is.null), lapply(c("RW", "OU", "CT"), fit_one_model, dat = dat))
  out <- do.call(rbind, lapply(rows, function(r) cbind(info, r)))
  cat(sprintf("  alpha = %.2f sim %3d: n = %2d, det = %3d | %s\n", alpha, j, info$n_obs, info$n_det,
              paste(sprintf("%s N = %5.1f (%.1f min)", out$model, out$N, out$minutes), collapse = "; ")))
  out
}

# ------------------------------------------------------------------------------
# Summary
# ------------------------------------------------------------------------------
lognormal_ci <- function(N, SE, n) {                 # Chao (1987); lower limit n
  f0 <- pmax(N - n, 1e-8)
  C <- exp(1.96 * sqrt(log(1 + SE^2 / f0^2)))
  cbind(lower = n + f0 / C, upper = n + f0 * C)
}
log_cover <- function(est, se, truth) {               # Wald interval on the log scale
  ok <- est > 0 & is.finite(se)
  out <- rep(NA, length(est))
  out[ok] <- abs(log(est[ok]) - log(truth[ok])) <= 1.96 * se[ok] / est[ok]
  out
}

summarise_sim <- function(res) {
  ci <- lognormal_ci(res$N, res$SE_N, res$n_obs)
  res$cover_N <- ci[, 1] <= res$N_true & res$N_true <= ci[, 2]
  res$cover_sigma2 <- ifelse(res$model == "CT", NA, log_cover(res$sigma2, res$SE_sigma2, res$sigma2_true))
  res$cover_lambda0 <- ifelse(res$model == "CT", NA, log_cover(res$lambda0, res$SE_lambda0, res$lambda0_true))
  grp <- split(res, list(res$alpha_true, res$model), drop = TRUE)
  tab <- do.call(rbind, lapply(grp, function(g) data.frame(
    alpha_true = g$alpha_true[1], model = g$model[1], n_fits = nrow(g),
    mean_N = mean(g$N), mean_SE_N = mean(g$SE_N, na.rm = TRUE), sd_N = sd(g$N),
    pct_bias_N = 100 * mean(g$N - g$N_true) / g$N_true[1],
    RMSE_N = sqrt(mean((g$N - g$N_true)^2)), cover_N = mean(g$cover_N, na.rm = TRUE),
    no_SE = sum(!is.finite(g$SE_N)),
    mean_sigma2 = mean(g$sigma2), cover_sigma2 = mean(g$cover_sigma2, na.rm = TRUE),
    mean_lambda0 = mean(g$lambda0), cover_lambda0 = mean(g$cover_lambda0, na.rm = TRUE),
    median_alpha = median(g$alpha), boundary_alpha = mean(g$alpha < 1e-4),
    mean_minutes = mean(g$minutes), local_optima = mean(g$nll_spread > 1e-3))))
  tab <- tab[order(tab$alpha_true, match(tab$model, c("OU", "RW", "CT"))), ]

  # RWMove-SCR vs OUMove-SCR on the same data sets: model choice and agreement
  w <- merge(res[res$model == "RW", c("alpha_true", "sim", "N", "nll", "AIC")],
             res[res$model == "OU", c("alpha_true", "sim", "N", "nll", "AIC")],
             by = c("alpha_true", "sim"), suffixes = c("_RW", "_OU"))
  w$LR <- pmax(2 * (w$nll_RW - w$nll_OU), 0)
  w$p_LRT <- 0.5 * pchisq(w$LR, 1, lower.tail = FALSE)  # boundary: 0.5 chi2_0 + 0.5 chi2_1
  cmp <- do.call(rbind, lapply(split(w, w$alpha_true), function(g) data.frame(
    alpha_true = g$alpha_true[1], n = nrow(g),
    AIC_picks_OU = mean(g$AIC_OU < g$AIC_RW), LRT_reject_5pct = mean(g$p_LRT < 0.05),
    median_abs_pct_diff_N = median(100 * abs(g$N_OU - g$N_RW) / g$N_RW),
    OU_nll_above_RW = mean(g$nll_OU > g$nll_RW + 1e-3))))   # should be 0: OU nests RW
  list(table = tab, rw_vs_ou = cmp)
}

# ------------------------------------------------------------------------------
# Run
# ------------------------------------------------------------------------------
if (mode == "check") {
  cat("\nMarten data: n = 9 individuals, 74 detections\n")
  for (sc in seq_along(alpha_values)) {
    st <- t(vapply(1:50, function(j) {
      set.seed(10000 * sc + j)
      d <- simulate_data(alpha_values[sc])
      if (is.null(d)) c(0, 0, 0) else
        c(d$n, sum(d$n_det), mean(tapply(d$detections$trap, d$detections$id, function(k) length(unique(k)))))
    }, numeric(3)))
    cat(sprintf("alpha = %.2f: n = %.1f (range %d-%d), detections = %.1f (range %d-%d), cameras per individual = %.2f\n",
                alpha_values[sc], mean(st[, 1]), min(st[, 1]), max(st[, 1]),
                mean(st[, 2]), min(st[, 2]), max(st[, 2]), mean(st[, 3], na.rm = TRUE)))
  }
}

if (mode == "pilot") {
  res <- do.call(rbind, lapply(seq_along(alpha_values), function(sc) one_replicate(alpha_values[sc], sc, 1)))
  write.csv(res, file.path(out_dir, "sim_main_disc_pilot.csv"), row.names = FALSE)
  print(res[, c("alpha_true", "model", "n_obs", "n_det", "N", "SE_N", "sigma2", "alpha",
                "lambda0", "nll", "minutes", "nll_spread")], digits = 3, row.names = FALSE)
  per_rep <- tapply(res$minutes, res$alpha_true, sum)
  cat(sprintf("\nMinutes per data set: %s\nEstimated full run (%d per alpha): %.1f hours\n",
              paste(sprintf("alpha %.2f: %.1f", as.numeric(names(per_rep)), per_rep), collapse = ", "),
              n_sim, n_sim * sum(per_rep) / 60))
}

if (mode == "run") {
  done <- if (file.exists(out_file)) read.csv(out_file) else NULL
  for (j in seq_len(n_sim)) {                       # data set outer, alpha inner:
    for (sc in seq_along(alpha_values)) {           # balanced results if stopped early
      if (!is.null(done) && any(done$alpha_true == alpha_values[sc] & done$sim == j)) next
      r <- tryCatch(one_replicate(alpha_values[sc], sc, j),
                    error = function(e) { cat("  replicate failed:", conditionMessage(e), "\n"); NULL })
      if (is.null(r)) next
      done <- rbind(done, r)
      write.csv(done, out_file, row.names = FALSE)  # save after every data set
    }
  }
  mode <- "summary"
}

if (mode == "summary") {
  res <- read.csv(out_file)
  s <- summarise_sim(res)
  cat("\n=== Estimation (by true alpha and fitted model) ===\n")
  print(s$table, digits = 3, row.names = FALSE)
  cat("\n=== RWMove-SCR vs OUMove-SCR on the same data sets ===\n")
  print(s$rw_vs_ou, digits = 3, row.names = FALSE)
  write.csv(s$table, file.path(out_dir, "sim_main_disc_summary.csv"), row.names = FALSE)
  write.csv(s$rw_vs_ou, file.path(out_dir, "sim_main_disc_rw_vs_ou.csv"), row.names = FALSE)
}
