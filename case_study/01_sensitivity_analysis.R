# ==============================================================================
# MARTEN CASE STUDY: SENSITIVITY TO THE NUMERICAL SETTINGS (Appendix C.1-C.3)
# ==============================================================================
# Fits RWMove-SCR and OUMove-SCR with the large-scale settings fixed first:
#   movement region M = activity-centre region R = 10 km buffer around the cameras,
#   activity-centre mesh spacing 1 km, disc radius b = 0.3 km,
#   stationary initial distribution (for RWMove-SCR, uniform = stationary).
#
# Steps
#   1. Grid refinement, d = 0.5 -> 0.25 km, both models (warm-started coarse -> fine)
#   2. Choice of d: the coarsest spacing whose density is within 5% of the density
#      at every finer spacing, for both models (the finer of the two is used)
#   3. Activity-centre mesh spacing at the chosen d (OUMove-SCR)
#   4. Disc radius b: see 02_disc_radius.R
#   5. Region size at the chosen d: RWMove-SCR with M varied; OUMove-SCR with R = M
# The final fits are in 03_final_models.R, which reads the chosen d from
# step2_h_choice.txt.
#
# Each result file is rewritten after every fit, so an interruption loses at most
# the fit in progress. Computation time: about 9 hours on 8 threads (Apple M5),
# mostly for OUMove-SCR at the finest grids and largest regions.
#
# Run from the top folder of the repository (caffeinate keeps a Mac awake):
#   caffeinate -i Rscript case_study/01_sensitivity_analysis.R \
#     > results/case_study/sensitivity/sensitivity_log.txt 2>&1
# ==============================================================================

source("setup.R")

out_dir <- file.path(results_dir, "case_study", "sensitivity")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------
b0                <- 0.3                          # disc radius (km)
buffer_M          <- 10                           # movement region (km)
ac_spacing0       <- 1                            # activity-centre mesh spacing (km)
h_values          <- c(0.5, 0.4, 0.35, 0.3, 0.25) # grid spacings d, coarse -> fine
ac_spacing_values <- c(1.5, 1, 0.75)
buffer_values_RW  <- c(4, 6, 8, 10, 12, 14)
buffer_values_OU  <- c(6, 8, 10, 12)
tol               <- 0.05                         # convergence tolerance on the density

# OUMove-SCR: a start near alpha = 0 is needed: from alpha = 0.1 the optimiser can
# stop at a local optimum, while the maximum may be the random-walk limit alpha -> 0.
starts_OU <- list(c(sigma2 = 0.3, alpha = 0.1,  lambda0 = 5),
                  c(sigma2 = 0.3, alpha = 1e-3, lambda0 = 5))
starts_RW <- list(c(sigma2 = 0.3, lambda0 = 5),
                  c(sigma2 = 1,   lambda0 = 2),
                  c(sigma2 = 0.1, lambda0 = 10))

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------
grids <- list()                                   # grids are built once per (buffer, d)
get_grid <- function(buffer, h) {
  key <- paste(buffer, h)
  if (is.null(grids[[key]])) grids[[key]] <<- paper_grid(buffer, h)
  grids[[key]]
}
make_ac <- function(spacing, buffer = buffer_M) {
  m <- paper_mask(buffer, spacing)
  list(mask = m, n = nrow(m), area = nrow(m) * spacing^2)
}

# Fit from one or several starting values. Errors return NULL and warnings are
# recorded in the result row, so that one failure does not stop the run.
fit_settings <- function(model, h, starts, ac = NULL, r = b0, buffer = buffer_M, label = NULL) {
  warns <- character(0)
  fit <- tryCatch(
    withCallingHandlers(
      fit_movescr(marten_data, model, grid = get_grid(buffer, h), radius = r,
                  ac = if (model == "OU") ac$mask else NULL, start = starts,
                  init = if (model == "OU") "stationary" else "uniform", n_threads = n_threads),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) {
      msg("  ERROR (%s, h = %.2f): %s", model, h, conditionMessage(e))
      NULL
    })
  if (is.null(fit)) return(NULL)
  if (!is.null(label)) {                            # one line per starting value
    for (i in seq_len(nrow(fit$starts))) {
      s <- fit$starts[i, ]
      msg("  %s %s start %d: nll = %.4f, density = %.4f, %.1f min",
          label, model, s$start, s$nll, s$N / fit$density[["area"]], s$minutes)
    }
  }
  fit$row <- paper_row(fit)
  fit$row$buffer <- buffer
  fit$row$warnings <- paste(warns, collapse = " | ")
  fit$row$start <- fit$starts$start[which.min(fit$starts$nll)]
  fit
}

# Rewrite a results file from a list of rows (columns may differ between rows)
save_rows <- function(rows, file) {
  if (!length(rows)) return(invisible(NULL))
  cols <- unique(unlist(lapply(rows, names)))
  rows <- lapply(rows, function(r) { r[setdiff(cols, names(r))] <- NA; r[cols] })
  write.csv(do.call(rbind, rows), file.path(out_dir, file), row.names = FALSE)
}

# Coarsest d whose density is within tol of the density at every finer d
choose_h <- function(res) {
  res <- res[order(-res$h), ]
  ok <- vapply(seq_len(nrow(res)), function(i)
    i < nrow(res) && all(abs(res$density[(i + 1):nrow(res)] / res$density[i] - 1) < tol),
    logical(1))
  if (any(ok)) return(res$h[which(ok)[1]])
  warning("density not within tolerance at any d: using the finest d")
  min(res$h)
}

t_start <- Sys.time()
ac_main <- make_ac(ac_spacing0)
msg("Activity-centre mesh: %d points, area %.1f km2", ac_main$n, ac_main$area)

# ------------------------------------------------------------------------------
# STEP 1: GRID REFINEMENT (warm start from the previous d, plus fixed starts)
# ------------------------------------------------------------------------------
step1_rows <- list()
step1_fits <- list(RW = list(), OU = list())
for (model in c("RW", "OU")) {
  warm <- if (model == "RW") starts_RW[[1]] else starts_OU[[1]]
  for (h in h_values) {
    msg("STEP 1: %s, h = %.2f", model, h)
    starts <- if (model == "RW") c(list(warm), starts_RW) else c(list(warm), starts_OU[2])
    f <- fit_settings(model, h, starts, ac_main, label = "step1")
    if (is.null(f)) next
    warm <- coef(f)
    step1_fits[[model]][[as.character(h)]] <- f
    row <- f$row
    row$step <- "h_refinement"
    row$n_starts <- length(starts)
    step1_rows[[length(step1_rows) + 1]] <- row
    save_rows(step1_rows, "step1_h_refinement.csv")
  }
}
step1 <- do.call(rbind, lapply(step1_rows, function(r) r[, c("model", "h", "density", "nll")]))

# ------------------------------------------------------------------------------
# STEP 2: CHOICE OF THE GRID SPACING
# ------------------------------------------------------------------------------
h_RW <- choose_h(step1[step1$model == "RW", ])
h_OU <- choose_h(step1[step1$model == "OU", ])
h_final <- min(h_RW, h_OU)
msg("STEP 2: h chosen: RW %.2f, OU %.2f -> h_final = %.2f (tol = %.0f%%)",
    h_RW, h_OU, h_final, 100 * tol)
writeLines(sprintf("h_RW = %.2f\nh_OU = %.2f\nh_final = %.2f\ntol = %.2f", h_RW, h_OU, h_final, tol),
           file.path(out_dir, "step2_h_choice.txt"))

# ------------------------------------------------------------------------------
# STEP 3: ACTIVITY-CENTRE MESH SPACING (OUMove-SCR)
# ------------------------------------------------------------------------------
step3_rows <- list()
ou_h <- step1_fits$OU[[as.character(h_final)]]
for (sp in ac_spacing_values) {
  ac <- make_ac(sp)
  if (sp == ac_spacing0 && !is.null(ou_h)) {
    row <- ou_h$row                                 # already fitted in step 1
  } else {
    msg("STEP 3: OU, AC spacing = %.2f km (%d points), h = %.2f", sp, ac$n, h_final)
    start <- if (!is.null(ou_h)) coef(ou_h) else starts_OU[[1]]
    f <- fit_settings("OU", h_final, start, ac)
    if (is.null(f)) next
    row <- f$row
    msg("  density = %.4f, nll = %.4f, %.1f min", row$density, row$nll, row$minutes)
  }
  row$step <- "ac_spacing"
  row$ac_spacing <- sp
  row$ac_points <- ac$n
  step3_rows[[length(step3_rows) + 1]] <- row
  save_rows(step3_rows, "step3_ac_spacing.csv")
}

# ------------------------------------------------------------------------------
# STEP 5: REGION SIZE
#   RWMove-SCR: movement region M (the density should not depend on it)
#   OUMove-SCR: R = M, both changed together (10 km is reused from step 1)
# Buffers are multiples of d, so that the grid keeps the same alignment with the
# cameras: secr places cells from (camera extent - buffer), so that a buffer that
# is not a multiple of d shifts the grid by a fraction of a cell.
# ------------------------------------------------------------------------------
step5_rows <- list()
for (bu in buffer_values_RW) {
  msg("STEP 5: RW, M buffer = %g km, h = %.2f", bu, h_final)
  f <- fit_settings("RW", h_final, starts_RW, buffer = bu)
  if (is.null(f)) next
  row <- f$row
  row$step <- "region_RW"
  row$ac_buffer <- NA
  msg("  density = %.4f, nll = %.4f", row$density, row$nll)
  step5_rows[[length(step5_rows) + 1]] <- row
  save_rows(step5_rows, "step5_region.csv")
}
ou_10 <- step1_fits$OU[[as.character(h_final)]]
for (bu in buffer_values_OU) {
  if (bu == buffer_M && !is.null(ou_10)) {
    row <- ou_10$row                                # already fitted in step 1
  } else {
    ac <- make_ac(ac_spacing0, buffer = bu)
    msg("STEP 5: OU, R = M buffer = %g km (%d AC points), h = %.2f", bu, ac$n, h_final)
    f <- fit_settings("OU", h_final, starts_OU, ac, buffer = bu)
    if (is.null(f)) next
    for (i in seq_len(nrow(f$starts))) {
      s <- f$starts[i, ]
      msg("  start %d: nll = %.4f, density = %.4f, alpha = %.3g, %.1f min",
          s$start, s$nll, s$N / f$density[["area"]], s$alpha, s$minutes)
    }
    row <- f$row
  }
  row$step <- "region_OU"
  row$ac_buffer <- bu
  step5_rows[[length(step5_rows) + 1]] <- row
  save_rows(step5_rows, "step5_region.csv")
}

cat(sprintf("\nTotal wall time: %.1f h\n", as.numeric(difftime(Sys.time(), t_start, units = "hours"))))
cat(sprintf("Chosen h_final = %.2f -> used by 03_final_models.R\n", h_final))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
