# ==============================================================================
# MARTEN CASE STUDY: SENSITIVITY TO THE DISC RADIUS b (Appendix C.4)
# ==============================================================================
# Profile likelihood of RWMove-SCR over b = 0.10, 0.15, ..., 0.70 km, and
# OUMove-SCR at b = 0.25 and 0.40 km (b = 0.30 km is the main analysis, fitted in
# 01_sensitivity_analysis.R). Grid spacing d = 0.4 km, regions M = R = 10 km
# buffer, activity-centre mesh 1 km.
#
# Outputs (results/case_study/sensitivity/):
#   profile_b_RW.csv   best RWMove-SCR fit at each b; deviance = 2 (nll - min nll)
#   disc_radius_OU.csv best OUMove-SCR fit at each b
# Computation time: under a minute for RWMove-SCR; about 5 hours for OUMove-SCR,
# because from one starting value at b = 0.4 km the optimiser moves slowly along
# the flat likelihood near alpha = 0 (about 4 hours).
#
# Run from the top folder of the repository:
#   caffeinate -i Rscript case_study/02_disc_radius.R \
#     > results/case_study/sensitivity/disc_radius_log.txt 2>&1
# ==============================================================================

source("setup.R")

out_dir <- file.path(results_dir, "case_study", "sensitivity")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

d          <- 0.4
buffer     <- 10
b_RW       <- seq(0.1, 0.7, by = 0.05)
b_OU       <- c(0.25, 0.4)
starts_RW  <- list(c(sigma2 = 0.3, lambda0 = 5), c(sigma2 = 1, lambda0 = 2),
                   c(sigma2 = 0.1, lambda0 = 10))
starts_OU  <- list(c(sigma2 = 0.3, alpha = 0.1,  lambda0 = 5),
                   c(sigma2 = 0.3, alpha = 1e-3, lambda0 = 5))

grid <- paper_grid(buffer, d)
ac   <- paper_mask(buffer, 1)

fit_b <- function(model, b, starts) {
  f <- fit_movescr(marten_data, model, grid = grid, radius = b,
                   ac = if (model == "OU") ac else NULL, start = starts,
                   init = if (model == "OU") "stationary" else "uniform", n_threads = n_threads)
  for (i in seq_len(nrow(f$starts))) {
    s <- f$starts[i, ]
    cat(sprintf("%s b = %.2f: nll = %.4f, density = %.4f, alpha = %s, %.1f min\n", model, b, s$nll,
                s$N / f$density[["area"]], if (model == "OU") sprintf("%.3g", s$alpha) else "NA", s$minutes))
  }
  paper_row(f)
}

# RWMove-SCR profile
rw <- do.call(rbind, lapply(b_RW, function(b) fit_b("RW", b, starts_RW)))
rw$deviance <- 2 * (rw$nll - min(rw$nll))
write.csv(rw, file.path(out_dir, "profile_b_RW.csv"), row.names = FALSE)

# OUMove-SCR at two other radii
ou <- NULL
for (b in b_OU) {
  ou <- rbind(ou, fit_b("OU", b, starts_OU))
  write.csv(ou, file.path(out_dir, "disc_radius_OU.csv"), row.names = FALSE)
}
