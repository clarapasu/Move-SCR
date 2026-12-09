# ==============================================================================
# MARTEN CASE STUDY: FINAL FITS OF CT-SCR, OUMove-SCR AND RWMove-SCR (Section 5)
# ==============================================================================
# Settings selected in 01_sensitivity_analysis.R:
#   movement region M = activity-centre region R = 10 km buffer around the cameras,
#   activity-centre mesh spacing 1 km, disc radius b = 0.3 km,
#   grid spacing d read from step2_h_choice.txt (0.4 km).
# Each Move-SCR model is fitted from several starting values and the fit with the
# largest likelihood is kept; all starting values are saved for checking.
# Densities of OUMove-SCR and CT-SCR are over R; RWMove-SCR has no activity
# centres, and its density is over M.
#
# Outputs (results/case_study/):
#   disc_final_models.csv            Table 2 of the paper
#   disc_final_models_all_starts.csv fits from every starting value
#   disc_final_models_checks.txt     OUMove-SCR nests RWMove-SCR: checks
# Computation time: about 50 minutes on 8 threads (OUMove-SCR).
#
# Run from the top folder of the repository:
#   caffeinate -i Rscript case_study/03_final_models.R \
#     > results/case_study/final_models_log.txt 2>&1
# ==============================================================================

source("setup.R")

out_dir <- file.path(results_dir, "case_study")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------
r            <- 0.3          # disc radius b (km)
state_buffer <- 10           # movement region M (km)
ac_buffer    <- 10           # activity-centre region R = M
ac_spacing   <- 1            # activity-centre mesh spacing (km)
ou_init      <- "stationary"

h_file <- file.path(out_dir, "sensitivity", "step2_h_choice.txt")
h <- if (file.exists(h_file)) {
  as.numeric(sub(".*=", "", grep("^h_final", readLines(h_file), value = TRUE)))
} else {
  0.4                        # value selected in the paper
}

grid <- paper_grid(state_buffer, h)
ac <- paper_mask(ac_buffer, ac_spacing)
reference_area <- nrow(ac) * ac_spacing^2

starts_OU <- list(c(sigma2 = 0.3, alpha = 0.1,  lambda0 = 5),
                  c(sigma2 = 0.3, alpha = 1e-3, lambda0 = 5),   # alpha near 0 (random-walk limit)
                  c(sigma2 = 1,   alpha = 0.5,  lambda0 = 2))
starts_RW <- list(c(sigma2 = 0.3, lambda0 = 5),
                  c(sigma2 = 1,   lambda0 = 2),
                  c(sigma2 = 0.1, lambda0 = 10))
starts_CT <- list(c(h0 = 1, sigma2 = 1), c(h0 = 0.3, sigma2 = 0.3), c(h0 = 3, sigma2 = 1))

cat(sprintf("h = %.2f km; M = R = %.0f km buffer; %d AC points; reference area %.1f km^2\n",
            h, state_buffer, nrow(ac), reference_area))

# ------------------------------------------------------------------------------
# Fits
# ------------------------------------------------------------------------------
fit_ct <- fit_ctscr(marten_data, ac, start = starts_CT)
fit_ou <- fit_movescr(marten_data, "OU", grid, radius = r, ac = ac, start = starts_OU,
                      init = ou_init, n_threads = n_threads)
fit_rw <- fit_movescr(marten_data, "RW", grid, radius = r, start = starts_RW,
                      init = "uniform", n_threads = n_threads)
for (f in list(fit_ou, fit_rw)) for (i in seq_len(nrow(f$starts))) {
  s <- f$starts[i, ]
  cat(sprintf("%s start %d: nll = %.4f, density = %.4f, %.1f min\n", f$model, s$start, s$nll,
              s$N / f$density[["area"]], s$minutes))
}
write.csv(rbind(starts_rows(fit_ou), starts_rows(fit_rw)),
          file.path(out_dir, "disc_final_models_all_starts.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Table 2
# ------------------------------------------------------------------------------
cols <- c("model", "N", "SE_N", "density", "SE_density", "sigma2", "SE_sigma2", "alpha", "SE_alpha",
          "lambda0", "SE_lambda0", "h0", "SE_h0", "nll", "AIC", "converged", "minutes")
results <- rbind(as.data.frame(fit_ct)[, cols], as.data.frame(fit_ou)[, cols], as.data.frame(fit_rw)[, cols])
results$HR_sd <- c(NA, sqrt(results$sigma2[2] / (2 * results$alpha[2])), NA)
results$lambda0_area <- results$lambda0 * pi * r^2
results$delta_AIC <- results$AIC - min(results$AIC)
results$area <- c(reference_area, reference_area, grid$area)
results$h <- h
results$r <- r
results$state_buffer <- state_buffer
results$ac_buffer <- ac_buffer
results$ac_spacing <- ac_spacing
results$OU_init <- c(NA, ou_init, NA)
write.csv(results, file.path(out_dir, "disc_final_models.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Checks: OUMove-SCR nests RWMove-SCR (alpha -> 0), so its nll cannot be larger
# ------------------------------------------------------------------------------
LR <- max(0, 2 * (fit_rw$nll - fit_ou$nll))
checks <- c(
  sprintf("nll OU = %.4f, nll RW = %.4f", fit_ou$nll, fit_rw$nll),
  if (fit_ou$nll > fit_rw$nll + 1e-3)
    "WARNING: OU nll > RW nll although OU nests RW: OU optimum not reached"
  else "OK: OU nll <= RW nll",
  sprintf("LRT of alpha = 0: LR = %.3f, p = %.3f (boundary: 0.5 * chi2_0 + 0.5 * chi2_1)",
          LR, 0.5 * pchisq(LR, 1, lower.tail = FALSE)))
writeLines(checks, file.path(out_dir, "disc_final_models_checks.txt"))

cat("\n=== Final model comparison ===\n")
print(results, digits = 4, row.names = FALSE)
cat("\n", paste(checks, collapse = "\n"), "\n", sep = "")
