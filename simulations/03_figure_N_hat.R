# ==============================================================================
# FIGURE 2 (Section 4): ESTIMATES OF N
# ==============================================================================
# Boxplots of the estimates of N across simulated data sets, by true alpha and
# fitted model; dashed line: true N. Results of 01_main_simulation.R.
#
# Run from the top folder of the repository:
#   Rscript simulations/03_figure_N_hat.R          # Figure 2 (N = 22)
#   Rscript simulations/03_figure_N_hat.R N150     # additional check, N = 150
# Writes figures/boxplot_N_<scenario>.eps and a PNG version.
# ==============================================================================

source("setup.R")
suppressMessages(library(ggplot2))

scenario <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(scenario)) scenario <- "N22"
folder <- c(N22 = "main_N22", N150 = "large_N150")[[scenario]]
res <- read.csv(file.path(results_dir, "simulations", folder, "sim_main_disc_results.csv"))

res$model <- factor(res$model, levels = c("OU", "RW", "CT"), labels = c("OUMove-SCR", "RWMove-SCR", "CT-SCR"))
N_true <- unique(res$N_true)
counts <- aggregate(N ~ alpha_true, data = res[res$model == "OUMove-SCR", ], FUN = length)
cat("Data sets per alpha:", paste(counts$alpha_true, counts$N, sep = ": ", collapse = ", "), "\n")

# alpha on the x axis, boxes dodged by model, every estimate shown as a point
res$alpha_f <- factor(res$alpha_true)
dodge <- position_dodge(width = 0.75)
p <- ggplot(res, aes(x = alpha_f, y = N, fill = model)) +
  geom_boxplot(position = dodge, width = 0.65, outlier.shape = NA, alpha = 0.8) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75, seed = 1),
             shape = 21, size = 1.3, alpha = 0.5, colour = "grey15", show.legend = FALSE) +
  geom_hline(yintercept = N_true, linetype = "dashed") +
  scale_fill_manual(values = c("grey90", "grey70", "grey45"), name = "Model") +
  scale_y_continuous(breaks = seq(0, 3 * N_true, by = if (N_true > 60) 20 else 10)) +
  labs(x = expression(alpha), y = expression("Estimated " * N)) +
  theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank())

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
name <- paste0("boxplot_N_", scenario)
ggsave(file.path(figures_dir, paste0(name, ".eps")), p, width = 8, height = 4.5, device = cairo_ps)
ggsave(file.path(figures_dir, paste0(name, ".png")), p, width = 8, height = 4.5, dpi = 200)
