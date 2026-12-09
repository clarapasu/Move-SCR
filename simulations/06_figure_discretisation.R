# ==============================================================================
# FIGURE B1 (Appendix B): ESTIMATES OF N AGAINST THE GRID SPACING
# ==============================================================================
# Data simulated in continuous space (02_discretisation.R), fitted on grids of
# spacing d; dashed line: true N.
#
# Run from the top folder of the repository:
#   Rscript simulations/06_figure_discretisation.R
# Writes figures/discretisation_N.eps and a PNG version.
# ==============================================================================

source("setup.R")
suppressMessages(library(ggplot2))

res <- read.csv(file.path(results_dir, "simulations", "discretisation", "results.csv"))
res <- res[!(res$alpha_true > 0 & res$model == "RW"), ]   # alpha = 0.25 data: OU fits only
N_true <- unique(res$N_true)

res$panel <- factor(paste0(res$alpha_true, "_", res$model),
                    levels = c("0_RW", "0.25_OU"),
                    labels = c("\u03b1 = 0, RWMove-SCR", "\u03b1 = 0.25, OUMove-SCR"))
res$d_f <- factor(res$d, levels = sort(unique(res$d)))
cat("Fits per d and panel:\n"); print(table(res$d, res$panel))

set.seed(1)
p <- ggplot(res, aes(x = d_f, y = N)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, fill = "grey85", alpha = 0.8) +
  geom_jitter(width = 0.12, height = 0, shape = 21, size = 1.1, alpha = 0.5,
              colour = "grey15", fill = "grey60") +
  geom_hline(yintercept = N_true, linetype = "dashed") +
  facet_wrap(~ panel, scales = "free_x") +
  labs(x = "Grid spacing d (km)", y = expression("Estimated " * N)) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "italic"))

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(figures_dir, "discretisation_N.eps"), p, width = 8, height = 4, device = cairo_ps)
ggsave(file.path(figures_dir, "discretisation_N.png"), p, width = 8, height = 4, dpi = 200)
