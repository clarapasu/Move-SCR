# ==============================================================================
# FIGURE A1 (Appendix A.2): ESTIMATES OF sigma2, lambda0 AND alpha
# ==============================================================================
# Estimates in the main simulation study (01_main_simulation.R, N = 22), by true
# alpha and fitted model; dashed lines: true values.
#
# Run from the top folder of the repository:
#   Rscript simulations/05_figure_param_recovery.R
# Writes figures/param_recovery.eps and a PNG version.
# ==============================================================================

source("setup.R")
suppressMessages(library(ggplot2))

res <- read.csv(file.path(results_dir, "simulations", "main_N22", "sim_main_disc_results.csv"))
res <- res[res$model %in% c("OU", "RW"), ]
res$model <- factor(res$model, levels = c("OU", "RW"), labels = c("OUMove-SCR", "RWMove-SCR"))
res$alpha_f <- factor(res$alpha_true)

long <- rbind(
  data.frame(res[, c("model", "alpha_f", "alpha_true")], par = "sigma^2", est = res$sigma2,
             truth = res$sigma2_true),
  data.frame(res[, c("model", "alpha_f", "alpha_true")], par = "lambda[0]", est = res$lambda0,
             truth = res$lambda0_true),
  data.frame(res[res$model == "OUMove-SCR", c("model", "alpha_f", "alpha_true")], par = "alpha",
             est = res$alpha[res$model == "OUMove-SCR"],
             truth = res$alpha_true[res$model == "OUMove-SCR"]))
long$par <- factor(long$par, levels = c("sigma^2", "lambda[0]", "alpha"))

# true value as a dashed segment over each alpha group (alpha's truth differs by group)
truth <- unique(long[, c("par", "alpha_f", "truth")])
truth$x <- as.numeric(truth$alpha_f)

# x positions set by hand: two models side by side, except in the alpha panel (OU only)
long$x <- as.numeric(long$alpha_f) +
  ifelse(long$par == "alpha", 0, ifelse(long$model == "OUMove-SCR", -0.19, 0.19))
set.seed(1)
long$xj <- long$x + runif(nrow(long), -0.06, 0.06)
p <- ggplot(long, aes(fill = model)) +
  geom_boxplot(aes(x = x, y = est, group = interaction(x, model)), width = 0.33,
               outlier.shape = NA, alpha = 0.8) +
  geom_point(aes(x = xj, y = est), shape = 21, size = 1.1, alpha = 0.5, colour = "grey15",
             show.legend = FALSE) +
  geom_segment(data = truth, aes(x = x - 0.45, xend = x + 0.45, y = truth, yend = truth),
               inherit.aes = FALSE, linetype = "dashed") +
  facet_wrap(~ par, scales = "free_y", labeller = label_parsed) +
  scale_x_continuous(breaks = seq_along(levels(long$alpha_f)), labels = levels(long$alpha_f)) +
  scale_fill_manual(values = c("grey90", "grey70"), name = "Model") +
  labs(x = expression("True " * alpha), y = "Estimate") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(figures_dir, "param_recovery.eps"), p, width = 9, height = 4, device = cairo_ps)
ggsave(file.path(figures_dir, "param_recovery.png"), p, width = 9, height = 4, dpi = 200)
