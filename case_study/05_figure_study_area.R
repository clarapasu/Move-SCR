# ==============================================================================
# FIGURE 3: STUDY AREA OF THE AMERICAN MARTEN SURVEY (Section 5)
# ==============================================================================
# Grey dots: centres of the S grid cells over M; black diamonds: cameras.
# Final settings: d = 0.4 km, M = 10 km buffer.
# Writes figures/study_area.eps and a PNG version.
#
# Run from the top folder of the repository:
#   Rscript case_study/05_figure_study_area.R
# ==============================================================================

source("setup.R")
suppressMessages(library(ggplot2))

grid <- paper_grid(buffer = 10, spacing = 0.4)
cat("S =", grid$S, "cells; area =", grid$area, "km^2\n")
cells <- as.data.frame(grid$cells)

p <- ggplot() +
  geom_point(data = cells, aes(x = x, y = y), color = "gray75", size = 0.15) +
  geom_point(data = traps, aes(x = x, y = y), shape = 23, size = 1.8, fill = "black", color = "black") +
  labs(x = "Easting (km)", y = "Northing (km)") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), axis.title = element_text(size = 11)) +
  coord_equal()

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(figures_dir, "study_area.eps"), p, width = 6, height = 6, device = "eps")
ggsave(file.path(figures_dir, "study_area.png"), p, width = 6, height = 6, dpi = 200)
