# ==============================================================================
# FIGURE 1 (Section 4): SIMULATED TRAJECTORIES UNDER OUMove-SCR
# ==============================================================================
# Settings of the main simulation study: marten cameras, d = 0.5 km, 3 km
# buffer, sigma2 = 0.265, T = 11 days, alpha in {0, 0.25, 0.5}. Rows: alpha;
# columns: three individuals with the same activity centres in every row. Each
# individual starts in the cell of its activity centre (for alpha = 0 the
# triangle only marks the starting cell). Movement is simulated exactly
# (Gillespie algorithm) with the rates of the fitted model.
#
# Run from the top folder of the repository:
#   Rscript simulations/04_figure_trajectories.R
# Writes figures/trajectories.eps and a PNG version.
# ==============================================================================

source("setup.R")
suppressMessages(library(ggplot2))

Time <- 11
sigma2_true <- 0.265
alpha_values <- c(0, 0.25, 0.5)
grid <- paper_grid(buffer = 3, spacing = 0.5)
state_xy <- grid$cells
traps_xy <- as.matrix(traps[, c("x", "y")])
row_ptr <- grid$row_ptr
edge_to <- grid$edges$to

# Path of one individual: moves only
sim_path <- function(q, s0) {
  out_rate <- vapply(seq_len(grid$S), function(j) sum(q[(row_ptr[j] + 1L):row_ptr[j + 1L]]), numeric(1))
  t <- 0; s <- s0; path <- s0
  repeat {
    t <- t + rexp(1, out_rate[s])
    if (t >= Time) break
    e <- (row_ptr[s] + 1L):row_ptr[s + 1L]
    s <- if (length(e) == 1) edge_to[e] else sample(edge_to[e], 1, prob = q[e])
    path <- c(path, s)
  }
  path
}

# Three activity centres among the cameras: west, centre and east of the array
ctr <- colMeans(traps_xy)
ac_show <- rbind(ctr + c(-2.5, 1), ctr, ctr + c(2.5, -1))
ac_show <- t(apply(ac_show, 1, function(p) state_xy[which.min(colSums((t(state_xy) - p)^2)), ]))

set.seed(7)
paths <- list(); labs <- list()
for (a in alpha_values) for (i in 1:3) {
  mu <- ac_show[i, ]
  s0 <- which.min(colSums((t(state_xy) - mu)^2))
  p  <- sim_path(movement_rates(grid, sigma2_true, a, mu), s0)
  paths[[length(paths) + 1]] <- data.frame(alpha = a, ind = i, step = seq_along(p),
                                           x = state_xy[p, 1], y = state_xy[p, 2])
  labs[[length(labs) + 1]] <- data.frame(alpha = a, ind = i, moves = length(p) - 1)
}
paths <- do.call(rbind, paths); labs <- do.call(rbind, labs)
cat("Moves per individual:\n")
print(reshape(labs, idvar = "alpha", timevar = "ind", direction = "wide"), row.names = FALSE)

facet_lab <- function(df) {
  df$row <- factor(df$alpha, levels = alpha_values, labels = paste0("alpha == ", alpha_values))
  df$col <- factor(df$ind, levels = 1:3, labels = paste("Individual", 1:3))
  df
}
paths <- facet_lab(paths); labs <- facet_lab(labs)
acs <- facet_lab(expand.grid(alpha = alpha_values, ind = 1:3))
acs$x <- ac_show[acs$ind, 1]; acs$y <- ac_show[acs$ind, 2]
grid_df <- data.frame(x = state_xy[, 1], y = state_xy[, 2])
cam_df  <- data.frame(x = traps_xy[, 1], y = traps_xy[, 2])
rx <- range(state_xy[, 1]); ry <- range(state_xy[, 2])

p <- ggplot() +
  geom_point(data = grid_df, aes(x, y), colour = "grey80", size = 0.25) +
  geom_path(data = paths, aes(x, y), colour = "grey25", linewidth = 0.35) +
  geom_point(data = cam_df, aes(x, y), shape = 18, size = 1.8) +
  geom_point(data = acs, aes(x, y), shape = 17, size = 2.2) +
  geom_text(data = labs, aes(x = rx[1], y = ry[2], label = paste(moves, "moves")),
            hjust = 0, vjust = 1, size = 3.2) +
  facet_grid(row ~ col, labeller = labeller(row = label_parsed)) +
  coord_equal() +
  labs(x = "Easting (km)", y = "Northing (km)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), panel.border = element_rect(fill = NA, colour = "grey70"))

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(figures_dir, "trajectories.eps"), p, width = 8, height = 8, device = "eps")
ggsave(file.path(figures_dir, "trajectories.png"), p, width = 8, height = 8, dpi = 200)
