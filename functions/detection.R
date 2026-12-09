#' Detection weights of the disc detection model
#'
#' In Move-SCR, camera \eqn{k} detects an individual at rate \eqn{\lambda_0}
#' while the individual is within distance \eqn{b} of the camera. On the grid,
#' the detection rate of camera \eqn{k} in cell \eqn{s} is \eqn{\lambda_0
#' w_{sk}}, where \eqn{w_{sk}} is the fraction of cell \eqn{s} covered by the
#' disc of camera \eqn{k}. Detection discs of different cameras may overlap.
#'
#' The fractions are computed numerically, on an `nsub` x `nsub` sub-grid of
#' points in each cell.
#'
#' @param grid A grid from [make_grid()].
#' @param traps Camera locations (data frame or matrix with the x and y
#'   coordinates in its first two columns).
#' @param radius Radius \eqn{b} of the detection disc.
#' @param nsub Number of sub-grid points per side of a cell.
#'
#' @return A list with
#'   \item{w_ptr, w_cell, w_val}{the non-zero weights by camera, in compressed
#'     form as used by the C++ code: camera \eqn{k} covers cells
#'     `w_cell[(w_ptr[k] + 1):w_ptr[k + 1]] + 1` with weights
#'     `w_val[(w_ptr[k] + 1):w_ptr[k + 1]]`;}
#'   \item{W_sum}{for each cell, the sum of its weights over cameras;}
#'   \item{area_check}{for each camera, the area covered by its disc on the grid
#'     divided by \eqn{\pi b^2}. This is close to 1 unless the disc extends
#'     beyond the grid.}
#'
#' @examples
#' grid <- make_grid(martens$traps, spacing = 0.5, buffer = 3)
#' w <- disc_weights(grid, martens$traps, radius = 0.3)
#' range(w$area_check)
disc_weights <- function(grid, traps, radius, nsub = 50) {
  if (!inherits(grid, "movescr_grid")) stop("`grid` must be made with make_grid()")
  if (!is.numeric(radius) || length(radius) != 1 || radius <= 0) stop("`radius` must be a positive number")
  cells <- grid$cells
  h <- grid$spacing
  traps <- .as_xy(traps, "traps")
  u <- ((seq_len(nsub) - 0.5) / nsub - 0.5) * h
  sub <- as.matrix(expand.grid(u, u))                    # offsets within a cell
  K <- nrow(traps)
  w_ptr <- integer(K + 1)
  w_cell <- integer(0)
  w_val <- numeric(0)
  area_check <- numeric(K)
  for (k in seq_len(K)) {
    d0 <- sqrt((cells[, 1] - traps[k, 1])^2 + (cells[, 2] - traps[k, 2])^2)
    cand <- which(d0 <= radius + h / sqrt(2))            # cells that can touch the disc
    frac <- vapply(cand, function(s) {
      dx <- cells[s, 1] + sub[, 1] - traps[k, 1]
      dy <- cells[s, 2] + sub[, 2] - traps[k, 2]
      mean(dx * dx + dy * dy < radius * radius)
    }, numeric(1))
    keep <- frac > 0
    w_cell <- c(w_cell, cand[keep] - 1L)                 # 0-based for C++
    w_val <- c(w_val, frac[keep])
    w_ptr[k + 1] <- length(w_cell)
    area_check[k] <- sum(frac) * h^2 / (pi * radius^2)
  }
  if (any(diff(w_ptr) == 0))
    stop("the detection disc of camera(s) ", paste(which(diff(w_ptr) == 0), collapse = ", "),
         " covers no cell of the grid: is the camera inside the grid?")
  W_sum <- numeric(nrow(cells))
  for (e in seq_along(w_cell)) W_sum[w_cell[e] + 1] <- W_sum[w_cell[e] + 1] + w_val[e]
  list(w_ptr = as.integer(w_ptr), w_cell = as.integer(w_cell), w_val = w_val,
       W_sum = W_sum, area_check = area_check)
}
