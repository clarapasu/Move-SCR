#' Make the grid of cells over which individuals move
#'
#' Move-SCR describes the location of an individual by the grid cell it is in.
#' `make_grid()` builds a regular square grid with spacing `spacing`, and the
#' neighbour structure used by the movement model: an individual can move from
#' a cell to any of its (up to) four neighbouring cells.
#'
#' The grid can be built in two ways:
#' \itemize{
#'   \item from the camera locations, as the centres of the cells within
#'     distance `buffer` of a camera (using [secr::make.mask()] with
#'     `type = "trapbuffer"`);
#'   \item from any regular mask built with the \pkg{secr} package, given in
#'     `mask`. This allows other shapes of region, for example a polygon or a
#'     habitat mask.
#' }
#' The same function is used to build the mesh of activity-centre points used
#' by OUMove-SCR (argument `ac` of [fit_movescr()]), usually with a larger
#' spacing.
#'
#' The movement model needs the grid to be connected. If it is not, only the
#' largest connected set of cells is kept, with a warning.
#'
#' @param traps Camera locations: a data frame or matrix whose first two
#'   columns are the x and y coordinates. Ignored if `mask` is given.
#' @param spacing Grid spacing \eqn{d} (in the units of the coordinates).
#'   Ignored if `mask` is given.
#' @param buffer The grid covers the points within distance `buffer` of a
#'   camera. Ignored if `mask` is given.
#' @param mask Optional mask from [secr::make.mask()]; its points are used as
#'   the cell centres and its spacing as the grid spacing.
#'
#' @return An object of class `"movescr_grid"`: a list with
#'   \item{cells}{S x 2 matrix of cell centres (columns `x`, `y`);}
#'   \item{spacing}{the grid spacing \eqn{d};}
#'   \item{S}{the number of cells;}
#'   \item{area}{the area covered by the cells, \eqn{S d^2};}
#'   \item{edges}{data frame of the pairs of neighbouring cells (`from`, `to`,
#'     1-based), in the order used by [movement_rates()];}
#'   \item{row_ptr, col_idx}{the same neighbour structure in compressed sparse
#'     row form (0-based), as used by the C++ code;}
#'   \item{mask}{the \pkg{secr} mask the grid was built from.}
#'
#' @examples
#' grid <- make_grid(martens$traps, spacing = 0.5, buffer = 3)
#' grid
#' plot(grid, martens$traps)
make_grid <- function(traps = NULL, spacing = NULL, buffer = NULL, mask = NULL) {
  if (is.null(mask)) {
    if (is.null(traps) || is.null(spacing) || is.null(buffer))
      stop("give `traps`, `spacing` and `buffer`, or a `mask`")
    tr <- .as_xy(traps, "traps")
    tr <- secr::read.traps(data = data.frame(x = tr[, 1], y = tr[, 2]), detector = "proximity")
    mask <- secr::make.mask(tr, buffer = buffer, spacing = spacing, type = "trapbuffer")
  }
  if (!inherits(mask, "mask")) stop("`mask` must be a mask made with secr::make.mask()")
  spacing <- attr(mask, "spacing")
  xy <- as.matrix(mask)[, 1:2, drop = FALSE]
  storage.mode(xy) <- "double"
  dimnames(xy) <- list(NULL, c("x", "y"))

  nb <- .grid_neighbours(xy, spacing)
  keep <- .largest_component(nrow(xy), nb$from, nb$to)
  if (!all(keep)) {
    warning(sprintf("the grid is not connected: %d of %d cells, not connected to the rest, were removed",
                    sum(!keep), length(keep)), call. = FALSE)
    mask <- subset(mask, keep)
    xy <- xy[keep, , drop = FALSE]
    nb <- .grid_neighbours(xy, spacing)
  }
  S <- nrow(xy)
  structure(list(cells = xy, spacing = spacing, S = S, area = S * spacing^2,
                 edges = data.frame(from = nb$from, to = nb$to),
                 row_ptr = as.integer(c(0L, cumsum(tabulate(nb$from, nbins = S)))),
                 col_idx = as.integer(nb$to - 1L),
                 mask = mask),
            class = "movescr_grid")
}

# Pairs of neighbouring cells (left, right, down, up) on a regular grid, sorted
# by origin cell and then by destination cell.
.grid_neighbours <- function(xy, spacing) {
  fx <- (xy[, 1] - min(xy[, 1])) / spacing
  fy <- (xy[, 2] - min(xy[, 2])) / spacing
  ix <- round(fx)
  iy <- round(fy)
  if (any(abs(fx - ix) > 1e-6) || any(abs(fy - iy) > 1e-6))
    stop("the cells are not on a regular grid with this spacing")
  ny <- max(iy) + 3                     # keys of out-of-grid neighbours never match
  key <- ix * ny + iy
  if (anyDuplicated(key)) stop("duplicated cells in the grid")
  from <- to <- integer(0)
  for (off in list(c(-1, 0), c(1, 0), c(0, -1), c(0, 1))) {
    nbr <- match(key + off[1] * ny + off[2], key)
    ok <- !is.na(nbr)
    from <- c(from, which(ok))
    to <- c(to, nbr[ok])
  }
  o <- order(from, to)
  list(from = from[o], to = to[o])
}

# Logical vector: cells in the largest connected component
.largest_component <- function(S, from, to) {
  comp <- integer(S)
  adj <- split(to, factor(from, levels = seq_len(S)))
  n_comp <- 0L
  for (s in seq_len(S)) {
    if (comp[s] > 0L) next
    n_comp <- n_comp + 1L
    queue <- s
    comp[s] <- n_comp
    head <- 1L
    while (head <= length(queue)) {
      nbr <- adj[[queue[head]]]
      new <- nbr[comp[nbr] == 0L]
      comp[new] <- n_comp
      queue <- c(queue, new)
      head <- head + 1L
    }
  }
  comp == which.max(tabulate(comp))
}

print.movescr_grid <- function(x, ...) {
  cat(sprintf("Move-SCR grid: %d cells of spacing %g (area %g)\n", x$S, x$spacing, x$area))
  cat(sprintf("  x range: %g to %g; y range: %g to %g\n",
              min(x$cells[, 1]), max(x$cells[, 1]), min(x$cells[, 2]), max(x$cells[, 2])))
  invisible(x)
}

#' Plot a Move-SCR grid
#'
#' Plots the cell centres, and optionally the cameras.
#'
#' @param x A grid from [make_grid()].
#' @param traps Optional camera locations (data frame or matrix with the x and
#'   y coordinates in its first two columns).
#' @param ... Further arguments passed to [graphics::plot()].
#' @return `x`, invisibly.
plot.movescr_grid <- function(x, traps = NULL, ...) {
  graphics::plot(x$cells, pch = 16, cex = 0.3, col = "grey70", asp = 1,
                 xlab = "x", ylab = "y", ...)
  if (!is.null(traps)) {
    tr <- .as_xy(traps, "traps")
    graphics::points(tr, pch = 18, cex = 1.2)
  }
  invisible(x)
}

# Two-column numeric matrix of coordinates from a data frame or matrix
.as_xy <- function(x, what = "coordinates") {
  if (inherits(x, "movescr_grid")) return(x$cells)
  x <- as.matrix(as.data.frame(x)[, 1:2])
  if (!is.numeric(x) || anyNA(x)) stop(sprintf("`%s` must have numeric x and y coordinates in its first two columns", what))
  storage.mode(x) <- "double"
  colnames(x) <- c("x", "y")
  x
}

# Points and area of an activity-centre mesh given as a grid or an secr mask
.as_mesh <- function(ac) {
  if (inherits(ac, "movescr_grid")) return(list(xy = ac$cells, area = ac$area))
  if (inherits(ac, "mask")) {
    xy <- as.matrix(ac)[, 1:2, drop = FALSE]
    storage.mode(xy) <- "double"
    return(list(xy = xy, area = nrow(xy) * attr(ac, "spacing")^2))
  }
  stop("`ac` must be a grid from make_grid() or a mask from secr::make.mask()")
}
