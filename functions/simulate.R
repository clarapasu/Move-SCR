#' Transition rates of the Move-SCR movement models
#'
#' Rates of moving from each cell of the grid to each of its neighbours, for
#' the discretised Ornstein-Uhlenbeck process of OUMove-SCR with activity
#' centre `ac`:
#' \deqn{q_{rs} = \frac{\sigma^2}{2d^2} - \frac{\alpha\,(x_r - \mu) \cdot (x_s - x_r)}{2d^2},}
#' where \eqn{x_r} is the centre of cell \eqn{r}, \eqn{\mu} the activity centre
#' and \eqn{d} the grid spacing. Negative rates are set to \eqn{10^{-10}}.
#' With \eqn{\alpha = 0} (the default) this gives the random walk of
#' RWMove-SCR, with rate \eqn{\sigma^2 / (2d^2)} to each neighbour.
#'
#' @param grid A grid from [make_grid()].
#' @param sigma2 Diffusion parameter \eqn{\sigma^2}.
#' @param alpha Strength of attraction \eqn{\alpha \ge 0}.
#' @param ac Activity centre (x, y); not used when `alpha = 0`.
#' @return A vector of rates, one for each row of `grid$edges` (from cell
#'   `grid$edges$from` to cell `grid$edges$to`).
#' @examples
#' grid <- make_grid(martens$traps, spacing = 0.5, buffer = 3)
#' q <- movement_rates(grid, sigma2 = 0.265, alpha = 0.25, ac = colMeans(martens$traps))
#' head(cbind(grid$edges, rate = q))
movement_rates <- function(grid, sigma2, alpha = 0, ac = c(0, 0)) {
  if (!inherits(grid, "movescr_grid")) stop("`grid` must be made with make_grid()")
  xy <- grid$cells
  h <- grid$spacing
  from <- grid$edges$from
  to <- grid$edges$to
  dispx <- xy[from, 1] - ac[1]
  dispy <- xy[from, 2] - ac[2]
  jx <- xy[to, 1] - xy[from, 1]
  jy <- xy[to, 2] - xy[from, 2]
  q <- sigma2 / (2 * h^2) - alpha * (dispx * jx + dispy * jy) / (2 * h^2)
  q[q < 0] <- 1e-10
  q
}

#' Stationary distribution of the movement process
#'
#' Computes the stationary distribution of the movement process on the grid
#' by detailed balance (the process is reversible), in \eqn{O(S)} operations.
#'
#' @param grid A grid from [make_grid()].
#' @param rates Transition rates from [movement_rates()].
#' @return A vector of probabilities, one per cell.
#' @examples
#' grid <- make_grid(martens$traps, spacing = 0.5, buffer = 3)
#' q <- movement_rates(grid, sigma2 = 0.265, alpha = 0.25, ac = colMeans(martens$traps))
#' pi <- stationary_distribution(grid, q)
#' grid$cells[which.max(pi), ]
stationary_distribution <- function(grid, rates) {
  S <- grid$S
  row_ptr <- grid$row_ptr
  edge_to <- grid$edges$to
  edge_rev <- match(paste(grid$edges$to, grid$edges$from), paste(grid$edges$from, grid$edges$to))
  lp <- rep(NA_real_, S)
  lp[1] <- 0
  queue <- 1L
  head <- 1L
  while (head <= length(queue)) {                    # breadth-first search
    j <- queue[head]
    head <- head + 1L
    e <- (row_ptr[j] + 1L):row_ptr[j + 1L]
    k <- edge_to[e]
    new <- is.na(lp[k])
    lp[k[new]] <- lp[j] + log(rates[e[new]]) - log(rates[edge_rev[e[new]]])
    queue <- c(queue, k[new])
  }
  if (anyNA(lp)) stop("the grid is not connected")
  p <- exp(lp - max(lp))
  p / sum(p)
}

#' Simulate detection data from Move-SCR
#'
#' Simulates the movement and detections of `N` individuals over a survey of
#' length `survey_length`, exactly from the Move-SCR model on `grid` (by the
#' Gillespie algorithm).
#'
#' With `alpha = 0`, individuals move as a random walk (RWMove-SCR) and start
#' from a cell chosen uniformly over the grid (the stationary distribution).
#' With `alpha > 0`, each individual has an activity centre drawn uniformly
#' from the points of `ac`, moves as in OUMove-SCR, and starts from the
#' stationary distribution of its movement process.
#'
#' @param grid A grid from [make_grid()].
#' @param traps Camera locations (data frame or matrix with the x and y
#'   coordinates in its first two columns).
#' @param survey_length Length \eqn{T} of the survey.
#' @param N Number of individuals.
#' @param sigma2 Diffusion parameter \eqn{\sigma^2}.
#' @param lambda0 Detection rate \eqn{\lambda_0} within a detection disc.
#' @param radius Radius \eqn{b} of the detection discs.
#' @param alpha Strength of attraction to the activity centre.
#' @param ac For `alpha > 0`, the possible activity centres: a grid from
#'   [make_grid()], a mask from [secr::make.mask()], or a two-column matrix of
#'   points.
#'
#' @return A list with
#'   \item{data}{the detections as a [movescr_data()] object (`NULL` if no
#'     individual was detected), with detected individuals numbered from 1;}
#'   \item{detections}{data frame of the detections, with the original numbers
#'     of the individuals (`id`), `trap` and `time`;}
#'   \item{activity_centres}{matrix of the activity centres of the `N`
#'     individuals (`NULL` for `alpha = 0`).}
#' @examples
#' grid <- make_grid(martens$traps, spacing = 0.5, buffer = 3)
#' ac <- make_grid(martens$traps, spacing = 1, buffer = 3)
#' set.seed(1)
#' sim <- simulate_movescr(grid, martens$traps, survey_length = 11, N = 22,
#'                         sigma2 = 0.265, lambda0 = 4.73, radius = 0.3,
#'                         alpha = 0.25, ac = ac)
#' sim$data
simulate_movescr <- function(grid, traps, survey_length, N, sigma2, lambda0, radius,
                             alpha = 0, ac = NULL) {
  if (!inherits(grid, "movescr_grid")) stop("`grid` must be made with make_grid()")
  traps <- .as_xy(traps, "traps")
  if (alpha < 0) stop("`alpha` must be non-negative")
  if (alpha > 0) {
    if (is.null(ac)) stop("give the possible activity centres `ac` when alpha > 0")
    ac_xy <- if (inherits(ac, c("movescr_grid", "mask"))) .as_mesh(ac)$xy else .as_xy(ac, "ac")
    L <- nrow(ac_xy)
  }
  S <- grid$S
  row_ptr <- grid$row_ptr
  edge_to <- grid$edges$to
  wts <- disc_weights(grid, traps, radius)

  # Cameras covering each cell, with their weights
  cell_cams <- vector("list", S)
  cell_w <- vector("list", S)
  for (k in seq_len(nrow(traps))) {
    for (e in (wts$w_ptr[k] + 1L):wts$w_ptr[k + 1L]) {
      s <- wts$w_cell[e] + 1L
      cell_cams[[s]] <- c(cell_cams[[s]], k)
      cell_w[[s]] <- c(cell_w[[s]], wts$w_val[e])
    }
  }
  lam_tot <- lambda0 * wts$W_sum                      # total detection rate in each cell

  # One individual: alternate exponential waiting times, moves and detections
  sim_one <- function(q, s0) {
    out_rate <- vapply(seq_len(S), function(j) sum(q[(row_ptr[j] + 1L):row_ptr[j + 1L]]), numeric(1))
    t <- 0
    s <- s0
    det_t <- numeric(0)
    det_k <- integer(0)
    repeat {
      tot <- out_rate[s] + lam_tot[s]
      t <- t + rexp(1, tot)
      if (t >= survey_length) break
      if (runif(1) < lam_tot[s] / tot) {                # detection
        cams <- cell_cams[[s]]
        det_t <- c(det_t, t)
        det_k <- c(det_k, if (length(cams) == 1) cams else sample(cams, 1, prob = cell_w[[s]]))
      } else {                                         # move to a neighbouring cell
        e <- (row_ptr[s] + 1L):row_ptr[s + 1L]
        s <- if (length(e) == 1) edge_to[e] else sample(edge_to[e], 1, prob = q[e])
      }
    }
    data.frame(time = det_t, trap = det_k)
  }

  rows <- list()
  acs <- if (alpha > 0) matrix(NA_real_, N, 2, dimnames = list(NULL, c("x", "y"))) else NULL
  q_rw <- if (alpha == 0) movement_rates(grid, sigma2, 0, c(0, 0)) else NULL
  for (i in seq_len(N)) {
    if (alpha == 0) {
      q <- q_rw
      s0 <- sample(S, 1)
    } else {
      mu <- ac_xy[sample(L, 1), ]
      acs[i, ] <- mu
      q <- movement_rates(grid, sigma2, alpha, mu)
      s0 <- sample(S, 1, prob = stationary_distribution(grid, q))
    }
    d <- sim_one(q, s0)
    if (nrow(d) > 0) rows[[length(rows) + 1]] <- cbind(id = i, d)
  }
  if (!length(rows)) return(list(data = NULL, detections = NULL, activity_centres = acs))
  det <- do.call(rbind, rows)[, c("id", "trap", "time")]
  obs <- det
  obs$id <- match(obs$id, unique(obs$id))
  list(data = movescr_data(obs, traps, survey_length), detections = det, activity_centres = acs)
}
