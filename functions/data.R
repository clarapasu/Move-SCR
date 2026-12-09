#' Prepare detection data for Move-SCR
#'
#' Checks the detection data and puts them in the form used by
#' [fit_movescr()] and [fit_ctscr()].
#'
#' Each row of `detections` is one detection: the individual, the camera (as a
#' row number of `traps`), and the time of the detection. The survey runs from
#' time 0 to `survey_length`, and all cameras are assumed to be active for the
#' whole survey.
#'
#' @param detections Data frame with one row per detection.
#' @param traps Camera locations: data frame or matrix whose first two columns
#'   are the x and y coordinates. Row \eqn{k} is camera \eqn{k}.
#' @param survey_length Length \eqn{T} of the survey.
#' @param id,trap,time Names of the columns of `detections` holding the
#'   individual, the camera number (1 to the number of cameras) and the
#'   detection time.
#'
#' @return An object of class `"movescr_data"`: a list with
#'   \item{detections}{data frame with columns `id`, `trap`, `time`, sorted by
#'     individual and time;}
#'   \item{traps}{matrix of camera coordinates;}
#'   \item{survey_length}{\eqn{T};}
#'   \item{n}{number of detected individuals;}
#'   \item{n_det, tt, kk}{number of detections of each individual, detection
#'     times and cameras (0-based), as used by the C++ code.}
#'
#' @examples
#' dat <- movescr_data(martens$detections, martens$traps, martens$survey_length)
#' dat
movescr_data <- function(detections, traps, survey_length, id = "id", trap = "trap", time = "time") {
  detections <- as.data.frame(detections)
  miss <- setdiff(c(id, trap, time), names(detections))
  if (length(miss))
    stop("column(s) not found in `detections`: ", paste(miss, collapse = ", "),
         " (use the arguments `id`, `trap` and `time` to give the column names)")
  traps <- .as_xy(traps, "traps")
  if (!is.numeric(survey_length) || length(survey_length) != 1 || survey_length <= 0)
    stop("`survey_length` must be a positive number")
  d <- data.frame(id = detections[[id]], trap = detections[[trap]], time = detections[[time]])
  if (anyNA(d)) stop("`detections` has missing values")
  if (!is.numeric(d$time)) stop("detection times must be numeric")
  if (any(d$time <= 0 | d$time > survey_length))
    stop("detection times must be in (0, survey_length]")
  if (!is.numeric(d$trap) || any(d$trap != round(d$trap)) || any(d$trap < 1 | d$trap > nrow(traps)))
    stop("cameras must be given as row numbers of `traps` (1 to ", nrow(traps), ")")

  d <- d[order(d$id, d$time), ]
  rownames(d) <- NULL
  by_id <- split(d, d$id)
  structure(list(detections = d, traps = traps, survey_length = survey_length,
                 n = length(by_id),
                 n_det = as.integer(vapply(by_id, nrow, integer(1))),
                 tt = as.numeric(unlist(lapply(by_id, `[[`, "time"))),
                 kk = as.integer(unlist(lapply(by_id, `[[`, "trap")) - 1L)),
            class = "movescr_data")
}

print.movescr_data <- function(x, ...) {
  cat(sprintf("Move-SCR data: %d detections of %d individuals at %d cameras over %g time units\n",
              sum(x$n_det), x$n, nrow(x$traps), x$survey_length))
  cat(sprintf("  detections per individual: %s\n", paste(x$n_det, collapse = ", ")))
  invisible(x)
}
