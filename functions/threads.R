#' Number of threads available for the Move-SCR likelihood
#'
#' The likelihood of Move-SCR is computed in parallel with OpenMP when the C++
#' code was compiled with OpenMP support (see `setup.R`). `movescr_threads()`
#' returns the number of threads OpenMP can use, or 1 if the code was compiled
#' without OpenMP (for example with Apple's default compiler on macOS).
#'
#' @return The number of threads.
movescr_threads <- function() .movescr_max_threads()
