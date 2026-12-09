# ==============================================================================
# setup.R: loads everything needed to reproduce the paper.
#
# Every script sources this file first, and is run from the top folder of the
# repository, for example
#   Rscript case_study/03_final_models.R
# (In RStudio, open Move-SCR.Rproj first, so that this folder is the working
# directory.)
#
# This file
#   1. loads the R packages used by the code (and installs any that are missing),
#   2. compiles the C++ likelihoods in functions/ (once; the compiled code is
#      kept in functions/build/ and reused while the C++ files are unchanged),
#   3. loads the R functions in functions/,
#   4. loads the marten data and defines the settings used in the paper.
# ==============================================================================


# 1. R packages ----------------------------------------------------------------

needed <- c("Rcpp", "secr", "numDeriv", "ggplot2")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) install.packages(missing)
suppressMessages(library(secr))


# 2. C++ likelihoods -----------------------------------------------------------
# movescr_likelihood.cpp: the Move-SCR likelihood (RWMove-SCR and OUMove-SCR),
#   computed in parallel with OpenMP when the compiler supports it.
# ctscr_likelihood.cpp: the CT-SCR likelihood, used for comparison.
#
# OpenMP: the flags below use R's own OpenMP setting, which works by default on
# Linux and Windows. On macOS, Apple's compiler has no OpenMP and the code then
# runs on one thread (correct, but slower). The results in the paper were
# computed on a Mac with Homebrew's LLVM compiler set in ~/.R/Makevars, whose
# OpenMP library is linked explicitly below because the one shipped with R is
# older.

compile_cpp <- function(file) {
  omp_lib <- "/opt/homebrew/opt/llvm/lib/libomp.dylib"
  libs <- if (Sys.info()[["sysname"]] == "Darwin" && file.exists(omp_lib)) omp_lib
          else "$(SHLIB_OPENMP_CXXFLAGS)"
  old <- Sys.getenv(c("PKG_CXXFLAGS", "PKG_LIBS"), unset = NA)
  Sys.setenv(PKG_CXXFLAGS = "-O3 $(SHLIB_OPENMP_CXXFLAGS)", PKG_LIBS = libs)
  on.exit(for (v in names(old)) {
    if (is.na(old[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, as.list(old[v]))
  })
  Rcpp::sourceCpp(file, cacheDir = "functions/build", env = globalenv())
}
compile_cpp("functions/movescr_likelihood.cpp")
compile_cpp("functions/ctscr_likelihood.cpp")


# 3. R functions ---------------------------------------------------------------
# grid.R       make_grid(): the grid of cells over which individuals move
# detection.R  disc_weights(): fraction of each cell within each detection disc
# data.R       movescr_data(): detection data in the format used by the code
# fit.R        fit_movescr(): fits RWMove-SCR or OUMove-SCR
# methods.R    print(), summary(), coef(), vcov(), logLik() and
#              as.data.frame() for fitted models
# ctscr.R      fit_ctscr(): fits CT-SCR (Borchers et al., 2014)
# simulate.R   simulate_movescr(): simulates detection data from Move-SCR
# threads.R    movescr_threads(): number of threads available

for (f in c("grid", "detection", "data", "fit", "methods", "ctscr", "simulate", "threads"))
  source(file.path("functions", paste0(f, ".R")))


# 4. Data and settings of the paper ---------------------------------------------

# Number of threads used for the likelihood (all results in the paper used 8)
n_threads <- 8L

# Folders for the outputs
results_dir <- "results"
figures_dir <- "figures"
tables_dir  <- "tables"

# Marten data (Section 5): 74 detections of 9 American martens by 30 cameras in
# New Hampshire, USA, over 11 days (28 March to 7 April 2017). Distances are in
# km and times in days since the start of the survey.
#   marten_detections.csv: id (individual), y (camera: row of marten_traps.csv),
#                          Time (days)
#   marten_traps.csv:      x, y (camera coordinates, km)
martens <- local({
  det <- read.csv("data/marten_detections.csv")
  list(detections = data.frame(id = det$id, trap = det$y, time = det$Time),
       traps = read.csv("data/marten_traps.csv"),
       survey_length = 11)
})
marten_data <- movescr_data(martens$detections, martens$traps, martens$survey_length)
traps <- martens$traps

# Regions used in the paper. The grid M and the activity-centre mesh R are the
# points within `buffer` km of the polygon whose vertices are the cameras, as
# computed by secr::make.mask(type = "trapbuffer") for a polygon detector.
camera_polygon <- suppressMessages(secr::make.poly(x = traps$x, y = traps$y))
paper_mask <- function(buffer, spacing)
  suppressMessages(secr::make.mask(camera_polygon, buffer = buffer, spacing = spacing,
                                   type = "trapbuffer"))
paper_grid <- function(buffer, spacing) make_grid(mask = paper_mask(buffer, spacing))

# Time-stamped progress message
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), sprintf(...), "\n", sep = "")

# One-row summary of a Move-SCR fit, with the column names of the result files
# in results/ (h = grid spacing d, r = disc radius b)
paper_row <- function(fit) {
  x <- as.data.frame(fit)
  data.frame(model = fit$model, init = fit$init, h = x$d, r = x$b, S = x$S,
             N = x$N, SE_N = x$SE_N, p_obs = x$p_det,
             density = x$density, SE_density = x$SE_density, area = x$area,
             state_area = fit$grid$area,
             sigma2 = x$sigma2, SE_sigma2 = x$SE_sigma2,
             alpha = x$alpha, SE_alpha = x$SE_alpha,
             HR_sd = if (fit$model == "OU") sqrt(x$sigma2 / (2 * x$alpha)) else NA,
             lambda0 = x$lambda0, SE_lambda0 = x$SE_lambda0,
             lambda0_area = x$lambda0 * pi * x$b^2,
             nll = x$nll, AIC = x$AIC, converged = x$converged, minutes = x$minutes)
}

# The same for the fit from each starting value (estimates and nll only)
starts_rows <- function(fit) {
  s <- fit$starts
  data.frame(model = fit$model, start = s$start, nll = s$nll, N = s$N,
             density = s$N / fit$density[["area"]], sigma2 = s$sigma2,
             alpha = if ("alpha" %in% names(s)) s$alpha else NA,
             lambda0 = s$lambda0, converged = s$converged, minutes = s$minutes)
}
