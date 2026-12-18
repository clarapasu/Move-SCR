# Move-SCR: code to reproduce the paper

This repository contains the code and data that reproduce all the results of

> Panchaud, C., King, R., Borchers, D. and Worthington, H. Incorporating animal movement into continuous-time spatial capture-recapture models.

and its Supplementary Materials.

**Move-SCR** is a spatial capture-recapture model for camera-trap data that accounts for the movement of animals between detections. The location of each individual is a continuous-time Markov chain on a grid of cells, and the individual is detected at rate λ₀ while within distance *b* of a camera. Two movement models are fitted:

| Model | Movement | Parameters |
|---|---|---|
| **RWMove-SCR** | random walk (discretised Brownian motion) | σ², λ₀ |
| **OUMove-SCR** | Ornstein-Uhlenbeck process: attraction to an individual activity centre | σ², α, λ₀ |

The continuous-time SCR model of Borchers et al. (2014), CT-SCR, is also fitted for comparison.

## Contents

```
README.md       this file
setup.R         loads the packages, compiles the C++ code, loads the functions,
                the data and the settings of the paper: every script runs it first
functions/      the R functions and the C++ likelihoods
data/           the American marten camera-trap data
case_study/     scripts for the marten case study (Section 5, Appendix C)
simulations/    scripts for the simulation studies (Section 4, Appendices A-B)
results/        saved results of the scripts
```

## Requirements

* R, with the packages **Rcpp**, **secr**, **numDeriv** and **ggplot2**. `setup.R` installs any that are missing.
* A C++ compiler, for the likelihoods: Rtools on Windows, or the Xcode command-line tools on macOS (`xcode-select --install`). `setup.R` compiles the code the first time it is run and reuses it afterwards.
* **Multithreading (optional).** The likelihood is computed in parallel with OpenMP when the compiler supports it. This works by default on Linux and Windows. On macOS, Apple's compiler has no OpenMP, and the code then runs on one thread: the results are the same, but the long runs are slower. The paper used Homebrew's LLVM compiler (`brew install llvm`, set as the compiler in `~/.R/Makevars`) with 8 threads. `movescr_threads()` returns the number of threads available.


## Using the functions on other data

After `source("setup.R")`, the functions can be used directly. For example, for the marten data (distances in km, times in days):

```r
source("setup.R")

# Grid of 0.4 km cells, and 1 km mesh of activity centres, over the region of the paper
grid <- paper_grid(buffer = 10, spacing = 0.4)
ac   <- paper_mask(buffer = 10, spacing = 1)

# RWMove-SCR with detection discs of radius 0.3 km (a few seconds)
fit_rw <- fit_movescr(marten_data, model = "RW", grid = grid, radius = 0.3, ac = ac)
summary(fit_rw)          # N = 94.7 (SE 31.0)

# OUMove-SCR (about 40 minutes on 8 threads), with several starting values
fit_ou <- fit_movescr(marten_data, model = "OU", grid = grid, radius = 0.3, ac = ac,
                      start = list(c(sigma2 = 0.3, alpha = 1e-3, lambda0 = 5),
                                   c(sigma2 = 0.3, alpha = 0.1,  lambda0 = 5)))

# CT-SCR, for comparison
fit_ct <- fit_ctscr(marten_data, ac)
AIC(fit_rw, fit_ou, fit_ct)
```

For other data, `movescr_data(detections, traps, survey_length)` takes a data frame of detections (individual, camera, time) and the camera coordinates, and `make_grid(traps, spacing, buffer)` makes a grid within `buffer` of the cameras. `simulate_movescr()` simulates data from the model. Each function is documented by the comments above it in `functions/`.

Practical points:

* **Grid spacing.** The grid approximates continuous movement, so estimates change with the spacing *d* if it is too coarse.
* **Region.** The grid should extend far enough around the cameras that individuals near its edge are unlikely to be detected. Check this by refitting with a larger buffer.
* **Disc radius.** *b* is fixed, not estimated: it is an effective detection distance. Check the sensitivity of the estimates to *b*.
* **Starting values.** Near α = 0 the likelihood of OUMove-SCR is flat in α and can have local optima: use several starting values, and compare with RWMove-SCR, which OUMove-SCR nests.

## Data

The marten data were collected by camera traps in New Hampshire, USA, from 28 March to 7 April 2017; individuals were identified from their chest markings. `data/marten_detections.csv` has one row per detection: `id` (individual), `y` (camera, the row of `data/marten_traps.csv`) and `Time` (days since the start of the survey). `data/marten_traps.csv` has the camera coordinates `x`, `y` in km.

## Reference

Borchers, D., Distiller, G., Foster, R., Harmsen, B. and Milazzo, L. (2014). Continuous-time spatially explicit capture-recapture models, with an application to a jaguar camera-trap survey. *Methods in Ecology and Evolution*, 5, 656–665.

