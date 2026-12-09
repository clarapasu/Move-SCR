# Move-SCR: code to reproduce the paper

This repository contains the code and data that reproduce all the results of

> Panchaud, C., King, R., Borchers, D. and Worthington, H. Incorporating animal movement into continuous-time spatial capture-recapture models.

and its Supplementary Material: every table, figure and number in the text.

**Move-SCR** is a spatial capture-recapture model for camera-trap data that accounts for the movement of animals between detections. The location of each individual is a continuous-time Markov chain on a grid of cells, and the individual is detected at rate λ₀ while within distance *b* of a camera. Two movement models are fitted:

| Model | Movement | Parameters |
|---|---|---|
| **RWMove-SCR** | random walk (discretised Brownian motion) | σ² (diffusion), λ₀ |
| **OUMove-SCR** | Ornstein-Uhlenbeck process: attraction to an individual activity centre | σ², α (attraction), λ₀ |

The continuous-time SCR model of Borchers et al. (2014), CT-SCR, is also fitted for comparison.

## Contents

```
README.md       this file
setup.R         loads the packages, compiles the C++ code, loads the functions,
                the data and the settings of the paper: every script runs it first
functions/      the R functions and the C++ likelihoods
data/           the American marten camera-trap data
case_study/     scripts for the marten case study (Section 5, Appendix C)
simulations/    scripts for the simulation studies (Sections 3-4, Appendices A-B)
results/        saved results of the scripts
figures/        figures of the paper
tables/         Table C1 (LaTeX)
```

## Requirements

* R, with the packages **Rcpp**, **secr**, **numDeriv** and **ggplot2**. `setup.R` installs any that are missing.
* A C++ compiler, for the likelihoods: Rtools on Windows, or the Xcode command-line tools on macOS (`xcode-select --install`). `setup.R` compiles the code the first time it is run and reuses it afterwards.
* **Multithreading (optional).** The likelihood is computed in parallel with OpenMP when the compiler supports it. This works by default on Linux and Windows. On macOS, Apple's compiler has no OpenMP, and the code then runs on one thread: the results are the same, but the long runs are slower. The paper used Homebrew's LLVM compiler (`brew install llvm`, set as the compiler in `~/.R/Makevars`) with 8 threads. `movescr_threads()` returns the number of threads available.

## How to run

Run every script **from the top folder of this repository**, for example from a terminal:

```sh
Rscript case_study/03_final_models.R
```

or in RStudio, after opening `Move-SCR.Rproj`. Each script starts with a comment explaining what it does, how to run it, and what it writes.

**The saved results are included**, so the tables and figures can be remade in seconds without refitting any model (the figure and table scripts read them). To reproduce the results themselves, run the analysis scripts: they overwrite the files in `results/`. Long runs save their results as they go and resume where they stopped; on a Mac, `caffeinate -i Rscript ...` keeps the computer awake.

## Where each result comes from

| Paper | Script | Output | Time (8 threads) |
|---|---|---|---|
| Figure 1: simulated trajectories | `simulations/04_figure_trajectories.R` | `figures/trajectories.eps` | seconds |
| Section 4, Appendices A.1–A.2: simulations (N = 22) | `simulations/01_main_simulation.R N22 run` | `results/simulations/main_N22/` | about 5 hours |
| Figure 2: estimates of N | `simulations/03_figure_N_hat.R` | `figures/boxplot_N_N22.eps` | seconds |
| Figure A1: estimates of σ², λ₀, α | `simulations/05_figure_param_recovery.R` | `figures/param_recovery.eps` | seconds |
| Appendix B: discretisation | `simulations/02_discretisation.R run` | `results/simulations/discretisation/` | about 1.5 days |
| Figure B1: N against grid spacing | `simulations/06_figure_discretisation.R` | `figures/discretisation_N.eps` | seconds |
| Figure 3: study area | `case_study/05_figure_study_area.R` | `figures/study_area.eps` | seconds |
| Appendix C.1–C.3, C.5: sensitivity to the numerical settings | `case_study/01_sensitivity_analysis.R` | `results/case_study/sensitivity/` | about 9 hours |
| Appendix C.4: disc radius | `case_study/02_disc_radius.R` | `results/case_study/sensitivity/` | about 5 hours |
| Table C1 | `case_study/04_sensitivity_table.R` | `tables/sensitivity_table.tex` | seconds |
| Section 5, Table 2: marten case study | `case_study/03_final_models.R` | `results/case_study/disc_final_models.csv` | about 50 minutes |

The case-study scripts are numbered in the order they were run: `03_final_models.R` uses the grid spacing chosen by `01_sensitivity_analysis.R`, and `04_sensitivity_table.R` reads the results of `01` and `02`.

The simulation scripts take a mode argument: `check` (simulate only), `pilot` (one data set, timed), `run` (the full study) and `summary` (tables from the saved results), for example `Rscript simulations/01_main_simulation.R N22 summary`. `01_main_simulation.R` also takes a scenario: `N22` (the paper) or `N150` (an additional check with a larger population, not reported in the paper).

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

* **Grid spacing.** The grid approximates continuous movement, so estimates change with the spacing *d* if it is too coarse. In the paper, estimates were stable for *d* ≤ *b* (the disc radius).
* **Region.** The grid should extend far enough around the cameras that individuals near its edge are unlikely to be detected. Check this by refitting with a larger buffer.
* **Disc radius.** *b* is fixed, not estimated: it is an effective detection distance. Check the sensitivity of the estimates to *b*.
* **Starting values.** Near α = 0 the likelihood of OUMove-SCR is flat in α and can have local optima: use several starting values, and compare with RWMove-SCR, which OUMove-SCR nests.

## Notes

* **Regions.** In the paper, the movement region M and the activity-centre region R are the points within a given distance of the polygon whose vertices are the cameras, as computed by `secr::make.mask(type = "trapbuffer")` for a polygon detector (`paper_mask()` in `setup.R`). This gives slightly more cells than buffering the cameras themselves, which `make_grid(traps, ...)` does: 3,660 rather than 3,648 cells for the case study, and 538 rather than 512 for the simulations.
* **Saved results.** The results in `results/` were produced with an earlier version of this code, before it was reorganised. The current code was checked against it: it gives identical likelihoods, fits to the marten data, simulated data sets (same random seeds), summary tables, Table C1 and figures. Warm starts in `01_sensitivity_analysis.R` are passed on the natural scale, so a rerun can differ from the saved results in the last digits.
* **Logs.** The logs of the original runs are kept: `results/case_study/final_models_log.txt`, and in `results/case_study/sensitivity/`, `Results_final_log.txt` (steps 1–4), `Results_final_step5_log.txt` (step 5) and `Results_final_b_log.txt` (disc radius). Reruns write `sensitivity_log.txt` and `disc_radius_log.txt` instead; `04_sensitivity_table.R` reads either. `step4_disc_radius.csv` is from an earlier check of three disc radii, superseded by the profile in `02_disc_radius.R`.
* **Computation times** were measured on an Apple M5 processor with 8 threads (`results/case_study/sensitivity/sessionInfo.txt`).

## Data

The marten data were collected by camera traps in New Hampshire, USA, from 28 March to 7 April 2017; individuals were identified from their chest markings. `data/marten_detections.csv` has one row per detection: `id` (individual), `y` (camera, the row of `data/marten_traps.csv`) and `Time` (days since the start of the survey). `data/marten_traps.csv` has the camera coordinates `x`, `y` in km.

## Reference

Borchers, D., Distiller, G., Foster, R., Harmsen, B. and Milazzo, L. (2014). Continuous-time spatially explicit capture-recapture models, with an application to a jaguar camera-trap survey. *Methods in Ecology and Evolution*, 5, 656–665.

## Licence

MIT. See [LICENSE.md](LICENSE.md).
