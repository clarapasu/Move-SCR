# ==============================================================================
# MARTEN CASE STUDY: TABLE OF THE SENSITIVITY ANALYSIS (Table C1, Appendix C)
# ==============================================================================
# Reads the results of 01_sensitivity_analysis.R and 02_disc_radius.R and writes
# tables/sensitivity_table.tex: one booktabs table with a panel per setting,
# RWMove-SCR and OUMove-SCR side by side. Changes in density are relative to the
# main-analysis fit of the same model (d = 0.4 km, 1 km activity-centre mesh,
# 10 km regions, b = 0.3 km), whose rows are marked with an asterisk. No model is
# fitted; missing files are skipped.
#
# Run from the top folder of the repository:
#   Rscript case_study/04_sensitivity_table.R
# ==============================================================================

in_dir  <- "results/case_study/sensitivity"
out_dir <- "tables"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

read_res <- function(file) {
  f <- file.path(in_dir, file)
  if (file.exists(f)) read.csv(f) else { message("missing: ", f); NULL }
}
step1   <- read_res("step1_h_refinement.csv")
step3   <- read_res("step3_ac_spacing.csv")
step5   <- read_res("step5_region.csv")
prof_b  <- read_res("profile_b_RW.csv")       # RW profile over b
ou_b    <- read_res("disc_radius_OU.csv")     # OU at selected b

main <- list(h = 0.4, ac_spacing = 1, buffer = 10, b = 0.3)

# OUMove-SCR computation time of every starting value (minutes, 8 threads), parsed from
# the run logs, since the results CSVs keep only the retained fit. f_time() gives, per
# setting, the range over starting values.
# The logs are those written by the usage lines of 01_sensitivity_analysis.R and
# 02_disc_radius.R; the original runs of the paper used the file names in the fallback.
log_lines <- function(files) {
  files <- file.path(in_dir, files)
  unlist(lapply(files[file.exists(files)], readLines))
}
sens_log <- if (file.exists(file.path(in_dir, "sensitivity_log.txt"))) "sensitivity_log.txt" else
  c("Results_final_log.txt", "Results_final_step5_log.txt")
b_log <- if (file.exists(file.path(in_dir, "disc_radius_log.txt"))) "disc_radius_log.txt" else
  "Results_final_b_log.txt"
min_of <- function(x) as.numeric(sub(".*, ([0-9.]+) min$", "\\1", x))
ou_times <- list(h = list(), ac = list(), buffer = list(), b = list())
sect <- NULL; key <- NULL
for (x in log_lines(sens_log)) {
  if (grepl("STEP 1: OU, h = ", x)) { sect <- "h"; key <- sub(".*h = ([0-9.]+).*", "\\1", x); next }
  if (grepl("STEP 3: OU, AC spacing = ", x)) { sect <- "ac"; key <- sub(".*AC spacing = ([0-9.]+) km.*", "\\1", x); next }
  if (grepl("STEP", x)) { sect <- NULL; next }
  if (!is.null(sect) && grepl(" min$", x))
    ou_times[[sect]][[key]] <- c(ou_times[[sect]][[key]], min_of(x))
}
key <- NULL
for (x in log_lines(sens_log)) {
  if (grepl("STEP 5: OU, R = M buffer = ", x)) { key <- sub(".*buffer = ([0-9.]+) km.*", "\\1", x); next }
  if (grepl("STEP", x)) { key <- NULL; next }
  if (!is.null(key) && grepl("start [0-9]+:.* min$", x))
    ou_times$buffer[[key]] <- c(ou_times$buffer[[key]], min_of(x))
}
for (x in grep("^OU b = ", log_lines(b_log), value = TRUE)) {
  key <- sub("^OU b = ([0-9.]+):.*", "\\1", x)
  ou_times$b[[key]] <- c(ou_times$b[[key]], min_of(x))
}
num_key <- function(x) as.character(as.numeric(x))   # "0.40" and "0.4" -> same key
for (sct in names(ou_times)) names(ou_times[[sct]]) <- num_key(names(ou_times[[sct]]))
main_t <- ou_times$h[[num_key(main$h)]]                    # main fit, shared by panels b-d
ou_times$ac[[num_key(main$ac_spacing)]] <- main_t
ou_times$buffer[[num_key(main$buffer)]] <- main_t
ou_times$b[[num_key(main$b)]] <- main_t
f_time <- function(sect, v) vapply(v, function(x) {
  t <- ou_times[[sect]][[num_key(x)]]
  if (is.null(t)) "--" else if (length(t) == 1 || diff(range(t)) < 0.05) sprintf("%.1f", t[1])
  else sprintf("%.1f--%.1f", min(t), max(t))
}, character(1))


# Reference densities: main-analysis fit of each model (step 1 at h = 0.4)
ref <- c(RW = step1$density[step1$model == "RW" & abs(step1$h - main$h) < 1e-9],
         OU = step1$density[step1$model == "OU" & abs(step1$h - main$h) < 1e-9])

# ------------------------------------------------------------------------------
# Formatting
# ------------------------------------------------------------------------------
f <- function(x, d) ifelse(is.na(x), "--", formatC(x, format = "f", digits = d))
f_change <- function(x, model) {
  ch <- round(100 * (x / ref[[model]] - 1), 1)
  ifelse(is.na(x), "--", ifelse(ch == 0, "0.0", sprintf("$%+.1f$", ch)))
}
f_alpha <- function(x) ifelse(is.na(x), "--", ifelse(x < 1e-4, "$<10^{-4}$", formatC(x, format = "f", digits = 3)))
f_dse <- function(d, se) ifelse(is.na(d), "--",
                                ifelse(is.na(se), f(d, 3), sprintf("%s (%s)", f(d, 3), f(se, 3))))

# One panel: RW and OU rows aligned on the setting value
panel_rows <- function(value, rw, ou, main_value, label = NULL, time = NULL) {
  vapply(seq_along(value), function(i) {
    get <- function(x, col) if (is.null(x) || !(col %in% names(x))) NA else x[[col]][i]
    lab <- if (is.null(label)) format(value[i]) else label[i]
    if (isTRUE(abs(value[i] - main_value) < 1e-9)) lab <- paste0(lab, "$^\\ast$")
    nll <- get(rw, "nll");    if (is.na(nll)) nll <- get(ou, "nll")
    paste(c(lab,
            f_dse(get(rw, "density"), get(rw, "SE_density")), f_change(get(rw, "density"), "RW"),
            f_dse(get(ou, "density"), get(ou, "SE_density")), f_change(get(ou, "density"), "OU"),
            f_alpha(get(ou, "alpha")), f(nll, 2), if (is.null(time)) "--" else time[i]),
          collapse = " & ")
  }, character(1))
}
pick <- function(df, col, v) {          # row of df with df[[col]] == v, or NULL
  if (is.null(df) || !(col %in% names(df))) return(NULL)
  i <- which(abs(df[[col]] - v) < 1e-9)
  if (length(i)) df[i[1], , drop = FALSE] else NULL
}
stack <- function(lst) {                 # list of 1-row data frames or NULL -> data frame (NA rows)
  cols <- unique(unlist(lapply(lst, names)))
  if (is.null(cols)) return(NULL)
  do.call(rbind, lapply(lst, function(x) {
    if (is.null(x)) x <- as.data.frame(setNames(as.list(rep(NA, length(cols))), cols))
    x[setdiff(cols, names(x))] <- NA; x[cols]
  }))
}
panel <- function(title, body) c(sprintf("\\multicolumn{8}{l}{\\emph{%s}} \\\\", title), body)
n_fmt <- function(x) formatC(x, big.mark = "{,}", format = "d")

lines <- character(0)

# (a) Grid spacing
if (!is.null(step1)) {
  v  <- sort(unique(step1$h), decreasing = TRUE)
  rw <- stack(lapply(v, function(x) pick(step1[step1$model == "RW", ], "h", x)))
  ou <- stack(lapply(v, function(x) pick(step1[step1$model == "OU", ], "h", x)))
  lines <- c(lines, panel("(a) Grid spacing $d$ in km (number of cells $S$)",
                          paste(panel_rows(v, rw, ou, main$h, sprintf("%.2f (%s)", v, n_fmt(rw$S)), f_time("h", v)), "\\\\")))
}
# (b) Activity-centre mesh (OU only)
if (!is.null(step3)) {
  v  <- sort(unique(step3$ac_spacing), decreasing = TRUE)
  ou <- stack(lapply(v, function(x) pick(step3, "ac_spacing", x)))
  lines <- c(lines, "\\midrule",
             panel("(b) Activity-centre mesh spacing in km (number of points)",
                   paste(panel_rows(v, NULL, ou, main$ac_spacing,
                                    sprintf("%.2f (%s)", v, n_fmt(ou$ac_points)), f_time("ac", v)), "\\\\")))
}
# (c) Region size
if (!is.null(step5)) {
  rw5 <- step5[step5$step == "region_RW", ]; ou5 <- step5[step5$step == "region_OU", ]
  v  <- sort(intersect(rw5$buffer, ou5$ac_buffer))   # buffers fitted with both models (6-12 km)
  rw <- stack(lapply(v, function(x) pick(rw5, "buffer", x)))
  ou <- stack(lapply(v, function(x) pick(ou5, "ac_buffer", x)))
  lines <- c(lines, "\\midrule",
             panel("(c) Buffer around the cameras in km ($\\mathcal{M}$; for OU, $\\mathcal{R} = \\mathcal{M}$)",
                   paste(panel_rows(v, rw, ou, main$buffer, time = f_time("buffer", v)), "\\\\")))
}
# (d) Disc radius
if (!is.null(prof_b)) {
  bcol <- if ("r" %in% names(prof_b)) "r" else "b"
  v  <- c(0.2, 0.25, 0.3, 0.35, 0.4, 0.5)
  v  <- v[vapply(v, function(x) any(abs(prof_b[[bcol]] - x) < 1e-9), logical(1))]
  rw <- stack(lapply(v, function(x) pick(prof_b, bcol, x)))
  ou_main <- pick(step1[step1$model == "OU", ], "h", main$h)
  ou <- stack(lapply(v, function(x) if (abs(x - main$b) < 1e-9) ou_main else pick(ou_b, "r", x)))
  lines <- c(lines, "\\midrule",
             panel("(d) Detection disc radius $b$ in km",
                   paste(panel_rows(v, rw, ou, main$b, time = f_time("b", v)), "\\\\")))
}

head <- c("& \\multicolumn{2}{c}{\\emph{RWMove-SCR}} & \\multicolumn{3}{c}{\\emph{OUMove-SCR}} & & \\\\",
          "\\cmidrule(lr){2-3} \\cmidrule(lr){4-6}",
          "Setting & $\\hat D$ (SE) & $\\Delta$\\% & $\\hat D$ (SE) & $\\Delta$\\% & $\\hat\\alpha$ & $-\\ell$ & Time (min) \\\\")
caption <- paste0(
  "Sensitivity of the estimates for the American marten data to the numerical settings (a--c) ",
  "and to the detection disc radius (d). $\\hat D$ is the estimated density (individuals per km$^2$) ",
  "and $\\Delta$\\% its change relative to the main analysis of the same model ($^\\ast$: ",
  "$d = 0.4$~km, 1~km activity-centre mesh, 10~km buffer, $b = 0.3$~km). $-\\ell$ is the ",
  "negative log-likelihood of \\emph{RWMove-SCR} where it was fitted; \\emph{OUMove-SCR} attains the ",
  "same value whenever $\\hat\\alpha = 0$. Log-likelihoods are comparable within panels (c) and (d) only. ",
  "Time is the computation time of one fit of \\emph{OUMove-SCR} using 8 threads, given as a range ",
  "over the starting values when several were used; every fit of \\emph{RWMove-SCR} took less than ",
  "10 seconds. --: not fitted.")
tex <- c("\\begin{table}[ht]", "\\centering", "\\small",
         sprintf("\\caption{%s}", caption), "\\label{tab:sensitivity}",
         "\\begin{tabular}{lrrrrrrr}", "\\toprule", head, "\\midrule",
         lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tex, file.path(out_dir, "sensitivity_table.tex"))
cat(tex, sep = "\n")
