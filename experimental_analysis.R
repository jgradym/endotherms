################################################################################
# experimental_analysis.R
# Mouse (Mus musculus) versus red runner cockroach (Shelfordella lateralis)
# predation trials across ambient temperature.
#
# Part 0  Settings, helpers and plotting functions (always runs)
# Part 1  Frame-level cleaning of pose-estimation tracks to per-trial tables
# Part 2  Analysis trial sets
# Part 3  Model selection and thermal-phase comparison
# Part 4  Thermal sensitivity (E) of locomotion, pursuit and capture (Table S4)
# Part 5  Hot-cold contrasts, training regressions, modeled means, fold changes
# Part 6  Per-mouse estimates, body temperature, locomotion thresholds, counts
# Part 7  Main figures (Figs. 4, 5)
# Part 8  Supporting information figures (Figs. S9-S11)
# Part 9  Manuscript values
#
# Usage:
#   data_root <- "<path to data root>"                # or set PREDATION_DATA_ROOT
#   experimental_script <- "<path>/experimental_analysis.R"
#   source(experimental_script)                       # default modules
#   experim_run_only("thermal_sensitivity"); source(experimental_script)
#   experim_run_all(); source(experimental_script)
#   rm(experim_run); source(experimental_script)     # restore defaults
# In a new session, a single module can be selected before the first
# source: experim_run <- list(thermal_sensitivity = TRUE); source(experimental_script)
#
# All outputs are worksheets of Experimental_results.xlsx (Data S2):
#   index     one-line description of every sheet
#   glossary  definitions and units of column names
#   trials_   per-trial tables built by Part 1
#   stats_    statistical results
# Figures (Parts 7-8) are written as PDFs to Experim_results/figures/ when
# save_figures is TRUE. Files in Experim_data/ are read only.
################################################################################

#==============================================================================#
# PART 0  SETTINGS AND HELPERS
#==============================================================================#

#--- 0.1 Libraries --------------------------------------------------------------
library(tidyverse)
library(data.table)
library(lme4)
library(lmerTest)
library(MuMIn)
library(emmeans)
library(performance)
library(openxlsx)
library(ggnewscale)
library(patchwork)

#--- 0.2 Paths ------------------------------------------------------------------
# data_root: data root folder. Inputs are under Experim_data/; the results
# workbook is written to Experim_results/. Define data_root before running,
# or set the environment variable PREDATION_DATA_ROOT
if (!exists("data_root")) data_root <- Sys.getenv("PREDATION_DATA_ROOT")
if (!nzchar(data_root) || !dir.exists(data_root)) stop("Set data_root (or PREDATION_DATA_ROOT) to the data root folder")
experim_dir       <- file.path(data_root, "Experim_data")
results_dir       <- file.path(data_root, "Experim_results")
experim_xlsx_path <- file.path(results_dir, "Experimental_results.xlsx")
figures_dir       <- file.path(results_dir, "figures")

# Frame-level pose-estimation tracks (DeepLabCut), one row per video frame
frame_files <- c(
  roach_solo = "roach_solitary_dlc_features_all_temphum_trial_frame_final.csv",
  mouse_solo = "capture_pretrial_dlc_features_all_temphum_trial_frame_ckbn_final.csv",
  hunt       = "capture_dlc_features_all_temphum_trial_frame_ckbn_final.csv")

# Trial-level inputs
trial_files <- c(
  metadata       = "metadata.csv",            # scored trial metadata (keep flags, video review)
  mouse_weight   = "mouse_weight.csv",        # mouse mass by date
  trial_at_temp  = "trial_at_temp.csv",       # trial number within temperature and within training
  body_temps     = "animal_body_temps.csv",   # body temperature probes
  no_locomotion  = "no_locomotion.csv",       # tracked movement of non-locomoting animals
  roach_solo     = "roach_solo_results.csv",  # per-trial table, solitary red runners (earlier version)
  mouse_solo     = "prehunt_results.csv",     # per-trial table, solitary mice (earlier version)
  hunt           = "hunt_results.csv")        # per-trial table, hunts (earlier version)

#--- 0.3 Module switches --------------------------------------------------------
# Switches already in the session persist across re-sourcing, and switches
# missing from a session list are set to FALSE; rm(experim_run) restores the
# defaults. Part 1 reads ~28 GB of frame files and is off by default.
experim_run_defaults <- list(
  clean_roach_solo    = FALSE,  # 1.1
  clean_mouse_solo    = FALSE,  # 1.2
  clean_hunt          = FALSE,  # 1.3
  model_selection     = FALSE,  # 3.1
  phase_check         = TRUE,   # 3.2
  thermal_sensitivity = TRUE,   # 4.1
  hot_cold            = TRUE,   # 5.1
  training            = TRUE,   # 5.2
  modeled_means       = TRUE,   # 5.3
  per_mouse           = TRUE,   # 6.1
  body_temperature    = TRUE,   # 6.2
  thresholds          = TRUE,   # 6.3
  counts              = TRUE,   # 6.4
  fig_main            = FALSE,  # 7
  fig_supp            = FALSE,  # 8
  manuscript_values   = TRUE)   # 9
if (!exists("experim_run")) experim_run <- experim_run_defaults
for (m in setdiff(names(experim_run_defaults), names(experim_run))) experim_run[[m]] <- FALSE

experim_run_all  <- function() { experim_run <<- lapply(experim_run_defaults, function(x) TRUE); invisible(experim_run) }
experim_run_only <- function(...) {
  experim_run <<- lapply(experim_run_defaults, function(x) FALSE)
  for (m in c(...)) experim_run[[m]] <<- TRUE
  invisible(experim_run)
}

# Source of per-trial tables for Parts 2-9:
#   "rebuilt"   trials_ sheets written by Part 1 from the frame-level
#               tracks; the source of all reported results
#   "original"  earlier per-trial tables in Experim_data/ (hunt_results.csv
#               etc.), retained for comparison
# Default: "rebuilt" when the workbook holds trials_hunt, otherwise "original"
if (!exists("experim_trial_source")) {
  experim_trial_source <- if (file.exists(experim_xlsx_path) &&
                              "trials_hunt" %in% openxlsx::getSheetNames(experim_xlsx_path)) "rebuilt" else "original"
}

# Figures (Parts 7-8) are written to figures_dir only when TRUE
if (!exists("save_figures")) save_figures <- FALSE

# Parametric bootstrap draws for figure confidence bands
if (!exists("n_boot")) n_boot <- 1000
set.seed(1)

#--- 0.4 Constants --------------------------------------------------------------
boltzmann_k       <- 8.617e-5        # eV K^-1
frames_per_s      <- 30              # video frame rate
mm_per_cm         <- 10              # tracks are in mm; results are reported in cm
fit_temp_max      <- 30              # upper target temperature (°C) for E fits
thermal_temps     <- c(14, 18, 25, 30, 35)
hot_temps         <- c(30, 35)
cold_temps        <- c(14, 18)
excluded_mice     <- "jmg2"          # mouse excluded from thermal trials (stopped hunting)
strike_min_frames <- 10              # minimum untracked run counted as a strike (0.33 s)

# Experimental stage by date
stage_breaks <- list(
  initial_end = as.Date("2022-01-23"),  # initial (training) trials at 25 °C
  weekly_end  = as.Date("2022-03-04"),  # thermal phase 1: temperature switched every 5 d
  daily_end   = as.Date("2022-03-18"))  # thermal phase 2: switched every 1 d; later dates are mismatch trials

# Example hunt shown in Fig. S9
example_hunt <- list(animal = "jmg4", date = as.Date("2022-03-08"), trial_daily = 2)

#--- 0.5 General helpers --------------------------------------------------------
# one_kT(): inverse temperature 1/kT (eV^-1) from °C
one_kT <- function(temp_c) 1 / (boltzmann_k * (temp_c + 273.15))

# report_num(): three significant figures with trailing zeros kept; a trailing
# decimal point (e.g. "508.") is dropped
report_num <- function(x, digits = 3) sub("\\.$", "", formatC(x, format = "fg", digits = digits, flag = "#"))

# sig_fig_format(): Excel number format that displays x to three significant
# digits (scientific notation below 0.001 or from 1e6)
sig_fig_format <- function(x) {
  if (!is.finite(x) || x == 0) return("General")
  magnitude <- floor(log10(abs(x)))
  if (magnitude < -3 || magnitude >= 6) return("0.00E+00")
  decimals <- max(0, 2 - magnitude)
  if (decimals == 0) "0" else paste0("0.", strrep("0", decimals))
}

# clean_workbook(): removes references to drawing parts that openxlsx lists
# but does not write, so that the workbook opens in every xlsx reader
clean_workbook <- function(path) {
  unzip_dir <- tempfile("xlsx_")
  utils::unzip(path, exdir = unzip_dir)
  part_exists <- function(target, rels_file) {
    file.exists(normalizePath(file.path(dirname(dirname(rels_file)), target), mustWork = FALSE))
  }
  rels_files <- list.files(file.path(unzip_dir, "xl", "worksheets", "_rels"), full.names = TRUE)
  for (rels_file in rels_files) {
    rels <- readLines(rels_file, warn = FALSE) |> paste(collapse = "")
    entries <- regmatches(rels, gregexpr("<Relationship [^>]*/>", rels))[[1]]
    targets <- sub('.*Target="([^"]+)".*', "\\1", entries)
    ids     <- sub('.*Id="([^"]+)".*', "\\1", entries)
    missing <- !vapply(targets, part_exists, logical(1), rels_file = rels_file)
    if (!any(missing)) next
    for (e in entries[missing]) rels <- sub(e, "", rels, fixed = TRUE)
    writeLines(rels, rels_file)
    sheet_file <- file.path(unzip_dir, "xl", "worksheets", sub("\\.rels$", "", basename(rels_file)))
    sheet <- readLines(sheet_file, warn = FALSE) |> paste(collapse = "\n")
    for (id in ids[missing]) sheet <- gsub(sprintf('<(drawing|legacyDrawing) r:id="%s"/>', id), "", sheet)
    writeLines(sheet, sheet_file)
  }
  types_file <- file.path(unzip_dir, "[Content_Types].xml")
  types <- readLines(types_file, warn = FALSE) |> paste(collapse = "")
  overrides <- regmatches(types, gregexpr('<Override PartName="[^"]+"[^>]*/>', types))[[1]]
  parts <- sub('.*PartName="/([^"]+)".*', "\\1", overrides)
  for (o in overrides[!file.exists(file.path(unzip_dir, parts))]) types <- sub(o, "", types, fixed = TRUE)
  writeLines(types, types_file)
  files <- list.files(unzip_dir, recursive = TRUE, all.files = TRUE)
  old_wd <- setwd(unzip_dir); on.exit(setwd(old_wd), add = TRUE)
  unlink(path)
  utils::zip(path, files = files, flags = "-r9Xq")
  unlink(unzip_dir, recursive = TRUE)
  invisible(path)
}

# fit_col_widths: sets each column width to its longest displayed entry,
# header included, up to Excel's maximum of 255 characters. Non-integer
# numbers are measured at three significant digits, matching their display
# format.
fit_col_widths <- function(wb, sheet, data) {
  widths <- vapply(seq_along(data), function(j) {
    x <- data[[j]]
    shown <- if (is.double(x) && !inherits(x, c("Date", "POSIXt"))) format(signif(x, 3), trim = TRUE) else as.character(x)
    max(nchar(c(names(data)[j], shown)), na.rm = TRUE) + 2
  }, numeric(1))
  openxlsx::setColWidths(wb, sheet, cols = seq_along(data), widths = pmin(widths, 255))
}

# write_experim_sheet(): writes or replaces one sheet of the results workbook,
# then removes dangling drawing references (clean_workbook()). Values are
# stored at full precision; in stats_ and trials_ sheets, columns of
# non-integer numbers display three significant digits, except one_kT,
# which displays four decimals. Column widths fit the longest entry.
write_experim_sheet <- function(sheet, df) {
  dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
  wb <- if (file.exists(experim_xlsx_path)) openxlsx::loadWorkbook(experim_xlsx_path) else openxlsx::createWorkbook()
  if (sheet %in% openxlsx::sheets(wb)) openxlsx::removeWorksheet(wb, sheet)
  openxlsx::addWorksheet(wb, sheet)
  df <- as.data.frame(df)
  openxlsx::writeData(wb, sheet, df)
  fit_col_widths(wb, sheet, df)
  if (startsWith(sheet, "stats_") || startsWith(sheet, "trials_")) {
    for (j in seq_along(df)) {
      x <- df[[j]]
      if (!is.double(x) || inherits(x, c("Date", "POSIXt")) || all(is.na(x) | !is.finite(x) | x == round(x))) next
      formats <- if (names(df)[j] == "one_kT") rep("0.0000", length(x)) else vapply(x, sig_fig_format, character(1))
      for (f in unique(formats)) {
        openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = f), rows = which(formats == f) + 1,
                           cols = j, gridExpand = FALSE, stack = TRUE)
      }
    }
  }
  openxlsx::saveWorkbook(wb, experim_xlsx_path, overwrite = TRUE)
  clean_workbook(experim_xlsx_path)
  cat("Wrote sheet", sheet, "-", nrow(df), "rows\n")
}

# read_experim_sheet(): reads one sheet of the results workbook
read_experim_sheet <- function(sheet) {
  as_tibble(openxlsx::read.xlsx(experim_xlsx_path, sheet = sheet, detectDates = TRUE))
}

# read_trial_table(): reads a trial-level file from Experim_data/
read_trial_table <- function(name) {
  readr::read_csv(file.path(experim_dir, trial_files[[name]]), show_col_types = FALSE)
}

# read_frames(): reads selected columns of a frame-level file as a data.table;
# numeric columns as double, keep flag ("T"/"F") as logical
read_frames <- function(name, columns, numeric_columns) {
  dt <- data.table::fread(file.path(experim_dir, frame_files[[name]]), select = columns)
  dt[, (numeric_columns) := lapply(.SD, as.numeric), .SDcols = numeric_columns]
  if ("keep" %in% names(dt)) dt[, keep := as.logical(keep)]
  dt
}

# parse_date(): dates recorded as m-d-y or ISO text, or already Date
parse_date <- function(x) {
  if (inherits(x, "Date")) return(as.Date(x))
  x <- as.character(x)
  d <- as.Date(x, format = "%m-%d-%y")
  iso <- is.na(d) & !is.na(x)
  d[iso] <- as.Date(x[iso], optional = TRUE)
  d
}

# to_seconds(): elapsed time recorded as hh:mm:ss text, time class, or seconds
to_seconds <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  as.numeric(hms::as_hms(as.character(x)))
}

# q50(), max_or_na(): per-trial median and maximum, NA when no values remain
q50       <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
max_or_na <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)

# standardize_target(): recorded target temperatures to the five nominal levels
# (11-13 -> 14, 17 -> 18, 23-24 -> 25, 34 -> 35)
standardize_target <- function(x) {
  dplyr::case_when(x %in% 11:13 ~ 14, x == 17 ~ 18, x %in% 23:24 ~ 25, x == 34 ~ 35, TRUE ~ x)
}

# add_stage(): experimental stage from trial date; stage2 pools the two thermal phases
add_stage <- function(df) {
  df %>% mutate(
    stage = case_when(date <= stage_breaks$initial_end ~ "initial_trials",
                      date <= stage_breaks$weekly_end  ~ "weekly_thermal",
                      date <= stage_breaks$daily_end   ~ "daily_thermal",
                      TRUE                             ~ "mismatch"),
    stage2 = if_else(stage %in% c("weekly_thermal", "daily_thermal"), "thermal_trials", stage))
}

# add_trial_temp(): trial temperature from the chamber sensor, filled with the
# mean of the same target temperature where the sensor record is missing;
# trial_temp_plot jitters filled values for display only
add_trial_temp <- function(df) {
  df %>% group_by(targ_temp) %>%
    mutate(mean_temp_cond  = mean(temp_mean, na.rm = TRUE),
           trial_temp      = if_else(is.na(temp_mean), mean_temp_cond, temp_mean),
           trial_temp_plot = if_else(is.na(temp_mean), jitter(mean_temp_cond), temp_mean)) %>%
    ungroup() %>%
    mutate(one_kT = one_kT(trial_temp))
}

#--- 0.6 Frame-level cleaning helpers (Part 1) ----------------------------------
# locomotion_thresholds(): 95th percentile of tracked speed (mm s^-1) and
# acceleration (mm s^-2) of animals visually confirmed as non-locomoting;
# values below are treated as non-locomotor movement
locomotion_thresholds <- function() {
  no_loco <- read_trial_table("no_locomotion")
  list(mouse_speed = unname(quantile(no_loco$mouse_speed, 0.95, na.rm = TRUE)),
       mouse_acc   = unname(quantile(no_loco$mouse_acc,   0.95, na.rm = TRUE)),
       roach_speed = unname(quantile(no_loco$roach_speed, 0.95, na.rm = TRUE)),
       roach_acc   = unname(quantile(no_loco$roach_acc,   0.95, na.rm = TRUE)))
}

# clean_roach_frames(): red runner position and movement set to NA where the
# center moves > 3 cm between frames, front or back point is untracked, or
# front and back are > 2 cm apart; speed and acceleration below the
# non-locomotion thresholds set to NA (modifies the data.table in place)
clean_roach_frames <- function(dt, loco) {
  dt[roachcenter_disttravl > 30 | is.na(cockroachfront_disttravl) | is.na(cockroachback_disttravl) |
       cockroachfront_cockroachback_dist > 20, roachcenter_disttravl := NA]
  dt[is.na(roachcenter_disttravl),
     c("roachcenter_acc", "roachcenter_vel", "roachcenter_x", "roachcenter_y", "cockroachfront_cockroachback_dist") := NA]
  dt[roachcenter_vel < loco$roach_speed, roachcenter_vel := NA]
  dt[roachcenter_acc < loco$roach_acc, roachcenter_acc := NA]
  invisible(dt)
}

# clean_mouse_frames(): mouse spine speed and acceleration below the
# non-locomotion thresholds set to NA; columns in propagate_columns set to NA
# where speed is NA (modifies the data.table in place)
clean_mouse_frames <- function(dt, loco, propagate_columns) {
  dt[spine_vel < loco$mouse_speed, spine_vel := NA]
  dt[spine_acc < loco$mouse_acc, spine_acc := NA]
  dt[is.na(spine_vel), (propagate_columns) := NA]
  invisible(dt)
}

# na_outliers(): values below Q1 - coef * IQR or above Q3 + coef * IQR set to
# NA within each group (modifies the data.table in place)
na_outliers <- function(dt, columns, group, coef) {
  for (col in columns) {
    dt[, (col) := {
      v <- get(col)
      q <- stats::quantile(v, c(0.25, 0.75), na.rm = TRUE, names = FALSE)
      iqr <- q[2] - q[1]
      data.table::fifelse(v < q[1] - coef * iqr | v > q[2] + coef * iqr, NA_real_, v)
    }, by = group]
  }
  invisible(dt)
}

# na_runs(): labels runs of >= n consecutive NA frames 1, 2, 3, ... (0
# elsewhere); a run starting at frame 1 (red runner not yet in the arena) is
# skipped. The maximum label is the number of runs (strikes).
na_runs <- function(x, n, skip_first = TRUE) {
  r <- rle(is.na(x))
  ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  is_run <- r$values & r$lengths >= n
  if (skip_first && length(is_run) && is_run[1] && starts[1] == 1) is_run[1] <- FALSE
  out <- integer(length(x)); k <- 0L
  for (i in which(is_run)) { k <- k + 1L; out[starts[i]:ends[i]] <- k }
  out
}

#--- 0.7 Model helpers (Parts 3-6) ----------------------------------------------
# clean_model_data(): rows with finite values of all model variables and a
# positive response (log scale)
clean_model_data <- function(data, formula) {
  vars <- all.vars(formula); response <- all.vars(formula[[2]])[1]
  data %>% dplyr::filter(if_all(all_of(vars[sapply(data[vars], is.numeric)]), ~ is.finite(.x)),
                         if_all(all_of(vars), ~ !is.na(.x)), .data[[response]] > 0)
}

# fit_slope(): fits log(response) ~ one_kT (+ covariates) by lm, or by lmer
# when the formula has a random term; returns E (= minus the 1/kT slope) with
# 95% Wald CI, n, and R2 (marginal and conditional for mixed models)
fit_slope <- function(formula, data, response_label, context, term = "one_kT") {
  dat <- clean_model_data(data, formula)
  mixed <- any(grepl("\\|", deparse(formula)))
  fit <- if (mixed) lmerTest::lmer(formula, data = dat) else lm(formula, data = dat)
  coefs <- summary(fit)$coefficients
  ci <- if (mixed) confint(fit, parm = term, method = "Wald") else confint(fit, parm = term)
  r2 <- if (mixed) performance::r2_nakagawa(fit) else list(R2_marginal = summary(fit)$r.squared, R2_conditional = NA_real_)
  tibble(response = response_label, context = context,
         model = if (mixed) "lmer" else "lm", formula = deparse1(formula),
         E = -coefs[term, "Estimate"], E_lower = -ci[1, 2], E_upper = -ci[1, 1],
         se = coefs[term, "Std. Error"], t = coefs[term, "t value"],
         p = coefs[term, ncol(coefs)], n = nrow(dat),
         n_mice = if ("animal" %in% names(dat)) n_distinct(dat$animal) else NA_integer_,
         r2_marginal = r2$R2_marginal, r2_conditional = r2$R2_conditional)
}

# fit_capture_by_mouse(): E of capture time for one mouse,
# lm log(capture time) ~ 1/kT + log(red runner mass) (Fig. S11, stats_per_mouse)
fit_capture_by_mouse <- function(data) {
  dat <- clean_model_data(data, log(elapsed_s) ~ one_kT + log(roach_g))
  list(fit = lm(log(elapsed_s) ~ one_kT + log(roach_g), data = dat), data = dat)
}

# fit_random_slope(): among-mouse variation in thermal sensitivity. Fits
# log(response) ~ centered 1/kT + log(red runner mass) by maximum likelihood
# with a random intercept per mouse, and with a random intercept and a random
# slope on 1/kT per mouse. Returns E with 95% Wald CI under each model, the
# among-mouse standard deviation (SD) of E, intercept and residual SD, a
# singular-fit flag, and the likelihood-ratio test of the slope variance
fit_random_slope <- function(response, data) {
  dat <- clean_model_data(data, as.formula(paste0("log(", response, ") ~ one_kT + log(roach_g) + (1 | animal)"))) %>%
    mutate(one_kT_centered = one_kT - mean(one_kT))
  intercept_fit <- lmerTest::lmer(as.formula(paste0("log(", response, ") ~ one_kT_centered + log(roach_g) + (1 | animal)")),
                                  data = dat, REML = FALSE)
  slope_fit <- lmerTest::lmer(as.formula(paste0("log(", response, ") ~ one_kT_centered + log(roach_g) + (1 + one_kT_centered | animal)")),
                              data = dat, REML = FALSE, control = lme4::lmerControl(optimizer = "bobyqa"))
  intercept_ci <- confint(intercept_fit, parm = "one_kT_centered", method = "Wald")
  slope_ci     <- confint(slope_fit, parm = "one_kT_centered", method = "Wald")
  variance_components <- as.data.frame(lme4::VarCorr(slope_fit))
  likelihood_ratio <- anova(intercept_fit, slope_fit)
  tibble(response = response, n = nrow(dat), n_mice = n_distinct(dat$animal),
         E_random_intercept = -lme4::fixef(intercept_fit)[["one_kT_centered"]],
         E_ri_lower = -intercept_ci[1, 2], E_ri_upper = -intercept_ci[1, 1],
         E_random_slope = -lme4::fixef(slope_fit)[["one_kT_centered"]],
         E_rs_lower = -slope_ci[1, 2], E_rs_upper = -slope_ci[1, 1],
         sd_E_among_mice = with(variance_components, sdcor[grp == "animal" & var1 == "one_kT_centered" & is.na(var2)]),
         sd_intercept = with(variance_components, sdcor[grp == "animal" & var1 == "(Intercept)" & is.na(var2)]),
         sd_residual = with(variance_components, sdcor[grp == "Residual"]),
         singular_fit = lme4::isSingular(slope_fit),
         lrt_chisq = likelihood_ratio$Chisq[2], lrt_p = likelihood_ratio$`Pr(>Chisq)`[2])
}

# predict_band(): fitted line and 95% parametric bootstrap band of a mixed model
# over the observed temperature range, with red runner mass at its median
predict_band <- function(fit, data) {
  temp_seq <- seq(min(data$trial_temp), max(data$trial_temp), length.out = 100)
  newdata <- tibble(trial_temp = temp_seq, one_kT = one_kT(temp_seq))
  if ("roach_g" %in% all.vars(formula(fit))) newdata$roach_g <- median(data$roach_g, na.rm = TRUE)
  pred_fun <- function(m) predict(m, newdata = newdata, re.form = NA)
  boot <- lme4::bootMer(fit, FUN = pred_fun, nsim = n_boot, type = "parametric", use.u = TRUE)
  band <- t(apply(boot$t, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
  newdata %>% mutate(predict = exp(pred_fun(fit)), lower = exp(band[, 1]), upper = exp(band[, 2]))
}

# predict_band_trial(): as predict_band() over trial number, optionally by target temperature
predict_band_trial <- function(fit, data, trial_var, by_temp = FALSE) {
  trial_seq <- seq(min(data[[trial_var]]), max(data[[trial_var]]), length.out = 50)
  newdata <- if (by_temp) {
    tidyr::expand_grid(!!trial_var := trial_seq, targ_temperature = factor(sort(unique(data$targ_temperature)), levels = thermal_temps))
  } else tibble(!!trial_var := trial_seq)
  if ("roach_g" %in% all.vars(formula(fit))) newdata$roach_g <- median(data$roach_g, na.rm = TRUE)
  pred_fun <- function(m) predict(m, newdata = newdata, re.form = NA)
  boot <- lme4::bootMer(fit, FUN = pred_fun, nsim = n_boot, type = "parametric", use.u = TRUE)
  band <- t(apply(boot$t, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
  newdata %>% mutate(predict = exp(pred_fun(fit)), lower = exp(band[, 1]), upper = exp(band[, 2]))
}

# response_labels: variable names to labels and units
response_labels <- tibble::tribble(
  ~response,              ~label,                                     ~unit,
  "mouse_vel_q50",        "Mouse median speed",                       "cm s-1",
  "mouse_vel_max",        "Mouse maximum speed",                      "cm s-1",
  "mouse_acc_q50",        "Mouse median acceleration",                "cm s-2",
  "mouse_acc_max",        "Mouse maximum acceleration",               "cm s-2",
  "roach_vel_q50",        "Red runner median speed",                  "cm s-1",
  "roach_vel_max",        "Red runner maximum speed",                 "cm s-1",
  "roach_acc_q50",        "Red runner median acceleration",           "cm s-2",
  "roach_acc_max",        "Red runner maximum acceleration",          "cm s-2",
  "snout_roach_dist_q50", "Mouse-red runner distance (median)",       "cm",
  "strike_rate",          "Strike rate",                              "s-1",
  "strikes_n",            "Strikes per capture",                      "count",
  "elapsed_s",            "Time per capture",                         "s",
  "mouse_dist_travel",    "Mouse distance traveled per capture",      "cm",
  "roach_dist_travel",    "Red runner distance traveled per capture", "cm")

#--- 0.8 Plotting helpers (Parts 7-8) -------------------------------------------
temp_scale      <- c("14" = "#2c7bb6", "18" = "#abd9e9", "25" = "gray70", "30" = "#fdae61", "35" = "#d7191c")
temp_scale_dark <- c("14" = "#2c7bb6", "18" = "#abd9e9", "25" = "gray40", "30" = "#fdae61", "35" = "#d7191c")
ecto_col    <- "dodgerblue3"
endo_col    <- "firebrick"
temp_breaks <- c(10, 20, 30, 40)
temp_limits <- c(10, 40)

theme_plot <- function(size1 = 18, size2 = 14, ratio = 0.75) {
  theme(panel.grid = element_blank(), aspect.ratio = ratio,
        axis.text = element_text(size = size1, color = "black"),
        axis.ticks.length = unit(0.2, "cm"), axis.ticks = element_line(color = "black"),
        axis.title = element_text(size = size1),
        axis.title.y = element_text(margin = margin(r = 10)),
        axis.title.x = element_text(margin = margin(t = 10)),
        axis.title.x.top = element_text(margin = margin(b = 5)),
        plot.title = element_text(size = size1, hjust = 0.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
        panel.background = element_blank(), strip.background = element_blank(),
        legend.key = element_rect(fill = "transparent"),
        legend.title = element_text(size = size2), legend.text = element_text(size = size2 - 2),
        text = element_text(family = "Helvetica"))
}

# scale_x_onekT: reversed 1/kT axis with °C on top
scale_x_onekT <- scale_x_reverse(
  name = expression("1/kT (eV"^-1*")"), limits = c(41, 37), breaks = 37:41,
  sec.axis = sec_axis(~ 1 / (boltzmann_k * .) - 273.15, name = "Ambient Temperature (ºC)", breaks = temp_breaks))

# plot_temp(): trial points by target temperature, fitted line and band from
# predict_band() up to line_max, and a GAM smoother over all temperatures
plot_temp <- function(df, response, band, col, y_name, y_breaks, y_limits, line_max = fit_temp_max) {
  band <- band %>% dplyr::filter(trial_temp <= line_max)
  ggplot() +
    scale_x_onekT +
    scale_fill_manual(values = temp_scale) +
    scale_y_log10(name = y_name, limits = y_limits, breaks = y_breaks, labels = as.character(y_breaks)) +
    geom_point(data = df, aes(x = one_kT(trial_temp_plot), y = .data[[response]], fill = targ_temperature),
               color = "black", shape = 21, size = 2.25, stroke = 0.5, show.legend = FALSE) +
    geom_ribbon(data = band, aes(x = one_kT, ymin = lower, ymax = upper), fill = col, alpha = 0.25) +
    geom_line(data = band, aes(x = one_kT, y = predict), color = col, linewidth = 1.25) +
    stat_smooth(data = df, aes(x = one_kT, y = .data[[response]]), method = "gam", formula = y ~ s(x),
                color = col, linewidth = 1, linetype = "dashed", se = FALSE) +
    theme_plot()
}

# fitted_band(): mixed-model fit on a 14-30 °C set and its bootstrap band
fitted_band <- function(response, data, with_mass = TRUE) {
  model_formula <- as.formula(paste0("log(", response, ") ~ one_kT", if (with_mass) " + log(roach_g)", " + (1 | animal)"))
  dat <- clean_model_data(data, model_formula)
  predict_band(lmerTest::lmer(model_formula, data = dat), dat)
}

# E_label(): plotmath label "E = x, r2 = y" (two decimals) from a
# stats_thermal_sensitivity row
E_label <- function(ts, resp, ctx) {
  r <- dplyr::filter(ts, response == resp, context == ctx)
  sprintf("list(italic(E) == '%.2f', italic(r)^2 == '%.2f')", r$E, r$r2_marginal)
}

# E_ci_label(): plotmath label "E = x [lower, upper]" (two decimals)
E_ci_label <- function(E, lo, hi) sprintf("italic(E) == '%.2f'~'[%.2f, %.2f]'", E, lo, hi)

# add_label(): label at the upper left of a plot_temp() panel
add_label <- function(p, label, y) {
  p + annotate("text", x = 40.9, y = y, label = label, parse = TRUE, hjust = 0, vjust = 1, size = 5)
}

# save_figure(): writes a ggplot or patchwork figure to figures_dir when save_figures is TRUE
save_figure <- function(p, file, width, height) {
  if (!save_figures) return(invisible(NULL))
  dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
  ggplot2::ggsave(file.path(figures_dir, file), p, width = width, height = height, units = "in")
  cat("Wrote", file, "\n")
}

# plot_trial_init(): initial trials with fitted line and band from predict_band_trial()
plot_trial_init <- function(df, response, band, y_name, y_breaks, y_limits, x_name = "Initial Trial #") {
  ggplot() +
    geom_point(data = df, aes(x = trial_at_temp_init, y = .data[[response]]), color = "gray70",
               shape = 21, size = 1, stroke = 0.5) +
    geom_ribbon(data = band, aes(x = trial_at_temp_init, ymin = lower, ymax = upper), fill = "gray40", alpha = 0.25) +
    geom_line(data = band, aes(x = trial_at_temp_init, y = predict), color = "gray40", linewidth = 1) +
    scale_y_log10(name = y_name, limits = y_limits, breaks = y_breaks, labels = as.character(y_breaks)) +
    scale_x_continuous(name = x_name, breaks = c(0, 20, 40, 60)) +
    theme_plot(ratio = 0.5, size1 = 12)
}

# plot_trial_temp(): thermal trials by target temperature with fitted lines and bands
plot_trial_temp <- function(df, response, band, y_limits, x_name = "Thermal Trial #") {
  ggplot() +
    geom_point(data = df, aes(x = trial_at_temp, y = .data[[response]], color = targ_temperature),
               shape = 21, size = 1, stroke = 0.5, show.legend = FALSE) +
    scale_color_manual(values = temp_scale) +
    geom_ribbon(data = band, aes(x = trial_at_temp, ymin = lower, ymax = upper, fill = targ_temperature),
                alpha = 0.25, show.legend = FALSE) +
    scale_fill_manual(values = temp_scale) +
    ggnewscale::new_scale_color() +
    geom_line(data = band, aes(x = trial_at_temp, y = predict, color = targ_temperature),
              linewidth = 1, show.legend = FALSE) +
    scale_color_manual(values = temp_scale_dark) +
    scale_y_log10(name = NULL, limits = y_limits, labels = NULL) +
    scale_x_continuous(name = x_name, breaks = c(0, 20, 40, 60)) +
    theme_plot(ratio = 0.5, size1 = 12)
}

#--- 0.9 Setup report -----------------------------------------------------------
cat("Setup complete. Enabled modules:", paste(names(experim_run)[unlist(experim_run)], collapse = ", "), "\n")
cat("Per-trial tables:", experim_trial_source, "\n")


#==============================================================================#
# PART 1  FRAME-LEVEL CLEANING TO PER-TRIAL TABLES
# Each module reads one frame-level file, applies the cleaning steps, and
# writes per-trial medians and maxima as a trials_ sheet. Speeds and
# accelerations are converted from mm to cm.
#==============================================================================#

if (any(unlist(experim_run[c("clean_roach_solo", "clean_mouse_solo", "clean_hunt")]))) {
  locomotion <- locomotion_thresholds()
  cat("Non-locomotion thresholds (mm s-1, mm s-2):\n"); print(unlist(locomotion))
}

#--- 1.1 Solitary red runners ---------------------------------------------------
if (experim_run$clean_roach_solo) {
  roach_numeric <- c("trial_frame", "targ_temp", "temp_mean", "humd_mean", "roach_mass",
                     "roachcenter_x", "roachcenter_y", "roachcenter_disttravl", "roachcenter_vel", "roachcenter_acc",
                     "cockroachfront_disttravl", "cockroachback_disttravl", "cockroachfront_cockroachback_dist")
  roach_frames <- read_frames("roach_solo", c("date", "arena", "trial_daily", "keep", roach_numeric), roach_numeric)
  roach_frames <- roach_frames[keep == TRUE]
  roach_frames[, `:=`(date = parse_date(date), targ_temp = standardize_target(targ_temp))]
  roach_frames[, id := paste(date, arena, trial_daily, sep = "_")]
  setorder(roach_frames, id, trial_frame)
  
  clean_roach_frames(roach_frames, locomotion)
  roach_outlier_columns <- c("roachcenter_acc", "roachcenter_disttravl", "roachcenter_vel")
  na_outliers(roach_frames, roach_outlier_columns, "id", 3)
  na_outliers(roach_frames, roach_outlier_columns, "targ_temp", 6)
  
  # rebuilt_roach_solo: one row per solitary red runner trial
  rebuilt_roach_solo <- roach_frames[, .(
    date = first(date), arena = first(arena), trial_daily = first(trial_daily), targ_temp = first(targ_temp),
    temp_mean = first(temp_mean), humd_mean = first(humd_mean), roach_g = mean(roach_mass),
    roach_vel_q50 = q50(roachcenter_vel) / mm_per_cm, roach_vel_max = max_or_na(roachcenter_vel) / mm_per_cm,
    roach_acc_q50 = q50(roachcenter_acc) / mm_per_cm, roach_acc_max = max_or_na(roachcenter_acc) / mm_per_cm,
    roach_dist_travel = sum(roachcenter_disttravl, na.rm = TRUE) / mm_per_cm), by = id] %>%
    as_tibble() %>%
    add_trial_temp()
  
  write_experim_sheet("trials_roach_solo", rebuilt_roach_solo)
  rm(roach_frames); gc()
}

#--- 1.2 Solitary mice (before red runner introduction) -------------------------
if (experim_run$clean_mouse_solo) {
  mouse_numeric <- c("trial_frame", "targ_temp", "temp_mean", "humd_mean",
                     "spine_vel", "spine_acc", "spine_disttravl", "spine_x", "spine_y")
  mouse_frames <- read_frames("mouse_solo", c("date", "areanum", "animal", "trial_daily", mouse_numeric), mouse_numeric)
  setnames(mouse_frames, "areanum", "arena")
  mouse_frames[, `:=`(date = parse_date(date), targ_temp = standardize_target(targ_temp))]
  mouse_frames[, id := paste(date, arena, trial_daily, sep = "_")]
  setorder(mouse_frames, id, trial_frame)
  
  clean_mouse_frames(mouse_frames, locomotion, c("spine_acc", "spine_disttravl", "spine_x", "spine_y"))
  mouse_outlier_columns <- c("spine_acc", "spine_disttravl", "spine_vel")
  na_outliers(mouse_frames, mouse_outlier_columns, "id", 3)
  na_outliers(mouse_frames, mouse_outlier_columns, "targ_temp", 6)
  
  # rebuilt_mouse_solo: one row per solitary mouse trial
  rebuilt_mouse_solo <- mouse_frames[, .(
    date = first(date), arena = first(arena), animal = first(animal), trial_daily = first(trial_daily),
    targ_temp = first(targ_temp), temp_mean = first(temp_mean), humd_mean = first(humd_mean),
    mouse_vel_q50 = q50(spine_vel) / mm_per_cm, mouse_vel_max = max_or_na(spine_vel) / mm_per_cm,
    mouse_acc_q50 = q50(spine_acc) / mm_per_cm, mouse_acc_max = max_or_na(spine_acc) / mm_per_cm,
    mouse_dist_travel = sum(spine_disttravl, na.rm = TRUE) / mm_per_cm), by = id] %>%
    as_tibble() %>%
    add_stage() %>%
    add_trial_temp()
  
  write_experim_sheet("trials_mouse_solo", rebuilt_mouse_solo)
  rm(mouse_frames); gc()
}

#--- 1.3 Hunts ------------------------------------------------------------------
if (experim_run$clean_hunt) {
  hunt_numeric <- c("trial_frame", "targ_temp", "temp_mean", "humd_mean", "roach_g",
                    "day_since_first_cap", "days_at_temp", "week_day",
                    "spine_vel", "spine_acc", "spine_disttravl", "spine_x", "snout_x", "snout_y",
                    "roachcenter_x", "roachcenter_y", "roachcenter_disttravl", "roachcenter_vel", "roachcenter_acc",
                    "cockroachfront_disttravl", "cockroachback_disttravl", "cockroachfront_cockroachback_dist",
                    "snout_roachcenter_dist")
  hunt_frames <- read_frames("hunt", c("date", "areanum", "animal", "trial_daily", "keep", "elapsed_cap", hunt_numeric), hunt_numeric)
  setnames(hunt_frames, "areanum", "arena")
  hunt_frames <- hunt_frames[keep == TRUE]
  hunt_frames[, `:=`(date = parse_date(date), targ_temp = standardize_target(targ_temp),
                     elapsed_s = to_seconds(elapsed_cap))]
  hunt_frames[, id := paste(date, arena, trial_daily, sep = "_")]
  setorder(hunt_frames, id, trial_frame)
  
  # Example hunt (Fig. S9): positions, distance and speeds before cleaning
  example_frames <- hunt_frames[animal == example_hunt$animal & date == example_hunt$date &
                                  trial_daily == example_hunt$trial_daily,
                                .(id, trial_frame, elapsed_sec = trial_frame / frames_per_s,
                                  snout_x, snout_y, roachcenter_x, roachcenter_y,
                                  snout_roachcenter_dist, spine_vel, roachcenter_vel)]
  
  clean_roach_frames(hunt_frames, locomotion)
  clean_mouse_frames(hunt_frames, locomotion, c("spine_acc", "spine_disttravl"))
  roach_outlier_columns <- c("roachcenter_vel", "roachcenter_disttravl", "roachcenter_acc", "roachcenter_x", "roachcenter_y")
  mouse_outlier_columns <- c("spine_vel", "spine_acc", "spine_disttravl", "snout_x", "snout_y")
  na_outliers(hunt_frames, roach_outlier_columns, "id", 3)
  na_outliers(hunt_frames, mouse_outlier_columns, "id", 3)
  na_outliers(hunt_frames, roach_outlier_columns, "targ_temp", 6)
  na_outliers(hunt_frames, mouse_outlier_columns, "targ_temp", 6)
  
  # Strikes: runs of >= strike_min_frames with the red runner center untracked
  hunt_frames[, strike_run := na_runs(roachcenter_x, strike_min_frames), by = id]
  
  # Example hunt strike frames, from the cleaned track
  example_frames <- merge(example_frames, hunt_frames[id %in% example_frames$id, .(id, trial_frame, strike = strike_run > 0)],
                          by = c("id", "trial_frame"))
  
  # Per-trial medians, maxima and totals
  hunt_per_trial <- hunt_frames[, .(
    date = first(date), arena = first(arena), trial_daily = first(trial_daily), targ_temp = first(targ_temp),
    day_since_first_cap = first(day_since_first_cap), week_day = first(week_day), days_at_temp = first(days_at_temp),
    temp_mean = first(temp_mean), humd_mean = first(humd_mean), roach_g = first(roach_g), elapsed_s = first(elapsed_s),
    roach_vel_q50 = q50(roachcenter_vel) / mm_per_cm, roach_vel_max = max_or_na(roachcenter_vel) / mm_per_cm,
    roach_acc_q50 = q50(roachcenter_acc) / mm_per_cm, roach_acc_max = max_or_na(roachcenter_acc) / mm_per_cm,
    roach_dist_travel = sum(roachcenter_disttravl, na.rm = TRUE) / mm_per_cm,
    mouse_vel_q50 = q50(spine_vel) / mm_per_cm, mouse_vel_max = max_or_na(spine_vel) / mm_per_cm,
    mouse_acc_q50 = q50(spine_acc) / mm_per_cm, mouse_acc_max = max_or_na(spine_acc) / mm_per_cm,
    mouse_dist_travel = sum(spine_disttravl, na.rm = TRUE) / mm_per_cm,
    snout_roach_dist_q50 = q50(snout_roachcenter_dist) / mm_per_cm,
    strikes_n = max(strike_run),
    move_count_roach = sum(is.finite(roachcenter_vel)), move_count_mouse = sum(is.finite(spine_vel))), by = id]
  
  # Animal, sex and chamber by arena
  arena_animals <- tibble::tribble(
    ~arena, ~animal, ~sex, ~chamber,
    "1A", "jmg1", "F", "A",  "1B", "jmg2", "F", "A",  "1C", "jmg3", "F", "A",  "1D", "jmg4", "M", "A",
    "2A", "jmg5", "M", "B",  "2B", "jmg6", "M", "B",  "2C", "jmg7", "F", "B",  "2D", "jmg8", "F", "B")
  
  mouse_weight <- read_trial_table("mouse_weight") %>%
    transmute(date = parse_date(date), animal, mouse_g = mass_g)
  trial_numbers <- read_trial_table("trial_at_temp") %>% dplyr::select(id2, trial_at_temp_init, trial_at_temp)
  trial_metadata <- read_trial_table("metadata") %>%
    dplyr::select(id, keep_scored = keep, mismatch, mismatch_trial, vid_review, person_scorer, person_trial)
  
  # rebuilt_hunt: one row per hunt; red runner locomotion requires >= 10 moving frames
  rebuilt_hunt <- as_tibble(hunt_per_trial) %>%
    mutate(across(where(is.numeric), ~ ifelse(is.infinite(.x), NA_real_, .x))) %>%
    mutate(across(c(roach_vel_q50, roach_vel_max, roach_acc_q50, roach_acc_max, roach_dist_travel),
                  ~ if_else(move_count_roach < 10, NA_real_, .x))) %>%
    left_join(arena_animals, by = "arena") %>%
    mutate(id2 = paste(date, animal, trial_daily, sep = "_")) %>%
    add_stage() %>%
    add_trial_temp() %>%
    left_join(mouse_weight, by = c("date", "animal")) %>%
    left_join(trial_numbers, by = "id2") %>%
    left_join(trial_metadata, by = "id") %>%
    mutate(strike_rate = strikes_n / elapsed_s)
  
  write_experim_sheet("trials_hunt", rebuilt_hunt)
  write_experim_sheet("trials_example_hunt", as_tibble(example_frames))
  rm(hunt_frames, hunt_per_trial); gc()
  experim_trial_source <- "rebuilt"
}


#==============================================================================#
# PART 2  ANALYSIS TRIAL SETS
# Per-trial tables from the source set in 0.3. Hunts flagged on video review
# are excluded. Thermal trials pool both thermal phases.
#==============================================================================#

analysis_modules <- c("model_selection", "phase_check", "thermal_sensitivity",
                      "hot_cold", "training", "modeled_means", "per_mouse", "counts",
                      "fig_main", "fig_supp", "manuscript_values")

if (any(unlist(experim_run[analysis_modules]))) {
  
  # load_trials(): per-trial table from this session's Part 1, the trials_
  # sheet, or the earlier table in Experim_data/
  load_trials <- function(name) {
    session_object <- paste0("rebuilt_", name)
    if (experim_trial_source == "rebuilt") {
      if (exists(session_object)) return(get(session_object))
      return(read_experim_sheet(paste0("trials_", name)))
    }
    read_trial_table(name)
  }
  
  # prepare_trials(): nominal target temperature levels as factor, stage labels
  prepare_trials <- function(df) {
    df %>% mutate(date = parse_date(date), targ_temp = standardize_target(targ_temp),
                  targ_temperature = factor(targ_temp, levels = thermal_temps))
  }
  
  # roach_solo_trials, mouse_solo_trials, hunt_trials: all usable trials
  roach_solo_trials <- load_trials("roach_solo") %>% prepare_trials()
  mouse_solo_trials <- load_trials("mouse_solo") %>% prepare_trials()
  hunt_trials       <- load_trials("hunt") %>% prepare_trials()
  
  # Hunts kept at scoring (metadata.csv) and not flagged on video review
  if (!"keep_scored" %in% names(hunt_trials)) {
    hunt_trials <- hunt_trials %>% dplyr::select(-any_of("keep_scored")) %>%
      left_join(read_trial_table("metadata") %>% dplyr::select(id, keep_scored = keep), by = "id")
  }
  hunt_exclusions <- tibble(
    reason = c("not kept at scoring", "flagged on video review"),
    n = c(sum(!hunt_trials$keep_scored %in% TRUE), sum(hunt_trials$keep_scored %in% TRUE & !is.na(hunt_trials$vid_review))))
  cat("Hunts excluded from analysis sets:\n"); print(hunt_exclusions)
  hunt_trials <- hunt_trials %>%
    dplyr::filter(keep_scored %in% TRUE, is.na(vid_review)) %>%
    mutate(hot_cold = case_when(targ_temp %in% cold_temps ~ "cold", targ_temp %in% hot_temps ~ "hot", TRUE ~ "room"),
           phase = factor(stage, levels = c("weekly_thermal", "daily_thermal")))
  
  # Analysis sets
  roach_solo_fit     <- roach_solo_trials %>% dplyr::filter(targ_temp <= fit_temp_max)             # solitary red runners, E fits
  mouse_solo_thermal <- mouse_solo_trials %>% dplyr::filter(stage2 == "thermal_trials", !animal %in% excluded_mice)
  mouse_solo_fit     <- mouse_solo_thermal %>% dplyr::filter(targ_temp <= fit_temp_max)            # solitary mice, E fits
  hunt_initial       <- hunt_trials %>% dplyr::filter(stage2 == "initial_trials")                  # initial trials, all mice
  hunt_thermal       <- hunt_trials %>% dplyr::filter(stage2 == "thermal_trials", !animal %in% excluded_mice)
  hunt_fit           <- hunt_thermal %>% dplyr::filter(targ_temp <= fit_temp_max)                  # hunts, E fits
  
  analysis_set_sizes <- tibble(
    set = c("roach_solo_fit", "mouse_solo_thermal", "mouse_solo_fit", "hunt_initial", "hunt_thermal", "hunt_fit"),
    description = c("Solitary red runners, 14-30 °C", "Solitary mice, thermal trials, 14-35 °C",
                    "Solitary mice, thermal trials, 14-30 °C", "Hunts, initial trials (25 °C)",
                    "Hunts, thermal trials, 14-35 °C", "Hunts, thermal trials, 14-30 °C"),
    n_trials = c(nrow(roach_solo_fit), nrow(mouse_solo_thermal), nrow(mouse_solo_fit),
                 nrow(hunt_initial), nrow(hunt_thermal), nrow(hunt_fit)),
    n_mice = c(NA, n_distinct(mouse_solo_thermal$animal), n_distinct(mouse_solo_fit$animal),
               n_distinct(hunt_initial$animal), n_distinct(hunt_thermal$animal), n_distinct(hunt_fit$animal)))
  cat("\n===== Analysis sets (", experim_trial_source, " per-trial tables) =====\n", sep = "")
  print(analysis_set_sizes, width = Inf)
}


#==============================================================================#
# PART 3  MODEL SELECTION AND THERMAL-PHASE COMPARISON
#==============================================================================#

#--- 3.1 Model selection --------------------------------------------------------
# Candidate fixed effects: 1/kT, trial of day, days at temperature, red runner
# mass, mouse mass, mouse sex. Candidate random intercepts: mouse, scorer,
# experimenter, chamber. Fixed effects compared by AICc (MuMIn::dredge, ML
# fits); random and fixed terms by backward elimination (lmerTest::step).
if (experim_run$model_selection) {
  selection_responses <- c("elapsed_s", "strikes_n", "roach_vel_q50")
  selection_data <- hunt_fit %>%
    dplyr::filter(if_all(c(all_of(selection_responses), one_kT, trial_daily, days_at_temp, roach_g, mouse_g,
                           sex, animal, person_scorer, person_trial, chamber), ~ !is.na(.x)),
                  if_all(all_of(selection_responses), ~ .x > 0))
  
  selection_aicc <- list(); selection_step <- list()
  for (response in selection_responses) {
    full_formula <- as.formula(paste0("log(", response, ") ~ one_kT + trial_daily + days_at_temp + log(roach_g) + log(mouse_g) + sex",
                                      " + (1 | animal) + (1 | person_scorer) + (1 | person_trial) + (1 | chamber)"))
    fit_ml <- lmerTest::lmer(full_formula, data = selection_data, REML = FALSE, na.action = na.fail)
    selection_aicc[[response]] <- as.data.frame(MuMIn::dredge(fit_ml, rank = "AICc")) %>%
      head(10) %>% as_tibble() %>% mutate(response = response, .before = 1)
    step_result <- lmerTest::step(lmerTest::lmer(full_formula, data = selection_data))
    selection_step[[response]] <- bind_rows(
      as.data.frame(step_result$random) %>% rownames_to_column("term") %>% mutate(table = "random"),
      as.data.frame(step_result$fixed) %>% rownames_to_column("term") %>% mutate(table = "fixed")) %>%
      as_tibble() %>% mutate(response = response, .before = 1)
  }
  write_experim_sheet("stats_model_selection_aicc", bind_rows(selection_aicc))
  write_experim_sheet("stats_model_selection_step", bind_rows(selection_step))
}

#--- 3.2 Thermal-phase comparison -----------------------------------------------
# For each response: E within each thermal phase and pooled; the change in
# response from 14 to 30 °C implied by the pooled E; and, from
# log(response) ~ centered 1/kT * phase + log(red runner mass) + (1 | mouse),
# the phase 2 / phase 1 ratio at the mean trial temperature and the phase
# difference in E (phase 2 minus phase 1), each with 95% Wald CI
if (experim_run$phase_check) {
  phase_responses <- c("elapsed_s", "strikes_n", "mouse_dist_travel", "roach_dist_travel",
                       "snout_roach_dist_q50", "strike_rate", "mouse_vel_q50", "roach_vel_q50")
  phase_comparison <- purrr::map_dfr(phase_responses, function(response) {
    model_formula <- as.formula(paste0("log(", response, ") ~ one_kT + log(roach_g) + (1 | animal)"))
    by_phase <- purrr::map_dfr(levels(hunt_fit$phase), function(p)
      fit_slope(model_formula, dplyr::filter(hunt_fit, phase == p), response, p))
    pooled <- fit_slope(model_formula, hunt_fit, response, "pooled")
    dat <- clean_model_data(hunt_fit, model_formula) %>% mutate(one_kT_centered = one_kT - mean(one_kT))
    interaction_fit <- lmerTest::lmer(as.formula(paste0("log(", response, ") ~ one_kT_centered * phase + log(roach_g) + (1 | animal)")), data = dat)
    coefs <- summary(interaction_fit)$coefficients
    ci <- confint(interaction_fit, method = "Wald")
    tibble(response = response,
           E_phase1 = by_phase$E[1], E_phase1_lower = by_phase$E_lower[1], E_phase1_upper = by_phase$E_upper[1], n_phase1 = by_phase$n[1],
           E_phase2 = by_phase$E[2], E_phase2_lower = by_phase$E_lower[2], E_phase2_upper = by_phase$E_upper[2], n_phase2 = by_phase$n[2],
           E_pooled = pooled$E, n_pooled = pooled$n,
           ratio_30_to_14 = exp(pooled$E * (one_kT(14) - one_kT(30))),
           phase2_to_phase1_ratio = exp(coefs["phasedaily_thermal", "Estimate"]),
           ratio_lower = exp(ci["phasedaily_thermal", 1]), ratio_upper = exp(ci["phasedaily_thermal", 2]),
           ratio_p = coefs["phasedaily_thermal", "Pr(>|t|)"],
           delta_E = -coefs["one_kT_centered:phasedaily_thermal", "Estimate"],
           delta_E_lower = -ci["one_kT_centered:phasedaily_thermal", 2],
           delta_E_upper = -ci["one_kT_centered:phasedaily_thermal", 1],
           delta_E_p = coefs["one_kT_centered:phasedaily_thermal", "Pr(>|t|)"])
  }) %>% left_join(response_labels, by = "response")
  cat("\n===== Thermal-phase comparison =====\n"); print(phase_comparison, width = Inf)
  write_experim_sheet("stats_phase_comparison", phase_comparison)
}

#==============================================================================#
# PART 4  THERMAL SENSITIVITY (E)
#==============================================================================#

#--- 4.1 Locomotion, pursuit and capture (Table S4) -----------------------------
# Solitary red runners: lm, log(response) ~ 1/kT + log(red runner mass)
# Solitary mice:        lmer, log(response) ~ 1/kT + (1 | mouse)
# Hunts:                lmer, log(response) ~ 1/kT + log(red runner mass) + (1 | mouse)
# All fits 14-30 °C; hunts and solitary mice pool both thermal phases.
if (experim_run$thermal_sensitivity) {
  isolation_roach <- c("roach_vel_q50", "roach_vel_max", "roach_acc_q50", "roach_acc_max")
  isolation_mouse <- c("mouse_vel_q50", "mouse_vel_max", "mouse_acc_q50", "mouse_acc_max")
  pursuit_capture <- c("roach_vel_q50", "roach_vel_max", "roach_acc_q50", "roach_acc_max",
                       "mouse_vel_q50", "mouse_vel_max", "mouse_acc_q50", "mouse_acc_max",
                       "snout_roach_dist_q50", "strikes_n", "strike_rate", "elapsed_s",
                       "roach_dist_travel", "mouse_dist_travel")
  
  thermal_sensitivity <- bind_rows(
    purrr::map_dfr(isolation_roach, ~ fit_slope(as.formula(paste0("log(", .x, ") ~ one_kT + log(roach_g)")),
                                                roach_solo_fit, .x, "isolation")),
    purrr::map_dfr(isolation_mouse, ~ fit_slope(as.formula(paste0("log(", .x, ") ~ one_kT + (1 | animal)")),
                                                mouse_solo_fit, .x, "isolation")),
    purrr::map_dfr(pursuit_capture, ~ fit_slope(as.formula(paste0("log(", .x, ") ~ one_kT + log(roach_g) + (1 | animal)")),
                                                hunt_fit, .x, "pursuit"))) %>%
    left_join(response_labels, by = "response")
  
  # Rows reported in Table S4
  table_s4_rows <- tibble::tribble(
    ~response,              ~context,
    "roach_vel_q50",        "isolation",
    "mouse_vel_q50",        "isolation",
    "roach_vel_max",        "isolation",
    "mouse_vel_max",        "isolation",
    "roach_vel_q50",        "pursuit",
    "mouse_vel_q50",        "pursuit",
    "roach_vel_max",        "pursuit",
    "mouse_vel_max",        "pursuit",
    "snout_roach_dist_q50", "pursuit",
    "strikes_n",            "pursuit",
    "strike_rate",          "pursuit",
    "elapsed_s",            "pursuit",
    "roach_dist_travel",    "pursuit",
    "mouse_dist_travel",    "pursuit")
  
  cat("\n===== Thermal sensitivity (Table S4 rows) =====\n")
  print(thermal_sensitivity %>% dplyr::semi_join(table_s4_rows, by = c("response", "context")) %>%
          dplyr::select(context, label, E, E_lower, E_upper, r2_marginal, r2_conditional, n),
        n = Inf, width = Inf)
  write_experim_sheet("stats_thermal_sensitivity", thermal_sensitivity)
  
  # Predicted range of capture-time E: red runner minus mouse E of speed in
  # isolation, from median speed (lower bound) and maximum speed (upper
  # bound); reported in stats_manuscript_values
  isolation_E <- function(r) thermal_sensitivity$E[thermal_sensitivity$response == r & thermal_sensitivity$context == "isolation"]
  cat("\n===== Predicted range of capture-time E (median to maximum speed) =====\n")
  print(c(median_speed  = isolation_E("roach_vel_q50") - isolation_E("mouse_vel_q50"),
          maximum_speed = isolation_E("roach_vel_max") - isolation_E("mouse_vel_max")))
}


#==============================================================================#
# PART 5  HOT-COLD CONTRASTS, TRAINING REGRESSIONS, MODELED MEANS
#==============================================================================#

#--- 5.1 Hot versus cold contrasts (Fig. 5, right column) -----------------------
# Hot: 30 and 35 °C; cold: 14 and 18 °C. For each response,
# log(response) ~ trial at temperature * regime + log(red runner mass) + (1 | mouse);
# the hot - cold difference of marginal means (log scale) from emmeans.
if (experim_run$hot_cold) {
  hot_cold_responses <- c("snout_roach_dist_q50", "mouse_vel_q50", "strike_rate",
                          "strikes_n", "elapsed_s", "mouse_dist_travel")
  hot_cold_contrasts <- purrr::map_dfr(hot_cold_responses, function(response) {
    model_formula <- as.formula(paste0("log(", response, ") ~ trial_at_temp * hot_cold + log(roach_g) + (1 | animal)"))
    dat <- hunt_thermal %>% dplyr::filter(hot_cold %in% c("hot", "cold")) %>% clean_model_data(model_formula)
    fit <- lmerTest::lmer(model_formula, data = dat)
    means <- suppressMessages(emmeans::emmeans(fit, ~ hot_cold, data = dat))
    contrast_row <- summary(emmeans::contrast(means, method = list("hot - cold" = c(-1, 1))), infer = c(TRUE, TRUE))
    tibble(response = response,
           log_difference = contrast_row$estimate, lower = contrast_row$lower.CL, upper = contrast_row$upper.CL,
           hot_to_cold_ratio = exp(contrast_row$estimate),
           t = contrast_row$t.ratio, df = round(contrast_row$df), p = contrast_row$p.value,
           n_hot = sum(dat$hot_cold == "hot"), n_cold = sum(dat$hot_cold == "cold"),
           n_mice = n_distinct(dat$animal))
  }) %>% left_join(response_labels, by = "response")
  cat("\n===== Hot versus cold contrasts =====\n"); print(hot_cold_contrasts, width = Inf)
  write_experim_sheet("stats_hot_cold", hot_cold_contrasts)
}

#--- 5.2 Initial trials (Fig. 5, left column) -----------------------------------
# Change per trial during initial training at 25 °C, all eight mice:
# log(response) ~ trial number + log(red runner mass) + (1 | mouse)
if (experim_run$training) {
  training_responses <- c("snout_roach_dist_q50", "mouse_vel_q50", "strike_rate",
                          "strikes_n", "elapsed_s", "mouse_dist_travel")
  training_regressions <- purrr::map_dfr(training_responses, function(response) {
    model_formula <- as.formula(paste0("log(", response, ") ~ trial_at_temp_init + log(roach_g) + (1 | animal)"))
    dat <- clean_model_data(hunt_initial, model_formula)
    fit <- lmerTest::lmer(model_formula, data = dat)
    coefs <- summary(fit)$coefficients
    ci <- confint(fit, parm = "trial_at_temp_init", method = "Wald")
    r2 <- performance::r2_nakagawa(fit)
    tibble(response = response,
           slope_per_trial = coefs["trial_at_temp_init", "Estimate"], lower = ci[1, 1], upper = ci[1, 2],
           t = coefs["trial_at_temp_init", "t value"], df = round(coefs["trial_at_temp_init", "df"]),
           p = coefs["trial_at_temp_init", "Pr(>|t|)"],
           r2_marginal = r2$R2_marginal, r2_conditional = r2$R2_conditional,
           n = nrow(dat), n_mice = n_distinct(dat$animal))
  }) %>% left_join(response_labels, by = "response")
  
  # Capture time at the first and last initial trial, from the fitted line
  capture_fit <- lmerTest::lmer(log(elapsed_s) ~ trial_at_temp_init + log(roach_g) + (1 | animal),
                                data = clean_model_data(hunt_initial, log(elapsed_s) ~ trial_at_temp_init + log(roach_g) + (1 | animal)))
  training_endpoints <- tibble(trial_at_temp_init = range(hunt_initial$trial_at_temp_init, na.rm = TRUE),
                               roach_g = median(hunt_initial$roach_g, na.rm = TRUE))
  training_endpoints$capture_time_s <- exp(predict(capture_fit, newdata = training_endpoints, re.form = NA))
  
  # Capture time by training day, all eight mice: arithmetic and geometric means
  training_days <- hunt_initial %>% dplyr::filter(is.finite(elapsed_s), elapsed_s > 0) %>%
    group_by(day_since_first_cap) %>%
    summarize(n_trials = n(), n_mice = n_distinct(animal),
              mean_capture_s = mean(elapsed_s), geomean_capture_s = exp(mean(log(elapsed_s))),
              median_capture_s = median(elapsed_s), .groups = "drop")
  
  cat("\n===== Initial-trial regressions =====\n"); print(training_regressions, width = Inf)
  cat("\n===== Capture time at first and last initial trial =====\n"); print(training_endpoints)
  cat("\n===== Capture time by training day =====\n"); print(training_days, n = Inf)
  write_experim_sheet("stats_training", training_regressions)
  write_experim_sheet("stats_training_endpoints", training_endpoints)
  write_experim_sheet("stats_training_days", training_days)
}

#--- 5.3 Modeled means and fold changes -----------------------------------------
# Marginal means from log(response) ~ 1/kT + log(red runner mass) + (1 | mouse),
# back-transformed; strike interval = 1 / strike rate. Fold changes from
# 14 to 30 °C and 14 to 35 °C compare marginal means fitted within each target
# temperature.
if (experim_run$modeled_means) {
  modeled_mean <- function(response, data, transform = exp) {
    model_formula <- as.formula(paste0("log(", response, ") ~ one_kT + log(roach_g) + (1 | animal)"))
    dat <- clean_model_data(data, model_formula)
    fit <- lmerTest::lmer(model_formula, data = dat)
    emm <- summary(emmeans::emmeans(fit, ~ 1, data = dat))
    bounds <- sort(transform(c(emm$lower.CL, emm$upper.CL)))
    tibble(mean = transform(emm$emmean), lower = bounds[1], upper = bounds[2], n = nrow(dat))
  }
  modeled_means <- bind_rows(
    modeled_mean("snout_roach_dist_q50", hunt_fit) %>% mutate(quantity = "Mouse-red runner distance (cm)", .before = 1),
    modeled_mean("strike_rate", hunt_fit, transform = function(x) 1 / exp(x)) %>% mutate(quantity = "Strike interval (s)", .before = 1))
  
  fold_change <- function(response, temp_low, temp_high) {
    low  <- modeled_mean(response, dplyr::filter(hunt_thermal, targ_temp == temp_low))
    high <- modeled_mean(response, dplyr::filter(hunt_thermal, targ_temp == temp_high))
    tibble(response = response, temp_low = temp_low, temp_high = temp_high,
           mean_low = low$mean, mean_high = high$mean, fold_change = high$mean / low$mean,
           n_low = low$n, n_high = high$n)
  }
  fold_responses <- c("strikes_n", "elapsed_s", "mouse_dist_travel")
  fold_changes <- bind_rows(
    purrr::map_dfr(fold_responses, ~ fold_change(.x, 14, 30)),
    purrr::map_dfr(fold_responses, ~ fold_change(.x, 14, 35))) %>%
    left_join(response_labels, by = "response")
  
  cat("\n===== Modeled means =====\n"); print(modeled_means)
  cat("\n===== Fold changes =====\n"); print(fold_changes, width = Inf)
  write_experim_sheet("stats_modeled_means", modeled_means)
  write_experim_sheet("stats_fold_changes", fold_changes)
}


#==============================================================================#
# PART 6  PER-MOUSE ESTIMATES, BODY TEMPERATURE, THRESHOLDS, COUNTS
#==============================================================================#

#--- 6.1 Per-mouse thermal sensitivity of capture time (Fig. S11) ---------------
# per_mouse_E: E of capture time fitted separately for each mouse.
# random_slope: among-mouse variation in E of capture time and strikes per
# capture, from mixed models with a random slope on 1/kT per mouse
# (fit_random_slope(), 14-30 °C)
if (experim_run$per_mouse) {
  per_mouse_E <- purrr::map_dfr(sort(unique(hunt_fit$animal)), function(mouse) {
    m <- fit_capture_by_mouse(dplyr::filter(hunt_fit, animal == mouse))
    ci <- confint(m$fit, parm = "one_kT")
    tibble(animal = mouse, E = -coef(m$fit)[["one_kT"]], E_lower = -ci[1, 2], E_upper = -ci[1, 1],
           r2 = summary(m$fit)$r.squared, n = nrow(m$data))
  })
  cat("\n===== Per-mouse E of capture time =====\n"); print(per_mouse_E)
  write_experim_sheet("stats_per_mouse", per_mouse_E)
  
  random_slope <- purrr::map_dfr(c("elapsed_s", "strikes_n"), ~ fit_random_slope(.x, hunt_fit)) %>%
    left_join(response_labels, by = "response")
  cat("\n===== Among-mouse variation in E (random slopes) =====\n"); print(random_slope, width = Inf)
  write_experim_sheet("stats_random_slope", random_slope)
}

#--- 6.2 Body temperature ------------------------------------------------------
# Body temperature on ambient temperature for mice (brain) and red runners
# (abdomen), with sample sizes by target temperature
if (experim_run$body_temperature) {
  body_temps <- read_trial_table("body_temps") %>%
    mutate(ambient_target = thermal_temps[sapply(ambient, function(a) which.min(abs(thermal_temps - a)))])
  body_temp_fits <- purrr::map_dfr(c("mouse", "roach"), function(sp) {
    dat <- dplyr::filter(body_temps, species == sp)
    fit <- lm(body_temp ~ ambient, data = dat)
    tibble(species = sp, slope = coef(fit)[["ambient"]], intercept = coef(fit)[["(Intercept)"]],
           r2 = summary(fit)$r.squared, p = summary(fit)$coefficients["ambient", "Pr(>|t|)"], n = nrow(dat),
           mean_body_temp = mean(dat$body_temp), sd_body_temp = sd(dat$body_temp),
           mean_body_minus_ambient = mean(dat$body_temp - dat$ambient))
  })
  body_temp_counts <- body_temps %>% group_by(species, ambient_target) %>%
    summarize(n = n(), mean_ambient = mean(ambient), mean_body_temp = mean(body_temp), .groups = "drop")
  cat("\n===== Body temperature regressions =====\n"); print(body_temp_fits, width = Inf)
  cat("\n===== Body temperature sample sizes =====\n"); print(body_temp_counts)
  write_experim_sheet("stats_body_temperature", body_temp_fits)
  write_experim_sheet("stats_body_temperature_n", body_temp_counts)
}

#--- 6.3 Non-locomotion thresholds ----------------------------------------------
if (experim_run$thresholds) {
  no_loco <- read_trial_table("no_locomotion")
  threshold_table <- tibble(
    animal = c("mouse", "mouse", "red runner", "red runner"),
    quantity = c("speed", "acceleration", "speed", "acceleration"),
    unit_mm = c("mm s-1", "mm s-2", "mm s-1", "mm s-2"),
    threshold_mm = unlist(locomotion_thresholds()),
    n_observations = c(sum(!is.na(no_loco$mouse_speed)), sum(!is.na(no_loco$mouse_acc)),
                       sum(!is.na(no_loco$roach_speed)), sum(!is.na(no_loco$roach_acc)))) %>%
    mutate(threshold_cm = threshold_mm / mm_per_cm)
  cat("\n===== Non-locomotion thresholds (95th percentile) =====\n"); print(threshold_table)
  write_experim_sheet("stats_thresholds", threshold_table)
}

#--- 6.4 Trial counts -----------------------------------------------------------
# Predation trials scored, excluded and analyzed. Counts cover the initial
# trials (all mice) and the thermal trials (mice in excluded_mice removed);
# trials run after the thermal phases are not part of this analysis and are
# not counted.
if (experim_run$counts) {
  # scored_trials: scored predation trials in the initial and thermal stages
  scored_trials <- read_trial_table("metadata") %>%
    dplyr::filter(!is.na(keep)) %>%
    mutate(date = parse_date(date)) %>%
    add_stage() %>%
    dplyr::filter(stage2 == "initial_trials" | (stage2 == "thermal_trials" & !animal %in% excluded_mice))
  n_scored   <- nrow(scored_trials)
  n_excluded <- sum(!scored_trials$keep)
  n_flagged  <- sum(scored_trials$keep & !is.na(scored_trials$vid_review))
  n_analyzed <- nrow(hunt_initial) + nrow(hunt_thermal)
  
  trial_counts <- tibble::tribble(
    ~quantity, ~n,
    "Predation trials scored (initial and thermal trials)",   n_scored,
    "Predation trials excluded at scoring",                   n_excluded,
    "Predation trials excluded on video review",              n_flagged,
    "Predation trials analyzed (initial and thermal trials)", n_analyzed,
    "Solitary red runner trials, 14-35 °C",                   nrow(roach_solo_trials)) %>%
    bind_rows(analysis_set_sizes %>% transmute(quantity = paste0("Analysis set: ", description), n = n_trials)) %>%
    mutate(percent_of_scored = if_else(grepl("excluded", quantity), round(100 * n / n_scored, 2), NA_real_))
  cat("\n===== Trial counts =====\n"); print(trial_counts, n = Inf, width = Inf)
  write_experim_sheet("stats_trial_counts", trial_counts)
}


#==============================================================================#
# PART 7  MAIN FIGURES
# Figures are written to figures_dir when save_figures is TRUE (0.3).
#==============================================================================#

if (experim_run$fig_main) {
  speed_breaks <- c(1, 3, 10, 30)
  speed_name   <- expression(paste("Median Speed (cm s"^-1, ")"))
  # ts_fig: thermal sensitivities for panel labels (module 4.1 or its sheet)
  ts_fig <- if (exists("thermal_sensitivity")) thermal_sensitivity else read_experim_sheet("stats_thermal_sensitivity")
  
  #--- Fig. 4B, C, E, F, H, I ---------------------------------------------------
  # Solitary red runner speed: lm with mass, line from 14 to 30 °C
  roach_solo_fit_lm <- lm(log(roach_vel_q50) ~ one_kT + log(roach_g),
                          data = clean_model_data(roach_solo_fit, log(roach_vel_q50) ~ one_kT + log(roach_g)))
  roach_solo_band <- tibble(trial_temp = seq(min(roach_solo_fit$trial_temp), max(roach_solo_fit$trial_temp), length.out = 100)) %>%
    mutate(one_kT = one_kT(trial_temp), roach_g = median(roach_solo_fit$roach_g))
  roach_solo_ci <- predict(roach_solo_fit_lm, newdata = roach_solo_band, interval = "confidence")
  roach_solo_band <- roach_solo_band %>%
    mutate(predict = exp(roach_solo_ci[, "fit"]), lower = exp(roach_solo_ci[, "lwr"]), upper = exp(roach_solo_ci[, "upr"]))
  
  fig4_panels <- list(
    B = plot_temp(mouse_solo_thermal, "mouse_vel_q50", fitted_band("mouse_vel_q50", mouse_solo_fit, with_mass = FALSE),
                  endo_col, speed_name, speed_breaks, c(1, 30)) %>%
      add_label(E_label(ts_fig, "mouse_vel_q50", "isolation"), 30),
    C = plot_temp(roach_solo_trials, "roach_vel_q50", roach_solo_band, ecto_col, speed_name, speed_breaks, c(1, 30)) %>%
      add_label(E_label(ts_fig, "roach_vel_q50", "isolation"), 30),
    E = plot_temp(hunt_thermal, "mouse_vel_q50", fitted_band("mouse_vel_q50", hunt_fit), endo_col, speed_name, speed_breaks, c(1, 50)) %>%
      add_label(E_label(ts_fig, "mouse_vel_q50", "pursuit"), 50),
    F = plot_temp(hunt_thermal, "roach_vel_q50", fitted_band("roach_vel_q50", hunt_fit), ecto_col, speed_name, speed_breaks, c(1, 50)) %>%
      add_label(E_label(ts_fig, "roach_vel_q50", "pursuit"), 50),
    H = plot_temp(hunt_thermal, "strikes_n", fitted_band("strikes_n", hunt_fit), "black", "Strikes per Capture", c(1, 3, 10, 30), c(1, 40)) %>%
      add_label(E_label(ts_fig, "strikes_n", "pursuit"), 40),
    I = plot_temp(hunt_thermal, "elapsed_s", fitted_band("elapsed_s", hunt_fit), "black", "Capture Time (s)", c(1, 3, 10, 30, 100, 300), c(1, 300)) %>%
      add_label(E_label(ts_fig, "elapsed_s", "pursuit"), 300))
  fig4 <- (fig4_panels$B | fig4_panels$C) / (fig4_panels$E | fig4_panels$F) / (fig4_panels$H | fig4_panels$I)
  save_figure(fig4, "Fig4_thermal_asymmetry.pdf", width = 12, height = 14)
  
  #--- Fig. 5: initial trials (left) and thermal trials (right) -----------------
  fig5_rows <- list(
    list(response = "snout_roach_dist_q50", y_name = expression(atop("Predator-Prey", "Distance (cm)")),
         y_breaks = c(1, 3, 10, 30), y_limits = c(0.5, 30)),
    list(response = "mouse_vel_q50", y_name = expression(paste("Speed (cm s"^-1, ")")),
         y_breaks = c(8, 16, 32), y_limits = c(8, 32)),
    list(response = "strike_rate", y_name = expression(paste("Strike Rate (s"^-1, ")")),
         y_breaks = c(0.01, 0.1, 1), y_limits = c(0.007, 2)),
    list(response = "strikes_n", y_name = "Strikes per Capture",
         y_breaks = c(1, 10, 100), y_limits = c(1, 100)),
    list(response = "elapsed_s", y_name = "Time per Capture (s)",
         y_breaks = c(1, 10, 100, 1000, 10000), y_limits = c(1, 10035)),
    list(response = "mouse_dist_travel", y_name = expression(atop("Distance Traveled", "per Capture (cm)")),
         y_breaks = c(1, 10, 100, 1000), y_limits = c(0.25, 2800)))
  
  fig5_panels <- purrr::map(fig5_rows, function(row) with(row, {
    init_formula <- as.formula(paste0("log(", response, ") ~ log(trial_at_temp_init) + (1 | animal)"))
    init_dat <- clean_model_data(hunt_initial, init_formula)
    init_band <- predict_band_trial(lmerTest::lmer(init_formula, data = init_dat), init_dat, "trial_at_temp_init")
    thermal_formula <- as.formula(paste0("log(", response, ") ~ trial_at_temp * targ_temperature + (1 | animal)"))
    thermal_dat <- clean_model_data(hunt_thermal, thermal_formula)
    thermal_band <- predict_band_trial(lmerTest::lmer(thermal_formula, data = thermal_dat), thermal_dat, "trial_at_temp", by_temp = TRUE)
    list(left  = plot_trial_init(init_dat, response, init_band, y_name, y_breaks, y_limits),
         right = plot_trial_temp(thermal_dat, response, thermal_band, y_limits))
  }))
  fig5 <- patchwork::wrap_plots(c(purrr::map(fig5_panels, "left"), purrr::map(fig5_panels, "right")), ncol = 2, byrow = FALSE)
  save_figure(fig5, "Fig5_learning_and_warming.pdf", width = 9, height = 14)
}


#==============================================================================#
# PART 8  SUPPORTING INFORMATION FIGURES
# Figures are written to figures_dir when save_figures is TRUE (0.3).
#==============================================================================#

if (experim_run$fig_supp) {
  
  #--- Fig. S9: example hunt ----------------------------------------------------
  example_frames <- if (exists("example_frames")) as_tibble(example_frames) else read_experim_sheet("trials_example_hunt")
  strike_frames <- example_frames %>% dplyr::filter(strike)
  fig_s9 <- list(
    paths = ggplot(example_frames) +
      geom_path(aes(x = snout_x / mm_per_cm, y = snout_y / mm_per_cm), color = "#EE220C") +
      geom_path(aes(x = roachcenter_x / mm_per_cm, y = roachcenter_y / mm_per_cm), color = "cornflowerblue") +
      scale_x_continuous(name = "X Coordinates (cm)") + scale_y_continuous(name = "Y Coordinates (cm)") +
      theme_plot(ratio = 1),
    distance = ggplot(example_frames, aes(x = elapsed_sec, y = snout_roachcenter_dist / mm_per_cm)) +
      geom_point() + geom_line() +
      geom_point(data = strike_frames, aes(y = 0), color = "gold2", size = 3, shape = "|") +
      scale_y_continuous(name = "Distance to Red Runner (cm)") + scale_x_continuous(name = "Time (s)") +
      theme_plot(),
    speed = ggplot(example_frames, aes(x = elapsed_sec)) +
      geom_point(data = strike_frames, aes(y = 0), color = "gold2", size = 3, shape = "|") +
      geom_line(aes(y = spine_vel / mm_per_cm), color = "brown3") +
      geom_line(aes(y = roachcenter_vel / mm_per_cm), color = "cornflowerblue") +
      scale_y_continuous(name = expression(paste("Speed (cm s"^-1, ")"))) + scale_x_continuous(name = "Time (s)") +
      theme_plot())
  save_figure(fig_s9$paths | fig_s9$distance | fig_s9$speed, "FigS9_example_hunt.pdf", width = 15, height = 5)
  
  #--- Fig. S10: per-mouse learning curves ---------------------------------------
  # Initial trials and subsequent 25 °C thermal trials, numbered consecutively
  mouse_labels <- c(All = "All Mice", jmg1 = "Mouse 1", jmg2 = "Mouse 2", jmg3 = "Mouse 3", jmg4 = "Mouse 4",
                    jmg5 = "Mouse 5", jmg6 = "Mouse 6", jmg7 = "Mouse 7", jmg8 = "Mouse 8")
  learning_trials <- hunt_trials %>%
    dplyr::filter(stage2 == "initial_trials" | (stage2 == "thermal_trials" & targ_temp == 25)) %>%
    group_by(animal) %>% arrange(date, trial_daily, .by_group = TRUE) %>%
    mutate(trial_number = row_number(), period = if_else(stage2 == "initial_trials", "Initial Trials", "Thermal Trials (25 ºC)")) %>%
    ungroup()
  initial_trial_max <- learning_trials %>% dplyr::filter(period == "Initial Trials") %>%
    group_by(animal) %>% summarize(last_initial = max(trial_number), .groups = "drop")
  learning_panels <- bind_rows(learning_trials %>% mutate(panel = animal), learning_trials %>% mutate(panel = "All")) %>%
    mutate(panel = factor(panel, levels = names(mouse_labels)))
  fig_s10 <- ggplot(learning_panels, aes(x = trial_number, y = elapsed_s)) +
    geom_point(shape = 21, size = 2, color = "black", fill = "gray70") +
    geom_vline(data = initial_trial_max %>% mutate(panel = factor(animal, levels = names(mouse_labels))),
               aes(xintercept = last_initial + 0.5), linetype = "dashed", inherit.aes = FALSE) +
    stat_smooth(aes(group = period), method = "loess", color = "black", se = FALSE) +
    scale_x_continuous(name = "Trial #") + scale_y_log10(name = "Time to Capture (s)") +
    facet_wrap(~ panel, labeller = as_labeller(mouse_labels)) +
    theme_plot(size1 = 12) + theme(strip.text = element_text(size = 14))
  save_figure(fig_s10, "FigS10_learning_by_mouse.pdf", width = 10, height = 9)
  
  #--- Fig. S11: per-mouse capture time on 1/kT ----------------------------------
  # Lines and labels from the reported models, 14-30 °C, red runner mass at
  # its median: lm per mouse (fit_capture_by_mouse(), stats_per_mouse) and the
  # mixed model for all mice (stats_thermal_sensitivity)
  median_roach_g <- median(hunt_fit$roach_g, na.rm = TRUE)
  temp_range     <- range(hunt_fit$trial_temp)
  line_grid      <- tibble(trial_temp = seq(temp_range[1], temp_range[2], length.out = 50)) %>%
    mutate(one_kT = one_kT(trial_temp), roach_g = median_roach_g)
  
  mouse_fits <- purrr::map(setNames(sort(unique(hunt_fit$animal)), sort(unique(hunt_fit$animal))),
                           ~ fit_capture_by_mouse(dplyr::filter(hunt_fit, animal == .x))$fit)
  mouse_lines <- purrr::imap_dfr(mouse_fits, ~ line_grid %>% mutate(panel = .y, elapsed_s = exp(predict(.x, newdata = line_grid))))
  mouse_labels_E <- purrr::imap_dfr(mouse_fits, function(fit, mouse) {
    ci <- confint(fit, parm = "one_kT")
    tibble(panel = mouse, label = E_ci_label(-coef(fit)[["one_kT"]], -ci[1, 2], -ci[1, 1]))
  })
  
  all_formula <- log(elapsed_s) ~ one_kT + log(roach_g) + (1 | animal)
  all_fit <- lmerTest::lmer(all_formula, data = clean_model_data(hunt_fit, all_formula))
  all_E   <- fit_slope(all_formula, hunt_fit, "elapsed_s", "pursuit")
  all_line  <- line_grid %>% mutate(panel = "All", elapsed_s = exp(predict(all_fit, newdata = line_grid, re.form = NA)))
  all_label <- tibble(panel = "All", label = E_ci_label(all_E$E, all_E$E_lower, all_E$E_upper))
  
  per_mouse_panels <- bind_rows(hunt_thermal %>% mutate(panel = animal), hunt_thermal %>% mutate(panel = "All")) %>%
    mutate(panel = factor(panel, levels = names(mouse_labels)))
  panel_lines  <- bind_rows(all_line, mouse_lines) %>% mutate(panel = factor(panel, levels = names(mouse_labels)))
  panel_labels <- bind_rows(all_label, mouse_labels_E) %>% mutate(panel = factor(panel, levels = names(mouse_labels)))
  
  fig_s11 <- ggplot(per_mouse_panels, aes(x = one_kT(trial_temp_plot), y = elapsed_s)) +
    geom_point(aes(fill = targ_temperature), shape = 21, size = 2, color = "black") +
    geom_line(data = panel_lines, aes(x = one_kT, y = elapsed_s), color = "black", linewidth = 1) +
    geom_text(data = panel_labels, aes(x = 40.9, y = Inf, label = label), parse = TRUE, hjust = 0, vjust = 1.3, size = 3.5) +
    scale_fill_manual(values = temp_scale, name = "Temperature (ºC)") +
    scale_x_onekT + scale_y_log10(name = "Time to Capture (s)") +
    facet_wrap(~ panel, labeller = as_labeller(mouse_labels)) +
    theme_plot(size1 = 12) + theme(strip.text = element_text(size = 14))
  save_figure(fig_s11, "FigS11_capture_by_mouse.pdf", width = 10, height = 9)
}


#==============================================================================#
# PART 9  MANUSCRIPT VALUES
# Statistics quoted in the text, in order of appearance, each from the sheet
# named in the source column. Modules whose sheets are missing are skipped.
#==============================================================================#

if (experim_run$manuscript_values) {
  sheet_or_null <- function(sheet) {
    if (file.exists(experim_xlsx_path) && sheet %in% openxlsx::getSheetNames(experim_xlsx_path)) read_experim_sheet(sheet) else NULL
  }
  ts   <- if (exists("thermal_sensitivity")) thermal_sensitivity else sheet_or_null("stats_thermal_sensitivity")
  ph   <- if (exists("phase_comparison")) phase_comparison else sheet_or_null("stats_phase_comparison")
  hc   <- if (exists("hot_cold_contrasts")) hot_cold_contrasts else sheet_or_null("stats_hot_cold")
  te   <- if (exists("training_endpoints")) training_endpoints else sheet_or_null("stats_training_endpoints")
  mm   <- if (exists("modeled_means")) modeled_means else sheet_or_null("stats_modeled_means")
  fc   <- if (exists("fold_changes")) fold_changes else sheet_or_null("stats_fold_changes")
  tc   <- if (exists("trial_counts")) trial_counts else sheet_or_null("stats_trial_counts")
  bt   <- if (exists("body_temp_fits")) body_temp_fits else sheet_or_null("stats_body_temperature")
  rs   <- if (exists("random_slope")) random_slope else sheet_or_null("stats_random_slope")
  
  E_row <- function(resp, ctx) ts %>% dplyr::filter(response == resp, context == ctx)
  ci_text <- function(est, lo, hi, digits = 3) paste0(report_num(est, digits), " (CI ", report_num(lo, digits), " to ", report_num(hi, digits), ")")
  E_text <- function(resp, ctx) { r <- E_row(resp, ctx); ci_text(r$E, r$E_lower, r$E_upper) }
  # predicted_range: red runner minus mouse E of speed in isolation, median speed to maximum speed
  speed_gap <- function(stat) E_row(paste0("roach_vel_", stat), "isolation")$E - E_row(paste0("mouse_vel_", stat), "isolation")$E
  predicted_range <- if (is.null(ts)) NA else paste(report_num(c(speed_gap("q50"), speed_gap("max"))), collapse = " to ")
  td   <- if (exists("training_days")) training_days else sheet_or_null("stats_training_days")
  count_of <- function(q) if (is.null(tc)) NA_real_ else tc$n[tc$quantity == q]
  fold_of <- function(resp, hi) if (is.null(fc)) NA_real_ else fc$fold_change[fc$response == resp & fc$temp_high == hi]
  
  manuscript_values <- tibble::tribble(
    ~section,   ~quantity,                                               ~value,                                                          ~source,
    "Results",  "Predation trials analyzed, thermal trials (14-35 °C)",  as.character(count_of("Analysis set: Hunts, thermal trials, 14-35 °C")), "stats_trial_counts",
    "Results",  "Predation trials analyzed, initial and thermal trials", as.character(count_of("Predation trials analyzed (initial and thermal trials)")), "stats_trial_counts",
    "Results",  "Capture time, first and last initial trial, fitted (s)", if (is.null(te)) NA else paste(report_num(te$capture_time_s), collapse = " to "), "stats_training_endpoints",
    "Results",  "Capture time, training day 1 to 10, mean (s)",          if (is.null(td)) NA else paste(report_num(td$mean_capture_s[td$day_since_first_cap %in% c(1, 10)]), collapse = " to "), "stats_training_days",
    "Results",  "Capture time, training day 1 to 10, geometric mean (s)", if (is.null(td)) NA else paste(report_num(td$geomean_capture_s[td$day_since_first_cap %in% c(1, 10)]), collapse = " to "), "stats_training_days",
    "Results",  "Mouse speed E, isolation (median)",                     if (is.null(ts)) NA else E_text("mouse_vel_q50", "isolation"),   "stats_thermal_sensitivity",
    "Results",  "Red runner speed E, isolation (median)",                if (is.null(ts)) NA else E_text("roach_vel_q50", "isolation"),   "stats_thermal_sensitivity",
    "Results",  "Mouse speed E, pursuit (median)",                       if (is.null(ts)) NA else E_text("mouse_vel_q50", "pursuit"),     "stats_thermal_sensitivity",
    "Results",  "Red runner speed E, pursuit (median)",                  if (is.null(ts)) NA else E_text("roach_vel_q50", "pursuit"),     "stats_thermal_sensitivity",
    "Results",  "Predicted range of capture-time E: red runner minus mouse speed E in isolation, median to maximum speed", predicted_range, "stats_thermal_sensitivity",
    "Results",  "Capture time E",                                        if (is.null(ts)) NA else E_text("elapsed_s", "pursuit"),         "stats_thermal_sensitivity",
    "Results",  "Strikes per capture E",                                 if (is.null(ts)) NA else E_text("strikes_n", "pursuit"),         "stats_thermal_sensitivity",
    "Results",  "Mouse distance per capture E",                          if (is.null(ts)) NA else E_text("mouse_dist_travel", "pursuit"), "stats_thermal_sensitivity",
    "Results",  "Pursuit distance, modeled mean (cm)",                   if (is.null(mm)) NA else with(mm[1, ], ci_text(mean, lower, upper)), "stats_modeled_means",
    "Results",  "Strike interval, modeled mean (s)",                     if (is.null(mm)) NA else with(mm[2, ], ci_text(mean, lower, upper)), "stats_modeled_means",
    "Results",  "Strikes per capture, fold change 14-30 °C",             report_num(fold_of("strikes_n", 30)),                            "stats_fold_changes",
    "Results",  "Capture time, fold change 14-30 °C",                    report_num(fold_of("elapsed_s", 30)),                            "stats_fold_changes",
    "Results",  "Distance per capture, fold change 14-30 °C",            report_num(fold_of("mouse_dist_travel", 30)),                    "stats_fold_changes",
    "Methods",  "Thermal-phase ratio of capture time (phase 2 / phase 1)", if (is.null(ph)) NA else with(ph[ph$response == "elapsed_s", ], ci_text(phase2_to_phase1_ratio, ratio_lower, ratio_upper)), "stats_phase_comparison",
    "Methods",  "Capture time E by phase",                               if (is.null(ph)) NA else with(ph[ph$response == "elapsed_s", ], paste(report_num(E_phase1), "and", report_num(E_phase2))), "stats_phase_comparison",
    "Methods",  "Predation trials excluded (% of scored)",               if (is.null(tc)) NA else report_num(100 * (count_of("Predation trials excluded at scoring") + count_of("Predation trials excluded on video review")) / count_of("Predation trials scored (initial and thermal trials)")), "stats_trial_counts",
    "Methods",  "Mouse brain temperature, mean ± SD (°C)",               if (is.null(bt)) NA else with(bt[bt$species == "mouse", ], paste0(report_num(mean_body_temp), " ± ", report_num(sd_body_temp, 2))), "stats_body_temperature",
    "Methods",  "Red runner body minus ambient, mean (°C)",              if (is.null(bt)) NA else report_num(bt$mean_body_minus_ambient[bt$species == "roach"], 2), "stats_body_temperature",
    "Methods",  "Capture time E, random slope per mouse",                if (is.null(rs)) NA else with(rs[rs$response == "elapsed_s", ], ci_text(E_random_slope, E_rs_lower, E_rs_upper)), "stats_random_slope",
    "Methods",  "Strikes per capture E, random slope per mouse",         if (is.null(rs)) NA else with(rs[rs$response == "strikes_n", ], ci_text(E_random_slope, E_rs_lower, E_rs_upper)), "stats_random_slope",
    "Methods",  "Among-mouse SD of E, capture time and strikes per capture", if (is.null(rs)) NA else paste(report_num(rs$sd_E_among_mice[match(c("elapsed_s", "strikes_n"), rs$response)], 2), collapse = " and "), "stats_random_slope")
  if (!is.null(hc)) manuscript_values <- bind_rows(manuscript_values,
                                                   tibble(section = "Fig. 5", quantity = paste0("Hot-cold contrast p, ", hc$label),
                                                          value = formatC(hc$p, format = "g", digits = 2), source = "stats_hot_cold"))
  
  cat("\n===== Manuscript values =====\n"); print(manuscript_values, n = Inf, width = Inf)
  write_experim_sheet("stats_manuscript_values", manuscript_values)
  
  # sheet_index: one-line description of every sheet (written as sheet "index")
  sheet_index <- tibble::tribble(
    ~sheet,                         ~description,
    "index",                        "Description of every sheet in this workbook",
    "glossary",                     "Definitions and units of column names",
    "trials_roach_solo",            "Solitary red runner trials: per-trial speed, acceleration and distance",
    "trials_mouse_solo",            "Solitary mouse recordings before each red runner was introduced: per-trial speed, acceleration and distance",
    "trials_hunt",                  "Predation trials (all scored hunts, including excluded and post-thermal trials; see keep_scored, vid_review, stage): per-trial pursuit, strike and capture measures",
    "trials_example_hunt",          "Frame-by-frame track of the example hunt (Fig. S9), before cleaning; positions and distances in mm",
    "stats_manuscript_values",      "Statistics quoted in the manuscript, in order of appearance, with the source sheet",
    "stats_thermal_sensitivity",    "Thermal sensitivity E (eV) of locomotion in isolation and during pursuit and capture, 14-30 degrees C (Table S4)",
    "stats_phase_comparison",       "E within each thermal phase and pooled; phase 2 / phase 1 ratio and difference in E",
    "stats_model_selection_aicc",   "Model selection: top fixed-effect models by AICc",
    "stats_model_selection_step",   "Model selection: backward elimination of random and fixed terms",
    "stats_hot_cold",               "Hot (30-35 degrees C) versus cold (14-18 degrees C) contrasts of marginal means (Fig. 5, right column)",
    "stats_training",               "Change per trial during initial training at 25 degrees C (Fig. 5, left column)",
    "stats_training_endpoints",     "Fitted capture time at the first and last initial trial",
    "stats_training_days",          "Capture time by training day: arithmetic mean, geometric mean and median",
    "stats_modeled_means",          "Modeled mean pursuit distance and strike interval across thermal trials",
    "stats_fold_changes",           "Fold change in modeled means from 14 to 30 and 14 to 35 degrees C",
    "stats_per_mouse",              "E of capture time fitted separately for each mouse (Fig. S11)",
    "stats_random_slope",           "E of capture time and strikes per capture with a random slope on 1/kT per mouse",
    "stats_body_temperature",       "Body temperature on ambient temperature, mouse (brain) and red runner (abdomen)",
    "stats_body_temperature_n",     "Body temperature sample sizes by target temperature",
    "stats_thresholds",             "Non-locomotion thresholds (95th percentile of speed and acceleration of stationary animals)",
    "stats_trial_counts",           "Predation trials scored, excluded and analyzed, and analysis set sizes")
  
  # column_glossary: column names used across sheets, with definitions and units
  column_glossary <- tibble::tribble(
    ~column,                 ~definition,                                                                                   ~unit,
    "id",                    "Trial identifier: date_arena_trial of day",                                                   "",
    "id2",                   "Trial identifier: date_mouse_trial of day",                                                   "",
    "date",                  "Trial date",                                                                                  "",
    "arena",                 "Arena (1A-2D); one mouse per arena",                                                          "",
    "animal",                "Mouse identifier (jmg1-jmg8)",                                                                "",
    "sex",                   "Mouse sex",                                                                                   "",
    "chamber",               "Climate-controlled chamber (A or B)",                                                         "",
    "trial_daily",           "Trial number within the day",                                                                 "",
    "targ_temp",             "Target chamber temperature, standardized to 14, 18, 25, 30 or 35",                            "degrees C",
    "temp_mean",             "Chamber temperature recorded by the sensor during the trial (NA where not recorded)",         "degrees C",
    "humd_mean",             "Chamber relative humidity recorded during the trial",                                         "%",
    "mean_temp_cond",        "Mean recorded chamber temperature across trials at the same target temperature",              "degrees C",
    "trial_temp",            "Trial temperature used in all models: temp_mean, or mean_temp_cond where temp_mean is NA",    "degrees C",
    "trial_temp_plot",       "trial_temp with filled values jittered; used for plotting only",                              "degrees C",
    "one_kT",                "Inverse temperature 1/kT from trial_temp (k = 8.617e-5 eV K-1)",                              "eV-1",
    "roach_g",               "Red runner (cockroach, Shelfordella lateralis) mass",                                         "g",
    "mouse_g",               "Mouse mass on the trial date",                                                                "g",
    "roach_vel_q50",         "Red runner median speed over frames with locomotion",                                         "cm s-1",
    "roach_vel_max",         "Red runner maximum speed",                                                                    "cm s-1",
    "roach_acc_q50",         "Red runner median acceleration over frames with locomotion",                                  "cm s-2",
    "roach_acc_max",         "Red runner maximum acceleration",                                                             "cm s-2",
    "roach_dist_travel",     "Red runner distance traveled during the trial",                                               "cm",
    "mouse_vel_q50",         "Mouse (spine point) median speed over frames with locomotion",                                "cm s-1",
    "mouse_vel_max",         "Mouse maximum speed",                                                                         "cm s-1",
    "mouse_acc_q50",         "Mouse median acceleration over frames with locomotion",                                       "cm s-2",
    "mouse_acc_max",         "Mouse maximum acceleration",                                                                  "cm s-2",
    "mouse_dist_travel",     "Mouse distance traveled during the trial (per capture in hunts)",                             "cm",
    "snout_roach_dist_q50",  "Median distance from mouse snout to red runner center (pursuit distance)",                    "cm",
    "elapsed_s",             "Time from red runner introduction to capture",                                                "s",
    "strikes_n",             "Strikes per capture: runs of at least 10 frames (0.33 s) with the red runner occluded by the mouse", "count",
    "strike_rate",           "Strikes per second (strikes_n / elapsed_s)",                                                  "s-1",
    "move_count_roach",      "Frames with tracked red runner locomotion; locomotion measures set to NA below 10",           "frames",
    "move_count_mouse",      "Frames with tracked mouse locomotion",                                                        "frames",
    "day_since_first_cap",   "Day of the experiment, counted from the first day of captures",                               "days",
    "week_day",              "Day within the trial week",                                                                   "days",
    "days_at_temp",          "Days at the current target temperature",                                                      "days",
    "stage",                 "Experimental stage by date: initial_trials (25 degrees C training), weekly_thermal (thermal phase 1, temperature switched every 5 d), daily_thermal (thermal phase 2, switched daily), mismatch (trials after the thermal phases; not analyzed)", "",
    "stage2",                "stage with the two thermal phases pooled as thermal_trials",                                  "",
    "trial_at_temp_init",    "Trial number within the initial trials",                                                      "",
    "trial_at_temp",         "Trial number within the target temperature, thermal trials",                                  "",
    "keep_scored",           "TRUE if the trial was kept at scoring; FALSE trials are excluded from analysis",              "",
    "vid_review",            "'bad' if flagged on video review; flagged trials are excluded from analysis",                 "",
    "mismatch",              "Flag recorded at scoring for trials in the post-thermal (mismatch) series; not used in this analysis", "",
    "mismatch_trial",        "TRUE for trials in the post-thermal (mismatch) series; not used in this analysis",            "",
    "person_scorer",         "Identifier of the person who scored capture time",                                            "",
    "person_trial",          "Identifier of the experimenter who ran the trial",                                            "",
    "trial_frame",           "Video frame number (30 frames s-1)",                                                          "",
    "elapsed_sec",           "Time since the start of the recording",                                                       "s",
    "snout_x, snout_y",      "Mouse snout position",                                                                        "mm",
    "roachcenter_x, roachcenter_y", "Red runner center position",                                                           "mm",
    "snout_roachcenter_dist","Distance from mouse snout to red runner center",                                              "mm",
    "spine_vel",             "Mouse (spine point) speed",                                                                   "mm s-1",
    "roachcenter_vel",       "Red runner (center) speed",                                                                   "mm s-1",
    "strike",                "TRUE for frames within a strike",                                                             "",
    "response",              "Response variable (column name in the trials_ sheets)",                                       "",
    "context",               "isolation (solitary animal) or pursuit (during hunts)",                                       "",
    "E, E_lower, E_upper",   "Thermal sensitivity (minus the slope on 1/kT) with 95% Wald confidence interval",             "eV",
    "r2_marginal, r2_conditional", "Variance explained by fixed effects, and by fixed and random effects (mixed models)",   "",
    "n, n_mice",             "Trials and mice in the fit",                                                                  "")
  
  # Index lists only sheets present in the workbook
  sheet_index <- dplyr::filter(sheet_index, sheet %in% c("index", "glossary", openxlsx::getSheetNames(experim_xlsx_path)))
  write_experim_sheet("index", sheet_index)
  write_experim_sheet("glossary", column_glossary)
  
  # Sheet order: index, glossary, per-trial tables, then statistics in script
  # order; sheets not written by this script are removed
  wb <- openxlsx::loadWorkbook(experim_xlsx_path)
  all_sheets <- openxlsx::sheets(wb)
  ordered <- c("index", "glossary", "trials_roach_solo", "trials_mouse_solo", "trials_hunt", "trials_example_hunt",
               "stats_manuscript_values", "stats_thermal_sensitivity",
               "stats_phase_comparison", "stats_model_selection_aicc", "stats_model_selection_step",
               "stats_hot_cold", "stats_training", "stats_training_endpoints", "stats_training_days", "stats_modeled_means",
               "stats_fold_changes", "stats_per_mouse", "stats_random_slope", "stats_body_temperature", "stats_body_temperature_n",
               "stats_thresholds", "stats_trial_counts")
  for (sheet in setdiff(all_sheets, ordered)) openxlsx::removeWorksheet(wb, sheet)
  remaining <- openxlsx::sheets(wb)
  openxlsx::worksheetOrder(wb) <- match(intersect(ordered, remaining), remaining)
  openxlsx::saveWorkbook(wb, experim_xlsx_path, overwrite = TRUE)
  clean_workbook(experim_xlsx_path)
}