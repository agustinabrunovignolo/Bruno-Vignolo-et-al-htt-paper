# =============================================================================
# Sleep and locomotor analysis of adult-specific knockdown (ethoscopes)
#
# Accompanies: Huntingtin is a cell-autonomous regulator of neuropeptide
#              trafficking and clock output. Bruno-Vignolo et al.,
#              Cell Death & Discovery, 2027.
# Correspondence: Nara Ines Muraro, nmuraro@ibioba-mpsp-conicet.gov.ar
#
# Overview
#   1. Load ethoscope data (already scored for sleep with the 5-min or the
#      25-min rule; chosen in Settings) and build a behavr object.
#   2. Keep one sex (females or males; chosen in Settings) and one 24-h
#      window (day 3 of recording, ZT0-ZT24).
#   3. Compute per-fly sleep amount, sleep-bout, sleep-latency and
#      maximal-velocity metrics.
#   4. Compare experimental conditions (genotype x treatment) with
#      Kruskal-Wallis tests followed by Dunn's post hoc tests
#      (Benjamini-Hochberg adjustment). The same tests are also run within
#      each experiment to check that results are consistent across
#      experiments.
#   5. Export summary tables and box plots.
#
# Input (in DATA_DIR)
#   - ethoscope_data-5_mi_rule-AGES-HTTi.csv  (sleep scored with 5-min rule)
#   - ethoscope_data-25_mi_rule-AGES-HTTi.csv (sleep scored with 25-min rule)
#     One row per fly and time point, with columns
#                 id, t, max_velocity, moving, asleep, x_rel,
#                 genotype, sex, tratamiento (treatment), exp (experiment).
#
# Output
#   (<id> = sleep criterion and sex, e.g. 5min_F)
#   - results/<id>/ethoscope_statistics.xlsx, with sheets:
#       summary               n, mean, SD, SEM, median and Dunn letters per
#                             condition
#       kruskal_wallis        Kruskal-Wallis test per variable
#       dunn_pairwise         Dunn's pairwise comparisons per variable
#       kruskal_by_experiment Kruskal-Wallis test within each experiment
#       dunn_by_experiment    Dunn's comparisons within each experiment
#       n_by_experiment       flies per condition and experiment
#   - results/<id>/sessionInfo.txt : R and package versions used
#   - figures/<id>/*.pdf           : sleep profiles and box plots
#
# Conventions
#   - behavr stores time `t` in seconds from the start of the recording;
#     ZT0 = lights on, ZT12 = lights off (12 h light : 12 h dark).
#   - "L" = light phase (ZT0-12), "D" = dark phase (ZT12-24).
#   - Sleep bouts are detected on the whole recording, so bouts that cross
#     the edges of the analysed day, ZT0 or ZT12 are complete.
#   - Latencies: 0 if the fly was asleep at the start of the phase; 720 min
#     if it did not sleep during the phase (see section 4.3).
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Settings
# -----------------------------------------------------------------------------

DATA_DIR <- "data"         # folder holding the ethoscope data files

## Choose the analysis ----------------------------------------------------------
# Sleep criterion: data file already scored for sleep with a 5-min or a
# 25-min inactivity rule. Keep one of the two lines active.
SLEEP_RULE_MIN <- 5
# SLEEP_RULE_MIN <- 25

# Sex analysed. Keep one of the two lines active.
SEX <- "F"                 # females
# SEX <- "M"               # males
## -----------------------------------------------------------------------------

# Data file for the chosen sleep criterion
DATA_FILE <- switch(as.character(SLEEP_RULE_MIN),
                    "5"  = "ethoscope_data-5_mi_rule-AGES-HTTi.csv",
                    "25" = "ethoscope_data-25_mi_rule-AGES-HTTi.csv",
                    stop("SLEEP_RULE_MIN must be 5 or 25"))

# Results and figures go to a separate folder for each criterion and sex,
# e.g. results/5min_F and figures/5min_F
ANALYSIS_ID <- paste0(SLEEP_RULE_MIN, "min_", SEX)
RESULTS_DIR <- file.path("results", ANALYSIS_ID)
FIGURES_DIR <- file.path("figures", ANALYSIS_ID)

DAY_START   <- 2 * 86400   # start of the analysed 24-h window (s): day 3, ZT0
MIN_BOUT_S  <- SLEEP_RULE_MIN * 60  # bouts shorter than the sleep criterion
                           # (only possible at the start or end of the
                           # recording) are discarded
ALPHA       <- 0.05        # significance level for the letter display
LATENCY_DIVISOR <- 60      # latencies in minutes (use 3600 for hours)
LATENCY_UNIT    <- if (LATENCY_DIVISOR == 3600) "h" else "min"

# Experimental conditions (genotype_treatment), in plotting order
CONDITION_ORDER <- c("rnai498_auxina",
                     "r6,ages_auxina",
                     "rnai498>r6,ages_control",
                     "rnai498>r6,ages_auxina")

# One colour per condition, in the order above
CONDITION_COLORS <- c("grey80", "grey60", "grey20", "darkorange")

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

Sys.setlocale("LC_TIME", "C")   # English date labels on any operating system


# -----------------------------------------------------------------------------
# 1. Packages
# -----------------------------------------------------------------------------

library(data.table)
library(behavr)        # behavioural data structure
library(sleepr)        # bout analysis
library(ggetho)        # sleep profile plots
library(FSA)           # dunnTest()
library(multcompView)  # compact letter display
library(ggplot2)
library(writexl)


# -----------------------------------------------------------------------------
# 2. Load data
# -----------------------------------------------------------------------------

data_path <- file.path(DATA_DIR, DATA_FILE)
if (!file.exists(data_path)) {
  stop("File not found: ", data_path,
       "\nFiles in DATA_DIR: ", paste(list.files(DATA_DIR), collapse = ", "))
}
raw_data <- fread(file = data_path)

# Metadata: one row per fly
metadata <- unique(raw_data[, .(id, genotype, sex, tratamiento, exp)])
metadata[, condition  := factor(paste(genotype, tratamiento, sep = "_"),
                                levels = CONDITION_ORDER)]
metadata[, experiment := factor(exp)]
setkey(metadata, id)

# Every condition in the data must be listed in CONDITION_ORDER
stopifnot(!anyNA(metadata[sex == SEX, condition]))

# Time-series data
ts_data <- raw_data[, .(id, t, max_velocity, moving, asleep, x_rel)]
setkey(ts_data, id)

dt <- behavr(ts_data, metadata)

# Keep one sex
dt <- dt[xmv(sex) == SEX]

# Whole recording, used to detect sleep bouts: bouts that cross the edges of
# the analysed window (e.g. a fly asleep at ZT0) are then complete instead of
# being cut at the window limits.
dt_full <- copy(dt)

# Analysed 24-h window (sleep amount, velocity)
dt <- dt[t >= DAY_START & t < DAY_START + hours(24)]

# Light/dark phase of each time point
dt[, phase := ifelse(t %% hours(24) < hours(12), "L", "D")]

# Flies per condition and experiment
n_by_experiment <- rejoin(dt[, .(n = 1), by = id])[
  , .(n_flies = .N), by = .(condition, experiment)][order(condition, experiment)]
print(n_by_experiment)


# -----------------------------------------------------------------------------
# 3. Sleep profiles
# -----------------------------------------------------------------------------

p_profile <- ggetho(dt, aes(y = asleep, colour = condition)) +
  stat_pop_etho() +
  stat_ld_annotations() +
  scale_y_continuous(name = "Fraction of time asleep") +
  scale_colour_manual(values = CONDITION_COLORS) +
  scale_fill_manual(values = CONDITION_COLORS) +
  theme_bw()
print(p_profile)
ggsave(file.path(FIGURES_DIR, "Sleep profile.pdf"), p_profile, width = 9, height = 5)


# -----------------------------------------------------------------------------
# 4. Per-fly metrics
# -----------------------------------------------------------------------------

## 4.1 Sleep amount -----------------------------------------------------------
summary_sleep <- rejoin(dt[, .(
  sleep_fraction_all = mean(asleep),
  sleep_fraction_l   = mean(asleep[phase == "L"]),
  sleep_fraction_d   = mean(asleep[phase == "D"])
), by = id])

## 4.2 Sleep bouts --------------------------------------------------------------
# Bouts are detected on the whole recording, then expressed relative to ZT0
# of the analysed day (start_zt, end_zt in seconds).
bout_all <- bout_analysis(asleep, dt_full[id %in% unique(dt$id)])
bout_all <- bout_all[asleep == TRUE & duration >= MIN_BOUT_S, -"asleep"]
bout_all[, start_zt := t - DAY_START]
bout_all[, end_zt   := start_zt + duration]

# Bout number and duration: bouts that start within the analysed day
bout_dt <- bout_all[start_zt >= 0 & start_zt < hours(24)]
bout_dt[, phase := ifelse(start_zt < hours(12), "L", "D")]

# Whole day: number of bouts and mean bout duration (minutes)
summary_bout <- rejoin(bout_dt[, .(
  n_bouts   = .N,
  mean_bout = mean(duration) / 60
), by = id])

# Per phase: number of bouts and mean bout duration (minutes)
summarise_bouts <- function(bouts) {
  bouts[, .(
    n_bouts       = .N,
    mean_bout_min = mean(duration) / 60
  ), by = id]
}
bout_summary_l <- rejoin(summarise_bouts(bout_dt[phase == "L"]))
bout_summary_d <- rejoin(summarise_bouts(bout_dt[phase == "D"]))

# Flies with no bouts in a phase do not appear in that phase's table.

## 4.3 Sleep latencies -----------------------------------------------------------
# Latency = minutes from the start of a phase (ZT0 for lights on, ZT12 for
# lights off) to the first sleep bout that is ongoing in that phase. The
# same rules apply to both phases:
#   - Fly already asleep at the start of the phase (bout started before it
#     and continues past it): latency = 0.
#   - Fly that did not sleep at all during the phase: latency = 720 (the
#     whole 12-h phase). These flies are kept: excluding them would make
#     groups with many non-sleepers look as if they fell asleep faster.
#     The Kruskal-Wallis/Dunn tests use ranks, so these values simply rank
#     as the longest latencies.
# Bouts come from the whole recording (bout_all), so bouts that cross ZT0 or
# ZT12 are complete.
phase_latency <- function(phase_start) {
  lat <- bout_all[end_zt > phase_start & start_zt < phase_start + hours(12), .(
    latency_min      = max(0, min(start_zt) - phase_start) / LATENCY_DIVISOR,
    asleep_at_start  = any(start_zt < phase_start)
  ), by = id]
  out <- merge(dt[meta = TRUE][id %in% unique(dt$id)], lat,
               by = "id", all.x = TRUE)
  out[, slept_in_phase := !is.na(latency_min)]
  out[slept_in_phase == FALSE, `:=`(latency_min     = hours(12) / LATENCY_DIVISOR,
                                    asleep_at_start = FALSE)]
  out
}

latency_on  <- phase_latency(hours(0))
latency_off <- phase_latency(hours(12))

# Check: flies asleep at the start of each phase and flies that never slept
rbind(
  latency_on[,  .(phase = "lights on",  n = .N, asleep_at_start = sum(asleep_at_start),
                  no_sleep = sum(!slept_in_phase)), by = condition],
  latency_off[, .(phase = "lights off", n = .N, asleep_at_start = sum(asleep_at_start),
                  no_sleep = sum(!slept_in_phase)), by = condition]
)

## 4.4 Maximal velocity ------------------------------------------------------------
# Mean of the maximal velocity in each time bin, over the bins in which the
# fly was moving.
summary_velocity <- rejoin(dt[moving == TRUE, .(
  max_velocity       = mean(max_velocity),
  max_velocity_day   = mean(max_velocity[phase == "L"]),
  max_velocity_night = mean(max_velocity[phase == "D"])
), by = id])


# -----------------------------------------------------------------------------
# 5. Helper functions for statistics
# -----------------------------------------------------------------------------

# Relabel compact letter display so that "a" is the group with the highest
# mean. Each original letter is mapped to a new one, so groups that shared a
# letter still share it.
reletter_by_mean <- function(letter_strings, means) {
  ord      <- order(means, decreasing = TRUE)
  old      <- unique(unlist(strsplit(letter_strings[ord], "")))
  new      <- setNames(letters[seq_along(old)], old)
  vapply(strsplit(letter_strings, ""),
         function(ch) paste(sort(new[ch]), collapse = ""), character(1))
}

# Kruskal-Wallis test and Dunn's pairwise comparisons (Benjamini-Hochberg)
# for one variable across conditions.
#   conversion : rescales values before summarising (e.g. fraction x 720 =
#                minutes); ranks, and therefore tests, are unaffected.
# Returns the descriptive table with letters, the Kruskal-Wallis result and
# the pairwise comparisons.
kw_dunn <- function(data, variable, label, conversion = 1) {

  d <- as.data.table(data)[!is.na(get(variable))]
  d[, value := get(variable) * conversion]
  d[, condition := droplevels(condition)]

  if (any(grepl("-", levels(d$condition)))) {
    stop("Condition names must not contain '-'.")
  }

  kw   <- kruskal.test(value ~ condition, data = d)
  dunn <- dunnTest(value ~ condition, data = d, method = "bh")$res

  p_adj <- setNames(dunn$P.adj, gsub(" - ", "-", dunn$Comparison, fixed = TRUE))
  raw_letters <- multcompLetters(p_adj, threshold = ALPHA)$Letters

  stats <- d[, .(
    n      = .N,
    mean   = mean(value),
    SD     = sd(value),
    SEM    = sd(value) / sqrt(.N),
    median = median(value)
  ), by = condition]
  stats[, dunn_group := raw_letters[as.character(condition)]]
  stats[, dunn_group := reletter_by_mean(dunn_group, mean)]
  stats <- stats[order(condition)]
  stats <- cbind(variable = label, stats)

  kw_row <- data.table(variable  = label,
                       chi_sq    = unname(kw$statistic),
                       df        = unname(kw$parameter),
                       p_value   = kw$p.value)

  pairwise <- cbind(variable = label, as.data.table(dunn))

  list(table = stats, kruskal = kw_row, pairwise = pairwise)
}

# The same tests within each experiment (consistency check)
kw_dunn_by_experiment <- function(data, variable, label, conversion = 1) {
  d <- as.data.table(data)
  out <- lapply(levels(droplevels(d$experiment)), function(e) {
    de <- d[experiment == e]
    if (uniqueN(de$condition) < 2) return(NULL)
    res <- kw_dunn(de, variable, label, conversion)
    list(kruskal  = cbind(experiment = e, res$kruskal),
         pairwise = cbind(experiment = e, res$pairwise))
  })
  out <- Filter(Negate(is.null), out)
  list(kruskal  = rbindlist(lapply(out, `[[`, "kruskal")),
       pairwise = rbindlist(lapply(out, `[[`, "pairwise")))
}


# -----------------------------------------------------------------------------
# 6. Statistical tests
# -----------------------------------------------------------------------------

# One entry per variable: data, column, label, conversion
variables <- list(
  sleep_total     = list(summary_sleep,    "sleep_fraction_all", "Total sleep (min)",             1440),
  sleep_day       = list(summary_sleep,    "sleep_fraction_l",   "Daytime sleep (min)",           720),
  sleep_night     = list(summary_sleep,    "sleep_fraction_d",   "Nighttime sleep (min)",         720),
  bout_dur        = list(summary_bout,     "mean_bout",          "Bout duration (min)",           1),
  bout_n          = list(summary_bout,     "n_bouts",            "Bout number",                   1),
  bout_dur_day    = list(bout_summary_l,   "mean_bout_min",      "Bout duration daytime (min)",   1),
  bout_n_day      = list(bout_summary_l,   "n_bouts",            "Bout number daytime",           1),
  lat_on          = list(latency_on,       "latency_min",        paste0("Latency lights on (", LATENCY_UNIT, ")"),  1),
  bout_dur_night  = list(bout_summary_d,   "mean_bout_min",      "Bout duration nighttime (min)", 1),
  bout_n_night    = list(bout_summary_d,   "n_bouts",            "Bout number nighttime",         1),
  lat_off         = list(latency_off,      "latency_min",        paste0("Latency lights off (", LATENCY_UNIT, ")"), 1),
  vel             = list(summary_velocity, "max_velocity",       "Max velocity (a.u.)",           1),
  vel_day         = list(summary_velocity, "max_velocity_day",   "Max velocity daytime (a.u.)",   1),
  vel_night       = list(summary_velocity, "max_velocity_night", "Max velocity nighttime (a.u.)", 1)
)

tests <- lapply(variables, function(v) kw_dunn(v[[1]], v[[2]], v[[3]], v[[4]]))
tests_by_experiment <- lapply(variables, function(v)
  kw_dunn_by_experiment(v[[1]], v[[2]], v[[3]], v[[4]]))

results <- lapply(tests, `[[`, "table")   # summary table per variable (used by the plots)


# -----------------------------------------------------------------------------
# 7. Export results
# -----------------------------------------------------------------------------

summary_all   <- rbindlist(results)
kruskal_all   <- rbindlist(lapply(tests, `[[`, "kruskal"))
pairwise_all  <- rbindlist(lapply(tests, `[[`, "pairwise"))
kruskal_exp   <- rbindlist(lapply(tests_by_experiment, `[[`, "kruskal"))
pairwise_exp  <- rbindlist(lapply(tests_by_experiment, `[[`, "pairwise"))

print(summary_all)
print(kruskal_all)

write_xlsx(list(summary               = summary_all,
                kruskal_wallis        = kruskal_all,
                dunn_pairwise         = pairwise_all,
                kruskal_by_experiment = kruskal_exp,
                dunn_by_experiment    = pairwise_exp,
                n_by_experiment       = n_by_experiment),
           file.path(RESULTS_DIR, "ethoscope_statistics.xlsx"))

writeLines(capture.output(sessionInfo()),
           file.path(RESULTS_DIR, "sessionInfo.txt"))


# -----------------------------------------------------------------------------
# 8. Figures
# -----------------------------------------------------------------------------
# Box plots of raw per-fly values (no outliers drawn; individual flies shown
# as jittered points). Letters: Dunn's
# test (Benjamini-Hochberg); conditions sharing a letter do not differ,
# "a" = highest mean.

plot_by_condition <- function(data, y, y_label, file, ylim = NULL,
                              letters_table = NULL) {
  p <- ggplot(data, aes(x = condition, y = {{ y }}, colour = condition)) +
    geom_boxplot(outlier.colour = NA) +
    geom_jitter(alpha = 0.3, position = position_jitter(0.4), size = 2.5) +
    scale_colour_manual(values = CONDITION_COLORS) +
    labs(x = NULL, y = y_label) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  if (!is.null(letters_table)) {
    p <- p + geom_text(data = letters_table,
                       aes(x = condition, y = Inf, label = dunn_group),
                       inherit.aes = FALSE, vjust = 1.5,
                       colour = "gray50", size = 6, fontface = "bold")
  }

  if (!is.null(ylim)) p <- p + coord_cartesian(ylim = ylim)
  print(p)   # show the plot as it is made
  ggsave(file.path(FIGURES_DIR, file), p, width = 7, height = 7)
  invisible(p)
}

plot_scatter <- function(data, x, x_label, y_label, file) {
  p <- ggplot(data, aes(x = {{ x }}, y = n_bouts, colour = condition)) +
    geom_jitter(alpha = 0.4, position = position_jitter(0.4), size = 2.5) +
    scale_colour_manual(values = CONDITION_COLORS) +
    labs(x = x_label, y = y_label) +
    theme_bw() +
    theme(legend.position = "none")
  print(p)
  ggsave(file.path(FIGURES_DIR, file), p, width = 7, height = 7)
  invisible(p)
}

## Sleep amount
plot_by_condition(summary_sleep, sleep_fraction_all * 1440, "Total sleep (min)",
                  "Total sleep.pdf", ylim = c(0, 1000),
                  letters_table = results$sleep_total)
plot_by_condition(summary_sleep, sleep_fraction_l * 720, "Daytime sleep (min)",
                  "Daytime sleep.pdf", ylim = c(0, 500),
                  letters_table = results$sleep_day)
plot_by_condition(summary_sleep, sleep_fraction_d * 720, "Nighttime sleep (min)",
                  "Nighttime sleep.pdf", ylim = c(0, 600),
                  letters_table = results$sleep_night)

## Sleep architecture, whole day
plot_by_condition(summary_bout, mean_bout, "Bout duration (min)",
                  "Bout duration.pdf",
                  letters_table = results$bout_dur)
plot_by_condition(summary_bout, n_bouts, "Bout number",
                  "Bout number.pdf", ylim = c(0, 70),
                  letters_table = results$bout_n)
plot_scatter(summary_bout, mean_bout, "Bout duration (min)", "Bout number",
             "Bout duration vs bout number.pdf")

## Sleep architecture, daytime
plot_by_condition(bout_summary_l, mean_bout_min, "Bout duration daytime (min)",
                  "Bout duration daytime.pdf",
                  letters_table = results$bout_dur_day)
plot_by_condition(bout_summary_l, n_bouts, "Bout number daytime",
                  "Bout number daytime.pdf", ylim = c(0, 40),
                  letters_table = results$bout_n_day)
# Latencies as tested (0 = asleep at the start of the phase,
# 720 min = no sleep during the phase)
plot_by_condition(latency_on, latency_min, paste0("Latency lights on (", LATENCY_UNIT, ")"),
                  "Latency lights on.pdf",
                  letters_table = results$lat_on)

## Sleep architecture, nighttime
plot_by_condition(bout_summary_d, mean_bout_min, "Bout duration nighttime (min)",
                  "Bout duration nighttime.pdf",
                  letters_table = results$bout_dur_night)
plot_by_condition(bout_summary_d, n_bouts, "Bout number nighttime",
                  "Bout number nighttime.pdf", ylim = c(0, 45),
                  letters_table = results$bout_n_night)
plot_by_condition(latency_off, latency_min, paste0("Latency lights off (", LATENCY_UNIT, ")"),
                  "Latency lights off.pdf",
                  letters_table = results$lat_off)

## Maximal velocity
plot_by_condition(summary_velocity, max_velocity, "Max velocity (a.u.)",
                  "Max velocity.pdf",
                  letters_table = results$vel)
plot_by_condition(summary_velocity, max_velocity_day, "Max velocity daytime (a.u.)",
                  "Max velocity daytime.pdf", ylim = c(2, 13),
                  letters_table = results$vel_day)
plot_by_condition(summary_velocity, max_velocity_night, "Max velocity nighttime (a.u.)",
                  "Max velocity nighttime.pdf", ylim = c(2, 10),
                  letters_table = results$vel_night)
