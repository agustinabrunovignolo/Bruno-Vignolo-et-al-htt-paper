# =============================================================================
# Sleep and locomotor activity analysis (DAM system)
#
# Accompanies: <Huntingtin is a cell-autonomous regulator of neuropeptide trafficking and clock output, Bruno-Vignolo et al., Cell Death & Discovery, 2027>
# Correspondence: <Nara Ines Muraro, nmuraro@ibioba-mpsp-conicet.gov.ar>
#
# Overview
#   1. Load Drosophila Activity Monitor (DAM) data and score sleep
#      (>= 5 or 25 min of inactivity; sleepr::sleep_dam_annotation).
#   2. Remove flies that died during the recording.
#   3. Compute per-fly sleep, sleep-bout, and activity.
#   4. Compare genotypes with generalized linear mixed models (glmmTMB),
#      with replicate experiment as a random intercept.
#   5. Export a summary table (estimated marginal means, 95% CI and
#      compact letter display) and box plots for each variable.
#
# Input (in DATA_DIR)
#   - metadata.csv : one row per fly. Columns required by damr
#                       (file, start_datetime, stop_datetime, region_id),
#                       plus `genotype` and `replicate`.
#   - The raw DAM monitor files (MonitorXX.txt) listed in the metadata.
#
# Output
#   - results/summary_statistics.xlsx : one row per variable x genotype
#   - results/sessionInfo.txt         : R and package versions used
#   - figures/*.pdf                   : box plots
#
# Conventions
#   - behavr stores time `t` in seconds. ZT0 = lights on, ZT12 = lights off
#     (12 h light : 12 h dark).
#   - "L" = light phase (ZT0-12), "D" = dark phase (ZT12-24).
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Settings
# -----------------------------------------------------------------------------

DATA_DIR    <- "data"      # folder holding metadatacom.csv and the DAM files
RESULTS_DIR <- "results"
FIGURES_DIR <- "figures"

dir.create(RESULTS_DIR, showWarnings = FALSE)
dir.create(FIGURES_DIR, showWarnings = FALSE)

Sys.setlocale("LC_TIME", "C")   # English date labels on any operating system
set.seed(2026)                  # makes DHARMa residual simulations reproducible

# One colour per genotype, in alphabetical order of genotype names
GENOTYPE_COLORS <- c("grey60", "grey20", "darkorange")


# -----------------------------------------------------------------------------
# 1. Packages
# -----------------------------------------------------------------------------

library(data.table)
library(behavr)        # behavioural data structure
library(damr)          # loading DAM files
library(sleepr)        # sleep scoring and bout analysis
library(ggetho)        # ethogram plots
library(glmmTMB)       # mixed models
library(DHARMa)        # residual diagnostics
library(performance)   # check_normality() of random effects
library(emmeans)       # estimated marginal means
library(multcomp)      # cld()
library(multcompView)  # letter display used by cld()
library(dplyr)         # loaded after multcomp so dplyr::select() is not masked
library(ggplot2)
library(writexl)


# -----------------------------------------------------------------------------
# 2. Load data and score sleep
# -----------------------------------------------------------------------------

metadata <- fread(file.path(DATA_DIR, "metadata.csv"))
metadata <- link_dam_metadata(metadata, result_dir = DATA_DIR)

dt <- load_dam(metadata, FUN = sleepr::sleep_dam_annotation)
summary(dt)

# For 25-min inactivity criterion, run this instead:
dt <- load_dam(metadata, 
               FUN = sleep_dam_annotation, 
               min_time_immobile = 1500) # 1500s = 25 min


# Remove flies that died during the recording.
# curate_dead_animals() also truncates data at death; here we only use it to
# identify dead flies and drop them entirely, keeping the full recording for
# the remaining flies.
dt_alive    <- curate_dead_animals(dt)
removed_ids <- setdiff(dt[, id, meta = TRUE], dt_alive[, id, meta = TRUE])
message(length(removed_ids), " flies removed as dead")

dt <- dt[id %in% unique(dt_alive[, id])]

# Light/dark phase of each time point
dt[, phase := ifelse(t %% hours(24) < hours(12), "L", "D")]

# First 24 h of recording (ZT0 of day 0 to ZT0 of day 1)
dt_24h <- dt[t %between% c(days(0), days(0) + hours(24))]

# Minutes in which the fly was moving (used for the activity metrics)
dt_active <- dt_24h[moving == TRUE]


# -----------------------------------------------------------------------------
# 3. Overview plots (quality control)
# -----------------------------------------------------------------------------

print(
  ggetho(dt, aes(z = activity)) +
    stat_tile_etho() +
    stat_ld_annotations()
)

print(
  ggetho(dt_24h, aes(y = moving, colour = genotype)) +
    stat_pop_etho() +
    stat_ld_annotations() +
    scale_y_continuous(name = "Fraction of time moving") +
    scale_colour_manual(values = GENOTYPE_COLORS) +
    scale_fill_manual(values = GENOTYPE_COLORS) +
    theme_bw()
)

print(
  ggetho(dt_24h, aes(y = asleep, colour = genotype)) +
    stat_pop_etho() +
    stat_ld_annotations() +
    scale_y_continuous(name = "Fraction of time asleep") +
    scale_colour_manual(values = GENOTYPE_COLORS) +
    scale_fill_manual(values = GENOTYPE_COLORS) +
    theme_bw()
)


# -----------------------------------------------------------------------------
# 4. Per-fly metrics
# -----------------------------------------------------------------------------

## 4.1 Sleep amount -----------------------------------------------------------
# Fraction of time asleep over the whole day, light phase and dark phase.
# Note: computed over the full recording (dt); bout and activity metrics below
# use only the first 24 h (dt_24h).
summary_sleep <- rejoin(dt[, .(
  sleep_fraction_all = mean(asleep),
  sleep_fraction_l   = mean(asleep[phase == "L"]),
  sleep_fraction_d   = mean(asleep[phase == "D"])
), by = id])

## 4.2 Sleep bouts --------------------------------------------------------------
bout_dt <- bout_analysis(asleep, dt_24h)
bout_dt <- bout_dt[asleep == TRUE, -"asleep"]   # keep sleep bouts only
bout_dt[, phase := ifelse(t %% hours(24) < hours(12), "L", "D")]

# Whole day: number of bouts and mean bout duration (minutes)
summary_bout <- rejoin(bout_dt[, .(
  n_bouts   = .N,
  mean_bout = mean(duration) / 60
), by = id])

# Per phase. Times and durations are in seconds.
summarise_bouts <- function(bouts) {
  bouts[, .(
    latency                 = t[1],                    # start of first bout
    first_bout_length       = duration[1],
    latency_to_longest_bout = t[which.max(duration)],
    length_longest_bout     = max(duration),
    n_bouts                 = .N,
    mean_bout_length        = mean(duration)
  ), by = id]
}

bout_summary_l <- rejoin(summarise_bouts(bout_dt[phase == "L"]))
bout_summary_d <- rejoin(summarise_bouts(bout_dt[phase == "D"]))

# Sleep latency after lights on: minutes from ZT0 to the first daytime bout
bout_summary_l[, latency_min := latency / 60]

## 4.3 Sleep latency after lights off --------------------------------------------
# Minutes from ZT12 to the first sleep bout that is ongoing at night.
#   - Fly already asleep at ZT12 (bout started before ZT12 and continues
#     past it): latency = 0.
#   - Fly that never slept during the night: latency = 720 (whole dark phase).
bout_dt[, start_zt := t %% hours(24)]
bout_dt[, end_zt   := start_zt + duration]

night_latency <- bout_dt[end_zt > hours(12), .(
  latency_min    = max(0, min(start_zt) - hours(12)) / 60,
  asleep_at_ZT12 = any(start_zt < hours(12))
), by = id]

fly_metadata <- dt_24h[meta = TRUE]
fly_metadata <- fly_metadata[id %in% unique(dt_24h$id)]

night_lat <- merge(fly_metadata, night_latency, by = "id", all.x = TRUE)
night_lat[, slept_at_night := !is.na(latency_min)]
night_lat[slept_at_night == FALSE, `:=`(latency_min = 720, asleep_at_ZT12 = FALSE)]

# Check: sample size, flies asleep at lights off, flies that never slept
night_lat[, .(
  n                 = .N,
  prop_asleep_ZT12  = mean(asleep_at_ZT12),
  no_night_sleep    = sum(!slept_at_night),
  median_latency    = median(latency_min)
), by = genotype]

## 4.4 Locomotor activity --------------------------------------------------------
# Computed on minutes in which the fly was moving.
#   total_activity : activity index = mean crossings per active minute
summary_activity <- rejoin(dt_active[, .(
  minutes_active    = .N,
  total_activity    = mean(activity),
  activity_daytime  = mean(activity[phase == "L"]),
  activity_nightime = mean(activity[phase == "D"])
), by = id])

# DAM monitor number, extracted from the fly id
# (id format: "<datetime>|MonitorXX.txt|<channel>")
summary_activity[, monitor := factor(sub("^[^|]*\\|Monitor(\\d+).*$", "\\1", id))]


# -----------------------------------------------------------------------------
# 5. Helper functions for statistics
# -----------------------------------------------------------------------------

# Residual diagnostics: DHARMa simulated residuals and normality of the
# random effects.
diagnose <- function(model, title) {
  plot(simulateResiduals(model), title = title)
  print(check_normality(model, effects = "random"))
  invisible(NULL)
}

# Summary table for one model: estimated marginal means per genotype
# (back-transformed to the response scale), 95% CI, and compact letter
# display from Sidak-adjusted pairwise comparisons (genotypes that share a
# letter do not differ; "a" = highest mean).
#
# `conversion` rescales the means and CI (e.g. sleep fraction x 720 = minutes
# of sleep in a 12 h phase). Sample size is taken from the data actually used
# to fit the model.
#
# Note: for zero-inflated models, type = "response" returns the mean of the
# conditional (non-zero) component.
summary_table <- function(model, label, conversion = 1) {

  emm     <- emmeans(model, ~ genotype, type = "response")
  cld_df  <- as.data.frame(cld(emm, Letters = letters, adjust = "sidak",
                               decreasing = TRUE))

  n_per_genotype <- as.data.frame(table(genotype = model$frame$genotype),
                                  responseName = "n",
                                  stringsAsFactors = FALSE)

  cld_df %>%
    dplyr::rename(estimate = dplyr::any_of(c("response", "emmean", "prop",
                                             "rate", "prob"))) %>%
    dplyr::rename_with(~ "lower_CI", dplyr::matches("LCL|lower\\.CL")) %>%
    dplyr::rename_with(~ "upper_CI", dplyr::matches("UCL|upper\\.CL")) %>%
    dplyr::mutate(genotype = as.character(genotype)) %>%
    dplyr::left_join(n_per_genotype, by = "genotype") %>%
    dplyr::mutate(
      variable  = label,
      family    = family(model)$family,
      estimate  = estimate * conversion,
      lower_CI  = lower_CI * conversion,
      upper_CI  = upper_CI * conversion,
      cld_group = trimws(.group),
      genotype  = factor(genotype)
    ) %>%
    dplyr::arrange(genotype) %>%
    dplyr::select(variable, genotype, n, estimate, lower_CI, upper_CI,
                  cld_group, family)
}

results <- list()   # one summary table per variable, combined at the end


# -----------------------------------------------------------------------------
# 6. Statistical models: sleep amount
# -----------------------------------------------------------------------------
# Sleep fractions are proportions in (0, 1) -> beta regression.

## Total sleep (minutes per 24 h) -------------------------------------------------
m_sleep_total <- glmmTMB(sleep_fraction_all ~ genotype + (1 | replicate),
                         family = beta_family(),
                         data   = summary_sleep)
diagnose(m_sleep_total, "Total sleep")
results$sleep_total <- summary_table(m_sleep_total, "Total sleep (min)",
                                     conversion = 1440)

## Daytime sleep (minutes per 12 h) -----------------------------------------------
m_sleep_day <- glmmTMB(sleep_fraction_l ~ genotype + (1 | replicate),
                       family = beta_family(),
                       data   = summary_sleep)

diagnose(m_sleep_day, "Daytime sleep")
results$sleep_day <- summary_table(m_sleep_day, "Daytime sleep (min)",
                                   conversion = 720)

## Nighttime sleep (minutes per 12 h) ---------------------------------------------
# Some flies sleep 0% or 100% of the night, which the beta distribution does
# not allow. Values are squeezed into (0, 1) following
# Smithson & Verkuilen (2006): y' = (y * (N - 1) + 0.5) / N.
n_obs <- nrow(summary_sleep)
summary_sleep[, sleep_fraction_d_trans := (sleep_fraction_d * (n_obs - 1) + 0.5) / n_obs]

m_sleep_night <- glmmTMB(sleep_fraction_d_trans ~ genotype + (1 | replicate),
                         dispformula = ~ genotype,
                         family      = beta_family(),
                         data        = summary_sleep)
diagnose(m_sleep_night, "Nighttime sleep")
results$sleep_night <- summary_table(m_sleep_night, "Nighttime sleep (min)",
                                     conversion = 720)


# -----------------------------------------------------------------------------
# 7. Statistical models: sleep architecture
# -----------------------------------------------------------------------------
# Bout durations and latencies are positive and right-skewed -> lognormal
# (Gamma compared by AIC). Bout numbers are counts -> negative binomial.
# All models allow genotype-specific dispersion.

## Bout duration, whole day (min) -------------------------------------------------
m_bout_dur <- glmmTMB(mean_bout ~ genotype + (1 | replicate),
                      dispformula = ~ genotype,
                      family      = lognormal(),
                      data        = summary_bout)
m_bout_dur_gamma <- update(m_bout_dur, family = Gamma(link = "log"))
AIC(m_bout_dur, m_bout_dur_gamma)

diagnose(m_bout_dur, "Bout duration")
results$bout_dur <- summary_table(m_bout_dur, "Bout duration (min)")

## Bout number, whole day ---------------------------------------------------------
m_bout_n <- glmmTMB(n_bouts ~ genotype + (1 | replicate),
                    dispformula = ~ genotype,
                    family      = nbinom2,
                    data        = summary_bout)
diagnose(m_bout_n, "Bout number")
results$bout_n <- summary_table(m_bout_n, "Bout number")

## Bout duration, daytime (min) ---------------------------------------------------
m_bout_dur_day <- glmmTMB(mean_bout_length ~ genotype + (1 | replicate),
                          dispformula = ~ genotype,
                          family      = lognormal(link = "log"),
                          data        = bout_summary_l)
m_bout_dur_day_gamma <- update(m_bout_dur_day, family = Gamma(link = "log"))
AIC(m_bout_dur_day, m_bout_dur_day_gamma)

diagnose(m_bout_dur_day, "Bout duration daytime")
results$bout_dur_day <- summary_table(m_bout_dur_day, "Bout duration daytime (min)",
                                      conversion = 1 / 60)   # seconds -> minutes

## Bout number, daytime -----------------------------------------------------------
m_bout_n_day <- glmmTMB(n_bouts ~ genotype + (1 | replicate),
                        dispformula = ~ genotype,
                        family      = nbinom2,
                        data        = bout_summary_l)
diagnose(m_bout_n_day, "Bout number daytime")
results$bout_n_day <- summary_table(m_bout_n_day, "Bout number daytime")

## Sleep latency after lights on (min) --------------------------------------------
# Zero-inflated lognormal: flies asleep at ZT0 have latency = 0.
m_lat_on <- glmmTMB(latency_min ~ genotype + (1 | replicate),
                    ziformula   = ~ genotype,
                    dispformula = ~ genotype,
                    family      = lognormal(link = "log"),
                    data        = bout_summary_l)
diagnose(m_lat_on, "Latency lights on")
results$lat_on <- summary_table(m_lat_on, "Latency lights on (min)")

## Bout duration, nighttime (min) -------------------------------------------------
m_bout_dur_night <- glmmTMB(mean_bout_length ~ genotype + (1 | replicate),
                            dispformula = ~ genotype,
                            family      = lognormal(link = "log"),
                            data        = bout_summary_d)

diagnose(m_bout_dur_night, "Bout duration nighttime")
results$bout_dur_night <- summary_table(m_bout_dur_night,
                                        "Bout duration nighttime (min)",
                                        conversion = 1 / 60)

## Bout number, nighttime ---------------------------------------------------------
m_bout_n_night <- glmmTMB(n_bouts ~ genotype + (1 | replicate),
                          dispformula = ~ genotype,
                          family      = nbinom2,
                          data        = bout_summary_d)


diagnose(m_bout_n_night, "Bout number nighttime")
results$bout_n_night <- summary_table(m_bout_n_night, "Bout number nighttime")

## Sleep latency after lights off (min) -------------------------------------------
# Hurdle Gamma model: the zero-inflation part models the probability of
# being asleep at lights off (latency = 0); the Gamma part models latency
# for the remaining flies.
m_lat_off <- glmmTMB(latency_min ~ genotype + (1 | replicate),
                     ziformula   = ~ genotype,
                     dispformula = ~ genotype,
                     family      = ziGamma(link = "log"),
                     data        = night_lat)
diagnose(m_lat_off, "Latency lights off")
summary(m_lat_off)
results$lat_off <- summary_table(m_lat_off, "Latency lights off (min)")


# -----------------------------------------------------------------------------
# 8. Statistical models: locomotor activity
# -----------------------------------------------------------------------------


## Activity index (counts per active minute) ------------------------------------
# Residuals showed structure by DAM monitor, so monitor nested within
# replicate is added as a random effect.
m_act_index <- glmmTMB(total_activity ~ genotype + (1 | replicate) +
                         (1 | replicate:monitor),
                       dispformula = ~ genotype,
                       family      = Gamma(link = "log"),
                       data        = summary_activity)
VarCorr(m_act_index)

# Simulate residuals conditional on the fitted random effects
set_simcodes(m_act_index$obj, val = "fix")
diagnose(m_act_index, "Activity index")
results$act_index <- summary_table(m_act_index, "Activity index")

## Activity index, daytime ------------------------------------------------------
m_act_day <- glmmTMB(activity_daytime ~ genotype + (1 | replicate),
                     dispformula = ~ genotype,
                     family      = lognormal(link = "log"),
                     data        = summary_activity)
m_act_day_gamma <- update(m_act_day, family = Gamma(link = "log"))
AIC(m_act_day, m_act_day_gamma)

diagnose(m_act_day, "Activity index daytime")
results$act_day <- summary_table(m_act_day, "Activity index daytime")

## Activity index, nighttime ----------------------------------------------------
m_act_night <- glmmTMB(activity_nightime ~ genotype + (1 | replicate),
                       dispformula = ~ genotype,
                       family      = Gamma(link = "log"),
                       data        = summary_activity)
m_act_night_t <- update(m_act_night, family = t_family())
AIC(m_act_night, m_act_night_t)

diagnose(m_act_night, "Activity index nighttime")
results$act_night <- summary_table(m_act_night, "Activity index nighttime")


# -----------------------------------------------------------------------------
# 9. Export results
# -----------------------------------------------------------------------------

results_table <- bind_rows(results)
print(results_table)

write_xlsx(results_table, file.path(RESULTS_DIR, "summary_statistics.xlsx"))
writeLines(capture.output(sessionInfo()),
           file.path(RESULTS_DIR, "sessionInfo.txt"))


# -----------------------------------------------------------------------------
# 10. Figures
# -----------------------------------------------------------------------------
# Box plots of raw per-fly values (no outliers drawn; individual flies shown
# as jittered points).

plot_by_genotype <- function(data, y, y_label, file, ylim = NULL) {
  p <- ggplot(data, aes(x = genotype, y = {{ y }}, colour = genotype)) +
    geom_boxplot(outlier.colour = NA) +
    geom_jitter(alpha = 0.3, position = position_jitter(0.4), size = 2.5) +
    scale_colour_manual(values = GENOTYPE_COLORS) +
    labs(x = "Genotype", y = y_label) +
    theme_bw()
  if (!is.null(ylim)) p <- p + coord_cartesian(ylim = ylim)
  ggsave(file.path(FIGURES_DIR, file), p, width = 7, height = 7)
  p
}

plot_scatter <- function(data, x_label, y_label, file) {
  p <- ggplot(data, aes(x = mean_bout_length / 60, y = n_bouts, colour = genotype)) +
    geom_jitter(alpha = 0.4, position = position_jitter(0.4), size = 2.5) +
    scale_colour_manual(values = GENOTYPE_COLORS) +
    labs(x = x_label, y = y_label) +
    theme_bw() +
    theme(legend.position = "none")
  ggsave(file.path(FIGURES_DIR, file), p, width = 7, height = 7)
  p
}

## Sleep amount
plot_by_genotype(summary_sleep, sleep_fraction_all * 1440, "Total sleep (min)",
                 "Total sleep.pdf", ylim = c(0, 1500))
plot_by_genotype(summary_sleep, sleep_fraction_l * 720, "Daytime sleep (min)",
                 "Daytime sleep.pdf", ylim = c(0, 800))
plot_by_genotype(summary_sleep, sleep_fraction_d * 720, "Nighttime sleep (min)",
                 "Nighttime sleep.pdf", ylim = c(0, 800))

## Sleep architecture, whole day
plot_by_genotype(summary_bout, mean_bout, "Bout duration (min)",
                 "Bout duration.pdf", ylim = c(5, 120))
plot_by_genotype(summary_bout, n_bouts, "Bout number",
                 "Bout number.pdf", ylim = c(8, 105))

## Sleep architecture, daytime
plot_by_genotype(bout_summary_l, mean_bout_length / 60, "Bout duration daytime (min)",
                 "Bout duration daytime.pdf", ylim = c(5, 120))
plot_by_genotype(bout_summary_l, n_bouts, "Bout number daytime",
                 "Bout number daytime.pdf", ylim = c(5, 60))
plot_by_genotype(bout_summary_l, latency_min, "Latency lights on (min)",
                 "Latency lights on.pdf", ylim = c(0, 150))
plot_scatter(bout_summary_l, "Bout duration daytime (min)", "Bout number daytime",
             "Bout duration vs bout number daytime.pdf")

## Sleep architecture, nighttime
plot_by_genotype(bout_summary_d, mean_bout_length / 60, "Bout duration nighttime (min)",
                 "Bout duration nighttime.pdf", ylim = c(5, 400))
plot_by_genotype(bout_summary_d, n_bouts, "Bout number nighttime",
                 "Bout number nighttime.pdf", ylim = c(0, 60))
# Time from ZT12 to the start of the first bout beginning in the dark phase
plot_by_genotype(bout_summary_d, latency / 60 - 720, "Latency lights off (min)",
                 "Latency lights off.pdf", ylim = c(0, 100))
plot_scatter(bout_summary_d, "Bout duration nighttime (min)", "Bout number nighttime",
             "Bout duration vs bout number nighttime.pdf")

## Activity

plot_by_genotype(summary_activity, total_activity,
                 "Activity index (counts per active minute)",
                 "Activity index.pdf")
plot_by_genotype(summary_activity, activity_daytime, "Activity index daytime",
                 "Activity index daytime.pdf")
plot_by_genotype(summary_activity, activity_nightime, "Activity index nighttime",
                 "Activity index nighttime.pdf")

