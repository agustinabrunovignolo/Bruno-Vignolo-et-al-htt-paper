# =============================================================================
# Circadian rhythm analysis in constant darkness (DAM system)
#
# Accompanies: Huntingtin is a cell-autonomous regulator of neuropeptide
#              trafficking and clock output. Bruno-Vignolo et al.,
#              Cell Death & Discovery, 2027.
# Correspondence: Nara Ines Muraro, nmuraro@ibioba-mpsp-conicet.gov.ar
#
# Overview
#   1. Load DAM activity data recorded in constant darkness (DD).
#   2. Remove flies that died during the recording.
#   3. Plot double-plotted actograms for every fly.
#   4. Compute a chi-square periodogram per fly (zeitgebr). A fly is
#      rhythmic if its periodogram has a peak above the significance
#      threshold; its period is the highest significant peak and its rhythm
#      strength is power - significance threshold at that peak.
#   5. Compare genotypes with generalized linear models (glmmTMB):
#        - proportion of rhythmic flies (all flies)
#        - period and rhythm strength (rhythmic flies only)
#      Experimental replicate is included as a fixed effect (few replicates
#      per experiment). For every variable, a genotype x replicate interaction
#      is tested with a likelihood-ratio test and kept when p < 0.05; in that
#      case genotypes are also compared within each replicate.
#   6. Export tables and figures.
#
# Input (in DATA_DIR)
#   - metadata.csv : one row per fly. Columns required by damr
#                    (file, start_datetime, stop_datetime, region_id),
#                    plus `genotype` and `replicate`. start_datetime and
#                    stop_datetime must delimit the DD days to analyse.
#   - The raw DAM monitor files (MonitorXX.txt) listed in the metadata.
#
# Output
#   - results/circadian_statistics.xlsx, with sheets:
#       summary                 estimates (averaged over replicates), 95% CI,
#                               compact letter display, n
#       manuscript_table        rhythmicity, raw mean +/- SD or SEM of rhythm
#                               strength and period, and significance letters
#       interaction_tests       genotype x replicate test and model used
#       per_replicate_tests     pairwise comparisons within each replicate
#       estimates_by_replicate  estimates per genotype in each replicate
#       rhythmicity_counts      rhythmic / total flies per genotype and replicate
#       per_fly                 rhythmicity, period and strength of every fly
#   - results/sessionInfo.txt : R and package versions used
#   - figures/*.pdf           : actograms, periodograms and box plots
#
# Conventions
#   - behavr stores time `t` in seconds; periods are reported in hours.
# =============================================================================

# -----------------------------------------------------------------------------
# 0. Packages
# -----------------------------------------------------------------------------

library(data.table)
library(behavr)        # behavioural data structure
library(damr)          # loading DAM files
library(sleepr)        # curate_dead_animals()
library(zeitgebr)      # periodograms
library(ggetho)        # actograms and periodogram plots
library(glmmTMB)       # generalized linear models
library(DHARMa)        # residual diagnostics
library(emmeans)       # estimated marginal means
library(multcomp)      # cld()
library(multcompView)  # letter display used by cld()
library(dplyr)         # loaded after multcomp so dplyr::select() is not masked
library(ggplot2)
library(writexl)


# -----------------------------------------------------------------------------
# 1. Settings
# -----------------------------------------------------------------------------

DATA_DIR    <- "data"      # folder holding metadata.csv and the DAM files
RESULTS_DIR <- "results"
FIGURES_DIR <- "figures"

# Periodogram settings
PERIOD_RANGE  <- c(hours(16), hours(32))  # periods tested
RESAMPLE_RATE <- 1 / mins(15)             # data binned in 15-min intervals
ALPHA         <- 0.01                     # significance level of the periodogram

dir.create(RESULTS_DIR, showWarnings = FALSE)
dir.create(FIGURES_DIR, showWarnings = FALSE)

Sys.setlocale("LC_TIME", "C")   # English date labels on any operating system
set.seed(2026)                  # makes DHARMa residual simulations reproducible

# One colour per genotype, in alphabetical order of genotype names
GENOTYPE_COLORS <- c("grey60", "grey40", "darkorange")

# Spread shown in the summary table for the manuscript: "SD" or "SEM"
TABLE_SPREAD <- "SEM"



# -----------------------------------------------------------------------------
# 2. Load data
# -----------------------------------------------------------------------------

metadata <- fread(file.path(DATA_DIR, "metadata.csv"))
metadata <- link_dam_metadata(metadata, result_dir = DATA_DIR)

dt <- load_dam(metadata)
summary(dt)

# curate_dead_animals() needs a `moving` column
dt[, moving := activity > 0]

# Remove flies that died during the recording.
# curate_dead_animals() also truncates data at death; here we only use it to
# identify dead flies and drop them entirely.
dt_alive    <- curate_dead_animals(dt)
removed_ids <- setdiff(dt[, id, meta = TRUE], dt_alive[, id, meta = TRUE])
message(length(removed_ids), " flies removed as dead")

dt <- dt[id %in% unique(dt_alive[, id])]

# Short numeric identifier per fly (for actogram and periodogram panels)
fly_meta <- dt[meta = TRUE][id %in% unique(dt$id)]
fly_meta[, uid := seq_len(.N)]
fly_meta[, replicate := factor(replicate)]
fly_meta[, genotype  := factor(genotype)]
setmeta(dt, fly_meta)

# Flies per genotype and replicate
table(fly_meta$genotype, fly_meta$replicate)


# -----------------------------------------------------------------------------
# 3. Actograms
# -----------------------------------------------------------------------------
# Double-plotted actograms, one panel per fly. Grey/black bars mark
# subjective day/night.

actograms <- ggetho(dt, aes(z = moving), multiplot = 2) +
  stat_bar_tile_etho() +
  stat_ld_annotations(ld_colours = c("grey70", "black"), outline = NA) +
  facet_wrap(~ genotype + uid, ncol = 8,
             labeller = label_wrap_gen(multi_line = FALSE))
print(actograms)
ggsave(file.path(FIGURES_DIR, "Actograms.pdf"), actograms,
       width = 16, height = 2 * ceiling(nrow(fly_meta) / 8), limitsize = FALSE)


# -----------------------------------------------------------------------------
# 4. Periodograms
# -----------------------------------------------------------------------------

per_dt <- periodogram(activity, dt,
                      FUN           = chi_sq_periodogram,
                      period_range  = PERIOD_RANGE,
                      resample_rate = RESAMPLE_RATE,
                      alpha         = ALPHA)

# Number the significant peaks of each fly (1 = highest)
per_dt <- find_peaks(per_dt)

## Individual periodograms ----------------------------------------------------
p_individual <- ggperio(per_dt) +
  geom_line(aes(group = id, colour = genotype)) +
  geom_peak(col = "black") +
  geom_line(aes(y = signif_threshold)) +
  scale_colour_manual(values = GENOTYPE_COLORS) +
  facet_wrap(~ uid, ncol = 8)
print(p_individual)
ggsave(file.path(FIGURES_DIR, "Periodograms individual.pdf"), p_individual,
       width = 16, height = 2 * ceiling(nrow(fly_meta) / 8), limitsize = FALSE)

## Average periodogram per genotype -------------------------------------------
p_population <- ggperio(per_dt, aes(y = power - signif_threshold,
                                    colour = genotype)) +
  stat_pop_etho() +
  scale_colour_manual(values = GENOTYPE_COLORS) +
  scale_fill_manual(values = GENOTYPE_COLORS) +
  labs(y = "Power - significance threshold") +
  theme_bw()
print(p_population)
ggsave(file.path(FIGURES_DIR, "Periodogram population.pdf"), p_population,
       width = 7, height = 5)


# -----------------------------------------------------------------------------
# 5. Per-fly circadian parameters
# -----------------------------------------------------------------------------
# Rhythmic fly: at least one significant periodogram peak.
# Period (h) and rhythm strength are taken at the highest significant peak.
peaks <- per_dt[peak == 1, .(
  period_h     = period / 3600,
  power_signif = power - signif_threshold
), by = id]

per_fly <- merge(fly_meta, peaks, by = "id", all.x = TRUE)
per_fly[, rhythmic := as.integer(!is.na(period_h))]

rhythmic_flies <- per_fly[rhythmic == 1]

# Rhythmic / total flies per genotype and replicate
rhythmicity_counts <- per_fly[, .(
  n_total     = .N,
  n_rhythmic  = sum(rhythmic),
  pct_rhythmic = round(100 * mean(rhythmic), 1)
), by = .(genotype, replicate)][order(genotype, replicate)]
print(rhythmicity_counts)


# -----------------------------------------------------------------------------
# 6. Helper functions for statistics (same as in the sleep analysis script)
# -----------------------------------------------------------------------------

# Rename the estimate and CI columns of an emmeans table to fixed names and
# rescale them by `conversion`.
tidy_emmeans <- function(df, conversion = 1) {
  df %>%
    dplyr::rename(estimate = dplyr::any_of(c("response", "emmean", "prop",
                                             "rate", "prob"))) %>%
    dplyr::rename_with(~ "lower_CI", dplyr::matches("LCL|lower\\.CL")) %>%
    dplyr::rename_with(~ "upper_CI", dplyr::matches("UCL|upper\\.CL")) %>%
    dplyr::mutate(estimate = estimate * conversion,
                  lower_CI = lower_CI * conversion,
                  upper_CI = upper_CI * conversion)
}

# Summary table for one model: estimated marginal means per genotype
# (back-transformed to the response scale and averaged over replicates),
# 95% CI, and compact letter display from Sidak-adjusted pairwise comparisons
# (genotypes that share a letter do not differ; "a" = highest mean).
# Sample size is taken from the data used to fit the model.
summary_table <- function(model, label, conversion = 1) {

  emm    <- emmeans(model, ~ genotype, type = "response")
  cld_df <- as.data.frame(cld(emm, Letters = letters, adjust = "sidak",
                              decreasing = TRUE))

  n_per_genotype <- as.data.frame(table(genotype = model$frame$genotype),
                                  responseName = "n",
                                  stringsAsFactors = FALSE)

  tidy_emmeans(cld_df, conversion) %>%
    dplyr::mutate(genotype = as.character(genotype)) %>%
    dplyr::left_join(n_per_genotype, by = "genotype") %>%
    dplyr::mutate(
      variable  = label,
      family    = family(model)$family,
      cld_group = trimws(.group),
      genotype  = factor(genotype)
    ) %>%
    dplyr::arrange(genotype) %>%
    dplyr::select(variable, genotype, n, estimate, lower_CI, upper_CI,
                  cld_group, family)
}

# Fit, test and summarise one variable.
#   response    : left-hand side of the model, as text (a column name)
#   family      : glmmTMB family
#   dispformula : dispersion model, the same in both candidate models
#                 (use ~ 1 for binomial data)
#   conversion  : rescales estimates (e.g. proportion x 100 = percentage)
#
# Two models are fitted, genotype + replicate and genotype * replicate. The
# interaction model is kept if the likelihood-ratio test gives p < 0.05 and
# the model converged. The model kept is checked with DHARMa.
analyse_variable <- function(data, response, family, label,
                             dispformula = ~ genotype,
                             conversion  = 1) {

  f_add <- as.formula(paste(response, "~ genotype + replicate"))
  f_int <- as.formula(paste(response, "~ genotype * replicate"))

  m_add <- glmmTMB(f_add, family = family, dispformula = dispformula,
                   data = data)
  m_int <- tryCatch(
    glmmTMB(f_int, family = family, dispformula = dispformula, data = data),
    error = function(e) NULL)

  int_converged <- !is.null(m_int) && isTRUE(m_int$sdr$pdHess)

  if (int_converged) {
    lrt   <- anova(m_add, m_int)
    p_int <- lrt[["Pr(>Chisq)"]][2]
  } else {
    lrt   <- NULL
    p_int <- NA_real_
  }

  use_interaction <- int_converged && !is.na(p_int) && p_int < 0.05
  model <- if (use_interaction) m_int else m_add

  cat(sprintf("\n=== %s ===\n", label))
  if (int_converged) {
    print(lrt)
    cat(sprintf("Genotype x replicate interaction: p = %.3g -> %s model\n",
                p_int, if (use_interaction) "interaction" else "additive"))
  } else {
    cat("Interaction model did not converge -> additive model\n")
  }
  if (!isTRUE(model$sdr$pdHess)) {
    warning(label, ": the model kept did not converge properly; check it.")
  }

  # Diagnostics
  plot(simulateResiduals(model), title = label)

  # Estimates and pairwise comparisons within each replicate
  emm_by_rep <- emmeans(model, ~ genotype | replicate, type = "response")

  per_rep <- as.data.frame(pairs(emm_by_rep, adjust = "sidak", reverse = TRUE))
  per_rep <- cbind(variable = label, per_rep)

  by_rep <- tidy_emmeans(as.data.frame(emm_by_rep), conversion)
  by_rep <- cbind(variable = label, by_rep)

  interaction_test <- data.frame(
    variable      = label,
    family        = family(model)$family,
    p_interaction = p_int,
    model_used    = if (use_interaction) "genotype * replicate"
                    else "genotype + replicate"
  )

  list(model            = model,
       lrt              = lrt,
       table            = summary_table(model, label, conversion),
       interaction_test = interaction_test,
       per_replicate    = per_rep,
       by_replicate     = by_rep)
}


# -----------------------------------------------------------------------------
# 7. Statistical models
# -----------------------------------------------------------------------------
# Families:
#   - Rhythmicity: rhythmic yes/no per fly -> binomial (logistic regression).
#     If a genotype has 0% or 100% rhythmic flies in a replicate, the model
#     cannot estimate it (check rhythmicity_counts); compare proportions with
#     Fisher's exact test instead.
#   - Period: close to 24 h and symmetric -> gaussian. If DHARMa shows
#     outliers or heavy tails, use family = t_family() instead.
#   - Rhythm strength (power - threshold): positive, right-skewed -> Gamma.
# If DHARMa shows heterogeneous variance between genotype x replicate cells
# (Levene test significant), use dispformula = ~ genotype * replicate.

fits <- list()

fits$rhythmic <- analyse_variable(
  per_fly, "rhythmic", family = binomial(link = "logit"),
  dispformula = ~ 1,
  label = "Rhythmic flies (%)", conversion = 100)

fits$period <- analyse_variable(
  rhythmic_flies, "period_h", family = gaussian(),
  label = "Period (h)")

fits$strength <- analyse_variable(
  rhythmic_flies, "power_signif", family = Gamma(link = "log"),
  label = "Rhythm strength (power - threshold)")


# -----------------------------------------------------------------------------
# 8. Export results
# -----------------------------------------------------------------------------

results <- lapply(fits, `[[`, "table")   # summary table per variable (used by the plots)

summary_all       <- bind_rows(results)
interaction_tests <- bind_rows(lapply(fits, `[[`, "interaction_test"))
per_replicate     <- bind_rows(lapply(fits, `[[`, "per_replicate"))
by_replicate      <- bind_rows(lapply(fits, `[[`, "by_replicate"))

print(summary_all)
print(interaction_tests)

## Summary table for the manuscript --------------------------------------------
# Raw mean and spread (SD or SEM, see TABLE_SPREAD) per genotype; significance
# letters from the models (compact letter display, Sidak-adjusted).
spread_fun <- if (TABLE_SPREAD == "SEM") {
  function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
} else {
  function(x) sd(x, na.rm = TRUE)
}

manuscript_table <- per_fly[, .(
  rhythmicity_pct = round(100 * mean(rhythmic), 2),
  total_flies     = .N,
  rhythmic_flies  = sum(rhythmic),
  strength_mean   = round(mean(power_signif, na.rm = TRUE), 2),
  strength_spread = round(spread_fun(power_signif), 2),
  period_mean     = round(mean(period_h, na.rm = TRUE), 2),
  period_spread   = round(spread_fun(period_h), 2)
), by = genotype]

letters_of <- function(tbl) {
  data.table(genotype = as.character(tbl$genotype), letter = tbl$cld_group)
}
manuscript_table[, genotype := as.character(genotype)]
manuscript_table <- merge(manuscript_table,
                          setnames(letters_of(results$strength), "letter", "strength_letters"),
                          by = "genotype")
manuscript_table <- merge(manuscript_table,
                          setnames(letters_of(results$period), "letter", "period_letters"),
                          by = "genotype")
manuscript_table <- manuscript_table[order(genotype)]

setcolorder(manuscript_table, c("genotype", "rhythmicity_pct", "total_flies",
                                "rhythmic_flies", "strength_mean",
                                "strength_spread", "strength_letters",
                                "period_mean", "period_spread",
                                "period_letters"))
setnames(manuscript_table,
         c("Genotype", "Rhythmicity (%)", "Total flies", "Rhythmic flies",
           "Power-Significance mean", paste("Power-Significance", TABLE_SPREAD),
           "Power-Significance significance",
           "Period mean (h)", paste("Period", TABLE_SPREAD, "(h)"),
           "Period significance"))
print(manuscript_table)

per_fly_export <- per_fly[, .(id, uid, genotype, replicate, rhythmic,
                              period_h, power_signif)]

write_xlsx(list(summary                = summary_all,
                interaction_tests      = interaction_tests,
                per_replicate_tests    = per_replicate,
                estimates_by_replicate = by_replicate,
                manuscript_table       = manuscript_table,
                rhythmicity_counts     = rhythmicity_counts,
                per_fly                = per_fly_export),
           file.path(RESULTS_DIR, "circadian_statistics.xlsx"))

writeLines(capture.output(sessionInfo()),
           file.path(RESULTS_DIR, "sessionInfo.txt"))


# -----------------------------------------------------------------------------
# 9. Figures
# -----------------------------------------------------------------------------
# Box plots of per-fly values (rhythmic flies only), one point shape per
# replicate. Letters: compact letter display from `results` (when the
# interaction model was used, letters refer to estimates averaged over
# replicates; see per_replicate_tests for comparisons within each replicate).

plot_by_genotype <- function(data, y, y_label, file, ylim = NULL,
                             letters_table = NULL) {
  p <- ggplot(data, aes(x = genotype, y = {{ y }}, colour = genotype)) +
    geom_boxplot(outlier.colour = NA) +
    geom_jitter(aes(shape = replicate), alpha = 0.4,
                position = position_jitter(0.4), size = 2.5) +
    scale_colour_manual(values = GENOTYPE_COLORS) +
    labs(x = "Genotype", y = y_label, shape = "Replicate") +
    theme_bw()

  if (!is.null(letters_table)) {
    p <- p + geom_text(data = letters_table,
                       aes(x = genotype, y = Inf, label = cld_group),
                       inherit.aes = FALSE, vjust = 1.5,
                       colour = "gray50", size = 6, fontface = "bold")
  }

  if (!is.null(ylim)) p <- p + coord_cartesian(ylim = ylim)
  print(p)   # show the plot as it is made
  ggsave(file.path(FIGURES_DIR, file), p, width = 7, height = 7)
  invisible(p)
}

## Period and rhythm strength
plot_by_genotype(rhythmic_flies, period_h, "Period (h)", "Period.pdf",
                 letters_table = results$period)
plot_by_genotype(rhythmic_flies, power_signif,
                 "Rhythm strength (power - threshold)", "Rhythm strength.pdf",
                 ylim = c(0, 700), letters_table = results$strength)

## Percentage of rhythmic flies (bars: pooled over replicates)
pct_rhythmic <- per_fly[, .(pct = 100 * mean(rhythmic), n = .N), by = genotype]

p_rhythmic <- ggplot(pct_rhythmic, aes(x = genotype, y = pct, fill = genotype)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = paste0("n = ", n)), y = 3, colour = "white") +
  geom_text(data = results$rhythmic,
            aes(x = genotype, y = Inf, label = cld_group),
            inherit.aes = FALSE, vjust = 1.5,
            colour = "gray50", size = 6, fontface = "bold") +
  scale_fill_manual(values = GENOTYPE_COLORS) +
  coord_cartesian(ylim = c(0, 110)) +
  labs(x = "Genotype", y = "Rhythmic flies (%)") +
  theme_bw() +
  theme(legend.position = "none")
print(p_rhythmic)
ggsave(file.path(FIGURES_DIR, "Rhythmic flies.pdf"), p_rhythmic,
       width = 7, height = 7)
