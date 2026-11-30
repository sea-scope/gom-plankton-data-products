## 03_plots_ecomon_wb.R
## Phenology (seasonal cycle) and seasonal anomaly figures for EcoMon
## C. finmarchicus in Wilkinson Basin, built the same way as the WBTS CI
## figures in sentinel/R/plot_presentation_poster_wbts.R
## (same layout, year-period colors, significance colors, y-limit rule,
## and the same two output sizes), so the EcoMon and WBTS figures sit side by side.
## Differences from WBTS: the full EcoMon record (1977 on) is shown, the
## reference period is whatever 02 used (read from the baselines CSV), and the
## phenology plot gets one extra period for the years before the reference period.
## A season whose model fails the anomaly gate (model_pass = FALSE in the
## anomalies CSV, set in 02) shows "Not Available" and the reason instead of
## bars, as in the pipeline figures.
##
## Run 02_gams_ecomon_wb.R first. Nothing is refit here; the script only reads
## files 01 and 02 wrote:
##   data/ecomon_wb_prepared.csv                tows (phenology points)
##   data/ecomon_wb_prepared_enriched.csv       per-tow anomalies (bar chart points)
##   summaries/ecomon_wb_predictions_long.csv   phenology GAM (curve + ribbon)
##   summaries/ecomon_wb_anomalies_long.csv     seasonal anomalies (bars + error bars)
##
## Output, the same two files in each folder:
##   plots/presentation/   13.33 x 7.5 in (full 16:9 slide)
##   plots/poster/         10.7 x 5.7 in (poster slot, labels included)
##     EcoMon_WB_CI_phenology.png  EcoMon_WB_CI_anomaly_seasons.png

library(ggplot2)
library(dplyr)
library(patchwork)


# ============================================================
# 1. SETTINGS
# ============================================================

out_dir <- "ecomon"   # run from the repo root

# Pipeline palette, year-period aesthetics, month breaks, and WBTS config
source(file.path("sentinel", "R", "theme_sentinel.R"))
source(file.path("sentinel", "R", "station_config.R"))

station_id <- "EcoMon_WB"
site_label <- "EcoMon Wilkinson Basin"   # shown in the titles; shorten here if the poster title runs long

cfg <- station_config$WBTS   # season boundaries only

# Reference period: read back from 02's baselines so the figures always match the fit
baselines <- read.csv(file.path(out_dir, "summaries", "ecomon_wb_baselines.csv"))
ref_years <- seq(baselines$reference_start[1], baselines$reference_end[1])
ref_text  <- paste0(min(ref_years), "–", max(ref_years))
cat("Reference period:", ref_text, "\n")

# Output sizes and print text sizes (pt), copied from the WBTS script
formats <- list(
  presentation = list(width = 13.33, height = 7.5,
                      axis_text = 16, axis_title = 17, title = 20, panel_title = 17,
                      legend = 15, annotation = 14, caption = 13,
                      point_scale = 1.6, tow_size = 2.2, line_width = 1.0),
  poster       = list(width = 10.7, height = 5.7,
                      axis_text = 13, axis_title = 14, title = 16, panel_title = 14,
                      legend = 12, annotation = 11, caption = 11,
                      point_scale = 1.3, tow_size = 1.6, line_width = 0.8)
)

seasons <- names(cfg$season_boundaries)   # spring, summer, fall, winter (2x2 reading order)

# Titles ("Calanus" italic, so plotmath expressions)
title_pheno <- bquote(bold(.(site_label)) ~ bolditalic("Calanus") ~ bold("Abundance Seasonal Cycle"))
title_anom  <- bquote(bold(.(site_label)) ~ bolditalic("Calanus") ~
                        bold("Abundance Anomaly (reference" ~ .(ref_text) * ")"))

# Axis labels. EcoMon CALFIN is every C. finmarchicus stage the 333 um bongo
# retains, not the WBTS CIII-CVI sum, so the label says abundance only.
y_lab_pheno <- expression(paste(italic("C. finmarchicus"), " Abundance (1,000 ", m^{-2}, ")"))
y_lab_anom  <- expression(paste("Anomaly (1,000 ", m^{-2}, ")"))
divisor     <- 1000   # data in # m-2, axes in 1,000 m-2

# Phenology y-axis: the model is on sqrt(# m-2); breaks placed at the sqrt of
# round natural values (WBTS uses 10-250; extended up for EcoMon's range)
nat_breaks  <- c(10, 40, 90, 160, 250, 360, 490, 640, 810, 1000)   # 1,000 m-2
sqrt_breaks <- sqrt(nat_breaks * 1000)

caption_anom <- paste0(
  "Bars: GAM anomaly with 95% credible interval, colored where the interval excludes zero.\n",
  "Points: individual EcoMon tows in stratum 37. Triangles: tows beyond the axis range, drawn at the edge."
)

# Anomaly panel y-limits (pipeline rule): bar + error bar range, padded by
# pad_frac x that range but no further than the farthest tow
pad_frac <- 1.0

sig_colors <- c("pos" = "cornflowerblue", "neg" = "firebrick", "ns" = "gray60")
sig_labels <- c("pos" = "Significant (+)", "neg" = "Significant (-)", "ns" = "Not significant")

# Season boundary lines (DOY 73.5, 147.5, 247.5) and season names along the top
season_lines  <- c(cfg$season_boundaries$winter[2],
                   cfg$season_boundaries$spring[2],
                   cfg$season_boundaries$summer[2]) + 0.5
season_labels <- data.frame(
  label = c("Winter", "Spring", "Summer", "Fall"),
  x     = (c(1, season_lines) + c(season_lines, 365)) / 2
)


# ============================================================
# 2. READ OUTPUTS OF 01 AND 02
# ============================================================

prep <- read.csv(file.path(out_dir, "data", "ecomon_wb_prepared.csv"), stringsAsFactors = FALSE)

enriched <- read.csv(file.path(out_dir, "data", "ecomon_wb_prepared_enriched.csv"),
                     stringsAsFactors = FALSE)

pheno <- read.csv(file.path(out_dir, "summaries", "ecomon_wb_predictions_long.csv"),
                  stringsAsFactors = FALSE) %>%
  filter(season == "phenology") %>%
  mutate(fit_low  = fit - 1.96 * se_fit,
         fit_high = fit + 1.96 * se_fit)

anom_long <- read.csv(file.path(out_dir, "summaries", "ecomon_wb_anomalies_long.csv"),
                      stringsAsFactors = FALSE)

# Anomaly gate result from 02, one row per season (model_pass, gate_reason)
gate <- anom_long %>% distinct(season, model_pass, gate_reason)
print(gate)

cat("Phenology curve year:", unique(pheno$year), "\n")


# ============================================================
# 3. PHENOLOGY POINTS AND YEAR PERIODS
# Tows as fit (CALFIN > 0, sqrt scale).
# Periods follow the pipeline (reference years, middle years, each of the
# last 3 years on its own) with one addition: the years before the reference
# period. The pipeline helper (build_year_period_aesthetics) assumes the
# record starts at the reference period and would put 1977-1999 in the
# "middle years" group, so the periods are built here. Colors, shapes and
# sizes for the pipeline periods are the pipeline values; the early period is
# open grey circles so it sits behind the rest.
# ============================================================

obs <- prep %>%
  filter(!is.na(CALFIN_m2), CALFIN_m2 > 0) %>%
  mutate(y = sqrt(CALFIN_m2))

first_year   <- min(obs$year)
max_obs_year <- max(obs$year)
recent_years <- (max_obs_year - 2):max_obs_year

period_levels <- c(paste0(first_year,         " - ", min(ref_years) - 1),     # before reference
                   paste0(min(ref_years),     " - ", max(ref_years)),         # reference
                   paste0(max(ref_years) + 1, " - ", min(recent_years) - 1),  # middle
                   as.character(recent_years))                                # last 3 years

obs$year_period <- case_when(
  obs$year <  min(ref_years)  ~ period_levels[1],
  obs$year <= max(ref_years)  ~ period_levels[2],
  obs$year %in% recent_years  ~ as.character(obs$year),
  TRUE                        ~ period_levels[3]
)
obs$year_period <- factor(obs$year_period, levels = period_levels)
obs <- obs %>% arrange(year_period)   # early years drawn first, recent years on top

aes_cfg <- list(
  colors = setNames(c("grey55", "seagreen3", "cornflowerblue", "purple", "orange", "firebrick3"), period_levels),
  shapes = setNames(c(1,        16,          17,               18,       8,        15),           period_levels),
  sizes  = setNames(c(1.6,      2,           2,                2.5,      3,        2.5),          period_levels),
  alphas = setNames(c(0.5,      0.6,         0.6,              1,        1,        1),            period_levels)
)
# Named, so each label stays with its period even if a period has no tows
legend_labels <- setNames(gsub(" - ", "–", period_levels), period_levels)
print(table(obs$year_period))


# ============================================================
# 4. ANOMALY BARS, TOW POINTS, Y-LIMITS
# Anomalies and per-tow differences are in # m-2; divide for the 1,000 m-2 axis.
# Tow x positions jittered once, fixed seed, so both sizes share one layout.
# ============================================================

anom <- anom_long %>%
  mutate(anomaly      = anomaly / divisor,
         anomaly_low  = anomaly_low / divisor,
         anomaly_high = anomaly_high / divisor,
         sig = case_when(anomaly_low  > 0 ~ "pos",
                         anomaly_high < 0 ~ "neg",
                         TRUE             ~ "ns"))

set.seed(42)
tows_all <- enriched %>%
  filter(!is.na(reference_difference_CI)) %>%
  transmute(year, season, value = reference_difference_CI / divisor) %>%
  mutate(x = year + runif(n(), -0.2, 0.2))

bar_rng <- anom %>%
  group_by(season) %>%
  summarise(bar_lo = min(anomaly, anomaly_low),
            bar_hi = max(anomaly, anomaly_high), .groups = "drop")
tow_rng <- tows_all %>%
  group_by(season) %>%
  summarise(tow_lo = min(value), tow_hi = max(value), .groups = "drop")

y_lims <- bar_rng %>%
  left_join(tow_rng, by = "season") %>%
  mutate(bar_range = bar_hi - bar_lo,
         pad_lo    = pmin(pad_frac * bar_range, pmax(0, bar_lo - tow_lo, na.rm = TRUE)),
         pad_hi    = pmin(pad_frac * bar_range, pmax(0, tow_hi - bar_hi, na.rm = TRUE)),
         y_lo      = pmin(0, bar_lo) - pad_lo,
         y_hi      = pmax(0, bar_hi) + pad_hi)

tows <- tows_all %>%
  left_join(dplyr::select(y_lims, season, y_lo, y_hi), by = "season") %>%
  mutate(edge = case_when(value > y_hi ~ "above",
                          value < y_lo ~ "below",
                          TRUE         ~ "inside"),
         y    = pmin(pmax(value, y_lo), y_hi))

cat("\nTows drawn at the axis edge, by season:\n")
print(table(tows$season, tows$edge))

min_year <- min(anom$year)
max_year <- max(anom$year)

# ~48 years per panel: label decades rather than every 4th year
year_breaks <- seq(ceiling(min_year / 10) * 10, max_year, by = 10)


# ============================================================
# 5. BUILD AND SAVE, ONE PASS PER OUTPUT SIZE
# ============================================================

for (fmt_name in names(formats)) {
  f <- formats[[fmt_name]]

  fmt_dir <- file.path(out_dir, "plots", fmt_name)
  dir.create(fmt_dir, recursive = TRUE, showWarnings = FALSE)
  cat("\n=====", fmt_name, "(", f$width, "x", f$height, "in ) =====\n")

  theme_print <- theme_bw() +
    theme(
      axis.text        = element_text(size = f$axis_text, color = "black"),
      axis.title       = element_text(size = f$axis_title),
      plot.title       = element_text(size = f$title, face = "bold"),
      plot.caption     = element_text(size = f$caption, color = "grey30", hjust = 0),
      panel.grid.minor = element_blank(),
      legend.title     = element_blank(),
      legend.text      = element_text(size = f$legend),
      plot.margin      = margin(6, 10, 6, 6)
    )

  # ----------------------------------------------------------
  # 5a. PHENOLOGY
  # ----------------------------------------------------------

  p_pheno <- ggplot() +
    geom_vline(xintercept = season_lines, linetype = "dashed",
               color = "black", linewidth = 0.4, alpha = 0.3) +
    geom_text(data = season_labels, aes(x = x, y = Inf, label = label),
              vjust = 1.5, size = f$annotation / .pt, color = "grey30") +
    geom_ribbon(data = pheno, aes(x = day_of_year, ymin = fit_low, ymax = fit_high),
                fill = "grey", alpha = 0.4) +
    geom_line(data = pheno, aes(x = day_of_year, y = fit),
              color = "black", linewidth = f$line_width) +
    geom_point(data = obs,
               aes(x = day_of_year, y = y, color = year_period,
                   shape = year_period, size = year_period, alpha = year_period)) +
    scale_color_manual(values = aes_cfg$colors, labels = legend_labels, name = NULL) +
    scale_shape_manual(values = aes_cfg$shapes, labels = legend_labels, name = NULL) +
    scale_size_manual(values = aes_cfg$sizes * f$point_scale, labels = legend_labels, name = NULL) +
    scale_alpha_manual(values = aes_cfg$alphas, labels = legend_labels, name = NULL) +
    scale_x_continuous(breaks = sentinel_month_breaks, labels = sentinel_month_labels,
                       limits = c(1, 366), expand = expansion(add = 2)) +
    scale_y_continuous(breaks = sqrt_breaks, labels = nat_breaks,
                       expand = expansion(mult = c(0.03, 0.10))) +
    labs(x = NULL, y = y_lab_pheno, title = title_pheno) +
    theme_print +
    theme(legend.position = "right",
          legend.key.size = unit(1.3, "lines"))

  fname <- file.path(fmt_dir, paste0(station_id, "_CI_phenology.png"))
  ggsave(fname, p_pheno, width = f$width, height = f$height, dpi = 300, bg = "white")
  cat("Saved:", fname, "\n")

  # ----------------------------------------------------------
  # 5b. SEASONAL ANOMALY BARS, 2x2
  # ----------------------------------------------------------

  panels <- list()
  for (ssn in seasons) {
    a_s <- anom   %>% filter(season == ssn)
    t_s <- tows   %>% filter(season == ssn)
    l_s <- y_lims %>% filter(season == ssn)

    # Gate: the seasonal model failed (02 section 5), so the panel says why
    # instead of showing bars. Same text panel as the pipeline
    # (plot_presentation_poster_wbts.R); labels from sentinel_gate_labels.
    if (!isTRUE(a_s$model_pass[1])) {
      panels[[ssn]] <- ggplot() +
        annotate("text", x = 0.5, y = 0.5,
                 label = paste0("Not Available\n",
                                sentinel_gate_labels[[a_s$gate_reason[1]]]),
                 size = f$panel_title / .pt, fontface = "bold", color = "grey30") +
        labs(title = tools::toTitleCase(ssn)) +
        theme_void() +
        theme(plot.title  = element_text(size = f$panel_title, face = "bold"),
              plot.margin = margin(6, 10, 6, 6))
      next
    }

    y_title <- if (ssn %in% seasons[c(1, 3)]) y_lab_anom else NULL

    panels[[ssn]] <- ggplot() +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.5) +
      geom_col(data = a_s, aes(x = year, y = anomaly, fill = sig),
               width = 0.7, color = NA, show.legend = TRUE) +
      geom_errorbar(data = a_s, aes(x = year, ymin = anomaly_low, ymax = anomaly_high),
                    width = 0.3, linewidth = 0.5, color = "grey30") +
      geom_point(data = filter(t_s, edge == "inside"), aes(x = x, y = y),
                 size = f$tow_size, alpha = 0.6, color = "grey20", shape = 16) +
      geom_point(data = filter(t_s, edge == "above"), aes(x = x, y = y),
                 size = f$tow_size * 1.3, color = "grey20", shape = 17) +
      geom_point(data = filter(t_s, edge == "below"), aes(x = x, y = y),
                 size = f$tow_size * 1.3, color = "grey20", fill = "grey20", shape = 25) +
      scale_fill_manual(values = sig_colors, labels = sig_labels,
                        limits = c("ns", "pos", "neg"), name = NULL) +
      scale_x_continuous(breaks = year_breaks) +
      coord_cartesian(xlim = c(min_year - 0.5, max_year + 0.5),
                      ylim = c(l_s$y_lo, l_s$y_hi)) +
      labs(x = NULL, y = y_title, title = tools::toTitleCase(ssn)) +
      theme_print +
      theme(plot.title = element_text(size = f$panel_title, face = "bold"))
  }

  p_anom <- wrap_plots(panels, ncol = 2) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title   = title_anom,
      caption = caption_anom,
      theme   = theme(plot.title   = element_text(size = f$title, face = "bold"),
                      plot.caption = element_text(size = f$caption, color = "grey30", hjust = 0))
    ) &
    theme(legend.position = "bottom")

  fname <- file.path(fmt_dir, paste0(station_id, "_CI_anomaly_seasons.png"))
  ggsave(fname, p_anom, width = f$width, height = f$height, dpi = 300, bg = "white")
  cat("Saved:", fname, "\n")
}
