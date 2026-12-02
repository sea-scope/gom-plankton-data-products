## 02_gams_ecomon_wb.R
## GAMs, predictions, model checks, and seasonal anomalies for EcoMon
## C. finmarchicus in Wilkinson Basin (stratum 37), following the WBTS
## Calanus Index (CI) path in the sentinel pipeline:
##   fit_sentinel_gams.R   phenology + seasonal GAM specs, DHARMa checks
##   compute_anomalies.R   predictions, baselines, posterior anomalies,
##                         reference curve and per-tow differences
## Same model formulas, transform, seasons and mid-season DOYs as WBTS.
## Differences from WBTS, set in section 1:
##   - fit to the full EcoMon record (1977 on), not 2004 on
##   - reference period 2004-2010, same as WBTS
##   - seasonal s(year) basis k = 9 (WBTS: 4), see section 1
## The anomaly gate is the pipeline's (anomaly_gate in compute_anomalies.R):
## same thresholds, same check order, same model_pass / gate_reason columns.
##
## Run 01_prepare_ecomon_wb.R first.
##
## Input
##   data/ecomon_wb_prepared.csv
## Outputs (ecomon/)
##   summaries/ecomon_wb_model_diagnostics.csv   one row per model
##   summaries/ecomon_wb_predictions_long.csv    phenology curve + seasonal fits by year
##   summaries/ecomon_wb_baselines.csv           reference-period mean / SD per season
##   summaries/ecomon_wb_anomalies_long.csv      seasonal anomalies with 95% intervals
##   data/ecomon_wb_prepared_enriched.csv        per-tow difference from the reference curve
##   plots/diagnostics/                          partial effects, gam.check, DHARMa per model
##   plots/EcoMon_WB_CI_seasonal_fits.png        seasonal fits over the tows (check figure)
## The summaries use the pipeline's column layout (station, variable = "CI", ...),
## so they can be stacked with sentinel/summaries/*.csv for comparison.

library(mgcv)
library(dplyr)
library(DHARMa)
library(ggplot2)
library(patchwork)


# ============================================================
# 1. SETTINGS
# ============================================================

out_dir <- "ecomon"   # run from the repo root
dir.create(file.path(out_dir, "summaries"),           recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "plots", "diagnostics"), recursive = TRUE, showWarnings = FALSE)

station_id <- "EcoMon_WB"

# Reference period for baselines and anomalies: 2004-2010, the WBTS period,
# so EcoMon and WBTS anomalies are measured against the same years.
# (2000-2010 was tried first; in fall and winter it includes the 2000-2003
# rise onto the 2000s peak.) The long-term trend with the period shaded is in
# plots/EcoMon_WB_CI_seasonal_fits.png.
# 03_plots_ecomon_wb.R reads the period back from the baselines CSV.
ref_years <- 2004:2010

# Anomaly gate, copied from the pipeline (anomaly_gate in compute_anomalies.R).
# A seasonal model's anomalies are plotted only when it passes both checks,
# in this order:
#   1. Assumptions: DHARMa uniformity and dispersion tests, p >= dharma_p_min.
#      Checked first: if the residuals fail, the s(year) p-value cannot be
#      trusted either. (The DHARMa outlier test is not used; the pipeline
#      found it too strict at these sample sizes.)
#   2. Change over time: s(year) p < year_p_max. Without it the model cannot
#      tell any year apart from the reference period.
# gate_reason = "pass", "assumptions_not_met" or "year_not_significant".
# Anomaly values are still computed and written for every season.
# Not covered by the gate: non-independence of tows within a cruise (see the
# k.check output); that needs a change to the model, not a plotting rule.
dharma_p_min <- 0.05
year_p_max   <- 0.05

# Basis size for s(year) in the seasonal GAMs. WBTS uses k = 4 over ~22 years.
# k = 4 over EcoMon's 48 years would allow only a very coarse trend, so k is
# scaled to the same basis density (4 x 48 / 22 ~ 9). REML still shrinks the
# smooth; k is an upper limit on wiggliness, not a target. k.check in
# section 5 tests whether it is large enough.
k_year_seasonal <- 9

# Seasonal predictions and anomalies are evaluated at these days of year
# (WBTS values in compute_anomalies.R, mid_season_doy)
seasons        <- c("spring", "summer", "fall", "winter")
mid_season_doy <- c(spring = 110, summer = 197, fall = 306, winter = 37)

n_draws      <- 10000  # posterior draws for the anomaly intervals (pipeline value)
anomaly_seed <- 42     # set before each season's draws, as in the pipeline, so reruns match
# (DHARMa::simulateResiduals seeds itself, seed = 123, so the residual tests
# also repeat exactly)


# ============================================================
# 2. MODEL DATA
# Every year in the prepared file (1977 on).
# As in fit_sentinel_gams.R: drop zero/NA abundance, then model sqrt(abundance).
# ============================================================

prep <- read.csv(file.path(out_dir, "data", "ecomon_wb_prepared.csv"), stringsAsFactors = FALSE)
cat("Tows:", nrow(prep), "\n")
cat("  zero CALFIN, dropped from the GAMs:", sum(prep$CALFIN_m2 == 0, na.rm = TRUE), "\n")

ci_data <- prep %>%
  filter(!is.na(CALFIN_m2), CALFIN_m2 > 0) %>%
  mutate(CI_sqrt = sqrt(CALFIN_m2))

year_range <- seq(min(ci_data$year), max(ci_data$year))
cat("Model years:", min(year_range), "-", max(year_range),
    "| years with no tows:", paste(setdiff(year_range, ci_data$year), collapse = ", "), "\n")
cat("Tows per season:\n"); print(table(ci_data$season))
cat("Day-of-year range:", range(ci_data$day_of_year), "\n")


# ============================================================
# 3. PHENOLOGY GAM (full year)
#   sqrt(CI) ~ s(day_of_year, cyclic) + s(year), REML    (fit_sentinel_gams.R)
# No knots are given for the cyclic smooth, as in the pipeline, so mgcv joins
# the two ends at the first and last sampled DOY rather than at 1 Jan / 31 Dec.
# ============================================================

m_pheno <- gam(CI_sqrt ~ s(day_of_year, bs = "cc") + s(year),
               data = ci_data, method = "REML")
print(summary(m_pheno))


# ============================================================
# 4. SEASONAL GAMS (one per season)
#   sqrt(CI) ~ s(day_of_year, cubic regression) + s(year, k = k_year_seasonal), REML
# Same form as the WBTS seasonal GAMs; only the year k differs (section 1).
# ============================================================

d_spring <- ci_data %>% filter(season == "spring")
d_summer <- ci_data %>% filter(season == "summer")
d_fall   <- ci_data %>% filter(season == "fall")
d_winter <- ci_data %>% filter(season == "winter")

cat("Tows / years per season:",
    "spring", nrow(d_spring), "/", n_distinct(d_spring$year), "|",
    "summer", nrow(d_summer), "/", n_distinct(d_summer$year), "|",
    "fall",   nrow(d_fall),   "/", n_distinct(d_fall$year),   "|",
    "winter", nrow(d_winter), "/", n_distinct(d_winter$year), "\n")

m_spring <- gam(CI_sqrt ~ s(day_of_year, bs = "cr") + s(year, k = k_year_seasonal),
                data = d_spring, method = "REML")
m_summer <- gam(CI_sqrt ~ s(day_of_year, bs = "cr") + s(year, k = k_year_seasonal),
                data = d_summer, method = "REML")
m_fall   <- gam(CI_sqrt ~ s(day_of_year, bs = "cr") + s(year, k = k_year_seasonal),
                data = d_fall,   method = "REML")
m_winter <- gam(CI_sqrt ~ s(day_of_year, bs = "cr") + s(year, k = k_year_seasonal),
                data = d_winter, method = "REML")

print(summary(m_spring))
print(summary(m_summer))
print(summary(m_fall))
print(summary(m_winter))

# Named list, used by the check / prediction loops below. The individual
# models stay in the environment for interactive checks (e.g. gam.check(m_fall)).
models <- list(phenology = m_pheno,
               spring = m_spring, summer = m_summer, fall = m_fall, winter = m_winter)


# ============================================================
# 5. MODEL CHECKS
# Per model: summary terms, basis dimension check (k.check: k-index well below
# 1 with a small p-value means the smooth may need more basis functions),
# DHARMa simulated-residual tests (uniformity, outliers, dispersion; as in the
# pipeline), and three diagnostic figures:
#   *_partial_effects.png   each smooth on the sqrt scale
#   *_gam_check.png         mgcv residual panels (QQ, resid vs fitted, histogram, obs vs fitted)
#   *_dharma.png            DHARMa QQ and residual-vs-predicted panels
# ============================================================

diag_rows <- list()

for (mname in names(models)) {
  m <- models[[mname]]
  s <- summary(m)
  kc <- k.check(m)   # rows "s(day_of_year)", "s(year)"
  cat("\n=====", mname, "=====\n"); print(kc)

  doy_row  <- grep("day_of_year", rownames(s$s.table))
  year_row <- grep("^s\\(year",   rownames(s$s.table))

  # DHARMa residuals, 1000 simulations
  res <- simulateResiduals(fittedModel = m, n = 1000)

  diag_rows[[mname]] <- data.frame(
    station      = station_id,
    variable     = "CI",
    season       = mname,
    r_sq         = round(s$r.sq, 4),
    dev_expl     = round(s$dev.expl * 100, 2),
    n            = nrow(m$model),
    scale_est    = round(s$scale, 6),
    doy_edf      = round(s$s.table[doy_row, "edf"], 2),
    doy_p        = signif(s$s.table[doy_row, "p-value"], 4),
    year_edf     = round(s$s.table[year_row, "edf"], 2),
    year_p       = signif(s$s.table[year_row, "p-value"], 4),
    year_sig     = s$s.table[year_row, "p-value"] < 0.05,
    doy_k_index  = round(kc[grep("day_of_year", rownames(kc)), "k-index"], 3),
    doy_k_p      = round(kc[grep("day_of_year", rownames(kc)), "p-value"], 3),
    year_k_index = round(kc[grep("^s\\(year",   rownames(kc)), "k-index"], 3),
    year_k_p     = round(kc[grep("^s\\(year",   rownames(kc)), "p-value"], 3),
    uniformity_p = round(testUniformity(res, plot = FALSE)$p.value, 4),
    outliers_p   = round(testOutliers(res,   plot = FALSE)$p.value, 4),
    dispersion_p = round(testDispersion(res, plot = FALSE)$p.value, 4)
  )

  # Partial effects
  png(file.path(out_dir, "plots", "diagnostics",
                paste0(station_id, "_", mname, "_CI_partial_effects.png")),
      width = 1200, height = 600, res = 150)
  par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))
  plot(m, select = 1, shade = TRUE, residuals = TRUE, pch = 16, cex = 0.4,
       main = paste0(mname, ": ", m$smooth[[1]]$label))
  plot(m, select = 2, shade = TRUE, residuals = TRUE, pch = 16, cex = 0.4,
       main = paste0(mname, ": ", m$smooth[[2]]$label))
  dev.off()

  # mgcv residual panels (gam.check also prints convergence and k-check text)
  png(file.path(out_dir, "plots", "diagnostics",
                paste0(station_id, "_", mname, "_CI_gam_check.png")),
      width = 1200, height = 1200, res = 150)
  par(mfrow = c(2, 2))
  gam.check(m, pch = 16, cex = 0.6)
  dev.off()

  # DHARMa panels
  png(file.path(out_dir, "plots", "diagnostics",
                paste0(station_id, "_", mname, "_CI_dharma.png")),
      width = 1200, height = 600, res = 150)
  plot(res, main = paste0(station_id, " - ", mname))
  dev.off()
}

diagnostics <- bind_rows(diag_rows)
print(diagnostics)

# ---- Anomaly gate (settings in section 1; rule = gate_anomaly_model in the pipeline) ----
# Assumptions are checked first, then s(year). A missing p-value fails the check.
# The phenology model has no anomalies, so it gets NA.
diagnostics$gate_reason <- case_when(
  diagnostics$season == "phenology"                            ~ NA_character_,
  is.na(diagnostics$uniformity_p) | is.na(diagnostics$dispersion_p) |
    diagnostics$uniformity_p < dharma_p_min |
    diagnostics$dispersion_p < dharma_p_min                    ~ "assumptions_not_met",
  is.na(diagnostics$year_p) | diagnostics$year_p >= year_p_max ~ "year_not_significant",
  TRUE                                                         ~ "pass"
)
diagnostics$model_pass <- diagnostics$gate_reason == "pass"

cat("\nAnomaly gate (DHARMa p >=", dharma_p_min, ", s(year) p <", year_p_max, "):\n")
print(diagnostics[, c("season", "uniformity_p", "dispersion_p", "year_p",
                      "model_pass", "gate_reason")])


# ============================================================
# 6. PREDICTIONS
# Phenology: DOY 1-365 at the middle year of the record (pipeline:
# round(median(year range))). Shape is the same for every year (additive on
# the sqrt scale); the year only shifts the curve up or down.
# Seasonal: every year in the record at the mid-season DOY.
# fit / se_fit are on the sqrt scale; fit_natural = fit^2 (# m-2).
# ============================================================

mid_year <- round(median(year_range))

pheno_grid <- data.frame(day_of_year = 1:365, year = mid_year)
pheno_pred <- predict(m_pheno, newdata = pheno_grid, se.fit = TRUE)

pred_rows <- list()
pred_rows[["phenology"]] <- data.frame(
  station     = station_id,
  year        = mid_year,
  day_of_year = 1:365,
  variable    = "CI",
  season      = "phenology",
  fit         = as.numeric(pheno_pred$fit),
  se_fit      = as.numeric(pheno_pred$se.fit),
  fit_natural = as.numeric(pheno_pred$fit)^2,
  scale       = "sqrt"
)

for (ssn in seasons) {
  grid <- data.frame(year = year_range, day_of_year = mid_season_doy[[ssn]])
  pr   <- predict(models[[ssn]], newdata = grid, se.fit = TRUE)

  pred_rows[[ssn]] <- data.frame(
    station     = station_id,
    year        = year_range,
    day_of_year = mid_season_doy[[ssn]],
    variable    = "CI",
    season      = ssn,
    fit         = as.numeric(pr$fit),
    se_fit      = as.numeric(pr$se.fit),
    fit_natural = as.numeric(pr$fit)^2,
    scale       = "sqrt"
  )
}

predictions <- bind_rows(pred_rows)


# ============================================================
# 7. BASELINES
# Reference-period (ref_years, section 1) mean and SD of the seasonal fits, on the natural
# scale (square each year's fit, then average). (compute_baseline)
# ============================================================

baselines <- predictions %>%
  filter(season != "phenology", year %in% ref_years) %>%
  group_by(station, variable, season) %>%
  summarise(reference_start = min(ref_years),
            reference_end   = max(ref_years),
            n_years         = n(),
            baseline_mean   = round(mean(fit_natural), 4),
            baseline_sd     = round(sd(fit_natural), 4),
            .groups = "drop")
print(baselines)


# ============================================================
# 8. SEASONAL ANOMALIES, POSTERIOR METHOD (compute_anomaly, method "posterior")
# For each season:
#   1. draw 1000 coefficient vectors from the GAM posterior (coef, vcov)
#   2. each draw -> fitted sqrt value for every year at the mid-season DOY
#   3. square inside each draw, so the interval is right on the natural scale
#   4. baseline per draw = mean of the reference-year values
#   5. anomaly per draw  = year value - baseline
#   6. anomaly = mean over draws; 95% interval = 2.5% / 97.5% quantiles
# z_score = (year value - baseline mean) / SD of the reference-year values,
# i.e. how unusual a year is against the reference-period spread.
# ============================================================

anom_rows <- list()

for (ssn in seasons) {
  m    <- models[[ssn]]
  grid <- data.frame(year = year_range, day_of_year = mid_season_doy[[ssn]])

  Xp        <- predict(m, newdata = grid, type = "lpmatrix")   # years x coefficients
  set.seed(anomaly_seed)
  beta_draw <- MASS::mvrnorm(n = n_draws, mu = coef(m), Sigma = vcov(m))
  fit_draws <- Xp %*% t(beta_draw)                              # years x draws, sqrt scale
  nat_draws <- fit_draws^2                                      # natural scale, # m-2

  ref_idx       <- which(year_range %in% ref_years)
  base_draws    <- colMeans(nat_draws[ref_idx, , drop = FALSE])
  anomaly_draws <- sweep(nat_draws, 2, base_draws, "-")

  year_vals <- rowMeans(nat_draws)
  ref_mean  <- mean(year_vals[ref_idx])
  ref_sd    <- sd(year_vals[ref_idx])

  anom_rows[[ssn]] <- data.frame(
    station      = station_id,
    year         = year_range,
    season       = ssn,
    variable     = "CI",
    anomaly      = round(rowMeans(anomaly_draws), 4),
    anomaly_low  = round(apply(anomaly_draws, 1, quantile, probs = 0.025), 4),
    anomaly_high = round(apply(anomaly_draws, 1, quantile, probs = 0.975), 4),
    z_score      = round((year_vals - ref_mean) / ref_sd, 4),
    method_used  = "posterior"
  )
}

anomalies <- bind_rows(anom_rows)

# Carry the gate onto every anomaly row (pipeline columns model_pass,
# gate_reason). The anomaly values themselves are kept for all seasons;
# 03 reads model_pass to decide which panels get bars.
anomalies <- anomalies %>%
  left_join(dplyr::select(diagnostics, season, model_pass, gate_reason), by = "season")

# Sanity check (pipeline): reference-year anomalies should average ~0
anomalies %>%
  filter(year %in% ref_years) %>%
  group_by(season) %>%
  summarise(mean_ref_anomaly = mean(anomaly)) %>%
  print()

# Years where the 95% interval excludes zero, by season
anomalies %>%
  mutate(sig = case_when(anomaly_low > 0 ~ "+", anomaly_high < 0 ~ "-", TRUE ~ "0")) %>%
  group_by(season) %>%
  summarise(n_pos = sum(sig == "+"), n_neg = sum(sig == "-"), n_ns = sum(sig == "0")) %>%
  print()


# ============================================================
# 9. REFERENCE CURVE AND PER-TOW DIFFERENCES (enrich_prepared_data)
# Reference curve: the phenology GAM predicted for DOY 1-365 in each reference
# year, squared, then averaged across the reference years -> the reference-period
# "normal" abundance for each day of the year.
# Each tow's difference = observed CALFIN (# m-2) - reference value on its DOY.
# These are the tow points on the anomaly bar charts. All tows, zeros
# included, as in the pipeline.
# ============================================================

ref_grid  <- expand.grid(day_of_year = 1:365, year = ref_years)
ref_fit   <- predict(m_pheno, newdata = ref_grid)
ref_curve <- rowMeans(matrix(ref_fit^2, nrow = 365, ncol = length(ref_years)))

enriched <- prep
doy_idx  <- pmin(pmax(enriched$day_of_year, 1), 365)   # DOY 366 -> 365
enriched$reference_prediction_CI <- ref_curve[doy_idx]
enriched$reference_difference_CI <- enriched$CALFIN_m2 - enriched$reference_prediction_CI


# ============================================================
# 10. CHECK FIGURE: SEASONAL FITS OVER THE TOWS
# Per season, sqrt(CALFIN) for each tow by year with the seasonal GAM at the
# mid-season DOY (+/- 95% CI). Tows are spread over the season, so they scatter
# around the line by their within-season timing. Panel subtitle gives the
# s(year) p-value. (Pipeline equivalent: plot_seasonal_trends.R)
# The reference period is shaded: this is the figure for judging whether
# ref_years sits on a stable stretch of the long-term trend.
# ============================================================

season_colors <- c(spring = "seagreen", summer = "darkorange",
                   fall = "firebrick", winter = "cornflowerblue")

fit_panels <- list()
for (ssn in seasons) {
  pr  <- predictions %>% filter(season == ssn)
  obs <- ci_data %>% filter(season == ssn)
  dg  <- diagnostics %>% filter(season == ssn)

  fit_panels[[ssn]] <- ggplot() +
    annotate("rect", xmin = min(ref_years) - 0.5, xmax = max(ref_years) + 0.5,
             ymin = -Inf, ymax = Inf, fill = "grey80", alpha = 0.5) +
    geom_ribbon(data = pr, aes(x = year, ymin = fit - 1.96 * se_fit, ymax = fit + 1.96 * se_fit),
                fill = season_colors[[ssn]], alpha = 0.2) +
    geom_line(data = pr, aes(x = year, y = fit), color = "black") +
    geom_point(data = obs, aes(x = year, y = CI_sqrt), color = season_colors[[ssn]], size = 1.8) +
    scale_y_continuous(breaks = sqrt(c(10, 40, 90, 160, 250, 360, 490, 640) * 1000),
                       labels = c(10, 40, 90, 160, 250, 360, 490, 640)) +
    labs(title = tools::toTitleCase(ssn),
         subtitle = sprintf("n = %d tows, s(year) p = %s, mid-season DOY %d\ngate: %s",
                            dg$n, format.pval(dg$year_p, digits = 2), mid_season_doy[[ssn]],
                            dg$gate_reason),
         x = NULL, y = expression(paste("Abundance (1,000 ", m^{-2}, ", sqrt axis)"))) +
    theme_minimal()
}

p_fits <- wrap_plots(fit_panels, ncol = 2) +
  plot_annotation(title = "EcoMon Wilkinson Basin (stratum 37), C. finmarchicus seasonal GAMs",
                  subtitle = paste0("Shaded: reference period ", min(ref_years), "-", max(ref_years)))
ggsave(file.path(out_dir, "plots", paste0(station_id, "_CI_seasonal_fits.png")), p_fits,
       width = 10, height = 8, dpi = 200, bg = "white")


# ============================================================
# 11. WRITE
# ============================================================

write.csv(diagnostics, file.path(out_dir, "summaries", "ecomon_wb_model_diagnostics.csv"), row.names = FALSE)
write.csv(predictions, file.path(out_dir, "summaries", "ecomon_wb_predictions_long.csv"),  row.names = FALSE)
write.csv(baselines,   file.path(out_dir, "summaries", "ecomon_wb_baselines.csv"),         row.names = FALSE)
write.csv(anomalies,   file.path(out_dir, "summaries", "ecomon_wb_anomalies_long.csv"),    row.names = FALSE)
write.csv(enriched,    file.path(out_dir, "data", "ecomon_wb_prepared_enriched.csv"),      row.names = FALSE)

cat("\nWrote summaries/ (diagnostics, predictions, baselines, anomalies) and",
    "data/ecomon_wb_prepared_enriched.csv\n")
