## run_ecomon.R
## Runs the EcoMon Wilkinson Basin C. finmarchicus analysis, steps 01-03.
##
## Open gom-plankton-data-products.Rproj first: every path is relative to the
## repo root. Inputs: the EcoMon CSV in the data folder (DATA_DIR/ecomon/,
## settings.R), geography/EMstrata_v4_coords.csv, and sentinel/R/station_config.R
## and theme_sentinel.R (read only). All outputs go to ecomon/{data, summaries, plots}.
## Work in progress: not part of run_pipeline.R or the website.
##
## Each step leaves its objects in the global environment for inspection,
## and each step can also be run by itself (it reads the previous step's files).
##
## Future note: the focus species and stratum are currently set inside the
## scripts: stratum_id and the CALFIN_10M2 / CALFIN_100M3 columns in 01, the
## axis labels and titles in 02 and 03, the reference period in 02. To switch
## species or stratum, move those settings here and have the scripts read
## them, with the output file names built from the species and stratum.

scripts_dir <- file.path("ecomon", "R")


# ============================================================
# 01. PREPARE
# Selects tows inside EcoMon stratum 37 (point-in-polygon on LAT/LON),
# converts CALFIN_10M2 to # m-2 (/10), assigns the WBTS seasons, and
# computes each tow's implied integration depth (QC).
#
# Look for:
#   - 592 tows inside stratum 37, 10 with blank CALFIN dropped, 582 written
#   - plots/ecomon_wb_station_map.png: red (inside) tows all in the basin,
#     none picked up just across the stratum line
#   - implied tow depth: most tows ~200 m or less (bongo depth limit),
#     shallower than the WBTS deep tows (>= 240 m)
#   - data/ecomon_wb_tows_per_season.csv: year-seasons with no tows (e.g.
#     2020), and which seasons are thin (no July or December sampling)
# ============================================================

source(file.path(scripts_dir, "01_prepare_ecomon_wb.R"))


# ============================================================
# 02. GAMS, MODEL CHECKS, PREDICTIONS, ANOMALIES
# Phenology GAM (full year) and one GAM per season, fit on sqrt(# m-2) to
# every year (1977 on). Predictions, 2004-2010 baselines (same as WBTS),
# posterior seasonal anomalies, each tow's difference from the reference
# curve, and the anomaly gate (which seasons get anomaly bars in 03).
#
# Look for:
#   - plots/EcoMon_WB_CI_seasonal_fits.png: the long-term trend in each
#     season with the reference period shaded (ref_years, 02 section 1)
#   - "Anomaly gate" printout (same rule as the sentinel pipeline): a season
#     passes only if DHARMa uniformity and dispersion p >= 0.05 and then
#     s(year) p < 0.05. gate_reason = pass / assumptions_not_met /
#     year_not_significant. Expected from the first run: spring and summer
#     year_not_significant, fall and winter pass
#   - k.check output per model: k-index near 1 / p-value not small. If
#     s(year) is flagged and its edf is close to k - 1, raise k_year_seasonal
#   - summaries/ecomon_wb_model_diagnostics.csv: DHARMa uniformity,
#     outliers, dispersion p-values (small = residual problem); compare with
#     the WBTS rows in sentinel/summaries/model_diagnostics.csv
#   - plots/diagnostics/: *_gam_check.png QQ and residual-vs-fitted panels,
#     *_dharma.png, *_partial_effects.png
#   - "mean_ref_anomaly" printout ~0 for every season (sanity check)
#   - count of significant +/- years per season
# ============================================================

source(file.path(scripts_dir, "02_gams_ecomon_wb.R"))


# ============================================================
# 03. FIGURES
# Phenology (seasonal cycle) and 2x2 seasonal anomaly figures, slide and
# poster sizes, same layout as the WBTS figures.
#
# Look for:
#   - plots/poster/ and plots/presentation/: EcoMon_WB_CI_phenology.png,
#     EcoMon_WB_CI_anomaly_seasons.png. Seasons that fail the gate show
#     "Not Available" and the reason, as in the WBTS figures
#   - compare with sentinel/plots/WBTS/poster/WBTS_CI_*.png. EcoMon
#     undercounts the deep (>200 m) stock, so compare the direction and
#     timing of anomalies, not their size
#   - "Tows drawn at the axis edge" table: many edge tows in a season means
#     the anomaly bars are small relative to tow-level scatter
#   - the title length on the poster version (site_label in 03 section 1)
# ============================================================

source(file.path(scripts_dir, "03_plots_ecomon_wb.R"))
