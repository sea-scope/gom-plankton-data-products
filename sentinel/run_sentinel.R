## run_sentinel.R
## Orchestrator for the Sentinel Indicators pipeline.
## Open gom-plankton-data-products.Rproj before running so that
## getwd() resolves to the repo root.

# =============================================================================
# Configuration
# =============================================================================

# Path to the directory containing UBER and MBON Excel files (set in settings.R)
source("settings.R")
uber_dir <- SENTINEL_UBER_DIR

# Stations to process
stations <- c("WBTS", "CMTS")

# Output version
#   "website"      — drops rows with Counts Flag 4; writes to sentinel/
#                    (what the web viewer reads)
#   "presentation" — drops rows with Counts Flag 3 or 4; writes the same
#                    set of outputs to sentinel/presentation/
# Counts Flag 3 = uncertain which net was used; 4 = volume filtered unknown.
# Both affect biomass (g-DW/m2) and counts (#/m2), so the whole row is dropped.
# Set sentinel_version before sourcing this script to run the other version.
if (!exists("sentinel_version")) sentinel_version <- "website"

if (sentinel_version == "website") {
  SENTINEL_OUT      <- "sentinel"
  drop_counts_flags <- 4
} else if (sentinel_version == "presentation") {
  SENTINEL_OUT      <- file.path("sentinel", "presentation")
  drop_counts_flags <- c(3, 4)
} else {
  stop("Unknown sentinel_version: ", sentinel_version)
}
cat("Sentinel version:", sentinel_version, "-> writing to", SENTINEL_OUT, "\n")

# =============================================================================
# Step 1: Station config
# =============================================================================

source("sentinel/R/station_config.R")

# =============================================================================
# Step 2: Ingest — read raw Excel, write standardized CSVs
# =============================================================================

source("sentinel/R/ingest_station_data.R")

for (stn in stations) {
  cat("\n===== Ingesting", stn, "=====\n")
  ingest_station(stn, source = "excel", uber_dir = uber_dir)
}

# =============================================================================
# Step 3: Prepare — filter, QC, derived variables, seasons
# =============================================================================

source("sentinel/R/prepare_station_data.R")

for (stn in stations) {
  cat("\n===== Preparing", stn, "=====\n")
  prepare_station(stn, drop_counts_flags = drop_counts_flags)
}

# =============================================================================
# Step 4: Analysis (WP4b) — GAMs, baselines, anomalies
# =============================================================================

# DHARMa::simulateResiduals seeds itself (123), but if R has no random-number
# state yet it draws one extra number after seeding, which shifts the
# simulations. Setting a seed here gives every DHARMa call the same starting
# point whether this step runs alone or inside run_pipeline.R.
set.seed(1)
source("sentinel/R/analyze_station_data.R")

cat("\n===== Fitting GAMs, generating predictions, and saving diagnostics =====\n")
fit_results <- analyze_all_stations(stations = stations)

# =============================================================================
# Step 5: Figures (WP4c) — phenology, seasonal, anomaly plots + metadata JSON
# =============================================================================
# Figure generation is integrated into analyze_all_stations() (Step 4).
# Phenology, seasonal trend, and anomaly time series PNGs are saved to
# sentinel/plots/{station}/. Sentinel metadata JSON is exported to
# sentinel/plots/sentinel_metadata.json.

# =============================================================================
# Step 6: Presentation and poster figures (WBTS)
# =============================================================================
# Reads the files written in Step 4. Writes 16:9 slide versions to
# {SENTINEL_OUT}/plots/WBTS/presentation/ and poster-slot versions to
# {SENTINEL_OUT}/plots/WBTS/poster/.

source("sentinel/R/plot_presentation_poster_wbts.R")

cat("\n===== Sentinel pipeline complete =====\n")
