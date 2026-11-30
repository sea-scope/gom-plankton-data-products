## settings.R -- where the large and restricted inputs live (outside the repo)
##
## The repo holds the code, the prepared data and the outputs. Raw inputs that
## are large (the DFO model files, the satellite download cache) or not ours to
## publish (raw CPR tows, raw station spreadsheets) live outside the repo, in
## CT's NERACOOS Dropbox. Every script that needs one of them sources this file.
##
## To point at the data folder, set SEASCOPE_DATA in ~/.Renviron, e.g.
##   SEASCOPE_DATA="C:/Users/camer/NERACOOS Dropbox/Cameron Thompson/sea-scope-data"
## On Windows the line below falls back to that folder; on any other system
## SEASCOPE_DATA must be set.
##
## Data folder layout (subfolders used by this repo):
##   satellite_erddap_cache/  ERDDAP NetCDF cache, rebuilt by the satellite ingest step
##   zoo_lab_data/            WHOI Zooplankton Lab files, incl. the UBER and MBON
##                            Excel files the sentinel ingest reads (not public)
##   cpr/                     WSS_data_per_tow.csv, raw CPR tows (not public)
##   ecomon/                  EcoMon_Plankton_Data_v3_11_test.csv (ecomon/, work in progress)
##
## The DFO Bioenergy_3D files (~8.8 GB) are not in the data folder: they sit in
## Cameron_Working_Files/Bioenergy_3D, at the top of the same Dropbox, which is
## not synced to every machine (DFO_RDS_DIR below).

if (.Platform$OS.type == "windows") {
  DATA_DIR <- Sys.getenv("SEASCOPE_DATA",
                         unset = "C:/Users/camer/NERACOOS Dropbox/Cameron Thompson/sea-scope-data")
} else {
  DATA_DIR <- Sys.getenv("SEASCOPE_DATA")
  if (DATA_DIR == "") stop("Set SEASCOPE_DATA in ~/.Renviron to the sea-scope-data folder (see settings.R).")
}

## DFO Calanus model files (step 1 of spm_biomass/run_spm_biomass.R), the 312
## Bioenergy_YYYY_MM_3D.RDS files directly in this folder. Default: two levels
## up from DATA_DIR (the Dropbox root), then Cameron_Working_Files/Bioenergy_3D.
## Set SEASCOPE_DFO in ~/.Renviron to use another folder.
DFO_RDS_DIR <- Sys.getenv("SEASCOPE_DFO",
                          unset = file.path(dirname(dirname(DATA_DIR)), "Cameron_Working_Files", "Bioenergy_3D"))

## Satellite download cache (satellite/run_satellite.R, ingest step)
SATELLITE_CACHE_DIR <- file.path(DATA_DIR, "satellite_erddap_cache")

## Raw sentinel station spreadsheets (sentinel/run_sentinel.R): the ingest reads
## UBER_zoobio_vertical_2002_2017.xlsx, UBER_zoobio_vertical_2018_current.xlsx
## and "2025 MBON Zoop Counts.xlsx" from this folder, by those names.
SENTINEL_UBER_DIR <- file.path(DATA_DIR, "zoo_lab_data")

## Raw CPR tows, Western Scotian Shelf (cpr/R/cpr_01_load.R). Not public.
CPR_TOWS_FILE <- file.path(DATA_DIR, "cpr", "WSS_data_per_tow.csv")
