## 01_prepare_ecomon_wb.R
## EcoMon Calanus finmarchicus in Wilkinson Basin (EcoMon stratum 37).
## Selects the EcoMon tows that fall inside stratum 37, converts CALFIN_10M2
## (individuals per 10 m2) to individuals per m2, assigns the WBTS seasons,
## and writes one prepared CSV for 02_gams_ecomon_wb.R.
##
## Inputs (run from the repo root; open gom-plankton-data-products.Rproj)
##   <data folder>/ecomon/EcoMon_Plankton_Data_v3_11_test.csv (DATA_DIR, settings.R)
##       one row per tow, 1977-2024, every taxon per 10 m2 and per 100 m3
##   geography/EMstrata_v4_coords.csv
##       EcoMon strata boundaries (exported from EMstrata_v4.mat), one row per vertex
##   sentinel/R/station_config.R
##       WBTS season boundaries, so EcoMon is binned exactly like WBTS
##
## Outputs (ecomon/)
##   data/ecomon_wb_prepared.csv          stratum 37 tows, all years, CALFIN in # m-2
##   data/ecomon_wb_tows_per_season.csv   tow counts, year x season
##   plots/ecomon_wb_station_map.png      QC map: stratum 37 and the tows inside / outside
##
## The CALFIN_10M2 values are taken as given (no recalculation from volume or depth).

library(dplyr)
library(sf)
library(ggplot2)

sf_use_s2(FALSE)   # planar point-in-polygon on lon/lat, as in the SPM strata code


# ============================================================
# 1. SETTINGS AND PATHS
# ============================================================

source("settings.R")   # DATA_DIR: the data folder outside the repo
out_dir <- "ecomon"

ecomon_csv <- file.path(DATA_DIR, "ecomon", "EcoMon_Plankton_Data_v3_11_test.csv")
strata_csv <- file.path("geography", "EMstrata_v4_coords.csv")

stratum_id <- 37   # Wilkinson Basin

dir.create(file.path(out_dir, "data"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)

# WBTS season boundaries (DOY) from the sentinel pipeline config:
# winter 1-73, spring 74-147, summer 148-247, fall 248-365
source(file.path("sentinel", "R", "station_config.R"))
wbts_bounds <- station_config$WBTS$season_boundaries
str(wbts_bounds)


# ============================================================
# 2. READ ECOMON
# 34,015 tows x 200 columns. Keep the tow identifiers, position, date, station
# depth, and the two C. finmarchicus columns. Blank cells (sample not processed
# for zooplankton, or tow left out of the 10 m2 calculation) read in as NA.
# ============================================================

eco_all <- read.csv(ecomon_csv, stringsAsFactors = FALSE)
cat("EcoMon rows read:", nrow(eco_all), "\n")

eco <- eco_all[, c("EVENT_PK_SEQ", "CRUISE_NAME", "STATION", "ZOO_GEAR",
                   "LAT", "LON", "DATE", "TIME", "DEPTH",
                   "CALFIN_10M2", "CALFIN_100M3")]
rm(eco_all)


# ============================================================
# 3. DATES
# DATE is "13-Apr-87": day, English month abbreviation, 2-digit year.
# Parsed by hand rather than with %b/%y so the result does not depend on the
# R locale. The record starts in 1977, so 77-99 -> 19xx and 00-76 -> 20xx.
# Times are GMT (EcoMon doc page); day of year comes from the GMT date.
# ============================================================

date_parts <- strsplit(eco$DATE, "-")
eco$day   <- as.integer(sapply(date_parts, `[`, 1))
eco$month <- match(sapply(date_parts, `[`, 2), month.abb)
yy        <- as.integer(sapply(date_parts, `[`, 3))
eco$year  <- ifelse(yy >= 77, 1900 + yy, 2000 + yy)

eco$date        <- as.Date(sprintf("%04d-%02d-%02d", eco$year, eco$month, eco$day))
eco$day_of_year <- as.integer(format(eco$date, "%j"))

cat("Unparsed dates:", sum(is.na(eco$date)), "\n")   # expect 0
cat("Year range:", range(eco$year), "\n")


# ============================================================
# 4. STRATUM 37 POLYGON AND POINT-IN-POLYGON TEST
# Same construction as the SPM strata code (Data_layer_Polygons.R): one ring
# per stratum from the vertex list, closed if the last vertex is not the first.
# A tow counts as inside if its LAT/LON intersects the polygon (inside or on
# the boundary).
# ============================================================

strata_coords <- read.csv(strata_csv)

ring <- as.matrix(strata_coords[strata_coords$stratum_id == stratum_id, c("lon", "lat")])
if (!isTRUE(all.equal(ring[1, ], ring[nrow(ring), ]))) ring <- rbind(ring, ring[1, ])
cat("Stratum", stratum_id, "vertices:", nrow(ring), "\n")

s37 <- st_sfc(st_polygon(list(ring)), crs = 4326)
cat("Polygon valid:", st_is_valid(s37), "\n")
if (!st_is_valid(s37)) s37 <- st_make_valid(s37)   # only if the ring self-intersects

eco_pts <- st_as_sf(eco, coords = c("LON", "LAT"), crs = 4326, remove = FALSE)
eco$in_s37 <- lengths(st_intersects(eco_pts, s37)) > 0

cat("Tows inside stratum", stratum_id, ":", sum(eco$in_s37), "\n")


# ============================================================
# 5. QC MAP
# Stratum 37 plus its neighbours, every tow within ~0.5 deg, colored by the
# in/out result. Check that the inside tows sit in the basin and that no tow
# just across the line has been picked up.
# ============================================================

map_xlim <- range(ring[, 1]) + c(-0.6, 0.6)
map_ylim <- range(ring[, 2]) + c(-0.6, 0.6)

# All strata outlines, for context
strata_rings <- lapply(split(strata_coords, strata_coords$stratum_id), function(df) {
  m <- as.matrix(df[, c("lon", "lat")])
  if (!isTRUE(all.equal(m[1, ], m[nrow(m), ]))) m <- rbind(m, m[1, ])
  st_polygon(list(m))
})
strata_sf <- st_sf(stratum_id = as.integer(names(strata_rings)),
                   geometry   = st_sfc(strata_rings, crs = 4326))

land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")

near <- eco %>%
  filter(LON >= map_xlim[1], LON <= map_xlim[2],
         LAT >= map_ylim[1], LAT <= map_ylim[2]) %>%
  mutate(where = ifelse(in_s37, paste("Inside stratum", stratum_id), "Outside"))

p_map <- ggplot() +
  geom_sf(data = land, fill = "grey85", color = "grey50", linewidth = 0.2) +
  geom_sf(data = strata_sf, fill = NA, color = "grey40", linewidth = 0.3) +
  geom_sf(data = s37, fill = "steelblue", alpha = 0.15, color = "steelblue4", linewidth = 0.8) +
  geom_point(data = near, aes(x = LON, y = LAT, color = where), size = 0.9, alpha = 0.7) +
  scale_color_manual(values = setNames(c("firebrick", "grey55"),
                                       c(paste("Inside stratum", stratum_id), "Outside")),
                     name = NULL) +
  coord_sf(xlim = map_xlim, ylim = map_ylim, expand = FALSE) +
  labs(x = NULL, y = NULL,
       title = paste0("EcoMon tows, stratum ", stratum_id, " (Wilkinson Basin), 1977-",
                      max(eco$year))) +
  theme_bw() +
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "plots", "ecomon_wb_station_map.png"), p_map,
       width = 7, height = 7.5, dpi = 200, bg = "white")


# ============================================================
# 6. KEEP STRATUM 37, CONVERT TO PER m2
# CALFIN_10M2 is individuals per 10 m2 of sea surface (water-column integrated)
# -> divide by 10 for individuals m-2.
#
# tow_depth_implied is QC only. Per m2 divided by per m3 is the depth (m) of
# water column the 10 m2 value integrates over:
#   (CALFIN_10M2 / 10) / (CALFIN_100M3 / 100) = 10 * CALFIN_10M2 / CALFIN_100M3
# EcoMon bongo tows stop at ~200 m (or ~5 m off the bottom), while WBTS deep
# tows are >= 240 m, so this shows how much of the deep basin each tow missed.
# DEPTH is the station (bottom) depth.
# ============================================================

wb <- eco[eco$in_s37, ]
cat("\nStratum", stratum_id, "tows:", nrow(wb), "\n")
cat("  CALFIN_10M2 blank (not processed / left out of 10 m2 calc), dropped:",
    sum(is.na(wb$CALFIN_10M2)), "\n")
cat("  Zoo gear codes:\n"); print(table(wb$ZOO_GEAR, useNA = "ifany"))

wb <- wb[!is.na(wb$CALFIN_10M2), ]

wb$CALFIN_m2 <- wb$CALFIN_10M2 / 10

wb$tow_depth_implied <- ifelse(!is.na(wb$CALFIN_100M3) & wb$CALFIN_100M3 > 0,
                               10 * wb$CALFIN_10M2 / wb$CALFIN_100M3, NA_real_)

cat("  Tows with CALFIN = 0:", sum(wb$CALFIN_m2 == 0), "\n")
cat("  CALFIN (# m-2) summary:\n"); print(summary(wb$CALFIN_m2))
cat("  Station depth (m) summary:\n"); print(summary(wb$DEPTH))
cat("  Implied tow depth (m) summary:\n"); print(summary(wb$tow_depth_implied))


# ============================================================
# 7. SEASONS (WBTS boundaries, section 1)
# DOY 366 (31 Dec in a leap year) falls past fall's 365 end; it is put in
# fall here. (The WBTS pipeline would leave it NA; there are no WBTS tows on
# that date.)
# ============================================================

wb$season <- case_when(
  wb$day_of_year >= wbts_bounds$winter[1] & wb$day_of_year <= wbts_bounds$winter[2] ~ "winter",
  wb$day_of_year >= wbts_bounds$spring[1] & wb$day_of_year <= wbts_bounds$spring[2] ~ "spring",
  wb$day_of_year >= wbts_bounds$summer[1] & wb$day_of_year <= wbts_bounds$summer[2] ~ "summer",
  wb$day_of_year >= wbts_bounds$fall[1]                                              ~ "fall",
  TRUE ~ NA_character_
)
cat("\nTows per season:\n"); print(table(wb$season, useNA = "ifany"))
cat("\nTows per month:\n");  print(table(factor(month.abb[wb$month], levels = month.abb)))


# ============================================================
# 8. WRITE
# ============================================================

prepared <- wb %>%
  transmute(EVENT_PK_SEQ, CRUISE_NAME, STATION, ZOO_GEAR,
            LAT, LON,
            DATE = as.character(date), TIME,
            year, day_of_year, season,
            DEPTH, tow_depth_implied,
            CALFIN_10M2, CALFIN_m2) %>%
  arrange(DATE, EVENT_PK_SEQ)

write.csv(prepared, file.path(out_dir, "data", "ecomon_wb_prepared.csv"), row.names = FALSE)
cat("\nWrote", nrow(prepared), "rows to data/ecomon_wb_prepared.csv\n")

# Tow counts per year x season, to see which year-seasons the GAMs have data for
tows_per_season <- prepared %>%
  count(year, season) %>%
  tidyr::pivot_wider(names_from = season, values_from = n, values_fill = 0) %>%
  dplyr::select(year, any_of(c("winter", "spring", "summer", "fall"))) %>%
  arrange(year)

write.csv(tows_per_season, file.path(out_dir, "data", "ecomon_wb_tows_per_season.csv"),
          row.names = FALSE)
print(as.data.frame(tows_per_season))
