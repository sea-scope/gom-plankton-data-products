# EcoMon Wilkinson Basin *Calanus* index

An index of *Calanus finmarchicus* abundance in Wilkinson Basin from NEFSC EcoMon tows, built with the same method as the WBTS Calanus Index (CI) in the sentinel indicators pipeline (`sentinel/`). The aim is to compare the WBTS, EcoMon and DFO SPM patterns. The DFO comparison has not been started.

Status, 2026-10-29: steps 01 and 02 run. Step 03 (poster and presentation figures) not yet run. Findings below are from the 02 run with the 2004–2010 reference period. Moved from the Desktop into this repo on 2026-11-30; only the paths changed, and it has not been rerun from here. Work in progress: not part of `run_pipeline.R` or the website.

---

## 1. Reasoning and decisions

### Data source and spatial unit
- Source: `ecomon/EcoMon_Plankton_Data_v3_11_test.csv` in the data folder (`DATA_DIR`, see `settings.R`; not committed), one row per tow, 1977–2024, every taxon per 10 m² and per 100 m³.
- Spatial unit: EcoMon stratum 37 (Wilkinson Basin), boundary from `geography/EMstrata_v4_coords.csv`. WBTS (WB-7, 42.86°N 69.86°W) lies inside the stratum, in its northwest part.
- A tow is in the stratum if its LAT/LON falls inside or on the polygon (`sf::st_intersects`, planar, as in the SPM strata code).

### Variable and units
- `CALFIN_10M2` (individuals per 10 m², water-column integrated) ÷ 10 = individuals m⁻². Values are taken as given; nothing is recalculated from volume or depth.
- Comparability with WBTS CI: the EcoMon 333 µm bongo retains mainly CIII and older copepodites, which is why the WBTS index sums CIII–CVI. The two indices measure close to the same part of the population. They are not identical: EcoMon CALFIN includes any CI–CII the net retains.
- Tow depth: EcoMon bongo tows stop at about 200 m. WBTS deep tows reach at least 240 m. EcoMon therefore undercounts the deep stock, mainly diapausing CV in summer and fall. The implied integration depth of each tow is kept for QC as `tow_depth_implied` = 10 × CALFIN_10M2 / CALFIN_100M3 (m).

### Method choices
| Choice | Setting | Reason |
|---|---|---|
| Seasons | WBTS boundaries: winter DOY 1–73, spring 74–147, summer 148–247, fall 248–365 | Same bins as WBTS. Read from `station_config.R`. |
| Transform and models | sqrt(abundance); phenology GAM `s(day_of_year, bs = "cc") + s(year)`; seasonal GAMs `s(day_of_year, bs = "cr") + s(year, k)`; REML | Same as `fit_sentinel_gams.R`. Zero tows dropped before fitting, as in the pipeline. |
| Years fit | Full record, 1977–2024 | Uses EcoMon's long record (WBTS starts in 2004). |
| Seasonal `s(year)` basis | k = 9 (WBTS k = 4) | k = 4 over 48 years would allow only a very coarse trend. k = 9 gives the same basis density as WBTS (4 per ~22 years). REML still smooths; `k.check` tests whether k is large enough. |
| Reference period | 2004–2010 | Same years as WBTS, so both indices are measured against the same baseline. 2000–2010 was tried first; in fall and winter it includes the 2000–2003 rise onto the 2000s peak. |
| Mid-season prediction days | spring 110, summer 197, fall 306, winter 37 | WBTS values (`compute_anomalies.R`). |
| Anomalies | Posterior simulation, 1000 draws, back-transformed inside each draw; 95% interval from the 2.5% / 97.5% quantiles | Same as `compute_anomaly()` (method "posterior"). |
| Anomaly gate | A season is plotted only if DHARMa uniformity and dispersion p ≥ 0.05, then s(year) p < 0.05 | Same rule, order and output columns (`model_pass`, `gate_reason`) as the pipeline gate (`anomaly_gate` in `compute_anomalies.R`, commit 2e9d8f9). Without a significant s(year), the model cannot tell any year from the reference period. |
| Random seeds | `set.seed(42)` before each season's posterior draws; DHARMa seeds itself (123) | Reruns on the same data give identical intervals and gate results. Matches the pipeline. |

---

## 2. Code

Open `gom-plankton-data-products.Rproj`: every path is relative to the repo root. The scripts read the EcoMon CSV from the data folder (`settings.R`), the strata from `geography/`, and `station_config.R` / `theme_sentinel.R` from `sentinel/R/`, and write only to `ecomon/`. Run them through `ecomon/run_ecomon.R`, which sources `ecomon/R/` 01 → 02 → 03 and lists what to check after each step. Each step can also be run on its own because it reads the previous step's files.

| Script | What it does | Main outputs |
|---|---|---|
| `01_prepare_ecomon_wb.R` | Reads the EcoMon CSV; parses `13-Apr-87` dates by hand (no locale dependence; 77–99 → 19xx); point-in-polygon test against stratum 37; drops blank CALFIN; converts to # m⁻²; computes `tow_depth_implied`; assigns WBTS seasons. | `data/ecomon_wb_prepared.csv`, `data/ecomon_wb_tows_per_season.csv`, `plots/ecomon_wb_station_map.png` |
| `02_gams_ecomon_wb.R` | Fits the phenology GAM (`m_pheno`) and four seasonal GAMs (`m_spring`, `m_summer`, `m_fall`, `m_winter`). Runs model checks: summary, `k.check`, DHARMa tests, partial-effect, `gam.check` and DHARMa plots. Applies the anomaly gate. Writes predictions, baselines, posterior anomalies, the reference curve and per-tow differences. | `summaries/ecomon_wb_{model_diagnostics, predictions_long, baselines, anomalies_long}.csv`, `data/ecomon_wb_prepared_enriched.csv`, `plots/diagnostics/`, `plots/EcoMon_WB_CI_seasonal_fits.png` |
| `03_plots_ecomon_wb.R` | Phenology and 2×2 seasonal anomaly figures at slide (13.33 × 7.5 in) and poster (10.7 × 5.7 in) size, built like `plot_presentation_poster_wbts.R`. Reads the reference period from the baselines CSV and the gate from the anomalies CSV. Gated seasons show "Not Available" and the reason. The phenology plot adds a period for the years before the reference period. | `plots/{poster, presentation}/EcoMon_WB_CI_phenology.png`, `EcoMon_WB_CI_anomaly_seasons.png` |

The summary CSVs use the pipeline column layout (`station = "EcoMon_WB"`, `variable = "CI"`), so they can be stacked with `sentinel/summaries/*.csv`.

---

## 3. Findings

### Data
- 592 tows fall in stratum 37 (1977–2024). 10 have blank CALFIN; 582 are kept. 5 have zero CALFIN and are left out of the GAMs, leaving 577.
- Tows per season: winter 85, spring 110, summer 176, fall 211. 47 years have tows; 2020 has none.
- No July or December tows, and 2–3 in March and in September. The summer prediction day (DOY 197, 16 July) falls between the June and August surveys.
- Winter sampling is sparse after 2014: no winter tows in 2015, 2016, 2018, 2019 or 2021–2023, and one in 2024. Spring has 1–3 tows a year throughout.
- Implied tow depth is about 195–200 m in every 5-year block from 1980 on. Ten tows in 1977–79 integrate less than 150 m. Tow depth therefore does not drive the long-term trend.

### Seasonal cycle (phenology GAM)
Lowest in early to mid March (minimum DOY 74, about 5,000 m⁻²), a fast rise in April, a peak in mid-to-late May (DOY 138, about 111,000 m⁻²), then a slow decline through fall. Values are for the middle year of the record (2000). R² = 0.32. The phenology `s(year)` is not significant (p = 0.21), because the seasons trend differently and an additive year term averages them.

### Long-term trend by season (seasonal GAMs)
| Season | n | s(year) edf, p | R² | Pattern | Gate |
|---|---|---|---|---|---|
| Spring | 110 | 1.9, 0.16 | 0.32 | Flat | year_not_significant |
| Summer | 175 | 1.2, 0.24 | 0.10 | Flat, slight decline | year_not_significant |
| Fall | 207 | 6.8, < 0.001 | 0.19 | Highs about 1987 and 2002–07; lows mid-1990s and from about 2012 | pass |
| Winter | 85 | 6.5, < 0.001 | 0.61 | Peak 2004–07; deep low 1993–97; lower since 2010 | pass |

### Anomalies, reference 2004–2010 (fall and winter; spring and summer gated)
- Fall: significantly positive 2004–06. Significantly negative every year 2009–2024, falling to about −35,000 m⁻² in 2019–21 and easing to −30,000 m⁻² in 2024. Earlier: negative 1979–81 and 1992–99; the mid-1980s peak is positive but not significant. Over 1977–2024: 27 negative years, 3 positive, 18 not significant.
- Winter: significantly positive 2006–07. Significantly negative 2010–2017. 2018–2024 stay near −12,000 to −13,000 m⁻² but are not significant because the interval widens where there are no winter tows. Every year 1977–2001 is negative. Over 1977–2024: 33 negative, 2 positive, 13 not significant.
- The 2004–2010 reference years are a high point in the fall and winter record, so most years before and after are negative. The anomalies read as departures from the mid-2000s high, which is also how the WBTS anomalies read.

### Comparison with WBTS CI (both against 2004–2010)
| Season | WBTS | EcoMon |
|---|---|---|
| Fall | + 2004–06; − from 2008; −33,000 to −34,000 m⁻² in 2018–22 | + 2004–06; − from 2009; −33,000 to −35,000 m⁻² in 2018–22 |
| Winter | + 2004–06; − from 2007; −11,000 to −14,000 m⁻² since 2013 | + 2006–07; − 2010–17 (later years not significant); −12,000 to −13,000 m⁻² since 2013 |
| Summer | Passes gate: + 2008–17, − 2025–26 | Gated (no significant change over time) |
| Spring | Gated | Gated |

Fall and winter agree in sign, timing and size. The size agreement follows from both indices measuring mainly CIII and older stages. EcoMon's 200 m tow limit would lower its values relative to WBTS, mostly in summer and fall. Summer is the one season that differs: WBTS shows a rise to 2017 and a recent decline, and EcoMon shows no significant change.

### Model checks
- DHARMa: uniformity and dispersion pass for all four seasonal models. Summer uniformity p = 0.069 is close to the 0.05 threshold. Phenology uniformity p = 0.049; the phenology model is not gated.
- `k.check` flags `s(year)` (k-index 0.63–0.67, p ≈ 0) in the phenology, summer and fall models. In phenology and summer the year smooth uses far fewer degrees of freedom than allowed (edf 2.8 and 1.2), so k is not the limit. The likely cause is that tows from the same cruise share conditions and their residuals cluster; the fall residual plot shows this as vertical bands.
- Fall uses edf 6.8 of a possible 8 for `s(year)`. k = 12 for fall is worth testing.

---

## 4. Limitations and open items
1. Tows within a cruise are treated as independent. The confidence intervals are therefore too narrow and anomaly significance is overstated. Fix options: average to one value per cruise, or add `s(CRUISE_NAME, bs = "re")`. The same issue applies to WBTS replicate tows.
2. EcoMon tows stop at about 200 m; the deep stock is undercounted.
3. Winter has almost no tows after 2014; recent winter anomalies are uncertain.
4. The cyclic day-of-year smooth has no knots set (pipeline behavior), so mgcv joins its ends at the first and last sampled day rather than at 1 January and 31 December. With no December EcoMon tows, the November–January part of the seasonal cycle is less certain than for WBTS.
5. Z-scores are unstable where the reference-period SD is small (spring baseline SD about 200 m⁻²). Spring is gated, so this does not reach the figures.
6. `DEPTH` = 9999 (missing-value code) for one tow (2008-08-26). `DEPTH` is not used in the analysis.
7. DFO SPM comparison not started.
8. Other species or strata: the stratum and CALFIN columns are set in 01, labels in 02 and 03, the reference period in 02. To switch, move those settings into `run_ecomon.R` and build output names from them.
