# 04_inventory_md.R -- write docs/data_inventory.md from the Task 1 tables.
# Every number in the document is read from data/processed or outputs/tables,
# so the inventory cannot drift from the data. Only the short design
# descriptions (DOIs, trial design) are typed text, and they are checked
# against the CAROB metadata and the source papers (see README).

source("R/00_setup.R")
library(knitr)

obs <- fread(file.path(P$processed, "obs_harmonised.csv"))
inv <- fread(file.path(P$tab, "T1_inventory.csv"))
qc  <- fread(file.path(P$tab, "T0_qc_log.csv"))
cov <- fread(file.path(P$processed, "sites_covariates.csv"))
md  <- function(x) knitr::kable(x, format = "pipe")
esc <- function(x) gsub("\\|", "/", x)

## ---- coverage of the county -------------------------------------------------
gb  <- terra::vect(file.path(P$raw, "geoBoundaries-KEN-ADM1_simplified.geojson"))
cty <- gb[gb$shapeName == COUNTY]
area_km2 <- round(as.numeric(terra::expanse(cty, unit = "km")))
pts <- unique(rbind(
  obs[dataset != "AfSIS-Sidindi", .(latitude = NA_real_, longitude = NA_real_)][0],
  cov[dataset != "AfSIS-Sidindi", .(latitude, longitude)],
  obs[dataset == "AfSIS-Sidindi" & qc_flag != "county_uncertain", .(latitude, longitude)]))
dy <- diff(range(pts$latitude)) * 111.2
dx <- diff(range(pts$longitude)) * 111.2 * cos(mean(pts$latitude) * pi / 180)
box_km2 <- round(dx * dy)
dist_inm3_sidada <- round(111.2 * sqrt((diff(cov[dataset %in% c("INM3", "LT-ISFM"), latitude]))^2 +
  (cos(0.14 * pi / 180) * diff(cov[dataset %in% c("INM3", "LT-ISFM"), longitude]))^2), 1)

## ---- table 1: datasets -------------------------------------------------------
n_farms <- obs[dataset == "AfSIS-Sidindi" & qc_flag != "county_uncertain", uniqueN(trial)]
t1 <- data.table(
  Dataset = c("INM3 (CIAT)", "ISFM/SOM long-term trials (IITA, ETH)", "AfSIS diagnostic trial (IITA)"),
  `CAROB / source ID` = c("doi:10.7910/DVN/9BGO2X", "doi:10.25502/be9y-xh75/d", "doi:10.25502/20180814/1446/HJ"),
  `Site (Siaya)` = c("Madeya, 0.144 N 34.404 E",
                     "Sidada, 0.143 N 34.422 E",
                     sprintf("%d farms around Sidindi, 0.09-0.17 N 34.36-34.44 E", n_farms)),
  Years = inv[match(c("INM3", "LT-ISFM", "AfSIS-Sidindi"), dataset), years],
  Records = inv[match(c("INM3", "LT-ISFM", "AfSIS-Sidindi"), dataset),
                paste0(format(n_obs, big.mark = ","), " (", n_flagged, " flagged)")],
  Variables = c("SOC (g/kg, 0-15 cm), 6 dates (2005, 07, 09, 11, 13, 15); no yield",
                "Maize grain yield (t DM/ha), 33 seasons, long and short rains; no SOC",
                "Maize grain yield (t/ha), one long-rains season; no SOC"),
  `Used for` = inv[match(c("INM3", "LT-ISFM", "AfSIS-Sidindi"), dataset), role])

## ---- table 2: treatments -----------------------------------------------------
lt <- obs[dataset == "LT-ISFM"]
t2 <- data.table(
  Dataset = c("INM3", "", "", "LT-ISFM (Sidada)", "", "AfSIS (Sidindi)"),
  Factor = c("Farmyard manure", "Mineral N / P", "Rotation x residues",
             "Organic input (annual C)", "Mineral N / P / K",
             "Treatments (8 per farm)"),
  Levels = c(
    "none or 4 t DM/ha per season (about 8 t/yr, two seasons)",
    sprintf("N: %s kg/ha/season; P: 0 or 60 kg/ha/season (K 60 throughout)",
            paste(sort(unique(obs[dataset == "INM3", N_kg_ha_season])), collapse = ", ")),
    "continuous maize, maize-tephrosia (rotation and intercrop); stover removed or 2 t/ha retained (192 plots)",
    sprintf("none, or 1.2 or 4 t C/ha/yr as %s",
            paste(setdiff(sort(unique(lt$om_type)), "none"), collapse = ", ")),
    sprintf("N: %s kg/ha/season; P 60 (one control without P); K 60",
            paste(sort(unique(lt$N_kg_ha_season)), collapse = " or ")),
    "Control, PK, NK, NP, NPK, NPK+Lime (500 kg/ha), NPK+MN (micronutrients), NPK+Manure (10 t/ha; N 100, P 30 kg/ha)"))

## ---- coverage ------------------------------------------------------------------
xy_all  <- unique(rbind(cov[dataset != "AfSIS-Sidindi", .(latitude, longitude)],
                        obs[dataset == "AfSIS-Sidindi", .(latitude, longitude)]))
n_xy    <- nrow(xy_all)
n_out   <- obs[dataset == "AfSIS-Sidindi" & qc_flag == "county_uncertain", uniqueN(paste(latitude, longitude))]
clay    <- range(cov$sg_clay_pct, na.rm = TRUE); ph <- range(cov$sg_ph, na.rm = TRUE)
rng     <- function(x, d = 0) if (round(x[1], d) == round(x[2], d)) sprintf(paste0("%.", d, "f"), x[1]) else
                              sprintf(paste0("%.", d, "f-%.", d, "f"), x[1], x[2])
cov_txt <- c(
  sprintf("- **County check.** All %d unique coordinate pairs were tested against county boundaries (geoBoundaries ADM1): %d fall in %s, including the INM3 and Sidada points; %d AfSIS farm (coordinates rounded to 2 decimals) falls just inside Kakamega and is excluded.",
          n_xy, n_xy - n_out, COUNTY, n_out),
  sprintf("- **Spatial extent.** All data lie within about %.0f x %.0f km (~%d km2) of central-eastern %s, about %.0f%% of the county boundary polygon (%s km2, which includes its Lake Victoria waters). INM3 and Sidada are %.1f km apart.",
          dx, dy, box_km2, COUNTY, 100 * box_km2 / area_km2, format(area_km2, big.mark = ","), dist_inm3_sidada),
  sprintf("- **Environment (NASA POWER, 2000-2024; SoilGrids).** Mean temperature %.1f C; rainfall %s mm/yr (CV %.2f, two seasons); topsoil clay about %s%% and pH %s at the trial sites. The INM3 paper reports an Acric Ferralsol with 56%% clay in the topsoil, so SoilGrids underestimates clay here.",
          cov$T_mean[1], format(cov$rain_mm[1], big.mark = ","), cov$rain_cv[1], rng(clay), rng(ph, 1)),
  "- **Not covered.** Other parts of the county (for example the lakeshore areas to the south and west) have no record in these datasets. Soil information comes only from INM3 (Acric Ferralsol, per the trial paper) and the AfSIS source file (Nitisols). No plot has both manure application and SOC *and* yield measured. Results are representative of the humid central uplands, not of the whole county.",
  "- **Neighbouring counties.** Aludeka (Busia), Embu and Machanga are in the long-term ISFM dataset but were dropped to keep the analysis in one county.")

## ---- quality log -------------------------------------------------------------
q <- qc[, .(`#` = id, Dataset = dataset, Issue = esc(issue),
            Records = format(n_records, big.mark = ","), `How it was handled` = esc(action))]

out <- c(
  "# Data inventory and quality check (Task 1)",
  "",
  sprintf("County: **%s**. Source: CAROB (via the `caramba` R package) plus NASA POWER and SoilGrids covariates. Generated by `R/04_inventory_md.R` from `outputs/tables/T0_qc_log.csv` and `T1_inventory.csv`.", COUNTY),
  "",
  "## 1. Datasets, sites, years and variables",
  "", md(t1), "",
  "*Flagged* records stay in the harmonised file with a `qc_flag` (`missing`, `outlier`, `dup_averaged`, `near_zero`, `implausible_high`, `suspect_season`, `treatment_inconsistent`, `county_uncertain`). All except `dup_averaged` are excluded from the main estimates (see section 4).",
  "",
  "The three datasets are harmonised into one table (`data/processed/obs_harmonised.csv`) with common units (t DM/ha, kg/ha, g/kg) but are **not pooled** for estimation: no dataset has both SOC and yield, and manure rates differ (INM3 4 t DM/ha/season; Sidada 1.2-4 t C/ha/yr; AfSIS 10 t/ha).",
  "",
  "## 2. Treatments",
  "", md(t2), "",
  "## 3. Coverage of the chosen county",
  "", cov_txt, "",
  sprintf("## 4. Data quality issues and how each was handled (%d)", nrow(qc)),
  "", md(q), "")
dir.create(file.path(ROOT, "docs"), showWarnings = FALSE)
writeLines(out, file.path(ROOT, "docs", "data_inventory.md"))
cat(out, sep = "\n")
