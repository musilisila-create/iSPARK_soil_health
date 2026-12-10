# 02_assemble_qc.R -- Task 1: harmonise the three CAROB datasets, check
# quality, log every issue and how it was handled, and write the inventory.
#
# Inputs : CAROB clean tables from 01_get_carob.R (data/raw/carob/...)
# Outputs: data/processed/obs_harmonised.csv   one row per plot x date x variable
#          data/processed/sites.csv            site coordinates + verified county
#          outputs/tables/T0_qc_log.csv        data quality issues and actions
#          outputs/tables/T1_inventory.csv     datasets, sites, years, treatments
#          outputs/figures/F1_*.png            data overview plots
#
# The three datasets are NOT pooled for estimation: each has its own role
# (see README). Harmonising gives one schema, one set of units and one QC log.

source("R/00_setup.R")
CL  <- file.path(P$raw, "carob", "data", "clean", "agronomy")
RAW <- file.path(P$raw, "carob", "data", "raw", "agronomy")

qc <- list()
log_qc <- function(dataset, issue, n, action, check = "") {
  qc[[length(qc) + 1]] <<- data.table(dataset, issue, n_records = n, action, check)
}

## =========================================================================
## 1. INM3 (doi:10.7910/DVN/9BGO2X) -- SOC 2005-2015, Madeya, Siaya
## =========================================================================
iw <- fread(file.path(CL, "doi_10.7910_DVN_9BGO2X.csv"))
il <- fread(file.path(CL, "doi_10.7910_DVN_9BGO2X_long.csv"))
inm <- merge(il, iw, by = c("dataset_id", "record_id"))
inm[, plot_id := as.character(plot_id)]

log_qc("INM3", "Dataset also contains the CT1 tillage trial (Nyabeda), not a manure trial",
       inm[trial_id == "CT1", .N], "CT1 rows dropped; only INM3 kept")
inm <- inm[trial_id == "INM3"]

# Residue management is in the source sheet but not carried into CAROB.
src <- as.data.table(readxl::read_excel(file.path(RAW, "doi_10.7910_DVN_9BGO2X", "03. SOC N INM3.xlsx"),
                                         sheet = "SOC N INM3"))
res <- unique(src[, .(plot_id = as.character(Plot), residues = Residues)])
inm <- merge(inm, res, by = "plot_id", all.x = TRUE)
log_qc("INM3", "Residue management (R+/R-) present in source sheet but dropped by CAROB script",
       nrow(inm), "Re-joined from source file by plot number")

log_qc("INM3", "Manure (FYM) rate missing in CAROB (only +/- FYM recorded)",
       inm[OM_type == "farmyard manure", .N],
       sprintf("Set to %g t DM/ha/season from Sommer et al. (2018)", INM3_FYM_T_DM_SEASON),
       "Rate confirmed in CIAT model report (Sommer 2017) and AGEE paper")

# rotation labels: two spellings for the intercrop
n_rot <- inm[crop_rotation == "maize;tephrosia", .N]
inm[crop_rotation == "maize;tephrosia", crop_rotation := "maize; tephrosia intercrop"]
log_qc("INM3", "Inconsistent rotation label ('maize;tephrosia' vs 'maize; tephrosia')", n_rot,
       "Recoded to 'maize; tephrosia intercrop' (Rotation code 'Intercr' in source)")

n_na <- inm[is.na(soil_SOC), .N]
log_qc("INM3", "SOC recorded as 'Missing' in source", n_na, "Kept as NA, flagged 'missing'; excluded from fitting")

# Outliers: value far from the median of its treatment x date cell (robust z).
inm[, `:=`(med = median(soil_SOC, na.rm = TRUE), mad = mad(soil_SOC, na.rm = TRUE)),
    by = .(OM_type, N_fertilizer, P_fertilizer, crop_rotation, residues, date)]
# Rule: > 40 % away from the median of the same treatment on the same date.
# SOC in a 12-year-old trial cannot plausibly differ by that much between
# replicates; a robust-z rule (|z| > 5) flagged 15 values, most of them
# plausible 10-25 % deviations, so we kept the simpler relative rule.
inm[, rel_dev := (soil_SOC - med) / med]
inm[, qc_flag := fcase(is.na(soil_SOC), "missing",
                       !is.na(rel_dev) & abs(rel_dev) > 0.40, "outlier",
                       default = "ok")]
out_tab <- inm[qc_flag == "outlier", .(plot_id, date, soil_SOC = round(soil_SOC, 2), cell_median = round(med, 2))]
log_qc("INM3", "Implausible SOC values (> 40 % from median of same treatment and date; ~2x neighbours)",
       nrow(out_tab), "Flagged 'outlier'; excluded from calibration, kept in file",
       paste(apply(out_tab, 1, paste, collapse = " "), collapse = "; "))

log_qc("INM3", "SOC depth and bulk density not in CAROB", nrow(inm),
       sprintf("Depth %d cm and BD %.2f g/cm3 from Sommer et al. (2018); used for g/kg -> t C/ha",
               INM3_DEPTH_CM, INM3_BD))

log_qc("INM3", "No maize yields in this dataset (CAROB yield column empty)", nrow(inm),
       "Crop C inputs for the model taken from Sidada yields (2 km away, same design family)")

inm_h <- inm[, .(
  dataset = "INM3", trial = "INM3", site = "Madeya (INM3)", plot_id, rep,
  rotation = crop_rotation, residues,
  om_type = fifelse(OM_type == "farmyard manure", "manure", "none"),
  om_t_dm_ha_season = fifelse(OM_type == "farmyard manure", INM3_FYM_T_DM_SEASON, 0),
  N_kg_ha_season = N_fertilizer, P_kg_ha_season = P_fertilizer, K_kg_ha_season = K_fertilizer,
  date = as.IDate(date), year = year(as.IDate(date)), season = "between seasons",
  variable = "SOC_gkg", value = soil_SOC * 10,              # % -> g/kg
  depth_cm = INM3_DEPTH_CM, qc_flag)]
inm_h[, om_t_c_ha_yr := om_t_dm_ha_season * 2 * MANURE_C_FRAC]

## =========================================================================
## 2. ISFM/SOM long-term trials (doi:10.25502/be9y-xh75/d) -- yields, Sidada
## =========================================================================
lt  <- fread(file.path(CL, "doi_10.25502_be9y-xh75_d.csv"), colClasses = list(character = "plot_id"))
ltr <- fread(file.path(RAW, "doi_10.25502_be9y-xh75_d", "yield_data_combined.csv"))

log_qc("LT-ISFM", "Three of four sites are outside Siaya (Aludeka=Busia; Embu, Machanga=central/eastern Kenya)",
       lt[location != "Sidada", .N], "Dropped; only Sidada (Siaya) kept")
lt <- lt[location == "Sidada"]

# CAROB recodes source OM codes; 'MS' (maize stover) and 'CL4' became 'unknown'.
# Re-attach the source code by row order within site (CAROB keeps row order).
ltr <- ltr[Site == "Sidada"]
stopifnot(nrow(ltr) == nrow(lt), all.equal(ltr$grainYield * 1000, lt$yield))
lt[, om_code := ltr$OM_type]
log_qc("LT-ISFM", "OM_type 'MS' (maize stover) and 'CL4' recoded to 'unknown' by CAROB",
       lt[OM_type == "unknown", .N], "Source code restored; MS = maize stover; CL4 rows dropped (undocumented code)")
n_cl4 <- lt[om_code == "CL4" | is.na(OM_amount), .N]
lt <- lt[om_code != "CL4" & !is.na(OM_amount)]

log_qc("LT-ISFM", "OM_amount is kg C/ha/yr in the source dictionary, stored by CAROB as kg/ha of material",
       lt[OM_amount > 0, .N],
       sprintf("Kept as t C/ha/yr; converted to t DM/ha/season with manure C fraction %.2f (assumption)", MANURE_C_FRAC))

# Seasons: CAROB maps LRS->'short rains' and SRS->'long rains' (swapped).
# Re-derive season from harvest month, which is unambiguous in this climate:
# long-rains crop harvested Jun-Oct; short-rains crop harvested Nov-Feb.
lt[, hd := as.IDate(harvest_date)]
lt[, hm := month(hd)]
lt[, season2 := fifelse(hm %in% 6:10, "long rains", "short rains")]
lt[, season_year := fifelse(hm %in% 1:3, year(hd) - 1L, year(hd))]
n_swap <- lt[(season == "short rains" & season2 == "long rains") | (season == "long rains" & season2 == "short rains"), .N]
log_qc("LT-ISFM", "Season labels swapped by CAROB (source LRS = long rains mapped to 'short rains')",
       n_swap, "Season re-derived from harvest month (Jun-Oct = long rains; Nov-Feb = short rains)",
       "Source LRS rows are harvested Jul-Sep; SRS rows Jan-Feb")
n_dec <- lt[season == "short rains" & hm == 12, .N]   # CAROB 'short rains' == source LRS
log_qc("LT-ISFM", "One harvest in December labelled LRS in source (2017: 138 rows in one season)",
       n_dec, "Assigned to short rains 2017 by harvest month")

n_noplot <- lt[is.na(plot_id) | plot_id == "", .N]
log_qc("LT-ISFM", "Records without plot number (2013 and 2014 long rains)", n_noplot,
       "Dropped (cannot be linked to a plot; one is labelled CT but has 120 kg N)")
lt <- lt[!(is.na(plot_id) | plot_id == "")]

dups <- lt[, .N, by = .(plot_id, season_year, season2)][N > 1]
dup_ids <- paste(unique(dups$plot_id), collapse = ", ")
log_qc("LT-ISFM", "Duplicate plot x season yields (same plot, treatment and date, different values)",
       dups[, sum(N)],
       "Averaged per plot and season; flagged 'dup_averaged'",
       sprintf("Plots %s (control CT, 0 N, 60 P), 2012-2014; second values in contiguous ID blocks, suggesting a repeated data-entry batch", dup_ids))
num_cols <- c("yield", "OM_amount", "N_fertilizer", "P_fertilizer", "K_fertilizer")
lt[, n_dup := .N, by = .(plot_id, season_year, season2)]
lt <- lt[, c(lapply(.SD[, ..num_cols], mean),
             .(rep = rep[1], om_code = om_code[1], hd = hd[1], n_dup = n_dup[1],
               latitude = latitude[1], longitude = longitude[1])),
         by = .(plot_id, season_year, season2)]
log_qc("LT-ISFM", "Yield moisture basis not recorded in CAROB (yield_isfresh = NA)", nrow(lt),
       "Source dictionary states t/ha dry-matter basis; kept as DM, converted to 13.5% moisture only for economics")

# Plausibility: DM grain yield > 12 t/ha is not credible for Siaya (record trials ~10 t/ha);
# exact zeros are crop failures or missing values.
# A plot keeps its treatment for the whole trial. Compare each record with the
# plot's most frequent treatment (N rate, P rate, organic input).
lt[, trt_key := paste(om_code, round(OM_amount), round(N_fertilizer), round(P_fertilizer))]
lt[, trt_mode := names(which.max(table(trt_key))), by = plot_id]
lt[, trt_bad := trt_key != trt_mode]
bad_p <- lt[trt_bad == TRUE, sort(unique(plot_id))]
log_qc("LT-ISFM", "Plot treatment label changes within the trial (N rate swapped between two plots in the first records)",
       lt[trt_bad == TRUE, .N],
       "Flagged 'treatment_inconsistent'; excluded from yield-gain estimates (cannot tell which label is correct)",
       sprintf("Plots %s, %s; the other 31 seasons are consistent",
               paste(bad_p, collapse = " and "),
               paste(unique(lt[trt_bad == TRUE, season_year]), collapse = ", ")))
lt[, yield_t := yield / 1000]
lt[, qc_flag := fcase(yield_t > 12, "implausible_high",
                      yield_t <= 0.1, "near_zero",
                      trt_bad, "treatment_inconsistent",
                      n_dup > 1, "dup_averaged",
                      default = "ok")]
log_qc("LT-ISFM", "Grain yield > 12 t DM/ha (max 17.5)", lt[qc_flag == "implausible_high", .N],
       "Flagged; excluded from yield-gain estimates")
log_qc("LT-ISFM", "Grain yield <= 0.1 t/ha (possible crop failure or missing coded as ~0)",
       lt[qc_flag == "near_zero", .N], "Flagged; excluded (cannot tell failure from missing)")

om_map <- c(CT = "none", FYM = "manure", SD = "sawdust", MS = "maize stover",
            TD = "tithonia", CC = "calliandra")
lt_h <- lt[, .(
  dataset = "LT-ISFM", trial = "ISFM/SOM long-term", site = "Sidada", plot_id, rep,
  rotation = "maize; maize", residues = "R-",
  om_type = om_map[om_code],
  om_t_c_ha_yr = OM_amount / 1000,
  om_t_dm_ha_season = fifelse(om_code == "FYM", OM_amount / 1000 / MANURE_C_FRAC / 2, NA_real_),
  N_kg_ha_season = N_fertilizer, P_kg_ha_season = P_fertilizer, K_kg_ha_season = K_fertilizer,
  date = hd, year = season_year, season = season2,
  variable = "yield_t_ha_dm", value = yield_t, depth_cm = NA_integer_, qc_flag)]
lt_h[om_type == "none", om_t_dm_ha_season := 0]

## =========================================================================
## 3. AfSIS diagnostic trial, Sidindi (doi:10.25502/20180814/1446/HJ)
## =========================================================================
hj <- fread(file.path(CL, "doi_10.25502_20180814_1446_HJ.csv"))
log_qc("AfSIS-Sidindi", "Planting dates span 2007-2013 for a single 2010 long-rains trial (CAROB notes dates 'are a mess')",
       hj[year(as.IDate(planting_date)) != 2010, .N],
       "All plots assigned to long rains 2010 (dataset and trial IDs 'Sidi2010', file 'lr2010')")
log_qc("AfSIS-Sidindi", "Several farms share coordinates (18 coordinate pairs for 23 farms; 2 decimals)",
       hj[, uniqueN(trial_id)] - uniqueN(hj[, .(latitude, longitude)]),
       "Kept; coordinates used only for county check and covariates at ~1 km")
log_qc("AfSIS-Sidindi", "Manure rate (10 t/ha) given without fresh/dry basis or quality",
       hj[OM_amount > 0, .N], "Kept as reported; treated as fresh weight in economics (stated assumption)")
log_qc("AfSIS-Sidindi", "Yield moisture basis unknown ('Grn_yld_adj', yield_moisture = NA)", nrow(hj),
       "Kept as reported; used only as a within-farm difference (NPK+Manure minus NPK), where basis cancels")
log_qc("AfSIS-Sidindi", "Unbalanced design: 7-10 plots per farm (NPK replicated on some farms, some treatments missing)", hj[, uniqueN(treatment), by = trial_id][V1 < 8, .N],
       "Paired comparison uses only farms with both NPK and NPK+Manure plots")
hj[, qc_flag := fifelse(yield > 12000, "implausible_high", "ok")]

# County check per farm (coordinates have 2 decimals, ~1.1 km).
gb <- file.path(P$raw, "geoBoundaries-KEN-ADM1_simplified.geojson")
if (!file.exists(gb)) download.file(paste0("https://media.githubusercontent.com/media/wmgeolab/geoBoundaries/",
  "main/releaseData/gbOpen/KEN/ADM1/geoBoundaries-KEN-ADM1_simplified.geojson"), gb, mode = "wb", quiet = TRUE)
counties <- terra::vect(gb)
farm <- unique(hj[, .(trial_id, latitude, longitude)])
farm[, county_xy := terra::extract(counties, terra::vect(farm, geom = c("longitude", "latitude"),
                                                         crs = "EPSG:4326"))$shapeName]
hj <- merge(hj, farm[, .(trial_id, county_xy)], by = "trial_id")
log_qc("AfSIS-Sidindi", "Farm recorded as Siaya but its (rounded) coordinates fall just inside Kakamega",
       hj[county_xy != "Siaya", uniqueN(trial_id)],
       "Flagged 'county_uncertain'; excluded from the Siaya yield-gain estimate",
       paste(unique(hj[county_xy != "Siaya", paste(trial_id, site, latitude, longitude)]), collapse = "; "))
hj[county_xy != "Siaya" & qc_flag == "ok", qc_flag := "county_uncertain"]

hj_h <- hj[, .(
  dataset = "AfSIS-Sidindi", trial = trial_id, site = paste0("Sidindi", fifelse(is.na(site) | site == "", "", paste0(" - ", site))),
  plot_id = paste(trial_id, treatment), rep = 1L, rotation = NA_character_, residues = NA_character_,
  om_type = fifelse(OM_amount > 0, "manure", "none"),
  om_t_c_ha_yr = NA_real_, om_t_dm_ha_season = NA_real_, om_t_fresh_ha = OM_amount / 1000,
  N_kg_ha_season = N_fertilizer, P_kg_ha_season = P_fertilizer, K_kg_ha_season = K_fertilizer,
  date = as.IDate("2010-04-15"), year = 2010L, season = "long rains",
  variable = "yield_t_ha", value = yield / 1000, depth_cm = NA_integer_, qc_flag,
  treatment, latitude, longitude)]

## Season-level anomalies ------------------------------------------------------
# A season where most of the implausible (>12 t/ha) yields cluster and whose
# remaining mean is far above its season type is suspect as a whole.
bad <- lt_h[qc_flag == "implausible_high", .N, by = .(year, season)][order(-N)][1]
sm  <- lt_h[qc_flag %in% c("ok", "dup_averaged"), .(m = mean(value)), by = .(year, season)]
typ <- sm[season == bad$season & !(year == bad$year), median(m)]
sus <- sm[year == bad$year & season == bad$season, m]
log_qc("LT-ISFM", sprintf("Suspect season: %s %d holds %d of %d yields > 12 t/ha; remaining mean %.1f vs typical %.1f t DM/ha for that season",
                          bad$season, bad$year, bad$N, lt_h[qc_flag == "implausible_high", .N], sus, typ),
       lt_h[year == bad$year & season == bad$season, .N],
       "Whole season flagged 'suspect_season'; excluded from main yield-gain estimate, included in sensitivity")
lt_h[year == bad$year & season == bad$season & qc_flag %in% c("ok", "dup_averaged"), qc_flag := "suspect_season"]
d13 <- inm_h[qc_flag == "ok" & rotation == "maize; maize", .(m = mean(value, na.rm = TRUE)), by = .(year, om_type)]
d13 <- dcast(d13, year ~ om_type, value.var = "m")
log_qc("INM3", sprintf("2013 SOC dip in manure plots (%.1f g/kg) then rebound in 2015 (%.1f g/kg); suggests sampling/lab batch effect",
                       d13[year == 2013, manure], d13[year == 2015, manure]),
       inm_h[year == 2013, .N],
       "Retained; model is fitted to the trend, and 2013 is in the test period, so the effect is visible in test metrics")

## =========================================================================
## 4. Combine, sites, county check
## =========================================================================
obs <- rbindlist(list(inm_h, lt_h, hj_h), use.names = TRUE, fill = TRUE)
obs[, county := COUNTY]
fwrite(obs, file.path(P$processed, "obs_harmonised.csv"))

sites <- unique(rbind(
  inm[, .(site = "Madeya (INM3)", dataset = "INM3", latitude, longitude)],
  lt[,  .(site = "Sidada", dataset = "LT-ISFM", latitude, longitude)],
  hj[,  .(site = "Sidindi (AfSIS)", dataset = "AfSIS-Sidindi",
          latitude = mean(latitude), longitude = mean(longitude))]))

# County check against geoBoundaries ADM1 (CC BY 4.0). Cached in data/raw.
gb <- file.path(P$raw, "geoBoundaries-KEN-ADM1_simplified.geojson")
if (!file.exists(gb)) download.file(paste0("https://media.githubusercontent.com/media/wmgeolab/geoBoundaries/",
  "main/releaseData/gbOpen/KEN/ADM1/geoBoundaries-KEN-ADM1_simplified.geojson"), gb, mode = "wb", quiet = TRUE)
counties <- terra::vect(gb)
pts_all <- unique(rbind(sites[dataset != "AfSIS-Sidindi", .(dataset, latitude, longitude)],
                        hj[, .(dataset = "AfSIS-Sidindi", latitude, longitude)]))
pts_all[, county_check := terra::extract(counties, terra::vect(pts_all, geom = c("longitude", "latitude"),
                                                                 crs = "EPSG:4326"))$shapeName]
sites[, county := pts_all[dataset == .BY$dataset, paste(unique(county_check), collapse = "/")], by = dataset]
log_qc("All", "County not recorded in INM3 and LT-ISFM; AfSIS records 'Siaya'",
       nrow(pts_all), sprintf("Point-in-polygon check vs geoBoundaries ADM1: %s",
                              paste(names(table(pts_all$county_check)), table(pts_all$county_check), sep = "=", collapse = ", ")))
fwrite(sites, file.path(P$processed, "sites.csv"))

## =========================================================================
## 5. Inventory and QC log
## =========================================================================
inv <- obs[, .(
  sites = uniqueN(site), plots = uniqueN(plot_id),
  years = paste(range(year), collapse = "-"), n_seasons_or_dates = uniqueN(paste(year, season, date)),
  treatments = uniqueN(paste(om_type, om_t_c_ha_yr, om_t_dm_ha_season, om_t_fresh_ha, N_kg_ha_season, P_kg_ha_season, rotation, residues)),
  organic_inputs = paste(sort(unique(om_type)), collapse = "; "),
  N_rates = paste(sort(unique(N_kg_ha_season)), collapse = "/"),
  variables = paste(unique(variable), collapse = "; "),
  n_obs = .N, n_flagged = sum(qc_flag != "ok", na.rm = TRUE)), by = dataset]
inv <- merge(inv, sites[, .(county = paste(unique(county), collapse = "/")), by = dataset], by = "dataset")
inv[, role := c("AfSIS-Sidindi" = "On-farm yield response (Task 4 check)",
                "INM3" = "SOC calibration/testing (Tasks 2-3)",
                "LT-ISFM" = "Long-term manure yield response (Tasks 2, 4)")[dataset]]
save_tab(inv, "T1_inventory")
qc <- rbindlist(qc); qc[, id := .I]; setcolorder(qc, "id")
save_tab(qc, "T0_qc_log")

## =========================================================================
## 6. Overview figures
## =========================================================================
f1 <- obs[dataset == "INM3" & rotation == "maize; maize" & qc_flag == "ok",
          .(SOC = mean(value), se = sd(value) / sqrt(.N)), by = .(date, om_type, N = N_kg_ha_season)]
p1 <- ggplot(f1, aes(date, SOC, colour = om_type, group = interaction(om_type, N))) +
  geom_line(alpha = .5) + geom_point(aes(shape = factor(N)), size = 2) +
  stat_summary(aes(group = om_type), fun = mean, geom = "line", linewidth = 1.2) +
  labs(x = NULL, y = "SOC, 0-15 cm (g/kg)", colour = "Organic input", shape = "N (kg/ha/season)",
       title = "INM3, Siaya: topsoil SOC under continuous maize (residues removed)",
       subtitle = "Thin lines = N rates; thick = mean over N. Mean of 4 reps.")
save_fig(p1, "F1a_INM3_SOC_trends")

f2 <- obs[dataset == "LT-ISFM" & qc_flag %in% c("ok", "dup_averaged") & om_type %in% c("none", "manure") & P_kg_ha_season == 60,
          .(y = mean(value)), by = .(year, season, om = paste(om_type, om_t_c_ha_yr), N = N_kg_ha_season)]
p2 <- ggplot(f2, aes(year, y, colour = om)) + geom_line() + geom_point(size = 1) +
  facet_grid(season ~ paste("N =", N, "kg/ha/season")) +
  labs(x = NULL, y = "Grain yield (t DM/ha)", colour = "Organic input (t C/ha/yr)",
       title = "Sidada, Siaya: maize yield with and without manure")
save_fig(p2, "F1b_Sidada_yields", w = 9, h = 5)

print(inv); print(qc[, .(id, dataset, n_records, issue)])
