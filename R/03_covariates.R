# 03_covariates.R -- attach climate (NASA POWER) and soil (SoilGrids) covariates
# to the trial sites selected in 02_assemble_qc.R.
#
# Climate: NASA POWER monthly point data (MERRA-2 / satellite, ~0.5 deg), free,
#   no key. Used for (i) describing each site and (ii) the climate scalar used in
#   the model sensitivity run.
# Soil:    SoilGrids 2.0 REST API (250 m), topsoil SOC, clay, bulk density, pH.
#   Used to describe sites and as a fallback for bulk density when the trial did
#   not report it. Returned values are cached in data/processed so the pipeline
#   still runs if the API is down (it often is slow).

source("R/00_setup.R")
library(jsonlite)

sites <- fread(file.path(P$processed, "sites.csv"))   # written by 02_assemble_qc.R

## ---- NASA POWER ------------------------------------------------------------
power_monthly <- function(lon, lat, start = 2000, end = 2024) {
  url <- sprintf(paste0("https://power.larc.nasa.gov/api/temporal/monthly/point?",
                        "parameters=T2M,PRECTOTCORR&community=AG&longitude=%.4f&",
                        "latitude=%.4f&start=%d&end=%d&format=JSON"), lon, lat, start, end)
  j <- fromJSON(url)$properties$parameter
  d <- data.table(ym = names(j$T2M), T2M = unlist(j$T2M),
                  PREC_mm_day = unlist(j$PRECTOTCORR)[names(j$T2M)])
  d <- d[substr(ym, 5, 6) != "13"]                      # drop annual summary rows
  d[, `:=`(year = as.integer(substr(ym, 1, 4)), month = as.integer(substr(ym, 5, 6)))]
  first <- as.Date(sprintf("%d-%02d-01", d$year, d$month))
  nxt   <- as.Date(sprintf("%d-%02d-01", d$year + (d$month == 12), d$month %% 12 + 1))
  d[, days := as.integer(nxt - first)]
  d[, prec_mm := PREC_mm_day * days]
  d[T2M < -90, T2M := NA][PREC_mm_day < 0, prec_mm := NA]  # POWER missing = -999
  d[, .(year, month, T2M, prec_mm)]
}

clim_file <- file.path(P$processed, "climate_monthly.csv")
if (!file.exists(clim_file)) {
  clim <- rbindlist(lapply(seq_len(nrow(sites)), function(i) {
    Sys.sleep(1)  # be polite to the API
    cbind(site = sites$site[i], power_monthly(sites$longitude[i], sites$latitude[i]))
  }))
  fwrite(clim, clim_file)
}
clim <- fread(clim_file)

# RothC temperature rate modifier (Coleman & Jenkinson 1996), used only for the
# climate-scalar sensitivity run: a = 47.91 / (1 + exp(106.06 / (T + 18.27))).
rothc_temp <- function(T) 47.91 / (1 + exp(106.06 / (T + 18.27)))

clim_year <- clim[, .(T_mean = mean(T2M), rain_mm = sum(prec_mm),
                      r_temp = mean(rothc_temp(T2M))), by = .(site, year)]
clim_site <- clim_year[, .(T_mean = round(mean(T_mean), 1), rain_mm = round(mean(rain_mm)),
                           rain_cv = round(sd(rain_mm) / mean(rain_mm), 2)), by = site]
fwrite(clim_year, file.path(P$processed, "climate_annual.csv"))

## ---- SoilGrids -------------------------------------------------------------
soilgrids_point <- function(lon, lat) {
  props <- c("soc", "clay", "bdod", "phh2o")
  url <- sprintf(paste0("https://rest.isric.org/soilgrids/v2.0/properties/query?",
                        "lon=%.4f&lat=%.4f&%s&depth=0-5cm&depth=5-15cm&depth=15-30cm&value=mean"),
                 lon, lat, paste0("property=", props, collapse = "&"))
  j <- NULL
  for (attempt in 1:3) {            # the API is often slow; retry before giving up
    j <- tryCatch(fromJSON(url, simplifyVector = FALSE), error = function(e) NULL)
    if (!is.null(j)) break
    Sys.sleep(5)
  }
  if (is.null(j)) return(NULL)
  rbindlist(lapply(j$properties$layers, function(L) {
    data.table(prop = L$name, d_factor = L$unit_measure$d_factor,
               depth = vapply(L$depths, `[[`, "", "label"),
               value = vapply(L$depths, function(x) as.numeric(x$values$mean %||% NA), 0))
  }))
}
`%||%` <- function(a, b) if (is.null(a)) b else a

soil_file <- file.path(P$processed, "soilgrids_sites.csv")
if (!file.exists(soil_file)) {
  sg <- rbindlist(lapply(seq_len(nrow(sites)), function(i) {
    Sys.sleep(1)
    x <- soilgrids_point(sites$longitude[i], sites$latitude[i])
    if (is.null(x)) return(NULL)
    cbind(site = sites$site[i], x)
  }))
  if (nrow(sg)) {
    sg[, value := value / d_factor]
    # depth-weighted 0-20 cm mean (0-5: 5 cm, 5-15: 10 cm, 15-30: 5 of 15 cm)
    w <- c("0-5cm" = 5, "5-15cm" = 10, "15-30cm" = 5)
    sg <- sg[, .(value = sum(value * w[depth]) / 20), by = .(site, prop)]
    sg <- dcast(sg, site ~ prop, value.var = "value")
    setnames(sg, c("soc", "clay", "bdod", "phh2o"),
             c("sg_soc_gkg", "sg_clay_pct", "sg_bd", "sg_ph"), skip_absent = TRUE)
    # after dividing by d_factor: soc g/kg, clay %, bdod g/cm3, pH units
    fwrite(sg, soil_file)
  } else message("SoilGrids unreachable; continuing without it.")
}
sg <- if (file.exists(soil_file)) fread(soil_file) else data.table(site = sites$site)

covs <- Reduce(function(a, b) merge(a, b, by = "site", all.x = TRUE), list(sites, clim_site, sg))
fwrite(covs, file.path(P$processed, "sites_covariates.csv"))
save_tab(covs, "T2_site_covariates")
print(covs)
