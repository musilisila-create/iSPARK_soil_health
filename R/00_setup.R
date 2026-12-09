# 00_setup.R -- shared paths, packages and constants for the whole pipeline.
# Sourced at the top of every other script, so each script also runs on its own.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# Project root = folder that contains run_all.R (works from RStudio or Rscript).
ROOT <- normalizePath(".", mustWork = TRUE)
if (!file.exists(file.path(ROOT, "run_all.R"))) {
  stop("Run scripts from the repository root (the folder holding run_all.R).")
}

P <- list(
  raw       = file.path(ROOT, "data", "raw"),        # CAROB snapshot (not committed)
  processed = file.path(ROOT, "data", "processed"),  # small harmonised files (committed)
  fig       = file.path(ROOT, "outputs", "figures"),
  tab       = file.path(ROOT, "outputs", "tables")
)
invisible(lapply(P, dir.create, recursive = TRUE, showWarnings = FALSE))

# Study county and neighbours (neighbours used only where stated in the README).
COUNTY       <- "Siaya"
NEIGHBOURS   <- c("Busia", "Kakamega", "Vihiga", "Kisumu")
SIM_YEARS    <- 10

# Constants used in harmonisation (each is also listed, with its source, in
# outputs/tables/T3_parameters.csv).
INM3_FYM_T_DM_SEASON <- 4     # t DM/ha/season (Sommer et al. 2018, AGEE 254:82)
INM3_BD              <- 1.10  # g/cm3, 0-19 cm (Sommer et al. 2018, Table 1)
INM3_DEPTH_CM        <- 15    # SOC sampling depth (Sommer et al. 2018)
MANURE_C_FRAC        <- 0.25  # g C / g DM of smallholder cattle manure (assumption; see T3)

theme_set(theme_bw(base_size = 11))

save_fig <- function(p, name, w = 7, h = 4.5) {
  ggsave(file.path(P$fig, paste0(name, ".png")), p, width = w, height = h, dpi = 200)
}
save_tab <- function(x, name) {
  fwrite(x, file.path(P$tab, paste0(name, ".csv")))
}
