# run_task1.R -- Task 1 in one go: data assembly, quality check and inventory.
#
#   Rscript R/run_task1.R        (from the repository root)
#
# Steps
#   01_get_carob.R     download the shortlisted CAROB datasets (caramba)
#   02_assemble_qc.R   harmonise, flag and log every quality issue, inventory table
#   03_covariates.R    NASA POWER climate + SoilGrids soil for each site
#   04_inventory_md.R  write docs/data_inventory.md
# Then a set of self-checks. The script stops with an error if any check fails,
# so a green run means the outputs below are internally consistent.
#
# Outputs
#   data/processed/obs_harmonised.csv     one row per plot x date x variable, with qc_flag
#   data/processed/sites.csv, sites_covariates.csv
#   outputs/tables/T0_qc_log.csv          every issue, records affected, action taken
#   outputs/tables/T1_inventory.csv       datasets, sites, years, treatments, variables
#   outputs/tables/T2_site_covariates.csv
#   outputs/figures/F1a_*.png, F1b_*.png  overview of SOC and yield data
#   docs/data_inventory.md                inventory + quality log as a document

if (!file.exists("run_all.R")) stop("Run from the repository root (the folder holding run_all.R).")

task1_steps <- c("R/01_get_carob.R", "R/02_assemble_qc.R", "R/03_covariates.R", "R/04_inventory_md.R")
for (s in task1_steps) {
  message("\n==== ", s, " ====")
  t0 <- Sys.time()
  source(s, local = new.env())
  message(sprintf("done in %.0f s", as.numeric(Sys.time() - t0, units = "secs")))
}

## ---- self-checks -------------------------------------------------------------
message("\n==== self-checks ====")
suppressMessages(library(data.table))
obs <- fread("data/processed/obs_harmonised.csv")
qc  <- fread("outputs/tables/T0_qc_log.csv")
inv <- fread("outputs/tables/T1_inventory.csv")
cov <- fread("data/processed/sites_covariates.csv")
check <- function(ok, msg) { cat(if (isTRUE(ok)) "  PASS  " else "  FAIL  ", msg, "\n", sep = ""); if (!isTRUE(ok)) stop("check failed: ", msg, call. = FALSE) }

check(all(c("INM3", "LT-ISFM", "AfSIS-Sidindi") %in% obs$dataset), "all three datasets present")
check(obs[qc_flag == "ok", !anyNA(value)], "no missing values among records flagged ok")
check(all(obs[qc_flag == "ok", value] >= 0), "no negative values among records flagged ok")
check(obs[variable == "SOC_gkg" & qc_flag == "ok", all(value > 5 & value < 60)], "SOC (g/kg) within 5-60 for records flagged ok")
check(obs[grepl("yield", variable) & qc_flag == "ok", all(value < 12)], "yields flagged ok are all below 12 t/ha")
check(obs[dataset == "INM3", uniqueN(plot_id)] == 192, "INM3 has 192 plots (4 reps x 48 treatments)")
check(obs[dataset == "LT-ISFM", all(site == "Sidada")], "long-term trial limited to Sidada")
check(obs[dataset == "LT-ISFM", !anyDuplicated(.SD), .SDcols = c("plot_id", "year", "season")],
      "one yield per plot x season after duplicate handling")
check(obs[dataset == "LT-ISFM" & qc_flag == "ok", uniqueN(paste(N_kg_ha_season, P_kg_ha_season, om_type, om_t_c_ha_yr)), by = plot_id][, all(V1 == 1)],
      "every plot has one treatment among records flagged ok")
check(!anyDuplicated(qc$id) && all(qc$n_records > 0), "quality log: unique ids, every issue affects at least one record")
check(all(nzchar(qc$action)), "quality log: every issue has an action")
check(inv[, sum(n_obs)] == nrow(obs), "inventory record counts add up to the harmonised table")
check(all(cov$county %in% c("Siaya", "Siaya/Kakamega")), "site counties are Siaya (one AfSIS farm flagged for Kakamega)")
check(obs[qc_flag == "county_uncertain", .N] > 0 && obs[qc_flag == "county_uncertain", all(dataset == "AfSIS-Sidindi")],
      "county-uncertain records belong to AfSIS only")
check(file.exists("docs/data_inventory.md"), "docs/data_inventory.md written")
message("\nTask 1 complete: ", nrow(obs), " harmonised records, ", nrow(qc), " quality issues logged.")
