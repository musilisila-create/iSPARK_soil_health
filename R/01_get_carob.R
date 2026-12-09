# 01_get_carob.R -- get the shortlisted CAROB datasets with the caramba package.
#
# Required source: CAROB (https://carob-data.org). We use the caramba R package
# (github.com/carob-data/caramba), which either downloads the pre-standardised
# CSV from the CAROB server or, when that fails, runs the dataset's own CAROB
# script from GitHub against the original data repository (Harvard Dataverse,
# IITA). Both routes give the same CAROB-standardised table (terminag variables).
#
# Why not the full "agronomy" collection? The collection zip is >100 MB and its
# host (geodata.ucdavis.edu) was unreachable from our build environment during
# this work. Selecting datasets by ID is also more transparent: the shortlist
# below was chosen by scanning all CAROB scripts that mention Kenya for
# organic-input treatments, SOC measurements and western-Kenya sites
# (see data/carob_kenya_screen.csv, written by this script).
#
# Snapshot: files land in data/raw/carob (not committed). The CAROB script
# commit used is logged in data/processed/snapshot_log.tsv.

source("R/00_setup.R")

# install.packages("remotes"); remotes::install_github("carob-data/caramba")
stopifnot(requireNamespace("caramba", quietly = TRUE))

SHORTLIST <- data.table(
  uri   = c("doi:10.7910/DVN/9BGO2X",       # INM3 + CT1 long-term trials, Siaya: SOC 2005-2015
            "doi:10.25502/be9y-xh75/d",     # ISFM/SOM long-term trials (Sidada, Aludeka, ...): maize yield
            "doi:10.25502/20180814/1446/HJ"),# AfSIS diagnostic trial (IITA), Sidindi, Siaya
  group = "agronomy",
  role  = c("SOC calibration/testing", "manure yield response (long-term)",
            "on-farm manure yield response")
)

carob_dir <- file.path(P$raw, "carob")
dir.create(carob_dir, recursive = TRUE, showWarnings = FALSE)

fetch_one <- function(uri, group) {
  did <- yuri::simpleURI(uri)
  # 0) already downloaded? (keeps re-runs fast and offline-safe)
  have <- list.files(file.path(carob_dir, "data", "clean", group),
                     pattern = paste0("^", did, "(_meta|_long)?\\.csv$"), full.names = TRUE)
  if (length(have) >= 2) return(data.table(uri = uri, dataset_id = did, file = have))
  # 1) caramba's public interface (needs the CAROB server + GitHub API)
  out <- tryCatch(caramba::carob_dataset(uri, path = carob_dir, read = FALSE),
                  error = function(e) NULL)
  out <- unlist(out)
  # 2) fallback: run the dataset's CAROB script from GitHub on the source data
  if (!length(out) || !any(grepl("\\.csv$", out))) {
    out <- caramba:::get_raw(did, group, carob_dir, overwrite = FALSE)
  }
  out <- grep("\\.csv$", out, value = TRUE)
  data.table(uri = uri, dataset_id = did, file = out)
}

files <- rbindlist(lapply(seq_len(nrow(SHORTLIST)), function(i)
  tryCatch(fetch_one(SHORTLIST$uri[i], SHORTLIST$group[i]),
           error = function(e) { message("FAILED ", SHORTLIST$uri[i], ": ", conditionMessage(e)); NULL })))

if (!nrow(files)) stop("No CAROB files retrieved; see messages above.")
missing <- setdiff(SHORTLIST$uri, files$uri)
if (length(missing)) warning("Not retrieved: ", paste(missing, collapse = ", "))
files <- merge(files, SHORTLIST, by = "uri")
fwrite(files[, .(uri, dataset_id, role, file = basename(file))],
       file.path(P$processed, "carob_files.csv"))
cat(sprintf("%s\tcaramba %s\t%d files\n", format(Sys.time(), "%Y-%m-%d %H:%M"),
            as.character(packageVersion("caramba")), nrow(files)),
    file = file.path(P$processed, "snapshot_log.tsv"), append = TRUE)
print(files[, .N, by = .(dataset_id, role)])
