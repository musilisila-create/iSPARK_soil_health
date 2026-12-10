# iSPARK technical assignment: soil organic carbon and manure in Siaya County, Kenya

Soil Health and ISFM Specialist assignment. Public data only (CAROB, NASA POWER, SoilGrids, literature).

## Workflow

![Workflow: inputs, Tasks 1-4 and deliverables](docs/workflow.png)

## Study area and rationale

**County: Siaya.** 
All three CAROB datasets with SOC or maize yield under amendments are in Siaya
(INM3 at Madeya, LT-ISFM at Sidada about 2 km away, AfSIS at Sidindi); they
cover roughly 9 x 8 km in central-eastern Siaya. However no dataset has both SOC and yield.

## Data

| Dataset | DOI | Content |
|---|---|---|
| INM3 | 10.7910/DVN/9BGO2X | SOC, Madeya, 2005-2015, 192 plots |
| LT-ISFM / SOM | 10.25502/be9y-xh75/d | Maize yields, Sidada, 2005-2021 |
| AfSIS Sidindi | 10.25502/20180814/1446/HJ | On-farm yields, 2010 long rains |

Full inventory and the 28 logged quality issues: [`data inventory`](docs/harmonised_data_qc.pdf).

## How to run

```r
# R >= 4.3. Install packages (renv.lock to be added), then from the repo root:
source("run_all.R")
```

`run_all.R` runs the numbered scripts in `R/` in order. The raw CAROB files are not committed
(`data/raw/` is git-ignored). `R/01_get_carob.R` downloads them with the `caramba` package;
INM3 on Harvard Dataverse needs a guestbook entry, so supply your own details there.

## Repository structure

```
R/              00_setup, 01_get_carob, 02_assemble_qc, 03_covariates, 04_inventory_md,
                fn_soc_model, run_task1  (05-07 for Tasks 2-4 in progress)
data/processed/ small harmonised tables (raw snapshot not committed)
docs/           data_inventory.md
outputs/        figures/ and tables/
run_all.R       entry point
AI_USE.md       Gen-AI use log
technical_note, investment_case   written by the author
```

## Status

- [x] Task 1: data assembly, QC and inventory
- [x] Task 2: SOC model and scenarios
- [x] Task 3: calibration and testing
- [x] Task 4: investment case
- [ ] renv.lock, AI_USE.md, notes

## With more time
With more time, I would first collect better data, such as measured crop inputs and carbon fractions, clay, 
and then compare other soil carbon models like RothC, because the model type changed our results very little
while the data gaps limited them most.
