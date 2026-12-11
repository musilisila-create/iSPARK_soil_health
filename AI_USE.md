# AI use: how generative AI was used in this work

*iSPARK Soil Health and ISFM Specialist assignment, Siaya County.*

## 1. Tool

- **Claude** (Anthropic), used through a Claude Code session on
  claude.ai, with access to a cloud Linux workspace (R 4.3), web search,
  and a link to my Mac for reading and writing project
  folders. 
- No other generative AI tool was used.

## 2. What I did with AI

| Part of the work                | What the AI produced                                                                                                                                                       |
|---------------------------------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| Pipeline and README             | A first diagram and README structure                                                                                                                                       |
| Task 1: data assembly and QC    | R scripts to download CAROB data, assemble, QC and inventory the three Siaya datasets;                                                                                     |
| Task 2: SOC model               | A one-pool first-order model (Hénin-Dupuis) run with SoilR, and a two-pool ICBM version for comparison; literature parameter values and their sources; the three scenarios |
| Task 3: calibration and testing | Calibration code (k and h_man), plot-bootstrap uncertainty, sensitivity test, fit metrics (RMSE, rRMSE, bias, EF), figures; the diagnosis of the 2013 SOC dip              |
| Task 4: investment case         | A partial-budget script (yield gain from the Sidada trial, cross-check with AfSIS, cost and price inputs with sources, break-even and sensitivity)                         |

## 3. Prompts that shaped the work

- “Do not create your own mermaid workflow, use the png file” (README).
- “Now forget about the code you have produced for task 2. Lets recreate
  them here” and “lets first build using soilR”.
- “Do not write any code to my mac until we are sure which model to be
  used for calibration.”
- “Do not write any file yet until we see what the calibrations look
  like.”
- “Look back at the data QC report for INM3 for 2013 and assess what
  caused drop in soc in plots with manure.”


## 4. What was accepted, changed or rejected

- **Rejected:** the AI’s Mermaid workflow; the first Task 2 code
  (rebuilt from scratch); the two-pool model as the main model (kept
  only as a comparison, since the two differ by under 0.5 g/kg after ten
  years).
- **Changed after errors:** a data-loading bug in the QC report (“object
  ‘obs’ not found”), leftover lines in `run_all.R` that broke parsing, a
  function argument that clashed with a column name, and PDF build
  problems. Each was fixed and the code re-run.

## 5. How the output was checked

- All R scripts were run end to end in the cloud workspace, and the
  copies in the repo were compared byte for byte (md5) with the tested
  versions.
- SoilR output was compared with the exact analytic solution; scenario
  order (c above b above a) and the direction of change in SOC were
  checked in code.
- Calibration was tested on years not used for fitting, with a 500-fit
  plot bootstrap for uncertainty.

## 7. Declaration

I Andrew M. SIla remains responsible for all analysis, interpretation and
written content submitted.
