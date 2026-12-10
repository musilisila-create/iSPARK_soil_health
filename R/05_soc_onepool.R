# 05_soc_onepool.R -- Task 2: one-pool first-order SOC model for maize in Siaya,
# run with SoilR::OnepModel, literature parameters.
#
#   dC/dt = h_crop*I_root + h_stover*I_stover + h_man*I_man - k*C
#
# Site     : Madeya, Siaya (INM3 trial, 0.144 N, 34.404 E), 0-15 cm, 10 years
# Scenarios: a. no organic input, 90 kg N + 60 kg P/ha
#            b. farmyard manure (FYM) 4 t/ha, no mineral fertilizer
#            c. FYM 4 t/ha + 90 kg N + 60 kg P/ha
# Why one pool: at Madeya's temperature the ICBM young pool turns over in ~2
# months, so a two-pool model behaves like this one after year 1 (tested: <0.5
# g/kg apart after 10 years), and the data cannot identify a second rate.
#
# Inputs : data/processed/obs_harmonised.csv, climate_monthly.csv
# Outputs: outputs/tables/T3_onepool_parameters.csv, T4_onepool_scenarios.csv
#          outputs/figures/F2_onepool_scenarios.png

source("R/00_setup.R")
source("R/fn_onepool.R")
suppressPackageStartupMessages(library(SoilR))

obs  <- fread(file.path(P$processed, "obs_harmonised.csv"))
clim <- fread(file.path(P$processed, "climate_monthly.csv"))
ok   <- obs[qc_flag == "ok"]

# ---------------------------------------------------------------------------
# Step 1. Parameters, each with a source
# ---------------------------------------------------------------------------
cs     <- climate_scalar(clim)
k_ref  <- 0.00605                       # old-pool decay at Ultuna, 1/yr (Andren & Katterer 1997)

par_tab <- data.table(
  parameter = c("k", "k_ref", "r_clim", "h_crop", "h_stover", "h_man",
                "HI", "RS", "extra_root", "c_plant", "stover_ret",
                "fym_t_dm_yr", "c_fym", "bd", "depth_cm"),
  value = c(round(k_ref * cs$r, 4), k_ref, round(cs$r, 3), 0.35, 0.125, 0.27,
            0.45, 0.18, 0.65, 0.45, 0,
            2 * INM3_FYM_T_DM_SEASON, MANURE_C_FRAC, INM3_BD, INM3_DEPTH_CM),
  unit = c("1/yr", "1/yr", "-", "-", "-", "-",
           "-", "-", "-", "g C/g DM", "-",
           "t DM/ha/yr", "g C/g DM", "g/cm3", "cm"),
  meaning = c("SOC decay rate at Madeya = k_ref x r_clim", "Stable-SOC decay rate at Ultuna (ICBM old pool)",
              sprintf("Climate scalar, RothC fT(%.1f C) / fT(%.1f C)", cs$T_site, cs$T_ref),
              "Humification of root + rhizodeposit C", "Humification of above-ground residues (stover)",
              "Humification of farmyard manure C",
              "Maize harvest index", "Root:shoot ratio", "Rhizodeposits as share of root C",
              "C content of plant dry matter", "Share of stover left in field (scenarios)",
              "FYM rate: 4 t DM/ha in each of 2 seasons", "C content of smallholder FYM",
              "Bulk density, 0-15 cm", "Depth of SOC layer"),
  source = c("Derived", "Andren & Katterer 1997", "Coleman & Jenkinson 1996; NASA POWER 2005-2015",
             "Katterer et al. 2011", "Andren & Katterer 1997", "Katterer et al. 2011",
             "Bolinder et al. 2007", "Bolinder et al. 2007", "Bolinder et al. 2007", "Bolinder et al. 2007",
             "Assumption: removed for fodder, typical on farms",
             "Brief (4 t/ha) read as the INM3 design, Sommer et al. 2018",
             "Assumption (literature range 0.20-0.35)", "Sommer et al. 2018", "Sommer et al. 2018"),
  task3 = c("calibrated", "-", "fixed", "fixed", "fixed", "calibrated",
            rep("fixed", 9))
)
save_tab(par_tab, "T3_onepool_parameters")
pv <- setNames(par_tab$value, par_tab$parameter)

# ---------------------------------------------------------------------------
# Step 2. Carbon inputs for each scenario (t C/ha/yr)
# ---------------------------------------------------------------------------
scen <- data.table(
  scenario = c("a", "b", "c"),
  label    = c("a: 90 N + 60 P, no manure", "b: manure 4 t/ha, no fertilizer", "c: manure 4 t/ha + 90 N + 60 P"),
  manure   = c(FALSE, TRUE, TRUE),
  N        = c(90, 0, 90)
)
# Scenario b: Sidada manure plots without N still had 60 kg P (stated assumption).
scen[, yield := mapply(sidada_yield, manure = manure, N = N, MoreArgs = list(obs = obs))]
scen[, I_crop := sapply(yield, function(g) crop_c_parts(g, pv)$root)]
scen[, I_man  := ifelse(manure, pv[["fym_t_dm_yr"]] * pv[["c_fym"]], 0)]
scen[, I_hum  := mapply(humified_input, grain = yield, manure = manure, MoreArgs = list(pv = pv))]

# ---------------------------------------------------------------------------
# Step 3. Starting SOC: INM3 continuous-maize mean in 2005
# ---------------------------------------------------------------------------
soc0_gkg <- ok[dataset == "INM3" & rotation == "maize; maize" & year == 2005, mean(value)]
soc0     <- to_stock(soc0_gkg, pv)
k        <- pv[["k"]]
scen[, `:=`(C_eq = I_hum / k, C_eq_gkg = to_gkg(I_hum / k, pv))]
print(scen[, .(scenario, yield = round(yield, 2), I_crop = round(I_crop, 2), I_man, I_hum = round(I_hum, 3),
               C_eq_gkg = round(C_eq_gkg, 1))])

# ---------------------------------------------------------------------------
# Step 4. Run SoilR's one-pool model for each scenario
# ---------------------------------------------------------------------------
t_grid <- seq(0, SIM_YEARS, by = 0.1)
res <- rbindlist(lapply(seq_len(nrow(scen)), function(i) {
  m <- OnepModel(t = t_grid, k = k, C0 = soc0, In = scen$I_hum[i])
  data.table(scenario = scen$scenario[i], label = scen$label[i], t = t_grid, SOC = getC(m)[, 1])
}))
res[, `:=`(year = 2005 + t, SOC_gkg = to_gkg(SOC, pv))]

yearly <- res[abs(t - round(t)) < 1e-9]
save_tab(yearly[, .(scenario, label, year, SOC_t_ha = round(SOC, 3), SOC_gkg = round(SOC_gkg, 3))],
         "T4_onepool_scenarios")

# ---------------------------------------------------------------------------
# Step 5. Checks
# ---------------------------------------------------------------------------
an <- res[, .(err = max(abs(SOC - onepool(soc0, scen[.BY, on = "scenario"]$I_hum, k, t)))), by = scenario]
s10 <- yearly[t == SIM_YEARS, setNames(SOC, scenario)]
checks <- data.table(
  check = c("SoilR matches analytic solution", "year-10 SOC order c > b > a", "SOC moves towards C_eq"),
  pass  = c(all(an$err < 1e-6), s10[["c"]] > s10[["b"]] && s10[["b"]] > s10[["a"]],
            all(sign(s10 - soc0) == sign(scen$C_eq - soc0))))
print(checks)
if (!all(checks$pass)) warning("A Task 2 check failed; see the table above.")

# ---------------------------------------------------------------------------
# Step 6. Figure: model with INM3 continuous-maize plot means (not fitted)
# ---------------------------------------------------------------------------
ref <- ok[dataset == "INM3" & rotation == "maize; maize" & P_kg_ha_season == 60 &
          ((om_t_dm_ha_season == 0 & N_kg_ha_season == 90) |
           (om_t_dm_ha_season == 4 & N_kg_ha_season %in% c(0, 90)))]
ref[, scenario := fcase(om_t_dm_ha_season == 0, "a", N_kg_ha_season == 0, "b", default = "c")]
ref <- ref[, .(SOC_gkg = mean(value)), by = .(scenario, year)]

cols <- c(a = "#7F7F7F", b = "#0072B2", c = "#D55E00")     # Okabe-Ito, colour-blind safe
p <- ggplot(res, aes(year, SOC_gkg, colour = scenario)) +
  geom_line(linewidth = 0.9) +
  geom_point(data = ref, shape = 1, size = 2, stroke = 0.8) +
  geom_text(data = yearly[t == SIM_YEARS], aes(label = label), hjust = 0, nudge_x = 0.25, size = 3) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_x_continuous(breaks = seq(2005, 2015, 2), limits = c(2005, 2019.6)) +
  labs(x = NULL, y = "SOC, 0-15 cm (g/kg)",
       title = "One-pool model, literature parameters: SOC falls without manure and rises with it",
       subtitle = "Lines: model at Madeya, Siaya. Circles: INM3 continuous-maize plot means (7-8 plots; b observed with 60 P)") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 10),
        plot.subtitle = element_text(size = 8, colour = "grey30"))
save_fig(p, "F2_onepool_scenarios", w = 7.2, h = 3.8)

message(sprintf("Task 2 (one-pool): k = %.4f/yr; SOC0 %.1f g/kg (%.1f t C/ha); year-10 SOC a/b/c = %s g/kg",
                k, soc0_gkg, soc0, paste(round(to_gkg(s10[c("a", "b", "c")], pv), 1), collapse = " / ")))
