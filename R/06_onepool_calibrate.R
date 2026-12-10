# 06_onepool_calibrate.R -- Task 3: calibrate and test the one-pool SOC model
# on the INM3 trial at Madeya, then re-run scenarios a-c with calibrated values.
#
# Data       : INM3 continuous-maize plots, 60 kg P, N levels in CAL_N, with and
#              without FYM 4 t DM/ha/season; QC "ok" records only.
# Calibrated : k (SOC decay rate) and h_man (share of manure C humified);
#              all other parameters fixed at T3_onepool_parameters.csv.
# Calibration: 2005 sets the start, fit to 2007 and 2009 plot means.
# Test       : 2011, 2013, 2015. Headline metrics exclude 2013, a suspected
#              sampling/lab artefact (QC issue 27: C and N fell together in 93% of
#              plots across all treatments, C:N unchanged, values compressed,
#              rebound in 2015). Metrics with 2013 are reported alongside.
# Uncertainty: plot bootstrap (plots resampled within treatment, model refitted).
#
# Needs  : R/05_soc_onepool.R run first (writes T3_onepool_parameters.csv).
# Outputs: outputs/tables/T5_onepool_calibration.csv, T5b_onepool_bootstrap.csv,
#          T6_onepool_fit_metrics.csv, T7_onepool_scenarios_calibrated.csv,
#          T7b_onepool_sensitivity.csv
#          outputs/figures/F3_onepool_calibration.png, F3b_onepool_bootstrap.png,
#          F4_onepool_scenarios_calibrated.png

source("R/00_setup.R")
source("R/fn_onepool.R")

par_file <- file.path(P$tab, "T3_onepool_parameters.csv")
if (!file.exists(par_file)) stop("Run R/05_soc_onepool.R first (it writes T3_onepool_parameters.csv).")
pt <- fread(par_file); pv <- setNames(pt$value, pt$parameter)
obs <- fread(file.path(P$processed, "obs_harmonised.csv"))
ok  <- obs[qc_flag == "ok"]

CAL_N       <- c(90)          # N levels used; c(0, 30, 60, 90) uses all continuous-maize plots
STOVER_CAL  <- 0.5            # half the INM3 plots kept stover (R+), half removed it (R-)
CAL_YEARS   <- c(2007, 2009)
TEST_YEARS  <- c(2011, 2013, 2015)
ARTEFACT_YR <- 2013
N_BOOT      <- 500
LOWER <- c(k = 0.005, h_man = 0); UPPER <- c(k = 0.3, h_man = 0.8)
set.seed(20261210)

# ---------------------------------------------------------------------------
# 1. Calibration data and treatment inputs
# ---------------------------------------------------------------------------
plots <- ok[dataset == "INM3" & rotation == "maize; maize" & P_kg_ha_season == 60 &
            N_kg_ha_season %in% CAL_N,
            .(plot_id, manure = om_t_dm_ha_season > 0, N = N_kg_ha_season, year, soc = value)]
trt <- unique(plots[, .(manure, N)])
trt[, yield := mapply(sidada_yield, manure = manure, N = N, MoreArgs = list(obs = obs))]
trt[, H_crop := sapply(yield, humified_input, manure = FALSE, pv = pv, stover_ret = STOVER_CAL)]  # crop part
trt[, I_man  := ifelse(manure, pv[["fym_t_dm_yr"]] * pv[["c_fym"]], 0)]

plot_means <- function(d) d[, .(soc = mean(soc), se = sd(soc) / sqrt(.N), n = .N), by = .(manure, N, year)]
obs_m <- merge(plot_means(plots), trt, by = c("manure", "N"))

# ---------------------------------------------------------------------------
# 2. Model for the calibration data, objective and fit
# ---------------------------------------------------------------------------
# Each treatment starts at its own 2005 mean; analytic one-pool solution
# (identical to SoilR::OnepModel, checked in 05_soc_onepool.R).
sim_means <- function(theta, m) {
  C0 <- to_stock(m[year == 2005][m, on = c("manure", "N"), soc], pv)
  to_gkg(onepool(C0, m$H_crop + theta[2] * m$I_man, theta[1], m$year - 2005), pv)
}
sse <- function(theta, m) { cal <- m$year %in% CAL_YEARS; sum((sim_means(theta, m)[cal] - m$soc[cal])^2) }
fit <- function(m) setNames(optim(c(pv[["k"]], pv[["h_man"]]), sse, m = m, method = "L-BFGS-B",
                                  lower = LOWER, upper = UPPER)$par, c("k", "h_man"))

theta_lit <- c(k = pv[["k"]], h_man = pv[["h_man"]])
theta_hat <- fit(obs_m)

# ---------------------------------------------------------------------------
# 3. Plot bootstrap
# ---------------------------------------------------------------------------
boot <- rbindlist(lapply(seq_len(N_BOOT), function(b) {
  ids <- plots[, .(plot_id = sample(unique(plot_id), replace = TRUE)), by = .(manure, N)]
  d   <- merge(ids, plots, by = c("manure", "N", "plot_id"), allow.cartesian = TRUE)
  m   <- merge(plot_means(d), trt, by = c("manure", "N"))
  as.list(fit(m))
}))
boot[, b := .I]
save_tab(boot[, .(b, k = round(k, 5), h_man = round(h_man, 4))], "T5b_onepool_bootstrap")

q3 <- function(x) quantile(x, c(0.05, 0.5, 0.95), names = FALSE)
calib <- data.table(
  parameter  = c("k", "h_man"),
  unit       = c("1/yr", "-"),
  literature = theta_lit,
  calibrated = theta_hat,
  boot_p05   = c(q3(boot$k)[1], q3(boot$h_man)[1]),
  boot_p50   = c(q3(boot$k)[2], q3(boot$h_man)[2]),
  boot_p95   = c(q3(boot$k)[3], q3(boot$h_man)[3]),
  n_boot_at_lower_bound = c(sum(boot$k <= LOWER[1] + 1e-9), sum(boot$h_man <= LOWER[2] + 1e-9)),
  n_boot     = N_BOOT,
  cor_k_hman = round(cor(boot$k, boot$h_man), 2),
  cal_N_levels = paste(CAL_N, collapse = "/"),
  n_plots    = plots[, uniqueN(plot_id)]
)
save_tab(calib[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 4) else x)], "T5_onepool_calibration")

# ---------------------------------------------------------------------------
# 4. Fit metrics, literature vs calibrated
# ---------------------------------------------------------------------------
periods <- list("calibration 2007-2009"   = CAL_YEARS,
                "test 2011-2015, excl. 2013 (headline)" = setdiff(TEST_YEARS, ARTEFACT_YR),
                "test 2011-2015, all"     = TEST_YEARS)
metrics_for <- function(theta, label) {
  s <- copy(obs_m)[, sim := sim_means(theta, obs_m)]
  s[, group := ifelse(manure, "Manure", "No manure")]
  rbindlist(lapply(names(periods), function(pn) {
    d <- s[year %in% periods[[pn]]]
    rbind(d[, fit_metrics(soc, sim), by = group], d[, fit_metrics(soc, sim)][, group := "Both"], use.names = TRUE)[
      , `:=`(parameters = label, period = pn)]
  }))
}
slopes_for <- function(theta, label) {
  s <- copy(obs_m)[, sim := sim_means(theta, obs_m)]
  s[, group := ifelse(manure, "Manure", "No manure")]
  s[, .(obs_slope_g_kg_yr = coef(lm(soc ~ year))[2], sim_slope_g_kg_yr = coef(lm(sim ~ year))[2],
        obs_2015 = mean(soc[year == 2015]), sim_2015 = mean(sim[year == 2015])), by = group][, parameters := label]
}
met <- rbind(metrics_for(theta_lit, "literature"), metrics_for(theta_hat, "calibrated"))
setcolorder(met, c("parameters", "period", "group"))
save_tab(met[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], "T6_onepool_fit_metrics")
slp <- rbind(slopes_for(theta_lit, "literature"), slopes_for(theta_hat, "calibrated"))
print(met[parameters == "calibrated"]); print(slp)

# ---------------------------------------------------------------------------
# 5. Scenarios a-c with calibrated parameters (Task 2 inputs: stover removed),
#    5-95% band over the bootstrap parameter sets
# ---------------------------------------------------------------------------
scen <- data.table(scenario = c("a", "b", "c"),
                   label = c("a: 90 N + 60 P, no manure", "b: manure 4 t/ha, no fertilizer",
                             "c: manure 4 t/ha + 90 N + 60 P"),
                   manure = c(FALSE, TRUE, TRUE), N = c(90, 0, 90))
scen[, yield := mapply(sidada_yield, manure = manure, N = N, MoreArgs = list(obs = obs))]
soc0 <- to_stock(ok[dataset == "INM3" & rotation == "maize; maize" & year == 2005, mean(value)], pv)
yrs  <- 0:SIM_YEARS

run_scen <- function(k, h_man, crop_mult = 1, fym_mult = 1, h_crop = pv[["h_crop"]])
  rbindlist(lapply(seq_len(nrow(scen)), function(i) {
    I <- humified_input(scen$yield[i], scen$manure[i], pv, h_man = h_man, crop_mult = crop_mult,
                        fym_mult = fym_mult, h_crop = h_crop)
    data.table(scenario = scen$scenario[i], t = yrs, SOC = onepool(soc0, I, k, yrs))
  }))
sc <- run_scen(theta_hat[["k"]], theta_hat[["h_man"]])
bd <- rbindlist(lapply(seq_len(N_BOOT), function(b) run_scen(boot$k[b], boot$h_man[b])))
bd <- bd[, .(p05 = quantile(SOC, 0.05), p95 = quantile(SOC, 0.95)), by = .(scenario, t)]
sc <- merge(merge(sc, bd, by = c("scenario", "t")), scen[, .(scenario, label)], by = "scenario")
sc[, `:=`(year = 2005 + t, SOC_gkg = to_gkg(SOC, pv), p05_gkg = to_gkg(p05, pv), p95_gkg = to_gkg(p95, pv))]
save_tab(sc[, .(scenario, label, year, SOC_t_ha = round(SOC, 3), p05_t_ha = round(p05, 3), p95_t_ha = round(p95, 3),
                SOC_gkg = round(SOC_gkg, 3), p05_gkg = round(p05_gkg, 3), p95_gkg = round(p95_gkg, 3))],
         "T7_onepool_scenarios_calibrated")

# ---------------------------------------------------------------------------
# 6. One-at-a-time sensitivity (+/-20%) around the calibrated values,
#    ranked by mean |change| in year-10 SOC across scenarios
# ---------------------------------------------------------------------------
base10 <- sc[t == SIM_YEARS, .(scenario, SOC10 = SOC)]
sens_run <- function(p, f) {
  k <- theta_hat[["k"]]; h <- theta_hat[["h_man"]]; cm <- 1; fm <- 1; hc <- pv[["h_crop"]]
  switch(p, k = { k <- k * f }, h_man = { h <- h * f }, crop_input = { cm <- f },
         c_fym = { fm <- f }, h_crop = { hc <- hc * f })
  run_scen(k, h, cm, fm, hc)[t == SIM_YEARS, .(scenario, SOC10 = SOC, parameter = p, factor = f)]
}
sens <- rbindlist(lapply(c(0.8, 1.2), function(f)
  rbindlist(lapply(c("k", "h_man", "h_crop", "crop_input", "c_fym"), sens_run, f = f))))
sens <- merge(sens, base10, by = "scenario", suffixes = c("", "_base"))
sens[, dSOC10_t_ha := SOC10 - SOC10_base]
sw <- dcast(sens, parameter + factor ~ scenario, value.var = "dSOC10_t_ha")
sw <- merge(sw, sens[, .(mean_abs_dSOC10 = mean(abs(dSOC10_t_ha))), by = parameter], by = "parameter")
setorder(sw, -mean_abs_dSOC10, factor)
save_tab(sw[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], "T7b_onepool_sensitivity")
print(sw)

# ---------------------------------------------------------------------------
# 7. Figures (Okabe-Ito colours; no manure grey, manure orange)
# ---------------------------------------------------------------------------
cols  <- c("No manure" = "#7F7F7F", "Manure" = "#D55E00")
grid  <- CJ(manure = c(FALSE, TRUE), year = seq(2005, 2015, 0.25))
grid  <- merge(grid, trt[N == max(CAL_N)], by = "manure")
grid[, soc := obs_m[N == max(CAL_N)][grid, on = c("manure", "N", "year"), soc]]
curve <- function(theta) { g <- copy(grid); g[, soc := obs_m[year == 2005][g, on = c("manure", "N"), soc]]
  g[, sim := to_gkg(onepool(to_stock(soc, pv), H_crop + theta[2] * I_man, theta[1], year - 2005), pv)] }
lines <- rbind(curve(theta_hat)[, run := "calibrated"], curve(theta_lit)[, run := "literature"])
band  <- rbindlist(lapply(seq_len(N_BOOT), function(b) curve(c(boot$k[b], boot$h_man[b]))))
band  <- band[, .(lo = quantile(sim, 0.05), hi = quantile(sim, 0.95)), by = .(manure, year)]
pts   <- obs_m[N == max(CAL_N)]
for (d in list(lines, band, pts)) d[, group := ifelse(manure, "Manure", "No manure")]
pts[, kind := ifelse(year == ARTEFACT_YR, "2013 (suspected artefact)", "observed")]
hm <- met[parameters == "calibrated" & period == names(periods)[2] & group == "Both"]

p3 <- ggplot() +
  annotate("rect", xmin = 2004.7, xmax = 2009.6, ymin = -Inf, ymax = Inf, fill = "grey93") +
  annotate("text", x = 2004.8, y = Inf, vjust = 1.6, label = "calibration", hjust = 0, size = 2.8, colour = "grey30") +
  annotate("text", x = 2010.0, y = Inf, vjust = 1.6, label = "test", hjust = 0, size = 2.8, colour = "grey30") +
  geom_ribbon(data = band, aes(year, ymin = lo, ymax = hi, fill = group), alpha = 0.2) +
  geom_line(data = lines[run == "literature"], aes(year, sim, colour = group), linetype = "dashed", linewidth = 0.5) +
  geom_line(data = lines[run == "calibrated"], aes(year, sim, colour = group), linewidth = 0.9) +
  geom_linerange(data = pts, aes(year, ymin = soc - se, ymax = soc + se, colour = group)) +
  geom_point(data = pts, aes(year, soc, colour = group, shape = kind), fill = "white", size = 2, stroke = 0.9) +
  scale_shape_manual(values = c("observed" = 21, "2013 (suspected artefact)" = 24), name = NULL) +
  scale_colour_manual(values = cols, name = NULL) + scale_fill_manual(values = cols, guide = "none") +
  scale_x_continuous(breaks = seq(2005, 2015, 2)) +
  labs(x = NULL, y = "SOC, 0-15 cm (g/kg)",
       title = sprintf("Calibrated model fits manure plots; overstates loss without manure after 2009 (test RMSE %.2f g/kg)", hm$RMSE),
       subtitle = sprintf("INM3 plot means +/- SE (%s N + 60 P, 7-8 plots). Solid: calibrated; dashed: literature; band: 5-95%% of %d bootstrap fits",
                          paste(CAL_N, collapse = "/"), N_BOOT)) +
  theme_bw(base_size = 9) +
  theme(legend.position = c(0.01, 0.02), legend.justification = c(0, 0), legend.background = element_blank(),
        legend.box = "horizontal", panel.grid.minor = element_blank(),
        plot.title = element_text(size = 9), plot.subtitle = element_text(size = 7.5, colour = "grey30"))
save_fig(p3, "F3_onepool_calibration", w = 7.2, h = 3.9)

p3b <- ggplot(boot, aes(k, h_man)) +
  geom_point(size = 0.8, alpha = 0.35, colour = "#0072B2") +
  annotate("point", x = theta_hat[["k"]], y = theta_hat[["h_man"]], shape = 4, size = 3, stroke = 1.2) +
  labs(x = "k, SOC decay rate (1/yr)", y = expression(h[man]~"(share of manure C humified)"),
       title = "k is tightly constrained; h_man is not",
       subtitle = sprintf("%d plot-bootstrap fits; x = fit to all plots", N_BOOT)) +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 9),
        plot.subtitle = element_text(size = 7.5, colour = "grey30"))
save_fig(p3b, "F3b_onepool_bootstrap", w = 3.6, h = 3.2)

scol <- c(a = "#7F7F7F", b = "#0072B2", c = "#D55E00")
p4 <- ggplot(sc, aes(year, SOC_gkg, colour = scenario, fill = scenario)) +
  geom_ribbon(aes(ymin = p05_gkg, ymax = p95_gkg), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.9) +
  geom_text(data = sc[t == SIM_YEARS], aes(label = label), hjust = 0, nudge_x = 0.25, size = 3) +
  scale_colour_manual(values = scol, guide = "none") + scale_fill_manual(values = scol, guide = "none") +
  scale_x_continuous(breaks = seq(2005, 2015, 2), limits = c(2005, 2019.6)) +
  labs(x = NULL, y = "SOC, 0-15 cm (g/kg)",
       title = "Calibrated scenarios: SOC falls in all three; manure slows the loss",
       subtitle = sprintf("Madeya, stover removed. Band: 5-95%% of %d bootstrap parameter sets", N_BOOT)) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 10),
        plot.subtitle = element_text(size = 8, colour = "grey30"))
save_fig(p4, "F4_onepool_scenarios_calibrated", w = 7.2, h = 3.8)

message(sprintf("Task 3 (one-pool): k %.3f -> %.3f [%.3f-%.3f]; h_man %.2f -> %.2f [%.2f-%.2f]; headline test RMSE %.2f g/kg, EF %.2f",
                theta_lit[1], theta_hat[1], calib$boot_p05[1], calib$boot_p95[1],
                theta_lit[2], theta_hat[2], calib$boot_p05[2], calib$boot_p95[2], hm$RMSE, hm$EF))
