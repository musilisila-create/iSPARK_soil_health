# 07_investment.R -- Task 4: is manure worth it for a smallholder maize farmer in Siaya?
#
# Partial budget per hectare per year: extra grain revenue from the amendment
# trial minus the cost of manure, hauling and spreading labour, and harvesting
# the extra grain.
#
# Yield gain : Sidada long-term trial (LT-ISFM), 2005-2021, QC "ok" records.
#              Gain = manure plots minus the SAME plots without manure
#              (same mineral fertiliser), so the manure effect is not mixed up
#              with the fertiliser effect.
#                b-type : manure + 60 P  vs  60 P only          (no N)
#                c-type : manure + 90 N + 60 P  vs  90 N + 60 P (the brief's c vs a)
#              90 N is interpolated between the trial's 0 and 120 N.
#              Caveat: the trial has no manure-only plot without P, so scenario b
#              as written (no mineral fertiliser at all) cannot be tested directly.
# Cross-check: AfSIS Sidindi on-farm trial, long rains 2010 (one season).
# Costs      : see T8_investment_inputs.csv (each with a source or marked assumption).
#
# Inputs : data/processed/obs_harmonised.csv
# Outputs: outputs/tables/T8_investment_inputs.csv, T9_investment_gain.csv,
#          T10_investment_results.csv, T10b_investment_breakeven.csv
#          outputs/figures/F5_investment.png

source("R/00_setup.R")
set.seed(20261210)
obs <- fread(file.path(P$processed, "obs_harmonised.csv"))

# ---------------------------------------------------------------------------
# Step 1. Yield gain from the amendment trial (t DM grain/ha/yr)
# ---------------------------------------------------------------------------
sid <- obs[dataset == "LT-ISFM" & qc_flag == "ok" & variable == "yield_t_ha_dm"]

# annual yield per year = long-rains mean + short-rains mean; keep years with both seasons
annual <- function(om, N, omc, P = 60) {
  x <- sid[om_type == om & om_t_c_ha_yr == omc & N_kg_ha_season == N & P_kg_ha_season == P,
           .(y = mean(value), n = .N), by = .(year, season)]
  x <- x[, .(y = sum(y), ns = .N, n = sum(n)), by = year][ns == 2]
  x[, .(year, y, n)]
}
MAN_T_DM_SEASON <- sid[om_type == "manure" & om_t_c_ha_yr == 1.2, unique(om_t_dm_ha_season)]
stopifnot(length(MAN_T_DM_SEASON) == 1)
MAN_T_DM_YR <- 2 * MAN_T_DM_SEASON   # two cropping seasons per year, as in the trial

gain_at <- function(N) {              # manure effect at a given N rate in the trial
  m <- annual("manure", N, 1.2); c0 <- annual("none", N, 0)
  merge(m, c0, by = "year", suffixes = c("_m", "_c"))[, .(year, gain = y_m - y_c, y_m, y_c)]
}
g0 <- gain_at(0); g120 <- gain_at(120)
g90 <- merge(g0, g120, by = "year", suffixes = c("_0", "_120"))
g90 <- g90[, .(year, gain = gain_0 + (gain_120 - gain_0) * 90 / 120,
               y_m = y_m_0 + (y_m_120 - y_m_0) * 90 / 120,
               y_c = y_c_0 + (y_c_120 - y_c_0) * 90 / 120)]

summ_gain <- function(g, label, N) {
  b <- replicate(2000, mean(sample(g$gain, replace = TRUE)))   # bootstrap over years
  data.table(comparison = label, N_kg_ha_season = N, years = nrow(g),
             yield_with_manure = mean(g$y_m), yield_without = mean(g$y_c),
             gain_t_dm_yr = mean(g$gain), gain_p05 = unname(quantile(b, 0.05)),
             gain_p95 = unname(quantile(b, 0.95)), pct_gain = 100 * mean(g$gain) / mean(g$y_c),
             years_gain_positive = sum(g$gain > 0))
}
G <- rbind(summ_gain(g0,  "b-type: manure + 60 P vs 60 P only", 0),
           summ_gain(g90, "c-type: manure + 90 N + 60 P vs 90 N + 60 P", 90))

# AfSIS Sidindi on-farm cross-check (one season): manure + 100 N + 30 P vs 100 N + 30 P
af <- obs[dataset == "AfSIS-Sidindi" & variable == "yield_t_ha"]
afm <- af[om_type == "manure" & N_kg_ha_season == 100 & P_kg_ha_season == 30, value]
afc <- af[om_type == "none"   & N_kg_ha_season == 100 & P_kg_ha_season == 30, value]
af_gain <- mean(afm) - mean(afc)
af_ci <- unname(t.test(afm, afc)$conf.int)
AF <- data.table(comparison = "AfSIS on-farm, long rains 2010: manure + 100 N + 30 P vs 100 N + 30 P",
                 n_manure = length(afm), n_control = length(afc),
                 gain_t_per_season = af_gain, ci95_lo = af_ci[1], ci95_hi = af_ci[2],
                 p_value = t.test(afm, afc)$p.value)

# Gain through time (is the early gain kept?) -- c-type, first vs second half of the record
G_time <- g90[, .(period = ifelse(year <= median(year), "first half", "second half"), gain)][
  , .(years = .N, gain_t_dm_yr = mean(gain)), by = period]

# ---------------------------------------------------------------------------
# Step 2. Cost and price inputs (KES; 1 USD ~ 129 KES in 2026)
# ---------------------------------------------------------------------------
I <- data.table(
  parameter = c("maize_price_kes_per_bag90", "grain_moisture_frac", "harvest_cost_kes_per_bag90",
                "manure_t_dm_per_ha_yr", "manure_price_kes_per_t", "manure_transport_kes_per_t",
                "labour_person_days_per_t", "wage_kes_per_day", "realisation_of_trial_gain"),
  central = c(3500, 0.125, 250, MAN_T_DM_YR, 1000, 1000, 2, 400, 1),
  low     = c(2000, NA,   150, NA,            0,    500,  1, 300, 0.25),
  high    = c(4000, NA,   400, NA,            2000, 2000, 4, 600, 1),
  source  = c(
    "Farm-gate Sh3,000-3,500/bag in 2024-25, NCPB Sh4,000 in Jan 2026, ~USD16 (Sh2,000) after the 2026 glut (Nation, Star, Millingmea, 2026)",
    "Trial yields are dry matter; grain sold at 12.5% moisture (standard)",
    "Assumption: labour for harvesting, shelling, bagging the extra grain",
    "Sidada manure level used for the yield gain: 2.4 t DM/ha/season x 2 seasons (INM3 design is 8 t DM/yr; see note)",
    "Dry cattle manure Sh500/t (2022) to Sh1,000/t (2022) at ADC Endebess (Standard, The Star 2022); low = own manure, high = bought-in",
    "Assumption, checked against a Sh7,000 lorry load covering ~4 acres (Standard 2021). Ox-cart for short hauls is cheaper",
    "Assumption: loading, hauling, spreading, ploughing in. Cross-check: USD 26/ha/season for collection and application (Exp Agric 46:23, Table 1)",
    "Agricultural minimum wage for a farm artisan Sh406/day, Nov 2024 (WageIndicator); own labour valued at the wage",
    "Assumption: trial plots are better managed than farms. Break-even share is reported in T10b"))
I[, `:=`(low = ifelse(is.na(low), central, low), high = ifelse(is.na(high), central, high))]
save_tab(I, "T8_investment_inputs")
pv <- function(name, which = "central") I[parameter == name, get(which)]

# partial budget for a given yield gain and an input set (named numeric vector)
budget <- function(gain_dm, x) {
  grain_t   <- gain_dm / (1 - x[["grain_moisture_frac"]])      # t grain at sale moisture
  bags      <- grain_t * 1000 / 90
  revenue   <- bags * x[["maize_price_kes_per_bag90"]]
  harvest   <- bags * x[["harvest_cost_kes_per_bag90"]]
  man_cost  <- x[["manure_t_dm_per_ha_yr"]] * (x[["manure_price_kes_per_t"]] + x[["manure_transport_kes_per_t"]])
  lab_cost  <- x[["manure_t_dm_per_ha_yr"]] * x[["labour_person_days_per_t"]] * x[["wage_kes_per_day"]]
  cost      <- man_cost + lab_cost + harvest
  c(revenue = revenue, manure = man_cost, labour = lab_cost, harvest = harvest, cost = cost,
    net = revenue - cost, bcr = revenue / cost)
}
xs <- function(which = "central") setNames(I[[which]], I$parameter)

# ---------------------------------------------------------------------------
# Step 3. Results for four cases
# ---------------------------------------------------------------------------
cases <- list(
  "Trial gain (100%)"             = list(r = 1,    x = xs("central")),
  "Half the trial gain (50%)"     = list(r = 0.5,  x = xs("central")),
  "Quarter of the gain, bad prices (25%)" = list(r = 0.25, x = {
    z <- xs("central"); z[["maize_price_kes_per_bag90"]] <- 2000
    z[["manure_price_kes_per_t"]] <- 2000; z[["manure_transport_kes_per_t"]] <- 2000
    z[["labour_person_days_per_t"]] <- 4; z[["wage_kes_per_day"]] <- 600; z }))
R <- rbindlist(lapply(seq_len(nrow(G)), function(i) {
  rbindlist(lapply(names(cases), function(cn) {
    cs <- cases[[cn]]; g <- G$gain_t_dm_yr[i] * cs$r
    out <- budget(g, cs$x)
    lo <- budget(G$gain_p05[i] * cs$r, cs$x)[["net"]]; hi <- budget(G$gain_p95[i] * cs$r, cs$x)[["net"]]
    cbind(data.table(comparison = G$comparison[i], case = cn, gain_t_dm_yr = g),
          as.data.table(as.list(out)), data.table(net_p05 = lo, net_p95 = hi))
  }))
}))
# AfSIS: per-season gain used as the annual gain would be ~2x; report the single-season net only
af_net_season <- {
  x <- xs("central"); x[["manure_t_dm_per_ha_yr"]] <- x[["manure_t_dm_per_ha_yr"]] / 2   # one season of manure
  budget(af_gain, x)[["net"]]
}
save_tab(G, "T9_investment_gain")
save_tab(AF, "T9b_investment_afsis_check")
save_tab(G_time, "T9c_investment_gain_by_period")
save_tab(R, "T10_investment_results")

# ---------------------------------------------------------------------------
# Step 4. Break-evens and one-at-a-time sensitivity (central inputs)
#   share of the trial gain a farmer must realise for benefits = costs
# ---------------------------------------------------------------------------
breakeven_share <- function(gain_full, x) {
  f <- function(r) budget(gain_full * r, x)[["net"]]
  if (f(1) < 0) return(NA_real_)
  uniroot(f, c(0, 1))$root
}
sens <- rbindlist(lapply(seq_len(nrow(G)), function(i) {
  g <- G$gain_t_dm_yr[i]
  base <- breakeven_share(g, xs("central"))
  rows <- rbindlist(lapply(setdiff(I$parameter, c("grain_moisture_frac", "manure_t_dm_per_ha_yr", "realisation_of_trial_gain")),
    function(p) {
      xl <- xs("central"); xl[[p]] <- pv(p, "low")
      xh <- xs("central"); xh[[p]] <- pv(p, "high")
      data.table(comparison = G$comparison[i], parameter = p,
                 low_value = pv(p, "low"), high_value = pv(p, "high"),
                 breakeven_share_at_low = breakeven_share(g, xl),
                 breakeven_share_at_high = breakeven_share(g, xh))
    }))
  rows[, breakeven_share_central := base]
  rows
}))
# other break-evens (central inputs, trial gain)
other <- rbindlist(lapply(seq_len(nrow(G)), function(i) {
  g <- G$gain_t_dm_yr[i]; x <- xs("central")
  be_price <- uniroot(function(p) { xx <- x; xx[["maize_price_kes_per_bag90"]] <- p; budget(g, xx)[["net"]] },
                      c(100, 20000))$root
  be_man <- uniroot(function(m) { xx <- x; xx[["manure_price_kes_per_t"]] <- m; budget(g, xx)[["net"]] },
                    c(0, 1e5))$root
  data.table(comparison = G$comparison[i],
             breakeven_gain_t_dm_yr = uniroot(function(gg) budget(gg, x)[["net"]], c(0, 5))$root,
             breakeven_maize_price_kes_bag = be_price,
             breakeven_manure_price_kes_t = be_man)
}))
save_tab(merge(sens, other, by = "comparison"), "T10b_investment_breakeven")

# ---------------------------------------------------------------------------
# Step 5. Figure
# ---------------------------------------------------------------------------
R[, case := factor(case, levels = names(cases))]
R[, comp := ifelse(grepl("^b-type", comparison), "b-type: manure + P, no N", "c-type: manure + 90 N + P")]
p5 <- ggplot(R, aes(case, net / 1000, fill = comp)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_errorbar(aes(ymin = net_p05 / 1000, ymax = net_p95 / 1000),
                position = position_dodge(0.75), width = 0.2, linewidth = 0.4) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = c("b-type: manure + P, no N" = "#0072B2", "c-type: manure + 90 N + P" = "#D55E00"), name = NULL) +
  scale_x_discrete(labels = function(x) sub(" \\(", "\n(", x)) +
  labs(x = NULL, y = "Net benefit of manure (thousand KES/ha/yr)",
       title = "Manure pays at half the trial gain; a quarter of it with bad prices does not",
       subtitle = "Sidada trial 2005-2021; bars = mean gain, whiskers = 5-95% over years; inputs in T8") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        legend.position = "top", plot.title = element_text(size = 9.5),
        plot.subtitle = element_text(size = 7.5, colour = "grey30"))
save_fig(p5, "F5_investment", w = 7, h = 3.8)

# ---------------------------------------------------------------------------
# Checks and printout
# ---------------------------------------------------------------------------
stopifnot(all(abs(R$net - (R$revenue - R$cost)) < 1e-6), all(R$bcr > 0))
chk <- budget(G$gain_t_dm_yr[1], xs("central"))                 # hand check of one row
stopifnot(abs(chk[["manure"]] - MAN_T_DM_YR * 2000) < 1e-6)

options(width = 140)
cat("\nManure rate in the yield trial:", MAN_T_DM_YR, "t DM/ha/yr\n")
print(G[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)])
print(G_time[, gain_t_dm_yr := round(gain_t_dm_yr, 2)])
print(AF[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
cat("AfSIS single-season net at central prices (KES/ha):", round(af_net_season), "\n")
print(R[, c("comparison", "case", "gain_t_dm_yr", "revenue", "manure", "labour", "harvest", "cost", "net", "bcr", "net_p05", "net_p95")][
  , lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)])
print(other[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)])
print(sens[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
