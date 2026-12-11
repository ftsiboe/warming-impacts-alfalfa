#-----------------------------------------------
# Preliminaries                              ####
# 010_WarmingImpactsAlfalfa_cattle_exposure.R
#
# Where U.S. cattle sit relative to the warming-induced alfalfa yield losses
# (manuscript Section 4.4 and Figure 6). Reproduces the analysis first done by
# Walker Davis outside the pipeline (Alfalfa_fig_abcd.png, Dec 2026) so that the
# numbers flow through 301_article_objects.R instead of being typed into the prose.
#
# For the preferred cell (hay_alfalfa x preferred window x 1991_2020 baseline):
#   Figure 6 (hybrid design chosen Dec 2026):
#   (a) national yield change weighted by alfalfa acres (the 007 national row, = Figure 4)
#       versus weighted by county cattle inventory, both with 95% bootstrap bands
#   (b) share of U.S. cattle vs share of alfalfa acres in counties losing >= 5%
#   (c) bivariate county map at +1 C: yield-change class x cattle-density tercile
#   Also computed for the text / Table S1: cattle shares by loss bin, the largest herds,
#   and cattle-weighted yield change by quartile of alfalfa produced per head.
#
# Point estimates use the full-sample boot "0000" (Estimate_0000), exactly like
# 301. The cattle-weighted national mean also gets a bootstrap sd and 95% band
# from the per-boot county impacts cached by 009 (imp_by_cell slice), when present.
#
# Cattle weights: data/spatial_representation.rds$inventory (county cattle incl.
# calves, 1,000 head, mean of NASS survey/census 2002-2022), held fixed across
# scenarios. Counties enter when they have a finite yield impact and positive
# cattle inventory.
#
# Inputs : output/summary/summary_impact_yield.rds   (008)
#          output/optimal_knots.rds, output/exhibits/figure_data/regression_coefficients.csv
#                                                    (preferred-window selection, as in 301)
#          output/checkpoints/imp_by_cell/<cell>.rds  (009 cache; optional, bootstrap band)
#          data/spatial_representation.rds
# Outputs: output/summary/summary_cattle_exposure.rds  (read by 301 -> objs$cattle_exposure)
#          output/exhibits/cattle_exposure.png         (Figure 6)
#          output/exhibits/figure_data/cattle_exposure_*.csv
#
# Run from the repository ROOT, after 008/009 and 100 (100 writes
# regression_coefficients.csv, used to pick the preferred window).
#-----------------------------------------------
rm(list = ls(all = TRUE)); gc()
library(ggplot2); library(data.table); library(terra); library(cowplot)
study_environment <- readRDS("data/study_environment.rds")
invisible(lapply(list.files("scripts/helpers", pattern = "[.]R$", full.names = TRUE), source))
source(file.path("scripts", "300_article_helpers.R"))   # SCENARIOS, PREFERRED_*, WINDOW_*

#-----------------------------------------------
# Preferred cell (same selection as 301 / 100) ####
ok_all <- as.data.table(readRDS(file.path(OUTPUT, "optimal_knots.rds")))
valid_periods <- unique(ok_all[crop == PREFERRED_CROP, target_periods])
r2tab <- utils::read.csv(file.path(FIGDATA, "regression_coefficients.csv"), stringsAsFactors = FALSE)
r2tab <- r2tab[r2tab$name == "r.squared", c("period", "Estimate")]
PREFERRED_PERIOD <- select_preferred_period(r2tab$period, r2tab$Estimate,
                                            valid_periods, WINDOW_PERIODS)
message("010: preferred cell = ", PREFERRED_CROP, " / ", PREFERRED_PERIOD, " / ", PREFERRED_BASE)

# Yield-change bins used in panels (a) and (b). "Loss of at least 5%" = impact <= -5.
BIN_LEVELS <- c("Gain", "Loss of 0 to 2.5%", "Loss of 2.5 to 5%",
                "Loss of 5 to 10%", "Loss of more than 10%")
BIN_COLS   <- c("#86AF9E", "#EBD8D1", "#DDACA0", "#CB7262", "#B83E27")
yield_bin <- function(x) {
  factor(ifelse(x > 0, BIN_LEVELS[1],
         ifelse(x > -2.5, BIN_LEVELS[2],
         ifelse(x > -5, BIN_LEVELS[3],
         ifelse(x > -10, BIN_LEVELS[4], BIN_LEVELS[5])))), levels = BIN_LEVELS)
}
scen_lab <- function(s) paste0("+", formatC(s, format = "f", digits = 1), " °C")

#-----------------------------------------------
# Inputs                                     ####
iy <- as.data.table(readRDS(file.path(SUMMARY, "summary_impact_yield.rds")))
iy <- iy[crop == PREFERRED_CROP & period == PREFERRED_PERIOD & climate_base == PREFERRED_BASE]
iy[, warming_scenario := as.numeric(warming_scenario)]
iy[is.na(region), region := ""]

# acreage-weighted national row from 007 (the Figure 4 numbers)
nat_acre <- iy[county_code == 0 & state_code == 0 & region == "" & is.finite(Estimate_0000),
               .(scenario = warming_scenario, acre_w = Estimate_0000,
                 acre_w_sd = Estimate_sd)]
nat_acre <- unique(nat_acre, by = "scenario")

sp <- as.data.table(readRDS("data/spatial_representation.rds"))
sp[, fip := stringr::str_pad(as.character(fip), 5, pad = "0")]
setnames(sp, "inventory", "cattle")
sp[!is.finite(production), production := 0]
cattle_total <- sum(sp$cattle, na.rm = TRUE)

cty <- iy[county_code != 0 & is.finite(Estimate_0000),
          .(fip = stringr::str_pad(as.character(fip), 5, pad = "0"),
            state_code, scenario = warming_scenario, impact = Estimate_0000)]
cty <- merge(cty, sp[, .(fip, cattle, production, area)], by = "fip")
cty <- cty[is.finite(cattle) & cattle > 0]

coverage <- list(
  n_counties   = uniqueN(cty$fip),
  cattle_share = round(100 * cty[scenario == 1.0, sum(cattle)] / cattle_total, 1))
message("010: ", coverage$n_counties, " counties; ", coverage$cattle_share,
        "% of U.S. cattle in spatial_representation covered")

# state shares of U.S. cattle and alfalfa acres over the same county sample
# (introduction: e.g. Texas vs South Dakota)
state_shares <- cty[scenario == 1.0, .(cattle = sum(cattle), acres = sum(area, na.rm = TRUE)),
                    by = state_code]
state_shares[, `:=`(cattle_share = 100 * cattle / sum(cattle), acre_share = 100 * acres / sum(acres))]

#-----------------------------------------------
# (c) acreage- vs cattle-weighted national   ####
weighted <- cty[, .(cattle_w = stats::weighted.mean(impact, cattle)), by = scenario]
weighted <- merge(nat_acre, weighted, by = "scenario")

# bootstrap spread of the cattle-weighted mean (per-boot county impacts from 009)
slice_file <- file.path(OUTPUT, "checkpoints", "imp_by_cell",
                        paste0(gsub("[^A-Za-z0-9_.-]", "-",
                                    paste(PREFERRED_CROP, PREFERRED_PERIOD, PREFERRED_BASE, sep = "__")),
                               ".rds"))
if (file.exists(slice_file)) {
  ib <- as.data.table(readRDS(slice_file))
  ib <- ib[county_code != 0 & !boot %in% "0000"]
  ib[, fip := stringr::str_pad(as.character(fip), 5, pad = "0")]
  cc_cols <- paste0("cc", stringr::str_pad(round(SCENARIOS * 10), 2, pad = "0"))
  ib <- melt(ib[, c("boot", "fip", cc_cols), with = FALSE], id.vars = c("boot", "fip"),
             variable.name = "cc", value.name = "impact")
  ib[, scenario := as.numeric(sub("cc", "", cc)) / 10]
  ib <- ib[is.finite(impact)]

  # Per-draw ACREAGE weights, built exactly as 007 does for its national row: the draw's
  # resampled years (with repetition) restricted to the baseline climate years, then the
  # mean harvested area by county over the replicated county-year rows.
  boot_list  <- readRDS(file.path(OUTPUT, "boot_list.rds"))
  base_yrs   <- as.integer(strsplit(PREFERRED_BASE, "_")[[1]])
  prod_base  <- as.data.table(readRDS("data/nass_hay_production.rds"))[
    commodity_name %in% PREFERRED_CROP & commodity_year >= base_yrs[1] & commodity_year <= base_yrs[2],
    .(fip = paste0(stringr::str_pad(state_code, 2, pad = "0"), stringr::str_pad(county_code, 3, pad = "0")),
      commodity_year, area)]
  acre_boot <- rbindlist(lapply(setdiff(names(boot_list), "0000"), function(bt) {
    cnt <- as.data.table(table(commodity_year = boot_list[[bt]]))
    cnt[, commodity_year := as.integer(as.character(commodity_year))]
    d <- merge(prod_base, cnt, by = "commodity_year")[is.finite(area)]
    d[, .(acre = sum(area * N) / sum(N)), by = fip][, boot := bt]
  }))

  bw_c <- merge(ib, sp[cattle > 0, .(fip, cattle)], by = "fip")[
    , .(cw = stats::weighted.mean(impact, cattle)), by = .(boot, scenario)]
  bw_a <- merge(ib, acre_boot[acre > 0], by = c("boot", "fip"))[
    , .(aw = stats::weighted.mean(impact, acre)), by = .(boot, scenario)]
  bw <- merge(bw_c, bw_a, by = c("boot", "scenario"))
  bw[, `:=`(gap = cw - aw, ratio_b = cw / aw)]
  fwrite(bw, file.path(FIGDATA, "cattle_exposure_boot_draws.csv"))
  bw <- bw[, .(cattle_w_sd     = stats::sd(cw),
               cattle_w_lo     = stats::quantile(cw, 0.025),
               cattle_w_hi     = stats::quantile(cw, 0.975),
               gap_lo          = stats::quantile(gap, 0.025),   # cattle- minus acreage-weighted,
               gap_hi          = stats::quantile(gap, 0.975),   # computed within each draw
               share_gap_neg   = mean(gap < 0),
               share_ratio_gt2 = mean(ratio_b > 2),
               n_boot          = .N), by = scenario]
  weighted <- merge(weighted, bw, by = "scenario", all.x = TRUE)
  rm(ib, bw, bw_c, bw_a, acre_boot, prod_base); gc()
} else {
  message("010: no per-boot slice at ", slice_file, " - skipping the bootstrap band")
}
weighted[, ratio := cattle_w / acre_w]
setorder(weighted, scenario)

# Robustness: estimation-sample counties only. 005 assigns every county with climate data
# to a cluster, so 007 also simulates impacts for counties with too few yield records to
# enter the regression. Rebuild the same preferred-window panel 005/007 use to flag the
# counties that actually inform the estimates, and report the cattle-weighted mean over them.
pan <- build_hay_weather_panel(crop = PREFERRED_CROP, target_periods = PREFERRED_PERIOD,
                               prism_weather_directory = "data/prism_weather")
est_fips <- unique(stringr::str_pad(as.character(pan$county_fips), 5, pad = "0"))
rm(pan); gc()
cty[, in_est := fip %in% est_fips]
est_only <- cty[in_est == TRUE, .(cattle_w_est = stats::weighted.mean(impact, cattle)), by = scenario]
weighted <- merge(weighted, est_only, by = "scenario", all.x = TRUE)
setorder(weighted, scenario)
coverage$n_counties_est    <- uniqueN(cty[in_est == TRUE, fip])
coverage$n_counties_nonest <- uniqueN(cty[in_est == FALSE, fip])
coverage$cattle_share_nonest <- round(100 * cty[scenario == 1.0 & in_est == FALSE, sum(cattle)] /
                                        cty[scenario == 1.0, sum(cattle)], 1)

#-----------------------------------------------
# (b) cattle share by yield-change bin        ####
cty[, bin := yield_bin(impact)]
bins <- cty[, .(cattle = sum(cattle)), by = .(scenario, bin)]
bins[, share := 100 * cattle / sum(cattle), by = scenario]
bins <- merge(CJ(scenario = SCENARIOS, bin = factor(BIN_LEVELS, levels = BIN_LEVELS)),
              bins, by = c("scenario", "bin"), all.x = TRUE)
bins[is.na(share), `:=`(share = 0, cattle = 0)]

thresholds <- cty[, .(share_gain   = 100 * sum(cattle[impact > 0])   / sum(cattle),
                      share_loss5  = 100 * sum(cattle[impact <= -5])  / sum(cattle),
                      share_loss10 = 100 * sum(cattle[impact < -10])  / sum(cattle)),
                  by = scenario]
setorder(thresholds, scenario)

# Same threshold for alfalfa ACRES (Figure 6b): acreage weight = mean NASS harvested area
# over the baseline climate years, exactly as 007 builds the national acreage-weighted row
# (full-sample boot "0000"). Over all counties with an impact, not only those with cattle.
base_years <- as.integer(strsplit(PREFERRED_BASE, "_")[[1]])
acre <- as.data.table(readRDS("data/nass_hay_production.rds"))
acre <- acre[commodity_name %in% PREFERRED_CROP &
               commodity_year >= base_years[1] & commodity_year <= base_years[2],
             .(acre = mean(area, na.rm = TRUE)), by = .(state_code, county_code)]
acre[, fip := paste0(stringr::str_pad(state_code, 2, pad = "0"), stringr::str_pad(county_code, 3, pad = "0"))]
acre <- acre[is.finite(acre) & acre > 0, .(fip, acre)]
cty_all <- iy[county_code != 0 & is.finite(Estimate_0000),
              .(fip = stringr::str_pad(as.character(fip), 5, pad = "0"),
                scenario = warming_scenario, impact = Estimate_0000)]
cty_all <- merge(cty_all, acre, by = "fip")
acre_thr <- cty_all[, .(acre_share_loss5 = 100 * sum(acre[impact <= -5]) / sum(acre),
                        acre_w_check     = stats::weighted.mean(impact, acre)), by = scenario]
thresholds <- merge(thresholds, acre_thr, by = "scenario")
setorder(thresholds, scenario)
.dev <- max(abs(merge(thresholds, weighted[, .(scenario, acre_w)], by = "scenario")[, acre_w_check - acre_w]))
if (.dev > 0.01) warning("010: acreage weights reproduce the 007 national row only to ", round(.dev, 3),
                         " points; check the baseline-year acreage definition.")

# largest herds under +1 C
TOP_N <- 25L
top <- cty[scenario == 1.0][order(-cattle)][seq_len(TOP_N)]
top_counties <- list(n = TOP_N, n_loss5 = sum(top$impact <= -5),
                     fips = top$fip, impact = round(top$impact, 2))

#-----------------------------------------------
# (d) quartiles of alfalfa produced per head  ####
# production (1,000 tons) / cattle (1,000 head) = tons per head; equal-count
# quartiles over the counties in the +1 C sample, held fixed across scenarios.
ph <- cty[scenario == 1.0, .(fip, cattle, per_head = production / cattle)]
ph[, quartile := cut(per_head, breaks = stats::quantile(per_head, probs = 0:4 / 4),
                     include.lowest = TRUE, labels = c("Lowest", "Low", "High", "Highest"))]
quartiles <- ph[, .(per_head_min = min(per_head), per_head_max = max(per_head),
                    n_counties = .N, cattle_share = 100 * sum(cattle) / sum(ph$cattle)),
                by = quartile][order(quartile)]
qimp <- merge(cty[, .(fip, scenario, impact, cattle)], ph[, .(fip, quartile)], by = "fip")
quartile_impact <- qimp[, .(cattle_w = stats::weighted.mean(impact, cattle)),
                        by = .(quartile, scenario)][order(quartile, scenario)]

#-----------------------------------------------
# County polygons + cattle density (Figure 6c) ####
USMUR    <- rast(file.path(study_environment$gssurgo_archive, "MURASTER_30m.tif"))
States   <- vect(file.path(study_environment$usaPolygons_archive, "USA_States.shp"))
States   <- crop(project(States, crs(USMUR)), ext(USMUR))
Counties <- vect(file.path(study_environment$usaPolygons_archive, "USA_Counties.shp"))
Counties <- crop(project(Counties, crs(USMUR)), ext(USMUR)); rm(USMUR); gc()
Counties$fip <- paste0(stringr::str_pad(as.numeric(as.character(Counties$STATEFP)), 2, pad = "0"),
                       stringr::str_pad(as.numeric(as.character(Counties$COUNTYFP)), 3, pad = "0"))
Counties$sqmi <- terra::expanse(Counties, unit = "km") / 2.589988
cnt_area <- as.data.table(as.data.frame(Counties)[, c("fip", "sqmi")])[, .(sqmi = sum(sqmi)), by = fip]

# Bivariate classes at +1 C: yield-change class (gain / 0-5% loss / >= 5% loss, the text's
# thresholds) x tercile of cattle per square mile. Density is used for DISPLAY only: a
# choropleth's visual weight follows land area, so county totals would let large, thinly
# stocked western counties dominate. All national averages stay weighted by head counts.
bv <- merge(cty[scenario == 1.0, .(fip, impact, cattle)], cnt_area, by = "fip")
if (nrow(bv) < nrow(cty[scenario == 1.0]))
  warning("010: ", nrow(cty[scenario == 1.0]) - nrow(bv), " counties have no polygon (FIPS changes?)")
bv[, dens := cattle * 1000 / sqmi]
bv[, xc := fifelse(impact > 0, 1L, fifelse(impact > -5, 2L, 3L))]
dens_breaks <- stats::quantile(bv$dens, c(1/3, 2/3))
bv[, yc := as.integer(cut(dens, c(-Inf, dens_breaks, Inf)))]
bv[, cell := paste0(yc, xc)]
map_cells <- bv[, .(n_counties = .N, cattle = sum(cattle)), by = .(yc, xc)]
map_cells[, cattle_share := 100 * cattle / sum(cattle)]
setorder(map_cells, yc, xc)

#-----------------------------------------------
# Save summary (-> 301)                      ####
summary_cattle_exposure <- list(
  cell = list(crop = PREFERRED_CROP, period = PREFERRED_PERIOD, climate_base = PREFERRED_BASE),
  coverage = coverage, state_shares = as.data.frame(state_shares),
  weighted = as.data.frame(weighted),
  bins = as.data.frame(bins), thresholds = as.data.frame(thresholds),
  top_counties = top_counties, quartiles = as.data.frame(quartiles),
  quartile_impact = as.data.frame(quartile_impact),
  map_cells = as.data.frame(map_cells), dens_breaks = unname(dens_breaks))
saveRDS(summary_cattle_exposure, file.path(SUMMARY, "summary_cattle_exposure.rds"))
fwrite(weighted,        file.path(FIGDATA, "cattle_exposure_weighted.csv"))
fwrite(bins,            file.path(FIGDATA, "cattle_exposure_bins.csv"))
fwrite(thresholds,      file.path(FIGDATA, "cattle_exposure_thresholds.csv"))
fwrite(quartiles,       file.path(FIGDATA, "cattle_exposure_quartiles.csv"))
fwrite(quartile_impact, file.path(FIGDATA, "cattle_exposure_quartile_impact.csv"))
fwrite(map_cells,       file.path(FIGDATA, "cattle_exposure_map_cells.csv"))
fwrite(bv,              file.path(FIGDATA, "cattle_exposure_map_counties.csv"))

#-----------------------------------------------
# Figure 6                                   ####
# (a) national yield change weighted by alfalfa acres vs by cattle, with 95% bootstrap bands
# (b) share of U.S. cattle vs share of alfalfa acres in counties losing >= 5%
# (c) bivariate county map at +1 C: yield-change class x cattle-density tercile; legend cells
#     carry the share of U.S. cattle
GREEN <- "#00583D"; RED <- "#B83E27"; INK <- "#222222"; GREY <- "#444444"; NA_COL <- "#EEEEEE"
BIV_PAL <- c("11" = "#B0E2CA", "12" = "#E1D5CD", "13" = "#FFC5B2",      # low density
             "21" = "#5AA484", "22" = "#A59287", "23" = "#DB6A50",      # mid
             "31" = "#0E593F", "32" = "#584B43", "33" = "#7F2414")      # high
scen_lab <- function(s) paste0("+", formatC(s, format = "f", digits = 1))
# Built on theme_classic (not ers_theme): ers_theme's explicit grid elements draw dark rules
# through the line charts and cannot be switched off with panel.grid alone.
myTheme <- theme_classic(base_size = 8.5, base_family = "sans") +
  theme(plot.title   = element_text(size = 9.5, face = "bold", hjust = 0, margin = margin(b = 4)),
        plot.title.position = "plot",
        axis.title   = element_text(size = 8, colour = GREY),
        axis.text    = element_text(size = 7.5, colour = GREY),
        axis.line    = element_line(colour = GREY, linewidth = 0.3),
        axis.ticks   = element_line(colour = GREY, linewidth = 0.3),
        legend.position = "none",
        plot.margin  = margin(4, 8, 4, 4))

# --- (a)
wa <- copy(weighted)
wa[, `:=`(acre_lo = acre_w - 1.96 * acre_w_sd, acre_hi = acre_w + 1.96 * acre_w_sd)]
has_cband <- all(c("cattle_w_lo", "cattle_w_hi") %in% names(wa))
lab_a <- wa[scenario %in% c(1.0, 3.0)]
pa <- ggplot(wa, aes(x = scenario)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = acre_lo, ymax = acre_hi), fill = GREEN, alpha = 0.12) +
  { if (has_cband) geom_ribbon(aes(ymin = cattle_w_lo, ymax = cattle_w_hi), fill = RED, alpha = 0.12) } +
  geom_line(aes(y = acre_w), colour = GREEN, linewidth = 0.8) +
  geom_point(aes(y = acre_w), colour = GREEN, size = 1.6) +
  geom_line(aes(y = cattle_w), colour = RED, linewidth = 0.8) +
  geom_point(aes(y = cattle_w), colour = RED, size = 1.6) +
  geom_text(data = lab_a, aes(y = acre_w, label = formatC(acre_w, format = "f", digits = 1)),
            colour = GREEN, size = 2.7, fontface = "bold", hjust = 0, nudge_x = 0.08, nudge_y = 0.7) +
  geom_text(data = lab_a, aes(y = cattle_w, label = formatC(cattle_w, format = "f", digits = 1)),
            colour = RED, size = 2.7, fontface = "bold", hjust = 1, nudge_x = -0.08, nudge_y = -0.7) +
  annotate("text", x = 1.75, y = 1.2, label = "Weighted by alfalfa acres", colour = GREEN,
           size = 2.7, hjust = 0, vjust = 0) +
  annotate("text", x = 0.45, y = -13, label = "Weighted by\ncattle inventory", colour = RED,
           size = 2.7, hjust = 0, vjust = 1, lineheight = 0.9) +
  scale_x_continuous(breaks = SCENARIOS, labels = scen_lab(SCENARIOS), expand = expansion(add = c(0.25, 0.3))) +
  scale_y_continuous(expand = expansion(add = c(0.5, 1.5))) +
  labs(title = "(a) National yield change", x = "Uniform warming (°C)",
       y = "National alfalfa yield change (%)") +
  myTheme

# --- (b)
tb <- melt(thresholds[, .(scenario, cattle = share_loss5, acres = acre_share_loss5)],
           id.vars = "scenario")
lab_b <- tb[scenario %in% c(1.0, 3.0)]
pb <- ggplot(tb, aes(x = scenario, y = value, colour = variable)) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.6) +
  geom_text(data = lab_b[variable == "cattle"], aes(label = paste0(round(value), "%")), size = 2.7,
            fontface = "bold", hjust = 1, nudge_x = -0.1, nudge_y = 4) +
  geom_text(data = lab_b[variable == "acres"], aes(label = paste0(round(value), "%")), size = 2.7,
            fontface = "bold", hjust = 0, nudge_x = 0.08, nudge_y = -6) +
  annotate("text", x = 1.45, y = 75, label = "of U.S. cattle", colour = RED, size = 2.7, hjust = 1) +
  annotate("text", x = 2.0, y = 6, label = "of alfalfa acres", colour = GREEN, size = 2.7, hjust = 0) +
  scale_colour_manual(values = c(cattle = RED, acres = GREEN)) +
  scale_x_continuous(breaks = SCENARIOS, labels = scen_lab(SCENARIOS), expand = expansion(add = c(0.2, 0.4))) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(add = c(0, 2))) +
  labs(title = "(b) Exposure to losses of 5% or more", x = "Uniform warming (°C)",
       y = "Share in counties losing ≥5% (%)") +
  myTheme

# --- (c) map + legend
cnt_sf <- merge(sf::st_as_sf(Counties), as.data.frame(bv[, .(fip, cell)]), by = "fip", all.x = TRUE)
us_outline <- sf::st_union(sf::st_as_sf(States))
pmap <- ggplot() +
  geom_sf(data = cnt_sf, aes(fill = cell), colour = NA) +
  geom_sf(data = sf::st_as_sf(States), fill = NA, colour = "white", linewidth = 0.25) +
  geom_sf(data = us_outline, fill = NA, colour = INK, linewidth = 0.35) +
  scale_fill_manual(values = BIV_PAL, na.value = NA_COL, guide = "none") +
  coord_sf(datum = NA) + theme_void()

lg <- copy(map_cells)[, cell := paste0(yc, xc)]
lg[, txt_col := fifelse(yc == 3 | (yc == 2 & xc != 2), "white", INK)]
col_tot <- map_cells[, .(share = sum(cattle_share)), by = xc][order(xc)]
dens_lab <- c(sprintf("<%.0f", dens_breaks[1]), sprintf("%.0f–%.0f", dens_breaks[1], dens_breaks[2]),
              sprintf(">%.0f", dens_breaks[2]))
pleg <- ggplot(lg, aes(x = xc, y = yc)) +
  geom_tile(aes(fill = cell), colour = "white", linewidth = 0.5) +
  geom_text(aes(label = round(cattle_share), colour = txt_col), size = 2.5) +
  geom_text(data = col_tot, aes(x = xc, y = -0.45, label = round(share)), inherit.aes = FALSE,
            size = 2.7, fontface = "bold", colour = c(GREEN, "#584B43", RED)) +
  annotate("text", x = 0.35, y = -0.45, label = "All", size = 2.5, colour = GREY, hjust = 1) +
  scale_fill_manual(values = BIV_PAL, guide = "none") + scale_colour_identity() +
  scale_x_continuous(breaks = 1:3, labels = c("Gain", "0–5%\nloss", "≥5%\nloss"),
                     expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:3, labels = dens_lab, expand = c(0, 0)) +
  coord_equal(clip = "off", ylim = c(0.5, 3.5)) +
  labs(x = NULL, y = "Cattle per sq. mile", title = "Numbers in cells:\n% of U.S. cattle") +
  theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(), axis.text = element_text(colour = GREY, size = 6.3),
        plot.title = element_text(size = 6.3, colour = GREY, hjust = 0),
        plot.background = element_rect(fill = NA, colour = NA),
        panel.background = element_rect(fill = NA, colour = NA),
        plot.margin = margin(2, 2, 24, 2))

# Legend in its own column left of the map (never overlaid), so it cannot cover the coast.
title_c <- cowplot::ggdraw() +
  cowplot::draw_label("(c) Where the cattle are, +1 °C", x = 0.01, y = 0.5, hjust = 0,
                      size = 9.5, fontface = "bold")
pc_body <- cowplot::plot_grid(pleg, pmap, ncol = 2, rel_widths = c(0.25, 0.75))
pc <- cowplot::plot_grid(title_c, pc_body, ncol = 1, rel_heights = c(0.07, 1))

fig <- cowplot::plot_grid(cowplot::plot_grid(pa, pb, ncol = 2, align = "h"), pc,
                          ncol = 1, rel_heights = c(1, 1.05))
save_exhibit(file.path(EXHIBITS, "cattle_exposure.png"), fig, width = 6.5, height = 6.4, dpi = 300, bg = "white")
message("010: wrote ", file.path(EXHIBITS, "cattle_exposure.png"))
#-----------------------------------------------
