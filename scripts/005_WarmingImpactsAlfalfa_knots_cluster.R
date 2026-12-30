#-----------------------------------------------
# Preliminaries                              ####
# County CLIMATE/PRODUCTION partition for the two-stage knot estimator.
#
# Stage 0 (this script): group counties into a small number of agro-climatic
# clusters from features available for (nearly) every county - the weather
# climatology in `data/prism_weather` and the production cross-section underlying
# spatial_Rep.png (`data/spatial_representation.rds`). NO yield time series and NO
# estimated response enters the features (that would be circular and would break
# out-of-sample coverage).
#
# Downstream (Stage 1, below): pool each cluster's counties and estimate one
# (Tmax, DD1, DD2, DD3) per cluster by constrained NLS, with Tmin fixed; attach to
# member counties.
#
# Output: output/knot_clusters.rds - county_fips -> cluster + features, plus the
#         standardized centers and scaling (to assign any county later).
#-----------------------------------------------
rm(list = ls(all = TRUE)); gc()
library(magrittr); library(tidyverse); library(data.table); library(stringr)
study_environment <- readRDS("data/study_environment.rds")
invisible(lapply(list.files("scripts/helpers", pattern = "[.]R$", full.names = TRUE), source))
# rAgroClimate has the estimator, estimate_piecewise_degree_days()
if(grepl("windows", tolower(Sys.info()[["sysname"]]))){
  devtools::load_all("C:/Users/ftsib/Dropbox (Personal)/GitHub/packages/rAgroClimate", quiet = TRUE)
}else{
  devtools::load_all(file.path(dirname(getwd()),"rAgroClimate"), quiet = TRUE)
}
set.seed(08032024)

#-----------------------------------------------
# Configuration                              ####
crop_code   <- 107L        # prism_weather commodity_code: 107 = alfalfa (332 = other hay)
clim_period <- 0L          # weather window for the climatology: 0 = full agronomic
                           # season (broadest thermal signal). Alternatives: 105:110.
dd_step     <- 5L          # thin the dday curve to every dd_step degrees, so the
                           # (collinear) thermal block does not swamp production
K_grid      <- 4:20        # candidate cluster counts to screen
K_final     <- NA_integer_ # set to a chosen K to lock the partition; NA = auto-pick
min_cluster <- 25L         # identification floor: min counties per cluster
n_start     <- 50L         # k-means restarts
eps         <- 1e-6        # log offset for skewed production features
use_production <- TRUE     # include area/production/cattle descriptors as features
heat_thresh <- 29L         # hot-end diagnostic only (share of clusters with counties that
                           # reach this temperature); does not affect clusters or knots

heat_col <- paste0("dday", stringr::str_pad(heat_thresh, 2, pad = "0"))

#-----------------------------------------------
# Weather climatology from prism_weather     ####
# prism_weather is one row per county_fips x period x commodity_year (already
# area-weighted in 002). Filter to crop + window per file (keeps memory down),
# then average the dday curve over years and keep interannual SDs.
read_one <- function(f){
  d <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(d)) return(NULL)
  data.table::setDT(d)
  if ("commodity_code" %in% names(d)) d <- d[commodity_code %in% crop_code]
  d[period %in% clim_period]
}

weatherlist <- list.files("data/prism_weather", full.names = TRUE)
weatherlist <- weatherlist[grepl(paste0(2002:2022,collapse = "|"),weatherlist)]
weather <- data.table::rbindlist(
  lapply(weatherlist, read_one), fill = TRUE)
if (nrow(weather) == 0) stop("No prism_weather rows after filtering to crop/period.")
stopifnot("precipitation" %in% names(weather), "county_fips" %in% names(weather))
weather[, county_fips := stringr::str_pad(as.character(county_fips), 5, pad = "0")]


# degree-day curve, thinned to every dd_step degrees
all_dd  <- grep("^dday[0-9]+$", names(weather), value = TRUE)
if (length(all_dd) == 0) stop("No dday columns found in prism_weather.")
dd_thr  <- as.integer(gsub("dday", "", all_dd))
dd_cols <- all_dd[dd_thr %in% seq(0, max(dd_thr, na.rm = TRUE), by = dd_step)]
base_dd <- if ("dday00" %in% all_dd) "dday00" else all_dd[which.min(dd_thr)]
keep_dd <- union(dd_cols, if (heat_col %in% all_dd) heat_col else character(0))

clim_mean <- weather[, lapply(.SD, mean, na.rm = TRUE),
                     by = county_fips, .SDcols = c(keep_dd, "precipitation")]
clim_sd <- weather[, .(dday_sd   = stats::sd(get(base_dd), na.rm = TRUE),
                       precip_sd = stats::sd(precipitation, na.rm = TRUE),
                       n_year    = .N), by = county_fips]
clim <- merge(clim_mean, clim_sd, by = "county_fips")
clim[, aridity := precipitation / (get(base_dd) + 1)]   # precip relative to heat

#-----------------------------------------------
# Production descriptors (spatial_Rep data)  ####
sp <- as.data.frame(readRDS("data/spatial_representation.rds"))
sp$county_fips <- stringr::str_pad(as.character(sp$fip), 5, pad = "0")
# log-transform skewed scale variables; yield deliberately excluded (circularity)
sp$l_area   <- log(sp$area       + eps)
sp$l_prod   <- log(sp$production + eps)
sp$l_cattle <- log(sp$inventory  + eps)
prod <- data.table::as.data.table(sp)[, .(county_fips, area, production, inventory,
                                          l_area, l_prod, l_cattle)]

#-----------------------------------------------
# Assemble the feature matrix                ####
feat <- merge(clim, prod, by = "county_fips", all.x = TRUE)

climate_features <- c(dd_cols, "precipitation", "aridity", "dday_sd", "precip_sd")
prod_features    <- c("l_area", "l_prod", "l_cattle")
feature_cols     <- if (isTRUE(use_production)) c(climate_features, prod_features) else climate_features

# clustered counties must have the climate block (available ~everywhere); missing
# production descriptors are median-imputed so the county is still placed, with a
# flag recording that its production side was imputed.
feat[, has_production := stats::complete.cases(feat[, ..prod_features])]
for (v in prod_features) {
  m <- stats::median(feat[[v]], na.rm = TRUE)
  feat[[v]] <- ifelse(is.finite(feat[[v]]), feat[[v]], m)
}
feat <- feat[stats::complete.cases(feat[, ..climate_features])]

# drop any near-constant feature (e.g. a dday tail that is 0 everywhere) so scale() is safe
X0  <- as.matrix(feat[, ..feature_cols])
sds <- apply(X0, 2, stats::sd, na.rm = TRUE)
const <- names(sds)[!is.finite(sds) | sds < 1e-8]
if (length(const)) {
  message("Dropping near-constant feature(s): ", paste(const, collapse = ", "))
  feature_cols <- setdiff(feature_cols, const)
}

sc <- scale(as.matrix(feat[, ..feature_cols]))
Xs <- sc[, , drop = FALSE]
scale_center <- attr(sc, "scaled:center")
scale_scale  <- attr(sc, "scaled:scale")
message("Feature table: ", nrow(feat), " counties x ", length(feature_cols), " features (",
        sum(feat$has_production), " with observed production).")

#-----------------------------------------------
# K-selection diagnostics                    ####
# Per K: total within-cluster SS, smallest cluster size, clusters below the floor,
# and the share of clusters containing a county that reaches the upper-knot heat
# region (so Tmax is identifiable downstream). Silhouette when `cluster` is present.
has_heat <- if (heat_col %in% names(feat)) feat[[heat_col]] > 0 else rep(NA, nrow(feat))

diag <- data.table::rbindlist(lapply(K_grid, function(k){
  km <- stats::kmeans(Xs, centers = k, nstart = n_start, iter.max = 100)
  sizes   <- as.integer(table(km$cluster))
  heat_ok <- if (all(is.na(has_heat))) NA_real_ else
    mean(tapply(has_heat, km$cluster, any), na.rm = TRUE)
  sil <- NA_real_
  if (requireNamespace("cluster", quietly = TRUE) && nrow(Xs) <= 6000) {
    ss  <- cluster::silhouette(km$cluster, stats::dist(Xs))
    sil <- mean(ss[, "sil_width"])
  }
  data.table::data.table(K = k, tot_withinss = km$tot.withinss,
                         min_size = min(sizes), n_below_floor = sum(sizes < min_cluster),
                         frac_clusters_reach_heat = heat_ok, avg_silhouette = sil)
}), fill = TRUE)
print(diag)

#-----------------------------------------------
# Final partition                            ####
# Auto rule (override by setting K_final): among Ks whose every cluster clears the
# floor, take the best silhouette (or the largest K if silhouette unavailable).
if (is.na(K_final)) {
  ok <- diag[n_below_floor == 0]
  if (nrow(ok) == 0) ok <- diag
  K_final <- if (all(is.na(ok$avg_silhouette))) ok[which.max(K)]$K else ok[which.max(avg_silhouette)]$K
}
message("Chosen K = ", K_final)

km <- stats::kmeans(Xs, centers = K_final, nstart = n_start, iter.max = 100)
feat[, cluster := km$cluster]

#-----------------------------------------------
# Save partition + reusable scaling/centers  ####
out <- list(
  clusters     = as.data.frame(feat[, c("county_fips", "cluster", "has_production",
                                         feature_cols), with = FALSE]),
  centers      = km$centers,             # standardized space
  scale_center = scale_center,
  scale_scale  = scale_scale,
  feature_cols = feature_cols,
  K            = K_final,
  config       = list(crop_code = crop_code, clim_period = clim_period, dd_step = dd_step,
                      min_cluster = min_cluster, heat_thresh = heat_thresh),
  diagnostics  = as.data.frame(diag))
saveRDS(out, "output/knot_clusters.rds")

# cluster profile (means on the ORIGINAL scale) for a quick sanity read
profile <- feat[, c(list(n = .N), lapply(.SD, mean, na.rm = TRUE)),
                by = cluster, .SDcols = feature_cols][order(cluster)]
message("Wrote output/knot_clusters.rds: ", nrow(feat), " counties in ", K_final, " clusters.")
print(profile)

#-----------------------------------------------
# Per-cluster knot + coefficient estimation  ####
# Same constrained NLS as the national model (004), one model per cluster, main season length.
knots <- readRDS("output/optimal_knots.rds")
knots <- knots[knots$crop %in% "hay_alfalfa" & knots$main,]
data  <- build_hay_weather_panel(crop = "hay_alfalfa", target_periods = knots$target_periods,
                                 prism_weather_directory = "data/prism_weather")
data  <- dplyr::inner_join(as.data.frame(data),as.data.frame(feat)[c("county_fips","cluster")],by="county_fips")

fit <- estimate_piecewise_degree_days(data, outcome="lny", unit="fip", time="commodity_year", by="cluster",
                                      controls = ~ ppt + ppt2 + factor(state_code):Trend + factor(state_code):Trend2,
                                      lower_threshold=10, upper_threshold_range=c(13,40), se="none")$estimates
cluster_knots <- data.frame(cluster=as.integer(fit$group),Tmin=fit$lower,Tmax=fit$upper,DD1=fit$b_low,DD2=fit$b_mid,DD3=fit$b_high,
                            R=fit$r2,rss=fit$rss,n=fit$n)
cluster_knots$n_county <- as.numeric(tapply(data$county_fips,data$cluster,function(x) length(unique(x)))[as.character(cluster_knots$cluster)])

#-----------------------------------------------
# Descriptive cluster labels                 ####
# k-means numbers clusters arbitrarily, so derive names from each cluster's mean
# heat + moisture so they travel with the cluster id (verify against the map).
prof_lab <- feat[, .(heat = mean(get(base_dd), na.rm = TRUE),
                     aridity = mean(aridity, na.rm = TRUE)), by = cluster][order(cluster)]
lab <- stats::setNames(paste0("Cluster ", prof_lab$cluster), as.character(prof_lab$cluster))
if (K_final == 4L) {
  cool <- prof_lab$cluster[order(prof_lab$heat)][1]                    # coolest
  arid <- prof_lab[cluster != cool][order(aridity)][1]$cluster         # most arid of the rest
  hot2 <- prof_lab[!cluster %in% c(cool, arid)][order(-heat)]$cluster  # 2 hottest remaining
  lab[as.character(cool)]    <- "Northern Cool-Continental"
  lab[as.character(arid)]    <- "Arid Southwest Desert"
  lab[as.character(hot2[1])] <- "Southern Hot Long-Season"
  lab[as.character(hot2[2])] <- "Humid Temperate Transition"
}
cluster_labels <- data.table::data.table(cluster = prof_lab$cluster,
                                          cluster_label = unname(lab[as.character(prof_lab$cluster)]))
cluster_knots  <- dplyr::inner_join(cluster_knots,as.data.frame(cluster_labels),by="cluster")
print(cluster_knots)
saveRDS(cluster_knots,file="output/optimal_knots_cluster_byzone.rds")

# Attach each cluster's knots and slopes to every county in the partition
county_knots <- dplyr::inner_join(as.data.frame(feat)[c("cluster","county_fips")],cluster_knots,by="cluster")
county_knots$Tmin_national <- knots$Tmin
county_knots$Tmax_national <- knots$Tmax
county_knots$crop   <- "hay_alfalfa"
county_knots$period <- knots$target_periods
county_knots$fip    <- county_knots$county_fips
saveRDS(county_knots,file="output/optimal_knots_cluster.rds")

#-----------------------------------------------
# Map the partition                          ####
tryCatch({
  Counties <- urbnmapr::get_urbn_map("counties", sf = TRUE)
  Counties <- Counties[!Counties$state_abbv %in% c("AK","HI","PR","GU","VI","MP","AS"), ]
  Counties$county_fips <- stringr::str_pad(as.character(Counties$county_fips), 5, pad = "0")
  Counties <- merge(Counties,
                    as.data.frame(feat[, .(county_fips, cluster = factor(cluster))]),
                    by = "county_fips", all.x = TRUE)

  States <- urbnmapr::get_urbn_map("states", sf = TRUE)
  States <- States[!States$state_abbv %in% c("AK","HI","PR","GU","VI","MP","AS"), ]

  pal <- grDevices::hcl.colors(K_final, palette = "Dynamic")
  g <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = Counties, ggplot2::aes(fill = cluster), color = NA) +
    ggplot2::geom_sf(data = States, fill = NA, color = "grey30", linewidth = 0.2) +
    ggplot2::scale_fill_manual(values = pal, na.value = "grey90", name = "Cluster") +
    ggplot2::labs(
      title    = paste0("Agro-climatic knot clusters (K = ", K_final, ")"),
      subtitle = paste0(nrow(feat), " counties; climate (dday curve, ppt/aridity) + production")) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(legend.position = "right",
                   plot.title = ggplot2::element_text(face = "bold"))
  dir.create("output/exhibits", showWarnings = FALSE, recursive = TRUE)
  ggplot2::ggsave("output/exhibits/knot_clusters_map.png", g, width = 10, height = 6.5, dpi = 300)
  message("Wrote output/exhibits/knot_clusters_map.png")
}, error = function(e) message("Cluster map skipped: ", conditionMessage(e)))
#-----------------------------------------------
