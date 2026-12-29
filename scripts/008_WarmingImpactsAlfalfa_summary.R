#-----------------------------------------------
# Preliminaries                              ####
rm(list=ls(all=TRUE));gc();library(tidyverse);library(data.table)
invisible(lapply(list.files("scripts/helpers", pattern = "[.]R$", full.names = TRUE), source))

study_environment <- readRDS("data/study_environment.rds")
dir_estimations <- file.path(dirname(study_environment$wd$boots),"estimations")
# Summarise the per-case files from 006: point estimate (boot "0000") plus mean, sd, n and the
# 2.5th / 97.5th percentiles over the 100 draws. Availability and cattle are done in 009.

CELL_KEYS <- c("crop","period","climate_base")

# read one block ($<name>) from every estimation file
read_block <- function(block){
  files <- list.files(dir_estimations, full.names = TRUE)
  data.table::rbindlist(lapply(files, function(f){
    tryCatch(readRDS(f)[[block]], error = function(e) NULL)
  }), fill = TRUE)
}

# bootstrap summary: point estimate at boot "0000" + mean/sd/n over draws
boot_summary <- function(dt, value, keys, out_prefix = value){
  dt <- data.table::as.data.table(dt)
  dt[, .obs := ifelse(is.finite(get(value)), 1L, 0L)]
  p0 <- dt[boot %in% "0000", c(keys, value), with = FALSE]
  data.table::setnames(p0, value, paste0(out_prefix, "_0000"))
  bb <- dt[!boot %in% "0000"][
    , setNames(list(mean(get(value), na.rm = TRUE),
                    stats::sd(get(value), na.rm = TRUE),
                    sum(.obs, na.rm = TRUE),
                    stats::quantile(get(value), 0.025, na.rm = TRUE, names = FALSE),
                    stats::quantile(get(value), 0.975, na.rm = TRUE, names = FALSE)),
               paste0(out_prefix, c("_mean","_sd","_n","_lo","_hi"))), by = keys]
  merge(p0, bb, by = keys, all = TRUE)
}

#-----------------------------------------------
# Exposure                                   ####
exposure <- read_block("exposure")
summary_exposure <- as.data.frame(boot_summary(exposure, "exp", c(CELL_KEYS, "Temp")))
saveRDS(summary_exposure, "output/summary/summary_exposure.rds")

#-----------------------------------------------
# Piecewise linear function                  ####
piecewise <- read_block("piecewise")
summary_piecewise <- as.data.frame(boot_summary(piecewise, "Estimate", c(CELL_KEYS, "name")))
saveRDS(summary_piecewise, "output/summary/summary_piecewise.rds")

#-----------------------------------------------
# Nonlinear Relation                         ####
relation <- read_block("relation")
summary_relation <- as.data.frame(boot_summary(relation, "Piece", c(CELL_KEYS, "Temp")))
saveRDS(summary_relation, "output/summary/summary_relation.rds")

#-----------------------------------------------
# Knots and slopes (national and cluster)    ####
knots <- as.data.frame(read_block("knots"))
knots <- knots[knots$climate_base %in% "1991_2020",]
knots <- knots[c("crop","period","model","group","boot","lower","upper","b_low","b_mid","b_high","r2")]
names(knots)[names(knots) %in% "boot"] <- "draw"
saveRDS(knots,file="output/boot_knots.rds")
names(knots)[names(knots) %in% "draw"] <- "boot"
knots <- knots |> tidyr::gather(name, Estimate, c("lower","upper","b_low","b_mid","b_high","r2"))
summary_knots <- as.data.frame(boot_summary(knots, "Estimate", c("crop","period","model","group","name")))
saveRDS(summary_knots, "output/summary/summary_knots.rds")

#-----------------------------------------------
# Yield impact                               ####
impact_yield <- read_block("impact_yield")
impact_yield <- impact_yield[, c("boot", CELL_KEYS, "region","state_code","county_code","fip",
                                 "cc05","cc10","cc15","cc20","cc25","cc30"), with = FALSE]
impact_yield <- impact_yield |>
  tidyr::gather(warming_scenario, Estimate, c("cc05","cc10","cc15","cc20","cc25","cc30"))
impact_yield$warming_scenario <- as.numeric(gsub("cc","",impact_yield$warming_scenario))/10
summary_impact_yield <- as.data.frame(boot_summary(
  impact_yield, "Estimate", c(CELL_KEYS, "region","state_code","county_code","fip","warming_scenario")))
saveRDS(summary_impact_yield, "output/summary/summary_impact_yield.rds")

#-----------------------------------------------
# Alfalfa availability + cattle shifts        ####
# Both need the GW neighbourhood lag, which 009_..._availability_warming.R applies once
# OUTSIDE the bootstrap; 009 writes summary_availability.rds and summary_cattle.rds.

#-----------------------------------------------
# Associations  (boot-invariant -> from 007)  ####
# The cattle ~ availability associations are produced once by
# 007_..._availability_associations.R. They are
# boot-invariant, so we stamp the canonical cell keys and carry both a plain `est`
# column and the boot_summary-style `est_0000/_mean/_sd/_n` (0000 = mean = the
# estimate; sd = the across-spec dispersion) so downstream reads either schema.
assoc003 <- as.data.frame(readRDS("output/availability_associations.rds")$associations)
summary_associations <- data.frame(
  crop = "hay_alfalfa", climate_base = "1991_2020",
  period = as.integer(unique(readRDS("output/optimal_knots_cluster.rds")$period))[1],
  fip = assoc003$fip, name = assoc003$name,
  est = assoc003$est, est_0000 = assoc003$est, est_mean = assoc003$est,
  est_sd = assoc003$est_specsd, est_n = NA_integer_,
  se = assoc003$se, tv = assoc003$tv, pv = assoc003$pv,
  sign_agreement = assoc003$sign_agreement,
  row.names = NULL, stringsAsFactors = FALSE)
saveRDS(summary_associations, "output/summary/summary_associations.rds")

#-----------------------------------------------
