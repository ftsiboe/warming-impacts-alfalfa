# National degree-day knots by constrained NLS, for each crop x season length.
# Lower knot fixed at 10C, upper knot searched over 13-40C, slopes: low >= 0, mid >= 0, high <= 0.
rm(list=ls(all=TRUE));library(data.table);gc()
invisible(lapply(list.files("scripts/helpers", pattern = "[.]R$", full.names = TRUE), source))
# rAgroClimate has the estimator, estimate_piecewise_degree_days()
if(grepl("windows", tolower(Sys.info()[["sysname"]]))){
  devtools::load_all("C:/Users/ftsib/Dropbox (Personal)/GitHub/packages/rAgroClimate", quiet = TRUE)
}else{
  devtools::load_all(file.path(dirname(getwd()),"rAgroClimate"), quiet = TRUE)
}

ARRAY <- data.frame(crop=c(rep("hay_alfalfa",6),"hay_other","hay_all"),target_periods=c(105:110,NA,NA))
controls <- ~ ppt + ppt2 + factor(state_code):Trend + factor(state_code):Trend2

knots <- NULL
for(i in 1:nrow(ARRAY)){
  # i <- 2
  # other hay and all hay: only at the season length with the best alfalfa fit
  if(ARRAY$target_periods[i] %in% NA) ARRAY$target_periods[i] <- knots$target_periods[which.max(ifelse(knots$crop %in% "hay_alfalfa",knots$R,NA))]

  data <- build_hay_weather_panel(crop = ARRAY$crop[i], target_periods = ARRAY$target_periods[i],
                                  prism_weather_directory = "data/prism_weather")
  fit <- estimate_piecewise_degree_days(data, outcome="lny", unit="fip", time="commodity_year", controls=controls,
                                        lower_threshold=10, upper_threshold_range=c(13,40), se="none")$estimates
  knots <- rbind(knots,data.frame(ARRAY[i,],Tmin=fit$lower,Tmax=fit$upper,DD1=fit$b_low,DD2=fit$b_mid,DD3=fit$b_high,
                                  R=fit$r2,rss=fit$rss,n=fit$n))
  print(knots)
}

# main season length: highest R-squared for alfalfa
knots$main <- knots$target_periods %in% knots$target_periods[which.max(ifelse(knots$crop %in% "hay_alfalfa",knots$R,NA))]
saveRDS(knots,file="output/optimal_knots.rds")

# Both knots estimated, main season length (quoted in Methods)
data <- build_hay_weather_panel(crop = "hay_alfalfa", target_periods = unique(knots$target_periods[knots$main]),
                                prism_weather_directory = "data/prism_weather")
free <- estimate_piecewise_degree_days(data, outcome="lny", unit="fip", time="commodity_year", controls=controls,
                                       lower_threshold_range=c(3,26), upper_threshold_range=c(13,40), se="none")
saveRDS(free,file="output/optimal_knots_free_lower.rds")
