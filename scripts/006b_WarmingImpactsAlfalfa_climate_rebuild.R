# Rebuild all degree-day columns (0-45C) from the trimmed climate files on the PC.
# Warming is uniform, so degree days above c under +k equal degree days above c-k with no
# warming. Shifting the saved columns gives the unwarmed curve from -5 to 33C, which fills the
# missing ones. Above 33C the shape comes from data/prism_weather, scaled to match at 33C.
# Output: data/prism_climate/period<p>/prism_climate_<year>.rds (same as 006 stage 2)
rm(list=ls(all=TRUE));library(data.table);gc()

for(p in 105:110) dir.create(paste0("data/prism_climate/period",p),showWarnings = FALSE)

for(year in 1950:2022){
  # year <- 1980
  file <- paste0("prism_climate_",year,".rds")
  if(file.exists(file.path("data/prism_climate/period110",file))) next

  # 1980 seasons that run past December come as two part-season rows (PRISM source label
  # changes on Jan 1, 1981), so add them up
  data <- as.data.table(readRDS(file.path("data/prism_climate",file)))[period %in% 105:110 & !is.na(county_fips),]
  dd_cols <- names(data)[grepl("dday",names(data))]
  data[, warming_scenario := as.numeric(as.character(warming_scenario))]
  data <- data[, lapply(.SD,function(x) sum(pmax(x,0))), by=c("period","state_code","county_fips","warming_scenario"), .SDcols=dd_cols]
  setorder(data,warming_scenario,period,county_fips)
  county <- data[warming_scenario %in% 0, c("period","state_code","county_fips")]

  weather <- as.data.table(readRDS(file.path("data/prism_weather",paste0("prism_weather_",year,".rds"))))[period %in% 105:110,]
  weather <- weather[, lapply(.SD,function(x) sum(pmax(x,0))), by=c("period","county_fips"), .SDcols=sprintf("dday%02d",33:45)]
  weather <- as.data.frame(weather[county, on=c("period","county_fips")])
  weather[is.na(weather)] <- 0

  # Unwarmed curve, one column per half degree; saved columns that overlap must agree
  curve <- list()
  for(k in seq(0,5,0.5)){
    warmed <- data[warming_scenario %in% k,]
    for(dd in dd_cols){
      temp <- as.character(as.numeric(gsub("dday","",dd)) - k)
      if(is.null(curve[[temp]])) curve[[temp]] <- warmed[[dd]]
      if(max(abs(curve[[temp]] - warmed[[dd]])) > 1e-6) stop(year,": saved columns disagree at ",temp,"C")
    }
  }
  curve[["0.5"]] <- (curve[["0"]] + curve[["1"]])/2          # the only gap below 33C
  for(temp in seq(33.5,45,0.5)){
    above <- (weather[,paste0("dday",floor(temp))] + weather[,paste0("dday",ceiling(temp))])/2
    curve[[as.character(temp)]] <- curve[["33"]]*ifelse(weather$dday33 > 0,pmin(above/weather$dday33,1),0)
  }

  # Shift back to every scenario
  res <- rbindlist(lapply(seq(0,5,0.5),function(k){
    DD <- as.data.frame(curve[as.character(0:45 - k)]); names(DD) <- sprintf("dday%02d",0:45)
    data.frame(commodity_year=year,county,warming_scenario=k,DD)
  }))
  for(p in 105:110) saveRDS(res[period %in% p,],file.path("data/prism_climate",paste0("period",p),file))
  print(year)
}
