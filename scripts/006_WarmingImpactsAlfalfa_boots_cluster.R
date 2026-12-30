#-----------------------------------------------
# Preliminaries                              ####
# One case = crop x season length x climate baseline. For each case:
#   1. national and (alfalfa) cluster models by constrained NLS, full sample ("0000") + 100
#      year-block draws; every draw re-estimates the upper knot and the slopes
#   2. county warming impacts and their acreage-weighted averages
# Saves one file per case in fastscratch/estimations. Runs in a loop on a PC, or one case per
# SLURM array task (job006_estimation.sbatch).
rm(list=ls(all=TRUE));gc();library(data.table);library(plm);library(car)
study_environment <- readRDS("data/study_environment.rds")
invisible(lapply(list.files("scripts/helpers", pattern = "[.]R$", full.names = TRUE), source))
# rAgroClimate has the estimator, estimate_piecewise_degree_days()
if(grepl("windows", tolower(Sys.info()[["sysname"]]))){
  devtools::load_all("C:/Users/ftsib/Dropbox (Personal)/GitHub/packages/rAgroClimate", quiet = TRUE)
}else{
  devtools::load_all(file.path(dirname(getwd()),"rAgroClimate"), quiet = TRUE)
}
dir_estimations <- file.path(dirname(study_environment$wd$boots),"estimations")
dir.create(dir_estimations, showWarnings = FALSE, recursive = TRUE)

# Bootstrap draws (built once)
if(!file.exists("output/boot_list.rds")){
  set.seed(08032024)
  boot_list <- readRDS("data/nass_hay_production.rds")
  boot_list <- list("0000"=unique(boot_list$commodity_year))
  for(bt in 1:100){
    boot_list[[stringr::str_pad(bt,pad="0",4)]] <- sample(boot_list$`0000`, length(boot_list$`0000`), replace = TRUE)
  }
  # written under a temporary name first, so parallel tasks never read a half-written file
  tmp <- tempfile("boot_list",tmpdir="output")
  saveRDS(boot_list,file=tmp);file.rename(tmp,"output/boot_list.rds")
}
boot_list <- readRDS("output/boot_list.rds")

knots    <- readRDS("output/optimal_knots.rds")
main     <- unique(knots$target_periods[knots$main])
clusters <- unique(readRDS("output/optimal_knots_cluster.rds")[c("county_fips","cluster")])

ARRAY <- rbind(
  data.frame(crop="hay_alfalfa",period=main,NAME=c("1991_2020","1981_2010","1971_2000","1961_1990","1951_2022")),
  data.frame(crop=c("hay_other","hay_all"),period=main,NAME="1991_2020"),
  data.frame(crop="hay_alfalfa",period=setdiff(105:110,main),NAME="1991_2020"))
if(!is.na(as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID")))){
  ARRAY <- ARRAY[as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID")),]
}

Northeast <- c(9,10,23,24,25,33,34,36,42,44,50)
Midwest   <- c(17,18,19,20,26,27,29,31,38,39,46,55)
South     <- c(1,5,12,13,21,22,28,37,40,45,47,48,51,54)
West      <- c(4,6,8,15,16,32,35,30,41,49,53,56)

for(i in 1:nrow(ARRAY)){
  # i <- 1
  crop_i <- ARRAY$crop[i]; period_i <- ARRAY$period[i]
  base_years <- as.numeric(strsplit(ARRAY$NAME[i],"_")[[1]]); base_years <- base_years[1]:base_years[2]
  cat(crayon::green(crop_i,period_i,ARRAY$NAME[i],format(Sys.time())),fill=T)

  #-----------------------------------------------
  # Yield models                               ####
  data <- as.data.frame(build_hay_weather_panel(crop = crop_i, target_periods = period_i,
                                                prism_weather_directory = "data/prism_weather"))
  controls <- ~ ppt + ppt2 + factor(state_code):Trend + factor(state_code):Trend2

  fit <- estimate_piecewise_degree_days(data, outcome="lny", unit="fip", time="commodity_year", controls=controls,
                                        lower_threshold=10, upper_threshold_range=c(13,40), se="bootstrap", boot_draws=boot_list[-1])
  nat <- rbind(fit$estimates,fit$boot)
  ctl <- rbind(fit$controls,fit$boot_controls)

  cls <- NULL
  if(crop_i %in% "hay_alfalfa"){
    fit <- estimate_piecewise_degree_days(merge(data,clusters,by="county_fips"), outcome="lny", unit="fip", time="commodity_year",
                                          controls=controls, by="cluster", lower_threshold=10, upper_threshold_range=c(13,40),
                                          se="bootstrap", boot_draws=boot_list[-1])
    cls <- rbind(fit$estimates,fit$boot)
  }

  # Joint tests at the estimated knot, covariance clustered by year. A slope held at zero is
  # left out of the regression and the tests.
  e  <- nat[nat$draw %in% "0000",]
  dd <- c("DD1","DD2","DD3")[c(e$b_low,e$b_mid,e$b_high) != 0]
  test_data <- cbind(data,build_piecewise_degree_days(data,e$lower,e$upper))
  for(st in unique(test_data$state_code)){
    test_data[,paste0("trend1",st)] <- ifelse(test_data$state_code %in% st,test_data$Trend,0)
    test_data[,paste0("trend2",st)] <- ifelse(test_data$state_code %in% st,test_data$Trend2,0)
  }
  Fit.formula <- as.formula(paste0("lny ~",paste0(c("ppt","ppt2",dd,names(test_data)[grepl("trend",names(test_data))]),collapse = "+")))
  test_data <- pdata.frame(test_data, index = c("fip","commodity_year"))
  fit  <- plm(Fit.formula, data = test_data, model = "within")
  G    <- length(unique(data$commodity_year))
  VCOV <- G/(G - 1) * vcovHC(fit, type = "HC1", cluster = "time")
  test_temp    <- linearHypothesis(fit, paste0(dd,"=0"), vcov. = VCOV)$Chisq[2]
  test_ppt     <- linearHypothesis(fit, c("ppt=0","ppt2=0"), vcov. = VCOV)$Chisq[2]
  test_weather <- linearHypothesis(fit, paste0(c(dd,"ppt","ppt2"),"=0"), vcov. = VCOV)$Chisq[2]
  test_fe      <- as.numeric(plmtest(Fit.formula, data = test_data, effect = "individual", type = "honda")$statistic)
  tests <- data.frame(
    draw = "0000",
    name = c("n","n_farms","n_year","test_temp","test_ppt","test_weather","test_fe","df_temp","df_ppt","df_weather"),
    Estimate = c(nrow(data),length(unique(data$county_fips)),G,test_temp,test_ppt,test_weather,test_fe,length(dd),2,length(dd)+2))
  rm(test_data,fit,VCOV);gc()

  #-----------------------------------------------
  # Climate: county x scenario degree days     ####
  climate <- rbindlist(lapply(base_years,function(year){
    readRDS(file.path("data/prism_climate",paste0("period",period_i),paste0("prism_climate_",year,".rds")))
  }), fill = TRUE)
  climate <- climate[!is.na(county_fips),]
  climate[, warming_scenario := as.numeric(as.character(warming_scenario))]
  setorder(climate, commodity_year, county_fips, warming_scenario)
  dd_cols <- names(climate)[grepl("dday",names(climate))]
  county  <- as.data.frame(climate[commodity_year %in% base_years[1], c("county_fips","warming_scenario")])
  # every year has the same counties in the same order, so a draw's mean climate is one product
  if(nrow(climate) != nrow(county)*length(base_years)) stop("climate files do not cover the same counties every year")
  climate <- sapply(base_years,function(year) c(as.matrix(climate[commodity_year %in% year, dd_cols, with = FALSE])))
  gc()

  acres <- as.data.frame(readRDS("data/nass_hay_production.rds"))
  acres <- acres[acres$commodity_name %in% crop_i & acres$commodity_year %in% base_years & !acres$area %in% NA,]
  acres$county_fips <- paste0(stringr::str_pad(acres$state_code,2,pad="0"),stringr::str_pad(acres$county_code,3,pad="0"))

  exposure_cols <- names(data)[grepl("^exp[0-9]",names(data))]

  #-----------------------------------------------
  # Results by draw                            ####
  res <- lapply(
    names(boot_list),
    function(b){
      # b <- "0000"
      draw_years <- table(factor(boot_list[[b]],levels=1900:2100))
      e <- nat[nat$draw %in% b,]

      # Exposure and response curve
      w <- as.numeric(draw_years[as.character(data$commodity_year)])
      exposure <- data.frame(draw=b,Temp=as.numeric(gsub("exp","",exposure_cols)),exp=sapply(data[exposure_cols],weighted.mean,w=w,na.rm=T))
      relation <- data.frame(draw=b,Temp=1:45)
      relation$Piece <- e$b_low*pmin(relation$Temp,e$lower) + e$b_mid*pmax(pmin(relation$Temp,e$upper)-e$lower,0) +
        e$b_high*pmax(relation$Temp-e$upper,0)

      # Mean climate over the sampled baseline years, at each county's own knots
      w <- as.numeric(draw_years[as.character(base_years)])
      impact <- as.data.table(cbind(county,matrix(climate %*% (w/sum(w)),nrow=nrow(county),dimnames=list(NULL,dd_cols))))
      if(is.null(cls)){
        impact <- cbind(impact,e[c("lower","upper","b_low","b_mid","b_high")])
      }else{
        coefs  <- merge(clusters,cls[cls$draw %in% b,],by.x="cluster",by.y="group")
        impact <- merge(impact,coefs[c("county_fips","lower","upper","b_low","b_mid","b_high")],by="county_fips",all.x=T)
        # counties with no cluster take the national estimates
        for(v in c("lower","upper","b_low","b_mid","b_high")) impact[[v]] <- ifelse(impact[[v]] %in% NA,e[,v],impact[[v]])
      }
      DD <- build_piecewise_degree_days(impact,impact$lower,impact$upper)
      impact <- impact[,c("county_fips","warming_scenario")][, xb := DD$DD1*impact$b_low + DD$DD2*impact$b_mid + DD$DD3*impact$b_high]
      base   <- impact[warming_scenario %in% 0,]
      impact[, impact := (exp(xb - base$xb[match(county_fips,base$county_fips)]) - 1)*100]
      impact <- impact[!warming_scenario %in% 0,]

      # County acreage in this draw, then county, state, region and national rows
      acre <- as.data.table(acres)[, w := as.numeric(draw_years[as.character(commodity_year)])]
      acre <- acre[w > 0, .(acre = weighted.mean(area,w)), by = "county_fips"]
      impact <- merge(impact,acre,by="county_fips",all.x=T)
      impact[, acre := ifelse(acre %in% NA,0,acre)]
      impact[, state_code  := as.numeric(substr(county_fips,1,2))]
      impact[, county_code := as.numeric(substr(county_fips,3,5))]
      impact[, region := ifelse(state_code %in% Northeast,"Northeast",ifelse(state_code %in% Midwest,"Midwest",
                         ifelse(state_code %in% South,"South",ifelse(state_code %in% West,"West",NA))))]
      impact_yield <- rbind(
        impact[, c("region","state_code","county_code","warming_scenario","impact")],
        impact[, .(county_code=0,impact=weighted.mean(impact,acre)), by=c("region","state_code","warming_scenario")],
        impact[, .(state_code=0,county_code=0,impact=weighted.mean(impact,acre)), by=c("region","warming_scenario")],
        impact[, .(region="",state_code=0,county_code=0,impact=weighted.mean(impact,acre)), by=c("warming_scenario")],use.names=T)
      impact_yield[, fip := paste0(stringr::str_pad(state_code,2,pad="0"),stringr::str_pad(county_code,3,pad="0"))]
      impact_yield[, warming_scenario := paste0("cc",stringr::str_pad(round(warming_scenario*10),2,pad="0"))]
      impact_yield <- dcast(impact_yield, region + state_code + county_code + fip ~ warming_scenario, value.var = "impact")

      list(exposure=exposure,relation=relation,impact_yield=data.frame(draw=b,impact_yield))
    })

  #-----------------------------------------------
  # Save                                       ####
  piecewise <- rbind(
    ctl[ctl$term %in% c("ppt","ppt2"),] |> with(data.frame(draw=draw,name=term,Estimate=estimate)),
    data.frame(draw=nat$draw,name=rep(c("DD1","DD2","DD3","Tmin","Tmax","r.squared"),each=nrow(nat)),
               Estimate=c(nat$b_low,nat$b_mid,nat$b_high,nat$lower,nat$upper,nat$r2)),
    tests)
  boot_knots <- cbind(model="national",nat)
  if(!is.null(cls)) boot_knots <- rbind(boot_knots,cbind(model="cluster",cls))

  res <- list(exposure     = rbindlist(lapply(res,function(x) x$exposure)),
              piecewise    = piecewise,
              relation     = rbindlist(lapply(res,function(x) x$relation)),
              impact_yield = rbindlist(lapply(res,function(x) x$impact_yield)),
              knots        = boot_knots)
  res <- lapply(res,function(x){
    names(x)[names(x) %in% "draw"] <- "boot"
    data.frame(crop=crop_i,period=period_i,climate_base=ARRAY$NAME[i],x)
  })
  saveRDS(res,file=file.path(dir_estimations,paste0("estm_",crop_i,"_period",period_i,"_",ARRAY$NAME[i],".rds")))
  rm(climate,data,res);gc()
}
#-----------------------------------------------
