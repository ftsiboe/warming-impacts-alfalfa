#SBATCH --job-name=prism_county
#SBATCH --time=0-10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=15G
#SBATCH --array=1-205
#SBATCH --mail-user=ftsiboe@ksu.edu
#SBATCH --mail-type=ALL
#SBATCH --output=/dev/null

rm(list=ls(all=TRUE));library(data.table);library(terra)

study_environment <- readRDS("data/study_environment.rds")

# Stage 1 (prism_climate1): daily PRISM + uniform warming -> degree days by county, one file
#   per year x state in fastscratch. Degree days are computed by month at four warming levels.
#   Warming is uniform, so degree days above c under +k equal degree days above c-k with no
#   warming: the four levels give every level exactly. Adding up the months gives the seasons.
# Stage 2 (prism_climate2): bind the states and write one file per season length x year to
#   data/prism_climate/period<p>/, keeping EVERY degree-day column (0-45), so 006 can use any
#   knot, including decimals.
CLIMATE_PERIODS <- 105:110    # season lengths used in the paper (100 + months)

if(!Sys.getenv("SLURM_JOB_NAME") %in% "prism_climate2") {   # stage 2 needs none of this

sysname <- tolower(as.character(Sys.info()[["sysname"]]))

if(grepl("windows", sysname)){
  devtools::load_all(file.path(dirname(dirname(getwd())),"packages/rAgroClimate"), quiet = TRUE)
}else{
  devtools::load_all(file.path(dirname(getwd()),"rAgroClimate"))
}

prism_list <- data.frame(file=list.files(study_environment$prism_archive, recursive = TRUE, full.names = TRUE))
prism_list$date <- as.Date(gsub("prism_daily_all_4km_","",basename(prism_list$file)),format = "%Y%m%d")
prism_list$year <- as.numeric(format(prism_list$date ,format = "%Y"))
year_list <- unique(prism_list$year)
year_list <- max(year_list):min(year_list)

Counties <- vect(file.path(study_environment$usaPolygons_archive,"USA_Counties.shp"))
Counties$county_fips <-as.character(paste0(stringr::str_pad(as.numeric(as.character(Counties$STATEFP)), 2, pad = "0"),
                                           stringr::str_pad(as.numeric(as.character(Counties$COUNTYFP)), 3, pad = "0")))
Counties$state_code <- as.numeric(as.character(Counties$STATEFP))

gridNumber_prism  = get_raster_grid(source = "prism",  force = FALSE)$prismRaster

# First month of the hay season: April in Arizona and California, May in the states listed, June elsewhere
SATES <- as.data.frame(terra::vect(file.path(study_environment$usaPolygons_archive,"USA_States.shp")))
april <- as.numeric(SATES[toupper(SATES$NAME) %in% toupper(c("Arizona", "California")),"STATEFP"])
may   <- as.numeric(SATES[toupper(SATES$NAME) %in% toupper(c("Kansas", "Kentucky", "Louisiana", "Mississippi", "Missouri", "Nevada", "New Mexico",
                                                             "North Carolina", "Oklahoma", "Pennsylvania", "South Carolina", "Tennessee", "Texas", "Utah", "Virginia")),"STATEFP"])

}

if(Sys.getenv("SLURM_JOB_NAME") %in% "prism_climate1") {

  state_fips <- unique(as.data.table(tigris::fips_codes)[, .(state_code, state)])
  state_fips[, state_code := as.integer(state_code)]

  ARRAY <- unique(state_fips$state_code)
  ARRAY <- data.table::rbindlist(
    lapply(
      year_list,
      function(year){
        dir.create(file.path(study_environment$wd$prism_climate,year), showWarnings = FALSE)
        ARRAY <- data.frame(
          data.table::rbindlist(
            lapply(
              ARRAY,
              function(st){
                # year <- 2021 ; state <- 1
                ARRAY <- data.frame(year=year,state_code=st,state_ab=state_fips[match(st, state_code), state])
                ARRAY$name <- paste0("prism_",ARRAY$year,"_",ARRAY$state_ab,".rds")
                ARRAY$done <- ARRAY$name %in% list.files(path=file.path(study_environment$wd$prism_climate,year))
                return(ARRAY)
              }),fill = T))
        return(ARRAY)
      }),fill = T)

  ARRAY <- ARRAY[order(-ARRAY$year),]
  if(!is.na(as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID")))){
    ARRAY$TASK <- rep(as.numeric(Sys.getenv("SLURM_ARRAY_TASK_MIN")):as.numeric(Sys.getenv("SLURM_ARRAY_TASK_MAX")), length=nrow(ARRAY))
    ARRAY <- ARRAY[ARRAY$TASK %in% as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID")),]
  }
  ARRAY <- ARRAY[ARRAY$done %in% F,]
  # ARRAY <- ARRAY[state_ab %in% "KS"]

  lapply(
    seq_len(nrow(ARRAY)),
    function(task){
      # ARRAY <- ARRAY[ARRAY$state_ab %in% "KS",]; task <- 1
      year <- ARRAY$year[task]
      state <- ARRAY$state_code[task]
      name <- ARRAY$name[task]
      fiplist <- unique(Counties$county_fips[Counties$state_code %in% state])

      if(! name %in% list.files(path=file.path(study_environment$wd$prism_climate,year))){
        tryCatch({
          cat(crayon::black("*** Cleaning",name,format(Sys.time())),fill=T)

          # PRISM cells of each county
          cells <- data.table::rbindlist(
            lapply(
              fiplist,
              function(fip){
                # fip <- fiplist[1]
                tryCatch({
                  spatial_cd <- terra::project(Counties[Counties$county_fips %in% fip,], terra::crs(gridNumber_prism))
                  spatial_cd <- terra::crop(terra::mask(gridNumber_prism, spatial_cd), spatial_cd)
                  spatial_cd <- unique(c(terra::values(spatial_cd)))
                  return(data.table(county_fips=fip,gridNumber_prism=spatial_cd[!is.na(spatial_cd)]))
                }, error=function(e){NULL})
              }),fill = T)

          # outside the PRISM area (Alaska, Hawaii, territories): an empty file, so it counts as done
          if(nrow(cells) == 0){
            saveRDS(data.table(), file = file.path(study_environment$wd$prism_climate,year, name))
            return(task)
          }

          # Season: 12 months from the first month
          first  <- ifelse(state %in% april,4,ifelse(state %in% may,5,6))
          season <- seq(as.Date(paste0(year,"-",first,"-01")),as.Date(paste0(year+1,"-",first,"-01"))-1,by="day")

          # Daily files, read once for the whole state
          daily <- data.table::rbindlist(
            lapply(
              unique(prism_list$file[prism_list$date %in% season]),
              function(file){
                tryCatch({
                  data <- readRDS(file)
                  return(data[gridNumber_prism %in% cells$gridNumber_prism])
                }, error=function(e){NULL})
              }),fill = T)
          daily[, period := as.integer(as.factor(as.numeric(format(date,"%Y%m"))))]
          setkey(daily,gridNumber_prism)

          # Degree days by county and month
          res <- data.table::rbindlist(
            lapply(
              unique(cells$county_fips),
              function(fip){
                data <- as.data.frame(daily[gridNumber_prism %in% cells$gridNumber_prism[cells$county_fips %in% fip]])
                data$weight <- 1
                data$county_fips <- fip
                data$state_code <- state
                data <- aggregate_weather_variables(
                  data                       = data,
                  date_col                   = "date",
                  precipitation_col          = "ppt",
                  temperature_minimum_col    = "tmin",
                  temperature_maximum_col    = "tmax",
                  vapor_pressure_minimum_col = "vpdmin",
                  vapor_pressure_maximum_col = "vpdmax",
                  weight_variable_col        = "weight",
                  identifiers                = intersect(c(
                    "state_code","county_code","county_fips",
                    "period","dataset_type", "network_type", "resolution"
                  ),
                  names(data)
                  ),
                  warming_scenario = c(0,0.5,4.5,5)
                )
                return(data)
              }),fill = T)
          res[, warming_scenario := as.numeric(as.character(warming_scenario))]
          res <- res[, lapply(.SD, sum), by = c("county_fips","period","warming_scenario"), .SDcols = sprintf("dday%02d",0:45)]
          setorder(res, warming_scenario, county_fips, period)
          county <- res[warming_scenario %in% 0, c("county_fips","period")]

          # Unwarmed degree days above every half degree from -5 to 45, added up over the months
          curve <- lapply(seq(-5,45,0.5),function(temp){
            k  <- if(temp %% 1 == 0) ifelse(temp >= 0,0,5) else ifelse(temp >= -0.5,0.5,4.5)
            dd <- res[warming_scenario %in% k,][[sprintf("dday%02d",temp + k)]]
            ave(dd,county$county_fips,FUN=cumsum)
          })
          names(curve) <- seq(-5,45,0.5)

          # Every warming level, by season length
          res <- data.table::rbindlist(lapply(seq(0,5,0.5),function(k){
            DD <- as.data.frame(curve[as.character(0:45 - k)]); names(DD) <- sprintf("dday%02d",0:45)
            data.frame(commodity_year=year,state_code=state,county_fips=county$county_fips,period=100+county$period,warming_scenario=k,DD)
          }))

          # saved under a temporary name first, so a job that is stopped never leaves half a file
          tmp <- tempfile("prism_",tmpdir=dirname(study_environment$wd$prism_climate))
          saveRDS(res, file = tmp)
          file.rename(tmp, file.path(study_environment$wd$prism_climate,year, name))

          rm(res,daily);gc()

        }, error=function(e){print(e)})
      }
      return(task)})
}

if(Sys.getenv("SLURM_JOB_NAME") %in% "prism_climate2") {

  source("scripts/helpers/check_state_files.R")

  dd_cols <- sprintf("dday%02d", 0:45)
  for(p in CLIMATE_PERIODS) dir.create(paste0("data/prism_climate/period",p), showWarnings = FALSE, recursive = TRUE)

  counts <- lapply(
    list.files(study_environment$wd$prism_climate),
    function(year){
      # year <- 1980
      df <- data.table::rbindlist(
        lapply(list.files(file.path(study_environment$wd$prism_climate,year),full.names = T),readRDS), fill = TRUE)
      if(!"period" %in% names(df)) return(NULL)   # no files for this year
      df <- df[period %in% CLIMATE_PERIODS & !is.na(county_fips),]
      df[,warming_scenario := as.numeric(as.character(warming_scenario))]
      # 1980 seasons that run past December come as two part-season rows (PRISM source label change): add them up
      df <- df[, lapply(.SD, sum), by = c("commodity_year","state_code","county_fips","period","warming_scenario"), .SDcols = dd_cols]
      for(p in CLIMATE_PERIODS){
        saveRDS(df[period %in% p,],file=file.path("data/prism_climate",paste0("period",p),paste0("prism_climate_",year,".rds")))
      }
      print(paste(year,length(list.files(file.path(study_environment$wd$prism_climate,year))),"states"))
      return(df[, .(year = year, n = uniqueN(county_fips)), by = "state_code"])
    })

  check_state_files(rbindlist(counts), study_environment$wd$prism_climate)

}
