#SBATCH --job-name=prism_county
#SBATCH --time=0-10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=15G
#SBATCH --array=1-205
#SBATCH --mail-user=ftsiboe@ksu.edu
#SBATCH --mail-type=ALL
#SBATCH --output=/dev/null

rm(list=ls(all=TRUE));library(future.apply);library(data.table);library(terra)

study_environment <- readRDS("data/study_environment.rds")

# Stage 1 (prism_climate1): daily PRISM + uniform warming -> degree days by county, one file
#   per year x state in fastscratch. Slow; needs re-running only if the raw data change.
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

# plan(multisession)
Counties <- vect(file.path(study_environment$usaPolygons_archive,"USA_Counties.shp"))
Counties$county_fips <-as.character(paste0(stringr::str_pad(as.numeric(as.character(Counties$STATEFP)), 2, pad = "0"),
                                           stringr::str_pad(as.numeric(as.character(Counties$COUNTYFP)), 3, pad = "0")))
Counties$state_code <- as.numeric(as.character(Counties$STATEFP))

gridNumber_prism  = get_raster_grid(source = "prism",  force = FALSE)$prismRaster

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

  # TASK <- 5
  # plan(list(
  #   tweak(multisession, workers = 5),
  #   tweak(multisession, workers = 1)
  # ))

  plan(multisession)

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

          res <- data.table::rbindlist(
            lapply(
              fiplist,
              function(year,state,fip){
                cat(crayon::black("*** Cleaning",state,fip,year,Sys.time()),fill=T)
                tryCatch({
                  # fip <- fiplist[1]
                  spatial_cd <- terra::project(Counties[Counties$county_fips %in% fip,], terra::crs(gridNumber_prism))
                  spatial_cd <- terra::crop(terra::mask(gridNumber_prism, spatial_cd), spatial_cd)

                  if(nrow(spatial_cd)>0){
                    # unique(Final$crop)

                    # Determine when to aggregate
                    SATES <- as.data.frame(terra::vect(file.path(study_environment$usaPolygons_archive,"USA_States.shp")))

                    # June 1 to May 31 for all other States.
                    temporal_list <- as.Date(as.Date(paste0(year,"-06-01")):as.Date(paste0(year+1,"-05-31")),origin="1970-01-01")

                    # April 1 to March 31 for Arizona and California
                    state_cd <- as.numeric(SATES[toupper(SATES$NAME) %in% toupper(c("Arizona", "California")),"STATEFP"])
                    if(state %in% state_cd){
                      temporal_list <- as.Date(as.Date(paste0(year,"-04-01")):as.Date(paste0(year+1,"-03-31")),origin="1970-01-01")
                    }

                    # May 1 to April 30
                    S2 <- toupper(c("Kansas", "Kentucky", "Louisiana", "Mississippi", "Missouri", "Nevada", "New Mexico",
                                    "North Carolina", "Oklahoma", "Pennsylvania", "South Carolina", "Tennessee", "Texas", "Utah", "Virginia"))
                    # S2 <- S2[!S2 %in% toupper(SATES$NAME)]
                    state_cd <- as.numeric(SATES[toupper(SATES$NAME) %in% toupper(S2),"STATEFP"])
                    if(state %in% state_cd){
                      temporal_list <- as.Date(as.Date(paste0(year,"-05-01")):as.Date(paste0(year+1,"-04-30")),origin="1970-01-01")
                    }

                    # Determine where to aggregate
                    relevant_prism <- unique(prism_list[prism_list$date %in% temporal_list,])
                    relevant_prism <- data.table::rbindlist(
                      lapply(
                        c(1:nrow(relevant_prism)),
                        function(nm){
                          tryCatch({
                            # nm <- 1
                            data <- readRDS(paste0(relevant_prism$file[nm]))
                            data <- data[gridNumber_prism %in% c(spatial_cd[])]
                            return(data)
                          }, error=function(e){NULL})
                        }),fill = T)

                    # Determine where to aggregate for each crop

                    relevant_prism <- rbind(
                      data.frame(relevant_prism,period=0),
                      data.frame(
                        data.table::rbindlist(
                          lapply(
                            unique(as.integer(as.factor(as.numeric(format(relevant_prism$date,"%Y%m"))))),
                            function(mth){
                              data <- relevant_prism
                              data$period <- as.integer(as.factor(as.numeric(format(relevant_prism$date,"%Y%m"))))
                              data <- data[data$period<=mth,]
                              data$period <- 100+mth
                              return(data)
                            }),fill = T)),
                      data.frame(relevant_prism,period=as.integer(as.factor(as.numeric(format(relevant_prism$date,"%Y%m"))))))

                    rm(spatial_cd,temporal_list);gc()

                    relevant_prism$weight <- 1
                    relevant_prism$county_fips <- fip
                    relevant_prism$state_code <- state

                    # --- Aggregate weather into exposure / degree-day metrics
                    relevant_prism <- aggregate_weather_variables(
                      data                       = relevant_prism,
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
                      names(relevant_prism)
                      ),
                      warming_scenario = seq(0, 5, 0.5)
                    )

                    relevant_prism <- relevant_prism[, c(names(relevant_prism)[!(grepl("ddayN",names(relevant_prism)) | grepl("expN",names(relevant_prism)))]), with = FALSE]

                  }

                  return(relevant_prism)
                }, error = function(e){return(NULL)})
              },year=year,state=state),fill = T)

          res[, commodity_year := year ]

          saveRDS(res, file = file.path(study_environment$wd$prism_climate,year, name))

          rm(res);gc()

        }, error=function(e){})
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
