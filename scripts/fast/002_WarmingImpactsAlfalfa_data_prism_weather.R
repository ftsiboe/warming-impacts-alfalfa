#SBATCH --job-name=prism_county
#SBATCH --time=0-10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=15G
#SBATCH --array=1-205
#SBATCH --mail-user=ftsiboe@ksu.edu
#SBATCH --mail-type=ALL
#SBATCH --output=/dev/null

rm(list=ls(all=TRUE));library(data.table)

study_environment <- readRDS("data/study_environment.rds")

# Load rAgroClimate (sibling package) READ-ONLY. Do NOT devtools::document() here:
# with a large SLURM array every task would regenerate the shared package man/ +
# NAMESPACE concurrently (race/corruption) and it is slow. Document once, offline.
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

# First month of the hay season: April in Arizona and California, May in the states listed, June elsewhere
SATES <- as.data.frame(terra::vect(file.path(study_environment$usaPolygons_archive,"USA_States.shp")))
april <- as.numeric(SATES[toupper(SATES$NAME) %in% toupper(c("Arizona", "California")),"STATEFP"])
may   <- as.numeric(SATES[toupper(SATES$NAME) %in% toupper(c("Kansas", "Kentucky", "Louisiana", "Mississippi", "Missouri", "Nevada", "New Mexico",
                                                             "North Carolina", "Oklahoma", "Pennsylvania", "South Carolina", "Tennessee", "Texas", "Utah", "Virginia")),"STATEFP"])

# County Aggregation
countySpatialWeights <- readRDS(study_environment$county_weights_file_path)
countySpatialWeights <- countySpatialWeights[commodity_code %in% c(107,332)]
countySpatialWeights <- countySpatialWeights[!gridNumber_prism %in% c(NA,Inf,-Inf,NaN)]
countySpatialWeights <- countySpatialWeights[
  , .(weight = sum(weight,na.rm=TRUE)),
  by=c("state_code","county_code","gridNumber_prism")
];gc()

countySpatialWeights[
  , county_fips := as.character(paste0(stringr::str_pad(as.numeric(as.character(state_code)), 2, pad = "0"),
                               stringr::str_pad(as.numeric(as.character(county_code)), 3, pad = "0")))]

if(Sys.getenv("SLURM_JOB_NAME") %in% "prism_wther1") {

  state_fips <- unique(as.data.table(tigris::fips_codes)[, .(state_code, state)])
  state_fips[, state_code := as.integer(state_code)]

  ARRAY <- unique(countySpatialWeights$state_code)
  ARRAY <- ARRAY[ARRAY %in% unique(readRDS("data/nass_hay_production.rds")$state_code)]
  ARRAY <- data.table::rbindlist(
    lapply(
      year_list,
      function(year){
        dir.create(file.path(study_environment$wd$prism_weather,year), showWarnings = FALSE)
        ARRAY <- data.frame(
          data.table::rbindlist(
            lapply(
              ARRAY,
              function(st){
                # year <- 2021 ; state <- 1
                ARRAY <- data.frame(year=year,state_code=st,state_ab=state_fips[match(st, state_code), state])
                ARRAY$name <- paste0("prism_",ARRAY$year,"_",ARRAY$state_ab,".rds")
                ARRAY$done <- ARRAY$name %in% list.files(path=file.path(study_environment$wd$prism_weather,year))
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

  ARRAY <- ARRAY[! name %in% basename(list.files(path=study_environment$wd$prism_weather, recursive = TRUE))]

  lapply(
    seq_len(nrow(ARRAY)),
    function(task){
      # ARRAY <- ARRAY[ARRAY$state_ab %in% "KS",]; task <- 1
      year <- ARRAY$year[task]
      state <- ARRAY$state_code[task]
      name <- ARRAY$name[task]
      fiplist <- unique(countySpatialWeights[state_code %in% state][["county_fips"]])

      if(! name %in% list.files(path=file.path(study_environment$wd$prism_weather,year))){
        tryCatch({
          cat(crayon::black("*** Cleaning",name,format(Sys.time())),fill=T)

          cells <- countySpatialWeights[state_code %in% state]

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

          # Weather by county and month
          res <- data.table::rbindlist(
            lapply(
              fiplist,
              function(fip){
                # fip <- fiplist[1]
                data <- as.data.frame(dplyr::inner_join(daily,cells[county_fips %in% fip],by="gridNumber_prism"))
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
                  warming_scenario = 0
                )
                return(data)
              }),fill = T)

          # Season so far = months added up; temperature and vapor pressure are averaged over the days
          sums  <- c("precipitation","freeze",names(res)[grepl("^exp[0-9]|^dday[0-9]",names(res))])
          means <- names(res)[grepl("^temperature|^vapor",names(res))]
          days  <- unique(daily[,c("date","period")])[, .(days = .N), by = "period"]
          res   <- merge(res[, lapply(.SD, sum), by = c("state_code","county_code","county_fips","period"), .SDcols = sums],
                         res[, lapply(.SD, mean), by = c("county_fips","period"), .SDcols = means], by = c("county_fips","period"))
          res   <- merge(res,days,by="period")
          setorder(res,county_fips,period)
          total <- copy(res)
          total[, (sums)  := lapply(.SD, cumsum), by = "county_fips", .SDcols = sums]
          total[, (means) := lapply(.SD, function(x) cumsum(x*days)/cumsum(days)), by = "county_fips", .SDcols = means]
          total[, period := 100 + period]
          full  <- total[, .SD[.N], by = "county_fips"][, period := 0]
          res   <- rbind(full,total,res,use.names = TRUE)[, days := NULL]
          res[, warming_scenario := 0]
          res[, commodity_year := year ]

          # saved under a temporary name first, so a job that is stopped never leaves half a file
          tmp <- tempfile("prism_",tmpdir=dirname(study_environment$wd$prism_weather))
          saveRDS(res, file = tmp)
          file.rename(tmp, file.path(study_environment$wd$prism_weather,year, name))

          rm(res,daily);gc()

        }, error=function(e){print(e)})
      }
      return(task)})
}

if(Sys.getenv("SLURM_JOB_NAME") %in% "prism_wther2") {

  source("scripts/helpers/check_state_files.R")


  dir.create(file.path("data/prism_weather"))

  counts <- lapply(
    list.files(study_environment$wd$prism_weather),
    function(year){
      tryCatch({

        df <- data.table::rbindlist(
          lapply(
            list.files(file.path(study_environment$wd$prism_weather,year),recursive = T,full.names = T),
            function(file){
              tryCatch({
                # file <- list.files(study_environment$wd$prism_weather,recursive = T,full.names = T)[1]
                data <- readRDS(file)
                data[,warming_scenario := NULL]
                return(data)
              }, error=function(e){NULL})
            }), fill = TRUE)

        saveRDS(df,file=file.path("data/prism_weather",paste0("prism_weather_",year,".rds")))
        print(paste(year,length(list.files(file.path(study_environment$wd$prism_weather,year))),"states"))

        return(df[!is.na(county_fips), .(year = year, n = uniqueN(county_fips)), by = "state_code"])

      }, error=function(e){NULL})
    })

  check_state_files(rbindlist(counts), study_environment$wd$prism_weather)

}



