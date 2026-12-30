# Compare the fast 002 and 003 with state files the current run has already made.
# Works in its own scratch folder (warming-fast) and only reads the current run's files.
rm(list=ls(all=TRUE));library(data.table)

study_environment <- readRDS("data/study_environment.rds")
current <- study_environment$wd
scratch <- file.path(dirname(dirname(current$prism_weather)),"warming-fast")
fast    <- list(prism_weather=file.path(scratch,"prism_weather"),prism_climate=file.path(scratch,"prism_climate"))
invisible(lapply(fast, dir.create, recursive = TRUE, showWarnings = FALSE))

specs <- data.frame(script=c("002_WarmingImpactsAlfalfa_data_prism_weather.R","003_WarmingImpactsAlfalfa_data_prism_climate.R"),
                    folder=c("prism_weather","prism_climate"),job=c("prism_wther1","prism_climate1"))
for(i in 1:nrow(specs)){
  # i <- 1
  # smallest and largest finished state (files saved in the last 10 minutes may be incomplete)
  files <- file.info(list.files(current[[specs$folder[i]]],pattern="rds$",recursive=TRUE,full.names=TRUE))
  files <- files[files$size > 5000 & difftime(Sys.time(),files$mtime,units="mins") > 10,]
  files <- unique(rownames(files)[c(which.min(files$size),which.max(files$size))])

  for(file in files){
    # file <- files[1]
    new <- file.path(fast[[specs$folder[i]]],basename(dirname(file)),basename(file))
    if(file.exists(new)) file.remove(new)

    # the fast script, sent to the test folder and limited to this one file
    script <- readLines(file.path("scripts/fast",specs$script[i]))
    script <- sub('^study_environment <- readRDS.*$',paste0('study_environment <- readRDS("data/study_environment.rds");study_environment$wd <- list(prism_weather="',
                                                            fast$prism_weather,'",prism_climate="',fast$prism_climate,'")'),script)
    script <- sub('^  # ARRAY <- ARRAY\\[state_ab.*$',paste0('  ARRAY <- ARRAY[name %in% "',basename(file),'"]'),script)
    tmp <- tempfile(fileext=".R"); writeLines(script,tmp)
    time <- system.time(system2(file.path(R.home("bin"),"Rscript"),tmp,
                                env=c(paste0("SLURM_JOB_NAME=",specs$job[i]),"SLURM_ARRAY_TASK_ID=")))[["elapsed"]]
    if(!file.exists(new)){ cat("RESULT",specs$folder[i],basename(file),"was not made\n"); next }

    old  <- as.data.table(readRDS(file)); new <- as.data.table(readRDS(new))
    vars <- names(old)[grepl("^dday[0-9]",names(old))]
    if(i == 1) vars <- c("precipitation","freeze",names(old)[grepl("^exp[0-9]",names(old))],vars)
    old[, warming_scenario := as.numeric(as.character(warming_scenario))]
    keys <- c("county_fips","period","warming_scenario")
    old  <- old[period > 100, lapply(.SD, sum), by = keys, .SDcols = vars]
    new  <- new[period > 100, lapply(.SD, sum), by = keys, .SDcols = vars]
    both <- merge(old,new,by=keys)
    gap  <- max(sapply(vars,function(v) max(abs(both[[paste0(v,".x")]] - both[[paste0(v,".y")]]))))
    cat("RESULT",specs$folder[i],basename(file),"|",uniqueN(old$county_fips),"counties |",round(time/60,1),"minutes | rows",
        nrow(old),nrow(new),nrow(both),"| largest gap",signif(gap,3),"\n")
  }
}
