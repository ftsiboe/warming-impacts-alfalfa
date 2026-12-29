#' Check that every year has every county
#'
#' The weather and climate jobs save one file per year and state, and skip what fails. A state
#' with fewer counties in one year than in the others is short: its file is deleted, so that
#' submitting the job again remakes it, and the script stops.
#'
#' @param counts Data table with year, state_code and n (counties in that year and state).
#' @param directory Scratch folder with one subfolder of state files per year.
#' @param years Years that must be complete.
#' @param n_states Number of states that must be there.
#' @export
check_state_files <- function(counts, directory, years = 1950:2024, n_states = 48){
  counts <- data.table::as.data.table(counts)
  full   <- expand.grid(year = years, state_code = unique(as.numeric(counts$state_code)))
  full$n <- counts$n[match(paste(full$year,full$state_code),paste(as.numeric(counts$year),as.numeric(counts$state_code)))]
  full$n <- ifelse(full$n %in% NA,0,full$n)
  short  <- full[full$n < ave(full$n,full$state_code,FUN=max),]

  if(nrow(short) > 0){
    fips  <- unique(as.data.frame(tigris::fips_codes)[c("state_code","state")])
    files <- paste0("prism_",short$year,"_",fips$state[match(short$state_code,as.numeric(fips$state_code))],".rds")
    unlink(file.path(directory,short$year,files))
    stop(length(files)," state files are short; submit the job again: ",paste(files,collapse=" "))
  }
  if(length(unique(full$state_code)) < n_states) stop("only ",length(unique(full$state_code))," states; submit the job again")
  print("every year has every county")
}
