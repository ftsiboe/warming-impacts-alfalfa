# run_article.R
# Build the alfalfa warming-effects journal article (narrative) end to end.
# Run with the working directory = the repository ROOT.
#
# Set a toggle to TRUE to re-run that analysis script first; with all FALSE it only computes
# the inline numbers (article_objects.json) and knits the document from the saved outputs.
rm(list = ls(all = TRUE)); gc()

BLIND_PDF       <- TRUE  # also knit narrative/*_blinded.{docx,pdf}: no author block or Acknowledgment
SUBMISSION_DIR  <- file.path("submissions", "001-ajae", "r0")     # "" to skip the copy
SUBMISSION_STEM <- "warming_impacts_alfalfa_ajae_r0_MS"

# Analysis scripts to re-run, in this order (each needs the ones above it to be up to date)
RUN_004 <- FALSE  # national knots
RUN_005 <- FALSE  # cluster knots
RUN_006 <- FALSE  # yield models, warming impacts, bootstrap (about an hour)
RUN_007 <- FALSE  # availability and associations, baseline
RUN_008 <- FALSE  # summaries
RUN_009 <- FALSE  # availability and cattle (about 2 hours)
RUN_100 <- FALSE  # figures and tables
RUN_101 <- FALSE  # cattle exposure, Figure 6 (after 100)
RUN_010 <- FALSE  # constraint checks, Table S1 and Figure S3 (after 008; about an hour)

S <- "scripts"
run <- c("004_WarmingImpactsAlfalfa_knots.R"                = RUN_004,
         "005_WarmingImpactsAlfalfa_knots_cluster.R"        = RUN_005,
         "006_WarmingImpactsAlfalfa_boots_cluster.R"        = RUN_006,
         "007_WarmingImpactsAlfalfa_availability_associations.R" = RUN_007,
         "008_WarmingImpactsAlfalfa_summary.R"              = RUN_008,
         "009_WarmingImpactsAlfalfa_availability_warming.R" = RUN_009,
         "100_WarmingImpactsAlfalfa_exhibits.R"             = RUN_100,
         "101_WarmingImpactsAlfalfa_cattle_exposure.R"      = RUN_101,
         "010_WarmingImpactsAlfalfa_constraint_checks.R"    = RUN_010)
# each in its own R process: they clear the workspace and load packages that clash with flextable
for(script in names(run)[run]){
  message("Running ", script, " ", format(Sys.time()))
  if(system2(file.path(R.home("bin"), "Rscript"), shQuote(file.path(S, script))) != 0) stop(script, " failed", call. = FALSE)
}

source(file.path(S, "300_article_helpers.R"))   # paths, constants, formatting helpers
source(file.path(S, "301_article_objects.R"))   # -> narrative/article_objects.json
source(file.path(S, "302_render_article.R"))    # knit the .docx and .html
source(file.path(S, "303_submission_files.R"))  # manuscript, cover letter and title page for submission

message("Done. See narrative/article_warming_effects_alfalfa.docx / .html")
