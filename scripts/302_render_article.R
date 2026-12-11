# 302_render_article.R
# Knit the assembled article to Word AND HTML. The master
# narrative/article_warming_effects_alfalfa.Rmd pulls in sections/00..98 and reads
# article_objects.json for inline numbers; figures are pre-rendered into
# output/exhibits/ by 100_WarmingImpactsAlfalfa_exhibits.R. Knit from within NARRATIVE
# so child paths ("sections/.."), the object path ("article_objects.json"), and figure
# includes ("../output/exhibits/..") all resolve. Sourced after 301 by run_article.R.

# Allow standalone runs: load helper paths/constants if not already sourced.
if (!exists("NARRATIVE")) source(file.path("scripts", "300_article_helpers.R"))

master <- file.path(NARRATIVE, "article_warming_effects_alfalfa.Rmd")

rmarkdown::render(
  input         = master,
  output_format = "word_document",
  output_file   = "article_warming_effects_alfalfa.docx",
  knit_root_dir = normalizePath(NARRATIVE),
  quiet         = TRUE)

rmarkdown::render(
  input         = master,
  output_format = "html_document",
  output_file   = "article_warming_effects_alfalfa.html",
  knit_root_dir = normalizePath(NARRATIVE),
  quiet         = TRUE)

message("302_render_article: wrote ",
        file.path(NARRATIVE, "article_warming_effects_alfalfa.{docx,html}"))

## --- Blinded manuscript for double-blind review (BLIND_PDF in run_article.R) ------
# Same manuscript without the author block and the Acknowledgment (ARTICLE_BLIND=TRUE;
# see the master Rmd), knit to Word, then converted to PDF. Conversion uses Word itself on
# Windows (document properties stripped, so the PDF carries no author name), else
# LibreOffice. Self-citations stay, in the third person. Copied into SUBMISSION_DIR
# (run_article.R) under the submission's file names. Mirrors changing-coverage-bands/302.
docx_to_pdf <- function(docx) {
  docx <- normalizePath(docx); pdf <- sub("[.]docx$", ".pdf", docx)
  if (file.exists(pdf)) unlink(pdf)
  if (.Platform$OS.type == "windows") {
    ps <- tempfile(fileext = ".ps1"); q <- function(x) gsub("'", "''", x)
    writeLines(c("$ErrorActionPreference = 'Stop'",
                 sprintf("$src = '%s'; $dst = '%s'", q(docx), q(pdf)),
                 "$w = New-Object -ComObject Word.Application; $w.Visible = $false; $w.DisplayAlerts = 0",
                 "try {",
                 "  $d = $w.Documents.Open($src, $false, $true)",
                 "  $d.RemoveDocumentInformation(99)",
                 "  $d.ExportAsFixedFormat($dst, 17, $false, 0, 0, 0, 0, 0, $false)",
                 "  $d.Close(0)",
                 "} finally { $w.Quit() }"), ps)
    out <- suppressWarnings(system2("powershell", c("-NoProfile", "-ExecutionPolicy", "Bypass",
                                                    "-File", shQuote(ps)), stdout = TRUE, stderr = TRUE))
    if (!file.exists(pdf)) message("302: Word conversion failed: ", paste(out, collapse = " "))
  }
  if (!file.exists(pdf)) {
    so <- Sys.which(c("soffice", "libreoffice")); so <- so[nzchar(so)]
    if (!length(so)) so <- Filter(file.exists, c("C:/Program Files/LibreOffice/program/soffice.exe",
                                               "/Applications/LibreOffice.app/Contents/MacOS/soffice"))
    if (length(so)) system2(so[[1]], c("--headless", "--convert-to", "pdf", "--outdir",
                                       shQuote(dirname(docx)), shQuote(docx)), stdout = FALSE, stderr = FALSE)
  }
  if (file.exists(pdf)) message("302: wrote ", basename(pdf))
  else warning("302: no PDF written for ", basename(docx), " (needs Microsoft Word or LibreOffice).",
               call. = FALSE)
  invisible(pdf)
}

if (isTRUE(get0("BLIND_PDF", ifnotfound = FALSE))) {
  Sys.setenv(ARTICLE_BLIND = "TRUE")
  blind <- tryCatch(rmarkdown::render(master, output_format = "word_document",
                                      output_file = "article_warming_effects_alfalfa_blinded.docx",
                                      knit_root_dir = normalizePath(NARRATIVE), quiet = TRUE),
                    finally = Sys.setenv(ARTICLE_BLIND = "FALSE"))
  blind_pdf <- docx_to_pdf(blind)
  sub_dir <- get0("SUBMISSION_DIR", ifnotfound = "")
  if (nzchar(sub_dir)) {
    dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
    stem <- file.path(sub_dir, get0("SUBMISSION_STEM", ifnotfound = "warming_impacts_alfalfa_MS"))
    file.copy(blind, paste0(stem, ".docx"), overwrite = TRUE)
    if (file.exists(blind_pdf)) file.copy(blind_pdf, paste0(stem, ".pdf"), overwrite = TRUE)
    message("302: copied the blinded manuscript to ", stem, ".{docx,pdf}")
  }
}
