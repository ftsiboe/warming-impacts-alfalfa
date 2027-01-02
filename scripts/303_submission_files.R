# 303_submission_files.R
# Build the submission files in SUBMISSION_DIR. Sourced last by run_article.R, or run on its own
# from the repository ROOT after the article has been rendered.
#   ..._MS.docx / .pdf            blinded manuscript (copied from narrative/)
#   ..._cover_letter.docx / .pdf  from source/cover_letter.md
#   ..._title_page.docx / .pdf    from source/title_page.md
# Edit the two .md files (the cover letter's date is its first line), then run this script.
# PDFs are made with Word on Windows (document properties removed, so no author name is stored),
# else with LibreOffice. A PDF that cannot be made is listed at the end, to save by hand from Word
# (File > Save As > PDF > Options > untick "Document properties").
if (!exists("SUBMISSION_DIR"))  SUBMISSION_DIR  <- file.path("submissions", "001-ajae", "r0")
if (!exists("SUBMISSION_STEM")) SUBMISSION_STEM <- "warming_impacts_alfalfa_ajae_r0_MS"
stem  <- file.path(SUBMISSION_DIR, sub("_MS$", "", SUBMISSION_STEM))
blind <- file.path("narrative", "article_warming_effects_alfalfa_blinded.docx")
if (!file.exists(blind)) stop("303: render the article first (run_article.R with BLIND_PDF <- TRUE)", call. = FALSE)

#-----------------------------------------------
# Word files                                 ####
invisible(file.copy(blind, paste0(stem, "_MS.docx"), overwrite = TRUE))
for (part in c("cover_letter", "title_page")) {
  system2(rmarkdown::pandoc_exec(),
          c(shQuote(file.path(SUBMISSION_DIR, "source", paste0(part, ".md"))),
            paste0("--reference-doc=", shQuote(file.path(SUBMISSION_DIR, "source", "reference_letter.docx"))),
            "-o", shQuote(paste0(stem, "_", part, ".docx"))))
}

#-----------------------------------------------
# PDFs                                       ####
# Word converts a copy in the temporary folder, not the file in the synced project folder, and every
# step is written to pdf_log.txt in SUBMISSION_DIR, so a failure names the step and Word's message.
pdf_log <- file.path(normalizePath(SUBMISSION_DIR), "pdf_log.txt")
writeLines(paste("303 PDF log,", format(Sys.time())), pdf_log)
docx_to_pdf <- function(docx) {
  docx <- normalizePath(docx); pdf <- sub("[.]docx$", ".pdf", docx)
  if (file.exists(pdf)) unlink(pdf)
  tmp_docx <- file.path(tempdir(), basename(docx)); tmp_pdf <- sub("[.]docx$", ".pdf", tmp_docx)
  file.copy(docx, tmp_docx, overwrite = TRUE); if (file.exists(tmp_pdf)) unlink(tmp_pdf)
  cat("\n", basename(docx), "\n", sep = "", file = pdf_log, append = TRUE)
  if (.Platform$OS.type == "windows") {
    ps <- tempfile(fileext = ".ps1"); q <- function(x) gsub("'", "''", normalizePath(x, mustWork = FALSE))
    writeLines(c(
      sprintf("$src = '%s'; $dst = '%s'; $log = '%s'", q(tmp_docx), q(tmp_pdf), q(pdf_log)),
      "function Step($name, $block) { try { & $block; Add-Content $log \"  ${name}: ok\"; return $true } catch { Add-Content $log \"  ${name}: FAILED - $($_.Exception.Message)\"; return $false } }",
      "$w = New-Object -ComObject Word.Application; $w.Visible = $false; $w.DisplayAlerts = 0",
      "try {",
      "  $script:d = $null",
      "  if (Step 'open' { $script:d = $w.Documents.Open($src, $false, $true) }) {",
      "    Step 'remove document properties' { $script:d.RemoveDocumentInformation(99) } | Out-Null",
      "    if (-not (Step 'export to PDF' { $script:d.ExportAsFixedFormat($dst, 17, $false, 0, 0, 1, 1, 0, $false) })) {",
      "      Step 'save as PDF' { $script:d.SaveAs2($dst, 17) } | Out-Null",
      "    }",
      "    Step 'close' { $script:d.Close(0) } | Out-Null",
      "  }",
      "} finally { $w.Quit() }"), ps)
    out <- suppressWarnings(system2("powershell", c("-NoProfile", "-ExecutionPolicy", "Bypass", "-File", shQuote(ps)),
                                    stdout = TRUE, stderr = TRUE))
    if (length(out)) cat("  powershell: ", paste(out, collapse = " | "), "\n", sep = "", file = pdf_log, append = TRUE)
  }
  if (!file.exists(tmp_pdf)) {
    so <- Sys.which(c("soffice", "libreoffice")); so <- so[nzchar(so)]
    if (!length(so)) so <- Filter(file.exists, "C:/Program Files/LibreOffice/program/soffice.exe")
    # LibreOffice sets equations badly, so it is used for the two letters only
    if (length(so) && !grepl("_MS[.]docx$", docx))
      try(suppressWarnings(system2(so[[1]], c("--headless", "--convert-to", "pdf", "--outdir", shQuote(tempdir()), shQuote(tmp_docx)),
                                   stdout = FALSE, stderr = FALSE)), silent = TRUE)
  }
  if (file.exists(tmp_pdf)) file.copy(tmp_pdf, pdf, overwrite = TRUE)
  cat("  result: ", if (file.exists(pdf)) "PDF written" else "NO PDF", "\n", sep = "", file = pdf_log, append = TRUE)
  file.exists(pdf)
}
parts <- c("MS", "cover_letter", "title_page")
made  <- vapply(parts, function(part) docx_to_pdf(paste0(stem, "_", part, ".docx")), logical(1))

#-----------------------------------------------
# Report                                     ####
message("303: submission files in ", SUBMISSION_DIR)
for (f in list.files(SUBMISSION_DIR, pattern = "[.](docx|pdf)$")) message("  ", f)
if (any(!made)) warning("303: no PDF for ", paste(parts[!made], collapse = ", "), "; see ", pdf_log,
                        ", or save from Word by hand (untick \"Document properties\")", call. = FALSE)
