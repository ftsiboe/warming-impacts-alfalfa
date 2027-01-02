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

# Two fixes to the .docx that pandoc cannot do:
#  1. landscape figures at their full width (inches); pandoc caps every image at 6.5
#  2. \newpage sits in a paragraph of its own, which leaves a blank page when the page before
#     it is full; start the next paragraph on a new page instead
fix_docx <- function(docx) {
  docx <- normalizePath(docx); tmp <- tempfile("docx"); dir.create(tmp)
  utils::unzip(docx, exdir = tmp)
  f <- file.path(tmp, "word", "document.xml"); x <- xml2::read_xml(f); ns <- xml2::xml_ns(x)

  figs <- c("Figure 3" = 8.4, "Figure 4" = 7.9)
  for (nm in names(figs)) {
    node <- xml2::xml_find_first(x, sprintf("//*[local-name()='inline'][*[local-name()='docPr' and @descr='%s']]", nm))
    ext  <- xml2::xml_find_all(node, ".//*[local-name()='extent' or (local-name()='ext' and @cx)]")
    size <- as.numeric(xml2::xml_attrs(ext[[1]])[c("cx","cy")])
    size <- format(round(size*figs[[nm]]*914400/size[1]), scientific = FALSE, trim = TRUE)
    xml2::xml_set_attr(ext, "cx", size[1]); xml2::xml_set_attr(ext, "cy", size[2])
  }

  breaks <- xml2::xml_find_all(x, "//w:body/w:p[count(w:r)=1 and w:r/w:br[@w:type='page'] and not(.//w:t) and not(.//w:drawing)]", ns)
  for (b in breaks) {
    ppr <- xml2::xml_find_first(b, "following-sibling::*[1][self::w:p]/w:pPr[w:pStyle and not(w:sectPr)]", ns)
    if (is.na(ppr)) next
    xml2::xml_add_child(ppr, "w:pageBreakBefore", .where = 1)   # right after the paragraph style
    xml2::xml_remove(b)
  }

  xml2::write_xml(x, f); out <- tempfile(fileext = ".docx")
  # files only, [Content_Types].xml first: Word reports a package with folder entries as corrupted
  # when it is opened by a script (303), although it opens by hand
  parts <- list.files(tmp, recursive = TRUE, all.files = TRUE)
  parts <- c("[Content_Types].xml", setdiff(parts, "[Content_Types].xml"))
  zip::zip(out, files = parts, root = tmp, mode = "mirror", include_directories = FALSE)
  # the synced project folder can hold a freshly written file for a few seconds; try for a minute
  ok <- FALSE
  for (i in 1:30) { ok <- suppressWarnings(file.copy(out, docx, overwrite = TRUE)); if (ok) break; Sys.sleep(2) }
  if (!ok) stop("302: could not write ", docx, " (close it in Word, or wait for the folder to finish syncing)", call. = FALSE)
}

rmarkdown::render(
  input         = master,
  output_format = "word_document",
  output_file   = "article_warming_effects_alfalfa.docx",
  knit_root_dir = normalizePath(NARRATIVE),
  quiet         = TRUE)
fix_docx(file.path(NARRATIVE, "article_warming_effects_alfalfa.docx"))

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
# (run_article.R) under the submission's file names.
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
  fix_docx(blind)
  blind_pdf <- docx_to_pdf(blind)
  sub_dir <- get0("SUBMISSION_DIR", ifnotfound = "")
  if (nzchar(sub_dir)) {
    dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
    stem <- file.path(sub_dir, get0("SUBMISSION_STEM", ifnotfound = "warming_impacts_alfalfa_MS"))
    file.copy(blind, paste0(stem, ".docx"), overwrite = TRUE)
    if (file.exists(blind_pdf)) {
      file.copy(blind_pdf, paste0(stem, ".pdf"), overwrite = TRUE)
    } else if (file.exists(paste0(stem, ".pdf"))) {      # never leave an older PDF beside a new .docx
      file.rename(paste0(stem, ".pdf"), paste0(stem, "_OUTDATED.pdf"))
      warning("302: the PDF was not updated; the old one is now ", basename(stem), "_OUTDATED.pdf", call. = FALSE)
    }
    message("302: copied the blinded manuscript to ", stem, ".{docx,pdf}")
  }
}
