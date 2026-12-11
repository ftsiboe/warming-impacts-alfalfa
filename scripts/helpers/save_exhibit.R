#' Save an exhibit at the manuscript resolution and shrink the PNG
#'
#' Every figure in 100_WarmingImpactsAlfalfa_exhibits.R and 010_..._cattle_exposure.R
#' is written through save_exhibit() instead of ggplot2::ggsave(), so the resolution is
#' set in ONE place and the files embedded in the Word/HTML manuscript stay small.
#'
#' - Resolution: EXHIBIT_DPI (default 300, the usual standard for review copies). Set the
#'   environment variable EXHIBIT_DPI=600 before running 100/010 if a production stage asks
#'   for high-resolution files. Any dpi passed by the caller is ignored.
#' - Size: PNGs are then palette-compressed with pngquant (libimagequant) when it is on the
#'   PATH (free, https://pngquant.org). Tested on Figure 4: the images in the .docx fall from
#'   29 MB (600 dpi) to 18 MB (300 dpi) to 6.6 MB (300 dpi + pngquant), and the gradient
#'   legends stay smooth. Without pngquant the plain 300 dpi PNG is kept; nothing fails.
#'   Set EXHIBIT_PNGQUANT=FALSE to skip the compression.
#'
#' @param filename Output path (as ggsave).
#' @param plot     Plot or grob (as ggsave).
#' @param ...      Passed to ggplot2::ggsave (width, height, units, bg, ...).
#' @param dpi      Ignored; the resolution is EXHIBIT_DPI.
save_exhibit <- function(filename, plot = ggplot2::last_plot(), ..., dpi = NULL) {
  res <- as.numeric(Sys.getenv("EXHIBIT_DPI", "300"))
  ggplot2::ggsave(filename, plot, ..., dpi = res)
  if (grepl("[.]png$", filename, ignore.case = TRUE)) compress_png(filename)
  invisible(filename)
}

#' Palette-compress a PNG in place with pngquant, if available.
#' --skip-if-larger keeps the original when quantizing would not help; quality 70-95
#' lets pngquant refuse (and keep the original) when 256 colours would visibly degrade it.
compress_png <- function(file) {
  if (!isTRUE(as.logical(Sys.getenv("EXHIBIT_PNGQUANT", "TRUE")))) return(invisible(FALSE))
  pq <- Sys.which("pngquant")
  if (!nzchar(pq)) {
    if (is.null(getOption("save_exhibit.warned"))) {
      message("save_exhibit: pngquant not found on PATH; keeping uncompressed PNGs ",
              "(install from https://pngquant.org to shrink them ~3x).")
      options(save_exhibit.warned = TRUE)
    }
    return(invisible(FALSE))
  }
  before <- file.size(file)
  st <- suppressWarnings(system2(pq, c("--force", "--skip-if-larger", "--quality=70-95",
                                       "--speed=1", "--ext", ".png", shQuote(file)),
                                 stdout = FALSE, stderr = FALSE))
  # exit 98/99 = skipped (larger, or below quality floor): original kept, which is fine
  if (!st %in% c(0, 98, 99)) message("save_exhibit: pngquant failed on ", basename(file), " (status ", st, ")")
  invisible(file.size(file) < before)
}
