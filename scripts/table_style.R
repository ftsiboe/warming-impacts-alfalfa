#----------------------------------------
# Manuscript table style              ####
# Journal-style tables for the Word manuscript, adapted from ob3-risk-reduction-efficiency
# (scripts/table_style.R): flextable, Times New Roman, bold header, left label column,
# right-aligned values, and the three horizontal rules journals use (heavier rule above
# the header, light rule under it, heavier rule under the last row; no vertical lines).
# Sourced by the setup chunk of narrative/article_warming_effects_alfalfa.Rmd and used
# in sections/98_tables_and_figures.Rmd in place of knitr::kable().
library(flextable)
set_flextable_defaults(font.family = "Times New Roman")

# measure: text width of the page in inches (6.5 portrait, 9 landscape); first_col: share of it
# given to the label column. With both set, widths are fixed to the measure; otherwise autofit.
ft_tab <- function(d, size = 9, measure = NULL, first_col = NULL) {
  d <- as.data.frame(d, stringsAsFactors = FALSE)
  d <- d[, setdiff(names(d), "_row"), drop = FALSE]          # jsonlite row-name column, if any
  # flextable needs non-empty, unique column keys; keep the printed labels separately
  labels <- names(d)
  keys   <- make.unique(ifelse(trimws(labels) == "", "label", make.names(labels)))
  names(d) <- keys
  # Years print as typed, not as "2,026"
  for (cc in keys[grepl("(^|[^a-z])(year|yr)([^a-z]|$)", labels, ignore.case = TRUE)])
    if (is.numeric(d[[cc]])) d[[cc]] <- formatC(as.integer(d[[cc]]), format = "d")
  ft <- flextable(d, col_keys = keys)
  ft <- set_header_labels(ft, values = stats::setNames(as.list(labels), keys))
  # Numeric columns print at the precision their values carry (at most 3 decimals); thousands print whole
  for (cc in keys[sapply(d, is.numeric)]) {
    x  <- d[[cc]][is.finite(d[[cc]])]
    nd <- if (length(x)) max(nchar(sub("^[^.]*\\.?", "", sub("0+$", "", formatC(x, format = "f", digits = 3))))) else 0
    ft <- colformat_double(ft, j = cc, big.mark = ",",
                           digits = if (max(abs(d[[cc]]), na.rm = TRUE) >= 1000) 0 else nd, na_str = "")
  }
  ft <- bold(ft, part = "header")
  ft <- align(ft, j = 1, align = "left", part = "all")
  if (ncol(d) > 1) ft <- align(ft, j = 2:ncol(d), align = "right", part = "all")
  txt <- which(sapply(d, function(v) is.character(v) && any(grepl("[A-Za-z]", v))))
  if (length(txt)) ft <- align(ft, j = txt, align = "left", part = "all")
  ft <- valign(ft, valign = "bottom", part = "header")
  ft <- padding(ft, padding.top = 1, padding.bottom = 1, part = "all")
  ft <- line_spacing(ft, space = 1, part = "all")
  ft <- fontsize(ft, size = size, part = "all")
  # The journal rules: no inner or vertical lines; top, under-header and bottom rules only
  ft <- border_remove(ft)
  heavy <- officer::fp_border(color = "black", width = 1.5)
  light <- officer::fp_border(color = "black", width = 0.75)
  ft <- hline_top(ft, border = heavy, part = "header")
  ft <- hline_bottom(ft, border = light, part = "header")
  ft <- hline_bottom(ft, border = heavy, part = "body")
  ft <- hrule(ft, rule = "auto", part = "all")
  if (!is.null(measure) && !is.null(first_col) && ncol(d) > 1) {
    ft <- width(ft, j = seq_len(ncol(d)),
                width = c(first_col, rep((1 - first_col) / (ncol(d) - 1), ncol(d) - 1)) * measure)
    ft <- set_table_properties(ft, layout = "fixed")
  } else {
    ft <- set_table_properties(ft, layout = "autofit", width = 1)
  }
  ft
}
