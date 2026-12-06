# Shared helpers for the report: everything is read from ../results
res <- function(...) file.path("..", "results", ...)
read_res <- function(...) {
  p <- res(...)
  if (!file.exists(p)) return(NULL)
  if (grepl("\\.gz$", p)) data.table::fread(p, data.frame = TRUE) else utils::read.csv(p, check.names = FALSE)
}
# figures live in ../results; copy them next to the pages so the site is self-contained
fig <- function(...) {
  src <- res(...)
  dst <- file.path("figs", gsub("/", "_", file.path(...)))
  dir.create("figs", showWarnings = FALSE)
  if (file.exists(src)) file.copy(src, dst, overwrite = TRUE)
  knitr::include_graphics(dst)
}
tab <- function(x, ...) if (is.null(x)) cat("_Результаты ещё не посчитаны._") else knitr::kable(x, ...)
fmt <- function(x, d = 0) format(round(x, d), big.mark = " ", nsmall = d)
