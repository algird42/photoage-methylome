# Download helpers --------------------------------------------------------
#
# GSE51954 has no IDATs on GEO (GSE51954_RAW.tar holds only 450K platform
# files), so the pipeline starts from the non-normalized beta matrix.

geo_series_url <- function(gse) {
  stub <- sub("\\d{1,3}$", "nnn", gse)
  sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s", stub, gse)
}

# Download GEO files only if missing; returns local paths (for format = "file").
download_geo_files <- function(gse, dest = file.path("data/raw", gse),
                               files = c(beta = "suppl/%s_Beta_values_non-normalized.txt.gz")) {
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  out <- character()
  for (nm in names(files)) {
    rel <- sprintf(files[[nm]], gse)
    path <- file.path(dest, basename(rel))
    if (!file.exists(path)) {
      utils::download.file(file.path(geo_series_url(gse), rel), path, mode = "wb")
    }
    out[[nm]] <- path
  }
  out
}

# Sample metadata lives in the series-matrix header; the full file (~300 MB)
# repeats the beta values, so only the header is streamed and kept.
download_series_header <- function(gse, dest = file.path("data/raw", gse)) {
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dest, sprintf("%s_series_matrix_header.txt", gse))
  if (!file.exists(path)) {
    url <- sprintf("%s/matrix/%s_series_matrix.txt.gz", geo_series_url(gse), gse)
    con <- gzcon(url(url, "rb"))
    on.exit(close(con))
    lines <- character()
    repeat {
      chunk <- readLines(con, n = 50)
      if (!length(chunk)) break
      stop_at <- grep("^!series_matrix_table_begin", chunk)
      if (length(stop_at)) { lines <- c(lines, chunk[seq_len(stop_at[1])]); break }
      lines <- c(lines, chunk)
    }
    writeLines(lines, path)
  }
  path
}
