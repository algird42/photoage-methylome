# Download helpers --------------------------------------------------------
#
# GSE51954 has no IDATs on GEO (GSE51954_RAW.tar holds only 450K platform
# files), so the pipeline starts from the non-normalized beta matrix.
#
# Every download goes to "<file>.part" and is renamed only after it passes
# check_file(); an existing file is re-checked before it is reused, and a file
# that fails is deleted and downloaded again. Known MD5 sums of the raw data
# are kept in config/checksums.md5 (md5sum format, paths relative to the repo).

geo_series_url <- function(gse) {
  stub <- sub("\\d{1,3}$", "nnn", gse)
  sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s", stub, gse)
}

# Expected MD5 sums: named character vector, names = paths as written in the file
read_checksums <- function(file = "config/checksums.md5") {
  if (!file.exists(file)) return(character())
  x <- readLines(file, warn = FALSE)
  x <- x[nzchar(x)]
  stats::setNames(sub("\\s.*$", "", x), sub("^\\S+\\s+\\*?", "", x))
}

# Full read of a gzip stream; FALSE if it is truncated or corrupt. Uses `gzip -t`;
# without gzip, R's gzfile() returns truncated data silently, so the fallback
# compares the decompressed size with the ISIZE trailer (single-member gzip).
gzip_ok <- function(path) {
  gz <- Sys.which("gzip")
  if (nzchar(gz)) {
    return(suppressWarnings(system2(gz, c("-t", shQuote(path)), stdout = FALSE, stderr = FALSE)) == 0)
  }
  n <- file.size(path)
  if (n < 18) return(FALSE)
  con <- file(path, "rb")
  magic <- readBin(con, "raw", 2)
  seek(con, n - 4)
  isize <- readBin(con, "integer", 1, size = 4, endian = "little")
  close(con)
  if (!identical(magic, as.raw(c(0x1f, 0x8b)))) return(FALSE)
  total <- tryCatch({
    con <- gzfile(path, "rb")
    on.exit(close(con))
    t <- 0
    repeat { r <- readBin(con, "raw", 1e7); if (!length(r)) break; t <- t + length(r) }
    t
  }, warning = function(w) NA, error = function(e) NA)
  !is.na(total) && (total %% 2^32) == (if (isize < 0) isize + 2^32 else isize)
}

# Returns "" if the file is usable, otherwise the reason it is not
check_file <- function(path, md5 = NA_character_, size = NA_real_, gz = grepl("\\.gz$", path)) {
  if (!file.exists(path)) return("missing")
  n <- file.size(path)
  if (is.na(n) || n == 0) return("empty")
  if (!is.na(size) && n != size) return(sprintf("size %s, expected %s", n, size))
  if (!is.na(md5)) {
    if (unname(tools::md5sum(path)) != md5) return("MD5 mismatch")
  } else if (gz && !gzip_ok(path)) {
    return("gzip stream is truncated or corrupt")
  }
  ""
}

# Remote size from Content-Length; NA when the server does not report it
remote_size <- function(url) {
  h <- tryCatch(curlGetHeaders(url), error = function(e) character())
  cl <- grep("^content-length:", h, ignore.case = TRUE, value = TRUE)
  if (!length(cl)) return(NA_real_)
  as.numeric(trimws(sub("^[^:]*:", "", cl[length(cl)])))
}

# Download url to path unless a valid copy is already there.
# downloader(url, destfile) is replaceable for tests (no network).
safe_download <- function(url, path, md5 = NA_character_, size = NULL,
                          downloader = function(url, destfile) utils::download.file(url, destfile, mode = "wb", quiet = TRUE)) {
  if (file.exists(path)) {
    why <- check_file(path, md5)
    if (!nzchar(why)) return(path)
    message(sprintf("%s: %s; downloading again", basename(path), why))
    unlink(path)
  }
  if (is.null(size)) size <- if (is.na(md5)) remote_size(url) else NA_real_
  part <- paste0(path, ".part")
  unlink(part)
  on.exit(unlink(part), add = TRUE)
  downloader(url, part)
  why <- check_file(part, md5, size, gz = grepl("\\.gz$", path))
  if (nzchar(why)) stop(sprintf("download of %s failed the check: %s", basename(path), why), call. = FALSE)
  if (!file.rename(part, path)) stop("could not move ", part, " to ", path, call. = FALSE)
  path
}

# Download GEO files only if missing or broken; returns local paths (for format = "file").
download_geo_files <- function(gse, dest = file.path("data/raw", gse),
                               files = c(beta = "suppl/%s_Beta_values_non-normalized.txt.gz"),
                               checksums = read_checksums(), ...) {
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  out <- character()
  for (nm in names(files)) {
    rel <- sprintf(files[[nm]], gse)
    path <- file.path(dest, basename(rel))
    md5 <- if (path %in% names(checksums)) checksums[[path]] else NA_character_
    out[[nm]] <- safe_download(file.path(geo_series_url(gse), rel), path, md5 = md5, ...)
  }
  out
}

# Sample metadata lives in the series-matrix header; the full file (~300 MB)
# repeats the beta values, so only the header is streamed and kept. The header
# is accepted only if it reached the start of the data table.
download_series_header <- function(gse, dest = file.path("data/raw", gse)) {
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dest, sprintf("%s_series_matrix_header.txt", gse))
  complete <- function(p) file.exists(p) && any(grepl("^!series_matrix_table_begin", readLines(p, warn = FALSE)))
  if (file.exists(path) && !complete(path)) {
    message(basename(path), ": incomplete; downloading again")
    unlink(path)
  }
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
    part <- paste0(path, ".part")
    writeLines(lines, part)
    if (!complete(part)) { unlink(part); stop(basename(path), ": header ended before the data table") }
    file.rename(part, path)
  }
  path
}

# Check all raw data listed in config/checksums.md5 (including the replication
# cohorts, which are downloaded by hand, see README). Returns a data frame.
verify_raw_data <- function(checksums = read_checksums()) {
  res <- vapply(names(checksums), function(p) check_file(p, checksums[[p]]), "")
  out <- data.frame(file = names(checksums), status = ifelse(nzchar(res), res, "ok"), row.names = NULL)
  bad <- out[out$status != "ok", ]
  message(sprintf("%d files checked, %d with problems", nrow(out), nrow(bad)))
  if (nrow(bad)) print(bad, row.names = FALSE)
  invisible(out)
}
