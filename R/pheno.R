# Build a tidy phenotype table from a GEO series-matrix header -------------

parse_series_header <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- grep("^!Sample_", lines, value = TRUE)
  split <- strsplit(lines, "\t", fixed = TRUE)
  keys <- vapply(split, `[[`, "", 1)
  vals <- lapply(split, function(x) gsub('^"|"$', "", x[-1]))
  list(keys = keys, vals = vals)
}

build_pheno <- function(header_path) {
  h <- parse_series_header(header_path)
  get1 <- function(k) h$vals[[match(k, h$keys)]]
  pheno <- data.frame(
    gsm = get1("!Sample_geo_accession"),
    title = get1("!Sample_title"),
    sentrix = get1("!Sample_description"),
    stringsAsFactors = FALSE
  )
  # every "key: value" characteristic becomes a column
  for (v in h$vals[h$keys == "!Sample_characteristics_ch1"]) {
    key <- unique(sub(":.*$", "", v))
    stopifnot(length(key) == 1)
    pheno[[make.names(key)]] <- trimws(sub("^[^:]*:", "", v))
  }
  pheno$sex <- factor(pheno$gender, levels = c("female", "male"))
  pheno$gender <- NULL
  pheno$age_raw <- pheno$age
  pheno$age <- suppressWarnings(as.numeric(sub("^>", "", pheno$age_raw)))
  pheno$age_censored <- grepl("^>", pheno$age_raw)
  pheno$age_group <- factor(ifelse(pheno$age < 50, "young", "old"),
                            levels = c("young", "old"))
  pheno$exposure <- factor(ifelse(grepl("exposed", pheno$exposure), "exposed", "protected"),
                           levels = c("protected", "exposed"))
  pheno$tissue <- factor(pheno$tissue)
  # GEO gives no donor ID. Donors are reconstructed from age + sex
  # (title numbering is per group). Ambiguous keys are flagged.
  key <- paste(pheno$age_group, pheno$age_raw, pheno$sex, sep = "_")
  dup <- tapply(seq_along(key), paste(key, pheno$tissue, pheno$exposure), length)
  pheno$donor_key <- key
  pheno$donor_ambiguous <- key %in% sub(" .*$", "", names(dup)[dup > 1])
  pheno$donor <- paste0("D", as.integer(factor(key, levels = unique(key))))
  pheno$donor[pheno$donor_ambiguous] <- NA
  pheno[, c("gsm", "sentrix", "title", "tissue", "exposure", "age_group", "age",
            "age_raw", "age_censored", "sex", "donor", "donor_key", "donor_ambiguous")]
}

write_pheno <- function(pheno, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(pheno, path, row.names = FALSE)
  path
}
