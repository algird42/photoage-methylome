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

# Resolve donors from genotypes ---------------------------------------------
#
# Probes with a common SNP (MAF > 0.1) at the CpG or single-base-extension site
# behave like genotype calls (beta ~0 / 0.5 / 1). Samples from the same donor
# correlate ~0.92-1.0 on these probes, unrelated samples ~0.4-0.6, so donors are
# called by clustering, then checked against age + sex from GEO.
genotype_probes <- function(beta, maf = 0.1) {
  e <- new.env()
  utils::data("SNPs.147CommonSingle", package = "IlluminaHumanMethylation450kanno.ilmn12.hg19", envir = e)
  s <- as.data.frame(e$SNPs.147CommonSingle)
  keep <- which((!is.na(s$CpG_maf) & s$CpG_maf > maf) | (!is.na(s$SBE_maf) & s$SBE_maf > maf))
  x <- beta[intersect(rownames(s)[keep], rownames(beta)), , drop = FALSE]
  g <- ifelse(x < 0.25, 0, ifelse(x > 0.75, 1, ifelse(x > 0.35 & x < 0.65, 0.5, NA)))
  trimodal <- rowMeans(is.na(g)) < 0.1 & apply(g, 1, function(z) sum(table(z) >= 3) >= 2)
  g[trimodal, , drop = FALSE]
}

resolve_donors <- function(b, pheno, min_cor = 0.8, out_dir = "results/qc") {
  beta <- b$beta
  pheno <- pheno[match(colnames(beta), pheno$sentrix), ]
  g <- genotype_probes(beta)
  r <- stats::cor(g, use = "pairwise.complete.obs")
  cl <- stats::cutree(stats::hclust(stats::as.dist(1 - r), method = "average"), h = 1 - min_cor)

  # a genotype cluster is accepted if it carries one age/sex key and <= 4 samples
  ok <- tapply(pheno$donor_key, cl, function(k) length(unique(k)) == 1 & length(k) <= 4)
  ord <- order(match(pheno$donor_key, unique(pheno$donor_key)))
  ids <- sprintf("D%02d", match(cl, unique(cl[ord])))
  pheno$donor <- ifelse(ok[as.character(cl)], ids, NA)
  pheno$donor_source <- ifelse(is.na(pheno$donor), NA, "genotype")

  diag(r) <- NA
  same <- outer(cl, cl, "==")
  stats_df <- data.frame(
    n_probes = nrow(g), n_donors = length(unique(stats::na.omit(pheno$donor))),
    min_within = min(r[same], na.rm = TRUE), max_between = max(r[!same], na.rm = TRUE)
  )
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(stats_df, file.path(out_dir, "donor_genotype_check.csv"), row.names = FALSE)
  lab <- paste(pheno$donor, substr(pheno$tissue, 1, 3), substr(pheno$exposure, 1, 4))
  dimnames(r) <- list(lab, lab)
  diag(r) <- 1
  grDevices::png(file.path(out_dir, "donor_genotype_correlation.png"), width = 2000, height = 2000, res = 150)
  stats::heatmap(r, symm = TRUE, scale = "none", margins = c(9, 9), cexRow = 0.55, cexCol = 0.55,
                 col = grDevices::hcl.colors(50, "Blues 3", rev = TRUE))
  grDevices::dev.off()
  pheno[order(match(pheno$gsm, sort(pheno$gsm))), ]
}
