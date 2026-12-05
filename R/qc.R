# Basic QC on a beta matrix ------------------------------------------------
#
# Writes to out_dir: per-sample summary CSV, beta density plot, sex check
# (if the 450K annotation package is installed) and an rs-probe genotype
# correlation heatmap used to confirm donor pairing.
qc_summary <- function(b, pheno, cfg_qc, out_dir = "results/qc") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  beta <- b$beta
  idx <- match(colnames(beta), pheno$sentrix)
  stopifnot(!anyNA(idx))
  pheno <- pheno[idx, ]

  cg <- grepl("^cg", rownames(beta))
  summ <- data.frame(
    gsm = pheno$gsm, sentrix = pheno$sentrix, tissue = pheno$tissue,
    exposure = pheno$exposure, age_group = pheno$age_group, sex = pheno$sex,
    na_frac = colMeans(is.na(beta[cg, , drop = FALSE])),
    median_beta = apply(beta[cg, , drop = FALSE], 2, stats::median, na.rm = TRUE)
  )
  if (!is.null(b$detp)) {
    summ$failed_frac <- colMeans(b$detp > cfg_qc$detection_p, na.rm = TRUE)
  }
  summ$pass <- summ$na_frac <= cfg_qc$max_failed_frac
  if (!is.null(summ$failed_frac)) {
    summ$pass <- summ$pass & summ$failed_frac <= cfg_qc$max_failed_frac
  }

  # beta densities per sample, coloured by tissue
  grDevices::png(file.path(out_dir, "beta_density.png"), width = 1600, height = 1000, res = 150)
  cols <- c(dermis = "#1b7f79", epidermis = "#c2571a")[as.character(pheno$tissue)]
  plot(NULL, xlim = c(0, 1), ylim = c(0, 5), xlab = "beta", ylab = "density",
       main = "GSE51954: beta density per sample (CpG probes)")
  for (j in seq_len(ncol(beta))) {
    d <- stats::density(beta[cg, j], na.rm = TRUE, from = 0, to = 1)
    graphics::lines(d, col = grDevices::adjustcolor(cols[j], 0.5))
  }
  graphics::legend("top", legend = names(c(dermis = 1, epidermis = 1)),
                   col = c("#1b7f79", "#c2571a"), lwd = 2, bty = "n")
  grDevices::dev.off()

  # sex check from chrX / chrY probe medians
  if (requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19", quietly = TRUE)) {
    e <- new.env()
    utils::data("Locations", package = "IlluminaHumanMethylation450kanno.ilmn12.hg19", envir = e)
    loc <- e$Locations
    x <- intersect(rownames(loc)[loc$chr == "chrX"], rownames(beta))
    y <- intersect(rownames(loc)[loc$chr == "chrY"], rownames(beta))
    summ$x_median <- apply(beta[x, , drop = FALSE], 2, stats::median, na.rm = TRUE)
    summ$y_median <- apply(beta[y, , drop = FALSE], 2, stats::median, na.rm = TRUE)
    # females: one X inactivated, median ~0.45; males: ~0.2
    summ$predicted_sex <- ifelse(summ$x_median < 0.35, "male", "female")
    summ$sex_mismatch <- summ$predicted_sex != as.character(summ$sex)
  }

  # SNP (rs) probes: samples of the same donor share genotypes
  rs <- grep("^rs", rownames(beta))
  if (length(rs) >= 20) {
    r <- stats::cor(beta[rs, , drop = FALSE], use = "pairwise.complete.obs")
    lab <- paste(pheno$tissue, pheno$exposure, pheno$donor_key)
    dimnames(r) <- list(lab, lab)
    grDevices::png(file.path(out_dir, "rs_probe_correlation.png"), width = 2000, height = 2000, res = 150)
    stats::heatmap(r, symm = TRUE, scale = "none", margins = c(12, 12), cexRow = 0.5, cexCol = 0.5)
    grDevices::dev.off()
    utils::write.csv(r, file.path(out_dir, "rs_probe_correlation.csv"))
  }

  utils::write.csv(summ, file.path(out_dir, "sample_qc.csv"), row.names = FALSE)
  summ
}
