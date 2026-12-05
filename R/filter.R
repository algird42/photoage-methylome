# Probe filtering -------------------------------------------------------------
#
# Steps (counts logged): non-CpG (ch/rs) probes, chrX/chrY, cross-reactive
# probes (Chen et al. 2013, via DMRcatedata EH3129), probes with a SNP
# (MAF > 0.01) at the CpG or SBE site, probes with any missing value.
filter_probes <- function(b, qc, cfg_filter, out_dir = "results/qc") {
  beta <- b$beta[, qc$sentrix[qc$pass], drop = FALSE]
  log <- data.frame(step = "start", removed = 0L, remaining = nrow(beta))
  drop_step <- function(beta, bad, step) {
    keep <- !(rownames(beta) %in% bad)
    log[nrow(log) + 1, ] <<- list(step, sum(!keep), sum(keep))
    beta[keep, , drop = FALSE]
  }
  e <- new.env()
  utils::data("Locations", "SNPs.147CommonSingle",
              package = "IlluminaHumanMethylation450kanno.ilmn12.hg19", envir = e)
  loc <- e$Locations
  snp <- as.data.frame(e$SNPs.147CommonSingle)

  beta <- drop_step(beta, rownames(beta)[!grepl("^cg", rownames(beta))], "non-CpG (ch/rs) probes")
  beta <- drop_step(beta, rownames(loc)[loc$chr %in% c("chrX", "chrY")], "chrX/chrY")
  eh <- ExperimentHub::ExperimentHub()
  beta <- drop_step(beta, as.character(eh[["EH3129"]]), "cross-reactive (Chen 2013)")
  maf <- cfg_filter$snp_maf
  bad_snp <- rownames(snp)[(!is.na(snp$CpG_maf) & snp$CpG_maf > maf) |
                           (!is.na(snp$SBE_maf) & snp$SBE_maf > maf)]
  beta <- drop_step(beta, bad_snp, sprintf("SNP at CpG/SBE (MAF > %s)", maf))
  beta <- drop_step(beta, rownames(beta)[rowSums(is.na(beta)) > 0], "any NA")

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(log, file.path(out_dir, "probe_filtering.csv"), row.names = FALSE)
  beta
}
