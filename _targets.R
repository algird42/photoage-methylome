library(targets)
tar_option_set(packages = c("data.table", "yaml"))
tar_source("R")

# GSE51954 has no IDATs on GEO: the pipeline starts from the non-normalized
# beta matrix plus the series-matrix header (sample metadata).
list(
  tar_target(cfg_file, "config/config.yaml", format = "file"),
  tar_target(cfg, yaml::read_yaml(cfg_file)),
  tar_target(beta_file, download_geo_files(cfg$datasets$discovery)[["beta"]], format = "file"),
  tar_target(header_file, download_series_header(cfg$datasets$discovery), format = "file"),
  tar_target(pheno, build_pheno(header_file)),
  tar_target(pheno_csv, write_pheno(pheno, "results/pheno_GSE51954.csv"), format = "file"),
  tar_target(betas, read_beta_matrix(beta_file)),
  tar_target(qc, qc_summary(betas, pheno, cfg$qc))

  # TODO (stage 2+), in order:
  # tar_target(mset, normalize_bmiq(betas, qc)),           # wateRmelon::BMIQ, probe filtering
  # tar_target(dmp, fit_dmp(mset, pheno, cfg$dmp)),        # limma, donor as block
  # tar_target(dmr, find_dmr(mset, pheno, cfg$dmr)),       # DMRcate
  # tar_target(clocks, estimate_clocks(mset, pheno)),      # methylclock
  # tar_target(fractions, deconvolve(mset)),               # EpiDISH / EpiSCORE
  # tar_target(dmr_adj, find_dmr(mset, pheno, cfg$dmr, covariates = fractions)),
  # tar_target(enrich, run_enrichment(dmr, dmr_adj, mset)) # missMethyl
)
