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
  tar_target(pheno_geo, build_pheno(header_file)),
  tar_target(betas, read_beta_matrix(beta_file)),
  tar_target(pheno, resolve_donors(betas, pheno_geo)),
  tar_target(pheno_csv, write_pheno(pheno, "results/pheno_GSE51954.csv"), format = "file"),
  tar_target(qc, qc_summary(betas, pheno, cfg$qc)),

  # stage 2: filtering, normalization, DMP
  tar_target(beta_filt, filter_probes(betas, qc, cfg$filter)),
  tar_target(beta_norm, normalize_bmiq(beta_filt)),
  tar_target(pca, pca_assoc(beta_norm, pheno)),
  tar_target(dmp, fit_dmp(beta_norm, pheno, cfg$dmp)),
  tar_target(dmp_summary, report_dmp(dmp, cfg$dmp))

  # TODO (stage 3+):
  # tar_target(dmr, find_dmr(beta_norm, pheno, cfg$dmr)),         # DMRcate
  # tar_target(clocks, estimate_clocks(beta_norm, pheno)),        # methylclock
  # tar_target(fractions, deconvolve(beta_norm)),                 # EpiDISH / EpiSCORE
  # tar_target(dmr_adj, find_dmr(beta_norm, pheno, cfg$dmr, covariates = fractions)),
  # tar_target(enrich, run_enrichment(dmr, dmr_adj, beta_norm))   # missMethyl
)
