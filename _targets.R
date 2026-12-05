library(targets)
tar_option_set(packages = c("minfi", "limma", "DMRcate", "methylclock",
                            "EpiDISH", "missMethyl", "GEOquery", "yaml"))
tar_source("R")

list(
  tar_target(cfg, yaml::read_yaml("config/config.yaml")),
  tar_target(raw_dir, download_geo(cfg$datasets$discovery, "data/raw"), format = "file"),
  tar_target(rgset, read_idats(raw_dir)),
  tar_target(pheno, build_pheno(cfg$datasets$discovery)),
  tar_target(qc, run_qc(rgset, pheno, cfg$qc)),
  tar_target(mset, normalize_filter(rgset, qc)),
  tar_target(dmp, fit_dmp(mset, pheno, cfg$dmp)),
  tar_target(dmr, find_dmr(mset, pheno, cfg$dmr)),
  tar_target(clocks, estimate_clocks(mset, pheno)),
  tar_target(fractions, deconvolve(mset)),
  tar_target(dmr_adj, find_dmr(mset, pheno, cfg$dmr, covariates = fractions)),
  tar_target(enrich, run_enrichment(dmr, dmr_adj, mset))
)
