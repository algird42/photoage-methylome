library(targets)
# memory: the laptop has 15 GB; keep only the targets a step needs in RAM
tar_option_set(packages = c("data.table", "yaml"), memory = "transient", garbage_collection = TRUE)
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
  tar_target(dmp_summary, report_dmp(dmp, cfg$dmp)),

  # stage 3: regions, robustness, clocks, deconvolution
  tar_target(dmr, run_dmrcate(dmp, cfg$dmr, cfg$dmp)),
  tar_target(dmr_summary, report_dmr(dmr)),
  tar_target(blocks, find_blocks(beta_norm, pheno, cfg$blocks)),
  tar_target(chip_covars, data.frame(chip = factor(sub("_.*$", "", colnames(beta_norm))),
                                     row.names = colnames(beta_norm))),
  tar_target(dmp_chip, fit_dmp(beta_norm, pheno, cfg$dmp, covars = chip_covars)),
  tar_target(chip_check, compare_dmp(dmp, dmp_chip, cfg$dmp, "chip", "results/dmp/robustness_chip.csv")),
  tar_target(clock_est, estimate_clocks(beta_norm, pheno)),
  tar_target(clocks, summarise_clocks(clock_est)),
  tar_target(fractions, deconvolve(beta_norm, pheno)),
  tar_target(deconv_summary, summarise_deconv(fractions)),
  tar_target(episcore_ref, download_episcore_ref(), format = "file"),
  tar_target(fractions_es, deconvolve_episcore(beta_norm, episcore_ref)),
  tar_target(deconv_compare, compare_deconv(fractions, fractions_es)),
  tar_target(dmp_adj, fit_dmp(beta_norm, pheno, cfg$dmp, covars = fraction_covars(fractions))),
  tar_target(adj_check, compare_dmp(dmp, dmp_adj, cfg$dmp, "Epi+Fib", "results/dmp/robustness_composition.csv")),
  tar_target(dmr_adj, run_dmrcate(dmp_adj, cfg$dmr, cfg$dmp)),
  tar_target(dmr_adj_summary, report_dmr(dmr_adj, prefix = "dmr_adj")),
  tar_target(dmr_lost, lost_dmrs(dmr, dmr_adj, "results/dmr/dmr_lost_after_composition_adj.csv.gz")),
  tar_target(celldmc, run_celldmc(beta_norm, pheno, fractions, cores = 2)),

  # stage 4: enrichment
  tar_target(kegg, fetch_kegg()),
  tar_target(enrich_dmp, run_gometh(dmp, cfg$dmp, kegg, "main")),
  tar_target(enrich_dmp_adj, run_gometh(dmp_adj, cfg$dmp, kegg, "adjusted")),
  tar_target(enrich_dmr, run_goregion(dmr, rownames(beta_norm), kegg, "main")),
  tar_target(enrich_dmr_adj, run_goregion(dmr_adj, rownames(beta_norm), kegg, "adjusted")),
  tar_target(enrichment, report_enrichment(enrich_dmp, enrich_dmp_adj, enrich_dmr, enrich_dmr_adj)),

  # stage 4: replication of age effects (files downloaded outside the pipeline, see README)
  tar_target(emtab_sdrf, "data/raw/E-MTAB-4385/E-MTAB-4385.sdrf.txt", format = "file"),
  tar_target(emtab_pheno, pheno_emtab(emtab_sdrf)),
  tar_target(emtab_raw, read_emtab("data/raw/E-MTAB-4385", emtab_pheno, cfg$qc)),
  tar_target(emtab_beta, prepare_cohort(emtab_raw$b$beta, emtab_raw$qc, cfg$filter, "emtab4385")),
  tar_target(emtab_age, fit_age(emtab_beta, emtab_pheno, covars = "batch")),
  tar_target(g90124_header, "data/raw/GSE90124/GSE90124_series_matrix_header.txt", format = "file"),
  tar_target(g90124_file, "data/raw/GSE90124/GSE90124_betasProcessed_Non-normalisedValues_322samples_2016.txt.gz", format = "file"),
  tar_target(g90124_pheno, pheno_gse90124(g90124_header)),
  tar_target(g90124_raw, read_gse90124(g90124_file, g90124_pheno)),
  tar_target(g90124_beta, prepare_cohort_chunked(g90124_raw, cfg$filter, "gse90124")),
  tar_target(g90124_age, fit_age(g90124_beta, g90124_pheno, covars = "chip", block = "twin_id")),
  tar_target(age_exposed_51954, fit_age_exposed_51954(beta_norm, pheno)),
  tar_target(rep_age_summary, age_dmp_summary(list(emtab4385 = emtab_age, gse90124 = g90124_age))),
  tar_target(replication, replicate_age(dmp, age_exposed_51954, list(emtab4385 = emtab_age, gse90124 = g90124_age),
                                        dmr, cfg$dmp)),
  tar_target(rep_clocks, {
    out <- rbind(clocks_cohort(emtab_beta, emtab_pheno, "emtab4385"),
                 clocks_cohort(g90124_beta, g90124_pheno, "gse90124"))
    utils::write.csv(out, "results/replication/clock_accuracy_replication.csv", row.names = FALSE)
    out
  })
)
