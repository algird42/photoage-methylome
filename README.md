# photoage-methylome

Report: <https://algird42.github.io/photoage-methylome/>

[![Publish report](https://github.com/algird42/photoage-methylome/actions/workflows/publish.yml/badge.svg)](https://github.com/algird42/photoage-methylome/actions/workflows/publish.yml)
[![Tests](https://github.com/algird42/photoage-methylome/actions/workflows/tests.yml/badge.svg)](https://github.com/algird42/photoage-methylome/actions/workflows/tests.yml)

DNA methylation in skin aging and photoaging. A portfolio project: a reproduction and extension of
Vandiver et al. 2015 (GSE51954, Illumina 450K) with cell-composition deconvolution (EpiDISH,
EpiSCORE) and replication in two independent cohorts (E-MTAB-4385, GSE90124).
About the project: <https://algird42.github.io/photoage-methylome/about.html>

**Main finding.** Age-related changes in sun-protected epidermis replicate in both cohorts (same
direction in 92–97% of probes). The age-related hypomethylation of sun-exposed skin replicates in
sun-exposed forearm epidermis but barely in sun-protected abdominal skin, so it is mostly a sun
signature rather than chronological aging.

## Status

The report and the analysis are checked separately: CI publishes the report from frozen results
and does not rerun the analysis.

- **Report build:** verified 2026-12-09. Quarto renders all 10 pages from frozen results
  (`reports/_freeze`); the publish workflow rebuilds and deploys the site on each push.
- **Analysis recomputation:** the analysis targets were last computed on 2026-12-05 – 2026-12-06
  (`targets::tar_make()`, R 4.6.2 / Bioconductor 3.24); on 2026-12-09 `tar_make()` reported all
  54 targets up to date after re-checking the raw data.

## How to reproduce
```r
renv::restore()
targets::tar_make()   # GSE51954 is downloaded by the pipeline; for the cohorts see below
```
```bash
Rscript -e 'source("R/download.R"); verify_raw_data()'   # MD5 of all raw files, see below
Rscript tests/testthat.R                                   # unit tests (no network, no data)
quarto render reports # site in reports/_site (pages are frozen in reports/_freeze)
```

## Layout
- `_targets.R`: the pipeline
- `R/`: functions by step: download, qc, normalize, dmp, dmr, clocks, deconv, episcore, enrich, replication
- `config/config.yaml`: parameters
- `data/`: raw and processed data (not in git)
- `results/`: small result tables
- `reports/`: Quarto site

## Environment
- R 4.6.2, Bioconductor 3.24 (Ubuntu 24.04, R from the CRAN repository). Package versions are in
  `renv.lock` (renv is not activated in the project; for a clean install run `renv::restore()`).
  Stages 1–2 were first run on R 4.3.3 / Bioc 3.18 (`renv_R4.3.3.lock`); after the switch the
  results matched: the same 426,990 probes, 99.3–100% of DMPs retained, logFC correlation 1.000
  (`results/compare_R4.3_vs_R4.6_dmp.csv`).
- `RPMM` was removed from CRAN; install it from the archive: `RPMM_1.25` (needed for BMIQ).
- Package `fs` without a system libuv: `USE_BUNDLED_LIBUV=1`.
- Memory: a 15 GB laptop. `.Renviron` pins BLAS to 1 thread, BMIQ/blocks/CellDMC run in 2
  processes, targets keeps only what a step needs in memory (`memory = "transient"`). Run with a cap:
  `systemd-run --user --scope -p MemoryMax=8G -p MemorySwapMax=1G Rscript -e 'targets::tar_make()'`.

## Data and stages
- **GSE51954** has no IDATs on GEO, so the pipeline starts from the non-normalised beta matrix
  (485,512 probes × 78 samples) and the series-matrix header.
- **Stage 1**: phenotypes, QC, sex check.
- **Stage 2**: donors from SNP probes, probe filtering (Chen 2013, SNP MAF > 0.01, X/Y), BMIQ,
  PCA, DMPs (limma, donor as a random effect) for epidermis and dermis separately.
  Full DMP tables are in `data/processed/dmp/` (not in git); `results/dmp/` keeps rows with FDR < 0.1.
- **Stage 3**: DMRs (DMRcate on limma statistics with donor as a random effect), blocks
  (minfi `blockFinder`, old sun-exposed vs young sun-protected), chip robustness, epigenetic clocks
  (methylclock: Horvath, Skin&Blood, Hannum, PhenoAge, BLUP, EN, DunedinPACE, epiTOC2),
  deconvolution (EpiDISH RPC + hierarchical hEpiDISH; EpiSCORE skin reference from commit
  `2e8cf607` of aet21/EpiSCORE), DMPs/DMRs adjusted for Epi+Fib, CellDMC.
- **Stage 4**: GO/KEGG enrichment (missMethyl `gometh`/`gsameth` for DMPs, `goregion`/`gsaregion`
  for DMRs, KEGG fetched once), before and after composition adjustment; replication of age effects
  in two cohorts (forward: GSE51954 DMPs/DMRs → cohort; reverse: cohort top-1000 DMPs → GSE51954),
  clocks in the cohorts, the Quarto report.
  - **E-MTAB-4385** (ArrayExpress, forearm epidermis, 108 IDAT pairs): put the SDRF and IDATs in
    `data/raw/E-MTAB-4385/`. One IDAT (`10006823042_R03C01_Grn.idat`) is truncated in the EBI archive
    itself, so that sample is skipped → 107. minfi reading and Noob run in chunks of 20 samples.
  - **GSE90124** (TwinsUK, 322 skin samples): `GSE90124_betasProcessed_Non-normalisedValues_322samples_2016.txt.gz`
    (1.1 GB) and the series-matrix header in `data/raw/GSE90124/`. BMIQ runs in chunks of 40 samples,
    limma in chunks of 50k probes (otherwise > 8 GB); the within-pair twin correlation is estimated
    on 20k random probes.

### Raw data integrity
Downloads go to `<file>.part` and are renamed only after a check: non-empty, size equal to the
server's Content-Length when known, the full gzip stream readable (`gzip -t`), and the MD5 from
`config/checksums.md5` when listed. An existing file is re-checked before reuse; one that fails is
deleted and downloaded again. `config/checksums.md5` (md5sum format, also usable as
`md5sum -c config/checksums.md5`) covers the GSE51954 and GSE90124 matrices, the E-MTAB-4385 SDRF
and its 215 complete IDATs. Tests are in `tests/testthat/` and run in CI.

## Report and publishing
`reports/` is a Quarto site (10 pages). Results are frozen in `reports/_freeze` and figures are copied to
`reports/figs`, so CI needs no R. `.github/workflows/publish.yml` builds the site and publishes it to
GitHub Pages on every push to `main` that touches `reports/` or `results/` (or by hand: Actions →
Publish report).

## License
Code and report text: [MIT](LICENSE). Source data (GEO: GSE51954, GSE90124; ArrayExpress:
E-MTAB-4385) are not stored in the repository and remain under their original terms; `results/`
holds only derived summary tables.

