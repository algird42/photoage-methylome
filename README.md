# photoage-methylome

**[English](#english) | [Русский](#русский)**

Report / Отчёт: <https://algird42.github.io/photoage-methylome/> (English) ·
<https://algird42.github.io/photoage-methylome/ru/> (русский)

---

## English

DNA methylation in skin aging and photoaging. A portfolio project: a reproduction and extension of
Vandiver et al. 2015 (GSE51954, Illumina 450K) with cell-composition deconvolution (EpiDISH,
EpiSCORE) and replication in two independent cohorts (E-MTAB-4385, GSE90124).
About the project: <https://algird42.github.io/photoage-methylome/about.html>

**Main finding.** Age-related changes in sun-protected epidermis replicate in both cohorts (same
direction in 92–97% of probes). The age-related hypomethylation of sun-exposed skin replicates in
sun-exposed forearm epidermis but barely in sun-protected abdominal skin, so it is mostly a sun
signature rather than chronological aging.

### How to reproduce
```r
renv::restore()
targets::tar_make()   # GSE51954 is downloaded by the pipeline; for the cohorts see below
```
```bash
reports/render.sh     # bilingual site in reports/_site (pages are frozen in reports/_freeze)
```

### Layout
- `_targets.R`: the pipeline
- `R/`: functions by step: download, qc, normalize, dmp, dmr, clocks, deconv, episcore, enrich, replication
- `config/config.yaml`: parameters
- `data/`: raw and processed data (not in git)
- `results/`: small result tables
- `reports/`: Quarto site; English pages in `reports/`, Russian ones in `reports/ru/`

### Environment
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

### Data and stages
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

### Report and publishing
`reports/` is a bilingual Quarto site (10 pages per language): English at the root, Russian under
`/ru/`, with a language switch in the navbar. Each language is a Quarto profile; `reports/render.sh`
renders both and merges them. Results are frozen in `reports/_freeze` and figures are copied to
`reports/figs`, so CI needs no R. `.github/workflows/publish.yml` builds the site and publishes it to
GitHub Pages on every push to `main` that touches `reports/` or `results/` (or by hand: Actions →
Publish report).

### License
Code and report text: [MIT](LICENSE). Source data (GEO: GSE51954, GSE90124; ArrayExpress:
E-MTAB-4385) are not stored in the repository and remain under their original terms; `results/`
holds only derived summary tables.

---

## Русский

Метилирование ДНК при старении и фотостарении кожи. Портфолио-проект: воспроизведение и расширение
Vandiver et al. 2015 (GSE51954, Illumina 450K) + деконволюция клеточного состава (EpiDISH, EpiSCORE)
+ репликация в двух независимых когортах (E-MTAB-4385, GSE90124).
О проекте: <https://algird42.github.io/photoage-methylome/ru/about.html>

**Главная находка.** Возрастные изменения защищённого эпидермиса воспроизводятся в обеих когортах
(то же направление в 92–97% проб). Возрастное гипометилирование открытой кожи воспроизводится в
открытом эпидермисе предплечья, но почти не воспроизводится в защищённой коже живота — значит, это в
основном след солнца, а не хронологического старения.

### Как воспроизвести
```r
renv::restore()
targets::tar_make()   # GSE51954 скачивается сам; когорты репликации — см. ниже
```
```bash
reports/render.sh     # двуязычный сайт в reports/_site; страницы заморожены (reports/_freeze)
```

### Структура
- `_targets.R` — пайплайн
- `R/` — функции по шагам: download, qc, normalize, dmp, dmr, clocks, deconv, episcore, enrich, replication
- `config/config.yaml` — параметры
- `data/` — сырые и обработанные данные (не в git)
- `results/` — лёгкие таблицы результатов
- `reports/` — Quarto-сайт: английские страницы в `reports/`, русские — в `reports/ru/`

### Окружение
- R 4.6.2, Bioconductor 3.24 (Ubuntu 24.04, R из репозитория CRAN). Версии пакетов — в `renv.lock`
  (renv в проекте не активирован; для чистой установки: `renv::restore()`).
  Этапы 1–2 сначала считались на R 4.3.3 / Bioc 3.18 (`renv_R4.3.3.lock`); после перехода
  результаты совпали: те же 426 990 проб, 99,3–100% DMP сохранились, корреляция logFC = 1,000
  (`results/compare_R4.3_vs_R4.6_dmp.csv`).
- `RPMM` удалён из CRAN, ставится из архива: `RPMM_1.25` (нужен для BMIQ).
- Пакет `fs` без системной libuv: `USE_BUNDLED_LIBUV=1`.
- Память: ноутбук 15 ГБ. `.Renviron` фиксирует 1 поток BLAS, BMIQ/блоки/CellDMC идут в 2 процесса,
  targets держит в памяти только нужное (`memory = "transient"`). Запуск с лимитом:
  `systemd-run --user --scope -p MemoryMax=8G -p MemorySwapMax=1G Rscript -e 'targets::tar_make()'`.

### Данные и этапы
- **GSE51954**: на GEO нет IDAT, поэтому пайплайн стартует с ненормализованной beta-матрицы
  (485 512 проб × 78 образцов) и заголовка series matrix.
- **Этап 1**: фенотипы, QC, проверка пола.
- **Этап 2**: доноры по SNP-пробам, фильтрация проб (Chen 2013, SNP MAF>0.01, X/Y), BMIQ,
  PCA, DMP (limma, донор как случайный эффект) отдельно для эпидермиса и дермы.
  Полные таблицы DMP — в `data/processed/dmp/` (не в git), в `results/dmp/` — строки с FDR<0.1.
- **Этап 3**: DMR (DMRcate на статистиках limma с донором как случайным эффектом), блоки
  (minfi `blockFinder`, старые открытые vs молодые защищённые), устойчивость к чипу,
  эпигенетические часы (methylclock: Horvath, Skin&Blood, Hannum, PhenoAge, BLUP, EN, DunedinPACE,
  epiTOC2), деконволюция (EpiDISH RPC + иерархический hEpiDISH; EpiSCORE skin-референс из
  коммита `2e8cf607` репозитория aet21/EpiSCORE), DMP/DMR с поправкой на Epi+Fib, CellDMC.
- **Этап 4**: обогащение GO/KEGG (missMethyl `gometh`/`gsameth` для DMP, `goregion`/`gsaregion`
  для DMR, KEGG скачивается один раз), до и после поправки на состав; репликация возрастных
  изменений в двух когортах (прямая: DMP/DMR GSE51954 → когорта, обратная: топ-1000 DMP когорты →
  GSE51954), часы в когортах, Quarto-отчёт.
  - **E-MTAB-4385** (ArrayExpress, эпидермис предплечья, 108 IDAT-пар): скачать SDRF и IDAT в
    `data/raw/E-MTAB-4385/`. Один IDAT (`10006823042_R03C01_Grn.idat`) обрезан в самом архиве EBI,
    образец пропускается → 107. minfi чтение и Noob кусками по 20 образцов.
  - **GSE90124** (TwinsUK, 322 образца кожи): `GSE90124_betasProcessed_Non-normalisedValues_322samples_2016.txt.gz`
    (1,1 ГБ) и заголовок series matrix в `data/raw/GSE90124/`. BMIQ кусками по 40 образцов,
    limma кусками по 50 тыс. проб (иначе > 8 ГБ); корреляция внутри пары близнецов оценивается на
    20 тыс. случайных проб.

### Отчёт и публикация
`reports/` — двуязычный Quarto-сайт (по 10 страниц на язык): английский в корне, русский в `/ru/`,
переключатель языка в меню. Каждый язык — профиль Quarto; `reports/render.sh` собирает оба и
объединяет. Результаты заморожены в `reports/_freeze`, рисунки скопированы в `reports/figs`, поэтому
в CI R не нужен. `.github/workflows/publish.yml` собирает сайт и публикует его на GitHub Pages при
каждом пуше в `main`, затрагивающем `reports/` или `results/` (или вручную: Actions → Publish report).

### Лицензия
Код и текст отчёта — [MIT](LICENSE). Данные GEO (GSE51954, GSE90124) и ArrayExpress (E-MTAB-4385)
в репозитории не хранятся и остаются на условиях их источников; в `results/` — только производные
сводные таблицы.
