# photoage-methylome: метилирование ДНК при старении и фотостарении кожи

Портфолио-проект: воспроизведение и расширение Vandiver et al. 2015 (GSE51954, Illumina 450K)
+ деконволюция клеточного состава (EpiDISH, EpiSCORE) + репликация (E-MTAB-4385, GSE90124).

О проекте: https://algird42.github.io/photoage-methylome/about.html

## Как воспроизвести
```r
renv::restore()
targets::tar_make()   # GSE51954 скачивается сам; когорты репликации — см. ниже
```
```bash
quarto render reports  # сайт в reports/_site; страницы заморожены (reports/_freeze)
```

## Структура
- `_targets.R` — пайплайн
- `R/` — функции по шагам: download, qc, normalize, dmp, dmr, clocks, deconv, episcore, enrich, replication
- `config/config.yaml` — параметры
- `data/` — сырые и обработанные данные (не в git)
- `results/` — лёгкие таблицы результатов
- `reports/` — Quarto-сайт

## Окружение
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

## Данные и этапы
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

## Отчёт и публикация
Отчёт: https://algird42.github.io/photoage-methylome/

`reports/` — Quarto-сайт (9 страниц). Результаты заморожены в `reports/_freeze`, рисунки скопированы
в `reports/figs`, поэтому в CI R не нужен. `.github/workflows/publish.yml` рендерит сайт и публикует
его на GitHub Pages при каждом пуше в `main`, затрагивающем `reports/` или `results/`
(или вручную: Actions → Publish report).

## Лицензия / License
Код и текст отчёта — [MIT](LICENSE). Данные GEO (GSE51954, GSE90124) и ArrayExpress (E-MTAB-4385)
в репозитории не хранятся и остаются на условиях их источников; в `results/` — только производные
сводные таблицы.

Code and report text: MIT. Source data (GEO, ArrayExpress) are not redistributed and remain under
their original terms.
