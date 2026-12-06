# photoage-methylome: метилирование ДНК при старении и фотостарении кожи

Портфолио-проект: воспроизведение и расширение Vandiver et al. 2015 (GSE51954, Illumina 450K)
+ деконволюция клеточного состава (EpiDISH, EpiSCORE) + репликация (E-MTAB-4385, GSE90124).

План проекта: https://claude.ai/artifact/MjCqAmRHVqMNAFuGYNg1Jd

## Как воспроизвести
```r
renv::restore()
targets::tar_make()
quarto::quarto_render("reports")
```

## Структура
- `_targets.R` — пайплайн
- `R/` — функции по шагам: download, qc, normalize, dmp, dmr, clocks, deconv, enrich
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
  `systemd-run --user --scope -p MemoryMax=9G -p MemorySwapMax=0 Rscript -e 'targets::tar_make()'`.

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
