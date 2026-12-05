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
- R 4.3.3, Bioconductor 3.18 (Ubuntu). Версии пакетов зафиксированы в `renv.lock`
  (renv в проекте не активирован; для чистой установки: `renv::restore()`).
- `RPMM` удалён из CRAN, ставится из архива: `RPMM_1.25` (нужен для BMIQ и methylclock).

## Данные и этапы
- **GSE51954**: на GEO нет IDAT, поэтому пайплайн стартует с ненормализованной beta-матрицы
  (485 512 проб × 78 образцов) и заголовка series matrix.
- **Этап 1**: фенотипы, QC, проверка пола.
- **Этап 2**: доноры по SNP-пробам, фильтрация проб (Chen 2013, SNP MAF>0.01, X/Y), BMIQ,
  PCA, DMP (limma, донор как случайный эффект) отдельно для эпидермиса и дермы.
  Полные таблицы DMP — в `data/processed/dmp/` (не в git), в `results/dmp/` — строки с FDR<0.1.
