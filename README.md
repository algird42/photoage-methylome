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
