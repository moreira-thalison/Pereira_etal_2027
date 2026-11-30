#!/usr/bin/env Rscript
# 01_de.R — differential abundance for one experiment: FragPipe MaxLFQ import,
# VSN (no imputation), limma (Fmd vs Wt) and the on/off table.
# Usage: Rscript scripts/01_de.R [--experiment cells|vesicles]   (default cells)
suppressPackageStartupMessages({ library(FragPipeAnalystR); library(SummarizedExperiment) })
source(file.path(Sys.getenv("FMDS_ROOT", "."), "R", "helpers.R"))
cfg <- load_cfg()
exp <- experiment_arg(cfg)
message("[", exp, "] done -> ", build_analysis(cfg, exp))
