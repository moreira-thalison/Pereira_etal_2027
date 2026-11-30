#!/usr/bin/env Rscript
# 02_enrichment.R — KEGG and GO BP enrichment for one experiment (gene sets cached
# in data/reference/). Fig. 2F draws the vesicle results.
#   ORA of the gained (up) and lost (down) sets against the identified-protein
#   background, and GSEA of the signed-significance ranking (see
#   load_enrichment_inputs). Only terms with BH padj < 0.05 are kept.
# Writes results/<exp>/prot__enrich__Fmd_vs_Wt[_<up|down>]__<kegg|go_bp>_<ora|gsea>.tsv.
# A table with no significant term is removed, so no stale result survives.
# Usage: Rscript scripts/02_enrichment.R [--experiment cells|vesicles]   (default cells)
suppressPackageStartupMessages(library(clusterProfiler))
source(file.path(Sys.getenv("FMDS_ROOT", "."), "R", "helpers.R"))
cfg  <- load_cfg()
exp  <- experiment_arg(cfg)
PADJ <- cfg$thresholds$padj
SOURCES <- c(KEGG = "kegg", "GO BP" = "go_bp")          # source -> file tag

# Errors propagate (see run_gsea); NULL / 0 rows mean "nothing enriched".
run_ora <- function(genes, universe, src, gs) {
  if (length(genes) < 3) return(NULL)
  args <- list(gene = genes, universe = universe, pvalueCutoff = PADJ, qvalueCutoff = PADJ, pAdjustMethod = "BH",
               minGSSize = cfg$enrichment$min_gs, maxGSSize = cfg$enrichment$max_gs)
  res <- if (src == "KEGG") do.call(enrichKEGG, c(args, list(organism = gs$KEGG)))
         else do.call(enricher, c(args, list(TERM2GENE = gs[["GO BP"]]$term2gene, TERM2NAME = gs[["GO BP"]]$term2name)))
  if (is.null(res)) NULL else as.data.frame(res)
}

write_or_drop <- function(d, file, label) {
  if (is.null(d) || nrow(d) == 0) {
    unlink(file); message(sprintf("  %-16s none", label))
  } else {
    fwrite(d, file, sep = "\t"); message(sprintf("  %-16s %d terms", label, nrow(d)))
  }
}

message("\n===== enrichment ", exp, " =====")
inp <- load_enrichment_inputs(cfg, exp)
gs  <- load_gene_sets(cfg)
res <- res_dir(exp)
for (src in names(SOURCES)) {
  for (dir in names(inp$sets))
    write_or_drop(run_ora(inp$sets[[dir]], inp$universe, src, gs),
                  file.path(res, sprintf("prot__enrich__%s_%s__%s_ora.tsv", CONTRAST, dir, SOURCES[[src]])),
                  paste(src, "ORA", dir))
  write_or_drop(run_gsea(inp$ranks, src, gs, cfg),
                file.path(res, sprintf("prot__enrich__%s__%s_gsea.tsv", CONTRAST, SOURCES[[src]])),
                paste(src, "GSEA"))
}
