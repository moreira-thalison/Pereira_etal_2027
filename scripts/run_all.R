#!/usr/bin/env Rscript
# run_all.R — rebuild the manuscript figures from the two FragPipe searches.
#   01_de.R                  cells, vesicles
#   02_enrichment.R          vesicles (Fig. 2F)
#   03_fig1_fig2_panels.R    Fig. 1 (cells), Fig. 2 (vesicles)
#   04_fig3_integration.R    Fig. 3 (cells x vesicles)
#   05_figS1_ev_nta.R        Supplementary Fig. S1 (EV characterisation by NTA)
# Runs offline: KEGG and GO BP gene sets are cached in data/reference/.
# Usage (from the repository root): Rscript scripts/run_all.R
SCR <- file.path(Sys.getenv("FMDS_ROOT", "."), "scripts")

step <- function(script, ...) {
  args <- c(...)
  message("\n########## ", script, " ", paste(args, collapse = " "), " ##########")
  if (system2("Rscript", c(shQuote(file.path(SCR, script)), args)) != 0) stop("step failed: ", script, " ", paste(args, collapse = " "))
}

step("01_de.R", "--experiment", "cells")
step("01_de.R", "--experiment", "vesicles")
step("02_enrichment.R", "--experiment", "vesicles")
step("03_fig1_fig2_panels.R", "--experiment", "cells")
step("03_fig1_fig2_panels.R", "--experiment", "vesicles")
step("04_fig3_integration.R")
step("05_figS1_ev_nta.R")
message("\nALL DONE. Figures in figures/, tables in results/")
