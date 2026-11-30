# ============================================================================
# nitrogen_panel.R - the curated nitrogen-metabolism target list drawn in
# Fig. 1F / Fig. 2E (sourced by 03_fig1_fig2_panels.R after helpers.R).
#
# Source of truth: config/nitrogen_panel.tsv, copied from the
# nitrogen multi-omics paper's mechanism target list
#   Moreira_etal_2026/moreira-etal-2026-nitrogen-multiomics/mechanism/
#     results/mech__targets__all__values.tsv  (+ the `note` column of
#     config/mechanism_targets.tsv: orthology evidence per target)
# Columns: key, padg_id (Pb18 locus tag), display (symbol), module, provisional
# (yes = symbol by analogy, no reciprocal best hit), in_figure (yes = a station
# in the mechanism schematic), note.
#
# The heatmap panel shows the in_figure = yes targets (the schematic's gene set).
# ============================================================================

# module -> row-slice title; order = top-to-bottom order of the heatmap slices
# (the order of the modules in the mechanism list), extra modules last.
NITRO_MODULES <- c(
  "transporters"       = "Transporters",
  "proline / arginine" = "Proline / arginine",
  "urea"               = "Urease",
  "amides / peptides"  = "Amides / peptides",
  "ureides / purines"  = "Ureides / purines",
  "nitrate"            = "Nitrate / nitrite",
  "central hub"        = "Gln / Glu hub",
  "GABA shunt"         = "GABA shunt",
  "transamination"     = "Transamination",
  "regulators"         = "Regulators",
  "MoCo"               = "MoCo synthesis",
  "proteases"          = "Proteases",
  "other"              = "Other")

# load_nitrogen_panel(): the in_figure = yes targets, one row each, with
#   category (factor, slice title), label (display symbol, "*" = provisional),
#   padg_id, key, module, provisional.
load_nitrogen_panel <- function() {
  p <- fread(file.path(ROOT, "config", "nitrogen_panel.tsv"), sep = "\t", na.strings = "", encoding = "UTF-8")
  stopifnot(!anyDuplicated(p$padg_id), all(p$module %in% names(NITRO_MODULES)))
  p <- p[in_figure == "yes"]
  p[, category := factor(unname(NITRO_MODULES[module]),
                         levels = unname(NITRO_MODULES[names(NITRO_MODULES) %in% module]))]
  p[, label := paste0(display, ifelse(provisional == "yes", "*", ""))]
  p[]
}
