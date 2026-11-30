#!/usr/bin/env Rscript
# ============================================================================
# 04_fig3_integration.R — manuscript Figure 3: the cellular proteome
# (cells/, Fmd mutant vs Wt) against the extracellular-vesicle proteome
# (vesicles/, FmdS RNAi vs Wt). Both were searched against the same reference
# proteome, so proteins are matched on UniProt accession.
#   A  overlap of quantified proteins
#   B  Wt abundance in cells vs EVs (within-experiment rank percentiles)
#   C  Gain / Loss / NS cross-tab, Fisher overlap + binomial direction tests
#   D  log2FC in EVs vs cells (Pearson / Spearman)
#   E  compartment x genotype interaction: limma is refit on each saved VSN
#      matrix (same model as 01_de.R, checked to reproduce the saved values) and
#      delta = log2FC_EV - log2FC_cells is tested with a Welch t built from the
#      two moderated standard errors
#   F  GSEA NES in cells vs EVs for KEGG and GO BP (no p cutoff)
# Reads the saved outputs of 01_de.R in both experiments and the cached gene sets.
# Writes results/integration/integ__*.tsv (the numbers in the Results text) and
# figures/fig3_integration.{png,pdf}.
# Usage: Rscript scripts/04_fig3_integration.R
# ============================================================================
suppressPackageStartupMessages({
  library(clusterProfiler); library(limma); library(scales); library(stringr)
  library(patchwork); library(ragg); library(magick)
})
source(file.path(Sys.getenv("FMDS_ROOT", "."), "R", "helpers.R"))
cfg  <- load_cfg()
REF  <- cfg$reference$name
PADJ <- cfg$thresholds$padj; MV <- cfg$thresholds$min_valid_per_group
IRES <- res_dir("integration")
dir.create(IRES, showWarnings = FALSE, recursive = TRUE)
tag  <- function(s) file.path(IRES, sprintf("integ__%s.tsv", s))

PAL_CMP <- c(Cells = "#7F8C8D", EV = "#8E44AD")
CAT_LVLS <- c("Concordant gain", "Concordant loss", "Opposite", "EV-specific gain", "EV-specific loss",
              "Cell-specific gain", "Cell-specific loss", "Unchanged", "Not assessable")
# ragg PNG (UTF-8 glyphs) + PDF derived from it (no cairo in this R)
save_png_pdf <- function(p, base, w_mm, h_mm) {
  png <- paste0(base, ".png")
  ggsave(png, p, device = ragg::agg_png, width = w_mm, height = h_mm, units = "mm",
         dpi = 300, bg = "white", limitsize = FALSE)
  image_write(image_read(png), paste0(base, ".pdf"), format = "pdf", density = "300x300")
}
fmt_p <- function(p) ifelse(p < 1e-3, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))

# ---- per-experiment loader ----------------------------------------------------
# class: Gain (limma Up / Fmd_only), Loss (limma Down / Wt_only), NS (tested, n.s.),
#        partial (quantified, but neither limma-testable nor on/off)
load_exp <- function(exp) {
  de  <- read_de(exp); oo <- read_onoff(exp); M <- read_vsn(exp)
  grp <- factor(ifelse(is_test(cfg, colnames(M)), TEST, CTRL), levels = c(CTRL, TEST))
  meta <- read_meta(exp)
  meta[, class := "partial"]
  meta[protein_id %in% de$protein_id, class := de$regulation[match(protein_id, de$protein_id)]]
  meta[class == "Up", class := "Gain"]; meta[class == "Down", class := "Loss"]
  meta[protein_id %in% oo$protein_id,
       class := fifelse(oo$status[match(protein_id, oo$protein_id)] == "Fmd_only", "Gain", "Loss")]
  meta[, source := fifelse(protein_id %in% oo$protein_id, "on/off",
                   fifelse(protein_id %in% de$protein_id, "limma", "partial"))]
  meta[, `:=`(n_Wt  = rowSums(!is.na(M[protein_id, grp == CTRL, drop = FALSE])),
              n_Fmd = rowSums(!is.na(M[protein_id, grp == TEST, drop = FALSE])),
              mean_Wt = rowMeans(M[protein_id, grp == CTRL, drop = FALSE], na.rm = TRUE))]
  meta[is.nan(mean_Wt), mean_Wt := NA_real_]
  # limma refit (same model as FragPipeAnalystR::test_limma: ~0 + condition, Fmd - Wt,
  # eBayes) on the saved VSN matrix -> moderated SE + df for the interaction test
  design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
  fit <- eBayes(contrasts.fit(lmFit(M, design), makeContrasts(Fmd - Wt, levels = design)))
  tt  <- data.table(protein_id = rownames(M), lfc_refit = fit$coefficients[, 1],
                    se = sqrt(fit$s2.post) * fit$stdev.unscaled[, 1], df = fit$df.total,
                    p_refit = fit$p.value[, 1])
  de  <- merge(de, tt, by = "protein_id", all.x = TRUE)
  chk <- de[, .(max_dlfc = max(abs(log2FC - lfc_refit)), r_logp = cor(log10(pvalue), log10(p_refit)))]
  list(de = de, meta = meta, refit_check = chk)
}

C <- load_exp("cells"); V <- load_exp("vesicles")
for (x in list(Cells = C, EV = V))
  message(sprintf("  limma refit check: max |dlog2FC| = %.2e, cor(log p) = %.6f",
                  x$refit_check$max_dlfc, x$refit_check$r_logp))
stopifnot(C$refit_check$max_dlfc < 1e-6, V$refit_check$max_dlfc < 1e-6,
          C$refit_check$r_logp > 0.9999, V$refit_check$r_logp > 0.9999)

# ==========================================================================
# 1. WHAT IS COMMON - overlap of quantified proteins + Wt abundance relation
# ==========================================================================
ann_all <- unique(rbind(C$meta[, .(protein_id, locus_id, display_gene, description)],
                        V$meta[, .(protein_id, locus_id, display_gene, description)]), by = "protein_id")
ids_C <- C$meta$protein_id; ids_V <- V$meta$protein_id
shared <- intersect(ids_C, ids_V)
ov <- data.table(set = c("Cells only", "Shared", "EV only"),
                 n = c(length(setdiff(ids_C, ids_V)), length(shared), length(setdiff(ids_V, ids_C))))
fwrite(ov, tag("overlap_counts"), sep = "\t")
ident <- ann_all[, .(protein_id, locus_id, display_gene, description,
                     in_cells = protein_id %in% ids_C, in_EV = protein_id %in% ids_V)]
ident[, set := fifelse(in_cells & in_EV, "Shared", fifelse(in_cells, "Cells only", "EV only"))]
ident[, Wt_mean_cells := C$meta$mean_Wt[match(protein_id, C$meta$protein_id)]]
ident[, Wt_mean_EV    := V$meta$mean_Wt[match(protein_id, V$meta$protein_id)]]
# Wt abundance: percentile rank within the shared set (separate runs -> ranks only)
wa <- ident[set == "Shared" & !is.na(Wt_mean_cells) & !is.na(Wt_mean_EV) &
            protein_id %in% C$meta[n_Wt >= MV, protein_id] & protein_id %in% V$meta[n_Wt >= MV, protein_id]]
wa[, pct_cells := frank(Wt_mean_cells) / .N]; wa[, pct_EV := frank(Wt_mean_EV) / .N]
wa[, rank_shift := pct_EV - pct_cells]               # > 0: relatively more abundant in EVs
sp_wa <- cor.test(wa$pct_cells, wa$pct_EV, method = "spearman", exact = FALSE)
fwrite(ident, tag("identification"), sep = "\t")
fwrite(wa[order(-rank_shift)], tag("wt_abundance_rank_shift"), sep = "\t")

# ==========================================================================
# 2. WHAT IS CHANGED - per-protein classes across compartments
# ==========================================================================
m <- merge(C$meta[, .(protein_id, class_cells = class, src_cells = source)],
           V$meta[, .(protein_id, class_EV = class, src_EV = source)], by = "protein_id")
m <- merge(m, C$de[, .(protein_id, log2FC_cells = log2FC, padj_cells = padj, se_cells = se, df_cells = df)],
           by = "protein_id", all.x = TRUE)
m <- merge(m, V$de[, .(protein_id, log2FC_EV = log2FC, padj_EV = padj, se_EV = se, df_EV = df)],
           by = "protein_id", all.x = TRUE)
m <- merge(ann_all[, .(protein_id, locus_id, display_gene, description)], m, by = "protein_id")
ok <- c("Gain", "Loss", "NS")
m[, category := fcase(
  !(class_cells %in% ok & class_EV %in% ok),            "Not assessable",
  class_cells == "Gain" & class_EV == "Gain",           "Concordant gain",
  class_cells == "Loss" & class_EV == "Loss",           "Concordant loss",
  class_cells != "NS" & class_EV != "NS",               "Opposite",
  class_cells == "NS" & class_EV == "Gain",             "EV-specific gain",
  class_cells == "NS" & class_EV == "Loss",             "EV-specific loss",
  class_cells == "Gain" & class_EV == "NS",             "Cell-specific gain",
  class_cells == "Loss" & class_EV == "NS",             "Cell-specific loss",
  default =                                             "Unchanged")]
m[category == "Opposite", category_detail := sprintf("cells %s / EV %s", class_cells, class_EV)]

# interaction: delta = log2FC_EV - log2FC_cells, Welch t from the two moderated fits
m[!is.na(log2FC_cells) & !is.na(log2FC_EV), `:=`(
  delta = log2FC_EV - log2FC_cells, se_delta = sqrt(se_cells^2 + se_EV^2),
  df_delta = (se_cells^2 + se_EV^2)^2 / (se_cells^4 / df_cells + se_EV^4 / df_EV))]
m[!is.na(delta), p_delta := 2 * pt(-abs(delta / se_delta), df_delta)]
m[!is.na(delta), padj_delta := p.adjust(p_delta, "BH")]
m[, response := fcase(is.na(padj_delta), NA_character_,
                      padj_delta >= PADJ, "same response",
                      delta > 0, "more positive in EV",
                      default = "more negative in EV")]
m[, category := factor(category, levels = CAT_LVLS)]
fwrite(m[order(category, padj_delta)], tag("protein_integration"), sep = "\t")

# cross-tab + tests (assessable in both = Gain/Loss/NS in both)
a <- m[category != "Not assessable"]
xt <- dcast(a[, .N, by = .(class_cells, class_EV)], class_cells ~ class_EV, value.var = "N", fill = 0)
fwrite(xt, tag("class_crosstab"), sep = "\t")
ft_overlap <- fisher.test(table(a$class_cells != "NS", a$class_EV != "NS"))
both <- a[class_cells != "NS" & class_EV != "NS"]
n_conc <- sum(both$class_cells == both$class_EV)
bt_dir <- if (nrow(both) > 0) binom.test(n_conc, nrow(both), 0.5) else NULL
q  <- m[!is.na(delta)]
pr <- cor.test(q$log2FC_cells, q$log2FC_EV, method = "pearson")
sr <- cor.test(q$log2FC_cells, q$log2FC_EV, method = "spearman", exact = FALSE)
stats <- data.table(
  metric = c("quantified_cells", "quantified_EV", "shared", "cells_only", "EV_only",
             "wt_abundance_n", "wt_abundance_spearman_rho", "wt_abundance_p",
             "assessable_both", "changed_cells", "changed_EV", "changed_both",
             "overlap_odds_ratio", "overlap_fisher_p",
             "changed_both_concordant", "changed_both_opposite", "pct_concordant", "direction_binom_p",
             "cotested_n", "log2FC_pearson_r", "log2FC_pearson_p", "log2FC_spearman_rho", "log2FC_spearman_p",
             "interaction_tested", "interaction_sig", "interaction_more_pos_EV", "interaction_more_neg_EV"),
  value = c(length(ids_C), length(ids_V), length(shared), ov$n[1], ov$n[3],
            nrow(wa), unname(sp_wa$estimate), sp_wa$p.value,
            nrow(a), sum(a$class_cells != "NS"), sum(a$class_EV != "NS"), nrow(both),
            unname(ft_overlap$estimate), ft_overlap$p.value,
            n_conc, nrow(both) - n_conc, 100 * n_conc / max(1, nrow(both)),
            if (is.null(bt_dir)) NA else bt_dir$p.value,
            nrow(q), unname(pr$estimate), pr$p.value, unname(sr$estimate), sr$p.value,
            nrow(q), sum(q$padj_delta < PADJ), sum(q$response == "more positive in EV"),
            sum(q$response == "more negative in EV")))
stats[, database := REF]
fwrite(stats, tag("stats"), sep = "\t")
cat_counts <- m[, .N, by = category][order(category)]
fwrite(cat_counts, tag("category_counts"), sep = "\t")
message(sprintf("  shared %d | changed both %d (%d concordant) | OR overlap %.2f p=%s | r=%.2f | interaction sig %d/%d",
                length(shared), nrow(both), n_conc, ft_overlap$estimate, fmt_p(ft_overlap$p.value),
                pr$estimate, sum(q$padj_delta < PADJ), nrow(q)))

# ==========================================================================
# 3. HOW IS IT CHANGED - pathway level
# ==========================================================================
gs  <- load_gene_sets(cfg)
inC <- load_enrichment_inputs(cfg, "cells"); inV <- load_enrichment_inputs(cfg, "vesicles")
nes <- rbindlist(lapply(c("KEGG", "GO BP"), function(src) {
  # no p cutoff, so every term gets an NES in both compartments
  gc <- run_gsea(inC$ranks, src, gs, cfg, cutoff = 1)
  gv <- run_gsea(inV$ranks, src, gs, cfg, cutoff = 1)
  if (nrow(gc) == 0 || nrow(gv) == 0) return(NULL)
  x <- merge(gc[, .(ID, Description, setSize_cells = setSize, NES_cells = NES, padj_cells = p.adjust)],
             gv[, .(ID, setSize_EV = setSize, NES_EV = NES, padj_EV = p.adjust)], by = "ID", all = TRUE)
  x[is.na(Description), Description := gv$Description[match(ID, gv$ID)]]
  cbind(source = src, x)
}))
nes[, sig_cells := !is.na(padj_cells) & padj_cells < PADJ]
nes[, sig_EV    := !is.na(padj_EV)    & padj_EV    < PADJ]
nes[, pattern := fcase(
  sig_cells & sig_EV & sign(NES_cells) == sign(NES_EV), "concordant (both sig.)",
  sig_cells & sig_EV,                                   "opposite (both sig.)",
  sig_EV  & !is.na(NES_cells) & sign(NES_cells) == sign(NES_EV), "EV sig., same sign in cells",
  sig_EV  & !is.na(NES_cells),                          "EV sig., opposite sign in cells",
  sig_EV,                                               "EV sig., not testable in cells",
  sig_cells & !is.na(NES_EV) & sign(NES_cells) == sign(NES_EV), "cells sig., same sign in EV",
  sig_cells & !is.na(NES_EV),                           "cells sig., opposite sign in EV",
  sig_cells,                                            "cells sig., not testable in EV",
  default = "n.s. in both")]
fwrite(nes[order(source, pattern, -abs(fcoalesce(NES_EV, 0)))], tag("pathway_nes_cells_vs_EV"), sep = "\t")
both_nes <- nes[!is.na(NES_cells) & !is.na(NES_EV)]
nes_cor <- both_nes[, .(n_terms = .N, spearman = cor(NES_cells, NES_EV, method = "spearman"),
                        p = cor.test(NES_cells, NES_EV, method = "spearman", exact = FALSE)$p.value),
                    by = source]
fwrite(nes_cor, tag("pathway_nes_correlation"), sep = "\t")

# ==========================================================================
# FIGURES
# ==========================================================================
# A - overlap of quantified proteins
ov[, set := factor(set, levels = c("Cells only", "Shared", "EV only"))]
ov[, set := factor(set, levels = rev(levels(set)))]
pA <- ggplot(ov, aes(n, set, fill = set)) +
  geom_col(width = 0.68) +
  geom_text(aes(label = format(n, big.mark = ",")), hjust = -0.15, size = 3.4) +
  scale_fill_manual(values = c("Cells only" = PAL_CMP[["Cells"]], Shared = "#5D6D7E", "EV only" = PAL_CMP[["EV"]]),
                    guide = "none") +
  scale_x_continuous(labels = label_comma(), expand = expansion(mult = c(0, 0.16))) +
  labs(x = "quantified proteins", y = NULL) +
  theme_pub() + theme(panel.grid.major.y = element_blank())

# B - Wt abundance relation (rank percentile within shared proteins)
pB <- ggplot(wa, aes(pct_cells, pct_EV)) +
  geom_point(size = 0.7, alpha = 0.35, colour = "grey30") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey55") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = PAL_CMP[["EV"]], linewidth = 0.7) +
  annotate("label", x = 0.02, y = 0.98, hjust = 0, vjust = 1, size = 3.2, linewidth = 0,
           label = sprintf("Spearman ρ = %.2f\nn = %s", sp_wa$estimate, format(nrow(wa), big.mark = ","))) +
  scale_x_continuous(labels = label_percent()) + scale_y_continuous(labels = label_percent()) +
  coord_equal() +
  labs(x = "Wt abundance rank in cells", y = "Wt abundance rank in EVs") + theme_pub()

# C - class cross-tab (assessable in both)
xtl <- a[, .N, by = .(class_cells, class_EV)]
xtl[, `:=`(class_cells = factor(class_cells, levels = c("Loss", "NS", "Gain")),
           class_EV    = factor(class_EV,    levels = c("Loss", "NS", "Gain")))]
xtl[, kind := fcase(class_cells == "NS" & class_EV == "NS", "Unchanged",
                    class_cells == class_EV, "Concordant",
                    class_cells != "NS" & class_EV != "NS", "Opposite",
                    default = "One compartment")]
pC <- ggplot(xtl, aes(class_EV, class_cells)) +
  geom_tile(aes(fill = kind), colour = "white", linewidth = 1.2) +
  geom_text(aes(label = format(N, big.mark = ",")), size = 4.2, fontface = "bold") +
  scale_fill_manual(values = c(Concordant = "#A9DFBF", Opposite = "#F8C471",
                               "One compartment" = "grey90", Unchanged = "grey97"), name = NULL) +
  labs(x = "EV (FmdS RNAi vs Wt)", y = "Cells (Fmd vs Wt)",
       caption = sprintf("overlap OR = %.2f (Fisher p = %s)   |   concordant %d / %d changed in both (binomial p = %s)",
                         ft_overlap$estimate, fmt_p(ft_overlap$p.value), n_conc, nrow(both),
                         if (is.null(bt_dir)) "n/a" else fmt_p(bt_dir$p.value))) +
  coord_equal() + theme_pub() +
  theme(panel.grid = element_blank(), legend.position = "bottom",
        plot.caption = element_text(size = 8.5, colour = "grey30", hjust = 0.5))

# D - log2FC cells vs EV (co-tested), coloured by category
PAL_GRP <- c(Concordant = "#1E8449", Opposite = "#E67E22", "EV-specific" = "#8E44AD",
             "Cell-specific" = "#5D6D7E", Unchanged = "grey82")
q[, cat_plot := factor(sub(" (gain|loss)$", "", as.character(category)), levels = names(PAL_GRP))]
lab_d <- head(q[category %in% c("Concordant gain", "Concordant loss", "Opposite")][order(padj_cells * padj_EV)], 14)
pD <- ggplot(q, aes(log2FC_cells, log2FC_EV)) +
  geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60", linewidth = 0.3) +
  geom_point(data = q[cat_plot == "Unchanged"], colour = PAL_GRP[["Unchanged"]], size = 0.9) +
  geom_point(data = q[cat_plot != "Unchanged"], aes(colour = cat_plot), size = 1.3, alpha = 0.9) +
  ggrepel::geom_text_repel(data = lab_d, aes(label = display_gene), size = 2.5, fontface = "italic",
                           colour = "grey15", min.segment.length = 0, segment.size = 0.2,
                           segment.colour = "grey60", max.overlaps = 30, seed = 3) +
  scale_colour_manual(values = PAL_GRP, name = "changed in", drop = TRUE,
                      labels = c(Concordant = "both, same direction", Opposite = "both, opposite",
                                 "EV-specific" = "EVs only", "Cell-specific" = "cells only")) +
  annotate("label", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.1, size = 3.1, linewidth = 0,
           label = sprintf("n = %s co-tested\nPearson r = %.2f (p = %s)\nSpearman ρ = %.2f",
                           format(nrow(q), big.mark = ","), pr$estimate, fmt_p(pr$p.value), sr$estimate)) +
  labs(x = expression(log[2]~"FC cells (Fmd / Wt)"), y = expression(log[2]~"FC EV (FmdS RNAi / Wt)")) +
  theme_pub() + guides(colour = guide_legend(override.aes = list(size = 2.5)))

# E - interaction volcano: does the EV response depart from the cell response?
lab_e <- head(q[padj_delta < PADJ][order(padj_delta)], 14)
q[, resp := factor(fcoalesce(response, "same response"),
                   levels = c("more positive in EV", "more negative in EV", "same response"))]
pE <- ggplot(q, aes(delta, -log10(padj_delta), colour = resp)) +
  geom_hline(yintercept = -log10(PADJ), linetype = 2, colour = "grey45", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = 3, colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1.1, alpha = 0.8) +
  ggrepel::geom_text_repel(data = lab_e, aes(label = display_gene), size = 2.5, fontface = "italic",
                           colour = "grey15", min.segment.length = 0, segment.size = 0.2,
                           segment.colour = "grey60", max.overlaps = 30, seed = 5, show.legend = FALSE) +
  scale_colour_manual(values = c("more positive in EV" = "#C0392B", "more negative in EV" = "#2471A3",
                                 "same response" = "grey78"), name = NULL) +
  labs(x = expression(Delta*log[2]~"FC  (EV − cells)"), y = expression(-log[10]~"padj (interaction)")) +
  theme_pub() + guides(colour = guide_legend(override.aes = list(size = 2.5)))

# F - pathway NES cells vs EV (terms significant in either compartment)
ep <- nes[(sig_cells | sig_EV)]
ep[, best := pmin(fcoalesce(padj_cells, 1), fcoalesce(padj_EV, 1))]
ep <- ep[order(best)][, head(.SD, 14), by = source]
ep[, term_w := str_wrap(str_trunc(Description, 70), 40)]
epl <- melt(ep, id.vars = c("source", "ID", "term_w", "pattern"),
            measure.vars = list(NES = c("NES_cells", "NES_EV"), padj = c("padj_cells", "padj_EV")),
            variable.name = "comp")
epl[, comp := factor(c("Cells", "EV")[as.integer(comp)], levels = c("Cells", "EV"))]
epl[, sig := !is.na(padj) & padj < PADJ]
ord_e <- ep[, .(term_w, s = fcoalesce(NES_EV, NES_cells)), by = source][order(source, s)]
pF_one <- function(src) {
  d <- epl[source == src]; if (nrow(d) == 0) return(patchwork::plot_spacer())
  d[, term_w := factor(term_w, levels = unique(ord_e[source == src, term_w]))]
  seg <- dcast(d, term_w ~ comp, value.var = "NES")
  ggplot(d, aes(NES, term_w)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_segment(data = seg[!is.na(Cells) & !is.na(EV)], aes(x = Cells, xend = EV, y = term_w, yend = term_w),
                 colour = "grey70", linewidth = 0.6, inherit.aes = FALSE) +
    geom_point(aes(colour = comp, shape = sig), size = 2.8, stroke = 0.9, na.rm = TRUE) +
    scale_colour_manual(values = PAL_CMP, name = NULL) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "padj < 0.05", `FALSE` = "n.s."),
                       name = NULL, drop = FALSE) +
    labs(x = "GSEA NES (Fmd vs Wt)", y = NULL, title = if (src == "KEGG") "KEGG pathways" else "GO biological process") +
    theme_pub(10) + theme(axis.text.y = element_text(size = 8, lineheight = 0.9),
                          plot.title = element_text(size = 11), plot.title.position = "plot")
}
pF <- pF_one("KEGG") + pF_one("GO BP") + plot_layout(guides = "collect")

# assembled panel
lettered <- function(p, l, t, s) p + labs(title = sprintf("%s   %s", l, t), subtitle = s) +
  theme(plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 9.5, colour = "grey35"), plot.title.position = "plot")
PA <- lettered(pA, "A", "Quantified proteins", sprintf("cells (BHI) vs EVs  ·  %s shared", format(length(shared), big.mark = ",")))
PB <- lettered(pB, "B", "Wt abundance: cells vs EVs", "rank percentile within shared proteins (separate runs)")
PC <- lettered(pC, "C", "Fmd response class", sprintf("%s proteins assessable in both", format(nrow(a), big.mark = ",")))
PD <- lettered(pD, "D", "Fold-change concordance", "proteins limma-tested in both compartments")
PE <- lettered(pE, "E", "Compartment × genotype interaction",
               sprintf("Welch t on moderated SEs, BH  ·  %d / %d proteins differ", sum(q$padj_delta < PADJ), nrow(q)))
PF <- wrap_elements(full = pF + plot_annotation(
        title = "F   Pathway response in cells vs EVs",
        subtitle = sprintf("GSEA on signed significance, no cutoff; top 14 terms per source significant in either compartment\nNES agreement over all terms: Spearman ρ = %.2f (KEGG), %.2f (GO BP)",
                           nes_cor[source == "KEGG", spearman], nes_cor[source == "GO BP", spearman]),
        theme = theme(plot.title = element_text(face = "bold", size = 13),
                      plot.subtitle = element_text(size = 9.5, colour = "grey35"))))
panel <- (wrap_elements(full = (PA / PB) + plot_layout(heights = c(0.42, 1))) | PC | PD) /
         (PE + PF + plot_layout(widths = c(0.75, 1.6))) +
  plot_layout(heights = c(1, 1.2)) +
  plot_annotation(caption = sprintf(
    "%s (%s)  ·  cells: Fmd mutant vs Wt (BHI)  ·  EVs: FmdS RNAi vs Wt  ·  limma padj < %.2g (BH), no log2FC cutoff  ·  Gain/Loss include on/off proteins",
    cfg$reference$organism, REF, PADJ),
    theme = theme(plot.caption = element_text(size = 9.5, face = "italic", colour = "grey30", hjust = 0.5)))
save_png_pdf(panel, figure_base(cfg$integration$figure), 440, 320)

