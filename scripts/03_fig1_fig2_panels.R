#!/usr/bin/env Rscript
# ============================================================================
# 03_fig1_fig2_panels.R — manuscript Figures 1 and 2 from the saved outputs of
# 01_de.R and 02_enrichment.R (no statistics are recomputed).
#   cells    (Fig. 1): [A PCA, B heatmap] / [C counts, D volcano] / [E Venn, F nitrogen]
#   Vesicles (Fig. 2): [A PCA, B heatmap, C counts] / [D volcano, E nitrogen] /
#                      [F KEGG + GO BP enrichment, full width]
# Nitrogen panel: the mechanism target list config/nitrogen_panel.tsv
# (in_figure = yes targets, grouped by module; loader in R/nitrogen_panel.R).
# Writes figures/<figure>.{png,pdf,tiff} (fig1_cells or fig2_vesicles) and its
# sub-panel PNGs in figures/panels/<figure>/.
#
# Usage: Rscript scripts/03_fig1_fig2_panels.R [--experiment cells|vesicles]
#        (cells = Fig. 1, the default; vesicles = Fig. 2)
# ============================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(ComplexHeatmap); library(circlize); library(grid)
  library(stringr); library(VennDiagram); library(futile.logger)
  library(magick); library(cowplot); library(ragg); library(patchwork)
})
source(file.path(Sys.getenv("FMDS_ROOT", "."), "R", "helpers.R"))
source(file.path(ROOT, "R", "nitrogen_panel.R"))
flog.threshold(ERROR, name = "VennDiagramLogger")   # mute VennDiagram's per-call log files

cfg    <- load_cfg()
EXP    <- experiment_arg(cfg)
VES    <- EXP == "vesicles"
REF    <- cfg$reference$name
FIGURE <- cfg$experiments[[EXP]]$figure
STD    <- panels_dir(FIGURE)                         # sub-panel PNGs
dir.create(STD, showWarnings = FALSE, recursive = TRUE)
PADJ   <- cfg$thresholds$padj

HEAT_RAMP <- c(PAL_REG[["Down"]], "white", PAL_REG[["Up"]])   # diverging blue-white-red
COND_LVL  <- c(CTRL, TEST)                                    # control first everywhere

render_gg <- function(p, key, w_px, h_px)                # save a ggplot at exact px @300dpi (ragg = UTF-8)
  ggsave(file.path(STD, paste0(key, ".png")), p, device = ragg::agg_png,
         width = w_px / 300, height = h_px / 300, dpi = 300, bg = "white", limitsize = FALSE)

condition_of <- function(x) ifelse(is_test(cfg, x), TEST, CTRL)
rep_lab      <- function(x) toupper(str_extract(x, "[Rr][0-9]"))   # R1 (cells) / r1 (vesicles)
short_lab    <- function(x) paste(condition_of(x), rep_lab(x))

## ---- per-experiment image sizes (px @300 dpi): w = width, h = height --------------
SZ <- if (VES) list(A = c(1000, 1000), B = c(1600, 1000), C = c(1000, 1000), D = c(1450, 1500),
                    N = c(2150, 1500)) else
               list(A = c(1350, 1050), B = c(2250, 1050), C = c(1400, 1300), D = c(2200, 1300),
                    V = c(1500, 1400), N = c(2100, 1400))
N_KEY <- if (VES) "E_nitrogen" else "F_nitrogen"   # panel letter of the nitrogen heatmap

## ---- load saved data -------------------------------------------------------
M    <- read_vsn(EXP)
grp  <- factor(condition_of(colnames(M)), levels = COND_LVL)
de   <- read_de(EXP)
oo   <- read_onoff(EXP)
meta <- read_meta(EXP)
ann  <- read_samples(EXP)

nup <- sum(de$regulation == "Up"); ndn <- sum(de$regulation == "Down")
cc  <- M[stats::complete.cases(M), , drop = FALSE]
n_cc <- nrow(cc)
com  <- function(x) formatC(x, big.mark = ",", format = "d")

# ============================================================================
# A — PCA (complete-case, VSN)
# ============================================================================
pc <- prcomp(t(cc), scale. = TRUE); ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
sc <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], Condition = grp,
                 rep = rep_lab(colnames(M)))
pA <- ggplot(sc, aes(PC1, PC2, colour = Condition)) +
  geom_point(size = 3.6) +
  ggrepel::geom_text_repel(aes(label = rep), size = 3.1, show.legend = FALSE,
                           min.segment.length = 0, seed = 1) +
  scale_colour_manual(values = PAL_COND, breaks = COND_LVL) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2])) +
  theme_pub()
render_gg(pA, "A_pca", SZ$A[1], SZ$A[2])

# ============================================================================
# C — DE counts (limma up/down + on/off)
# ============================================================================
cnt <- rbind(
  data.table(cat = c("Down", "Up"),
             n = c(ndn, nup), kind = "limma"),
  data.table(cat = c("Fmd_only", "Wt_only"),
             n = c(sum(oo$status == "Fmd_only"), sum(oo$status == "Wt_only")), kind = "on/off"))
cnt[, cat := factor(cat, levels = c("Down", "Up", "Fmd_only", "Wt_only"))]
cnt[, kind := factor(kind, levels = c("limma", "on/off"))]
pC <- ggplot(cnt, aes(cat, n, fill = cat)) +
  geom_col(width = 0.72) +
  facet_grid(~ kind, scales = "free_x", space = "free") +
  geom_text(aes(label = n), vjust = -0.35, size = 3.4) +
  scale_fill_manual(values = c(Down = PAL_REG[["Down"]], Up = PAL_REG[["Up"]],
                               Fmd_only = PAL_COND[["Fmd"]], Wt_only = PAL_COND[["Wt"]]),
                    guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "proteins") +
  theme_pub() + theme(strip.background = element_rect(fill = "grey92", colour = NA),
                      strip.text = element_text(face = "bold"))
render_gg(pC, "C_count", SZ$C[1], SZ$C[2])

## ---- nitrogen panel membership (mechanism target list, in_figure = yes) -------
panel <- load_nitrogen_panel()                          # keyed on Pb18 locus tags (padg_id)
stopifnot(cfg$reference$locus_prefix == "PADG_")
pan <- copy(panel)
pan[, locus_id := padg_id]
# meta holds every quantified protein, so a target with too few values for limma
# or on/off is still found (it is drawn as "partial").
pan[, protein_id := meta$protein_id[match(locus_id, meta$locus_id)]]
pan <- pan[!is.na(protein_id) & protein_id %in% rownames(M)]
setorder(pan, category)
pan[, category := droplevels(category)]
pan[, rowlab := sprintf("%s (%s)", label, locus_id)]
n_panel_detected <- nrow(pan)
n_prov_shown <- sum(pan$provisional == "yes")
# heatmap height grows with the number of rows; the row it sits in grows with it
SZ$N[2] <- max(SZ$N[2], 330 + 44 * nrow(pan) + 14 * nlevels(pan$category))
if (VES) SZ$D[2] <- SZ$N[2] else SZ$V[2] <- SZ$N[2]

# ============================================================================
# D — volcano (padj < 0.05, no log2FC cutoff), top-15 significant labelled
# ============================================================================
de[, neglp := -log10(padj)]
de[, Regulation := factor(regulation, levels = c("Up", "Down", "NS"))]
sig  <- de[regulation != "NS"][order(padj)]
top15 <- head(sig$protein_id, 15)
de[, lab := ifelse(protein_id %in% top15, display_gene, NA_character_)]
pD <- ggplot(de, aes(log2FC, neglp, colour = Regulation)) +
  geom_hline(yintercept = -log10(PADJ), linetype = 2, colour = "grey45", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = 3, colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1.5, alpha = 0.8) +
  ggrepel::geom_text_repel(aes(label = lab), size = 2.7, fontface = "italic",
                           colour = "grey15", max.overlaps = 20, min.segment.length = 0,
                           segment.size = 0.2, segment.colour = "grey70", seed = 7,
                           show.legend = FALSE) +
  scale_colour_manual(values = PAL_REG, breaks = c("Up", "Down", "NS")) +
  labs(x = expression(log[2]~"FC (Fmd / Wt)"), y = expression(-log[10]~"padj")) +
  theme_pub()
render_gg(pD, "D_volcano", SZ$D[1], SZ$D[2])

# ============================================================================
# B — global abundance clustering (complete-case, VSN z-score), ComplexHeatmap
# ============================================================================
rv  <- matrixStats::rowSds(cc); ccz <- cc[is.finite(rv) & rv > 0, , drop = FALSE]
Zb  <- t(scale(t(ccz))); colnames(Zb) <- short_lab(colnames(ccz))
col_ann_b <- HeatmapAnnotation(Condition = grp,
                col = list(Condition = PAL_COND[COND_LVL]),
                annotation_name_gp = gpar(fontsize = 9),
                annotation_legend_param = list(Condition = list(title = "Condition")))
htB <- Heatmap(Zb, name = "z-score (VSN)",
               col = colorRamp2(c(-2, 0, 2), HEAT_RAMP),
               top_annotation = col_ann_b,
               show_row_names = FALSE, show_column_names = TRUE,
               column_names_gp = gpar(fontsize = 9), column_names_rot = 45, column_names_centered = TRUE,
               show_row_dend = TRUE, show_column_dend = TRUE,
               row_dend_width = unit(6, "mm"), column_dend_height = unit(8, "mm"),
               column_title = NULL,
               heatmap_legend_param = list(direction = "vertical"))
agg_png(file.path(STD, "B_heatmap.png"), width = SZ$B[1], height = SZ$B[2], units = "px", res = 300)
draw(htB, merge_legends = TRUE, padding = unit(c(2, 2, 2, 2), "mm")); dev.off()

# ============================================================================
# Nitrogen-metabolism panel (F in cells, E in EVs), ComplexHeatmap
# ============================================================================
ann_e <- ann[sample_name %in% colnames(M)][order(match(condition, COND_LVL), sample_name)]
subE  <- M[pan$protein_id, ann_e$sample_name, drop = FALSE]
rownames(subE) <- pan$rowlab; colnames(subE) <- rep_lab(ann_e$sample_name)
rm_ <- rowMeans(subE, na.rm = TRUE); rsd_ <- apply(subE, 1, sd, na.rm = TRUE)
rsd_[!is.finite(rsd_) | rsd_ == 0] <- NA_real_
Ze  <- (subE - rm_) / rsd_
# bar and detection label come from the same protein as the heatmap row
i_de  <- match(pan$protein_id, de$protein_id); lfc <- de$log2FC[i_de]; reg <- de$regulation[i_de]
onoff <- oo$status[match(pan$protein_id, oo$protein_id)]
fill  <- fifelse(reg %in% c("Up", "Down"), PAL_REG[reg], "grey70", na = "grey70")
ylim  <- if (all(is.na(lfc))) c(-1, 1) else range(c(0, lfc), na.rm = TRUE)   # keep the zero baseline in view
n_c <- rowSums(!is.na(subE[, ann_e$condition == CTRL, drop = FALSE]))
n_t <- rowSums(!is.na(subE[, ann_e$condition == TEST, drop = FALSE]))
detect_lab <- ifelse(!is.na(onoff), onoff,
               ifelse(is.na(lfc), sprintf("partial %d/%d", n_c, n_t), "quantified"))
col_ann_e <- HeatmapAnnotation(Condition = ann_e$condition,
               col = list(Condition = PAL_COND[COND_LVL]),
               annotation_name_side = "left", annotation_name_gp = gpar(fontsize = 9),
               annotation_legend_param = list(Condition = list(title = "Condition")))
row_ann_e <- rowAnnotation(
  `log2FC\nFmd/Wt` = anno_barplot(ifelse(is.na(lfc), 0, lfc), ylim = ylim,
                        gp = gpar(fill = fill, col = NA), width = unit(2.0, "cm")),
  Detection = anno_text(detect_lab, gp = gpar(fontsize = 7, col = "grey25")),
  annotation_name_gp = gpar(fontsize = 8), annotation_name_rot = 0, gap = unit(2.5, "mm"))
htE <- Heatmap(Ze, name = "z-score (VSN)", col = colorRamp2(c(-2, 0, 2), HEAT_RAMP), na_col = "grey90",
               width = unit(ncol(Ze) * 5.5, "mm"),   # fixed body width: labels must not squeeze it
               row_dend_width = unit(4, "mm"),
               top_annotation = col_ann_e, right_annotation = row_ann_e,
               cluster_columns = FALSE, column_split = factor(ann_e$condition, levels = COND_LVL),
               row_split = pan$category, cluster_row_slices = FALSE,
               row_title = str_wrap(levels(pan$category), 24),   # 2-line titles fit the cell
               row_title_rot = 0, row_title_gp = gpar(fontsize = 9, fontface = "bold"),
               row_names_side = "left", row_names_gp = gpar(fontsize = 8),
               show_column_names = FALSE,
               column_title = COND_LVL, column_title_gp = gpar(fontsize = 10, fontface = "bold"),
               column_gap = unit(2.5, "mm"),
               heatmap_legend_param = list(direction = "vertical"))
agg_png(file.path(STD, paste0(N_KEY, ".png")), width = SZ$N[1], height = SZ$N[2], units = "px", res = 300)
draw(htE, merge_legends = TRUE, padding = unit(c(2, 2, 2, 2), "mm")); dev.off()

# ============================================================================
# cells: E — DEP categories (4-set Venn: Up / Down / Fmd-only / Wt-only), title-less.
#     The four categories are mutually exclusive by construction (on/off proteins
#     are never limma-tested), so every intersection is 0.
# ============================================================================
VENN_FILL <- c(Up = PAL_REG[["Up"]], Down = PAL_REG[["Down"]],
               Fmd_only = PAL_COND[["Fmd"]], Wt_only = PAL_COND[["Wt"]])
venn_sets <- list(
  Up       = de[regulation == "Up",   protein_id],
  Down     = de[regulation == "Down", protein_id],
  Fmd_only = oo[status == "Fmd_only", protein_id],
  Wt_only  = oo[status == "Wt_only",  protein_id])
venn_sets <- lapply(venn_sets, function(x) unique(x[!is.na(x)]))
n_dep <- sum(lengths(venn_sets))
if (!VES) {
  vg <- venn.diagram(
    x = venn_sets, filename = NULL,
    category.names = sprintf("%s\n(n=%d)", names(venn_sets), lengths(venn_sets)),
    fill = unname(VENN_FILL[names(venn_sets)]), alpha = 0.45,
    col = "grey30", lwd = 1.1,
    cex = 1.0, fontface = "bold", fontfamily = "sans",
    cat.cex = 0.95, cat.fontface = "bold", cat.fontfamily = "sans",
    cat.col = unname(VENN_FILL[names(venn_sets)]),
    margin = 0.12, print.mode = "raw", disable.logging = TRUE)
  # square Venn, centred vertically in a cell as tall as the nitrogen heatmap
  agg_png(file.path(STD, "E_venn.png"), width = SZ$V[1], height = SZ$V[2], units = "px", res = 300)
  grid.newpage(); grid.rect(gp = gpar(fill = "white", col = NA))
  pushViewport(viewport(width = 1, height = unit(1400 / SZ$V[2], "npc"))); grid.draw(vg); popViewport()
  dev.off()
}

# ============================================================================
# Vesicles: F — KEGG + GO BP enrichment (ORA on gained/lost sets + GSEA), from
#     the 02_enrichment.R tables (a missing table = no significant term).
# ============================================================================
ENR_TOP <- 8                                            # terms shown per direction per source
if (VES) {
  METHODS <- c("ORA gained", "ORA lost", "GSEA")
  read_enr <- function(file, method, source) {
    f <- file.path(res_dir(EXP), file)
    if (!file.exists(f)) return(NULL)
    d <- fread(f, sep = "\t", quote = "", na.strings = c("", "NA"))
    if (nrow(d) == 0) return(NULL)
    if (method == "GSEA") {
      n <- lengths(strsplit(d$core_enrichment, "/")); s <- sign(d$NES)
    } else {
      n <- d$Count; s <- if (method == "ORA gained") 1 else -1
    }
    data.table(source = source, method = method, ID = d$ID, term = d$Description,
               padj = d$p.adjust, n = n, sign = s)
  }
  enr <- rbindlist(list(
    read_enr(sprintf("prot__enrich__%s_up__kegg_ora.tsv",    CONTRAST), "ORA gained", "KEGG"),
    read_enr(sprintf("prot__enrich__%s_down__kegg_ora.tsv",  CONTRAST), "ORA lost",   "KEGG"),
    read_enr(sprintf("prot__enrich__%s__kegg_gsea.tsv",      CONTRAST), "GSEA",       "KEGG"),
    read_enr(sprintf("prot__enrich__%s_up__go_bp_ora.tsv",   CONTRAST), "ORA gained", "GO BP"),
    read_enr(sprintf("prot__enrich__%s_down__go_bp_ora.tsv", CONTRAST), "ORA lost",   "GO BP"),
    read_enr(sprintf("prot__enrich__%s__go_bp_gsea.tsv",     CONTRAST), "GSEA",       "GO BP")))
  if (nrow(enr) == 0) enr <- data.table(source = character(), method = character(), ID = character(),
                                        term = character(), padj = numeric(), n = integer(), sign = numeric())
  enr[, score := sign * -log10(padj)]
  enr[, method := factor(method, levels = METHODS)]
  # per term: its best (lowest-padj) record sets the direction; keep the top ENR_TOP per direction
  best <- enr[order(padj)][, .SD[1], by = .(source, ID)]
  n_terms <- best[, .N, by = source]; n_terms <- setNames(n_terms$N, n_terms$source)
  shown <- best[, rbind(head(.SD[sign > 0], ENR_TOP), head(.SD[sign < 0], ENR_TOP)), by = source]
  enr_s <- enr[shown[, .(source, ID)], on = .(source, ID)]
  enr_s[, term_w := str_wrap(str_trunc(term, 84), 46)]              # <= 2 lines per label
  FILL_CAP <- 5                                         # colour saturates at padj 1e-5 (OXPHOS ~1e-16 would wash out the rest)
  size_lim <- range(c(1, enr_s$n), na.rm = TRUE)
  enr_plot <- function(src) {
    d <- enr_s[source == src]
    ttl <- if (src == "KEGG") "KEGG pathways" else "GO biological process"
    nt  <- if (is.na(n_terms[src])) 0L else unname(n_terms[src])
    sub <- sprintf("%d significant term%s%s", nt, if (nt == 1) "" else "s",
                   if (nt > nrow(unique(enr_s[source == src, .(ID)]))) sprintf(", %d shown", uniqueN(enr_s[source == src, ID])) else "")
    if (nrow(d) == 0)
      return(ggplot() + annotate("text", x = 0, y = 0, label = "no term at padj < 0.05",
                                 colour = "grey45", size = 3.6) +
               labs(title = ttl, subtitle = sub) + theme_void(base_size = 11) +
               theme(plot.title = element_text(face = "bold", size = 11, hjust = 0),
                     plot.subtitle = element_text(size = 9, colour = "grey35", hjust = 0)))
    ord <- d[, .(s = score[which.min(padj)]), by = term_w][order(s), term_w]   # lost at bottom, gained at top
    d[, term_w := factor(term_w, levels = ord)]
    ggplot(d, aes(method, term_w)) +
      geom_point(aes(size = n, fill = score), shape = 21, colour = "grey25", stroke = 0.3) +
      scale_x_discrete(drop = FALSE, labels = c(`ORA gained` = "ORA\ngained", `ORA lost` = "ORA\nlost", GSEA = "GSEA")) +
      scale_fill_gradient2(low = PAL_REG[["Down"]], mid = "white", high = PAL_REG[["Up"]], midpoint = 0,
                           limits = c(-FILL_CAP, FILL_CAP), oob = scales::squish,
                           breaks = c(-FILL_CAP, -2.5, 0, 2.5, FILL_CAP),
                           labels = c(sprintf("≤ −%d", FILL_CAP), "−2.5", "0", "2.5", sprintf("≥ %d", FILL_CAP)),
                           name = "−log10 padj\n(+ higher in Fmd\n − lower in Fmd)") +
      scale_size_continuous(range = c(2.2, 7), limits = size_lim, name = "proteins") +
      labs(x = NULL, y = NULL, title = ttl, subtitle = sub) +
      theme_pub(10) +
      theme(plot.title = element_text(face = "bold", size = 11, hjust = 0),
            plot.subtitle = element_text(size = 9, colour = "grey35", hjust = 0),
            plot.title.position = "plot",
            axis.text.y = element_text(size = 8.5, lineheight = 0.9),
            axis.text.x = element_text(size = 9),
            panel.grid.major = element_line(colour = "grey92", linewidth = 0.3))
  }
  pF <- wrap_plots(enr_plot("KEGG"), enr_plot("GO BP"), nrow = 1) + plot_layout(guides = "collect")
  n_rows_F <- max(c(1, enr_s[, uniqueN(ID), by = source]$V1))
  F_H <- max(950, 330 + 92 * n_rows_F)
  render_gg(pF, "F_enrichment", 3600, F_H)
}

# ============================================================================
# assemble the panel
# ============================================================================
STRIP_PX <- 150                       # px above each image for letter + title + subtitle
cell <- function(key, letter, title, subtitle, cw, ch) {   # cw, ch = image width / height in px
  img <- image_read(file.path(STD, paste0(key, ".png")))
  H   <- ch + STRIP_PX
  tx  <- 86 / cw + 0.004                                # start title ~86px right of the left edge
  ggdraw() +
    draw_image(img, x = 0, y = 0, width = 1, height = ch / H, valign = 1, halign = 0.5) +
    draw_label(letter,   x = 12 / cw, y = 1 - 8 / H,  hjust = 0, vjust = 1, fontface = "bold", size = 19) +
    draw_label(title,    x = tx,      y = 1 - 14 / H, hjust = 0, vjust = 1, fontface = "bold", size = 14) +
    draw_label(subtitle, x = tx,      y = 1 - 84 / H, hjust = 0, vjust = 1, colour = "grey35", size = 10.5)
}
A  <- cell("A_pca",      "A", "Principal component analysis",
           sprintf("Complete-case proteins (n = %s) · VSN", com(n_cc)), SZ$A[1], SZ$A[2])
B  <- cell("B_heatmap",  "B", "Global abundance clustering",
           sprintf("Complete-case proteins (n = %s) · VSN z-score", com(n_cc)), SZ$B[1], SZ$B[2])
C  <- cell("C_count",    "C", "Differential abundance",
           sprintf("limma padj < %.2g (BH)  ·  on/off detection", PADJ), SZ$C[1], SZ$C[2])
D  <- cell("D_volcano",  "D", "Volcano — Fmd vs Wt",
           sprintf("padj < %.2g (BH), no log2FC cutoff  ·  %d up, %d down", PADJ, nup, ndn), SZ$D[1], SZ$D[2])
Nn <- cell(N_KEY, if (VES) "E" else "F", "Nitrogen-metabolism panel",
           sprintf("%d/%d mechanism targets detected%s  ·  VSN z-score, log2FC Fmd/Wt",
                   n_panel_detected, nrow(panel), if (n_prov_shown) "  ·  * provisional symbol" else ""),
           SZ$N[1], SZ$N[2])
if (VES) {
  Fe <- cell("F_enrichment", "F", "Functional enrichment — KEGG and GO biological process",
             sprintf("ORA of gained / lost sets (limma + on/off) vs identified-protein background  ·  GSEA on signed significance  ·  BH padj < %.2g  ·  top %d per direction shown",
                     PADJ, ENR_TOP), 3600, F_H)
  row1 <- plot_grid(A, B, C, nrow = 1, rel_widths = c(SZ$A[1], SZ$B[1], SZ$C[1]))
  row2 <- plot_grid(D, Nn,   nrow = 1, rel_widths = c(SZ$D[1], SZ$N[1]))
  row3 <- Fe
  rh <- c(SZ$A[2], SZ$N[2], F_H) + STRIP_PX
} else {
  E  <- cell("E_venn",     "E", "DEP categories",
             sprintf("%d DEPs  ·  mutually exclusive (all intersections = 0)", n_dep), SZ$V[1], SZ$V[2])
  row1 <- plot_grid(A, B,  nrow = 1, rel_widths = c(SZ$A[1], SZ$B[1]))
  row2 <- plot_grid(C, D,  nrow = 1, rel_widths = c(SZ$C[1], SZ$D[1]))
  row3 <- plot_grid(E, Nn, nrow = 1, rel_widths = c(SZ$V[1], SZ$N[1]))
  rh <- c(SZ$A[2], SZ$C[2], SZ$N[2]) + STRIP_PX
}
footer <- ggdraw() + draw_label(
  sprintf("%s (%s)  ·  %s  ·  limma moderated-t, padj < %.2g (BH), no log2FC cutoff  ·  VSN, no imputation",
          cfg$reference$organism, REF,
          if (VES) "extracellular vesicles, Fmd (FmdS RNAi knockdown) vs Wt" else "Fmd (formamidase mutant) vs Wt",
          PADJ),
  x = 0.5, y = 0.5, size = 10, colour = "grey30", fontface = "italic")

FOOT_PX <- 110
body <- plot_grid(row1, row2, row3, ncol = 1, rel_heights = rh)
full <- plot_grid(body, footer, ncol = 1, rel_heights = c(sum(rh), FOOT_PX)) +
  theme(plot.background = element_rect(fill = "white", colour = NA))

Wtot <- 3600
Htot <- sum(rh) + FOOT_PX
base <- figure_base(FIGURE)
ggsave(paste0(base, ".png"), full, device = ragg::agg_png,
       width = Wtot/300, height = Htot/300, dpi = 300, bg = "white", limitsize = FALSE)
# cairo is unavailable in this R (no X11 libs); the panel is a raster composite, so
# derive the PDF + LZW TIFF from the ragg PNG (correct glyphs, 300 dpi print-ready).
png_img <- image_read(paste0(base, ".png"))
image_write(png_img, paste0(base, ".pdf"),  format = "pdf",  density = "300x300")
image_write(png_img, paste0(base, ".tiff"), format = "tiff", compression = "LZW", density = "300x300")
message(sprintf("done %s %s: panel %.0f x %.0f px  (n_cc=%d, up=%d, down=%d, DEPs=%d, nitrogen %d/%d)",
                REF, EXP, Wtot, Htot, n_cc, nup, ndn, n_dep,
                n_panel_detected, nrow(panel)))
