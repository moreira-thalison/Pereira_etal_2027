#!/usr/bin/env Rscript
# ============================================================================
# 05_figS1_ev_nta.R — Supplementary Figure S1: EV characterisation by nanoparticle
# tracking analysis (NTA), Fmd (FmdS RNAi knockdown) vs Wt.
#   A  number-weighted size distribution (% per nm)
#   B  dilution-corrected (absolute) size distribution
#   C  EV stock concentration
#   D  size statistics per prep (mode, mean, D10, D50, D90)
#
# Input:  NanoSight NTA 3.4 *ExperimentSummary.csv exports in data/nta/{WT,FMD}/,
#         one per EV prep (3 Wt + 3 Fmd biological replicates, 3 videos each), and
#         data/nta/ev_prep_counts.tsv (cells, resuspension volume and dilution
#         corrections per prep; transcribed from data/nta/Quantificação EVs -Pb18.pdf).
# Output: results/ev_characterization/ev__nta__*.tsv,
#         figures/figS1_ev_nta.{png,pdf,tiff} and its sub-panels in figures/panels/figS1_ev_nta/.
#
# Concentrations: the exports say "Dilution factor ... Not recorded", so every
# concentration is the in-cuvette value. Stock concentrations are recomputed with the
# dilution written in each sample name, corrected by ev_prep_counts.tsv where the name
# is wrong (Fmd R3 was measured at 500x, not the 2000x in its file name).
# Statistics: biological replicate = EV prep (mean of its 3 videos); Welch t-test,
# n = 3 vs 3, on log10 stock concentration, and on each size statistic with BH
# across the five size statistics.
# EVs per cell (particles recovered / cells) are reported in ev__nta__per_sample.tsv;
# only Wt cells were counted, so they are not compared or plotted.
#
# Usage: Rscript scripts/05_figS1_ev_nta.R
# ============================================================================
suppressPackageStartupMessages({ library(stringr); library(magick); library(cowplot); library(ragg) })
source(file.path(Sys.getenv("FMDS_ROOT", "."), "R", "helpers.R"))
cfg <- load_cfg()
NTA <- abspath(cfg$nta$dir)
RES <- res_dir("ev_characterization")
FIGURE <- cfg$nta$figure
FIG <- panels_dir(FIGURE)
for (d in c(RES, FIG)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

COND_LVL <- c(CTRL, TEST)                               # control first everywhere
theme_strip <- theme(strip.background = element_rect(fill = "grey92", colour = NA),
                     strip.text = element_text(face = "bold"))

render_gg <- function(p, key, w_px, h_px)                # save a ggplot at exact px @300dpi (ragg = UTF-8)
  ggsave(file.path(FIG, paste0(key, ".png")), p, device = ragg::agg_png,
         width = w_px / 300, height = h_px / 300, dpi = 300, bg = "white", limitsize = FALSE)

fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))

## ---- parse one NTA ExperimentSummary.csv ----------------------------------
# The exports were re-saved in a spreadsheet: WT_2 uses decimal commas and labels
# its D10 row "SD" (values match the 10th percentile), so the size statistics are
# read by position and D10/D50/D90 are checked against the percentile table.
read_nta <- function(path) {
  L <- sub("\r$", "", iconv(readLines(path, warn = FALSE), "latin1", "UTF-8"))
  F <- strsplit(L, ";", fixed = TRUE)
  key <- vapply(F, function(x) if (length(x)) x[1] else "", "")
  comma <- any(grepl("^Concentration \\(Particles / ml\\);[0-9]+,", L))
  num <- function(x) as.numeric(if (comma) gsub(",", ".", x, fixed = TRUE) else x)
  row <- function(i, k) num(F[[i]][2:(k + 1)])
  at  <- function(lbl, from = 1) from - 1 + match(lbl, key[from:length(key)])

  desc  <- F[[at("Sample Description")]][2]
  files <- F[[at("Filename:")]][-1]; files <- files[nzchar(files)]
  nv    <- length(files)
  res   <- at("[Results]")
  conc  <- row(at("Concentration (Particles / ml)", res), nv)
  ppf   <- row(at("Particles per frame", res), nv)
  vib   <- F[[at("Vibration detected")]][2:(nv + 1)]

  s0 <- at("[Size Data]")                                # number-weighted size block comes first
  stopifnot(F[[s0 + 2]][2] == "Number", key[s0 + 3] == "Filename")
  st <- sapply(1:6, function(j) row(s0 + 3 + j, nv))     # Mean, Mode, SD, D10, D50, D90
  colnames(st) <- c("mean", "mode", "sd", "D10", "D50", "D90")
  tracks <- row(at("Valid Tracks", s0), nv)
  g0 <- at("Graph Data", s0) + 2
  g1 <- g0 - 1 + match(TRUE, !grepl("^[0-9]", L[g0:length(L)])) - 1
  G  <- do.call(rbind, lapply(F[g0:g1], function(x) num(x[1:(nv + 1)])))
  p0 <- at("Percentile", g1)
  P  <- do.call(rbind, lapply(F[(p0 + 1):(p0 + 101)], function(x) num(x[2:(nv + 1)])))
  stopifnot(max(abs(P[c(11, 51, 91), , drop = FALSE] - t(st[, c("D10", "D50", "D90")]))) < 0.15)

  cond <- if (grepl("^WT", desc)) CTRL else if (grepl("^Mutante", desc)) TEST else stop("unknown sample: ", desc)
  rep  <- as.integer(str_match(desc, if (cond == CTRL) "^WT_([0-9])" else "EVs([0-9])")[, 2])
  dil  <- as.numeric(str_match(desc, "([0-9]+)x")[, 2])
  sample <- sprintf("%s R%d", cond, rep)
  list(
    video = data.table(sample, condition = cond, replicate = rep, dilution = dil,
                       video = seq_len(nv), file = files, conc_cuvette = conc,
                       particles_per_frame = ppf, valid_tracks = tracks,
                       vibration = vib, st),
    dist  = data.table(sample, condition = cond, replicate = rep, dilution = dil,
                       video = rep(seq_len(nv), each = nrow(G)),
                       size_nm = rep(G[, 1], nv), conc_cuvette = as.vector(G[, -1])))
}

csv <- list.files(NTA, pattern = "ExperimentSummary\\.csv$", recursive = TRUE, full.names = TRUE)
csv <- csv[!startsWith(basename(csv), "._")]
nta <- lapply(csv, read_nta)
vid <- rbindlist(lapply(nta, `[[`, "video"))
dst <- rbindlist(lapply(nta, `[[`, "dist"))
stopifnot(vid[, uniqueN(sample), by = condition]$V1 == 3)

## ---- prep metadata: cells, resuspension volume, dilution ------------------
#   cells                   cells the EVs were isolated from (NA = not counted)
#   resuspension_volume_ml  volume the EV pellet was taken up in (the stock diluted for NTA)
#   dilution                NTA dilution; overrides the one in the sample name when given
cnt <- fread(abspath(cfg$nta$prep_counts), na.strings = c("", "NA"))[sample %in% vid$sample]
ov <- merge(cnt[!is.na(dilution)], unique(vid[, .(sample, dil_name = dilution)]), by = "sample")[dilution != dil_name]
for (i in seq_len(nrow(ov)))
  message(sprintf("%s: dilution %gx from %s overrides %gx in the sample name",
                  ov$sample[i], ov$dilution[i], basename(cfg$nta$prep_counts), ov$dil_name[i]))
for (x in list(vid, dst)) x[ov, on = "sample", dilution := i.dilution]

## ---- per-sample (biological replicate) values = mean of its videos --------
vid[, conc_stock := conc_cuvette * dilution]
SIZE_STATS <- c("mode", "mean", "D10", "D50", "D90")
smp <- vid[, c(list(dilution = dilution[1], n_videos = .N,
                    conc_cuvette = mean(conc_cuvette), conc_stock = mean(conc_stock),
                    particles_per_frame = mean(particles_per_frame),
                    valid_tracks = sum(valid_tracks),
                    videos_with_vibration = sum(vibration != "No")),
                 lapply(.SD, mean)),
           by = .(sample, condition, replicate), .SDcols = c(SIZE_STATS, "sd")]
smp[, condition := factor(condition, levels = COND_LVL)]
setorder(smp, condition, replicate)

dst[, conc_stock := conc_cuvette * dilution]
dsm <- dst[, .(conc_stock = mean(conc_stock)), by = .(sample, condition, replicate, size_nm)]
dsm[, pct := 100 * conc_stock / sum(conc_stock), by = sample]          # % of particles per 1-nm bin
dgr <- dsm[, .(pct = mean(pct), pct_se = sd(pct) / sqrt(.N),
               conc = mean(conc_stock), conc_se = sd(conc_stock) / sqrt(.N)),
           by = .(condition, size_nm)]
for (d in list(dsm, dgr)) d[, condition := factor(condition, levels = COND_LVL)]

## ---- statistics (Welch, n = 3 vs 3) ----------------------------------------
welch <- function(y, x) t.test(y[x == TEST], y[x == CTRL], var.equal = FALSE)
stat_size <- rbindlist(lapply(SIZE_STATS, function(m) {
  tt <- welch(smp[[m]], smp$condition)
  data.table(measure = m, Wt_mean = mean(smp[condition == CTRL][[m]]),
             Fmd_mean = mean(smp[condition == TEST][[m]]),
             diff_Fmd_Wt = unname(diff(rev(tt$estimate))),
             diff_ci_low = tt$conf.int[1], diff_ci_high = tt$conf.int[2],
             t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value)
}))
stat_size[, padj := p.adjust(p, "BH")]

tt <- welch(log10(smp$conc_stock), smp$condition)        # geometric-mean ratio Fmd / Wt
stat_conc <- data.table(measure = "stock concentration (particles/mL)",
                        Wt_mean = mean(smp[condition == CTRL, conc_stock]),
                        Fmd_mean = mean(smp[condition == TEST, conc_stock]),
                        ratio_Fmd_Wt = 10^unname(diff(rev(tt$estimate))),
                        ratio_ci_low = 10^tt$conf.int[1], ratio_ci_high = 10^tt$conf.int[2],
                        t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value)

## ---- particles recovered and EVs per cell (tables only) ---------------------
# total particles = stock concentration x resuspension volume; EVs per cell =
# total particles / cells. Only Wt cells were counted, so for each Fmd prep the
# table gives the cell number that would match the Wt mean EVs per cell.
mrg <- function(d) {
  d <- merge(d, cnt[, .(sample, cells, resuspension_volume_ml)], by = "sample", all.x = TRUE, sort = FALSE)
  d[, total_particles := conc_stock * resuspension_volume_ml][, evs_per_cell := total_particles / cells]
}
smp <- mrg(smp); vid <- mrg(vid)
setorder(smp, condition, replicate)
wt_epc <- smp[condition == CTRL & !is.na(evs_per_cell), evs_per_cell]
if (length(wt_epc) >= 2) smp[is.na(evs_per_cell), cells_for_equal_evs_per_cell := total_particles / mean(wt_epc)]

# cross-check the Wt EVs per cell against the lab's Prism file
pz <- list.files(NTA, "\\.pzfx$", full.names = TRUE); pz <- pz[!startsWith(basename(pz), "._")]
if (length(pz)) {
  x  <- paste(iconv(readLines(pz[1], warn = FALSE), "latin1", "UTF-8"), collapse = "\n")
  tb <- str_match(x, "(?s)<Title>EVs por celulas</Title>(.*?)</Table>")[, 2]
  wt <- str_match(tb, "(?s)<Title>WT</Title>\\s*<Subcolumn>(.*?)</Subcolumn>")[, 2]
  prism <- as.numeric(gsub(",", ".", str_match_all(wt, "<d>([^<]*)</d>")[[1]][, 2]))
  ours  <- smp[condition == CTRL, evs_per_cell]
  if (length(prism) == length(ours) && any(abs(ours / prism - 1) > 0.05))
    warning(sprintf("Wt EVs/cell differ from Prism (%s): %s", basename(pz[1]),
                    paste(sprintf("%.0f vs %.0f", ours, prism), collapse = ", ")))
}

fwrite(vid, file.path(RES, "ev__nta__per_video.tsv"), sep = "\t")
fwrite(smp, file.path(RES, "ev__nta__per_sample.tsv"), sep = "\t")
fwrite(dsm, file.path(RES, "ev__nta__size_distribution.tsv"), sep = "\t")
fwrite(rbind(stat_conc, stat_size, fill = TRUE, use.names = TRUE), file.path(RES, "ev__nta__stats.tsv"), sep = "\t")

## ---- A — normalised size distribution --------------------------------------
W_AB <- 1800; W_C <- 1250; W_D <- 2350
XMAX <- 500
xl <- function() scale_x_continuous(limits = c(0, XMAX), breaks = seq(0, XMAX, 100), expand = c(0, 0))
pA <- ggplot(dgr[size_nm <= XMAX], aes(size_nm, colour = condition, fill = condition)) +
  geom_line(data = dsm[size_nm <= XMAX], aes(y = pct, group = sample),
            linewidth = 0.3, alpha = 0.45) +
  geom_ribbon(aes(ymin = pct - pct_se, ymax = pct + pct_se), colour = NA, alpha = 0.22) +
  geom_line(aes(y = pct), linewidth = 0.9) +
  scale_colour_manual(values = PAL_COND, breaks = COND_LVL, name = "Condition") +
  scale_fill_manual(values = PAL_COND, breaks = COND_LVL, name = "Condition") +
  xl() + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "particle diameter (nm)", y = "particles (% per nm)") +
  theme_pub() + theme(legend.position = c(0.98, 0.97), legend.justification = c(1, 1),
                      legend.background = element_blank())
render_gg(pA, "A_size_norm", W_AB, 1250)

## ---- B — absolute (dilution-corrected) size distribution -------------------
SC <- 1e10
pB <- ggplot(dgr[size_nm <= XMAX], aes(size_nm, colour = condition, fill = condition)) +
  geom_line(data = dsm[size_nm <= XMAX], aes(y = conc_stock / SC, group = sample),
            linewidth = 0.3, alpha = 0.45) +
  geom_ribbon(aes(ymin = (conc - conc_se) / SC, ymax = (conc + conc_se) / SC), colour = NA, alpha = 0.22) +
  geom_line(aes(y = conc / SC), linewidth = 0.9) +
  scale_colour_manual(values = PAL_COND, breaks = COND_LVL, guide = "none") +
  scale_fill_manual(values = PAL_COND, breaks = COND_LVL, guide = "none") +
  xl() + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "particle diameter (nm)", y = expression("particles mL"^-1~"nm"^-1~"("*10^10*")")) +
  theme_pub()
render_gg(pB, "B_size_abs", W_AB, 1250)

## ---- C — EV stock concentration (log10), videos + preps -------------------
vid[, condition := factor(condition, levels = COND_LVL)]
gm  <- smp[, .(gm = 10^mean(log10(conc_stock))), by = condition]
lab <- sprintf("Fmd / Wt = %s (95%% CI %s–%s)\nWelch t on log10, %s",
               signif(stat_conc$ratio_Fmd_Wt, 2), signif(stat_conc$ratio_ci_low, 2),
               signif(stat_conc$ratio_ci_high, 2), fmt_p(stat_conc$p))
pC <- ggplot(smp, aes(condition, conc_stock, colour = condition)) +
  geom_crossbar(data = gm, aes(y = gm, ymin = gm, ymax = gm), width = 0.5, linewidth = 0.4,
                colour = "grey25") +
  geom_point(data = vid, position = position_jitter(width = 0.12, seed = 3),
             shape = 1, size = 1.4, alpha = 0.7) +
  geom_point(size = 3.4) +
  annotate("text", x = 1.5, y = max(vid$conc_stock) * 2.4, label = lab, size = 2.9, lineheight = 0.95) +
  scale_x_discrete(drop = FALSE) +
  scale_colour_manual(values = PAL_COND, breaks = COND_LVL, guide = "none") +
  scale_y_log10(labels = scales::label_log(), expand = expansion(mult = c(0.08, 0.12))) +
  annotation_logticks(sides = "l", linewidth = 0.25, colour = "grey40",
                      short = unit(0.6, "mm"), mid = unit(1, "mm"), long = unit(1.6, "mm")) +
  labs(x = NULL, y = expression("EV concentration (particles mL"^-1*")")) +
  theme_pub()
render_gg(pC, "C_concentration", W_C, 1300)

## ---- D — size statistics per prep ------------------------------------------
MET_LAB <- c(mode = "Mode", mean = "Mean", D10 = "D10", D50 = "D50", D90 = "D90")
sl <- melt(smp, id.vars = c("sample", "condition"), measure.vars = SIZE_STATS,
           variable.name = "measure", value.name = "nm")
sl[, measure := factor(MET_LAB[as.character(measure)], levels = MET_LAB)]
sm <- sl[, .(m = mean(nm), s = sd(nm)), by = .(measure, condition)]
pl <- copy(stat_size)[, measure := factor(MET_LAB[measure], levels = MET_LAB)]
pl <- merge(pl, sl[, .(y = max(nm)), by = measure], by = "measure")
pD <- ggplot(sl, aes(condition, nm, colour = condition)) +
  geom_errorbar(data = sm, aes(y = m, ymin = m - s, ymax = m + s), width = 0.22,
                linewidth = 0.4, colour = "grey25") +
  geom_crossbar(data = sm, aes(y = m, ymin = m, ymax = m), width = 0.5, linewidth = 0.4,
                colour = "grey25") +
  geom_point(size = 2.6, position = position_jitter(width = 0.08, seed = 5)) +
  geom_text(data = pl, aes(x = 1.5, y = y * 1.12, label = sprintf("padj = %.2f", padj)),
            inherit.aes = FALSE, size = 2.8, colour = "grey25") +
  facet_wrap(~ measure, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = PAL_COND, breaks = COND_LVL, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.14))) +
  labs(x = NULL, y = "diameter (nm)") +
  theme_pub() + theme_strip
render_gg(pD, "D_size_stats", W_D, 1300)

## ---- assemble the panel: [A B] / [C D] --------------------------------------
STRIP_PX <- 150                       # px above each image for letter + title + subtitle
cell <- function(key, letter, title, subtitle, cw, ch) {   # cw, ch = image width / height in px
  img <- image_read(file.path(FIG, paste0(key, ".png")))
  H   <- ch + STRIP_PX
  tx  <- 86 / cw + 0.004                                # start title ~86px right of the left edge
  ggdraw() +
    draw_image(img, x = 0, y = 0, width = 1, height = ch / H, valign = 1, halign = 0.5) +
    draw_label(letter,   x = 12 / cw, y = 1 - 8 / H,  hjust = 0, vjust = 1, fontface = "bold", size = 19) +
    draw_label(title,    x = tx,      y = 1 - 14 / H, hjust = 0, vjust = 1, fontface = "bold", size = 14) +
    draw_label(subtitle, x = tx,      y = 1 - 84 / H, hjust = 0, vjust = 1, colour = "grey35", size = 10.5)
}
n_w <- sum(smp$condition == CTRL); n_f <- sum(smp$condition == TEST)
A <- cell("A_size_norm", "A", "EV size distribution",
          sprintf("Number-weighted, %% per prep  ·  mean ± SE, n = %d vs %d", n_w, n_f), W_AB, 1250)
B <- cell("B_size_abs",  "B", "EV size distribution — absolute",
          "Dilution-corrected  ·  mean ± SE; thin lines = preps", W_AB, 1250)
C <- cell("C_concentration", "C", "EV concentration",
          "Dilution-corrected  ·  ● prep, ○ video; bar = geo. mean", W_C, 1300)
D <- cell("D_size_stats", "D", "EV size statistics",
          "Mean of 3 videos per prep  ·  mean ± SD  ·  Welch t, BH over 5 statistics", W_D, 1300)
row1 <- plot_grid(A, B, nrow = 1, rel_widths = c(W_AB, W_AB))
row2 <- plot_grid(C, D, nrow = 1, rel_widths = c(W_C, W_D))
rh <- c(1250, 1300) + STRIP_PX
footer <- ggdraw() + draw_label(
  sprintf("Paracoccidioides extracellular vesicles, Fmd (FmdS RNAi knockdown) vs Wt  ·  NanoSight NTA 3.4, FTLA, %d videos per prep  ·  n = %d vs %d EV preps",
          max(smp$n_videos), n_w, n_f),
  x = 0.5, y = 0.5, size = 10, colour = "grey30", fontface = "italic")

FOOT_PX <- 110
body <- plot_grid(row1, row2, ncol = 1, rel_heights = rh)
full <- plot_grid(body, footer, ncol = 1, rel_heights = c(sum(rh), FOOT_PX)) +
  theme(plot.background = element_rect(fill = "white", colour = NA))

Wtot <- 3600; Htot <- sum(rh) + FOOT_PX
base <- figure_base(FIGURE)
ggsave(paste0(base, ".png"), full, device = ragg::agg_png,
       width = Wtot / 300, height = Htot / 300, dpi = 300, bg = "white", limitsize = FALSE)
# cairo is unavailable in this R (no X11 libs): derive PDF + LZW TIFF from the ragg PNG.
png_img <- image_read(paste0(base, ".png"))
image_write(png_img, paste0(base, ".pdf"),  format = "pdf",  density = "300x300")
image_write(png_img, paste0(base, ".tiff"), format = "tiff", compression = "LZW", density = "300x300")

message(sprintf("done NTA: panel %.0f x %.0f px  (Fmd/Wt concentration %.3f, %s)",
                Wtot, Htot, stat_conc$ratio_Fmd_Wt, fmt_p(stat_conc$p)))
