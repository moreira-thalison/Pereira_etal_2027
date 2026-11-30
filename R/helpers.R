# ============================================================================
# helpers.R — shared code for the FmdS label-free proteomics figure pipeline (cells DIA, vesicles DDA).
# Sourced by every script in scripts/.
#
# Method (locked): VSN normalisation, NO imputation. limma moderated t (control =
# Wt), reported only for proteins with >= min_valid replicates in BOTH groups,
# with BH FDR recomputed over that reported set; padj < 0.05, no log2FC cutoff.
# Proteins present in one group and absent from the other go to a separate
# on/off table. KEGG + GO BP enrichment ranks proteins by signed significance
# sign(log2FC) * -log10(p); both gene-set collections are cached in data/reference/.
# ============================================================================
suppressPackageStartupMessages({ library(data.table); library(yaml); library(ggplot2) })

# Repository root: $FMDS_ROOT if set, else the working directory.
ROOT <- normalizePath(Sys.getenv("FMDS_ROOT", "."), mustWork = TRUE)
if (!file.exists(file.path(ROOT, "config", "project_config.yml")))
  stop("project root not found: run from the repository root or set FMDS_ROOT")

# The contrast is fixed by the study design; tables, columns and figure labels use these names.
TEST <- "Fmd"; CTRL <- "Wt"
CONTRAST <- paste0(TEST, "_vs_", CTRL)

# ---- config and paths ----------------------------------------------------------
load_cfg <- function() yaml::read_yaml(file.path(ROOT, "config", "project_config.yml"))

# get_arg("--experiment", "cells")
get_arg <- function(flag, default = NULL) {
  a <- commandArgs(TRUE); i <- match(flag, a)
  if (!is.na(i) && i < length(a)) a[i + 1] else default
}

# --experiment cells|vesicles (default cells), validated against the config
experiment_arg <- function(cfg) {
  exp <- get_arg("--experiment", "cells")
  if (!exp %in% names(cfg$experiments)) stop("unknown experiment: ", exp)
  exp
}

abspath <- function(p) if (grepl("^/", p)) p else file.path(ROOT, p)

# results/<experiment>/ holds every table and object of one experiment (or of the integration)
res_dir     <- function(exp) file.path(ROOT, "results", exp)
# figures/<figure>.{png,pdf,tiff}; its sub-panels in figures/panels/<figure>/
figure_base <- function(figure) file.path(ROOT, "figures", figure)
panels_dir  <- function(figure) file.path(ROOT, "figures", "panels", figure)
is_test     <- function(cfg, sample_names) grepl(cfg$design$test_pattern, sample_names)

# canonical per-experiment tables written by build_analysis()
read_de      <- function(exp) fread(file.path(res_dir(exp), sprintf("prot__de__%s__results.tsv", CONTRAST)), na.strings = c("", "NA"))
read_onoff   <- function(exp) fread(file.path(res_dir(exp), sprintf("prot__onoff__%s__uniquely_detected.tsv", CONTRAST)), na.strings = c("", "NA"))
read_samples <- function(exp) fread(file.path(res_dir(exp), "sample_annotation.tsv"), sep = "\t")
read_meta    <- function(exp) readRDS(file.path(res_dir(exp), "prot_objects.rds"))$meta   # every quantified protein
read_vsn     <- function(exp) {
  vdt <- fread(file.path(res_dir(exp), "prot__vsn__all__matrix.tsv"), sep = "\t")
  M <- as.matrix(vdt[, -1]); rownames(M) <- vdt[[1]]
  M
}

# ---- shared figure style -----------------------------------------------------
PAL_COND <- c(Fmd = "#E67E22", Wt = "#34495E")          # condition (mutant / control)
PAL_REG  <- c(Up = "#C0392B", Down = "#2471A3", NS = "grey75")
theme_pub <- function(base = 11)
  theme_bw(base_size = base) +
  theme(panel.grid.minor = element_blank(),
        legend.title     = element_text(face = "bold", size = base),
        legend.text      = element_text(size = base - 1),
        legend.key.size  = unit(4.2, "mm"),
        plot.title       = element_text(face = "bold", size = base + 1),
        plot.subtitle    = element_text(size = base - 1, colour = "grey35"),
        plot.margin      = margin(8, 10, 8, 10))

# ---- UniProt accession -> locus tag / symbol ---------------------------------
fasta_gene_map <- function(fasta_path) {
  h <- grep("^>", readLines(fasta_path), value = TRUE)
  data.table(
    acc = sub("^>[a-z]+\\|([^|]+)\\|.*", "\\1", h),
    gn  = ifelse(grepl("GN=", h), sub(".*GN=([^ ]+).*", "\\1", h), NA_character_))
}

# Named Swiss-Prot entries carry their symbol in FASTA GN= (C1FYD2 GN=SEC11), so
# their locus tag (PADG_00808) is only in the UniProt TSV gene-name columns.
# Returns the first token matching the locus prefix, NA when there is none
# (the mitochondrially encoded cox1/nad1/atp6 have no nuclear ORF tag).
uniprot_locus_map <- function(tsv_path, locus_prefix) {
  pm <- fread(tsv_path, sep = "\t", quote = "", na.strings = c("", "NA"))
  cols <- intersect(c("gene_id", "Gene Names (ordered locus)", "Gene Names"), names(pm))
  txt <- do.call(paste, c(lapply(cols, function(k) fifelse(is.na(pm[[k]]), "", as.character(pm[[k]]))), sep = " "))
  pat <- paste0("^", locus_prefix)
  data.table(acc = pm$Entry,
             locus = vapply(strsplit(txt, "[ ;,]+"), function(v) {
               v <- v[grepl(pat, v)]; if (length(v)) v[1] else NA_character_ }, character(1)))
}

# ============================================================================
# build_analysis(cfg, exp) — differential abundance for one experiment.
# Needs FragPipeAnalystR + SummarizedExperiment attached (01_de.R does this).
# Writes results/<exp>/: DE, on/off, VSN matrix, summary, sample annotation and
# prot_objects.rds (SummarizedExperiment, limma fit, every quantified protein).
# ============================================================================
build_analysis <- function(cfg, exp) {
  ref  <- cfg$reference
  RES  <- res_dir(exp)
  dir.create(RES, showWarnings = FALSE, recursive = TRUE)
  PADJ <- cfg$thresholds$padj
  mv   <- cfg$thresholds$min_valid_per_group

  # --- import FragPipe (MaxLFQ); condition from the sample name --------------
  RD  <- abspath(cfg$experiments[[exp]]$fragpipe_dir)
  ann <- fread(file.path(RD, "experiment_annotation.tsv"), sep = "\t")
  ann[, condition := fifelse(is_test(cfg, sample_name), TEST, CTRL)]
  n_per <- table(factor(ann$condition, levels = c(TEST, CTRL)))
  if (any(n_per < mv))   # a sample-name typo would otherwise move a replicate silently into Wt
    stop(sprintf("[%s] need >= %d samples per condition, got %s", exp, mv,
                 paste(names(n_per), n_per, sep = "=", collapse = ", ")))
  samples_file <- file.path(RES, "sample_annotation.tsv"); fwrite(ann, samples_file, sep = "\t")
  se <- make_se_from_files(file.path(RD, "combined_protein.tsv"), samples_file,
                           type = "LFQ", level = "protein", lfq_type = "MaxLFQ")

  # --- filter: drop contaminants/decoys; keep >= mv valid in >= 1 condition --
  grp <- se$condition
  raw <- assay(se)
  ok_contam <- !grepl("contam|reverse|decoy", rowData(se)$Protein, ignore.case = TRUE)
  ok_valid  <- apply(raw, 1, function(x) any(tapply(!is.na(x), grp, sum) >= mv))
  se <- se[ok_contam & ok_valid, ]
  message(sprintf("[%s] %d proteins after filter (%d samples)", exp, nrow(se), ncol(se)))

  # --- VSN normalise (NO imputation) ---------------------------------------
  se <- VSN_normalization(se)
  M  <- assay(se)

  # --- per-protein annotation; resolve the locus tag ------------------------
  # order: FragPipe Gene -> FASTA GN= -> UniProt TSV gene names -> RBH ortholog
  # table. Without the last two, named Swiss-Prot entries (GN= is a symbol) get
  # no locus tag and silently drop out of every KEGG / GO analysis.
  RDse <- rowData(se)
  pref <- ref$locus_prefix
  is_lt <- function(x) !is.na(x) & grepl(paste0("^", pref), x)
  pid  <- as.character(RDse[["Protein ID"]])
  gene <- as.character(RDse[["Gene"]]); gene[is.na(gene)] <- ""
  desc <- as.character(RDse[["Description"]])
  gm   <- fasta_gene_map(abspath(ref$fasta))
  gn_by_acc  <- gm$gn[match(pid, gm$acc)]
  um <- uniprot_locus_map(abspath(ref$go_source), pref)
  tsv_by_acc <- um$locus[match(pid, um$acc)]
  orth <- fread(abspath(ref$ortholog_table), na.strings = c("", "NA"))
  orth_by_acc <- orth[[ref$ortholog_locus_col]][match(pid, orth[[ref$ortholog_acc_col]])]
  locus <- fifelse(is_lt(gene), gene,
            fifelse(is_lt(gn_by_acc), gn_by_acc,
             fifelse(is_lt(tsv_by_acc), tsv_by_acc,
              fifelse(is_lt(orth_by_acc), orth_by_acc, NA_character_))))
  message(sprintf("[%s] locus tag: %d from Gene/GN, %d from UniProt TSV/ortholog table, %d unresolved",
                  exp, sum(is_lt(gene) | is_lt(gn_by_acc)),
                  sum(!is.na(locus)) - sum(is_lt(gene) | is_lt(gn_by_acc)), sum(is.na(locus))))
  symbol <- fifelse(!grepl(paste0("^", pref), gene) & gene != "", gene, NA_character_)
  meta <- data.table(protein_id = pid, locus_id = locus, gene = gene, symbol = symbol,
                     description = desc, AveExpr = rowMeans(M, na.rm = TRUE))
  meta[, display_gene := fifelse(!is.na(symbol), symbol,
                          fifelse(!is.na(locus_id), locus_id, protein_id))]

  # --- valid-value counts per group (DE gate + on/off table) ----------------
  present <- !is.na(M)
  n_test <- rowSums(present[, grp == TEST, drop = FALSE])
  n_ctrl <- rowSums(present[, grp == CTRL, drop = FALSE])

  # --- limma DE (control = Wt), oriented Fmd_vs_Wt --------------------------
  # limma runs on the full filtered SE, but a protein is only *reported* when it
  # has >= min_valid replicates in BOTH groups: otherwise its p-value rests on a
  # single observation in one group (0 residual df, variance borrowed entirely
  # from the eBayes prior). BH is recomputed over exactly the reported set.
  dep <- add_rejections(test_limma(se, type = "control", control = CTRL), alpha = PADJ, lfc = 0)
  rdd <- rowData(dep)
  stopifnot(paste0(CONTRAST, "_diff") %in% names(rdd))
  de <- copy(meta)
  de[, log2FC := rdd[[paste0(CONTRAST, "_diff")]]]
  de[, pvalue := rdd[[paste0(CONTRAST, "_p.val")]]]
  de[, n_Fmd  := n_test]
  de[, n_Wt   := n_ctrl]
  de <- de[!is.na(log2FC) & !is.na(pvalue) & n_Fmd >= mv & n_Wt >= mv]
  de[, padj := p.adjust(pvalue, method = "BH")]
  de[, regulation := fifelse(padj < PADJ & log2FC > 0, "Up",
                      fifelse(padj < PADJ & log2FC < 0, "Down", "NS"))]
  de <- de[order(padj, -abs(log2FC))]

  # --- on/off table: present in one group, absent from the other -----------
  onoff <- copy(meta)
  onoff[, `:=`(n_Fmd = n_test, n_Wt = n_ctrl,
               mean_Fmd = rowMeans(M[, grp == TEST, drop = FALSE], na.rm = TRUE),
               mean_Wt  = rowMeans(M[, grp == CTRL, drop = FALSE], na.rm = TRUE))]
  onoff[, status := fifelse(n_Fmd >= mv & n_Wt == 0, "Fmd_only",
                     fifelse(n_Wt >= mv & n_Fmd == 0, "Wt_only", NA_character_))]
  onoff <- onoff[!is.na(status)]
  onoff[, mean_Fmd := fifelse(is.nan(mean_Fmd), NA_real_, mean_Fmd)]
  onoff[, mean_Wt  := fifelse(is.nan(mean_Wt),  NA_real_, mean_Wt)]

  # --- write ------------------------------------------------------------------
  fwrite(de,    file.path(RES, sprintf("prot__de__%s__results.tsv", CONTRAST)), sep = "\t")
  fwrite(onoff, file.path(RES, sprintf("prot__onoff__%s__uniquely_detected.tsv", CONTRAST)), sep = "\t")
  fwrite(data.table(protein_id = rownames(M), M), file.path(RES, "prot__vsn__all__matrix.tsv"), sep = "\t")
  summ <- data.table(database = ref$name, contrast = CONTRAST,
                     identified = sum(ok_contam), tested = nrow(de),
                     up = sum(de$regulation == "Up"), down = sum(de$regulation == "Down"),
                     onoff_Fmd = sum(onoff$status == "Fmd_only"),
                     onoff_Wt  = sum(onoff$status == "Wt_only"))
  fwrite(summ, file.path(RES, "prot__de__all__summary.tsv"), sep = "\t")
  saveRDS(list(se = se, dep = dep, de = de, onoff = onoff, meta = meta, grp = grp),
          file.path(RES, "prot_objects.rds"))
  message(sprintf("[%s] tested=%d up=%d down=%d | on/off Fmd=%d Wt=%d",
                  exp, nrow(de), summ$up, summ$down, summ$onoff_Fmd, summ$onoff_Wt))
  invisible(RES)
}

# ============================================================================
# Enrichment
# ============================================================================
# Gene sets of the reference proteome, both cached under data/reference/ so every
# run uses the same annotation release:
#   KEGG  = GSON object, passed to enrichKEGG / gseKEGG as `organism` (same code
#           path as a live KEGG query, without the download)
#   GO BP = TERM2GENE / TERM2NAME tables for enricher / GSEA
load_gene_sets <- function(cfg) list(KEGG = kegg_sets(cfg), "GO BP" = go_bp_sets(cfg))

# KEGG pathways of the reference organism, cached in reference$kegg_sets.
# A missing cache is downloaded from KEGG REST (needs internet); delete the file
# to move to a newer KEGG release. The first line records the retrieval date.
kegg_sets <- function(cfg) {
  ref <- cfg$reference
  cache_path <- abspath(ref$kegg_sets)
  if (!file.exists(cache_path)) {
    k <- clusterProfiler:::download.KEGG.Path(ref$kegg_org)   # internal: the parser enrichKEGG itself uses
    long <- merge(setNames(as.data.table(k$KEGGPATHID2EXTID), c("pathway_id", "locus_id")),
                  setNames(as.data.table(k$KEGGPATHID2NAME), c("pathway_id", "pathway_name")),
                  by = "pathway_id", all.x = TRUE, sort = FALSE)
    writeLines(sprintf("# KEGG REST, organism %s, retrieved %s", ref$kegg_org, Sys.Date()), cache_path)
    fwrite(long[, .(pathway_id, pathway_name, locus_id)], cache_path, sep = "\t", append = TRUE, col.names = TRUE)
  }
  long <- fread(cache_path, skip = "pathway_id", colClasses = "character", na.strings = "")
  gson::gson(gsid2gene = data.frame(gsid = long$pathway_id, gene = long$locus_id),
             gsid2name = unique(data.frame(gsid = long$pathway_id, name = long$pathway_name)[!is.na(long$pathway_name), ]),
             species = ref$kegg_org, gsname = "KEGG", keytype = "kegg")
}

# GO BP from the UniProt proteome export, cached in reference$go_bp_sets.
go_bp_sets <- function(cfg) {
  ref <- cfg$reference
  cache_path <- abspath(ref$go_bp_sets)
  if (!file.exists(cache_path)) {
    pm <- fread(abspath(ref$go_source), sep = "\t", quote = "", na.strings = c("", "NA"))
    bp_col <- "Gene Ontology (biological process)"
    stopifnot(ref$go_gene_col %in% names(pm), bp_col %in% names(pm))
    sub <- pm[!is.na(get(bp_col)) & !is.na(get(ref$go_gene_col)), .(g = get(ref$go_gene_col), bp = get(bp_col))]
    sub[, g := stringr::str_extract(g, paste0(ref$locus_prefix, "[0-9]+"))]   # locus tag from the gene-name cell
    sub <- sub[!is.na(g)]
    pieces <- lapply(seq_len(nrow(sub)), function(i) {
      m <- stringr::str_match_all(sub$bp[i], "([^;\\[]+?)\\s*\\[(GO:\\d+)\\]")[[1]]
      if (nrow(m) == 0) return(NULL)
      data.table(padg_id = sub$g[i], go_id = m[, 3], go_name = trimws(m[, 2]))
    })
    fwrite(unique(rbindlist(pieces)), cache_path, sep = "\t")
  }
  long <- fread(cache_path, colClasses = "character")
  list(term2gene = as.data.frame(long[, .(term = go_id, gene = padg_id)]),
       term2name = unique(as.data.frame(long[, .(term = go_id, name = go_name)])))
}

# Enrichment inputs for one experiment (Fmd vs Wt):
#   up   (gained) = limma Up   + Fmd_only
#   down (lost)   = limma Down + Wt_only
#   universe = every identified locus tag; ranks = signed significance of the
#   limma-tested proteins (variance-aware: a tight significant change outranks a
#   noisy large fold change).
load_enrichment_inputs <- function(cfg, exp) {
  de <- read_de(exp); oo <- read_onoff(exp)
  lt <- function(x) unique(x[!is.na(x) & grepl(paste0("^", cfg$reference$locus_prefix), x)])
  r <- de[!is.na(log2FC) & !is.na(pvalue) & !is.na(locus_id)]; r <- r[!duplicated(locus_id)]
  ranks <- sign(r$log2FC) * -log10(pmax(r$pvalue, 1e-300))
  names(ranks) <- r$locus_id
  list(sets = list(up   = lt(c(de[regulation == "Up",   locus_id], oo[status == "Fmd_only", locus_id])),
                   down = lt(c(de[regulation == "Down", locus_id], oo[status == "Wt_only",  locus_id]))),
       universe = lt(c(de$locus_id, oo$locus_id)),
       ranks = sort(ranks, decreasing = TRUE))
}

# GSEA on one source ("KEGG" or "GO BP"; gs = load_gene_sets()). Returns the result
# table, empty when no term passes `cutoff`. Errors propagate: an empty table must
# mean "nothing enriched", never "the analysis failed".
run_gsea <- function(ranks, src, gs, cfg, cutoff = cfg$thresholds$padj) {
  set.seed(cfg$thresholds$seed)
  args <- list(geneList = ranks, minGSSize = cfg$enrichment$min_gs, maxGSSize = cfg$enrichment$max_gs,
               pvalueCutoff = cutoff, pAdjustMethod = "BH", eps = 0, verbose = FALSE)
  res <- if (src == "KEGG") do.call(clusterProfiler::gseKEGG, c(args, list(organism = gs$KEGG)))
         else do.call(clusterProfiler::GSEA, c(args, list(TERM2GENE = gs[["GO BP"]]$term2gene, TERM2NAME = gs[["GO BP"]]$term2name)))
  if (is.null(res)) data.table() else as.data.table(as.data.frame(res))
}
