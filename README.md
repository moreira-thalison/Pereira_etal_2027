# FmdS proteomics — cellular and extracellular-vesicle proteomes of *Paracoccidioides brasiliensis*

Code, inputs and outputs behind Figures 1–3 of the manuscript draft
[`manuscript/fig1_proteome_Fmd_vs_Wt.tex`](manuscript/fig1_proteome_Fmd_vs_Wt.tex)
([PDF](manuscript/fig1_proteome_Fmd_vs_Wt.pdf)):

| Figure | Content | Built by | File |
|---|---|---|---|
| 1 | Cellular proteome, formamidase mutant (Fmd) vs wild type (Wt), BHI | `scripts/03_fig1_fig2_panels.R --experiment cells` | [`figures/fig1_cells.pdf`](figures/fig1_cells.pdf) |
| 2 | Extracellular-vesicle (EV) proteome, FmdS RNAi vs Wt | `scripts/03_fig1_fig2_panels.R --experiment vesicles` | [`figures/fig2_vesicles.pdf`](figures/fig2_vesicles.pdf) |
| 3 | Cells × EV integration | `scripts/04_fig3_integration.R` | [`figures/fig3_integration.pdf`](figures/fig3_integration.pdf) |
| S1 | EV characterisation by nanoparticle tracking analysis (size, concentration), FmdS RNAi vs Wt | `scripts/05_figS1_ev_nta.R` | [`figures/figS1_ev_nta.pdf`](figures/figS1_ev_nta.pdf) |

Whole cells were acquired by DIA (Orbitrap Exploris 240) and EVs by DDA (Orbitrap
Fusion Lumos, Fiocruz-PR), 3 vs 3 biological replicates each. The two data sets
were searched separately with FragPipe against the *P. brasiliensis* Pb18 reference proteome (UniProt UP000001628).

## Repository layout
```
config/          project_config.yml     every setting: paths, thresholds, reference, figure names
                 nitrogen_panel.tsv     curated nitrogen-metabolism targets (Fig. 1F, 2E)
data/
  fragpipe/      cells/, vesicles/      FragPipe output read by the pipeline (cells DIA, vesicles DDA)
                                        (combined_protein.tsv, experiment_annotation.tsv)
                                        + the cells search parameters
  nta/           WT/, FMD/              NanoSight NTA 3.4 exports (ExperimentSummary.csv + reports),
                                        ev_prep_counts.tsv, the lab's EV quantification PDF, Prism file
  reference/     Pb18 UniProt FASTA and proteome annotation, ortholog table,
                 pinned gene sets (kegg_pb18.tsv, go_bp_pb18.tsv)
R/               helpers.R, nitrogen_panel.R      shared functions, sourced by the scripts
scripts/         01_de.R -> 02_enrichment.R -> 03_fig1_fig2_panels.R -> 04_fig3_integration.R
                 05_figS1_ev_nta.R                EV characterisation (independent of 01–04)
                 run_all.R                        runs them in order
results/         cells/, vesicles/, integration/  tables (+ prot_objects.rds); each has a
                                                  README with its headline numbers
                 ev_characterization/             NTA tables (per video, per prep, size distribution, stats)
figures/         fig1_cells, fig2_vesicles, fig3_integration, figS1_ev_nta   .png / .pdf (+ .tiff, git-ignored)
                 panels/<figure>/                              sub-panel PNGs (A–F)
manuscript/      fig1_proteome_Fmd_vs_Wt.tex (+ .pdf, .docx), legends + Results (markdown),
                 docx_build/ (LaTeX -> .docx)
```


## Pipeline
| Step | Does | Reads | Writes |
|---|---|---|---|
| `01_de.R --experiment <exp>` | MaxLFQ import, contaminant + valid-value filter, VSN, limma, on/off table | `data/fragpipe/<exp>/` | `results/<exp>/` |
| `02_enrichment.R --experiment vesicles` | KEGG + GO BP ORA of the gained / lost sets, and GSEA | `results/vesicles/`, gene sets in `data/reference/` | `results/vesicles/prot__enrich__*` |
| `03_fig1_fig2_panels.R --experiment <exp>` | PCA, clustering, counts, volcano, DEP Venn (cells) or enrichment (vesicles), nitrogen panel | `results/<exp>/`, `config/nitrogen_panel.tsv` | `figures/fig1_cells.*` or `figures/fig2_vesicles.*`, `figures/panels/` |
| `04_fig3_integration.R` | overlap, Wt abundance ranks, response classes, log2FC concordance, interaction test, NES comparison | `results/cells/`, `results/vesicles/`, gene sets | `results/integration/`, `figures/fig3_integration.*` |
| `05_figS1_ev_nta.R` | EV size distributions, stock concentration and size statistics from NTA; Welch tests | `data/nta/` | `results/ev_characterization/`, `figures/figS1_ev_nta.*` |

`<exp>` is `cells` (the default) or `vesicles`.

## Method
- **Import**: FragPipe `combined_protein.tsv` MaxLFQ intensities (FragPipeAnalystR).
- **Filter**: drop contaminants and decoys; keep proteins with ≥ 2 valid values in ≥ 1 group.
- **Normalisation**: VSN, no imputation.
- **Differential abundance**: limma moderated t (control = Wt), reported only for
  proteins with ≥ 2 valid replicates in both groups, with BH FDR recomputed over
  that reported set; padj < 0.05, no log2FC cutoff.
- **On/off**: proteins detected in ≥ 2 replicates of one group and none of the other
  (limma cannot test them) are reported separately (Fmd-only, Wt-only).
- **Enrichment**: KEGG (`pbn`) and GO BP (UniProt proteome export). ORA of the gained
  (limma Up + Fmd-only) and lost (limma Down + Wt-only) sets against the
  identified-protein background; GSEA ranked by `sign(log2FC) * -log10(p)`.
- **EV characterisation (NTA)**: 3 preps per strain, 3 videos each; stock concentration
  recomputed from the in-cuvette value and each prep's dilution; prep = biological
  replicate; Welch t on log10 concentration and on five size statistics (BH).
- **Integration**: proteins matched on UniProt accession; Gain / Loss / NS per
  compartment; Fisher overlap and binomial direction tests; compartment × genotype
  interaction as a Welch t on the two moderated limma standard errors.

The full Methods text is in the manuscript draft.


## Requirements
R ≥ 4.3 (figures were built with R 4.5.2). CRAN: data.table, yaml, ggplot2,
ggrepel, stringr, scales, matrixStats, patchwork, cowplot, magick, ragg,
VennDiagram, futile.logger, circlize. Bioconductor: FragPipeAnalystR,
SummarizedExperiment, limma, vsn, clusterProfiler, gson, ComplexHeatmap.

Versions used for the manuscript figures: ggplot2 4.0.2, ComplexHeatmap 2.26.1,
clusterProfiler 4.18.4, limma 3.66.0, vsn 3.78.1, FragPipeAnalystR 1.1.0,
data.table 1.18.2.1, patchwork 1.3.2, cowplot 1.2.0, magick 2.9.1, ragg 1.5.0.

PNGs are drawn with `ragg` and the PDF / TIFF are converted from the PNG, so cairo
and X11 are not needed. The manuscript build needs a TeX distribution (pdflatex,
siunitx) and, for the .docx, pandoc and Python 3.
