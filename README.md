# FmdS proteomics — cellular and extracellular-vesicle proteomes of *Paracoccidioides brasiliensis*

Code, inputs and outputs behind Figures 1–3 of the manuscript draft
[`manuscript/fig1_proteome_Fmd_vs_Wt.tex`](manuscript/fig1_proteome_Fmd_vs_Wt.tex)
([PDF](manuscript/fig1_proteome_Fmd_vs_Wt.pdf)):

| Figure | Content | Built by | File |
|---|---|---|---|
| 1 | Cellular proteome, formamidase mutant (Fmd) vs wild type (Wt), BHI | `scripts/03_fig1_fig2_panels.R --experiment cells` | [`figures/fig1_cells.pdf`](figures/fig1_cells.pdf) |
| 2 | Extracellular-vesicle (EV) proteome, FmdS RNAi vs Wt | `scripts/03_fig1_fig2_panels.R --experiment vesicles` | [`figures/fig2_vesicles.pdf`](figures/fig2_vesicles.pdf) |
| 3 | Cells × EV integration | `scripts/04_fig3_integration.R` | [`figures/fig3_integration.pdf`](figures/fig3_integration.pdf) |

Whole-cell and EV DIA-MS (3 vs 3 biological replicates each) were searched with
FragPipe against the *P. brasiliensis* Pb18 reference proteome (UniProt UP000001628).

## Repository layout
```
config/          project_config.yml     every setting: paths, thresholds, reference, figure names
                 nitrogen_panel.tsv     curated nitrogen-metabolism targets (Fig. 1F, 2E)
data/
  fragpipe/      cells/, vesicles/      FragPipe DIA output read by the pipeline
                                        (combined_protein.tsv, experiment_annotation.tsv)
                                        + the cells search parameters
  reference/     Pb18 UniProt FASTA and proteome annotation, ortholog table,
                 pinned gene sets (kegg_pb18.tsv, go_bp_pb18.tsv)
R/               helpers.R, nitrogen_panel.R      shared functions, sourced by the scripts
scripts/         01_de.R -> 02_enrichment.R -> 03_fig1_fig2_panels.R -> 04_fig3_integration.R
                 run_all.R                        runs them in order
results/         cells/, vesicles/, integration/  tables (+ prot_objects.rds); each has a
                                                  README with its headline numbers
figures/         fig1_cells, fig2_vesicles, fig3_integration   .png / .pdf (+ .tiff, git-ignored)
                 panels/<figure>/                              sub-panel PNGs (A–F)
manuscript/      fig1_proteome_Fmd_vs_Wt.tex (+ .pdf, .docx), legends + Results (markdown),
                 docx_build/ (LaTeX -> .docx)
```

## Quick start
```bash
cd <repository root>
export LC_ALL=en_US.UTF-8          # UTF-8 glyphs in figure text
Rscript scripts/run_all.R          # all three figures, offline
```
Scripts resolve every path from the repository root: run them from there, open
`FmdS_proteomics.Rproj`, or set `FMDS_ROOT=/path/to/repo`.

## Pipeline
| Step | Does | Reads | Writes |
|---|---|---|---|
| `01_de.R --experiment <exp>` | MaxLFQ import, contaminant + valid-value filter, VSN, limma, on/off table | `data/fragpipe/<exp>/` | `results/<exp>/` |
| `02_enrichment.R --experiment vesicles` | KEGG + GO BP ORA of the gained / lost sets, and GSEA | `results/vesicles/`, gene sets in `data/reference/` | `results/vesicles/prot__enrich__*` |
| `03_fig1_fig2_panels.R --experiment <exp>` | PCA, clustering, counts, volcano, DEP Venn (cells) or enrichment (vesicles), nitrogen panel | `results/<exp>/`, `config/nitrogen_panel.tsv` | `figures/fig1_cells.*` or `figures/fig2_vesicles.*`, `figures/panels/` |
| `04_fig3_integration.R` | overlap, Wt abundance ranks, response classes, log2FC concordance, interaction test, NES comparison | `results/cells/`, `results/vesicles/`, gene sets | `results/integration/`, `figures/fig3_integration.*` |

`<exp>` is `cells` (the default) or `vesicles`.

## Method
- **Import**: FragPipe `combined_protein.tsv` MaxLFQ intensities (FragPipeAnalystR).
- **Filter**: drop contaminants and decoys; keep proteins with ≥ 2 valid values in ≥ 1 group.
- **Normalisation**: VSN, **no imputation**.
- **Differential abundance**: limma moderated t (control = Wt), reported only for
  proteins with ≥ 2 valid replicates in **both** groups, with BH FDR recomputed over
  that reported set; padj < 0.05, no log2FC cutoff.
- **On/off**: proteins detected in ≥ 2 replicates of one group and none of the other
  (limma cannot test them) are reported separately (Fmd-only, Wt-only).
- **Enrichment**: KEGG (`pbn`) and GO BP (UniProt proteome export). ORA of the gained
  (limma Up + Fmd-only) and lost (limma Down + Wt-only) sets against the
  identified-protein background; GSEA ranked by `sign(log2FC) * -log10(p)`.
- **Integration**: proteins matched on UniProt accession; Gain / Loss / NS per
  compartment; Fisher overlap and binomial direction tests; compartment × genotype
  interaction as a Welch t on the two moderated limma standard errors.

The full Methods text is in the manuscript draft.

## Rebuilding the manuscript
```bash
cd manuscript && pdflatex fig1_proteome_Fmd_vs_Wt.tex && pdflatex fig1_proteome_Fmd_vs_Wt.tex
```
```bash
bash manuscript/docx_build/build_docx.sh      # editable .docx (needs pandoc)
```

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

## Data not in the repository
- **Raw data and full FragPipe outputs** (per-run folders, pepXML, ion / peptide /
  msstats tables) belong with the raw-data deposit (e.g. PRIDE). Only the two files
  the pipeline reads and the search parameters are included.
- **TIFF figures** are git-ignored; `03_fig1_fig2_panels.R` rebuilds them from the PNG.

## Notes and caveats
- **FmdS itself (PADG_06490 / C1GGQ3) was never identified** in any cellular run,
  including the Wt runs, so the mutant cannot be confirmed proteomically. In EVs it is
  absent from RNAi r1/r2 but present in r3 (see `results/vesicles/README.md`).
- **On/off calls conflate absence with below-detection** (MNAR). VSN corrects global
  intensity shifts but not detection breadth; read Fmd-only / Wt-only alongside the
  limma changes, not as hard presence / absence.
- **The nitrogen panel is partly covered**: 26 / 52 mechanism targets detected in
  cells and 33 / 52 in EVs. Targets come from the mechanism schematic of the nitrogen
  multi-omics paper; `*` marks a provisional symbol (no reciprocal best hit).
- **Locus tags** are resolved FragPipe Gene → FASTA `GN=` → UniProt TSV gene names →
  ortholog table, so named Swiss-Prot entries (whose `GN=` is a symbol) keep their
  locus tag. Only mitochondrially encoded proteins (cox, nad, atp6/8) stay unresolved.
- **Cells and EVs were acquired and searched separately**, so Fig. 3 compares Wt
  abundance only as within-experiment rank percentiles.
- **KEGG release is pinned** in `data/reference/kegg_pb18.tsv` (retrieved 2026-11-30;
  the first line records the date). To move to a newer release, delete the file and
  `02_enrichment.R` downloads it again. **The committed figure files were built on
  2026-10-19 with an earlier KEGG release.** Re-running reproduces Fig. 1 and every
  DE, on/off and GO table byte for byte; the KEGG results in Fig. 2F and 3F shift
  slightly (e.g. Fig. 3F KEGG NES correlation ρ = −0.22 over 90 terms → −0.23 over 91).
