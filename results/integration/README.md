# results/integration — cellular proteome x EV proteome (Figure 3)

Joins the **cellular proteome** (`results/cells/`, Fmd mutant vs Wt, BHI) and the
**extracellular-vesicle proteome** (`results/vesicles/`, FmdS RNAi vs Wt). Both were searched
against the same Pb18 reference proteome, so proteins are matched on UniProt accession.

```bash
export LC_ALL=en_US.UTF-8                              # from the repository root
Rscript scripts/04_fig3_integration.R         # after 01_de.R for cells and vesicles
```
It reads, from both `results/cells/` and `results/vesicles/`, the DE and on/off
tables, the VSN matrix and `prot_objects.rds`, plus the pinned gene sets in
`data/reference/`. It writes the tables below and `figures/fig3_integration.{png,pdf}`.

## Method
- **Class per compartment**: Gain = limma Up or Fmd-only; Loss = limma Down or
  Wt-only; NS = limma-tested and not significant (BH padj < 0.05, no log2FC cutoff).
  Proteins quantified but neither testable nor on/off are "not assessable".
- **Integration category** (assessable in both): concordant gain / loss, opposite,
  EV-specific (cells NS), cell-specific (EV NS), unchanged.
- **Overlap test**: Fisher on changed-in-cells x changed-in-EVs. **Direction test**:
  two-sided binomial (concordant vs opposite) among proteins changed in both.
- **Interaction (compartment x genotype)**: limma is refit on each saved VSN matrix
  with the pipeline's model; the script stops unless the refit reproduces the saved
  log2FC (to 1e-6) and p-values (r > 0.9999). Δlog2FC = log2FC_EV − log2FC_cells is
  tested with a Welch t from the two moderated standard errors, BH over co-tested proteins.
- **Pathways**: GSEA (signed significance, pipeline settings) **without a p cutoff** in
  both compartments, so every term has an NES on both sides.
- **Wt abundance**: the experiments are separate runs, so only within-experiment
  **rank percentiles** of mean Wt VSN abundance are compared (shared proteins with
  ≥ 2 Wt values in each).

## Results
| | |
|---|---|
| quantified in both / cells only / EVs only | 1,645 / 190 / 2,128 |
| Wt abundance rank, cells vs EVs | Spearman ρ = 0.40 (n = 1,503) |
| changed in cells / in EVs (of 1,458 assessable in both) | 524 / 307 |
| changed in both | 124 |
| overlap odds ratio (Fisher p) | 1.27 (0.071) |
| concordant / opposite among changed in both | 54 / 70 (binomial p = 0.18) |
| log2FC correlation, co-tested (n = 1,340) | Pearson r = −0.05, Spearman ρ = −0.07 |
| interaction padj < 0.05 | 412 (126 more positive in EVs, 286 more negative) |
| NES correlation, cells vs EVs | KEGG ρ = −0.22 (90 terms), GO BP ρ = −0.11 (107 terms) |

**The EV response to FmdS loss is not a scaled copy of the cellular response.**
Proteins changed in cells are no more likely than others to change in EVs; when they
do, the direction is a coin toss, and fold changes are uncorrelated. Most of the EV
change is EV-specific (45 gained, 138 lost with cells unchanged).

A small concordant core exists. **Gained in both** (21): fatty-acid β-oxidation and
glyoxylate-shunt enzymes, e.g. acetyl-CoA C-acyltransferase (PADG_03194), malate
synthase Dal7 (PADG_04702), superoxide dismutase (PADG_01755) and non-classical export
protein 1 (PADG_12413). **Lost in both** (33): the nitrogen-assimilation / glutamate
node and ribosome biogenesis, e.g. glutamate dehydrogenase (PADG_04516), glutamate
synthase [NADH] (PADG_02101), Put2 (PADG_05085), the GATA factor AreB (PADG_06931)
and catalase (PADG_00324).

At the pathway level (Fig. 3F) all 14 KEGG pathways shown are significant in EVs and
none in cells. Oxidative phosphorylation is positive in EVs (NES 3.0) and negative,
not significant, in cells; proteasome, ribosome biogenesis, spliceosome and
amino-acid pathways are negative in EVs with positive, non-significant trends in
cells. The GO term proteasome-mediated ubiquitin-dependent catabolism is the only one
significant in both compartments, in opposite directions.

## Caveats
1. **Different perturbations and batches.** Cells are the Fmd mutant line, EVs the
   FmdS RNAi knockdown, grown and processed separately. FmdS was never detected in the
   cellular runs; in EVs it is absent from RNAi r1/r2 but present in r3.
2. **No cross-experiment intensity scale.** Only within-experiment log2FC and ranks
   are compared.
3. **EV detection depth.** RNAi r1/r2 identify ~400–500 fewer proteins, which inflates
   EV Wt-only losses and may push the EV response toward loss.
4. **EV purity.** More mitochondrial and less cytosolic / nuclear material in RNAi EVs
   could be cargo or a different share of co-isolated material.
5. **The interaction count restates the near-zero correlation**; it is not 412
   independent biological events.

## Files
```
integ__stats.tsv                     every number quoted in the manuscript
integ__overlap_counts.tsv            (A) quantified in cells / both / EVs
integ__identification.tsv            (A, B) per-protein presence and Wt abundance
integ__wt_abundance_rank_shift.tsv   (B) rank percentiles, shared proteins
integ__class_crosstab.tsv            (C) Gain / Loss / NS, cells x EVs
integ__category_counts.tsv           (C) proteins per integration category
integ__protein_integration.tsv       (C–E) per-protein classes, log2FC, interaction test
integ__pathway_nes_cells_vs_EV.tsv   (F) GSEA NES in both compartments
integ__pathway_nes_correlation.tsv   (F) NES agreement per source
```
