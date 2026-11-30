# results/cells — whole-cell DIA proteome, formamidase mutant (Fmd) vs Wt, BHI (Figure 1)

Six raw files (3 Wt, 3 Fmd) searched with FragPipe DIA against the Pb18 reference
proteome (*P. brasiliensis*, UniProt UP000001628). Method and caveats are in the
[project README](../../README.md).

## Run
```bash
export LC_ALL=en_US.UTF-8                                            # from the repository root
Rscript scripts/01_de.R --experiment cells                  # DE + on/off tables (this folder)
Rscript scripts/03_fig1_fig2_panels.R --experiment cells    # figures/fig1_cells.*
```

## Headline results
- **1,835 proteins quantified** after filtering; 1,406 are complete cases (PCA and
  clustering, Fig. 1A–B).
- **1,578 limma-tested**: 251 up and 225 down (BH padj < 0.05, no log2FC cutoff),
  plus 99 Fmd-only and 29 Wt-only on/off proteins: 350 gained and 254 lost, 604
  DEPs in all (Fig. 1C–E).
- **Nitrogen panel**: 26 of the 52 mechanism targets are detected (Fig. 1F). No
  transporter, nitrate-branch protein, amidase (AmdS-like, GmdA, FmdS) or regulator
  other than AreB is detected, so the panel is a partial view of nitrogen metabolism.
- **FmdS itself (PADG_06490) is not identified** in any run, including the Wt runs.

## Files
```
prot__de__Fmd_vs_Wt__results.tsv               limma-tested proteins (log2FC, p, padj, regulation)
prot__onoff__Fmd_vs_Wt__uniquely_detected.tsv  Fmd-only / Wt-only proteins
prot__vsn__all__matrix.tsv                     VSN abundances (no imputation)
prot__de__all__summary.tsv                     counts
sample_annotation.tsv                          sample -> condition
prot_objects.rds                               SummarizedExperiment, limma fit, every quantified protein
```
Input: `data/fragpipe/cells/`. Figure: `figures/fig1_cells.{png,pdf}`, sub-panels in
`figures/panels/fig1_cells/`.
