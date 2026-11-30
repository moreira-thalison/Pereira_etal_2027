# results/vesicles — extracellular-vesicle DIA proteome, FmdS RNAi vs Wt (Figure 2)

Six EV raw files (FmdS RNAi r1–r3, Wt r1–r3) searched with FragPipe DIA against the
Pb18 reference proteome and analysed with the same scripts and method as the cells.

The `Fmd` label and file names match the cellular analysis; here **Fmd means the
FmdS RNAi knockdown** (`FmdS_RNAi_vesicles_*`), not the deletion mutant.

## Run
```bash
export LC_ALL=en_US.UTF-8                                               # from the repository root
Rscript scripts/01_de.R --experiment vesicles                  # DE + on/off tables (this folder)
Rscript scripts/02_enrichment.R --experiment vesicles          # KEGG + GO BP (Fig. 2F)
Rscript scripts/03_fig1_fig2_panels.R --experiment vesicles    # figures/fig2_vesicles.*
```

## Headline results
| | Pb18 |
|---|---|
| protein groups identified | 3,962 |
| kept after filter | 3,773 |
| complete cases (PCA, clustering) | 2,884 |
| limma-tested | 3,340 |
| Up / Down (padj < 0.05) | 263 / 292 |
| Fmd-only / Wt-only (on/off) | 39 / 86 |
| **gained / lost in RNAi** | **302 / 378** |

- **Losses outnumber gains in RNAi vesicles**, the opposite of the cellular
  proteome. Part of the Wt-only excess is detection depth (see caveats).
- **Functional shift** (Fig. 2F): RNAi vesicles carry more mitochondrial respiratory
  (OXPHOS) proteins and fewer proteasome, ribosome-biogenesis / rRNA-processing,
  spliceosome, aminoacyl-tRNA and amino-acid-biosynthesis proteins. KEGG GSEA: 31
  significant pathways (top positive NES: oxidative phosphorylation, ~3.0); GO BP
  GSEA: 36 terms.
- **Nitrogen panel** (Fig. 2E): 33 of 52 mechanism targets detected, more than in
  cells (26 / 52); five transporters (Ptr2, Put4, Can1, Dur3, Dal5) are detected only
  here. Put2, Gdh3, Glt1, Gdh2 and CrmA are down; Dal7 is up; AreB, Dal2 and Gad
  (PADG_06319) are Wt-only.

## FmdS knockdown check
Unlike the cellular runs, **FmdS (PADG_06490 / C1GGQ3) is detected in vesicles**:

| | Wt r1 | Wt r2 | Wt r3 | RNAi r1 | RNAi r2 | RNAi r3 |
|---|---|---|---|---|---|---|
| MaxLFQ | 0 | 5.2e6 | 3.9e6 | 0 | 0 | 4.5e6 |

Absence from RNAi r1/r2 fits a knockdown, but **RNAi r3 has Wt-level FmdS**. With
2/3 valid values in Wt and 1/3 in RNAi, FmdS meets neither the limma gate nor the
on/off rule; it appears in the nitrogen panel as `partial 2/1`. This is evidence for
knockdown, not a test.

RNAi r3 is also the RNAi sample closest to Wt (between the groups on PCA). It is not
a mislabelled sample: for every significant protein, r3 deviates from the Wt mean in
the same direction as the group call, with about 60 % of the magnitude of r1/r2. This
looks like a partial knockdown with a dose-like response, so the 3-vs-3 design is kept.

## Caveats
- **Detection depth differs**: RNAi r1/r2 have 3,171 / 3,311 proteins with MaxLFQ > 0
  vs ~3,630–3,670 for the other four, which biases the on/off table toward Wt-only.
  VSN corrects global intensity but not detection breadth.
- **EV composition vs cargo**: fewer cytosolic / nuclear machineries and more
  mitochondrial proteins could mean changed cargo, or a different share of
  co-isolated non-vesicular material. A per-sample EV-marker check would separate
  the two.
- On/off status conflates absence with below-detection (MNAR).

## Files
The same DE / on/off / VSN / summary / sample tables and `prot_objects.rds` as
`results/cells/`, plus the enrichment tables drawn in Fig. 2F:
```
prot__enrich__Fmd_vs_Wt_{up,down}__{kegg,go_bp}_ora.tsv   ORA of the gained / lost sets
prot__enrich__Fmd_vs_Wt__{kegg,go_bp}_gsea.tsv            GSEA
```
Input: `data/fragpipe/vesicles/`. Figure: `figures/fig2_vesicles.{png,pdf}`, sub-panels
in `figures/panels/fig2_vesicles/`.
