# results/ev_characterization — EV size and concentration by NTA (Supplementary Figure S1)

Nanoparticle tracking analysis of the extracellular-vesicle preparations, FmdS RNAi
knockdown (Fmd) vs Wt: three preparations per strain, three videos each (NanoSight,
NTA 3.4, sCMOS camera, green laser).

```bash
Rscript scripts/05_figS1_ev_nta.R      # from the repository root
```

## Inputs (`data/nta/`)
- `WT/`, `FMD/`: one `*ExperimentSummary.csv` export per preparation (parsed) and the
  instrument's `*ExperimentReport.pdf`.
- `ev_prep_counts.tsv`: per preparation, the cells the EVs came from (Wt only), the
  resuspension volume (0.5 mL) and dilution corrections. Transcribed from
  `Quantificação EVs -Pb18.pdf`.
- `EVs-FMD.pzfx`: the lab's Prism file; the script checks its Wt EVs per cell against
  its own values.

The exports do not record the dilution, so stock concentrations are recomputed from
the in-cuvette value and the dilution in each sample name (Wt 10000x; Fmd 2000x,
500x). **Fmd R3 was measured at 500x** (lab record); its file name ("Mutante_EVs3_2000x")
is wrong, and `ev_prep_counts.tsv` corrects it.

## Headline results
- **Fmd EV preparations contain ~43-fold fewer particles**: geometric-mean ratio
  Fmd/Wt 0.023 (95 % CI 0.0039–0.14; Welch t on log10, n = 3 vs 3, p = 0.008).
  Particles recovered (0.5 mL): Wt 7.7, 9.8, 14.8 × 10^12; Fmd 3.6, 0.94, 4.2 × 10^11.
- **Size is unchanged**: mode 133 ± 6 nm (Wt) vs 131 ± 8 nm (Fmd); mean, D10, D50 and
  D90 slightly higher in Fmd, none significant after BH (padj 0.18–0.67).
- **EVs per cell, Wt only**: 243, 322, 330 (mean 299). Fmd cells were not counted, so
  there is no comparison; matching the Wt value would need 0.3–1.4 × 10^9 Fmd cells
  (`cells_for_equal_evs_per_cell`).
- Fmd R1 and R2 were recorded at 18–23 particles per frame, against 72–165 for the
  other four preparations. Vibration was flagged in 6 of 18 videos (all kept).

## Files
```
ev__nta__per_video.tsv          every video: in-cuvette and stock concentration, size statistics, tracks
ev__nta__per_sample.tsv         every preparation (mean of its videos), particles recovered, EVs per cell
ev__nta__size_distribution.tsv  stock concentration and % of particles per 1-nm bin, per preparation
ev__nta__stats.tsv              Welch tests: concentration (ratio, 95 % CI) and five size statistics (BH)
```
Figure: `figures/figS1_ev_nta.{png,pdf}`, sub-panels in `figures/panels/figS1_ev_nta/`.
