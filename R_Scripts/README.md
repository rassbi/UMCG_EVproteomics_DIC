# `R_Scripts/` — Analysis pipeline

This directory holds every R script in the project, grouped by pipeline phase. The numbered folders form the canonical run order. `_exploratory/` and `_legacy/` are off the main path — kept for reference and one-off needs.

> **Note on output writes.** Every `dir.create()`, `ggsave()`, `png()/dev.off()`, and `write.csv2()` call in the primary scripts (folders `01_` through `08_`) is commented out with a `# CLEANUP:` marker. The scripts can be sourced for interactive object inspection without auto-spawning files. Uncomment the relevant lines when you want a real run that writes to disk.

> Scripts in `_exploratory/` and `_legacy/` are **not** modified — they retain their original output-write behaviour.

---

## Pipeline order

The pipeline has shared object dependencies between scripts — there is no per-script entry point. Scripts assume objects produced by upstream steps are already in the environment. Run them in order from a clean R session.

```
01_import                    → df, dfMETA, samplenames, metadata
02_QC/EVBioQC                → DATA_BioQC, good_samples, failed_samples, marker_data, sample_annotation
02_QC/TwoThirdsRuleTechQCallTrt → proteins_pass, df_techqcTRT, parsed (Condition, DrugGroup, Class)
03_normalization/vsn+median  → df_MN (median-normalized), df_VSN (VSN-normalized)
04_diagnostics               → quality / variance / missingness diagnostics, not in the primary path
05_DEA                       → resBA, resBACB, …, SigBA, SigBACB, …, sig_compBA, …
06_imputation/CustomGaussianImpute → df_imp (per-condition low-end Gaussian imputed matrix)
07_heatmap/Heatmap_Extended  → ht, cluster_table (cluster id per significant protein)
08_enrichment                → ego, compareCluster results
```

---

## File-by-file map

### `01_import/`

| Script | Produces | Reads |
|---|---|---|
| `ImportingDF_SaveMetadata.R` | `df`, `dfMETA`, `samplenames`, `metadata` | `COREDATA/ProteoTidyFrame2.csv` |

### `02_QC/`

| Script | Produces | Reads / requires |
|---|---|---|
| `EVBioQC.R` | `DATA_BioQC`, `good_samples`, `failed_samples`, `marker_data`, `sample_annotation`, `marker_annotation`, `detection_matrix*` | `df`, `metadata`, `COREDATA/Rat_PosMISEV_UniProt.csv`, `COREDATA/Rat_NegMISEV_UniProt.csv` |
| `TwoThirdsRuleTechQCallTrt.R` | `parsed` (with `Condition`, `DrugGroup`, `Class`), `proteins_pass`, `proteins_fail`, `df_techqcTRT`, `BTQC_DATA` | `df`, `metadata`, `good_samples`, `DATA_BioQC` |

### `03_normalization/`

| Script | Produces | Reads |
|---|---|---|
| `vsn+median.R` | `df_MN` (median-normalized), `df_VSN` (VSN-normalized) | `df` (raw intensities) |

### `04_diagnostics/` *(not on the primary path — run as needed)*

| Script | Purpose | Requires |
|---|---|---|
| `missingness_mechanism.R` | Per-condition missingness bar charts | `data`, `df_techqcTRT`, `metadata` |
| `elbowplotKmeans.R` | k-means k-selection elbow plot — informs `n_row_clusters` in `Heatmap_Extended.R` | `TTmat_z` (from heatmap setup) |
| `proDA_MDS+PERMANOVA.R` | Missingness-aware MDS sample distance + PERMANOVA variance attribution | `fit` (from a proDA model), `parsed` |
| `imputedPCA+VPA.R` | PCA + Variance Partition Analysis on imputed matrix | `df_imp` (from `06_imputation`), `parsed` |
| `CV_per_protein.R` | Per-protein CV% — global view + per-biological-group view | `df`, `df_techqcTRT`, `parsed` |

### `05_DEA/`

| Script | Purpose | Requires |
|---|---|---|
| `proDA_drug_effects.R` | Cell-means proDA model (`~ 0 + combined`). Drug-specific contrasts and drug-vs-drug comparisons. **Drug02 / Tech2 confound applies to drug-vs-drug contrasts involving Drug02 — see top-level README.** | `df` (VSN-normalized), `metadata`, `parsed` |
| `proDA_treat+druggroup.R` | Additive proDA model (`~ Condition + DrugGroup`). Treatment-vs-48h-Control and drug-vs-Drug04 contrasts. | `df`, `proteins_pass`, `metadata`, `good_samples` |
| `proDA_stepwise+anchored.R` | VSN-normalized stepwise contrasts with Class incorporated; 10-level `combined` factor (Condition × Class) with class-matched 48h baselines. | `df` (raw → VSN), `metadata`, `parsed` |
| `fisherexact_binary_detectability.R` | Fisher's exact per protein on binary detection ~ Class within BA+CB+Drug / BA+CB / BA+Drug subsets. Captures proteins proDA can't test (near-complete missingness in one group). | `df_nonvsn`, `parsed` |

### `06_imputation/`

| Script | Purpose | Requires |
|---|---|---|
| `CustomGaussianImpute.R` | Per-condition low-end Gaussian imputation (5th percentile, narrow SD). **Diagnostic-only** — DEA stays in proDA. | `df_techqcTRT`, `parsed` |

### `07_heatmap/`

| Script | Purpose | Requires |
|---|---|---|
| `Heatmap_Extended.R` | ComplexHeatmap of all significant proteins with source annotations (which contrast each came from). Produces cluster table for downstream GO. `set.seed(42)` everywhere for reproducibility; `n_row_clusters = 4` (matches elbow plot result). | `SigBA`, `SigBACB`, `SigBADRUG`, `SigBACBDRUG`, `SigDrug1`, `SigDrug2`, `SigDrug3`, `sig_compBA`, `sig_compBACB`, `sig_comp`, `sig_comp2`, `df_MN`, `parsed` |

### `08_enrichment/`

| Script | Purpose | Requires |
|---|---|---|
| `GO_enrichment_clusters.R` | GO BP enrichment per heatmap cluster (`clusterProfiler::compareCluster`). Universe = filtered dataset proteins. | `cluster_table`, `df` (for gene-to-UniProt mapping) |
| `GO_enrichment_fisherexact.R` | GO BP enrichment on Fisher's-exact detection-rate results. | `sig_filtered` (from `fisherexact_binary_detectability.R`) |

---

## `_exploratory/` — off the main path but kept for reference

| Script | Why kept |
|---|---|
| `imputed_limma.R` | limma-on-imputed DEA — methodological comparison documenting why proDA won as the canonical DEA method. |
| `TestTechQC5varBH.R` | Top-5%-variance subset DEA exploration (T5 prefix in output conventions). |
| `TestTechQCAllTrtBH.R` | Earlier "AllTrt with BH" variant — predecessor of `TwoThirdsRuleTechQCallTrt.R`. |
| `Crosstab_DrugRat_vs_Treatment.R` | Sample-design crosstab (drug group × condition, before/after QC). Useful for methods section. |
| `sample_count_table_1.R` | Older drug-by-BA×CB sample count table; complement to the Crosstab. |
| `MedianBoxplots_noNorm.R` | Median boxplot diagnostic on non-normalized data. |
| `NoNormSampleIntensity.R` | Sample-intensity outlier diagnostic on non-normalized data. |

These scripts retain their original output-write behaviour (no `# CLEANUP:` markers).

---

## `_legacy/` — superseded versions, kept accessible

| Script | Why retired |
|---|---|
| `NAguide.R` | NAguideR Shiny-app setup — one-time exploration. |
| `TechnicalQC.R` | Older TechQC implementation, superseded by `02_QC/TwoThirdsRuleTechQCallTrt.R`. |
| `TechQC_noNorm.R` | noNorm TechQC variant — also superseded. |
| `BioQC_noNorm.R` | noNorm BioQC variant — `02_QC/EVBioQC.R` is canonical. |
| `MedianPlots.R` | First-commit median plot script; replaced by `_exploratory/MedianBoxplots_noNorm.R`. |
| `SampleIntensity.R` | First-commit sample intensity script; replaced by `_exploratory/NoNormSampleIntensity.R`. |
| `GroupDiagnosticsTechQC.R` | First-commit TechQC diagnostic; not in the documented pipeline. |
| `RobustnessTechQC.R` | First-commit TechQC robustness diagnostic; not in the documented pipeline. |

These scripts retain their original output-write behaviour. They live here to keep the historical record without polluting the active pipeline view.

---

## Output conventions

- Plots and tables in scripts under `01_–08_` were originally written to: `PlotsProDA/`, `EVplots/`, `TechQC/`, `GO_Results/`, `DetectionAnalysis/`, `missingness_mechanism/`. After this cleanup those folders are gitignored (so output files don't pollute the repo) but their on-disk content is unchanged.
- All CSVs use `write.csv2()` (European semicolon-separated; commas as decimal separator).
- Filename prefixes encode the analysis branch the file came from:
  - `TT` — TechQC + Treatment
  - `T5` — top-5%-variance subset
  - `IMP` — imputed-matrix branch
