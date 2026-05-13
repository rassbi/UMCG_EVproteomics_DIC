# UMCG_RPCLS_PROT — Repository Cleanup Plan

Working document, revised after discussion. Part 4 lists the exact git commands I'll run once you green-light Part 5.

---

## Part 1 — Branch assessment

All four feature branches share the same merge-base on `main` (`df4c2df`, 2026-03-09). They are not strictly linear: `StatModels` and `TestTechQC` both forked from a shared ancestor inside `TestPlotsBIOQC`'s history, then diverged for ~3 weeks.

| Branch | Last commit | Role | Verdict |
|---|---|---|---|
| `main` | 2026-03-09 | Stale base | Will receive the consolidated work. |
| `origin/Plot_Revision1` | 2026-03-03 | Pre-cleanup state — still has `Untitled.R`, `kanker.R`, `sample_count_table_1.R` deletions that `main` already removed | Archive tag only, no merge. |
| `TestPlotsBIOQC` | 2026-03-24 | Earliest exploratory branch (Crosstab, BioQC plot tweaks) | Fully superseded by later branches. Archive tag, no merge. |
| `TestTechQC` | 2026-04-22 | Holds canonical labeling fixes for DEA + heatmap (commits 92a46f3, 4cb0288, 65045ea, etc.) | Mine for three canonical files (see Part 2). Archive tag. |
| `StatModels` | 2026-05-13 | Newest. Holds Fisher's exact, VSN, MDS+PERMANOVA, VPA, custom imputation, CV%, GO enrichment | Primary integration target. |

Branch fate (deferred): once consolidated, we tag everything as `archive/<name>` so history is recoverable. Branches can stay around in GitHub for now; deletion is a no-risk reversible op later.

## Part 2 — Per-file verdicts (R_Scripts)

### Primary pipeline (canonical 7-step flow from your context doc)

| # | Script | Take from | Notes |
|---|---|---|---|
| 1 | `ImportingDF_SaveMetadata.R` | StatModels | Drop the stray `dasd` typo currently in the working tree. |
| 2 | `EVBioQC.R` | StatModels | StatModels has `pheatmap::pheatmap` namespacing. |
| 3 | `TwoThirdsRuleTechQCallTrt.R` | StatModels | StatModels has `dplyr::select` namespacing. |
| 4 | `proDA_drug_effects.R` | **TestTechQC** | TestTechQC uses the human-readable condition labels (`"48h Control"`, `"BA+CB"`, `"BA+Drug"`, `"BA+CB+Drug"`) matching the context doc; StatModels still has old underscored labels. Backtick-quoted contrasts handle the special characters correctly. |
| 5 | `proDA_treat+druggroup.R` | **TestTechQC** | Uses `df[proteins_pass,]` (cleaner positive filter), `dplyr::select` namespacing, and correctly removed 60 lines of embedded heatmap code (moved to `Heatmap_Extended.R`). |
| 6 | `Heatmap_Extended.R` | **TestTechQC** | Cleaner variable names (`sig_*` instead of `r_sig_*`), better sample ordering (`Condition, Class, Drug, Rat`), `n_row_clusters = 4` matching elbow plot, `set.seed(42)` added for reproducibility. |
| 7 | `GO_enrichment_clusters.R` | StatModels | StatModels only. |

### Newer analyses (StatModels only, all canonical)

- `proDA_stepwise+anchored.R` — VSN-normalized stepwise contrasts with Class incorporated.
- `fisherexact_binary_detectability.R` — Detection-rate Fisher's exact per protein on Class.
- `proDA_MDS+PERMANOVA.R` — Missingness-aware sample distance + variance attribution.
- `imputedPCA+VPA.R` — PCA + Variance Partition Analysis on imputed matrix.
- `CustomGaussianImpute.R` — Per-condition low-end Gaussian imputation (diagnostic only).
- `vsn+median.R` — VSN normalization helper.
- `GO_enrichment_fisherexact.R` — GO/KEGG on Fisher's-exact detection results.
- `elbowplotKmeans.R` — k-means k-selection diagnostic.
- `missingness_mechanism.R` — Per-condition missingness bar charts (StatModels version).

### Exploratory but still useful (moved to `R_Scripts/_exploratory/`)

- `imputed_limma.R` — limma-on-imputed DEA, methodological comparison documenting why proDA won.
- `TestTechQC5varBH.R` — Top-5%-variance exploration (T5 prefix in output conventions). Lives only on TestTechQC.
- `TestTechQCAllTrtBH.R` — Earlier "AllTrt with BH" variant. Lives only on TestTechQC.
- `Crosstab_DrugRat_vs_Treatment.R` — Sample-design crosstab.
- `sample_count_table_1.R` — Older sample-count table; kept alongside Crosstab.
- `MedianBoxplots_noNorm.R` — noNorm median boxplot diagnostic.
- `NoNormSampleIntensity.R` — noNorm sample-intensity outlier diagnostic.
- `CV_per_protein.R` — Consolidation of `CVPlots.R` + `CVplots2.R` (I'll merge them into one).

### Legacy / superseded (moved to `R_Scripts/_legacy/`, NOT deleted)

Kept accessible for reference, but flagged as superseded.

- `NAguide.R` — NAguideR Shiny-app setup, one-time exploration.
- `TechnicalQC.R` — Older TechQC implementation, superseded by `TwoThirdsRuleTechQCallTrt.R`.
- `TechQC_noNorm.R` — noNorm TechQC variant, superseded.
- `BioQC_noNorm.R` — noNorm BioQC variant, `EVBioQC.R` is canonical.
- `MedianPlots.R` — March-3 first-commit; replaced by `MedianBoxplots_noNorm.R`.
- `SampleIntensity.R` — March-3 first-commit; replaced by `NoNormSampleIntensity.R`.
- `GroupDiagnosticsTechQC.R` — March-3 first-commit; not in documented pipeline.
- `RobustnessTechQC.R` — March-3 first-commit; not in documented pipeline.

---

## Part 3 — Target repo structure

```
ProteomicsDATA/
├── R_Scripts/
│   ├── 01_import/
│   │   └── ImportingDF_SaveMetadata.R
│   ├── 02_QC/
│   │   ├── EVBioQC.R                       # biological QC (MISEV markers)
│   │   └── TwoThirdsRuleTechQCallTrt.R     # technical QC (2/3 rule)
│   ├── 03_normalization/
│   │   └── vsn+median.R
│   ├── 04_diagnostics/                     # not on the primary path; run as needed
│   │   ├── missingness_mechanism.R
│   │   ├── elbowplotKmeans.R
│   │   ├── proDA_MDS+PERMANOVA.R
│   │   ├── imputedPCA+VPA.R
│   │   └── CV_per_protein.R
│   ├── 05_DEA/
│   │   ├── proDA_drug_effects.R
│   │   ├── proDA_treat+druggroup.R
│   │   ├── proDA_stepwise+anchored.R
│   │   └── fisherexact_binary_detectability.R
│   ├── 06_imputation/
│   │   └── CustomGaussianImpute.R          # diagnostic-only
│   ├── 07_heatmap/
│   │   └── Heatmap_Extended.R
│   ├── 08_enrichment/
│   │   ├── GO_enrichment_clusters.R
│   │   └── GO_enrichment_fisherexact.R
│   ├── _exploratory/
│   │   ├── imputed_limma.R
│   │   ├── TestTechQC5varBH.R
│   │   ├── TestTechQCAllTrtBH.R
│   │   ├── Crosstab_DrugRat_vs_Treatment.R
│   │   ├── sample_count_table_1.R
│   │   ├── MedianBoxplots_noNorm.R
│   │   ├── NoNormSampleIntensity.R
│   │   └── CV_per_protein.R                # if kept here instead of 04_diagnostics
│   ├── _legacy/
│   │   ├── NAguide.R
│   │   ├── TechnicalQC.R
│   │   ├── TechQC_noNorm.R
│   │   ├── BioQC_noNorm.R
│   │   ├── MedianPlots.R
│   │   ├── SampleIntensity.R
│   │   ├── GroupDiagnosticsTechQC.R
│   │   └── RobustnessTechQC.R
│   └── README.md                            # pipeline order + object-dependency map
├── COREDATA/                                # unchanged
├── PlotsProDA/  EVplots/  TechQC/  GO_Results/  TestTechQC/  TestImputed/  missingness_mechanism/  noNorm_intensityplots/  output_test/  output_testMedian/  output_testTECH/   # existing outputs, untouched
├── docs/
│   └── pipeline_context.md                  # the context doc you shared
├── ProteomicsDATA.Rproj
├── .gitignore
└── README.md                                # refreshed with project overview + design constraints (Drug02/Tech2)
```

### Output-write lines inside scripts will be commented out

Every `dir.create()`, `ggsave()`, `png()` / `dev.off()` block, and `write.csv2()`-to-disk call in the migrated scripts gets commented out with a `# CLEANUP: was writing to ...` marker. This way:
- Scripts can be sourced for interactive inspection (load data, build objects in memory) without spamming output folders.
- You uncomment whichever lines you want when you re-run for real.
- The new structure doesn't get polluted by stale auto-writes the first time the scripts run.

`read.csv2()`, `read_excel()`, and other reads stay untouched.

---

## Part 4 — Merge plan (execution sequence)

Each step is reversible until the final push. Everything runs on a new branch (`cleanup/integrate`), reviewable as a PR before it touches `main`.

**0. Pre-flight**
- Drop the `dasd` typo in `R_Scripts/ImportingDF_SaveMetadata.R` (uncommitted local change).
- Untrack the committed `~$ProteoNoNormTidyFrame.xlsx` Excel lock file in `COREDATA/`.

**1. Create archive tags before doing anything**
```
git tag archive/main-pre-cleanup main
git tag archive/StatModels       origin/StatModels
git tag archive/TestTechQC       origin/TestTechQC
git tag archive/TestPlotsBIOQC   origin/TestPlotsBIOQC
git tag archive/Plot_Revision1   origin/Plot_Revision1
git push origin --tags
```
History is now permanently recoverable from these tags.

**2. Build the consolidated working state on a new integration branch**
```
git checkout -b cleanup/integrate main

# Start from StatModels' full tree (most files)
git restore --source=StatModels --staged --worktree -- R_Scripts/ COREDATA/ ProteomicsDATA.Rproj README.md

# Override the three files where TestTechQC is canonical
git restore --source=TestTechQC --staged --worktree -- \
    R_Scripts/proDA_drug_effects.R \
    R_Scripts/proDA_treat+druggroup.R \
    R_Scripts/Heatmap_Extended.R

# Add the TestTechQC-only exploratory scripts
git restore --source=TestTechQC --staged --worktree -- \
    R_Scripts/TestTechQC5varBH.R \
    R_Scripts/TestTechQCAllTrtBH.R

# Drop the dasd typo and the Excel lock file
git checkout HEAD -- R_Scripts/ImportingDF_SaveMetadata.R  # if no good version exists, edit directly
git rm --cached "COREDATA/~\$ProteoNoNormTidyFrame.xlsx"
```
Commit as one "Integrate StatModels + TestTechQC canonical fixes" commit.

**3. Consolidate `CVPlots.R` + `CVplots2.R` into a single `CV_per_protein.R`**
I'll diff them, merge into one canonical script, and remove the two originals.

**4. Restructure into the folder layout from Part 3**
Done with `git mv` so per-file history follows. Example:
```
mkdir -p R_Scripts/{01_import,02_QC,03_normalization,04_diagnostics,05_DEA,06_imputation,07_heatmap,08_enrichment,_exploratory,_legacy}

git mv R_Scripts/ImportingDF_SaveMetadata.R              R_Scripts/01_import/
git mv R_Scripts/EVBioQC.R                               R_Scripts/02_QC/
git mv R_Scripts/TwoThirdsRuleTechQCallTrt.R             R_Scripts/02_QC/
git mv R_Scripts/vsn+median.R                            R_Scripts/03_normalization/
git mv R_Scripts/missingness_mechanism.R                 R_Scripts/04_diagnostics/
git mv R_Scripts/elbowplotKmeans.R                       R_Scripts/04_diagnostics/
git mv R_Scripts/proDA_MDS+PERMANOVA.R                   R_Scripts/04_diagnostics/
git mv R_Scripts/imputedPCA+VPA.R                        R_Scripts/04_diagnostics/
git mv R_Scripts/CV_per_protein.R                        R_Scripts/04_diagnostics/
git mv R_Scripts/proDA_drug_effects.R                    R_Scripts/05_DEA/
git mv R_Scripts/proDA_treat+druggroup.R                 R_Scripts/05_DEA/
git mv R_Scripts/proDA_stepwise+anchored.R               R_Scripts/05_DEA/
git mv R_Scripts/fisherexact_binary_detectability.R      R_Scripts/05_DEA/
git mv R_Scripts/CustomGaussianImpute.R                  R_Scripts/06_imputation/
git mv R_Scripts/Heatmap_Extended.R                      R_Scripts/07_heatmap/
git mv R_Scripts/GO_enrichment_clusters.R                R_Scripts/08_enrichment/
git mv R_Scripts/GO_enrichment_fisherexact.R             R_Scripts/08_enrichment/

git mv R_Scripts/imputed_limma.R                         R_Scripts/_exploratory/
git mv R_Scripts/TestTechQC5varBH.R                      R_Scripts/_exploratory/
git mv R_Scripts/TestTechQCAllTrtBH.R                    R_Scripts/_exploratory/
git mv R_Scripts/Crosstab_DrugRat_vs_Treatment.R         R_Scripts/_exploratory/
git mv R_Scripts/sample_count_table_1.R                  R_Scripts/_exploratory/
git mv R_Scripts/MedianBoxplots_noNorm.R                 R_Scripts/_exploratory/
git mv R_Scripts/NoNormSampleIntensity.R                 R_Scripts/_exploratory/

git mv R_Scripts/NAguide.R                               R_Scripts/_legacy/
git mv R_Scripts/TechnicalQC.R                           R_Scripts/_legacy/
git mv R_Scripts/TechQC_noNorm.R                         R_Scripts/_legacy/
git mv R_Scripts/BioQC_noNorm.R                          R_Scripts/_legacy/
git mv R_Scripts/MedianPlots.R                           R_Scripts/_legacy/
git mv R_Scripts/SampleIntensity.R                       R_Scripts/_legacy/
git mv R_Scripts/GroupDiagnosticsTechQC.R                R_Scripts/_legacy/
git mv R_Scripts/RobustnessTechQC.R                      R_Scripts/_legacy/
```

**5. Comment out output-write lines in the migrated scripts**
For each script in `01_*` through `08_*`: comment out `dir.create()`, `ggsave()`, `png()`/`dev.off()` pairs, and `write.csv2()` calls that write to disk. Mark each with `# CLEANUP:` so you can find and uncomment them later. **Reads are untouched. `_exploratory/` and `_legacy/` scripts are also left untouched.**

**6. Update `.gitignore`** to prevent future binary commits going forward (no history rewrite):
```
# Generated outputs
PlotsProDA/
EVplots/
TechQC/
GO_Results/
DetectionAnalysis/
TestTechQC/
TestImputed/
TestPlots/
missingness_mechanism/
noNorm_intensityplots/
output_test*/

# Large local data
*.RData
*.RDataTmp
*.Rhistory
*.RDS

# OS / editor cruft
.DS_Store
.Rproj.user/
~$*

# Excel lock files
~$*.xlsx
```

**7. Write `R_Scripts/README.md`** documenting:
- Pipeline order (01 → 08).
- Object dependencies between scripts (which objects each script expects from prior runs).
- Which scripts are primary, diagnostic, exploratory, or legacy.

**8. Refresh top-level `README.md`** — short project description from the context doc, install/run instructions, and a "Known design constraints" section noting:
- Drug02/Tech2 confound (Drug02 perfectly confounded with Technician 2).
- Only 2 drugs per class limits Class-level statistical power.
- Same rats appear across conditions (pseudo-replication).
- Drug-vs-drug contrasts that involve Drug02 are exploratory-only.

**9. Push and open a PR** for `cleanup/integrate → main`.

**10. (Later, optional)** Once the PR is merged: archive-tag-only retention of feature branches, or deletion. Deferred — we'll decide after you've seen the merged state.

---

## Part 5 — Final go signal

That's the full plan. Before I run anything, two final checks:

1. Anything in Parts 1–4 you want to change?
2. Should I execute the whole plan straight through to step 9 (PR ready for your review), or pause at a specific step?
