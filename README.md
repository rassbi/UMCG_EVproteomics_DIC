# UMCG_RPCLS_PROT

EV (extracellular vesicle) proteomics analysis of a rat hepatocyte hepatotoxicity model. Master's thesis project investigating whether EV proteomics can differentiate cholestatic from non-cholestatic drug-induced liver injury, with applications for preclinical drug-development screening.

## Project at a glance

- **Source data.** MassSpec Orbitrap, DIA acquisition, Spectronaut output. Proteins and peptides, both normalized and non-normalized. Pre-cleaned upstream.
- **77 samples** across 5 conditions × 4 drugs.
- **Conditions:** 48h Control, BA Control, BA+CB, BA+Drug, BA+CB+Drug. (BA = bile acid; CB = cholestatic burden compound.)
- **Drugs:** Drug01 (CP, cholestatic), Drug02 (GB, cholestatic), Drug03 (TOL, non-cholestatic), Drug04 (APAP, non-cholestatic).
- **Class labels:** Cholestatic = Drug01 + Drug02; Non-Cholestatic = Drug03 + Drug04.
- **Sample IDs.** Format `Rat_Technician_BA_Drug_CB` — parsed into metadata columns in `01_import/`.
- **Sparsity.** ~50%+ missing values — characteristic of low-yield triple-filtered EV isolation + label-free MS.

## Known design constraints

These shape interpretation throughout the project and are baked into the analysis design — they are **not bugs**:

1. **Drug02 is perfectly confounded with Technician 2.** All Drug02 samples were processed by Tech2. The two effects cannot be disentangled statistically. **Any Drug02-specific finding — particularly drug-vs-drug contrasts involving Drug02 in `05_DEA/proDA_drug_effects.R` — carries a mandatory caveat.**
2. **Only 2 drugs per Class.** This limits Class-level statistical power. Class is mathematically redundant with DrugGroup in identifiable models (df = 0 in marginal PERMANOVA). Workarounds (partition-comparison analysis, within-class distance analysis) confirm the cholestatic class corresponds to real proteomic similarity structure but cannot establish independent Class effects.
3. **Same rats appear across conditions** (pseudo-replication). Some analyses handle this via within-rat designs.
4. **Project inherited from a prior researcher (promovendus).** Several design choices predate the current analysis and cannot be changed retroactively.

## Methodological choices

- **Normalization.** VSN on raw Spectronaut output is preferred over median normalization (which fails on sparse data) and over Spectronaut's built-in normalization (also suboptimal here). See `03_normalization/vsn+median.R`.
- **Missingness philosophy.** Treated as informative MNAR.
  - `proDA` for abundance DEA (handles MNAR explicitly).
  - Fisher's exact for detection-rate testing — captures proteins `proDA` cannot test (near-complete missingness in one group, which is exactly the phenotype of interest in cholestatic vs non-cholestatic).
  - Imputation only for diagnostic visualizations (PCA, VPA). DEA stays in `proDA`.

## Repo layout

```
ProteomicsDATA/
├── R_Scripts/           # Analysis pipeline. See R_Scripts/README.md for full map.
│   ├── 01_import/
│   ├── 02_QC/           # BioQC (MISEV markers) + TechQC (2/3 rule)
│   ├── 03_normalization/
│   ├── 04_diagnostics/  # Missingness, MDS+PERMANOVA, VPA, CV%, k-means k-selection
│   ├── 05_DEA/          # proDA (drug, treat+druggroup, stepwise+anchored) + Fisher's exact
│   ├── 06_imputation/   # Diagnostic-only (per-condition low-end Gaussian)
│   ├── 07_heatmap/
│   ├── 08_enrichment/   # GO BP via clusterProfiler
│   ├── _exploratory/    # Off-pipeline work kept for reference
│   └── _legacy/         # Superseded older versions
├── COREDATA/            # Raw + intermediate data files
├── PlotsProDA/  EVplots/  TechQC/  GO_Results/  …   # Generated outputs (gitignored)
├── docs/                # Project context / methodology notes
├── ProteomicsDATA.Rproj
├── .gitignore
├── README.md            # this file
└── CLEANUP_PLAN.md      # repo cleanup record (May 2026)
```

## Running the pipeline

The scripts share R-objects between phases — there is no single entry point. Run them in order from a clean R session:

1. Open `ProteomicsDATA.Rproj` in RStudio (sets the working directory).
2. Source scripts in order: `01_import/` → `02_QC/` → `03_normalization/` → `05_DEA/` → `07_heatmap/` → `08_enrichment/`. Run `04_diagnostics/` and `06_imputation/` as needed alongside.
3. **Output writes are commented out by default** in the primary scripts (look for `# CLEANUP:` markers). Uncomment the specific `ggsave()` / `write.csv2()` / `png()` / `dev.off()` lines you want to execute. This lets you inspect objects interactively without spawning files.

See `R_Scripts/README.md` for the full per-script object-dependency map.

## Current status

- DEA pipeline complete: `proDA` stepwise + drug effects + treatment effects.
- Detection-rate analysis (Fisher's exact) complete. KEGG enrichment showed canonical cholestatic biology (bile secretion, CYP450, tight junction, steroid biosynthesis) in proteins lost in the Cholestatic class within the BA+Drug condition.
- Control contrast (BA+CB Chol vs NonChol) confirmed no pre-existing rat-allocation bias.

**Pending:**

- NanoSight particle quantification + ATP + LDH cytotoxicity integration — to disentangle EV yield collapse from compositional change.
- Whole-tissue proteomics comparison for orthogonal validation.

## Repo provenance

This `main` branch was consolidated in May 2026 from four active feature branches (`StatModels`, `TestTechQC`, `TestPlotsBIOQC`, `Plot_Revision1`) and one stale main. Per-branch history is preserved in `archive/<branch-name>` tags. See `CLEANUP_PLAN.md` for the full per-file consolidation reasoning.
