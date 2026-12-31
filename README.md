# PhIP-Seq serum autoantibody profiling in COPD: analysis code

Analysis code for a cross-sectional PhIP-Seq study of 50 patients with chronic obstructive
pulmonary disease (COPD) and 50 healthy controls (HC). Project code: LCKY-2024-035.

> Manuscript title: *Epitope-resolved serum autoantibody profiling by PhIP-Seq in hospitalised
> patients with COPD and younger controls: an exploratory cross-sectional study*.

Scripts 1-9 are the primary analysis pipeline. Scripts 10-22 contain the fully nested
cross-validation, the selection-aware permutation analysis, the sensitivity analyses, and the
code that writes Supplementary Tables 6-12 and Supplementary Figure 1. Script 23 splits the
original six-panel Figure 1 into Figure 1 (panels a-d) and Supplementary Figure 2.

`scripts_20261225/` adds the epitope-region analysis, the within-group age scans, the
independent-batch validation and the reconstruction of the primary-screen rule.
`analysis_20261230.py` is the code of the December 2026 round: the library-wide correction across
all 646,540 peptides, the characterisation of the control group from the recruiting centre's
spirometry and comorbidity records, and two record corrections.

## Summary of the findings supported by this code

- One peptide of the library withstands Benjamini-Hochberg correction applied across all
  646,540 peptides with no pre-filtering: QTRT1 #476496, positive in 32 of 50 patients and 5 of
  50 controls (Fisher p = 2.375e-08, adjusted p = 0.01536). The next smallest adjusted p in the
  library is 0.833. Excluding the six controls with cough or sputum recorded on the comorbidity
  form leaves it the only peptide to pass (32/50 vs. 4/44, adjusted p = 0.02354); all six are on
  plate 2, so this is a sensitivity analysis of the same data, not an independent replication.
- Within the detection-filtered analysis set of 5,592 peptides, ten peptides differ between the
  COPD cohort and HC after false discovery rate correction. The ten are the union of the
  Wilcoxon-significant set (nine peptides) and the Fisher-significant set (six); five are
  significant by both tests. Collapsing the analysis set into 4,114 epitope regions leaves seven
  regions significant, most consistently QTRT1 and RGS6.
- Patients (51-86 years) and controls (18-48 years) do not overlap in age. Disease and age
  cannot be separated in this cohort; all differences are cohort-associated.
- The 11-peptide LASSO classifier has an AUC of 0.942 when the panel is selected on all samples
  and 0.797 when the complete selection pipeline is nested within cross-validation.
- Cross-plate validation: a classifier trained on one assay plate and tested on the other
  reaches AUC 0.742-0.787 for the peptide panel, against 0.958-0.979 for the 32 clinical indices.
- All 50 controls underwent spirometry at the health check and none had airflow obstruction
  (FEV1/FVC median 82.1%, range 76.1-97.3; none below 70%). The 25 smoking controls are therefore
  smokers without airflow obstruction, but their cumulative exposure is much lower than the
  patients' (median 10 vs. 30 pack-years, Mann-Whitney p = 2.5e-06).
- An inverted-U pattern of seven consensus peptides across severity groups is not
  distinguishable from chance once feature selection is accounted for (permutation p = 0.57).
- The GO/KEGG over-representation among the genes of the peptides flagged in the primary screen
  is attributable to library composition: against random gene sets matched for the number of
  library peptides per gene, no term or pathway remains significant.

## Layout

```
scripts/            analysis scripts 1-23 (run from the repository root; scripts 1-9 write to results_*/ folders)
scripts_20261225/   epitope regions, age scans, cross-plate validation, primary-screen rule
results_20261225/   aggregate outputs of scripts_20261225/
analysis_20261230.py  library-wide correction, control spirometry, record corrections
results/            aggregate outputs of scripts 1-9, collected in one folder
results_revision/   aggregate outputs of scripts 10-23
logs/               console output of scripts 10-23 from the archived run
data/raw/           restricted inputs (not distributed; see Data availability)
data/derived/       de-identified intermediate tables written by scripts 10, 11 and 20 (not distributed)
```

## Scripts

| Script | Purpose | Main output |
|---|---|---|
| `1_PhIPSeq_EF_Pipeline_v3_2.R` | Differential analysis (Wilcoxon, Fisher, BH), tiers, WGCNA, mRMR, 11-peptide panel | `results_ef/` |
| `2_PhIPSeq_Clinical_Integration_v2_1.R` | Classifiers M1-M3 (LASSO, XGBoost, random forest), SHAP | `results_clinical/` |
| `3_COPD_Severity_Final.R` | Severity analysis within COPD | `results_severity/` |
| `4_COPD_Severity_Supplement_5.R` | Severity models M1-M4, consensus features | `results_severity_supplement/` |
| `5_stage4.R` | Combined models, nomogram, decision curves | `results_stage4_final_refined/` |
| `6_Stage4_ImmuneSenescence_1_2.R` | Age-related analyses of the top peptides | `results_stage4_goal1_senescence/` |
| `7_Stage4_StratifiedAnalysis_1_2.R` | PERMANOVA and per-peptide variance decomposition | `results_stage4_goal2_stratified/` |
| `8_Stage4_SeverityDeepDive_1_4.R` | Trend, quadratic and permutation tests; enrichment of seven genes | `results_stage4_goal3_invertedU/` |
| `9_Figure_Polish_SCI_v2.R` | Figure panels | `results_figure_polish_v2/` |
| `00_revision_common.R` | Shared paths, loaders and constants for scripts 10-22 | - |
| `10_revision_prepare_participants.R` | De-identified participant table, cohort summary | `data/derived/participants.csv`, `cohort_summary.csv` |
| `11_revision_prepare_ef.R` | EF subsets, read totals, positive peptides per sample | `data/derived/*.csv`, `library_summary.csv` |
| `12_revision_differential_fdr_tiers.R` | Differential statistics, FDR and tiers recomputed from the EF matrix | Tables S7a, S7b |
| `13_revision_nested_cv_classifiers.R` | Fully nested cross-validation of the classifier pipeline; FDR-only sensitivity model | Tables S6a-S6c |
| `14_revision_sensitivity_age_subsets.R` | Age strata and clinical/technical subsets | Tables S8, S9a |
| `15_revision_within_copd_permanova.R` | Clinical variables vs. autoantibody profile within COPD | Table S9b |
| `16_revision_severity_selection_aware.R` | Quadratic model details; selection-aware permutation screen; clinical indices with and without two patients with implausible laboratory records | Tables S10a-S10c, S10g |
| `17_revision_severity_nested_classification.R` | Fully nested three-class severity models | Tables S10d, S10f |
| `18_revision_qc_overlap_enrichment_known_antigens.R` | Model inputs, sequencing depth, peptide overlap, enrichment details, reported COPD autoantigens | Tables S10e, S11a-S11d, S12 |
| `19_revision_write_supplementary_tables.py` | Collects the tables into one workbook | `Supplementary Tables 6-12.xlsx` |
| `20_revision_supplementary_table1.py` | Adds six columns to Supplementary Table 1 | `data/derived/` (individual-level) |
| `21_revision_supplementary_figure1.R` | Supplementary Figure 1 | `results_revision/figures/` |
| `22_revision_enrichment_background.R` | Enrichment of the primary-screen gene set against the genome-wide background, the library background and peptide-number-matched random gene sets; backgrounds of the seven-gene enrichment | Tables S11e, S11f |
| `23_revision_figure_rearrangement.py` | Crops the original Figure 1 into Figure 1 (panels a-d) and Supplementary Figure 2 (former panels e and f, relabelled a and b); no panel is redrawn | `results_revision/figures/` |

### `scripts_20261225/` and `analysis_20261230.py`

| Script | Purpose | Main output |
|---|---|---|
| `00_load.py` | Loads the EF matrix and the participant table for the scripts below | - |
| `01_age_bound.py`, `02_age_detail.py`, `03_age_enrich_bound.py`, `04_bound.py` | Within-group age scans, age-marker peptides, enrichment of age-associated peptides among disease-associated ones, and the age-slope bounding analysis | `A1`-`A4` tables |
| `05_crossplate.py` | Independent-batch (cross-plate) validation | `B1_crossplate.csv` |
| `06_epitope.py`, `07_regions_ci.py` | Collapses the analysis set into epitope regions by shared 20-residue stretches; seropositivity and confidence intervals per region | `C1`, `C2` tables |
| `08_screen_rule.py` | Reconstructs the rule behind the provider's primary screen | `D1_screen_steps.csv` |
| `09_build_suppl.py`, `10_figure.py`, `11_suppfig1.py` | Writes Supplementary Table 13 and redraws Supplementary Figures 1 and 4 | - |
| `analysis_20261230.py` | Library-wide Fisher and BH correction across all 646,540 peptides; control spirometry and smoking exposure; corrections to the FEV1/FVC records of participants 25, 54 and 55 and to the white cell count of participant 56 | Supplementary Table 13h, 13i |

## How to run scripts 10-23

Place the restricted input files in `data/raw/` under the names listed below, then run from the
repository root, in this order:

```
Rscript scripts/10_revision_prepare_participants.R
Rscript scripts/11_revision_prepare_ef.R
Rscript scripts/12_revision_differential_fdr_tiers.R
Rscript scripts/13_revision_nested_cv_classifiers.R
Rscript scripts/14_revision_sensitivity_age_subsets.R
Rscript scripts/15_revision_within_copd_permanova.R
Rscript scripts/16_revision_severity_selection_aware.R
Rscript scripts/17_revision_severity_nested_classification.R
Rscript scripts/18_revision_qc_overlap_enrichment_known_antigens.R
Rscript scripts/22_revision_enrichment_background.R
python  scripts/19_revision_write_supplementary_tables.py
python  scripts/20_revision_supplementary_table1.py
Rscript scripts/21_revision_supplementary_figure1.R
python  scripts/23_revision_figure_rearrangement.py
```

Scripts 13 and 17 take roughly 15-30 minutes each and script 22 about 7 minutes; the others finish within seconds.
Script 22 downloads the KEGG pathway annotation and therefore needs network access to rest.kegg.jp. All random
steps use fixed seeds. Script 10 must be run in a UTF-8 locale because the source spreadsheets
are in Chinese (this is the default in R 4.2 or later on Windows 10 or later). Scripts 13, 16 and 18
also read aggregate outputs of scripts 1-9 from `results/`.

### Input files expected in `data/raw/`

| File | Content |
|---|---|
| `EF_positive.csv` | Enrichment-fold matrix from the sequencing provider (646,540 peptides x 100 samples; negative peptides carry EF = 1) |
| `QC_result.csv` | Per-sample read totals from the provider's quality-control output |
| `biochem_cbc.xlsx` | Haematology and biochemistry, one row per participant |
| `case_information.xlsx` | Clinical case sheet of the 50 patients |
| `sample_sheet.xlsx` | PhIP-Seq sample sheet (two plates, biobank registration dates) |
| `Supplementary Table 1 (original).xlsx` | Participant table of the manuscript before the six columns were added |
| `positive_control_correlation_plate1.png` | Provider's correlation plot of the two positive-control replicates of plate 1 |
| `Supplementary Table 3.xlsx`, `Supplementary Table 4.xlsx`, `Supplementary Table 5.xlsx` | Supplementary Tables 3-5 of the manuscript (peptides flagged in the primary screen; GO and KEGG enrichment of their genes); used by script 22 |
| `Figure_1_original.tif` | Figure 1 of the manuscript as first composed (six panels a-f, 2331 x 3454 pixels); used by script 23 |
| `control_comorbidity.xlsx` | Structured symptom and condition form for the 50 controls, supplied by the recruiting centre on 25 December 2026; used by `analysis_20261230.py` |
| `control_spirometry.xlsx` | Spirometry and smoking questionnaire of the 50 controls, supplied by the recruiting centre on 29 December 2026; used by `analysis_20261230.py` |

Scripts 1-9 use the first, third, fourth and fifth of these files.

## Software

- Scripts 1-9: R 4.4.1 on Windows 11; caret 7.0-1, clinfun 1.1.5, clusterProfiler 4.14.6,
  ggplot2 4.0.2, glmnet 4.1-10, org.Hs.eg.db 3.20.0, pROC 1.19.0.1, SHAPforxgboost 0.2.0,
  vegan 2.7-3, xgboost 3.2.0.1 and the further packages loaded at the top of each script.
- Scripts 10-21 (archived run): R 4.3.3 on Linux; caret 6.0-94, clinfun 1.1.6, data.table 1.14.10,
  ggplot2 4.0.5, glmnet 4.1-8, mRMRe 2.1.3.1, pROC 1.18.5, readxl 1.4.3, SHAPforxgboost 0.2.0,
  vegan 2.6-4, WGCNA 1.72-5, xgboost 3.2.1.1; Python 3.13 with openpyxl 3.1.5.
- Script 22 (archived run): R 4.5.3 on Linux; clusterProfiler 4.18.4, org.Hs.eg.db 3.20.0,
  data.table 1.18.6.1, Matrix 1.7-5, readxl 1.5.0.1; KEGG pathway annotation retrieved on 21 December 2026.
- Script 23 (archived run): Python 3.13 with Pillow 13.0.0 and numpy 2.5.3.
- `scripts_20261225/` and `analysis_20261230.py` (archived run): Python 3.13 on Linux with
  numpy, pandas, scipy, scikit-learn, statsmodels, openpyxl and matplotlib.

Results that depend on random resampling (scripts 13, 15, 16, 17, 22) can differ in the last digit
between package versions.

## Data availability

Individual-level data (the enrichment-fold matrix, clinical records, the participant table) are
not distributed with the code because of ethics requirements; they are available from the
corresponding authors on reasonable request. The folders `results/` and `results_revision/`
contain aggregate results only (per-peptide statistics, model summaries and
counts).

## Files in `results/`

Scripts 1-9 write to separate output folders (`results_ef/`, `results_clinical/` and so on). Their
aggregate outputs are collected in `results/` under the file names used by the scripts. Scripts 6
and 8 both write a file called `final_classification.csv`; the two files are stored as
`stage4_goal1_final_classification.csv` (script 6, age-related analysis of the six top peptides)
and `stage4_goal3_final_classification.csv` (script 8, pattern classification of the 11 consensus
features).

## Licence

MIT (see `LICENSE`).
