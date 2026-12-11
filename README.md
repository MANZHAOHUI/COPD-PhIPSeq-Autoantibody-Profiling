# PhIP-Seq serum autoantibody profiling in COPD: analysis code

Analysis code for a cross-sectional PhIP-Seq study of 50 patients with chronic obstructive
pulmonary disease (COPD) and 50 healthy controls (HC). Project code: LCKY-2024-035.

> Manuscript title (working title, to be finalised by the authors): *Proteome-wide Autoantibody
> Profiling by PhIP-Seq in Chronic Obstructive Pulmonary Disease: an exploratory cross-sectional
> study*.

Scripts 1-9 are the primary analysis pipeline. Scripts 10-21 contain the fully nested
cross-validation, the selection-aware permutation analysis, the sensitivity analyses, and the
code that writes Supplementary Tables 6-12 and Supplementary Figure 1.

## Summary of the findings supported by this code

- Ten peptides differ between the COPD cohort and HC after false discovery rate correction
  (five higher, five lower in COPD), most consistently peptides of QTRT1 and RGS6.
- Patients (51-86 years) and controls (18-48 years) do not overlap in age. Disease and age
  cannot be separated in this cohort; all differences are cohort-associated.
- The 11-peptide LASSO classifier has an AUC of 0.942 when the panel is selected on all samples
  and 0.797 when the complete selection pipeline is nested within cross-validation.
- An inverted-U pattern of seven consensus peptides across severity groups is not
  distinguishable from chance once feature selection is accounted for (permutation p = 0.57).

## Layout

```
scripts/            analysis scripts (run from the repository root; scripts 1-9 write to results_*/ folders)
results/            aggregate outputs of scripts 1-9, collected in one folder
results_revision/   aggregate outputs of scripts 10-21
logs/               console output of scripts 10-21 from the archived run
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
| `00_revision_common.R` | Shared paths, loaders and constants for scripts 10-21 | - |
| `10_revision_prepare_participants.R` | De-identified participant table, cohort summary | `data/derived/participants.csv`, `cohort_summary.csv` |
| `11_revision_prepare_ef.R` | EF subsets, read totals, positive peptides per sample | `data/derived/*.csv`, `library_summary.csv` |
| `12_revision_differential_fdr_tiers.R` | Differential statistics, FDR and tiers recomputed from the EF matrix | Tables S7a, S7b |
| `13_revision_nested_cv_classifiers.R` | Fully nested cross-validation of the classifier pipeline; FDR-only sensitivity model | Tables S6a-S6c |
| `14_revision_sensitivity_age_subsets.R` | Age strata and clinical/technical subsets | Tables S8, S9a |
| `15_revision_within_copd_permanova.R` | Clinical variables vs. autoantibody profile within COPD | Table S9b |
| `16_revision_severity_selection_aware.R` | Quadratic model details; selection-aware permutation screen | Tables S10a-S10c |
| `17_revision_severity_nested_classification.R` | Fully nested three-class severity models | Tables S10d, S10f |
| `18_revision_qc_overlap_enrichment_known_antigens.R` | Model inputs, sequencing depth, peptide overlap, enrichment details, reported COPD autoantigens | Tables S10e, S11a-S11d, S12 |
| `19_revision_write_supplementary_tables.py` | Collects the tables into one workbook | `Supplementary Tables 6-12.xlsx` |
| `20_revision_supplementary_table1.py` | Adds six columns to Supplementary Table 1 | `data/derived/` (individual-level) |
| `21_revision_supplementary_figure1.R` | Supplementary Figure 1 | `results_revision/figures/` |

## How to run scripts 10-21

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
python  scripts/19_revision_write_supplementary_tables.py
python  scripts/20_revision_supplementary_table1.py
Rscript scripts/21_revision_supplementary_figure1.R
```

Scripts 13 and 17 take roughly 15-30 minutes each; the others finish within seconds. All random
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

Scripts 1-9 use the first, third, fourth and fifth of these files.

## Software

- Scripts 1-9: R 4.4.1 on Windows 11; caret 7.0-1, clinfun 1.1.5, clusterProfiler 4.14.6,
  ggplot2 4.0.2, glmnet 4.1-10, org.Hs.eg.db 3.20.0, pROC 1.19.0.1, SHAPforxgboost 0.2.0,
  vegan 2.7-3, xgboost 3.2.0.1 and the further packages loaded at the top of each script.
- Scripts 10-21 (archived run): R 4.3.3 on Linux; caret 6.0-94, clinfun 1.1.6, data.table 1.14.10,
  ggplot2 4.0.5, glmnet 4.1-8, mRMRe 2.1.3.1, pROC 1.18.5, readxl 1.4.3, SHAPforxgboost 0.2.0,
  vegan 2.6-4, WGCNA 1.72-5, xgboost 3.2.1.1; Python 3.13 with openpyxl 3.1.5.

Results that depend on random resampling (scripts 13, 15, 16, 17) can differ in the last digit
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
