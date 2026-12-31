# -*- coding: utf-8 -*-
"""19_revision_write_supplementary_tables.py
Collects the tables written by scripts 12-18 and 22 into one workbook (Supplementary Tables 6-12).

Run from the repository root:  python scripts/19_revision_write_supplementary_tables.py
Inputs : results_revision/S*.csv
Output : results_revision/Supplementary Tables 6-12.xlsx
"""
import csv, os
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

DIR = "results_revision"
OUT = os.path.join(DIR, "Supplementary Tables 6-12.xlsx")
# Remove this marker once the clinical authors have verified the treatment records.
PENDING_P3 = " [TO BE CONFIRMED P3 by the clinical authors]"
_g = list(csv.DictReader(open(os.path.join(DIR, "S9b_note_gold_grade.csv"), encoding="utf-8")))[0]
GOLD4_NOTE = "R2 = %s, F = %s, p = %s" % (_g["R2"], _g["F"], _g["p"])

META = [  # (csv name, sheet name, title, note)
    ("S6a_nested_cv", "Table S6a", "Supplementary Table 6a. Discrimination of COPD from HC: features selected on the full dataset versus fully nested cross-validation.",
     "Stratified 5-fold cross-validation repeated 10 times (50 folds). 'Features selected on the full dataset' reproduces the primary analysis, in which the 11-peptide panel was derived from all 100 samples before cross-validation. In the fully nested analysis, every data-dependent step (positivity filtering, differential testing and tiering, WGCNA, mRMR, LASSO, XGBoost SHAP and support scoring for the peptide panel; median imputation and standardisation for the clinical indices) was repeated within each training fold. Pooled out-of-fold AUC was computed on the mean out-of-fold predicted probability over the 10 repeats. Age alone separates the two groups completely because the age ranges do not overlap (HC 18–48 years; COPD 51–86 years); the covariate-only row is from the non-nested cross-validation, which involves no feature selection."),
    ("S6b_panel_stability", "Table S6b", "Supplementary Table 6b. Number of nested training folds (of 50) in which each peptide of the 11-peptide panel was re-selected.", ""),
    ("S6c_details", "Table S6c", "Supplementary Table 6c. Additional details of the fully nested analysis and sensitivity analysis restricted to FDR-significant peptides.",
     "In the sensitivity analysis, the positivity filter, both tests and the Benjamini–Hochberg correction were repeated within each training fold (same folds as in Table S6a); peptides with FDR < 0.05 in at least one test entered a LASSO model."),
    ("S7a_candidates", "Table S7a", "Supplementary Table 7a. The 92 tiered candidate peptides with nominal and FDR-adjusted p-values.",
     "Benjamini–Hochberg correction across all 5,592 peptides of the analysis set. Positivity: EF > 1. Tier definitions are given in Methods 2.4."),
    ("S7b_stepwise_counts", "Table S7b", "Supplementary Table 7b. Number of peptides retained at each step of the differential analysis.", ""),
    ("S8_age", "Table S8", "Supplementary Table 8. Age-related sensitivity analyses for the 10 FDR-significant peptides.",
     "The age ranges of the two groups do not overlap (HC 18–48 years; COPD 51–86 years), so age and disease cannot be separated statistically. The table shows seropositivity by age stratum, the comparison of the two adjacent age strata across groups (Fisher's exact test), and Spearman correlation of log2(EF) with age within each group. NA: no positive sample in that group."),
    ("S9a_sensitivity", "Table S9a", "Supplementary Table 9a. Sensitivity analyses of the 10 FDR-significant peptides in clinical and technical subsets.",
     "Wilcoxon rank-sum test on log2(EF); positivity: EF > 1. Exacerbation status refers to the index admission. The two 96-well plates each contained 25 COPD and 25 HC samples. Two patients had a recorded post-bronchodilator FEV1/FVC of 0.70 and 0.80."),
    ("S9b_clinical_factors", "Table S9b", "Supplementary Table 9b. Association of clinical variables with the overall autoantibody profile within COPD patients (PERMANOVA).",
     "PERMANOVA (vegan::adonis2, Jaccard distance on peptide positivity, 9,999 permutations, marginal test for each variable adjusted for age, sex and smoking). Corticosteroid variables were derived from free-text treatment records" + PENDING_P3 + ". Severity was coded as the three groups used in the manuscript (Mild = GOLD 1, Moderate = GOLD 2, Severe = GOLD 3–4); with the recorded GOLD grade coded 1–4 the result was similar (" + GOLD4_NOTE + ")."),
    ("S10a_quadratic", "Table S10a", "Supplementary Table 10a. Quadratic-model, trend-test and permutation results for the 11 consensus features across the ordered severity groups.",
     "Model: y = b0 + b1*(s - m) + b2*(s - m)^2, with s = 0 (HC), 1 (Mild), 2 (Moderate), 3 (Severe) and m = 1.17, the mean of s over the 100 participants; b1 therefore refers to the centred score. Vertex location on the 0–3 scale = m - b1/(2*b2). For the seven peptides the models and tests include all 100 participants; for the four clinical indices they include the 50 patients only (three severity groups), with missing values replaced by the patient median. BH and Bonferroni adjustment across the 11 features. Permutation p-values are based on 1,000 permutations; '< 0.001' means that no permutation reached the observed statistic. These tests were applied to features that had been selected on the same data and are therefore descriptive (see Table S10c)."),
    ("S10b_consensus_peptides", "Table S10b", "Supplementary Table 10b. The seven consensus peptides: HC versus COPD and within-COPD analyses reported separately.",
     "The within-COPD p-values are not corrected for the preceding feature selection; their ranks among all 5,327 peptides tested within COPD are given for orientation (see Table S10c)."),
    ("S10c_selection_aware", "Table S10c", "Supplementary Table 10c. Selection-aware permutation analysis of severity-associated peptides within COPD.",
     "A Kruskal–Wallis test across Mild/Moderate/Severe was applied to all 5,327 peptides with non-constant log2(EF) among the 50 COPD patients; severity labels were permuted 5,000 times and the complete screen was repeated in every permutation. Empirical p: proportion of permutations in which the number of peptides below the threshold was at least as large as observed."),
    ("S10d_nested_severity", "Table S10d", "Supplementary Table 10d. Three-class severity classification with fully nested resampling (balanced accuracy).",
     "Multinomial elastic-net models; stratified 5-fold cross-validation repeated 20 times with all filtering, imputation and tuning inside the training folds. Chance level for balanced accuracy is 0.333; assigning every patient to the majority class (Severe) gives an accuracy of 0.54 (27/50). Permutation p from label permutation (200 permutations)."),
    ("S10e_model_inputs", "Table S10e", "Supplementary Table 10e. Input variables of the severity models M1–M4 (Table 4).",
     "The 39 clinical variables of M2 comprise 35 measured analytes (the 32 analytes of Supplementary Table 1 plus total protein, albumin and albumin/globulin ratio) and four derived ratios (NLR, MLR, PLR and eosinophil-to-neutrophil ratio)."),
    ("S10f_confusion", "Table S10f", "Supplementary Table 10f. Confusion matrices and class-specific sensitivity of the fully nested three-class severity models.",
     "Mean number of patients per cell over the 20 repeats of the nested cross-validation of Table S10d. Sensitivity (recall) = correctly classified patients / patients in the class."),
    ("S10g_clinical_sensitivity", "Table S10g", "Supplementary Table 10g. The four clinical indices across the three severity groups with and without two patients with implausible or extreme laboratory records.",
     "Participant 61 (haematocrit 10.5%, MCHC 1,400 g/L) and participant 62 (haemoglobin 230 g/L, total bilirubin 79.7 μmol/L) both belong to the Moderate group [TO BE CONFIRMED P13 by the clinical authors]. Quadratic model and Jonckheere–Terpstra test as in Table S10a (patients only; missing values replaced by the patient median, so that group means can differ slightly from the means of the available values); Kruskal–Wallis test across the three groups."),
    ("S11a_depth", "Table S11a", "Supplementary Table 11a. Sequencing depth (million reads per sample).",
     "Per-sample totals are taken from the quality-control table of the sequencing provider (column total_count); total 353.42 million reads. COPD vs HC: Wilcoxon p = 0.76; plate 1 vs plate 2: Wilcoxon p = 0.013. Positive peptides per sample (Supplementary Figure 1b): COPD median 2,907 (range 137–8,810), HC median 2,715.5 (range 472–11,330); Wilcoxon p = 0.70."),
    ("S11b_overlap", "Table S11b", "Supplementary Table 11b. Sequence overlap between peptides assigned to the same epitope region.",
     "Each library peptide is 56 amino acids long. NP_001357208.1 is a RefSeq protein accession; its peptide #633436 shares 25–32 contiguous residues with the RGS6 peptides #151683 and #151682. The MARCHF4 and MARCHF9 peptides share only six contiguous residues but 14 of 16 residues in the best ungapped alignment (SSLDSGMRTPLCRICF and SSLDSGLRTPQCRICF), and all 22 samples positive for the MARCHF9 peptide were also positive for the MARCHF4 peptide. Positivity: EF > 1 in a sample (n = 100). Among all pairs of the 17 peptides of Table 1 and of the 11-peptide panel, no pair other than those listed had 12 or more identical residues in a 16-residue window."),
    ("S11c_GO_7_genes", "Table S11c", "Supplementary Table 11c. GO-BP enrichment of the seven consensus genes with the genes contributing to each term.",
     "Six of the seven genes were annotated in GO-BP. All 235 terms with adjusted p < 0.10 are listed; 116 have adjusted p < 0.05. Background: genes represented by library peptides (17,035 with GO-BP annotation). With the background of the KEGG analysis (Table S11d; 1,899 genes with GO-BP annotation), no term had adjusted p < 0.05 (smallest adjusted p = 0.11)."),
    ("S11d_KEGG_7_genes", "Table S11d", "Supplementary Table 11d. KEGG enrichment of the seven consensus genes with the gene contributing to each pathway.",
     "Two of the seven genes were annotated in KEGG; Entrez ID 868 = CBLB, 65125 = WNK1. Background: genes of the peptides retained in the severity analysis (positive in at least five of the 50 patients; 820 genes with KEGG annotation). With the background of the GO-BP analysis (genes represented by library peptides; 8,453 genes with KEGG annotation, retrieved in December 2026), the adjusted p-values were 0.038–0.058."),
    ("S11e_enrichment_background_GO", "Table S11e", "Supplementary Table 11e. GO-BP enrichment of the genes of the 4,452 peptides flagged in the primary screen, evaluated against three reference sets.",
     "The 219 GO-BP terms with adjusted p < 0.05 in the genome-wide analysis (Supplementary Figure 2a; Supplementary Table 4) are listed, ordered by p-value. Input: 2,974 gene symbols, 2,611 with GO-BP annotation. Genome-wide background: all 18,986 genes with GO-BP annotation. Library genes as background: the 17,035 annotated genes represented by library peptides; 80 of the 219 terms remained significant. Peptide-number-matched random gene sets: 100,000 random sets of 2,974 library genes, drawn without replacement with probability proportional to the number of library peptides per gene (genes with a flagged peptide: median 42 library peptides; other genes: median 13). Expected genes: mean number of genes of a random set annotated to the term. Empirical p: (number of random sets with at least as many annotated genes as observed + 1) / (100,000 + 1). Adjusted p: Benjamini–Hochberg across the 5,987 terms tested. No term had adjusted p < 0.05 against the random gene sets (smallest adjusted p = 0.24); 161 of the 5,987 terms (2.7%) had an unadjusted empirical p < 0.05. The genes contributing to each term are listed in Supplementary Table 4."),
    ("S11f_enrichment_background_KEGG", "Table S11f", "Supplementary Table 11f. KEGG enrichment of the genes of the 4,452 peptides flagged in the primary screen, evaluated against three reference sets.",
     "KEGG annotation retrieved on 21 December 2026 (pathway maps last updated 18 December 2026). With this annotation, 1,176 input genes were annotated and 11 pathways had adjusted p < 0.05 against the genome-wide background; these 11 are listed. Supplementary Table 5 (Supplementary Figure 2b) was generated with an earlier KEGG annotation (1,097 annotated input genes; five pathways with adjusted p < 0.05, all of which are among the 11). Reference sets as in Table S11e; adjusted p: Benjamini–Hochberg across the 344 pathways tested. Two pathways remained significant with the library genes as background and none against the random gene sets (smallest adjusted p = 0.40)."),
    ("S12_known_antigens", "Table S12", "Supplementary Table 12. Library peptides of eight previously reported COPD autoantigens and their reactivity in the present cohort.",
     "Positivity: EF > 1 in a sample. Only one peptide (elastin, #104120) passed the positivity filter of the analysis set: positive in 7 of 50 COPD patients and 0 of 50 HCs; Wilcoxon p = 0.0065 (FDR = 0.19), Fisher p = 0.012 (FDR = 0.41)."),
]

NAVY = "1D2A5E"
thin = Side(style="thin", color="999999")
BORDER = Border(left=thin, right=thin, top=thin, bottom=thin)
HEAD_FONT = Font(bold=True, color="FFFFFF", name="Arial", size=10)
HEAD_FILL = PatternFill("solid", fgColor=NAVY)


def conv(v):
    if v == "":
        return None
    if v == "NA":
        return "NA"
    try:
        s = v.strip()
        if s.lstrip("-").isdigit() and len(s) < 12:
            return int(s)
        return float(s)
    except ValueError:
        return v


wb = Workbook()
ws = wb.active
ws.title = "Contents"
ws["A1"] = "Supplementary Tables 6–12"
ws["A1"].font = Font(bold=True, size=12, name="Arial")
ws.append([])
ws.append(["Sheet", "Title"])
for c in ws[3]:
    c.font = HEAD_FONT; c.fill = HEAD_FILL; c.border = BORDER
for _, sheet, title, _ in META:
    ws.append([sheet, title])
ws.column_dimensions["A"].width = 14
ws.column_dimensions["B"].width = 150
for row in ws.iter_rows(min_row=4):
    for c in row:
        c.font = Font(name="Arial", size=10); c.border = BORDER

for name, sheet, title, note in META:
    path = os.path.join(DIR, name + ".csv")
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    rows = list(csv.reader(open(path, encoding="utf-8")))
    w = wb.create_sheet(sheet)
    w["A1"] = title
    w["A1"].font = Font(bold=True, size=12, name="Arial")
    r0 = 3
    ncol = len(rows[0])
    if note:
        w["A2"] = note
        w.merge_cells(start_row=2, start_column=1, end_row=2, end_column=max(6, min(ncol, 12)))
        w["A2"].alignment = Alignment(wrap_text=True, vertical="top")
        w["A2"].font = Font(name="Arial", size=9, color="444444")
        w.row_dimensions[2].height = 80 if len(note) <= 900 else 150
        r0 = 4
    for j, h in enumerate([h.replace("_", " ") for h in rows[0]], 1):
        c = w.cell(row=r0, column=j, value=h)
        c.font = HEAD_FONT; c.fill = HEAD_FILL; c.border = BORDER
        c.alignment = Alignment(wrap_text=True, vertical="center")
        w.column_dimensions[get_column_letter(j)].width = min(60, max(13, len(h) * 0.9 if len(h) < 40 else 30))
    w.row_dimensions[r0].height = 62
    for i, row in enumerate(rows[1:], 1):
        for j, v in enumerate(row, 1):
            c = w.cell(row=r0 + i, column=j, value=conv(v))
            c.font = Font(name="Arial", size=10); c.border = BORDER
            if isinstance(c.value, str) and len(c.value) > 60:
                c.alignment = Alignment(wrap_text=True, vertical="top")
    w.freeze_panes = w.cell(row=r0 + 1, column=1)
wb.save(OUT)
print("written:", OUT, "sheets:", len(wb.sheetnames))
