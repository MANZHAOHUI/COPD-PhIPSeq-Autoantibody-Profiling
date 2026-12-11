# =============================================================================
# 15_revision_within_copd_permanova.R
# Association of clinical variables with the overall autoantibody profile within
# the 50 COPD patients (Reviewer 1 comment 2; Reviewer 2 comment 4).
# PERMANOVA (vegan::adonis2), Jaccard distance on peptide positivity, 9,999
# permutations, marginal test of each variable adjusted for age, sex and smoking.
# Output: results_revision/S9b_clinical_factors.csv, results_revision/S9b_note_gold_grade.csv
# =============================================================================
suppressMessages({library(data.table); library(vegan)})
source(file.path("scripts", "00_revision_common.R"))
d <- load_participants(); ef <- load_ef_analysis_set(d); C <- load_clinical32(d)
cop <- d$Disease == 1; dc <- d[cop, ]
Bc <- ef$B[, cop]; Bc <- Bc[rowSums(Bc) >= 2 & rowSums(Bc) <= 48, ]
D <- vegdist(t(Bc), method = "jaccard", binary = TRUE)
dc$sevn <- as.integer(factor(dc$Severity, levels = c("Mild", "Moderate", "Severe"))); dc$ratio <- dc$FEV1_FVC; dc$fev1pp <- dc$FEV1_pct_pred; dc$pathogen <- dc$Pathogen_detected
dc$sys_steroid <- dc$Systemic_steroid; dc$ics <- dc$Inhaled_steroid; dc$smk_index <- dc$Smoking_index; dc$crp <- dc$CRP
dc$eos <- C[cop, "Eos_abs"]; dc$neut <- C[cop, "Neut_abs"]; dc$lymph <- C[cop, "Lymph_abs"]
vars <- c(sevn = "Severity group (Mild, Moderate, Severe; coded 1–3)", ratio = "Post-bronchodilator FEV1/FVC", fev1pp = "FEV1 % predicted", AECOPD = "Acute exacerbation at index admission",
          pathogen = "Pathogen detected", sys_steroid = "Systemic corticosteroid in treatment record", ics = "Inhaled corticosteroid in treatment record",
          smk_index = "Smoking index (cigarette-years)", eos = "Eosinophil count", neut = "Neutrophil count", lymph = "Lymphocyte count", crp = "C-reactive protein")
set.seed(42); pm <- data.frame()
for (v in names(vars)) {
  k <- !is.na(dc[[v]]); dd <- dc[k, ]; Dk <- as.dist(as.matrix(D)[k, k])
  if (v == "smk_index") { fml <- as.formula(paste("Dk ~", v, "+ Age + Sex_male")) } else { fml <- as.formula(paste("Dk ~", v, "+ Age + Sex_male + Smoking")) }
  a <- adonis2(fml, data = dd, by = "margin", permutations = 9999)
  pm <- rbind(pm, data.frame(Variable = vars[[v]], n = sum(k), R2 = round(a[v, "R2"], 4), F = round(a[v, "F"], 3), p = a[v, "Pr(>F)"]))
}
pm$BH_adjusted_p <- signif(round(p.adjust(pm$p, "BH"), 3), 2); pm$p <- signif(pm$p, 2)
write_table(pm, "S9b_clinical_factors"); print(pm, row.names = FALSE)
cat("peptides used for the distance:", nrow(Bc), "\n")
## The recorded GOLD grade coded 1-4 instead of the three severity groups (reported in the table note)
set.seed(42); dc$gold4 <- dc$GOLD_grade
a4 <- adonis2(D ~ gold4 + Age + Sex_male + Smoking, data = dc, by = "margin", permutations = 9999)
write_table(data.frame(Variable = "Recorded GOLD grade (coded 1–4)", n = nrow(dc), R2 = round(a4["gold4", "R2"], 4), F = round(a4["gold4", "F"], 3), p = signif(a4["gold4", "Pr(>F)"], 2)), "S9b_note_gold_grade")
