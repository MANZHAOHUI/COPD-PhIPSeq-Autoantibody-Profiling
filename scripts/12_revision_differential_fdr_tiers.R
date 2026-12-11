# =============================================================================
# 12_revision_differential_fdr_tiers.R
# COPD-versus-HC differential reactivity on the 5,592-peptide analysis set with
# nominal and Benjamini-Hochberg-adjusted p-values, tiers and step-wise counts
# (Reviewer 1 comment 8, Reviewer 2 comment 2).
# Outputs: results_revision/differential_results_revision.csv (all 5,592 peptides),
#          S7a_candidates.csv, S7b_stepwise_counts.csv
# =============================================================================
suppressMessages(library(data.table))
source(file.path("scripts", "00_revision_common.R"))
d <- load_participants(); ef <- load_ef_analysis_set(d); E <- ef$E; B <- ef$B
co <- d$Disease == 1; hc <- !co
wp <- apply(E, 1, function(x) wilcox.test(x[co], x[hc], exact = FALSE)$p.value)
fr <- t(apply(B, 1, function(x) { f <- fisher.test(matrix(c(sum(x[co] == 1), sum(x[co] == 0), sum(x[hc] == 1), sum(x[hc] == 0)), 2)); c(f$p.value, f$estimate) }))
o <- data.table(Peptide_ID = ef$pid, GeneName = ef$gene, COPD_pos_n = rowSums(B[, co]), HC_pos_n = rowSums(B[, hc]),
                wilcox_p = wp, fisher_p = fr[, 1], fisher_or = fr[, 2])
o[, wilcox_fdr := p.adjust(wilcox_p, "BH")]; o[, fisher_fdr := p.adjust(fisher_p, "BH")]
o[, direction := fifelse(COPD_pos_n > HC_pos_n, "Up", fifelse(COPD_pos_n < HC_pos_n, "Down", fifelse(rowMeans(E[, co]) >= rowMeans(E[, hc]), "Up", "Down")))]
o[, tier := fifelse(wilcox_fdr < 0.05 & fisher_fdr < 0.05, "Gold",
            fifelse((wilcox_fdr < 0.05 & fisher_p < 0.05) | (fisher_fdr < 0.05 & wilcox_p < 0.05), "Silver",
            fifelse((wilcox_p < 0.01 | fisher_p < 0.01) & fisher_or > 2, "Bronze", "")))]
o[, grade := fifelse(wilcox_p <= 0.01, "Grade I", fifelse(wilcox_p <= 0.05, "Grade II", ""))]
o[, fdr_significant := wilcox_fdr < 0.05 | fisher_fdr < 0.05]
write_table(o[order(wilcox_p)], "differential_results_revision")

S7a <- o[tier != "", .(Peptide_ID, Gene = GeneName, Direction = direction, COPD_positive_n = COPD_pos_n, HC_positive_n = HC_pos_n,
  Wilcoxon_p = signif(wilcox_p, 3), Wilcoxon_FDR = signif(wilcox_fdr, 3), Fisher_p = signif(fisher_p, 3), Fisher_FDR = signif(fisher_fdr, 3),
  Fisher_OR = signif(fisher_or, 3), Tier = tier, Grade = grade, FDR_significant = fifelse(fdr_significant, "yes", "no"),
  In_Table_1 = fifelse(Peptide_ID %in% TABLE1_16, "yes", "no"), In_11_peptide_panel = fifelse(Peptide_ID %in% PANEL11, "yes", "no"))]
S7a <- S7a[order(factor(Tier, levels = c("Gold", "Silver", "Bronze")), Wilcoxon_p)]
f10 <- o[fdr_significant == TRUE]
lib <- fread(need_file(file.path(DIR_REV, "library_summary.csv")))
S7b <- data.frame(Step = c("Peptides in the library", "Peptides positive in >= 10% of samples in at least one group (analysis set)",
    "Wilcoxon nominal p <= 0.01 (Grade I), all / higher in COPD", "Wilcoxon nominal 0.01 < p <= 0.05 (Grade II), all / higher in COPD",
    "Tiered candidates (Gold + Silver + Bronze)", "Gold (Wilcoxon FDR < 0.05 and Fisher FDR < 0.05)", "Silver (one FDR < 0.05, the other nominal p < 0.05)",
    "Bronze (Wilcoxon or Fisher nominal p < 0.01 and odds ratio > 2)", "FDR < 0.05 in at least one test (higher / lower in COPD)", "Wilcoxon FDR < 0.05", "Fisher FDR < 0.05"),
  n = c(format(as.integer(lib$Value[1]), big.mark = ","), nrow(o), sprintf("%d / %d", sum(o$grade == "Grade I"), sum(o$grade == "Grade I" & o$direction == "Up")),
        sprintf("%d / %d", sum(o$grade == "Grade II"), sum(o$grade == "Grade II" & o$direction == "Up")), sum(o$tier != ""), sum(o$tier == "Gold"), sum(o$tier == "Silver"), sum(o$tier == "Bronze"),
        sprintf("%d (%d / %d)", nrow(f10), sum(f10$direction == "Up"), sum(f10$direction == "Down")), sum(o$wilcox_fdr < 0.05), sum(o$fisher_fdr < 0.05)))
write_table(S7a, "S7a_candidates"); write_table(S7b, "S7b_stepwise_counts")
print(S7b, row.names = FALSE, right = FALSE)
cat("FDR-significant peptides:", paste(f10[order(wilcox_p)]$Peptide_ID, f10[order(wilcox_p)]$GeneName, collapse = "; "), "\n")
cat("Genes carrying FDR-significant peptides (NP_001357208.1 counted as RGS6):", length(unique(sub("NP_001357208.1", "RGS6", f10$GeneName))), "\n")
cat("Table 1 peptides that are FDR-significant:", sum(o[Peptide_ID %in% TABLE1_16]$fdr_significant), "of 16; panel tiers:", paste(names(table(o[Peptide_ID %in% PANEL11]$tier)), table(o[Peptide_ID %in% PANEL11]$tier), collapse = ", "), "\n")
