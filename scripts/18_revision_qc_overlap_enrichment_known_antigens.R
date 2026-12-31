# =============================================================================
# 18_revision_qc_overlap_enrichment_known_antigens.R
#   S10e input variables of the severity models M1-M4 (Reviewer 1 comment 4, Reviewer 2 minor comment 1)
#   S11a sequencing depth by group and plate (Reviewer 2 minor comment 8)
#   S11b sequence overlap between peptides of the same epitope region (Reviewer 2 minor comment 8)
#   S11c/d enrichment of the seven consensus genes with contributing genes (Reviewer 1 comment 9)
#   S12  library peptides of eight previously reported COPD autoantigens (Reviewer 2 comment 5)
# Inputs: original aggregate outputs in results/, derived inputs of scripts 10-11
# =============================================================================
suppressMessages(library(data.table))
source(file.path("scripts", "00_revision_common.R"))
d <- load_participants(); co <- d$Disease == 1; hc <- !co

## ---- S10e: model inputs ---------------------------------------------------------
uv <- fread(need_file(file.path(DIR_ORIG, "univariate_clinical_severity.csv"))); m14 <- fread(need_file(file.path(DIR_ORIG, "M1M4_classification_results.csv")))
mr <- fread(need_file(file.path(DIR_ORIG, "mRMR_selected_peptides.csv"))); pepdom <- fread(need_file(file.path(DIR_ORIG, "LASSO_peptide_domain_selected.csv")))
stopifnot(nrow(uv) == 39, nrow(mr) == 30, nrow(pepdom) == 20)
S10e <- data.frame(Model = c("M1", "M2", "M3", "M4"), Features_n = m14$n_feat,
  Input_variables = c("Age (z-standardised), sex, smoking status", paste(sub("PCT_platelet", "PCT (plateletcrit)", uv$Indicator), collapse = ", "),
                      paste(sprintf("%s (%s)", mr$GeneName, mr$Peptide_ID), collapse = ", "), paste0("HCT, TBil, TG, TC; ", paste(pepdom$GeneName, collapse = ", "))))
write_table(S10e, "S10e_model_inputs")

## ---- S11a: sequencing depth -----------------------------------------------------
tot <- fread(need_file(file.path(DIR_DERIVED, "read_totals.csv")), colClasses = c(SampleID = "character"))
dep <- tot$total_reads[match(d$SampleID, tot$SampleID)] / 1e6; stopifnot(!anyNA(dep))
q <- function(x) sprintf("%.2f (%.2f–%.2f); range %.2f–%.2f", median(x), quantile(x, .25), quantile(x, .75), min(x), max(x))
grp <- list("All samples (n = 100)" = rep(TRUE, 100), "COPD (n = 50)" = co, "HC (n = 50)" = hc, "Plate 1 (n = 50)" = d$Plate == 1, "Plate 2 (n = 50)" = d$Plate == 2)
S11a <- data.frame(Group = names(grp), Reads_million_median_IQR_range = sapply(grp, function(s) q(dep[s])), Mean = round(sapply(grp, function(s) mean(dep[s])), 2),
                   Samples_below_4M = sapply(grp, function(s) sum(dep[s] < 4)))
write_table(S11a, "S11a_depth")
cat(sprintf("total %.2f M reads; mean %.2f M; range %.2f-%.2f M; COPD vs HC Wilcoxon p = %.2f; plate 1 vs plate 2 Wilcoxon p = %.3f\n", sum(dep), mean(dep), min(dep), max(dep),
            wilcox.test(dep[co], dep[hc])$p.value, wilcox.test(dep[d$Plate == 1], dep[d$Plate == 2])$p.value))

## ---- S11b: longest shared contiguous sequence -----------------------------------
efs <- fread(need_file(file.path(DIR_DERIVED, "EF_superset_pos4.csv")), header = TRUE, select = c("Peptide", "Peptide_ID", "GeneName"))
lcs <- function(a, b) {
  best <- 0L; A <- strsplit(a, "")[[1]]; Bv <- strsplit(b, "")[[1]]; M <- matrix(0L, length(A) + 1, length(Bv) + 1)
  for (i in seq_along(A)) for (j in seq_along(Bv)) if (A[i] == Bv[j]) { M[i + 1, j + 1] <- M[i, j] + 1L; if (M[i + 1, j + 1] > best) best <- M[i + 1, j + 1] }
  best
}
# best ungapped alignment: largest number of identical residues in any window of w aligned positions (tolerates substitutions)
win <- function(a, b, w = 16L) {
  A <- strsplit(a, "")[[1]]; Bv <- strsplit(b, "")[[1]]; best <- 0L
  for (off in seq(-(length(Bv) - w), length(A) - w)) {
    i0 <- max(off, 0L); j0 <- max(-off, 0L); n <- min(length(A) - i0, length(Bv) - j0); if (n < w) next
    cs <- c(0L, cumsum(A[i0 + seq_len(n)] == Bv[j0 + seq_len(n)])); best <- max(best, cs[(w + 1):(n + 1)] - cs[1:(n - w + 1)])
  }
  best
}
prs <- list(c("#633436", "#151683"), c("#633436", "#151682"), c("#151682", "#151683"), c("#476496", "#476500"), c("#490659", "#645334"), c("#490659", "#490662"), c("#645334", "#490662"), c("#541310", "#340135"))
sup <- load_ef_superset(d); posm <- sup$B[match(unique(unlist(prs)), sup$pid), ] == 1; rownames(posm) <- unique(unlist(prs)); stopifnot(!anyNA(posm))
sq <- function(id) efs[Peptide_ID == id, Peptide]
S11b <- data.frame(Peptide_A = sapply(prs, `[`, 1), Gene_A = sapply(prs, function(x) efs[Peptide_ID == x[1], GeneName]),
                   Peptide_B = sapply(prs, `[`, 2), Gene_B = sapply(prs, function(x) efs[Peptide_ID == x[2], GeneName]),
                   Longest_shared_contiguous_sequence_aa = sapply(prs, function(x) lcs(sq(x[1]), sq(x[2]))),
                   Identical_residues_in_best_ungapped_16_residue_window = sapply(prs, function(x) win(sq(x[1]), sq(x[2]))),
                   Samples_positive_for_both = sapply(prs, function(x) sum(posm[x[1], ] & posm[x[2], ])),
                   Samples_positive_for_A_only = sapply(prs, function(x) sum(posm[x[1], ] & !posm[x[2], ])),
                   Samples_positive_for_B_only = sapply(prs, function(x) sum(!posm[x[1], ] & posm[x[2], ])),
                   Spearman_rho_of_log2_EF = round(sapply(prs, function(x) cor(sup$L[match(x[1], sup$pid), ], sup$L[match(x[2], sup$pid), ], method = "spearman")), 2))
write_table(S11b, "S11b_overlap"); print(S11b, row.names = FALSE)
# systematic check of all pairs among the peptides of Table 1 and of the 11-peptide panel
ids <- unique(c(TABLE1_16, PANEL11)); cmb <- t(combn(ids, 2)); wv <- apply(cmb, 1, function(x) win(sq(x[1]), sq(x[2])))
hit <- cmb[wv >= 12, , drop = FALSE]; listed <- sapply(prs, function(x) paste(sort(x), collapse = " "))
cat(sprintf("pairs among the %d peptides of Table 1 and the panel with >= 12 of 16 identical aligned residues: %d; not listed in Table S11b: %s\n", length(ids), nrow(hit),
            paste(setdiff(apply(hit, 1, function(x) paste(sort(x), collapse = " ")), listed), collapse = "; ")))

## ---- S11c / S11d: enrichment of the seven consensus genes -----------------------
go <- fread(need_file(file.path(DIR_ORIG, "GO_BP_set1_consensus7.csv"))); kg <- fread(need_file(file.path(DIR_ORIG, "KEGG_set1_consensus7.csv")))
write_table(go[, .(ID, Description, GeneRatio, BgRatio, pvalue = signif(pvalue, 3), p.adjust = signif(p.adjust, 3), Contributing_genes = geneID, Count)], "S11c_GO_7_genes")
write_table(kg[, .(ID, Description, GeneRatio, BgRatio, pvalue = signif(pvalue, 3), p.adjust = signif(p.adjust, 3), Contributing_gene_Entrez_ID = geneID, Count)], "S11d_KEGG_7_genes")
sig <- go[p.adjust < 0.05]
cat("GO-BP terms with adjusted p < 0.05:", nrow(sig), "; supported by one gene:", sum(sig$Count == 1), "; by two genes:", sum(sig$Count == 2), "(", paste(names(table(sig[Count == 2]$geneID)), table(sig[Count == 2]$geneID), collapse = ", "), ")\n")
cat("KEGG pathways:", nrow(kg), "; adjusted p range", paste(signif(range(kg$p.adjust), 3), collapse = "-"), "; genes:", paste(names(table(kg$geneID)), table(kg$geneID), collapse = ", "), "\n")

## ---- S12: previously reported COPD autoantigens ---------------------------------
ka <- fread(need_file(file.path(DIR_DERIVED, "EF_known_antigens.csv")), header = TRUE, check.names = FALSE)
X <- as.matrix(ka[, d$SampleID, with = FALSE]) > 1
ka[, n_COPD := rowSums(X[, co])]; ka[, n_HC := rowSums(X[, hc])]; ka[, n_all := n_COPD + n_HC]; ka[, pass := n_COPD >= 5 | n_HC >= 5]
prot <- c(ACAN = "Aggrecan", BPI = "Bactericidal/permeability-increasing protein (BPI)", CRYAB = "αB-crystallin", ELN = "Elastin", HSPA5 = "GRP78 (HSPA5)",
          KRT18 = "Cytokeratin 18", KRT19 = "Cytokeratin 19", LTF = "Lactoferrin")
smy <- ka[, .(lib = .N, anypos = sum(n_all >= 1), maxpos = max(n_all), le4 = sum(n_all <= 4), pass = sum(pass)), by = GeneName][order(GeneName)]
S12 <- data.frame(Gene = smy$GeneName, Protein = prot[smy$GeneName], smy$lib, smy$anypos, smy$maxpos, smy$le4, smy$pass)
S12 <- rbind(S12, data.frame(Gene = "Total", Protein = "", smy.lib = sum(smy$lib), smy.anypos = sum(smy$anypos), smy.maxpos = max(smy$maxpos), smy.le4 = sum(smy$le4), smy.pass = sum(smy$pass)))
names(S12)[3:7] <- c("Library peptides (n)", "Peptides positive in at least one sample (n)", "Maximum number of positive samples for any peptide (of 100)",
                     "Peptides positive in <= 4 of 100 samples (n)", "Peptides in the 5,592-peptide analysis set (n)")
write_table(S12, "S12_known_antigens")
o <- fread(need_file(file.path(DIR_REV, "differential_results_revision.csv")))
print(o[Peptide_ID %in% ka[pass == TRUE]$Peptide_ID, .(Peptide_ID, GeneName, COPD_pos_n, HC_pos_n, wilcox_p, wilcox_fdr, fisher_p, fisher_fdr)])
