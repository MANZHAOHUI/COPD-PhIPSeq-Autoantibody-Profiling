# =============================================================================
# 14_revision_sensitivity_age_subsets.R
# Sensitivity analyses of the 10 FDR-significant peptides:
#   S8  age strata, adjacent age strata across groups, within-group correlation with age
#       (Reviewer 1 comment 1, Reviewer 2 comment 1, Reviewer 3 comment 1)
#   S9a clinical and technical subsets: stable / exacerbation, ever-smokers, plate 1 / plate 2,
#       exclusion of two patients with FEV1/FVC >= 0.70 (Reviewer 1 comment 2)
# Input: results_revision/differential_results_revision.csv (script 12)
# =============================================================================
suppressMessages(library(data.table))
source(file.path("scripts", "00_revision_common.R"))
d <- load_participants(); ef <- load_ef_analysis_set(d); E <- ef$E; L <- ef$L
o <- fread(need_file(file.path(DIR_REV, "differential_results_revision.csv")))
f <- o[fdr_significant == TRUE][order(wilcox_p)]; f10 <- f$Peptide_ID; stopifnot(length(f10) == 10)
ix <- match(f10, ef$pid); B10 <- E[ix, , drop = FALSE] > 1; L10 <- L[ix, , drop = FALSE]
age <- d$Age; co <- d$Disease == 1; hc <- !co
posn <- function(sel) sprintf("%d/%d", rowSums(B10[, sel, drop = FALSE]), sum(sel))
wpv <- function(a, b) sapply(seq_along(f10), function(i) suppressWarnings(wilcox.test(L10[i, a], L10[i, b], exact = FALSE)$p.value))
fpv <- function(a, b) sapply(seq_along(f10), function(i) fisher.test(matrix(c(sum(B10[i, a]), sum(!B10[i, a]), sum(B10[i, b]), sum(!B10[i, b])), 2))$p.value)

## ---- S8: age ------------------------------------------------------------------
strata <- list("HC 18–29 y" = hc & age <= 29, "HC 30–39 y" = hc & age >= 30 & age <= 39, "HC 40–48 y" = hc & age >= 40,
               "COPD 51–62 y" = co & age <= 62, "COPD 63–72 y" = co & age >= 63 & age <= 72, "COPD 73–86 y" = co & age >= 73)
S8 <- data.frame(Peptide_ID = f10, Gene = f$GeneName, Direction_in_COPD = f$direction)
for (nm in names(strata)) S8[[sprintf("%s (n = %d), positive n/N", nm, sum(strata[[nm]]))]] <- posn(strata[[nm]])
S8[["HC 40–48 y vs COPD 51–62 y, Fisher p"]] <- signif(fpv(strata[[4]], strata[[3]]), 2)
rho <- function(sel) t(sapply(seq_along(f10), function(i) { ct <- suppressWarnings(cor.test(L10[i, sel], age[sel], method = "spearman")); c(ct$estimate, ct$p.value) }))
rh <- rho(hc); rc <- rho(co)
S8[["Spearman rho with age within HC"]] <- round(rh[, 1], 2); S8[["p (within HC)"]] <- signif(rh[, 2], 2)
S8[["Spearman rho with age within COPD"]] <- round(rc[, 1], 2); S8[["p (within COPD)"]] <- signif(rc[, 2], 2)
same_adjacent <- sum(sapply(seq_along(f10), function(i) (mean(B10[i, strata[[4]]]) > mean(B10[i, strata[[3]]])) == (f$direction[i] == "Up")))
write_table(S8, "S8_age")
cat("adjacent strata: same direction as in the whole cohort for", same_adjacent, "of 10 peptides; Fisher p range", paste(range(S8[[10]]), collapse = "-"),
    "; smallest within-group p for age: HC", signif(min(rh[, 2]), 2), ", COPD", signif(min(rc[, 2], na.rm = TRUE), 2), "\n")

## ---- S9a: clinical / technical subsets ---------------------------------------
sets <- list("All COPD vs all HC" = list(co, hc), "Stable COPD vs all HC" = list(co & d$AECOPD %in% 0, hc), "Exacerbation COPD vs all HC" = list(co & d$AECOPD %in% 1, hc),
  "Smokers only: COPD vs HC" = list(co & d$Smoking == 1, hc & d$Smoking == 1), "Plate 1: COPD vs HC" = list(co & d$Plate == 1, hc & d$Plate == 1),
  "Plate 2: COPD vs HC" = list(co & d$Plate == 2, hc & d$Plate == 2), "Excluding two patients with FEV1/FVC >= 0.70" = list(co & !(d$FEV1_FVC >= 0.70), hc))
S9 <- data.frame(Peptide_ID = f10, Gene = f$GeneName, Direction_in_COPD = f$direction)
for (nm in names(sets)) {
  a <- sets[[nm]][[1]]; b <- sets[[nm]][[2]]; pv <- wpv(a, b)
  S9[[sprintf("%s (n = %d vs %d): positive COPD", nm, sum(a), sum(b))]] <- posn(a)
  S9[[sprintf("%s: positive HC", nm)]] <- posn(b); S9[[sprintf("%s: Wilcoxon p", nm)]] <- signif(pv, 2)
  cat(sprintf("%-48s same direction %d/10, p < 0.05 in %d/10\n", nm, sum((rowMeans(B10[, a]) > rowMeans(B10[, b])) == (f$direction == "Up")), sum(pv < 0.05)))
}
write_table(S9, "S9a_sensitivity")
