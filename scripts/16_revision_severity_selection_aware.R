# =============================================================================
# 16_revision_severity_selection_aware.R
# Severity-associated patterns of the consensus features
# (Reviewer 1 comments 6-7, Reviewer 2 comment 4 and minor comment 6).
#   S10a coefficients, vertex location and adjusted p-values of the quadratic model (from the original outputs)
#   S10b the seven consensus peptides: HC versus COPD and within-COPD tests reported separately
#   S10c selection-aware permutation: the Kruskal-Wallis screen over all peptides that vary within
#        COPD is repeated in each of 5,000 permutations of the severity labels
# Inputs: results/jonckheere_trend.csv, quadratic_patterns.csv, permutation_test.csv (original pipeline),
#         results_revision/differential_results_revision.csv
# =============================================================================
suppressMessages({library(data.table); library(clinfun)})
source(file.path("scripts", "00_revision_common.R"))
d <- load_participants(); ef <- load_ef_analysis_set(d); E <- ef$E; L <- ef$L; pid <- ef$pid
co <- d$Disease == 1; hc <- !co
sev <- factor(d$Severity[co], levels = c("Mild", "Moderate", "Severe"))

## ---- S10a ---------------------------------------------------------------------
jt <- fread(need_file(file.path(DIR_ORIG, "jonckheere_trend.csv"))); qd <- fread(need_file(file.path(DIR_ORIG, "quadratic_patterns.csv")))
pt <- fread(need_file(file.path(DIR_ORIG, "permutation_test.csv")))
stopifnot(identical(jt$Feature, qd$Feature), identical(jt$Feature, pt$Feature), nrow(jt) == 11)
fc <- cbind(jt, qd[, .(b1, p1, b2, p2, R2)], pt[, .(perm_p_jt, perm_p_quad, perm_p_jt_bonf, perm_p_quad_bonf)])
inv <- fc$p2 < 0.05 & fc$b2 < 0                                         # categories as defined in Methods 2.8
fc[, Confidence := fifelse(inv & perm_p_quad_bonf < 0.05, "High_InvertedU", fifelse(inv & perm_p_quad < 0.10, "Medium_InvertedU",
                   fifelse(JT_p_bonf < 0.05 & perm_p_jt_bonf < 0.05, "High_Monotone", fifelse(JT_p < 0.05 & perm_p_jt < 0.10, "Medium_Monotone", "Low"))))]
S10a <- fc[, .(Feature, Type, Linear_coefficient_b1 = signif(b1, 3), p_b1 = signif(p1, 2), Quadratic_coefficient_b2 = signif(b2, 3), p_b2 = signif(p2, 2),
  BH_adjusted_p_b2 = signif(p.adjust(p2, "BH"), 2), Bonferroni_p_b2 = signif(pmin(1, p2 * .N), 2), Vertex_location_on_severity_scale = round(-b1 / (2 * b2), 2),
  R2 = round(R2, 3), JT_p = signif(JT_p, 2), JT_p_Bonferroni = signif(JT_p_bonf, 2), Permutation_p_JT = perm_p_jt, Permutation_p_quadratic = perm_p_quad,
  Permutation_p_quadratic_Bonferroni = perm_p_quad_bonf, Confidence_category = Confidence)]
write_table(S10a, "S10a_quadratic")

## ---- S10c: selection-aware permutation (fast Kruskal-Wallis on pre-ranked data) --
Lc <- L[, co]; ok <- apply(Lc, 1, sd) > 0; Lc <- Lc[ok, ]; N <- ncol(Lc)
Rk <- t(apply(Lc, 1, rank)); tie <- apply(Lc, 1, function(x) { t <- table(x); 1 - sum(t^3 - t) / (N^3 - N) })
kwp <- function(lab) {
  G <- model.matrix(~ 0 + factor(lab)); ng <- colSums(G); S <- Rk %*% G
  H <- (12 / (N * (N + 1)) * rowSums(sweep(S^2, 2, ng, "/")) - 3 * (N + 1)) / tie
  pchisq(H, ncol(G) - 1, lower.tail = FALSE)
}
p_obs <- kwp(sev)
chk <- sapply(1:5, function(i) kruskal.test(Lc[i, ] ~ sev)$p.value); stopifnot(max(abs(chk - p_obs[1:5])) < 1e-10)
set.seed(42); nperm <- 5000
nul <- t(replicate(nperm, { p <- kwp(sample(sev)); c(sort(p)[1:10], sum(p < 0.05), sum(p < 0.01), sum(p < 0.001)) }))
nobs <- c(sum(p_obs < 0.05), sum(p_obs < 0.01), sum(p_obs < 0.001))
S10c <- data.frame(Statistic = c("Peptides with Kruskal–Wallis p < 0.05", "Peptides with Kruskal–Wallis p < 0.01", "Peptides with Kruskal–Wallis p < 0.001"),
  Observed = as.integer(nobs), Permutation_null_median = apply(nul[, 11:13], 2, median),
  Null_2.5_percentile = apply(nul[, 11:13], 2, quantile, .025), Null_97.5_percentile = apply(nul[, 11:13], 2, quantile, .975),
  Empirical_p = sapply(1:3, function(j) mean(nul[, 10 + j] >= nobs[j])))
write_table(S10c, "S10c_selection_aware")
cat("peptides tested within COPD:", length(p_obs), "\n"); print(S10c, row.names = FALSE)

## ---- S10b ---------------------------------------------------------------------
o <- fread(need_file(file.path(DIR_REV, "differential_results_revision.csv")))
i7 <- match(CONSENSUS7, pid); stopifnot(!anyNA(i7)); r7 <- match(CONSENSUS7, pid[ok])
S10b <- data.frame(Peptide_ID = CONSENSUS7, Gene = CONSENSUS7_GENES)
S10b[["HC (n = 50), positive n"]] <- rowSums(E[i7, hc] > 1)
for (lv in levels(sev)) S10b[[sprintf("%s (n = %d), positive n", lv, sum(sev == lv))]] <- rowSums(E[i7, co][, sev == lv, drop = FALSE] > 1)
S10b[["HC vs all COPD, Wilcoxon p"]] <- signif(sapply(i7, function(i) suppressWarnings(wilcox.test(L[i, co], L[i, hc], exact = FALSE)$p.value)), 2)
S10b[["HC vs all COPD, BH-adjusted p over 5,592 peptides"]] <- signif(o$wilcox_fdr[match(CONSENSUS7, o$Peptide_ID)], 2)
S10b[["Within COPD (Mild/Moderate/Severe), Kruskal–Wallis p"]] <- signif(sapply(i7, function(i) kruskal.test(L[i, co] ~ sev)$p.value), 2)
set.seed(42)
S10b[["Within COPD, Jonckheere–Terpstra p (two-sided)"]] <- signif(sapply(i7, function(i) jonckheere.test(L[i, co], as.integer(sev), nperm = 20000)$p.value), 2)
S10b[["Rank of Kruskal–Wallis p among 5,327 peptides tested within COPD"]] <- as.integer(rank(p_obs)[r7])
S10b[["No positive sample among the 27 Severe patients (log2(EF) = 0 in all)"]] <- ifelse(rowSums(E[i7, co][, sev == "Severe", drop = FALSE] > 1) == 0, "yes", "no")
write_table(S10b, "S10b_consensus_peptides"); print(S10b, row.names = FALSE)
cat("mean log2(EF) by group (HC, Mild, Moderate, Severe):\n")
g4 <- factor(d$Severity, c("HC", "Mild", "Moderate", "Severe")); print(round(t(sapply(i7, function(i) tapply(L[i, ], g4, mean))), 2))
