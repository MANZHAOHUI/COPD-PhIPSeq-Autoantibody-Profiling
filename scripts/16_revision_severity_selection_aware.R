# =============================================================================
# 16_revision_severity_selection_aware.R
# Severity-associated patterns of the consensus features
# (Reviewer 1 comments 6-7, Reviewer 2 comment 4 and minor comment 6).
#   S10a coefficients, vertex location and adjusted p-values of the quadratic model (from the original outputs)
#   S10b the seven consensus peptides: HC versus COPD and within-COPD tests reported separately
#   S10c selection-aware permutation: the Kruskal-Wallis screen over all peptides that vary within
#        COPD is repeated in each of 5,000 permutations of the severity labels
#   S10g the four clinical indices with and without two patients with implausible haematology records
# Inputs: results/jonckheere_trend.csv, quadratic_patterns.csv, permutation_test.csv (original pipeline),
#         results_revision/differential_results_revision.csv, data/derived/clinical32.csv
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
# The original script fitted y = b0 + b1*(s - m) + b2*(s - m)^2 with s = 0 (HC), 1 (Mild), 2 (Moderate), 3 (Severe) and
# m = mean(s) over the 100 participants. For the four clinical indices its input table held the 50 patients only
# (missing values replaced by the patient median), so those models and trend tests cover the three severity groups.
# Both statements are verified here by refitting.
g4 <- factor(d$Severity, c("HC", "Mild", "Moderate", "Severe")); s4 <- as.integer(g4) - 1; m_s <- mean(s4)
C32 <- load_clinical32(d)
quad <- function(y, s) { ok <- !is.na(y); sc <- s[ok] - m_s; cf <- summary(lm(y[ok] ~ sc + I(sc^2)))$coefficients; c(b1 = cf[2, 1], b2 = cf[3, 1], p2 = cf[3, 4]) }
jt2 <- function(y, g) min(2 * min(suppressWarnings(jonckheere.test(y, g, alternative = "increasing")$p.value), suppressWarnings(jonckheere.test(y, g, alternative = "decreasing")$p.value)), 1)
imp <- function(y) { y[is.na(y)] <- median(y, na.rm = TRUE); y }
i7q <- match(CONSENSUS7, pid); stopifnot(!anyNA(i7q))
for (k in 1:7) stopifnot(max(abs(quad(L[i7q[k], ], s4) - unlist(fc[k, .(b1, b2, p2)]))) < 1e-8)
CLIN4 <- c("HCT", "TBil", "TG", "TC"); stopifnot(identical(fc$Feature[8:11], CLIN4))
for (v in CLIN4) { y <- imp(C32[co, v]); stopifnot(max(abs(quad(y, s4[co]) - unlist(fc[Feature == v, .(b1, b2, p2)]))) < 1e-8, abs(jt2(y, as.integer(sev)) - fc[Feature == v, JT_p]) < 1e-8) }
cat(sprintf("mean severity score m = %.2f; quadratic coefficients of the original output reproduced: peptides on all 100 participants, clinical indices on the 50 patients\n", m_s))
pfmt <- function(p, mult = 1) ifelse(p == 0, paste("<", signif(mult * 0.001, 2)), as.character(p))    # 1,000 permutations in the original script
S10a <- fc[, .(Feature, Type, Participants_in_model = ifelse(Type == "Peptide", "HC, Mild, Moderate, Severe (n = 100)", "Mild, Moderate, Severe (n = 50)"),
  Linear_coefficient_b1 = signif(b1, 3), p_b1 = signif(p1, 2), Quadratic_coefficient_b2 = signif(b2, 3), p_b2 = signif(p2, 2),
  BH_adjusted_p_b2 = signif(p.adjust(p2, "BH"), 2), Bonferroni_p_b2 = signif(pmin(1, p2 * .N), 2), Vertex_location_on_severity_scale = round(m_s - b1 / (2 * b2), 2),
  R2 = round(R2, 3), JT_p = signif(JT_p, 2), JT_p_Bonferroni = signif(JT_p_bonf, 2), Permutation_p_JT = pfmt(perm_p_jt), Permutation_p_quadratic = pfmt(perm_p_quad),
  Permutation_p_quadratic_Bonferroni = pfmt(perm_p_quad_bonf, .N), Confidence_category = Confidence)]
write_table(S10a, "S10a_quadratic")
print(S10a[, .(Feature, Participants_in_model, Vertex_location_on_severity_scale, Permutation_p_quadratic, Permutation_p_quadratic_Bonferroni)])

## ---- S10g: clinical indices with and without two patients with implausible haematology records ----
# Participant 61: haematocrit 10.5% with MCHC 1400 g/L; participant 62: haemoglobin 230 g/L and total bilirubin 79.7 umol/L (both in the Moderate group).
EXCL <- c("61", "62"); stopifnot(all(EXCL %in% d$SampleID[co]), all(d$Severity[d$SampleID %in% EXCL] == "Moderate"))
row10g <- function(v, keep, label) { y <- imp(C32[co & keep, v]); g <- sev[keep[co]]; q <- quad(y, as.integer(g))
  data.frame(Clinical_index = v, Patients = label, n = length(y), Mean_Mild = round(mean(y[g == "Mild"]), 2), Mean_Moderate = round(mean(y[g == "Moderate"]), 2), Mean_Severe = round(mean(y[g == "Severe"]), 2),
             Quadratic_coefficient_b2 = signif(q[["b2"]], 3), p_b2 = signif(q[["p2"]], 2), JT_p = signif(jt2(y, as.integer(g)), 2), Kruskal_Wallis_p = signif(kruskal.test(y ~ g)$p.value, 2)) }
S10g <- do.call(rbind, lapply(CLIN4, function(v) rbind(row10g(v, rep(TRUE, 100), "All patients"), row10g(v, !d$SampleID %in% EXCL, "Excluding participants 61 and 62"))))
stopifnot(all(abs(S10g$Quadratic_coefficient_b2[S10g$Patients == "All patients"] - signif(fc[Feature %in% CLIN4, b2], 3)) < 1e-12))
write_table(S10g, "S10g_clinical_sensitivity"); print(S10g, row.names = FALSE)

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
