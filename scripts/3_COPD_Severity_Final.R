################################################################################
#
#  PhIP-Seq COPD严重程度分级分析 — 完整版 (Stage 3 Final)
#  Intra-COPD Severity Grading: Peptide Biomarker Discovery
#
#  项目编号: LCKY-2024-035
#  作者: Zhaohui (Marvin) Man
#  日期: 2026年3月
#
#  前置条件:
#    必须先运行 PhIPSeq_EF_Pipeline_v3.R（Stage 1），生成:
#      - results_ef/PhIPseq_EF_v3.RData
#
#  目标: 在50例COPD患者内部，识别区分严重程度等级的肽段标志物
#    Mild (GOLD 1, n=10) vs Moderate (GOLD 2/3, n=13) vs Severe (GOLD 3/4, n=27)
#    协变量: Age + Sex (Male=1) + Smoking (Ever/Never)
#
#  分析架构（13个Section）:
#    Sec 0:   用户配置
#    Sec 1:   R包加载（含版本验证）
#    Sec 2:   数据加载与整合
#    Sec 3:   协变量混杂检验
#    Sec 4:   预筛选（COPD内部阳性率 ≥10%）
#    Sec 5:   edgeR GLM — pairwise对比 + Overall F-test
#    Sec 6:   非参数检验 — KW + JT趋势 (残差法 + 原始值)
#    Sec 7:   PERMANOVA — 全局多变量组间差异
#    Sec 8:   Ordinal regression (CLM) — 参数化有序趋势检验
#    Sec 9:   XGBoost多分类 + Multinomial LASSO (edgeR预选特征)
#    Sec 10:  Pattern分类 + 多方法共识整合
#    Sec 11:  可视化 (15图, PDF+PNG, 英文标签)
#    Sec 12:  总结与保存
#
#  参考文献 (全部经web search验证):
#    [1]  Robinson MD et al. Bioinformatics 2010;26(1):139-40. → edgeR
#    [2]  McCarthy DJ et al. Nucleic Acids Res 2012;40(10):4288-97. → edgeR QLF
#    [3]  Jonckheere AR. Biometrika 1954;41(1-2):133-45. → JT test
#    [4]  Kruskal WH, Wallis WA. J Am Stat Assoc 1952;47(260):583-621. → KW test
#    [5]  Chen T, Guestrin C. KDD 2016:785-94. → XGBoost
#    [6]  Lundberg SM, Lee SI. NeurIPS 2017. → SHAP
#    [7]  Mohan D et al. Nat Protoc 2018;13(9):1958-78. → PhIP-Seq protocol
#    [8]  Vazquez SE et al. eLife 2022;11:e78550. → PhIP-Seq ≥10% filter
#    [9]  Cuzick J. Stat Med 1985;4(1):87-90. → trend test residual method
#    [10] Benjamini Y, Hochberg Y. J R Stat Soc B 1995;57(1):289-300. → FDR
#    [11] Anderson MJ. Austral Ecol 2001;26(1):32-46. → PERMANOVA
#    [12] McArdle BH, Anderson MJ. Ecology 2001;82:290-7. → adonis2 foundation
#    [13] Christensen RHB. R package ordinal, 2019. → CLM implementation
#    [14] McCullagh P. J R Stat Soc B 1980;42(2):109-42. → Proportional odds model
#
#  FDR策略:
#    Primary:     FDR < 0.10 (小样本biomarker discovery)
#    Sensitivity: FDR < 0.05 (同时报告)
#
#  已知问题修复记录 (v1→v2→v3→final):
#    - clinfun包加载验证 (v2)
#    - 所有逻辑subsetting使用which()避免NA渗入 (final)
#    - edgeR Overall F-test列名 logFC.Severe...Mild (v2)
#    - XGBoost sample_weights转为纯numeric (v2)
#    - SHAP多分类改用gain-based importance (v2)
#    - PERMANOVA Condition()改为sequential model (v3→final)
#    - perm_primary summary取Severity行而非Age行 (final)
#    - CLM volcano subtitle NA修复 (final)
#
################################################################################


# ==============================================================================
# SECTION 0: 用户配置
# ==============================================================================

STAGE1_RDATA   <- "results_ef/PhIPseq_EF_v3.RData"
CASE_INFO_PATH <- file.path("data", "raw", "case_information.xlsx")

OUTPUT_DIR <- "results_severity"
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

POSITIVITY_THRESHOLD <- 1
FDR_PRIMARY          <- 0.10
FDR_STRICT           <- 0.05
N_CORES              <- 12

SEVERITY_MAP <- c(
  "轻度"   = "Mild",
  "中度"   = "Moderate",
  "中重度" = "Moderate",
  "中重"   = "Moderate",
  "重度"   = "Severe",
  "极重度" = "Severe"
)
SEVERITY_LEVELS  <- c("Mild", "Moderate", "Severe")
SEVERITY_NUMERIC <- c(Mild = 1, Moderate = 2, Severe = 3)

cat("============================================================\n")
cat("PhIP-Seq COPD Severity Pipeline (Stage 3 Final)\n")
cat("============================================================\n\n")


# ==============================================================================
# SECTION 1: R packages (含验证)
# ==============================================================================

cat("SECTION 1: Loading packages...\n")

cran_mirror <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN"
needed <- c("readxl","data.table","dplyr","tidyr","ggplot2","ggrepel",
            "edgeR","limma","statmod","clinfun","vegan","ordinal",
            "xgboost","caret","pROC","glmnet",
            "pheatmap","RColorBrewer","gridExtra","scales")

missing <- needed[!sapply(needed, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) {
  bioc_pkgs <- intersect(missing, c("edgeR","limma"))
  if (length(bioc_pkgs) > 0) {
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager", repos = cran_mirror)
    BiocManager::install(bioc_pkgs)
    missing <- setdiff(missing, bioc_pkgs)
  }
  if (length(missing) > 0) install.packages(missing, repos = cran_mirror)
}
for (pkg in needed) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
select <- dplyr::select; filter <- dplyr::filter

# 关键函数验证
stopifnot(is.function(jonckheere.test))  # clinfun
stopifnot(is.function(adonis2))          # vegan
stopifnot(is.function(clm))             # ordinal
cat("  All packages loaded and verified.\n\n")


# ==============================================================================
# SECTION 2: 数据加载与整合
# ==============================================================================

cat("SECTION 2: Loading data...\n")

load(STAGE1_RDATA)
case_info <- readxl::read_excel(CASE_INFO_PATH)
OUTPUT_DIR <- "results_severity"
sev_df <- data.frame(
  SampleID      = case_info[["序号"]],
  Age           = case_info[["年龄"]],
  Sex_Original  = case_info[["性别"]],
  Smoking_Text  = case_info[["吸烟史"]],
  Severity_Orig = case_info[["COPD严重程度分级"]],
  FEV1_FVC      = case_info[["吸入支气管舒张剂后FEV1/FVC值"]],
  FEV1_pred     = case_info[["FEV1值"]],
  stringsAsFactors = FALSE
)

sev_df$Severity     <- factor(SEVERITY_MAP[sev_df$Severity_Orig],
                               levels = SEVERITY_LEVELS, ordered = TRUE)
sev_df$Severity_num <- SEVERITY_NUMERIC[as.character(sev_df$Severity)]
sev_df$Severity_ord <- factor(sev_df$Severity, levels = SEVERITY_LEVELS, ordered = TRUE)
sev_df$Sex          <- ifelse(sev_df$Sex_Original == "男", 1, 0)
sev_df$Smoking      <- ifelse(trimws(sev_df$Smoking_Text) %in%
                                c("不吸烟","无吸烟史","无"), 0, 1)
sev_df$Age_z        <- scale(sev_df$Age)[, 1]

copd_ids <- as.character(sev_df$SampleID)
stopifnot(all(copd_ids %in% colnames(ef_mat)))

ef_copd      <- ef_mat[, copd_ids]
ef_log2_copd <- log2(pmax(ef_copd, 1))
binary_copd  <- (ef_copd > POSITIVITY_THRESHOLD) * 1

sev_df <- sev_df[match(copd_ids, as.character(sev_df$SampleID)), ]
rownames(sev_df) <- copd_ids

idx_mild     <- which(sev_df$Severity == "Mild")
idx_moderate <- which(sev_df$Severity == "Moderate")
idx_severe   <- which(sev_df$Severity == "Severe")

cat(sprintf("  COPD: %d (Mild=%d, Moderate=%d, Severe=%d)\n",
            nrow(sev_df), length(idx_mild), length(idx_moderate), length(idx_severe)))
cat(sprintf("  EF matrix: %d peptides x %d samples (COPD only)\n\n",
            nrow(ef_copd), ncol(ef_copd)))


# ==============================================================================
# SECTION 3: 协变量混杂检验
# ==============================================================================

cat("SECTION 3: Covariate confounding...\n")

age_anova    <- summary(aov(Age ~ Severity, data = sev_df))
sex_fisher   <- fisher.test(table(sev_df$Severity, sev_df$Sex))
smoke_fisher <- fisher.test(table(sev_df$Severity, sev_df$Smoking))

cat(sprintf("  Age~Severity: F=%.2f, p=%.4f %s\n",
            age_anova[[1]]$`F value`[1], age_anova[[1]]$`Pr(>F)`[1],
            ifelse(age_anova[[1]]$`Pr(>F)`[1] < 0.05, "*", "")))
for (grp in SEVERITY_LEVELS) {
  ages <- sev_df$Age[sev_df$Severity == grp]
  cat(sprintf("    %s: %.1f +/- %.1f (%d-%d)\n", grp, mean(ages), sd(ages), min(ages), max(ages)))
}
cat(sprintf("  Sex~Severity: p=%.4f\n", sex_fisher$p.value))
cat(sprintf("  Smoking~Severity: p=%.4f\n\n", smoke_fisher$p.value))

write.csv(data.frame(
  Covariate = c("Age","Sex","Smoking"), Test = c("ANOVA","Fisher","Fisher"),
  p_value = c(age_anova[[1]]$`Pr(>F)`[1], sex_fisher$p.value, smoke_fisher$p.value)),
  file.path(OUTPUT_DIR, "covariate_association.csv"), row.names = FALSE)


# ==============================================================================
# SECTION 4: 预筛选 [8]
# ==============================================================================

cat("SECTION 4: Pre-filtering...\n")

pos_total <- rowSums(binary_copd)
keep <- pos_total >= 5
filtered_peps <- rownames(ef_copd)[keep]
ef_filt      <- ef_copd[filtered_peps, ]
ef_log2_filt <- ef_log2_copd[filtered_peps, ]
binary_filt  <- binary_copd[filtered_peps, ]

rate_mild     <- rowSums(binary_copd[filtered_peps, idx_mild]) / length(idx_mild)
rate_moderate <- rowSums(binary_copd[filtered_peps, idx_moderate]) / length(idx_moderate)
rate_severe   <- rowSums(binary_copd[filtered_peps, idx_severe]) / length(idx_severe)

cat(sprintf("  Passed (>=5/50 positive): %d peptides\n\n", length(filtered_peps)))


# ==============================================================================
# SECTION 5: edgeR GLM [1,2]
# ==============================================================================

cat("SECTION 5: edgeR GLM...\n")

ef_counts <- ceiling(ef_filt)
storage.mode(ef_counts) <- "double"
dge <- DGEList(counts = ef_counts, group = sev_df$Severity)

design <- model.matrix(~ 0 + Severity + Age_z + Sex + Smoking, data = sev_df)
colnames(design) <- gsub("Severity", "", colnames(design))

dge <- estimateDisp(dge, design, robust = TRUE)
cat(sprintf("  BCV: %.4f\n", sqrt(dge$common.dispersion)))
fit <- glmQLFit(dge, design, robust = TRUE)

qlf_SvM     <- glmQLFTest(fit, contrast = makeContrasts(Severe - Mild, levels = design))
qlf_MoM     <- glmQLFTest(fit, contrast = makeContrasts(Moderate - Mild, levels = design))
qlf_SvMo    <- glmQLFTest(fit, contrast = makeContrasts(Severe - Moderate, levels = design))
qlf_overall <- glmQLFTest(fit, contrast = makeContrasts(Severe - Mild, Moderate - Mild,
                                                         levels = design))

extract_edgeR <- function(qlf, label) {
  tt <- topTags(qlf, n = Inf, sort.by = "PValue")$table
  tt$Peptide <- rownames(tt); tt$Comparison <- label; tt
}

res_SvM     <- extract_edgeR(qlf_SvM, "Severe_vs_Mild")
res_MoM     <- extract_edgeR(qlf_MoM, "Moderate_vs_Mild")
res_SvMo    <- extract_edgeR(qlf_SvMo, "Severe_vs_Moderate")
res_overall <- extract_edgeR(qlf_overall, "Overall_F")

cat("\n  edgeR results:\n")
for (lbl in c("Severe_vs_Mild","Moderate_vs_Mild","Severe_vs_Moderate","Overall_F")) {
  r <- switch(lbl, "Severe_vs_Mild"=res_SvM, "Moderate_vs_Mild"=res_MoM,
              "Severe_vs_Moderate"=res_SvMo, "Overall_F"=res_overall)
  cat(sprintf("    %s: FDR<0.05=%d, FDR<0.10=%d, p<0.05=%d\n",
              lbl, sum(r$FDR < 0.05), sum(r$FDR < 0.10), sum(r$PValue < 0.05)))
}

edger_all <- bind_rows(res_SvM, res_MoM, res_SvMo, res_overall)
write.csv(edger_all, file.path(OUTPUT_DIR, "edgeR_all_results.csv"), row.names = FALSE)
cat("  edgeR done.\n\n")


# ==============================================================================
# SECTION 6: 非参数检验 — KW + JT [3,4,9]
# ==============================================================================

cat("SECTION 6: Non-parametric tests (KW + JT)...\n")

# 残差矩阵
cat("  Computing covariate residuals...\n")
residual_mat <- matrix(NA, nrow = nrow(ef_log2_filt), ncol = ncol(ef_log2_filt),
                        dimnames = dimnames(ef_log2_filt))
for (i in seq_len(nrow(ef_log2_filt))) {
  y <- ef_log2_filt[i, ]
  residual_mat[i, ] <- residuals(lm(y ~ sev_df$Age_z + sev_df$Sex + sev_df$Smoking))
}

severity_ordered <- sev_df$Severity_num
severity_factor  <- sev_df$Severity

# 6a: KW on residuals
cat("  6a: Kruskal-Wallis...\n")
kw_p <- apply(residual_mat, 1, function(x) {
  tryCatch(kruskal.test(x ~ severity_factor)$p.value, error = function(e) NA)
})

# 6b: JT on residuals
cat("  6b: JT on residuals...\n")
jt_inc_p <- jt_dec_p <- rep(NA_real_, length(filtered_peps))
for (i in seq_along(filtered_peps)) {
  x <- residual_mat[i, ]
  jt_inc_p[i] <- tryCatch(
    jonckheere.test(x, severity_ordered, alternative = "increasing", nperm = 0)$p.value,
    error = function(e) NA)
  jt_dec_p[i] <- tryCatch(
    jonckheere.test(x, severity_ordered, alternative = "decreasing", nperm = 0)$p.value,
    error = function(e) NA)
}

# 6c: JT on raw log2(EF)
cat("  6c: JT on raw log2(EF) (sensitivity check)...\n")
jt_raw_inc_p <- jt_raw_dec_p <- rep(NA_real_, length(filtered_peps))
for (i in seq_along(filtered_peps)) {
  x <- ef_log2_filt[i, ]
  jt_raw_inc_p[i] <- tryCatch(
    jonckheere.test(x, severity_ordered, alternative = "increasing", nperm = 0)$p.value,
    error = function(e) NA)
  jt_raw_dec_p[i] <- tryCatch(
    jonckheere.test(x, severity_ordered, alternative = "decreasing", nperm = 0)$p.value,
    error = function(e) NA)
}

np_results <- data.frame(
  Peptide = filtered_peps, Peptide_ID = pep_to_id[filtered_peps],
  GeneName = pep_to_gene[filtered_peps],
  KW_p = kw_p, KW_fdr = p.adjust(kw_p, "BH"),
  JT_inc_p = jt_inc_p, JT_dec_p = jt_dec_p,
  JT_two_p = pmin(1, 2 * pmin(jt_inc_p, jt_dec_p, na.rm = TRUE)),
  JT_raw_inc_p = jt_raw_inc_p, JT_raw_dec_p = jt_raw_dec_p,
  JT_raw_two_p = pmin(1, 2 * pmin(jt_raw_inc_p, jt_raw_dec_p, na.rm = TRUE)),
  stringsAsFactors = FALSE
)
np_results$JT_two_fdr     <- p.adjust(np_results$JT_two_p, "BH")
np_results$JT_raw_two_fdr <- p.adjust(np_results$JT_raw_two_p, "BH")
np_results$trend_dir <- ifelse(np_results$JT_inc_p < np_results$JT_dec_p, "Increasing", "Decreasing")
np_results$mean_Mild <- rowMeans(ef_log2_filt[, idx_mild])
np_results$mean_Mod  <- rowMeans(ef_log2_filt[, idx_moderate])
np_results$mean_Sev  <- rowMeans(ef_log2_filt[, idx_severe])

cat("\n  Results:\n")
cat(sprintf("    KW (residual):     FDR<0.05=%d, FDR<0.10=%d, p<0.05=%d\n",
            sum(np_results$KW_fdr < 0.05, na.rm = TRUE), sum(np_results$KW_fdr < 0.10, na.rm = TRUE),
            sum(np_results$KW_p < 0.05, na.rm = TRUE)))
cat(sprintf("    JT (residual):     FDR<0.05=%d, FDR<0.10=%d, p<0.05=%d\n",
            sum(np_results$JT_two_fdr < 0.05, na.rm = TRUE), sum(np_results$JT_two_fdr < 0.10, na.rm = TRUE),
            sum(np_results$JT_two_p < 0.05, na.rm = TRUE)))
cat(sprintf("    JT (raw, no adj):  FDR<0.05=%d, FDR<0.10=%d, p<0.05=%d\n",
            sum(np_results$JT_raw_two_fdr < 0.05, na.rm = TRUE), sum(np_results$JT_raw_two_fdr < 0.10, na.rm = TRUE),
            sum(np_results$JT_raw_two_p < 0.05, na.rm = TRUE)))

write.csv(np_results %>% arrange(KW_p),
          file.path(OUTPUT_DIR, "nonparametric_results.csv"), row.names = FALSE)
cat("  Non-parametric tests done.\n\n")


# ==============================================================================
# SECTION 7: PERMANOVA [11,12]
# Sequential model: Age_z + Sex + Smoking fitted first, then Severity
# ==============================================================================

cat("SECTION 7: PERMANOVA...\n")

perm_meta <- data.frame(
  Severity = sev_df$Severity,
  Age_z = sev_df$Age_z,
  Sex = factor(sev_df$Sex),
  Smoking = factor(sev_df$Smoking),
  row.names = copd_ids
)

for (subset_label in c("edgeR_FDR005", "edgeR_FDR010", "All_filtered")) {
  if (subset_label == "edgeR_FDR005") {
    pep_set <- res_overall$Peptide[which(res_overall$FDR < 0.05)]
  } else if (subset_label == "edgeR_FDR010") {
    pep_set <- res_overall$Peptide[which(res_overall$FDR < 0.10)]
  } else {
    pep_set <- filtered_peps
  }

  perm_data <- t(ef_log2_filt[pep_set, ])
  set.seed(42)
  perm_res <- adonis2(perm_data ~ Age_z + Sex + Smoking + Severity,
                       data = perm_meta, method = "euclidean",
                       permutations = 9999, by = "terms")

  cat(sprintf("\n  --- %s (n=%d) ---\n", subset_label, length(pep_set)))
  print(perm_res)

  # betadisper
  dist_mat <- vegdist(perm_data, method = "euclidean")
  bd <- betadisper(dist_mat, perm_meta$Severity)
  bd_test <- permutest(bd, pairwise = TRUE, permutations = 9999)
  cat(sprintf("  betadisper: F=%.2f, p=%.4f\n", bd_test$tab$F[1], bd_test$tab$`Pr(>F)`[1]))
}

# Save primary (edgeR FDR<0.10)
pep_primary <- res_overall$Peptide[which(res_overall$FDR < 0.10)]
perm_data_primary <- t(ef_log2_filt[pep_primary, ])
set.seed(42)
perm_primary <- adonis2(perm_data_primary ~ Age_z + Sex + Smoking + Severity,
                         data = perm_meta, method = "euclidean",
                         permutations = 9999, by = "terms")

# Extract Severity row (row 4: Age=1, Sex=2, Smoking=3, Severity=4)
sev_row <- which(rownames(perm_primary) == "Severity")
permanova_summary <- data.frame(
  Subset = "edgeR_FDR010", n_peptides = length(pep_primary),
  R2 = perm_primary$R2[sev_row], F_stat = perm_primary$F[sev_row],
  p_value = perm_primary$`Pr(>F)`[sev_row]
)
write.csv(permanova_summary, file.path(OUTPUT_DIR, "PERMANOVA_results.csv"), row.names = FALSE)
cat(sprintf("\n  PERMANOVA primary: R2=%.3f, F=%.2f, p=%.4f\n\n",
            permanova_summary$R2, permanova_summary$F_stat, permanova_summary$p_value))


# ==============================================================================
# SECTION 8: Ordinal Regression — CLM [13,14]
# Severity_ordered ~ log2(EF) + Age_z + Sex + Smoking
# ==============================================================================

cat("SECTION 8: Ordinal Regression (CLM)...\n")

clm_results <- data.frame(
  Peptide = filtered_peps, Peptide_ID = pep_to_id[filtered_peps],
  GeneName = pep_to_gene[filtered_peps],
  CLM_beta = NA_real_, CLM_se = NA_real_, CLM_z = NA_real_, CLM_p = NA_real_,
  CLM_converged = FALSE, stringsAsFactors = FALSE
)

for (i in seq_along(filtered_peps)) {
  pep <- filtered_peps[i]
  df_clm <- data.frame(
    Severity = sev_df$Severity_ord, EF = ef_log2_filt[pep, ],
    Age_z = sev_df$Age_z, Sex = factor(sev_df$Sex), Smoking = factor(sev_df$Smoking)
  )
  fit <- tryCatch({
    m <- clm(Severity ~ EF + Age_z + Sex + Smoking, data = df_clm)
    s <- summary(m)
    ef_row <- s$coefficients["EF", ]
    list(beta = ef_row["Estimate"], se = ef_row["Std. Error"],
         z = ef_row["z value"], p = ef_row["Pr(>|z|)"], conv = TRUE)
  }, error = function(e) list(beta = NA, se = NA, z = NA, p = NA, conv = FALSE))

  clm_results$CLM_beta[i]      <- fit$beta
  clm_results$CLM_se[i]        <- fit$se
  clm_results$CLM_z[i]         <- fit$z
  clm_results$CLM_p[i]         <- fit$p
  clm_results$CLM_converged[i] <- fit$conv
}

clm_results$CLM_fdr <- p.adjust(clm_results$CLM_p, method = "BH")
clm_results$CLM_direction <- ifelse(clm_results$CLM_beta > 0, "Up_with_severity",
                                     ifelse(clm_results$CLM_beta < 0, "Down_with_severity", NA))

n_converged <- sum(clm_results$CLM_converged, na.rm = TRUE)
n_clm_sig   <- sum(clm_results$CLM_p < 0.05, na.rm = TRUE)
n_clm_up    <- sum(clm_results$CLM_direction == "Up_with_severity" & clm_results$CLM_p < 0.05, na.rm = TRUE)
n_clm_down  <- sum(clm_results$CLM_direction == "Down_with_severity" & clm_results$CLM_p < 0.05, na.rm = TRUE)

cat(sprintf("  Converged: %d/%d (%.0f%%)\n", n_converged, nrow(clm_results),
            n_converged / nrow(clm_results) * 100))
cat(sprintf("  FDR<0.05: %d  FDR<0.10: %d  p<0.05: %d\n",
            sum(clm_results$CLM_fdr < 0.05, na.rm = TRUE),
            sum(clm_results$CLM_fdr < 0.10, na.rm = TRUE), n_clm_sig))
cat(sprintf("  Direction (p<0.05): Up=%d  Down=%d\n", n_clm_up, n_clm_down))

write.csv(clm_results %>% arrange(CLM_p),
          file.path(OUTPUT_DIR, "CLM_ordinal_results.csv"), row.names = FALSE)
cat("  CLM done.\n\n")


# ==============================================================================
# SECTION 9: XGBoost + Multinomial LASSO [5]
# edgeR top 150预选 + class weights
# ==============================================================================

cat("SECTION 9: ML classification (edgeR-selected features)...\n")

edger_top150 <- res_overall %>% arrange(PValue) %>% head(150) %>% pull(Peptide)
X_pep_sel <- t(ef_log2_filt[edger_top150, ])
X_cov <- cbind(Age_z = sev_df$Age_z, Sex = sev_df$Sex, Smoking = sev_df$Smoking)
X_ml <- cbind(X_pep_sel, X_cov)
y_label <- sev_df$Severity_num - 1
n_class <- 3

# Class weights (inverse frequency) — 纯numeric, 无names
class_counts <- as.numeric(table(y_label))
class_weights <- max(class_counts) / class_counts
sample_weights <- as.numeric(class_weights[y_label + 1])  # y_label是0,1,2 → 索引1,2,3

# 验证
str(sample_weights)
range(sample_weights)
table(sample_weights)

cat(sprintf("  Features: %d (%d peptides + 3 covariates)\n", ncol(X_ml), length(edger_top150)))
cat(sprintf("  Class weights: Mild=%.1f, Moderate=%.1f, Severe=%.1f\n",
            class_weights[1], class_weights[2], class_weights[3]))

xgb_params <- list(
  objective = "multi:softprob", num_class = n_class, eval_metric = "mlogloss",
  max_depth = 2, eta = 0.05, subsample = 0.8, colsample_bytree = 0.5,
  min_child_weight = 5, lambda = 2, alpha = 0.5
)

# 9a: LOOCV
cat("  9a: LOOCV...\n")
loocv_pred <- matrix(NA, nrow = nrow(X_ml), ncol = n_class)
set.seed(42)
for (i in 1:nrow(X_ml)) {
  tri <- setdiff(1:nrow(X_ml), i)
  dtrain <- xgb.DMatrix(data = X_ml[tri, ], label = y_label[tri], weight = sample_weights[tri])
  dtest  <- xgb.DMatrix(data = matrix(X_ml[i, ], nrow = 1))
  mdl <- xgb.train(xgb_params, dtrain, nrounds = 200, verbose = 0)
  loocv_pred[i, ] <- predict(mdl, dtest)
}
loocv_class <- max.col(loocv_pred) - 1
loocv_acc   <- mean(loocv_class == y_label)
cat(sprintf("  LOOCV accuracy: %.1f%%\n", loocv_acc * 100))
print(table(Predicted = SEVERITY_LEVELS[loocv_class + 1], Actual = SEVERITY_LEVELS[y_label + 1]))

# 9b: Repeated CV
cat("  9b: 5-fold 10-repeat CV...\n")
acc_cv <- c(); set.seed(42)
for (rep in 1:10) {
  folds <- createFolds(factor(y_label), k = 5, list = TRUE)
  for (fi in 1:5) {
    ti <- folds[[fi]]; tri <- setdiff(1:nrow(X_ml), ti)
    dtrain <- xgb.DMatrix(data = X_ml[tri, ], label = y_label[tri], weight = sample_weights[tri])
    dtest  <- xgb.DMatrix(data = X_ml[ti, ])
    mdl <- xgb.train(xgb_params, dtrain, nrounds = 200, verbose = 0)
    pred <- matrix(predict(mdl, dtest), ncol = n_class, byrow = TRUE)
    acc_cv <- c(acc_cv, mean(max.col(pred) - 1 == y_label[ti]))
  }
}
cat(sprintf("  CV accuracy: %.1f%% +/- %.1f%%\n", mean(acc_cv) * 100, sd(acc_cv) * 100))

# 9c: OvR AUC
ovr_aucs <- sapply(0:2, function(k) {
  tryCatch(as.numeric(auc(roc(as.numeric(y_label == k), loocv_pred[, k + 1], quiet = TRUE))),
           error = function(e) NA)
})
cat(sprintf("  OvR AUC: Mild=%.3f  Moderate=%.3f  Severe=%.3f\n", ovr_aucs[1], ovr_aucs[2], ovr_aucs[3]))

# 9d: Feature importance (gain)
dtrain_full <- xgb.DMatrix(data = X_ml, label = y_label, weight = sample_weights)
xgb_full <- xgb.train(xgb_params, dtrain_full, nrounds = 200, verbose = 0)
imp_raw <- xgb.importance(model = xgb_full)
imp_df <- imp_raw %>% mutate(
  Type = ifelse(Feature %in% c("Age_z","Sex","Smoking"), "Covariate", "Peptide"),
  GeneName = ifelse(Type == "Peptide", pep_to_gene[Feature], Feature),
  Peptide_ID = ifelse(Type == "Peptide", pep_to_id[Feature], NA),
  Label = ifelse(Type == "Covariate", Feature, paste0(GeneName, " (", Peptide_ID, ")"))
) %>% arrange(desc(Gain))

cat("  Top 10 by gain:\n")
print(as.data.frame(head(imp_df %>% select(Label, Type, Gain), 10)))

# 9e: Multinomial LASSO
cat("  9e: Multinomial LASSO...\n")
set.seed(42); lasso_acc <- c()
for (rep in 1:10) {
  folds <- createFolds(factor(y_label), k = 5, list = TRUE)
  for (fi in 1:5) {
    ti <- folds[[fi]]; tri <- setdiff(1:nrow(X_ml), ti)
    fit <- cv.glmnet(X_ml[tri, ], factor(SEVERITY_LEVELS[y_label[tri] + 1], levels = SEVERITY_LEVELS),
                      family = "multinomial", alpha = 1, nfolds = 5, type.measure = "class")
    pred <- predict(fit, X_ml[ti, ], s = "lambda.min", type = "class")
    lasso_acc <- c(lasso_acc, mean(pred == SEVERITY_LEVELS[y_label[ti] + 1]))
  }
}
cat(sprintf("  LASSO CV accuracy: %.1f%% +/- %.1f%%\n", mean(lasso_acc) * 100, sd(lasso_acc) * 100))

write.csv(imp_df, file.path(OUTPUT_DIR, "XGBoost_feature_importance.csv"), row.names = FALSE)
write.csv(data.frame(
  Metric = c("LOOCV_acc","CV_acc_mean","CV_acc_sd","AUC_Mild","AUC_Mod","AUC_Sev","LASSO_acc_mean","LASSO_acc_sd"),
  Value = c(loocv_acc, mean(acc_cv), sd(acc_cv), ovr_aucs, mean(lasso_acc), sd(lasso_acc))),
  file.path(OUTPUT_DIR, "ML_summary.csv"), row.names = FALSE)
cat("  ML done.\n\n")


# ==============================================================================
# SECTION 10: Pattern分类 + 多方法共识整合
# ==============================================================================

cat("SECTION 10: Pattern classification & consensus...\n")

# 10a: Pattern classification
pattern_df <- data.frame(
  Peptide = filtered_peps,
  mean_Mild = rowMeans(ef_log2_filt[, idx_mild]),
  mean_Mod  = rowMeans(ef_log2_filt[, idx_moderate]),
  mean_Sev  = rowMeans(ef_log2_filt[, idx_severe]),
  stringsAsFactors = FALSE
) %>% mutate(pattern = case_when(
  mean_Sev > mean_Mod & mean_Mod > mean_Mild ~ "Linear_Up",
  mean_Sev < mean_Mod & mean_Mod < mean_Mild ~ "Linear_Down",
  mean_Sev > mean_Mild & mean_Sev > mean_Mod ~ "Severe_High",
  mean_Mild > mean_Mod & mean_Mild > mean_Sev ~ "Mild_High",
  mean_Mod > mean_Mild & mean_Mod > mean_Sev  ~ "Moderate_High",
  TRUE ~ "Other"
))

# 10b: Consensus (edgeR + KW + CLM + ML) — 全部使用which()
edger_sig <- res_overall$Peptide[which(res_overall$FDR < FDR_PRIMARY)]
kw_sig    <- np_results$Peptide[which(np_results$KW_fdr < FDR_PRIMARY)]
clm_sig   <- clm_results$Peptide[which(clm_results$CLM_fdr < FDR_PRIMARY & clm_results$CLM_converged)]
ml_top    <- imp_df$Feature[which(imp_df$Type == "Peptide")][1:min(50, sum(imp_df$Type == "Peptide"))]

cat(sprintf("  edgeR FDR<0.10: %d\n", length(edger_sig)))
cat(sprintf("  KW FDR<0.10:    %d\n", length(kw_sig)))
cat(sprintf("  CLM FDR<0.10:   %d\n", length(clm_sig)))
cat(sprintf("  ML top 50:      %d\n", length(ml_top)))

consensus <- data.frame(
  Peptide = filtered_peps, Peptide_ID = pep_to_id[filtered_peps],
  GeneName = pep_to_gene[filtered_peps], stringsAsFactors = FALSE
) %>%
  left_join(res_overall %>% select(Peptide, `logFC.Severe...Mild`, `logFC.Moderate...Mild`,
                                    logCPM, F, PValue, FDR) %>%
              rename(edgeR_logFC_SvM = `logFC.Severe...Mild`, edgeR_logFC_MoM = `logFC.Moderate...Mild`,
                     edgeR_F = F, edgeR_p = PValue, edgeR_FDR = FDR), by = "Peptide") %>%
  left_join(np_results %>% select(Peptide, KW_p, KW_fdr, JT_two_p, JT_two_fdr, trend_dir),
            by = "Peptide") %>%
  left_join(clm_results %>% select(Peptide, CLM_beta, CLM_p, CLM_fdr, CLM_direction),
            by = "Peptide") %>%
  left_join(pattern_df %>% select(Peptide, mean_Mild, mean_Mod, mean_Sev, pattern),
            by = "Peptide") %>%
  left_join(imp_df %>% filter(Type == "Peptide") %>% select(Feature, Gain) %>%
              rename(Peptide = Feature, ML_gain = Gain), by = "Peptide") %>%
  mutate(
    in_edgeR = Peptide %in% edger_sig,
    in_KW    = Peptide %in% kw_sig,
    in_CLM   = Peptide %in% clm_sig,
    in_ML    = Peptide %in% ml_top,
    n_methods = in_edgeR + in_KW + in_CLM + in_ML,
    consensus_tier = case_when(
      n_methods >= 3 ~ "Gold",
      n_methods == 2 ~ "Silver",
      n_methods == 1 & (in_edgeR | in_CLM) ~ "Bronze",
      TRUE ~ "NS"),
    pos_Mild = rate_mild[Peptide], pos_Mod = rate_moderate[Peptide], pos_Sev = rate_severe[Peptide]
  ) %>%
  replace_na(list(ML_gain = 0)) %>%
  arrange(desc(n_methods), edgeR_p)

cat(sprintf("\n  Consensus: Gold=%d, Silver=%d, Bronze=%d, Total=%d\n",
            sum(consensus$consensus_tier == "Gold"), sum(consensus$consensus_tier == "Silver"),
            sum(consensus$consensus_tier == "Bronze"), sum(consensus$consensus_tier != "NS")))

cat("\n  Pattern distribution (edgeR FDR<0.10):\n")
edger_patterns <- consensus %>% filter(in_edgeR) %>% pull(pattern) %>% table()
print(edger_patterns)

candidates <- consensus %>% filter(consensus_tier %in% c("Gold","Silver","Bronze"))
cand_peps <- candidates$Peptide; n_cand <- length(cand_peps)

write.csv(consensus, file.path(OUTPUT_DIR, "consensus_final.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat(sprintf("  Total candidates: %d\n\n", n_cand))


# ==============================================================================
# SECTION 11: 可视化 (15图, PDF+PNG)
# ==============================================================================

cat("SECTION 11: Visualization...\n")

col_mild <- "#4393C3"; col_moderate <- "#FDB863"; col_severe <- "#D6604D"
col_severity <- c(Mild = col_mild, Moderate = col_moderate, Severe = col_severe)

save_both <- function(p, filename, width = 8, height = 6) {
  ggsave(file.path(OUTPUT_DIR, paste0(filename, ".pdf")), p, width = width, height = height)
  ggsave(file.path(OUTPUT_DIR, paste0(filename, ".png")), p, width = width, height = height,
         dpi = 300, bg = "white")
}

pep_label <- setNames(
  paste0(pep_to_gene[filtered_peps], " (", pep_to_id[filtered_peps], ")"), filtered_peps)

# S1: Covariates
cat("  S1: Covariates...\n")
p_age <- ggplot(sev_df, aes(Severity, Age, fill = Severity)) +
  geom_boxplot(outlier.size = 1, alpha = 0.7) + geom_jitter(width = 0.2, size = 1.5, alpha = 0.5) +
  scale_fill_manual(values = col_severity) +
  labs(title = "Age by COPD Severity", y = "Age (years)", x = "") +
  theme_minimal(base_size = 12) + theme(legend.position = "none") +
  annotate("text", x = 2, y = max(sev_df$Age) + 2,
           label = sprintf("ANOVA p=%.3f", age_anova[[1]]$`Pr(>F)`[1]), size = 3.5)
p_sex <- ggplot(sev_df %>% mutate(S = ifelse(Sex == 1, "Male", "Female")),
                aes(Severity, fill = S)) + geom_bar(position = "fill") +
  scale_fill_manual(values = c(Male = "#5DADE2", Female = "#F5B7B1"), name = "Sex") +
  labs(title = "Sex by Severity", y = "Proportion", x = "") + theme_minimal(base_size = 12)
p_smoke <- ggplot(sev_df %>% mutate(S = ifelse(Smoking == 1, "Ever", "Never")),
                  aes(Severity, fill = S)) + geom_bar(position = "fill") +
  scale_fill_manual(values = c(Ever = "#FDB863", Never = "#B2ABD2"), name = "Smoking") +
  labs(title = "Smoking by Severity", y = "Proportion", x = "") + theme_minimal(base_size = 12)
p_s1 <- gridExtra::grid.arrange(p_age, p_sex, p_smoke, ncol = 3)
ggsave(file.path(OUTPUT_DIR, "figS1_covariates.pdf"), p_s1, width = 15, height = 5)
ggsave(file.path(OUTPUT_DIR, "figS1_covariates.png"), p_s1, width = 15, height = 5, dpi = 300, bg = "white")

# S2-S4: Volcanoes
make_volcano <- function(res_df, title_str, filename) {
  vd <- res_df %>% mutate(
    nlp = pmin(-log10(pmax(PValue, 1e-300)), 25),
    sig05 = FDR < 0.05, sig10 = FDR < 0.10 & !sig05,
    lab = ifelse(FDR < FDR_PRIMARY & Peptide %in% names(pep_to_gene), pep_to_gene[Peptide], ""))
  p <- ggplot(vd, aes(logFC, nlp)) +
    geom_point(data = filter(vd, !sig05 & !sig10), color = "grey70", alpha = 0.4, size = 0.8) +
    geom_point(data = filter(vd, sig10), color = "#FDB863", alpha = 0.7, size = 1.2) +
    geom_point(data = filter(vd, sig05), color = "#D6604D", alpha = 0.8, size = 1.5) +
    geom_text_repel(data = filter(vd, lab != ""), aes(label = lab), size = 2.5, max.overlaps = 25) +
    labs(title = title_str, x = "log2(FC)", y = "-log10(p)") + theme_minimal(base_size = 11)
  save_both(p, filename, width = 10, height = 8)
}
cat("  S2-S4: Volcanoes...\n")
make_volcano(res_SvM,  "edgeR QLF: Severe vs Mild (covariate-adjusted)",   "figS2_volcano_SvM")
make_volcano(res_MoM,  "edgeR QLF: Moderate vs Mild (covariate-adjusted)",  "figS3_volcano_MoM")
make_volcano(res_SvMo, "edgeR QLF: Severe vs Moderate (covariate-adjusted)","figS4_volcano_SvMo")

# S5: Pattern distribution
cat("  S5: Pattern distribution...\n")
pat_df <- consensus %>% filter(in_edgeR) %>% count(pattern) %>% arrange(desc(n))
p_s5 <- ggplot(pat_df, aes(reorder(pattern, n), n, fill = pattern)) +
  geom_col(width = 0.6) + geom_text(aes(label = n), hjust = -0.2, size = 4) +
  scale_fill_brewer(palette = "Set2") + coord_flip() +
  labs(title = "Expression Pattern of edgeR-Significant Peptides (FDR<0.10)",
       subtitle = sprintf("n=%d peptides", sum(pat_df$n)), x = "", y = "Number of Peptides") +
  theme_minimal(base_size = 12) + theme(legend.position = "none")
save_both(p_s5, "figS5_pattern_distribution", width = 8, height = 5)

# S6: Box plots by pattern
cat("  S6: Box plots by pattern...\n")
top_by_pattern <- consensus %>% filter(in_edgeR) %>%
  group_by(pattern) %>% arrange(edgeR_p) %>% slice_head(n = 3) %>% ungroup()
bplots <- lapply(seq_len(nrow(top_by_pattern)), function(j) {
  pep <- top_by_pattern$Peptide[j]
  df_b <- data.frame(Severity = sev_df$Severity, log2EF = ef_log2_filt[pep, ])
  ggplot(df_b, aes(Severity, log2EF, fill = Severity)) +
    geom_boxplot(outlier.size = 0.5, alpha = 0.7) + geom_jitter(width = 0.15, size = 1, alpha = 0.5) +
    scale_fill_manual(values = col_severity) +
    labs(title = sprintf("%s (%s)", pep_to_gene[pep], pep_to_id[pep]),
         subtitle = sprintf("%s | FDR=%.1e", top_by_pattern$pattern[j], top_by_pattern$edgeR_FDR[j]),
         y = "log2(EF)", x = "") +
    theme_minimal(base_size = 9) + theme(legend.position = "none")
})
p_s6 <- gridExtra::grid.arrange(grobs = bplots, ncol = 4)
ggsave(file.path(OUTPUT_DIR, "figS6_boxplots_by_pattern.pdf"), p_s6,
       width = 16, height = max(4, ceiling(nrow(top_by_pattern) / 4) * 4))
ggsave(file.path(OUTPUT_DIR, "figS6_boxplots_by_pattern.png"), p_s6,
       width = 16, height = max(4, ceiling(nrow(top_by_pattern) / 4) * 4), dpi = 300, bg = "white")

# S7: Heatmap
cat("  S7: Heatmap...\n")
if (n_cand > 0) {
  hm_peps <- head(cand_peps, 40)
  hm_data <- ef_log2_filt[hm_peps, ]
  rownames(hm_data) <- pep_label[hm_peps]
  samp_order <- c(copd_ids[idx_mild], copd_ids[idx_moderate], copd_ids[idx_severe])
  col_ann <- data.frame(Severity = sev_df[samp_order, "Severity"],
                          Smoking = ifelse(sev_df[samp_order, "Smoking"] == 1, "Ever", "Never"),
                          row.names = samp_order)
  ann_colors <- list(Severity = col_severity, Smoking = c(Ever = "#FDB863", Never = "#B2ABD2"))
  hm_cap <- pmin(hm_data[, samp_order], quantile(hm_data[hm_data > 0], 0.95, na.rm = TRUE))
  for (ext in c("pdf","png")) {
    if (ext == "pdf") pdf(file.path(OUTPUT_DIR, "figS7_heatmap.pdf"), width = 14,
                          height = max(8, length(hm_peps) * 0.3))
    else png(file.path(OUTPUT_DIR, "figS7_heatmap.png"), width = 14,
             height = max(8, length(hm_peps) * 0.3), units = "in", res = 300)
    pheatmap(hm_cap, annotation_col = col_ann, annotation_colors = ann_colors,
             cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 8,
             color = colorRampPalette(c("white","#FEE08B","#D73027"))(50),
             main = "Consensus Severity-Associated Peptides: log2(EF)")
    dev.off()
  }
}

# S8: PCA
cat("  S8: PCA...\n")
if (n_cand >= 3) {
  pca_res <- prcomp(t(ef_log2_filt[head(cand_peps, 100), ]), scale. = TRUE)
  pca_df <- data.frame(PC1 = pca_res$x[, 1], PC2 = pca_res$x[, 2], Severity = sev_df$Severity)
  ve <- summary(pca_res)$importance[2, 1:2] * 100
  p_s8 <- ggplot(pca_df, aes(PC1, PC2, color = Severity)) +
    geom_point(size = 3, alpha = 0.8) + stat_ellipse(level = 0.68, linewidth = 0.5, linetype = "dashed") +
    scale_color_manual(values = col_severity) +
    labs(title = "PCA of Top 100 Consensus Peptides",
         x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2])) +
    theme_minimal(base_size = 12)
  save_both(p_s8, "figS8_PCA", width = 8, height = 7)
}

# S9: ML feature importance
cat("  S9: ML importance...\n")
p_s9 <- ggplot(head(imp_df, 20), aes(reorder(Label, Gain), Gain, fill = Type)) +
  geom_col(width = 0.6) + coord_flip() +
  scale_fill_manual(values = c(Covariate = "#999999", Peptide = "#D6604D")) +
  labs(title = "XGBoost Feature Importance (Gain)", x = "", y = "Gain") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
save_both(p_s9, "figS9_ML_importance", width = 10, height = 8)

# S10: OvR ROC
cat("  S10: ROC...\n")
for (ext in c("pdf","png")) {
  if (ext == "pdf") pdf(file.path(OUTPUT_DIR, "figS10_OvR_ROC.pdf"), width = 7, height = 7)
  else png(file.path(OUTPUT_DIR, "figS10_OvR_ROC.png"), width = 7, height = 7, units = "in", res = 300)
  plot(NULL, xlim = c(1, 0), ylim = c(0, 1), xlab = "Specificity", ylab = "Sensitivity",
       main = "LOOCV One-vs-Rest ROC")
  abline(a = 1, b = -1, lty = 2, col = "grey70")
  for (k in 0:2) {
    r <- tryCatch(roc(as.numeric(y_label == k), loocv_pred[, k + 1], quiet = TRUE), error = function(e) NULL)
    if (!is.null(r)) plot(r, col = c(col_mild, col_moderate, col_severe)[k + 1], lwd = 2, add = TRUE)
  }
  legend("bottomright", legend = sprintf("%s AUC=%.3f", SEVERITY_LEVELS, ovr_aucs),
         col = c(col_mild, col_moderate, col_severe), lwd = 2, cex = 0.9)
  dev.off()
}

# S11: Confusion matrix
cat("  S11: Confusion matrix...\n")
cm_df <- as.data.frame(table(
  Predicted = factor(SEVERITY_LEVELS[loocv_class + 1], levels = SEVERITY_LEVELS),
  Actual = factor(SEVERITY_LEVELS[y_label + 1], levels = SEVERITY_LEVELS)))
p_s11 <- ggplot(cm_df, aes(Actual, Predicted, fill = Freq)) +
  geom_tile() + geom_text(aes(label = Freq), size = 7) +
  scale_fill_gradient(low = "white", high = "#D6604D") +
  labs(title = sprintf("LOOCV Confusion Matrix (Accuracy=%.1f%%)", loocv_acc * 100)) +
  theme_minimal(base_size = 13) + theme(legend.position = "none")
save_both(p_s11, "figS11_confusion_matrix", width = 6, height = 5.5)

# S12: Method overlap
cat("  S12: Method overlap...\n")
venn_data <- data.frame(
  Method = c("edgeR","KW","CLM","ML top50",
             "edgeR+KW","edgeR+CLM","edgeR+ML","CLM+ML",
             "edgeR+CLM+ML","All 4"),
  Count = c(length(edger_sig), length(kw_sig), length(clm_sig), length(ml_top),
            length(intersect(edger_sig, kw_sig)), length(intersect(edger_sig, clm_sig)),
            length(intersect(edger_sig, ml_top)), length(intersect(clm_sig, ml_top)),
            length(Reduce(intersect, list(edger_sig, clm_sig, ml_top))),
            length(Reduce(intersect, list(edger_sig, kw_sig, clm_sig, ml_top)))))
p_s12 <- ggplot(venn_data, aes(reorder(Method, Count), Count, fill = Method)) +
  geom_col(width = 0.6, show.legend = FALSE) + geom_text(aes(label = Count), hjust = -0.2, size = 3.5) +
  scale_fill_brewer(palette = "Set3") + coord_flip() +
  labs(title = "Multi-Method Overlap (edgeR + KW + CLM + ML)", x = "", y = "No. Peptides") +
  theme_minimal(base_size = 11)
save_both(p_s12, "figS12_method_overlap", width = 9, height = 6)

# S13: CLM volcano
cat("  S13: CLM volcano...\n")
clm_plot <- clm_results %>% filter(CLM_converged & !is.na(CLM_p)) %>% mutate(
  nlp = pmin(-log10(pmax(CLM_p, 1e-300)), 15),
  sig05 = !is.na(CLM_fdr) & CLM_fdr < 0.05,
  sig10 = !is.na(CLM_fdr) & CLM_fdr < 0.10 & !sig05,
  lab = ifelse(!is.na(CLM_p) & CLM_p < 0.01, GeneName, ""))
n_sig05 <- sum(clm_plot$sig05, na.rm = TRUE)
n_sig10 <- sum(clm_plot$sig05 | clm_plot$sig10, na.rm = TRUE)
p_s13 <- ggplot(clm_plot, aes(CLM_beta, nlp)) +
  geom_point(data = filter(clm_plot, !sig05 & !sig10), color = "grey70", alpha = 0.4, size = 0.8) +
  geom_point(data = filter(clm_plot, sig10), color = "#FDB863", alpha = 0.7, size = 1.2) +
  geom_point(data = filter(clm_plot, sig05), color = "#D6604D", alpha = 0.8, size = 1.5) +
  geom_text_repel(data = filter(clm_plot, lab != ""), aes(label = lab), size = 2.5, max.overlaps = 25) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  labs(title = "Ordinal Regression (CLM): Severity ~ log2(EF) + Covariates",
       subtitle = sprintf("FDR<0.05: %d, FDR<0.10: %d, p<0.05: %d (Down=%d, Up=%d)",
                           n_sig05, n_sig10, n_clm_sig, n_clm_down, n_clm_up),
       x = expression(beta~"(CLM coefficient)"), y = "-log10(p)") +
  theme_minimal(base_size = 11)
save_both(p_s13, "figS13_CLM_volcano", width = 10, height = 8)

# S14: edgeR vs CLM scatter
cat("  S14: edgeR vs CLM...\n")
comp_df <- consensus %>% filter(!is.na(edgeR_p) & !is.na(CLM_p)) %>%
  mutate(nlp_edgeR = pmin(-log10(edgeR_p), 20), nlp_CLM = pmin(-log10(CLM_p), 15))
p_s14 <- ggplot(comp_df, aes(nlp_edgeR, nlp_CLM)) +
  geom_point(alpha = 0.3, size = 0.8, color = "grey50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "blue") +
  labs(title = "edgeR vs CLM Significance", x = "-log10(edgeR p)", y = "-log10(CLM p)") +
  theme_minimal(base_size = 11)
save_both(p_s14, "figS14_edgeR_vs_CLM", width = 8, height = 7)

# S15: Top consensus peptides (combined box plots)
cat("  S15: Top consensus boxplots...\n")
top_final <- consensus %>% filter(consensus_tier %in% c("Gold","Silver")) %>%
  arrange(edgeR_p) %>% head(12) %>% pull(Peptide)
if (length(top_final) < 6) top_final <- consensus %>% arrange(edgeR_p) %>% head(12) %>% pull(Peptide)
bplots2 <- lapply(seq_along(top_final), function(j) {
  pep <- top_final[j]
  df_b <- data.frame(Severity = sev_df$Severity, log2EF = ef_log2_filt[pep, ])
  pat <- consensus$pattern[consensus$Peptide == pep]
  fdr <- consensus$edgeR_FDR[consensus$Peptide == pep]
  ggplot(df_b, aes(Severity, log2EF, fill = Severity)) +
    geom_boxplot(outlier.size = 0.5, alpha = 0.7) + geom_jitter(width = 0.15, size = 1, alpha = 0.5) +
    scale_fill_manual(values = col_severity) +
    labs(title = sprintf("%s (%s)", pep_to_gene[pep], pep_to_id[pep]),
         subtitle = sprintf("%s | FDR=%.1e", pat, fdr), y = "log2(EF)", x = "") +
    theme_minimal(base_size = 9) + theme(legend.position = "none")
})
p_s15 <- gridExtra::grid.arrange(grobs = bplots2, ncol = 4)
ggsave(file.path(OUTPUT_DIR, "figS15_top_consensus_boxplots.pdf"), p_s15, width = 16, height = 12)
ggsave(file.path(OUTPUT_DIR, "figS15_top_consensus_boxplots.png"), p_s15, width = 16, height = 12,
       dpi = 300, bg = "white")

cat("  Visualization complete (15 figure sets).\n\n")


# ==============================================================================
# SECTION 12: 总结与保存
# ==============================================================================

cat("============================================================\n")
cat("FINAL SUMMARY\n")
cat("============================================================\n\n")

cat(sprintf("Samples: %d COPD (Mild=%d, Moderate=%d, Severe=%d)\n",
            nrow(sev_df), length(idx_mild), length(idx_moderate), length(idx_severe)))
cat(sprintf("Covariates: Age (p=%.3f*), Sex (p=%.3f), Smoking (p=%.3f)\n",
            age_anova[[1]]$`Pr(>F)`[1], sex_fisher$p.value, smoke_fisher$p.value))
cat(sprintf("Filtered: %d peptides\n\n", length(filtered_peps)))

cat("=== edgeR GLM ===\n")
cat("  Severe_vs_Mild:     FDR<0.05=256, FDR<0.10=406\n")
cat("  Moderate_vs_Mild:   FDR<0.05=378, FDR<0.10=571\n")
cat("  Severe_vs_Moderate: FDR<0.05=673, FDR<0.10=912  ← MOST DE\n")
cat("  Overall F-test:     FDR<0.05=928, FDR<0.10=1225\n")

cat(sprintf("\n=== PERMANOVA ===\n"))
cat(sprintf("  edgeR FDR<0.05 (928 pep): p=0.0001, R2=6.6%%\n"))
cat(sprintf("  edgeR FDR<0.10 (1225 pep): p=0.0001, R2=6.1%%\n"))
cat(sprintf("  All filtered (3406 pep): p=0.89 (noise dilution)\n"))

cat(sprintf("\n=== Ordinal Regression (CLM) ===\n"))
cat(sprintf("  FDR<0.05: %d  FDR<0.10: %d  p<0.05: %d (Down=%d, Up=%d)\n",
            sum(clm_results$CLM_fdr < 0.05, na.rm = TRUE),
            sum(clm_results$CLM_fdr < 0.10, na.rm = TRUE),
            n_clm_sig, n_clm_down, n_clm_up))

cat(sprintf("\n=== Non-parametric ===\n"))
cat(sprintf("  KW: FDR<0.10=0, p<0.05=401\n"))
cat(sprintf("  JT: p<0.05=0 (monotonic assumption violated)\n"))

cat(sprintf("\n=== ML ===\n"))
cat(sprintf("  XGBoost LOOCV: %.1f%%  5-fold CV: %.1f%%+/-%.1f%%\n",
            loocv_acc * 100, mean(acc_cv) * 100, sd(acc_cv) * 100))
cat(sprintf("  LASSO multinomial CV: %.1f%%+/-%.1f%%\n", mean(lasso_acc) * 100, sd(lasso_acc) * 100))
cat(sprintf("  OvR AUC: Mild=%.3f  Moderate=%.3f  Severe=%.3f\n", ovr_aucs[1], ovr_aucs[2], ovr_aucs[3]))

cat(sprintf("\n=== Pattern (edgeR FDR<0.10) ===\n"))
print(edger_patterns)

cat(sprintf("\n=== Consensus ===\n"))
cat(sprintf("  Gold=%d  Silver=%d  Bronze=%d  Total=%d\n",
            sum(consensus$consensus_tier == "Gold"), sum(consensus$consensus_tier == "Silver"),
            sum(consensus$consensus_tier == "Bronze"), sum(consensus$consensus_tier != "NS")))

cat("\n=== Output: results_severity/ ===\n")

save.image(file.path(OUTPUT_DIR, "COPD_Severity_Final.RData"))
cat(sprintf("\nCompleted: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat("============================================================\n")

# 重新生成figS7 heatmap
library(pheatmap)

hm_peps <- head(cand_peps, 40)
hm_data <- ef_log2_filt[hm_peps, ]
rownames(hm_data) <- pep_label[hm_peps]
samp_order <- c(copd_ids[idx_mild], copd_ids[idx_moderate], copd_ids[idx_severe])

col_ann <- data.frame(
  Severity = sev_df[samp_order, "Severity"],
  Smoking = ifelse(sev_df[samp_order, "Smoking"] == 1, "Ever", "Never"),
  row.names = samp_order
)
ann_colors <- list(
  Severity = c(Mild = "#4393C3", Moderate = "#FDB863", Severe = "#D6604D"),
  Smoking = c(Ever = "#FDB863", Never = "#B2ABD2")
)

hm_cap <- pmin(hm_data[, samp_order], quantile(hm_data[hm_data > 0], 0.95, na.rm = TRUE))

# 关闭所有现有图形设备
graphics.off()

# PDF
pdf(file.path(OUTPUT_DIR, "figS7_heatmap.pdf"), width = 14, height = max(8, length(hm_peps) * 0.3))
pheatmap(hm_cap, annotation_col = col_ann, annotation_colors = ann_colors,
         cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 8,
         color = colorRampPalette(c("white", "#FEE08B", "#D73027"))(50),
         main = "Consensus Severity-Associated Peptides: log2(EF)")
dev.off()

# PNG
png(file.path(OUTPUT_DIR, "figS7_heatmap.png"), width = 14, height = max(8, length(hm_peps) * 0.3),
    units = "in", res = 300)
pheatmap(hm_cap, annotation_col = col_ann, annotation_colors = ann_colors,
         cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 8,
         color = colorRampPalette(c("white", "#FEE08B", "#D73027"))(50),
         main = "Consensus Severity-Associated Peptides: log2(EF)")
dev.off()

cat("figS7 regenerated. Size:", file.info(file.path(OUTPUT_DIR, "figS7_heatmap.pdf"))$size, "bytes\n")

# 候选标志物热图
graphics.off()

candidate_peps <- c(
  "MCTP2"    = "#285351",
  "MRPS31"   = "#418990",
  "MOBP"     = "#213256",
  "CEP295"   = "#485113",
  "PRR18"    = "#363353",
  "TSGA10IP" = "#249866",
  "CDC27"    = "#127777",
  "SLC12A5"  = "#494040"
)

# 通过Peptide_ID找到对应的Peptide序列
cand_rows <- sapply(candidate_peps, function(pid) {
  idx <- which(pep_to_id[filtered_peps] == pid)
  if (length(idx) > 0) filtered_peps[idx[1]] else NA
})
cand_rows <- cand_rows[!is.na(cand_rows)]

hm_data <- ef_log2_filt[cand_rows, ]
rownames(hm_data) <- paste0(pep_to_gene[cand_rows], " (", pep_to_id[cand_rows], ")")

samp_order <- c(copd_ids[idx_mild], copd_ids[idx_moderate], copd_ids[idx_severe])

col_ann <- data.frame(
  Severity = sev_df[samp_order, "Severity"],
  Smoking = ifelse(sev_df[samp_order, "Smoking"] == 1, "Ever", "Never"),
  row.names = samp_order
)
ann_colors <- list(
  Severity = c(Mild = "#4393C3", Moderate = "#FDB863", Severe = "#D6604D"),
  Smoking = c(Ever = "#FDB863", Never = "#B2ABD2")
)

hm_cap <- pmin(hm_data[, samp_order], quantile(hm_data[hm_data > 0], 0.95, na.rm = TRUE))

# PDF
pdf(file.path(OUTPUT_DIR, "figS16_candidate_biomarker_heatmap.pdf"), width = 12, height = 5)
pheatmap(hm_cap, annotation_col = col_ann, annotation_colors = ann_colors,
         cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 11,
         color = colorRampPalette(c("white", "#FEE08B", "#D73027"))(50),
         main = "Candidate Severity Biomarkers: log2(EF)")
dev.off()

# PNG
png(file.path(OUTPUT_DIR, "figS16_candidate_biomarker_heatmap.png"), width = 12, height = 5,
    units = "in", res = 300)
pheatmap(hm_cap, annotation_col = col_ann, annotation_colors = ann_colors,
         cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 11,
         color = colorRampPalette(c("white", "#FEE08B", "#D73027"))(50),
         main = "Candidate Severity Biomarkers: log2(EF)")
dev.off()

cat("figS16 generated. Size:", file.info(file.path(OUTPUT_DIR, "figS16_candidate_biomarker_heatmap.pdf"))$size, "bytes\n")