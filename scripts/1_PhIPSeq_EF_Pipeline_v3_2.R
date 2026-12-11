################################################################################
#
#  PhIP-Seq COPD自身抗体生物标志物发现流程（EF版 v3 — 最终版）
#  PhIP-Seq COPD Autoantibody Biomarker Discovery Pipeline (EF-based v3)
#
#  项目编号: LCKY-2024-035
#  作者: Zhaohui (Marvin) Man
#  日期: 2026年3月
#
#  数据输入: 标准化EF矩阵（阳性保留原始EF值，阴性=1）
#  协变量: Age + Sex + Smoking_binary（仅3个）
#  输出目标: ~20条肽段ELISA验证组合 + 全面可视化
#
#  分析架构（16个Section）:
#    Sec 0-3:   数据准备（配置、R包、元数据、EF矩阵）
#    Sec 4:     最小预筛选（≥10%阳性率）
#    Sec 5:     ★差异分析A（Wilcoxon + Fisher双检验）
#    Sec 6:     候选分级（Grade I/II/III + Gold/Silver/Bronze）
#    Sec 7:     分析B — Smoking修饰效应（分层Fisher，独立）
#    Sec 8:     基因水平聚合（多肽段命中=重点基因）
#    Sec 9:     多分类器比较（LASSO/XGBoost/RF，连续log2EF）
#    Sec 10:    WGCNA共富集网络
#    Sec 11:    mRMR非冗余特征选择
#    Sec 12:    最终ELISA组合构建
#    Sec 13:    组合AUC评估（4组对比）
#    Sec 14:    可视化（16种图表）
#    Sec 15:    保存与总结
#
#  参考文献:
#    [1] Andreu-Sanchez S et al. Immunity 2023;56(6):1376-1392.
#        → WGCNA on PhIP-Seq; seroprevalence-based analysis
#    [2] Vazquez SE et al. eLife 2022;11:e78550.
#        → Logistic regression classifier (APS1 AUC=0.95);
#          "shared hits present in ≥10% of cases"
#    [3] Klepper A et al. medRxiv 2024. doi:10.1101/2023.06.12.23291297
#        → Logistic regression classifier (AIH AUC=0.81);
#          continuous fold-change features
#    [4] Langfelder P, Horvath S. BMC Bioinformatics 2008;9:559.
#        → WGCNA methodology
#    [5] De Jay N et al. Bioinformatics 2013;29(18):2365-2368.
#        → mRMR feature selection
#    [6] Mohan D et al. Nat Protoc 2018;13(9):1958-1978.
#        → PhIP-Seq standard protocol; EF calculation
#    [7] Chen T, Guestrin C. KDD 2016.
#        → XGBoost
#    [8] Lundberg SM, Lee SI. NeurIPS 2017.
#        → SHAP
#    [9] Bourgonje AR et al. Immunity 2023;56(6):1393-1409.
#        → PhIP-Seq in IBD; differential binding analysis
#    [10] Huang Z et al. Front Bioinform 2024;4:1424202.
#         → PhIP-Seq methods review; Wilcoxon/Fisher/fold-change strategies
#    [11] Breiman L. Machine Learning 2001;45(1):5-32.
#         → Random Forest
#
################################################################################


# ==============================================================================
# SECTION 0: 用户配置
# ==============================================================================

EF_POSITIVE_PATH   <- file.path("data", "raw", "EF_positive.csv")
CLINICAL_META_PATH <- file.path("data", "raw", "biochem_cbc.xlsx")
CASE_INFO_PATH     <- file.path("data", "raw", "case_information.xlsx")
SAMPLE_SHEET_PATH  <- file.path("data", "raw", "sample_sheet.xlsx")

OUTPUT_DIR <- "results_ef"
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

POSITIVITY_THRESHOLD <- 1    # EF > 1 → 阳性（客户标准）
FDR_THRESHOLD        <- 0.05
N_CORES              <- 12
PANEL_SIZE_TARGET    <- 20   # 目标（15-25灵活）
MIN_POS_PER_GROUP    <- 5    # ≥5/50 = 10%

# 客户已验证/已合成的6条肽段（必须纳入最终组合）
CLIENT_PIDS  <- c("#476500","#476496","#151683","#633436","#541310","#340135")
CLIENT_GENES <- c("QTRT1","QTRT1","RGS6","NP_001357208.1","MARCHF4","MARCHF9")
# 注意：#340135对应MARCHF9（非MARCHF4），已通过数据验证确认

cat("============================================================\n")
cat("PhIP-Seq COPD Pipeline (EF-based v3)\n")
cat("============================================================\n\n")


# ==============================================================================
# SECTION 1: R包加载
# ==============================================================================

cat("SECTION 1: R包加载...\n")

cran_mirror <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN"
needed <- c("readxl","data.table","dplyr","tidyr","ggplot2","ggrepel",
            "foreach","doParallel","xgboost","pROC","SHAPforxgboost",
            "glmnet","pheatmap","WGCNA","mRMRe","caret","randomForest",
            "RColorBrewer","gridExtra","scales")

missing <- needed[!sapply(needed, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) {
  cat("  安装:", paste(missing, collapse=", "), "\n")
  install.packages(missing, repos = cran_mirror)
}
for (pkg in needed) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
select <- dplyr::select; filter <- dplyr::filter

cat("  完成。\n\n")


# ==============================================================================
# SECTION 2: 元数据
# ==============================================================================

cat("SECTION 2: 元数据...\n")

# ★ 取消注释并填入v5 RData路径 ★
# load("results_ef/PhIPseq_v5.RData")

stopifnot(exists("design_df"))
stopifnot(all(c("SampleID","Disease_binary","Smoking_binary","Age","Sex_binary")
              %in% names(design_df)))
design_df$Age_z <- scale(design_df$Age)[, 1]

copd_idx <- which(design_df$Disease_binary == 1)
hc_idx   <- which(design_df$Disease_binary == 0)
n_copd <- length(copd_idx); n_hc <- length(hc_idx)

# 亚组索引
copd_sm  <- which(design_df$Disease_binary == 1 & design_df$Smoking_binary == 1)
copd_nsm <- which(design_df$Disease_binary == 1 & design_df$Smoking_binary == 0)
hc_sm    <- which(design_df$Disease_binary == 0 & design_df$Smoking_binary == 1)
hc_nsm   <- which(design_df$Disease_binary == 0 & design_df$Smoking_binary == 0)

cat(sprintf("  COPD: %d (SM:%d, NSM:%d)\n", n_copd, length(copd_sm), length(copd_nsm)))
cat(sprintf("  HC:   %d (SM:%d, NSM:%d)\n", n_hc, length(hc_sm), length(hc_nsm)))
cat(sprintf("  总计: %d\n\n", nrow(design_df)))


# ==============================================================================
# SECTION 3: 加载EF矩阵
# ==============================================================================

cat("SECTION 3: 加载EF矩阵...\n")

ef_raw <- data.table::fread(EF_POSITIVE_PATH, header = TRUE)
pep_seqs <- ef_raw[[1]]

# 提取Peptide_ID和GeneName
if ("Peptide_ID" %in% colnames(ef_raw) && "GeneName" %in% colnames(ef_raw)) {
  pep_to_id   <- setNames(ef_raw$Peptide_ID, pep_seqs)
  pep_to_gene <- setNames(ef_raw$GeneName, pep_seqs)
  ef_mat <- as.matrix(ef_raw[, 2:101])
} else if (ncol(ef_raw) > 101) {
  pep_to_id   <- setNames(as.character(ef_raw[[ncol(ef_raw)-1]]), pep_seqs)
  pep_to_gene <- setNames(as.character(ef_raw[[ncol(ef_raw)]]), pep_seqs)
  ef_mat <- as.matrix(ef_raw[, 2:101])
} else {
  ef_mat <- as.matrix(ef_raw[, -1])
  pep_to_id   <- setNames(paste0("#", seq_along(pep_seqs)), pep_seqs)
  pep_to_gene <- setNames(rep(NA_character_, length(pep_seqs)), pep_seqs)
}

# 修复：EF值可能读成带空格字符串
if (is.character(ef_mat[1,1])) {
  ef_mat <- apply(ef_mat, 2, function(x) as.numeric(trimws(x)))
}
rownames(ef_mat) <- pep_seqs
sample_ids <- as.character(design_df$SampleID)
pep_seqs    <- ef_raw[[1]]
pep_to_id   <- setNames(as.character(ef_raw[[2]]), pep_seqs)
pep_to_gene <- setNames(as.character(ef_raw[[3]]), pep_seqs)
ef_mat      <- as.matrix(ef_raw[, 4:103])  # 列4-103是样本1-100

if (is.character(ef_mat[1,1])) {
  ef_mat <- apply(ef_mat, 2, function(x) as.numeric(trimws(x)))
}
rownames(ef_mat) <- pep_seqs
colnames(ef_mat) <- as.character(1:100)

sample_ids <- as.character(design_df$SampleID)
ef_mat <- ef_mat[, sample_ids]
cat("EF矩阵:", nrow(ef_mat), "x", ncol(ef_mat), "\n")
cat("EF范围:", range(ef_mat, na.rm=TRUE), "\n")

# 衍生矩阵
binary_mat <- (ef_mat > POSITIVITY_THRESHOLD) * 1   # 二值化
ef_log2    <- log2(pmax(ef_mat, 1))                  # log2转换，EF=1→0

cat(sprintf("  矩阵: %d肽段 x %d样本\n", nrow(ef_mat), ncol(ef_mat)))
cat(sprintf("  EF范围: %.1f - %.1f\n", min(ef_mat), max(ef_mat)))
cat(sprintf("  阳性占比: %.2f%%\n\n", mean(ef_mat > 1) * 100))


# ==============================================================================
# SECTION 4: 最小预筛选
#
# 策略：先分析后筛选（与客户一致）。最小预筛选仅排除统计功效不足
# 的极低信号肽段。
#
# 文献依据:
#   [2] Vazquez et al. (eLife 2022): "shared hits present in ≥10% of cases"
#       在APS1研究中要求≥10%的病例样本有>10倍富集信号
#
# 阈值选择：要求COPD或HC中至少5人阳性（≥10%）
#   ≥5%  (≥3人): 21,411条 — 大量仅1-3人阳性，Fisher/Wilcoxon功效不足
#   ≥10% (≥5人): 5,592条  — 与Vazquez 2022的10%一致，统计功效充足 ★选用
#   ≥20% (≥10人): 709条   — 过严，丢失FDR=0.05边界信号（如FLG, RTEL1）
#
# 阳性率≥20%不作为准入门槛，而是在Section 6中作为候选排序优先权重。
# ==============================================================================

cat("SECTION 4: 最小预筛选...\n")

copd_pos_n  <- rowSums(binary_mat[, copd_idx])
hc_pos_n    <- rowSums(binary_mat[, hc_idx])
copd_pos_rate <- copd_pos_n / n_copd
hc_pos_rate   <- hc_pos_n / n_hc
total_pos_n   <- rowSums(binary_mat)

cat("  三级cutoff对比（供报告使用）:\n")
cat(sprintf("    ≥5%%  (≥3人):  %d条\n", sum(copd_pos_n>=3 | hc_pos_n>=3)))
cat(sprintf("    ≥10%% (≥5人):  %d条  ← 选用 [Vazquez eLife 2022]\n",
            sum(copd_pos_n>=5 | hc_pos_n>=5)))
cat(sprintf("    ≥20%% (≥10人): %d条\n", sum(copd_pos_n>=10 | hc_pos_n>=10)))

keep <- (copd_pos_n >= MIN_POS_PER_GROUP | hc_pos_n >= MIN_POS_PER_GROUP)
filtered_peps <- names(which(keep))
ef_filtered      <- ef_mat[filtered_peps, ]
ef_log2_filtered <- ef_log2[filtered_peps, ]
binary_filtered  <- binary_mat[filtered_peps, ]
n_filtered <- length(filtered_peps)

cat(sprintf("\n  通过筛选: %d条肽段\n\n", n_filtered))


# ==============================================================================
# SECTION 5: 差异分析A — Wilcoxon + Fisher 双检验
#
# 两种检验互补：
#   Wilcoxon秩和检验 — 比较COPD vs HC的连续EF值分布
#     优势：利用EF强度信息（EF=2 vs EF=200有区别），统计功效更高
#     依据：客户原始分析的主检验；Huang et al. Front Bioinform 2024 [10]
#
#   Fisher精确检验 — 比较COPD vs HC的阳性率（二值化）
#     优势：直观（阳性率差异），适合临床解读
#     依据：Andreu-Sanchez Immunity 2023 [1]
#
# 两种检验均不校正Age/Sex/Smoking——原因：
#   (1) Wilcoxon和Fisher均为非参数检验，无法纳入协变量
#   (2) COPD组(51-86岁)与HC组(18-48岁)年龄完全不重叠，
#       即使纳入协变量（如逻辑回归），Age与Disease的完全共线性
#       导致系数估计不可分离（实测：校正Age后QTRT1 p=0.43）
#   (3) 客户原始分析同样不校正协变量——保持方法可比性
#   报告中将明确声明年龄混杂的局限性和ELISA验证队列的年龄匹配要求。
# ==============================================================================

cat("SECTION 5: 差异分析A — Wilcoxon + Fisher...\n")

# --- 5a: Wilcoxon秩和检验（连续EF值）---
cat("  5a: Wilcoxon秩和检验...\n")
wilcox_p <- apply(ef_filtered, 1, function(x) {
  tryCatch(wilcox.test(x[copd_idx], x[hc_idx])$p.value, error = function(e) NA)
})

# --- 5b: Fisher精确检验（二值化阳性率）---
cat("  5b: Fisher精确检验...\n")
cl <- makeCluster(N_CORES); registerDoParallel(cl)
fisher_out <- foreach(i = seq_len(nrow(binary_filtered)),
                       .combine = rbind) %dopar% {
  tab <- matrix(c(sum(binary_filtered[i, copd_idx] == 1),
                   sum(binary_filtered[i, copd_idx] == 0),
                   sum(binary_filtered[i, hc_idx] == 1),
                   sum(binary_filtered[i, hc_idx] == 0)), nrow=2, byrow=TRUE)
  ft <- tryCatch(fisher.test(tab), error = function(e)
    list(p.value=NA, estimate=NA))
  data.frame(fisher_p = ft$p.value, fisher_or = as.numeric(ft$estimate))
}
stopCluster(cl)

# --- 5c: 组装结果表 ---
results <- data.frame(
  Peptide       = filtered_peps,
  Peptide_ID    = pep_to_id[filtered_peps],
  GeneName      = pep_to_gene[filtered_peps],
  COPD_pos_n    = copd_pos_n[filtered_peps],
  HC_pos_n      = hc_pos_n[filtered_peps],
  COPD_pos_rate = copd_pos_rate[filtered_peps],
  HC_pos_rate   = hc_pos_rate[filtered_peps],
  wilcox_p      = wilcox_p[filtered_peps],
  fisher_p      = fisher_out$fisher_p,
  fisher_or     = fisher_out$fisher_or,
  stringsAsFactors = FALSE
)

results$wilcox_fdr <- p.adjust(results$wilcox_p, method = "BH")
results$fisher_fdr <- p.adjust(results$fisher_p, method = "BH")

# 效应方向
results$direction <- ifelse(results$COPD_pos_rate > results$HC_pos_rate,
                             "Up_in_COPD", "Down_in_COPD")
# EF均值fold change（连续值效应量）
results$fc_ef <- apply(ef_filtered, 1, function(x) {
  mean(x[copd_idx]) / max(mean(x[hc_idx]), 0.01)
})[filtered_peps]

cat(sprintf("\n  Wilcoxon FDR<0.05: %d\n", sum(results$wilcox_fdr < 0.05, na.rm=TRUE)))
cat(sprintf("  Wilcoxon p<0.05:   %d\n", sum(results$wilcox_p < 0.05, na.rm=TRUE)))
cat(sprintf("  Fisher FDR<0.05:   %d\n", sum(results$fisher_fdr < 0.05, na.rm=TRUE)))
cat(sprintf("  Fisher p<0.05:     %d\n\n", sum(results$fisher_p < 0.05, na.rm=TRUE)))

write.csv(results %>% arrange(wilcox_p),
          file.path(OUTPUT_DIR, "differential_results_all.csv"),
          row.names=FALSE, fileEncoding="UTF-8")

# ==============================================================================
# SECTION 6: 候选分级 — Grade + Gold/Silver/Bronze
#
# Grade分级（与客户一致，基于Wilcoxon p值）：
#   GradeI:   Wilcoxon p ≤ 0.01  (客户标准)
#   GradeII:  0.01 < Wilcoxon p ≤ 0.05  (客户标准)
#   GradeIII: Wilcoxon p > 0.05 且 |阳性率差| > 10%  (客户标准)
#
# 置信度分级（双检验一致性，本分析独有）：
#   Gold:   Wilcoxon FDR<0.05 AND Fisher FDR<0.05
#   Silver: 一方FDR<0.05 AND 另一方名义p<0.05
#   Bronze: Wilcoxon p<0.01 OR Fisher p<0.01, AND Fisher OR>2
#
# 阳性率≥20%不是准入门槛，而是排序优先权重。
# ==============================================================================

cat("SECTION 6: 候选分级...\n")

combined <- results %>%
  mutate(
    # Grade（客户标准）
    Grade = case_when(
      !is.na(wilcox_p) & wilcox_p <= 0.01  ~ "GradeI",
      !is.na(wilcox_p) & wilcox_p <= 0.05  ~ "GradeII",
      abs(COPD_pos_rate - HC_pos_rate) > 0.10 ~ "GradeIII",
      TRUE ~ "NS"
    ),
    # 置信度（双检验一致性）
    gold = !is.na(wilcox_fdr) & wilcox_fdr < 0.05 &
           !is.na(fisher_fdr) & fisher_fdr < 0.05,
    silver = !gold &
      ((!is.na(wilcox_fdr) & wilcox_fdr<0.05 & !is.na(fisher_p) & fisher_p<0.05) |
       (!is.na(fisher_fdr) & fisher_fdr<0.05 & !is.na(wilcox_p) & wilcox_p<0.05)),
    bronze = !gold & !silver &
      ((!is.na(wilcox_p) & wilcox_p < 0.01) | (!is.na(fisher_p) & fisher_p < 0.01)) &
      !is.na(fisher_or) & fisher_or > 2,
    candidate = gold | silver | bronze,
    confidence = case_when(gold~"Gold", silver~"Silver", bronze~"Bronze", TRUE~"NS"),
    # 阳性率优先权重
    high_positivity = COPD_pos_rate >= 0.20,
    positivity_label = case_when(
      COPD_pos_rate >= 0.30 ~ "≥30%",
      COPD_pos_rate >= 0.20 ~ "20-30%",
      COPD_pos_rate >= 0.10 ~ "10-20%",
      TRUE ~ "<10%"
    )
  )

cat("  Grade分布:\n"); print(table(combined$Grade))
cat(sprintf("\n  Gold: %d  Silver: %d  Bronze: %d  总候选: %d\n",
            sum(combined$gold), sum(combined$silver), sum(combined$bronze),
            sum(combined$candidate)))
cat(sprintf("  其中高阳性率(≥20%%): %d\n\n",
            sum(combined$candidate & combined$high_positivity)))

# 客户6条追踪
cat("  === 客户肽段状态 ===\n")
for (i in seq_along(CLIENT_PIDS)) {
  r <- combined[combined$Peptide_ID == CLIENT_PIDS[i], ]
  if (nrow(r) > 0) {
    cat(sprintf("    %s (%s): W_p=%.1e F_FDR=%.1e %s/%s COPD率=%.0f%%\n",
      CLIENT_PIDS[i], CLIENT_GENES[i], r$wilcox_p[1], r$fisher_fdr[1],
      r$Grade[1], r$confidence[1], r$COPD_pos_rate[1]*100))
  } else cat(sprintf("    %s: 未在列表中\n", CLIENT_PIDS[i]))
}
cat("\n")


# ==============================================================================
# SECTION 7: 分析B — Smoking修饰效应（独立分析）
#
# 分层Fisher检验：
#   吸烟亚组: COPD_SM(38) vs HC_SM(25)
#   非吸烟亚组: COPD_NSM(12) vs HC_NSM(25)
# 判定标准：一个亚组显著另一个不显著 OR 效应方向不同 → Smoking-modified
#
# 此分析不参与下游候选筛选，仅用于：
#   (1) 报告中列表/图展示受吸烟调控的肽段
#   (2) 候选肽段的Smoking-modified标签属性
# ==============================================================================

cat("SECTION 7: Smoking修饰效应（独立分析）...\n")
cat(sprintf("  亚组: COPD_SM=%d COPD_NSM=%d HC_SM=%d HC_NSM=%d\n",
            length(copd_sm), length(copd_nsm), length(hc_sm), length(hc_nsm)))

cand_peps <- combined %>% filter(candidate) %>% pull(Peptide)
n_cand <- length(cand_peps)

interact_res <- data.frame(
  Peptide = cand_peps,
  p_sm = NA_real_, or_sm = NA_real_,
  p_nsm = NA_real_, or_nsm = NA_real_,
  stringsAsFactors = FALSE
)

for (j in seq_along(cand_peps)) {
  b <- binary_mat[cand_peps[j], ]
  # 吸烟亚组
  tab_sm <- matrix(c(sum(b[copd_sm]==1), sum(b[copd_sm]==0),
                      sum(b[hc_sm]==1),  sum(b[hc_sm]==0)), nrow=2, byrow=TRUE)
  ft_sm <- tryCatch(fisher.test(tab_sm), error=function(e) list(p.value=NA,estimate=NA))
  # 非吸烟亚组
  tab_nsm <- matrix(c(sum(b[copd_nsm]==1), sum(b[copd_nsm]==0),
                       sum(b[hc_nsm]==1),   sum(b[hc_nsm]==0)), nrow=2, byrow=TRUE)
  ft_nsm <- tryCatch(fisher.test(tab_nsm), error=function(e) list(p.value=NA,estimate=NA))
  
  interact_res$p_sm[j]  <- ft_sm$p.value
  interact_res$or_sm[j] <- as.numeric(ft_sm$estimate)
  interact_res$p_nsm[j]  <- ft_nsm$p.value
  interact_res$or_nsm[j] <- as.numeric(ft_nsm$estimate)
}

interact_res <- interact_res %>% mutate(
  smoking_modified = (!is.na(p_sm) & p_sm < 0.05 & (is.na(p_nsm) | p_nsm >= 0.05)) |
                     ((is.na(p_sm) | p_sm >= 0.05) & !is.na(p_nsm) & p_nsm < 0.05) |
                     (!is.na(or_sm) & !is.na(or_nsm) & or_sm > 0 & or_nsm > 0 &
                      sign(log(pmax(or_sm,0.01))) != sign(log(pmax(or_nsm,0.01)))),
  biomarker_type = ifelse(smoking_modified, "Smoking-modified", "Smoking-independent")
)

combined <- combined %>%
  left_join(interact_res %>% select(Peptide, p_sm, or_sm, p_nsm, or_nsm,
                                     smoking_modified, biomarker_type), by="Peptide")

cat(sprintf("  Smoking-modified: %d  Smoking-independent: %d\n\n",
            sum(interact_res$smoking_modified, na.rm=TRUE),
            sum(!interact_res$smoking_modified, na.rm=TRUE)))

write.csv(interact_res, file.path(OUTPUT_DIR, "interaction_results.csv"),
          row.names=FALSE, fileEncoding="UTF-8")


# ==============================================================================
# SECTION 8: 基因水平聚合
#
# 同一基因对应多条肽段（56aa重叠tiling），多条都被抗体识别意味着
# 该蛋白的多个表位被靶向——更强的生物学证据。
# 标记为"重点基因"，在最终组合中优先。
# ==============================================================================

cat("SECTION 8: 基因水平聚合...\n")

candidates <- combined %>% filter(candidate)

gene_agg <- candidates %>%
  group_by(GeneName) %>%
  summarise(
    n_peptides = n(),
    best_wilcox_p = min(wilcox_p, na.rm=TRUE),
    best_fisher_fdr = min(fisher_fdr, na.rm=TRUE),
    mean_COPD_rate = mean(COPD_pos_rate),
    n_gold = sum(gold), n_silver = sum(silver), n_bronze = sum(bronze),
    peptide_ids = paste(Peptide_ID, collapse=", "),
    .groups = "drop"
  ) %>% mutate(
    multi_hit = n_peptides >= 2,
    priority = case_when(
      n_gold>=2 ~ "★★★ 重点(多Gold)",
      multi_hit & n_gold>=1 ~ "★★ 重点(多肽段+Gold)",
      multi_hit ~ "★ 重点(多肽段)",
      n_gold>=1 ~ "Gold单肽段", TRUE ~ "其他"
    )
  ) %>% arrange(best_wilcox_p)

cat(sprintf("  候选基因: %d\n", nrow(gene_agg)))
cat(sprintf("  重点基因(多肽段命中): %d\n", sum(gene_agg$multi_hit)))
as.data.frame(gene_agg %>% filter(multi_hit) %>%
  select(GeneName, n_peptides, priority, peptide_ids, mean_COPD_rate)) %>% print()
cat("\n")

write.csv(gene_agg, file.path(OUTPUT_DIR, "gene_aggregation.csv"),
          row.names=FALSE, fileEncoding="UTF-8")


# ==============================================================================
# SECTION 9: 多分类器比较
#
# 目标：评估候选肽段组合的COPD分类能力
#
# 特征表征：
#   使用连续log2(EF)值作为分类器输入特征（非二值化）。
#   理由：
#     (1) log2(EF)保留EF强度信息（EF=2 vs EF=200有16倍差异）
#     (2) Klepper (2023) [3] 和 Vazquez (2022) [2] 的PhIP-Seq分类器
#         均使用连续fold-change/enrichment值
#     (3) XGBoost/LASSO/RF完全能处理连续值+零膨胀分布——
#         树模型通过分裂点自然处理零/非零，
#         LASSO通过L1惩罚自动选择有信号的特征
#     (4) 二值化丢弃强度信息（EF=2和EF=200等价），降低分辨率
#
#   对于per-peptide差异检验（Section 5），二值化是合理的（Fisher需要），
#   但对于多肽段联合分类器，连续值严格优于二值化。
#
# 分类器：
#   (1) LASSO logistic regression — 可解释，自动特征选择
#       [2] Vazquez eLife 2022 (APS1 AUC=0.95)
#       [3] Klepper medRxiv 2023/2024 (AIH AUC=0.81)
#   (2) XGBoost — 非线性，处理零膨胀能力强
#       [7] Chen & Guestrin KDD 2016
#   (3) Random Forest — 稳健，对过拟合有抗性
#       [11] Breiman Machine Learning 2001
#
# 评估：分层5折10重复CV
# 特征重要性：SHAP（XGBoost）
#
# Age/Sex/Smoking不纳入分类器——目的是评估纯肽段信号的独立诊断能力。
# 含协变量的联合模型在Section 13中单独评估。
# ==============================================================================

cat("SECTION 9: 多分类器比较...\n")
library(caret)
X_cand <- t(ef_log2_filtered[cand_peps, ])  # 100样本 × n_cand肽段（连续log2EF）
labels <- design_df$Disease_binary
set.seed(42)

# --- 9a: LASSO logistic ---
cat("  9a: LASSO logistic CV...\n")
auc_lasso <- c()
for (rep in 1:10) {
  folds <- createFolds(factor(labels), k=5, list=TRUE)
  for (fi in 1:5) {
    ti <- folds[[fi]]; tri <- setdiff(1:100, ti)
    fit <- cv.glmnet(X_cand[tri,], labels[tri], family="binomial", alpha=1, nfolds=5)
    pred <- predict(fit, X_cand[ti,], s="lambda.min", type="response")
    auc_lasso <- c(auc_lasso, as.numeric(auc(roc(labels[ti], as.numeric(pred), quiet=TRUE))))
  }
}

# --- 9b: XGBoost ---
cat("  9b: XGBoost CV...\n")
xgb_params <- list(objective="binary:logistic", eval_metric="auc",
                    max_depth=3, eta=0.1, subsample=0.8,
                    colsample_bytree=0.8, min_child_weight=3)
auc_xgb <- c()
set.seed(42)
for (rep in 1:10) {
  folds <- createFolds(factor(labels), k=5, list=TRUE)
  for (fi in 1:5) {
    ti <- folds[[fi]]; tri <- setdiff(1:100, ti)
    dtrain <- xgb.DMatrix(data=X_cand[tri,], label=labels[tri])
    dtest  <- xgb.DMatrix(data=X_cand[ti,],  label=labels[ti])
    model <- xgb.train(xgb_params, dtrain, nrounds=100, verbose=0)
    pred <- predict(model, dtest)
    auc_xgb <- c(auc_xgb, as.numeric(auc(roc(labels[ti], pred, quiet=TRUE))))
  }
}

# --- 9c: Random Forest ---
library(randomForest)
cat("  9c: Random Forest CV...\n")
auc_rf <- c()
set.seed(42)
for (rep in 1:10) {
  folds <- createFolds(factor(labels), k=5, list=TRUE)
  for (fi in 1:5) {
    ti <- folds[[fi]]; tri <- setdiff(1:100, ti)
    rf_fit <- randomForest(x=X_cand[tri,], y=factor(labels[tri]),
                            ntree=500, mtry=max(1, floor(sqrt(ncol(X_cand)))),
                            importance=TRUE)
    pred <- predict(rf_fit, X_cand[ti,], type="prob")[,2]
    auc_rf <- c(auc_rf, as.numeric(auc(roc(labels[ti], pred, quiet=TRUE))))
  }
}

cat(sprintf("\n  === 分类器对比（纯肽段, 5折10重复CV）===\n"))
cat(sprintf("  LASSO logistic: %.3f ± %.3f\n", mean(auc_lasso), sd(auc_lasso)))
cat(sprintf("  XGBoost:        %.3f ± %.3f\n", mean(auc_xgb), sd(auc_xgb)))
cat(sprintf("  Random Forest:  %.3f ± %.3f\n\n", mean(auc_rf), sd(auc_rf)))

# 保存AUC用于可视化
classifier_aucs <- data.frame(
  Classifier = rep(c("LASSO","XGBoost","RandomForest"), each=50),
  AUC = c(auc_lasso, auc_xgb, auc_rf)
)
write.csv(classifier_aucs, file.path(OUTPUT_DIR, "classifier_AUCs.csv"),
          row.names=FALSE)

# --- 9d: SHAP（基于XGBoost全数据模型）---
cat("  9d: SHAP值...\n")
dtrain_all <- xgb.DMatrix(data=X_cand, label=labels)
model_all <- xgb.train(xgb_params, dtrain_all, nrounds=100, verbose=0)
shap_values <- shap.values(xgb_model=model_all, X_train=X_cand)

shap_imp <- data.frame(
  Peptide = cand_peps,
  mean_abs_shap = colMeans(abs(shap_values$shap_score[, 1:n_cand])),
  stringsAsFactors = FALSE
) %>%
  left_join(combined %>% select(Peptide, Peptide_ID, GeneName, COPD_pos_rate,
                                 confidence), by="Peptide") %>%
  arrange(desc(mean_abs_shap))

cat("  SHAP top 10:\n")
print(as.data.frame(shap_imp %>% head(10) %>%
  select(Peptide_ID, GeneName, mean_abs_shap, COPD_pos_rate, confidence)))
cat("\n")

write.csv(shap_imp, file.path(OUTPUT_DIR, "SHAP_importance.csv"),
          row.names=FALSE, fileEncoding="UTF-8")

# ==============================================================================
# SECTION 10: WGCNA共富集网络
#
# 文献 [1]: Andreu-Sanchez et al. (Immunity 2023) 首次在PhIP-Seq数据上
#   使用WGCNA识别肽段共现模块（1,443人队列）。
# 文献 [4]: Langfelder & Horvath (BMC Bioinformatics 2008) WGCNA方法论。
# 文献 [9]: Bourgonje et al. (Immunity 2023) IBD队列使用相同WGCNA方法。
#
# 输入：候选肽段的log2(EF)值（连续值，保留强度信息）
# ==============================================================================

cat("SECTION 10: WGCNA...\n")

library(WGCNA)
allowWGCNAThreads(nThreads = N_CORES)

wgcna_input <- t(ef_log2[cand_peps, ])  # 样本×肽段
gsg <- goodSamplesGenes(wgcna_input, verbose=0)
if (!gsg$allOK) {
  wgcna_input <- wgcna_input[gsg$goodSamples, gsg$goodGenes]
  cand_peps_wgcna <- colnames(wgcna_input)
} else {
  cand_peps_wgcna <- cand_peps
}

sft <- pickSoftThreshold(wgcna_input, powerVector=1:20, verbose=0, networkType="unsigned")
best_power <- sft$fitIndices$Power[which.max(-sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq)]
if (is.na(best_power) || best_power > 10) best_power <- 2
cat(sprintf("  Power: %d\n", best_power))

net <- blockwiseModules(wgcna_input, power=best_power, TOMType="unsigned",
                         minModuleSize=3, mergeCutHeight=0.25,
                         numericLabels=TRUE, pamRespectsDendro=FALSE,
                         saveTOMs=FALSE, verbose=0)

moduleLabels <- net$colors
moduleColors <- labels2colors(moduleLabels)
n_modules <- length(unique(moduleLabels)) - 1
cat(sprintf("  模块数: %d\n", n_modules))
print(table(moduleColors))

# 模块-疾病关联
MEs <- net$MEs
traits <- data.frame(Disease=design_df$Disease_binary, Smoking=design_df$Smoking_binary,
                      Age=design_df$Age_z, Sex=design_df$Sex_binary)
moduleTraitCor <- cor(MEs, traits, use="p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(wgcna_input))

cat("\n  疾病关联模块(p<0.1):\n")
for (i in 1:nrow(moduleTraitCor)) {
  if (moduleTraitPvalue[i,"Disease"] < 0.1) {
    cat(sprintf("    %s: r=%.3f, p=%.4f\n", rownames(moduleTraitCor)[i],
                moduleTraitCor[i,"Disease"], moduleTraitPvalue[i,"Disease"]))
  }
}

# Hub肽段（每模块kME最高的）
kME_all <- signedKME(wgcna_input, MEs)
pep_names <- colnames(wgcna_input)
hub_list <- data.frame()
for (mod in sort(unique(moduleLabels))) {
  if (mod == 0) next
  mod_peps <- pep_names[moduleLabels == mod]
  me_col <- paste0("kME", mod)
  if (!me_col %in% colnames(kME_all)) next
  mk <- data.frame(Peptide=mod_peps, Module=mod, Module_Color=labels2colors(mod),
                     kME=kME_all[mod_peps, me_col], stringsAsFactors=FALSE) %>% arrange(desc(kME))
  hub_list <- rbind(hub_list, head(mk, 1))
}
cat(sprintf("\n  Hub肽段: %d\n", nrow(hub_list)))
hub_list %>%
  left_join(combined %>% select(Peptide,Peptide_ID,GeneName), by="Peptide") %>%
  select(Module_Color,Peptide_ID,GeneName,kME) %>% as.data.frame() %>% print()
cat("\n")


# ==============================================================================
# SECTION 11: mRMR非冗余特征选择
#
# 文献 [5]: De Jay et al. (Bioinformatics 2013) mRMRe包
# ==============================================================================

cat("SECTION 11: mRMR...\n")

library(mRMRe)
mrmr_input <- as.data.frame(wgcna_input[, cand_peps_wgcna])
mrmr_input$Disease <- as.ordered(factor(labels))

mrmr_obj <- mRMR.data(data = mrmr_input)
mrmr_filter <- mRMR.classic(data=mrmr_obj, target_indices=ncol(mrmr_input),
                              feature_count=PANEL_SIZE_TARGET)
mrmr_idx <- as.integer(solutions(mrmr_filter)[[1]])
mrmr_peps <- colnames(mrmr_input)[mrmr_idx]

cat(sprintf("  mRMR选出: %d条\n", length(mrmr_peps)))
mrmr_info <- data.frame(Peptide=mrmr_peps, mRMR_rank=seq_along(mrmr_peps)) %>%
  left_join(combined %>% select(Peptide,Peptide_ID,GeneName,COPD_pos_rate,confidence), by="Peptide")
print(as.data.frame(mrmr_info %>% select(mRMR_rank,Peptide_ID,GeneName,COPD_pos_rate,confidence)))
cat("\n")


# ==============================================================================
# SECTION 12: 最终ELISA组合
#
# 三来源合并去重：
#   来源1: 客户已验证/已合成6条（成本已投入，必须包含）
#   来源2: WGCNA模块hub（每模块核心代表，保证覆盖面）
#   来源3: mRMR非冗余选择（信息互补，去冗余）
# 排序权重: 阳性率≥20%优先 + 多肽段基因优先
# ==============================================================================

cat("SECTION 12: 最终ELISA组合...\n")

# 来源1
src1 <- combined %>% filter(Peptide_ID %in% CLIENT_PIDS) %>%
  mutate(Selection="客户已验证", src=1)
cat(sprintf("  来源1 (客户): %d\n", nrow(src1)))

# 来源2（排除已在src1）
src2 <- hub_list %>% left_join(combined, by="Peptide") %>%
  filter(!Peptide %in% src1$Peptide) %>%
  mutate(Selection="WGCNA hub", src=2)
cat(sprintf("  来源2 (hub新增): %d\n", nrow(src2)))

# 重新构建src3
src3 <- data.frame(Peptide = mrmr_peps, mRMR_rank = seq_along(mrmr_peps),
                   stringsAsFactors = FALSE) %>%
  filter(!Peptide %in% c(src1$Peptide, src2$Peptide)) %>%
  left_join(combined, by = "Peptide") %>%
  mutate(Selection = "mRMR选择", src = 3)

cat("src3行数:", nrow(src3), "\n")
cat("src3 NA检查:", sum(is.na(src3$Peptide_ID)), "\n")

# 重新合并panel
keep_cols <- c("Peptide","Peptide_ID","GeneName","COPD_pos_rate","HC_pos_rate",
               "wilcox_p","fisher_p","fisher_fdr","fisher_or","confidence","direction",
               "Grade","high_positivity","biomarker_type","Selection","src")

panel <- bind_rows(
  src1 %>% select(any_of(keep_cols)),
  src2 %>% select(any_of(keep_cols)),
  src3 %>% select(any_of(keep_cols))
) %>% mutate(
  is_multi_gene = GeneName %in% (gene_agg %>% filter(multi_hit) %>% pull(GeneName))
) %>% arrange(src, desc(high_positivity), wilcox_p) %>%
  mutate(Rank = row_number())

cat("\n最终组合:", nrow(panel), "条\n")
print(as.data.frame(panel %>% select(Rank, Peptide_ID, GeneName, COPD_pos_rate,
                                     confidence, Selection, is_multi_gene)))

write.csv(panel, file.path(OUTPUT_DIR, "ELISA_optimal_panel.csv"),
          row.names=FALSE, fileEncoding="UTF-8")


# ==============================================================================
# SECTION 13: 组合AUC评估
#
# 使用连续log2(EF)做LASSO分类器（与Section 9一致）。
# 4组对比明确肽段的独立诊断价值vs年龄混杂基线。
# ==============================================================================

cat("SECTION 13: 组合AUC评估...\n")

panel_peps <- panel$Peptide

lasso_cv <- function(X, y, n_rep=10, n_fold=5) {
  set.seed(42); aucs <- c()
  for (rep in 1:n_rep) {
    folds <- createFolds(factor(y), k=n_fold, list=TRUE)
    for (fi in 1:n_fold) {
      ti <- folds[[fi]]; tri <- setdiff(seq_along(y), ti)
      fit <- cv.glmnet(X[tri,,drop=FALSE], y[tri], family="binomial", alpha=1, nfolds=5)
      pred <- predict(fit, X[ti,,drop=FALSE], s="lambda.min", type="response")
      aucs <- c(aucs, as.numeric(auc(roc(y[ti], as.numeric(pred), quiet=TRUE))))
    }
  }
  c(mean=mean(aucs), sd=sd(aucs))
}

# (1) 仅协变量
X_cov <- cbind(Age=design_df$Age_z, Sex=design_df$Sex_binary, Smoking=design_df$Smoking_binary)
a1 <- lasso_cv(X_cov, labels)

# (2) 客户6条（纯肽段，连续log2EF）
client_in_panel <- which(panel$Peptide_ID %in% CLIENT_PIDS)
X_c6 <- t(ef_log2[panel$Peptide[client_in_panel], , drop=FALSE])
a2 <- lasso_cv(X_c6, labels)

# (3) 全组合（纯肽段，连续log2EF）
X_all <- t(ef_log2[panel_peps, ])
a3 <- lasso_cv(X_all, labels)

# (4) 全组合 + 协变量
X_full <- cbind(X_all, X_cov)
a4 <- lasso_cv(X_full, labels)

cat("\n  === AUC对比（LASSO, 5折10重复CV）===\n")
cat(sprintf("  仅协变量(Age+Sex+Smoking): %.3f ± %.3f  (Age主导基线)\n", a1[1], a1[2]))
cat(sprintf("  客户6条（纯肽段log2EF）:  %.3f ± %.3f\n", a2[1], a2[2]))
cat(sprintf("  %d肽段（纯肽段log2EF）:   %.3f ± %.3f  ← 核心指标\n", nrow(panel), a3[1], a3[2]))
cat(sprintf("  %d肽段+协变量:            %.3f ± %.3f\n\n", nrow(panel), a4[1], a4[2]))

# 全数据ROC
fit_panel <- cv.glmnet(X_all, labels, family="binomial", alpha=1, nfolds=10)
pred_panel <- predict(fit_panel, X_all, s="lambda.min", type="response")
roc_panel <- roc(labels, as.numeric(pred_panel), quiet=TRUE)
best_pt <- coords(roc_panel, "best", ret=c("sensitivity","specificity","threshold"))

cat(sprintf("  全数据AUC: %.3f  灵敏度: %.3f  特异度: %.3f\n\n",
            auc(roc_panel), best_pt$sensitivity, best_pt$specificity))

# 保存AUC对比结果
auc_comparison <- data.frame(
  Model = c("Covariates Only","Client 6 Peptides","Full Panel (Peptides)","Full Panel+Covariates"),
  AUC_mean = c(a1[1],a2[1],a3[1],a4[1]),
  AUC_sd = c(a1[2],a2[2],a3[2],a4[2])
)
write.csv(auc_comparison, file.path(OUTPUT_DIR, "AUC_comparison.csv"), row.names=FALSE)


# ==============================================================================
# SECTION 14: 可视化（16种图表）
# ==============================================================================

cat("SECTION 14: 可视化...\n")

# 统一颜色方案
col_copd <- "#D6604D"; col_hc <- "#4393C3"
col_sm <- "#FDB863"; col_nsm <- "#B2ABD2"
col_gold <- "#E8A838"; col_silver <- "#AAAAAA"; col_bronze <- "#CD7F32"

# --- 图1: 样本阳性肽段数箱式图 ---
cat("  图1: 阳性肽段数箱式图...\n")
pep_counts <- data.frame(
  Sample = rep(sample_ids, each=1),
  n_pos = colSums(binary_mat > 0),
  Group = ifelse(design_df$Disease_binary==1, "COPD",
                 ifelse(design_df$Smoking_binary==1, "HC_SM", "HC_NSM"))
)
p1 <- ggplot(pep_counts, aes(Group, n_pos, fill=Group)) +
  geom_boxplot(outlier.size=1) + geom_jitter(width=0.2, size=0.8, alpha=0.5) +
  scale_fill_manual(values=c(COPD=col_copd, HC_SM=col_sm, HC_NSM=col_nsm)) +
  labs(title="Positive Peptide Counts by Group", y="No. Peptides with EF>1", x="") +
  theme_minimal(base_size=12) + theme(legend.position="none")
ggsave(file.path(OUTPUT_DIR, "fig01_positivity_boxplot.pdf"), p1, width=6, height=5)

# --- 图2: Wilcoxon火山图 ---
cat("  图2: Wilcoxon火山图...\n")
vd <- results %>% mutate(
  nlp = -log10(pmax(wilcox_p, 1e-300)),
  lfc = log2(pmax(fc_ef, 0.01)),
  sig = !is.na(wilcox_fdr) & wilcox_fdr < 0.1,
  label = ifelse(sig & !is.na(GeneName), GeneName, "")
)
p2 <- ggplot(vd, aes(lfc, nlp)) +
  geom_point(aes(color=sig), alpha=0.4, size=0.8) +
  scale_color_manual(values=c("grey70","firebrick"), labels=c("NS","FDR<0.1")) +
  geom_text_repel(data=filter(vd, label!=""), aes(label=label), size=2.5, max.overlaps=25) +
  labs(title="Wilcoxon Rank-Sum: COPD vs HC", x="log2(FC_EF)", y="-log10(p)") +
  theme_minimal(base_size=11) + theme(legend.title=element_blank())
ggsave(file.path(OUTPUT_DIR, "fig02_volcano_wilcoxon.pdf"), p2, width=10, height=8)

# --- 图3: Fisher火山图 ---
cat("  图3: Fisher火山图...\n")
vd3 <- results %>% mutate(
  nlp = -log10(pmax(fisher_p, 1e-300)),
  lor = log2(pmax(fisher_or, 0.01)),
  sig = !is.na(fisher_fdr) & fisher_fdr < 0.1,
  label = ifelse(sig & !is.na(GeneName), GeneName, "")
)
p3 <- ggplot(vd3, aes(lor, nlp)) +
  geom_point(aes(color=sig), alpha=0.4, size=0.8) +
  scale_color_manual(values=c("grey70","#2166AC"), labels=c("NS","FDR<0.1")) +
  geom_text_repel(data=filter(vd3, label!=""), aes(label=label), size=2.5, max.overlaps=25) +
  labs(title="Fisher Exact Test: COPD vs HC Positivity Rate", x="log2(OR)", y="-log10(p)") +
  theme_minimal(base_size=11) + theme(legend.title=element_blank())
ggsave(file.path(OUTPUT_DIR, "fig03_volcano_fisher.pdf"), p3, width=10, height=8)

# --- 图4: Grade分布柱状图 ---
cat("  图4: Grade分布...\n")
gd <- combined %>% filter(Grade != "NS") %>%
  count(Grade, direction) %>% mutate(n = ifelse(direction=="Down_in_COPD", -n, n))
p4 <- ggplot(gd, aes(Grade, n, fill=direction)) +
  geom_col(position="stack") +
  scale_fill_manual(values=c(Up_in_COPD=col_copd, Down_in_COPD=col_hc)) +
  geom_hline(yintercept=0) +
  labs(title="Differential Peptide Grade Distribution", y="No. Peptides", x="") +
  theme_minimal(base_size=12)
ggsave(file.path(OUTPUT_DIR, "fig04_grade_barplot.pdf"), p4, width=7, height=5)

# --- 图5: Wilcoxon vs Fisher p值散点图 ---
cat("  图5: 双检验一致性...\n")
p5 <- ggplot(results %>% filter(!is.na(wilcox_p) & !is.na(fisher_p)),
             aes(-log10(wilcox_p), -log10(fisher_p))) +
  geom_point(alpha=0.3, size=0.5) +
  geom_abline(slope=1, intercept=0, color="red", linetype="dashed") +
  geom_hline(yintercept=-log10(0.05), color="blue", linetype="dotted") +
  geom_vline(xintercept=-log10(0.05), color="blue", linetype="dotted") +
  labs(title="Wilcoxon vs Fisher Dual-Test Consistency",
       x="-log10(Wilcoxon p)", y="-log10(Fisher p)") +
  theme_minimal(base_size=11)
ggsave(file.path(OUTPUT_DIR, "fig05_wilcox_vs_fisher.pdf"), p5, width=7, height=7)

# --- 图6: 候选肽段热图（全部候选）---
cat("  图6: 候选热图...\n")
if (n_cand > 0 && n_cand <= 200) {
  hm_data <- ef_log2[cand_peps, ]
  rownames(hm_data) <- paste0(pep_to_gene[cand_peps], " (", pep_to_id[cand_peps], ")")
  co <- order(design_df$Disease_binary, design_df$Smoking_binary, decreasing=TRUE, method="radix")
  col_ann <- data.frame(
    Disease=ifelse(design_df$Disease_binary[co]==1,"COPD","HC"),
    Smoking=ifelse(design_df$Smoking_binary[co]==1,"SM","NSM"),
    row.names=sample_ids[co])
  hm_cap <- pmin(hm_data[, co], quantile(hm_data[hm_data>0], 0.95, na.rm=TRUE))
  pdf(file.path(OUTPUT_DIR, "fig06_candidate_heatmap.pdf"),
      width=14, height=max(8, n_cand*0.25))
  pheatmap(hm_cap, annotation_col=col_ann,
    annotation_colors=list(Disease=c(COPD=col_copd,HC=col_hc),
                           Smoking=c(SM=col_sm,NSM=col_nsm)),
    cluster_cols=FALSE, show_colnames=FALSE, fontsize_row=7,
    color=colorRampPalette(c("white","#FEE08B","#D73027"))(50),
    main="Candidate Peptides: log2(EF) by Disease x Smoking")
  dev.off()
}

# --- 图7: Top基因多肽段热图（QTRT1, RGS6等）---
cat("  图7: 重点基因表位热图...\n")
top_genes <- gene_agg %>% filter(multi_hit) %>% pull(GeneName)
for (gn in top_genes) {
  gene_peps <- candidates %>% filter(GeneName == gn) %>% pull(Peptide)
  if (length(gene_peps) < 2) next
  hm_g <- ef_log2[gene_peps, ]
  rownames(hm_g) <- pep_to_id[gene_peps]
  co <- order(design_df$Disease_binary, decreasing=TRUE, method="radix")
  pdf(file.path(OUTPUT_DIR, paste0("fig07_gene_", gn, "_heatmap.pdf")),
      width=12, height=max(3, length(gene_peps)*0.8))
  pheatmap(hm_g[, co], annotation_col=col_ann,
    annotation_colors=list(Disease=c(COPD=col_copd,HC=col_hc),Smoking=c(SM=col_sm,NSM=col_nsm)),
    cluster_cols=FALSE, show_colnames=FALSE, fontsize_row=10,
    color=colorRampPalette(c("white","#FEE08B","#D73027"))(50),
    main=paste0(gn, " - Multi-epitope Heatmap"))
  dev.off()
}

# --- 图8: 吸烟亚组OR森林图 ---
cat("  图8: Smoking OR森林图...\n")
if (nrow(interact_res) > 0) {
  ir_plot <- interact_res %>%
    left_join(combined %>% select(Peptide,Peptide_ID,GeneName), by="Peptide") %>%
    filter(!is.na(or_sm) & !is.na(or_nsm)) %>%
    mutate(label = paste0(GeneName, " (", Peptide_ID, ")")) %>%
    arrange(or_sm)
  ir_long <- ir_plot %>%
    pivot_longer(cols=c(or_sm, or_nsm), names_to="Subgroup", values_to="OR") %>%
    mutate(Subgroup = ifelse(Subgroup=="or_sm", "Smokers", "Non-smokers"),
           OR_log = log2(pmax(OR, 0.01)))
  p8 <- ggplot(ir_long, aes(OR_log, reorder(label, OR_log), color=Subgroup)) +
    geom_point(size=2) + geom_vline(xintercept=0, linetype="dashed") +
    scale_color_manual(values=c(Smokers=col_sm, `Non-smokers`=col_nsm)) +
    labs(title="Smoking Subgroup Odds Ratios (All 92 Candidates)", x="log2(OR)", y="") +
    theme_minimal(base_size=10)
  ggsave(file.path(OUTPUT_DIR, "fig08_smoking_forest.pdf"), p8,
         width=10, height=max(5, nrow(ir_plot)*0.3))
}

# --- 图06b/06c + 图08b/08c: 32条Panel和11条精选的热图+森林图 ---
# 需要panel和panel_final（11条）已定义（Section 12和后续精选步骤）
# 如果尚未定义panel_peps/panel_final，这些图会在Section 15之后的修复段落中生成

# 辅助函数: 生成热图
make_panel_heatmap <- function(pep_list, filename, title_str, fontsize=9) {
  hm_data <- ef_log2[pep_list, ]
  rownames(hm_data) <- paste0(pep_to_gene[pep_list], " (", pep_to_id[pep_list], ")")
  co <- order(design_df$Disease_binary, design_df$Smoking_binary,
              decreasing=TRUE, method="radix")
  col_ann <- data.frame(
    Disease = ifelse(design_df$Disease_binary[co]==1, "COPD", "HC"),
    Smoking = ifelse(design_df$Smoking_binary[co]==1, "SM", "NSM"),
    row.names = sample_ids[co])
  hm_cap <- pmin(hm_data[, co], quantile(hm_data[hm_data>0], 0.95, na.rm=TRUE))
  pdf(file.path(OUTPUT_DIR, filename), width=12, height=max(4, length(pep_list)*0.35))
  pheatmap(hm_cap, annotation_col=col_ann,
           annotation_colors=list(Disease=c(COPD=col_copd, HC=col_hc),
                                  Smoking=c(SM=col_sm, NSM=col_nsm)),
           cluster_cols=FALSE, show_colnames=FALSE, fontsize_row=fontsize,
           color=colorRampPalette(c("white","#FEE08B","#D73027"))(50),
           main=title_str)
  dev.off()
}

# 辅助函数: 生成森林图
make_panel_forest <- function(pep_list, filename, title_str) {
  ir_sub <- interact_res %>%
    filter(Peptide %in% pep_list) %>%
    left_join(combined %>% select(Peptide, Peptide_ID, GeneName), by="Peptide") %>%
    filter(!is.na(or_sm) & !is.na(or_nsm)) %>%
    mutate(label = paste0(GeneName, " (", Peptide_ID, ")")) %>%
    arrange(or_sm)
  if (nrow(ir_sub) == 0) return(invisible(NULL))
  ir_long <- ir_sub %>%
    pivot_longer(cols=c(or_sm, or_nsm), names_to="Subgroup", values_to="OR") %>%
    mutate(Subgroup = ifelse(Subgroup=="or_sm", "Smokers", "Non-smokers"),
           OR_log = log2(pmax(OR, 0.01)))
  p <- ggplot(ir_long, aes(OR_log, reorder(label, OR_log), color=Subgroup)) +
    geom_point(size=2.5) + geom_vline(xintercept=0, linetype="dashed") +
    scale_color_manual(values=c(Smokers=col_sm, `Non-smokers`=col_nsm)) +
    labs(title=title_str, x="log2(OR)", y="") +
    theme_minimal(base_size=11)
  ggsave(file.path(OUTPUT_DIR, filename), p,
         width=9, height=max(4, nrow(ir_sub)*0.35))
}

# 32条Panel
cat("  图06b/08b: 32-peptide panel...\n")
make_panel_heatmap(panel_peps,
                   "fig06b_panel32_heatmap.pdf",
                   "ELISA Panel (32 Peptides): log2(EF) by Disease x Smoking")
make_panel_forest(panel_peps,
                  "fig08b_panel32_smoking_forest.pdf",
                  "Smoking Subgroup Odds Ratios (32-Peptide Panel)")

# --- 图9: 多分类器AUC箱式图 ---
cat("  图9: 分类器AUC对比...\n")
p9 <- ggplot(classifier_aucs, aes(Classifier, AUC, fill=Classifier)) +
  geom_boxplot(outlier.size=0.5) +
  scale_fill_manual(values=c(LASSO="#4393C3", XGBoost="#D6604D", RandomForest="#66C2A5")) +
  labs(title="Classifier AUC Comparison (Peptides Only, 5-fold 10-repeat CV)", y="AUC") +
  theme_minimal(base_size=12) + theme(legend.position="none")
ggsave(file.path(OUTPUT_DIR, "fig09_classifier_comparison.pdf"), p9, width=6, height=5)

# --- 图10: SHAP summary plot ---
cat("  图10: SHAP summary...\n")
pdf(file.path(OUTPUT_DIR, "fig10_shap_summary.pdf"), width=10, height=8)
shap_long <- shap.prep(shap_contrib = shap_values$shap_score, X_train = X_cand)
shap.plot.summary(shap_long)
dev.off()

# --- 图11: SHAP dependence (top 5) ---
cat("  图11: SHAP dependence...\n")
shap_long <- shap.prep(shap_contrib = shap_values$shap_score, X_train = X_cand)
top5_shap <- shap_imp$Peptide[1:min(5, nrow(shap_imp))]

for (sp in top5_shap) {
  gn <- pep_to_gene[sp]; pid <- pep_to_id[sp]
  p <- shap.plot.dependence(shap_long, x = sp, color_feature = "auto",
                            smooth = FALSE, jitter_width = 0.1, alpha = 0.7) +
    labs(title = paste0("SHAP: ", gn, " (", pid, ")"))
  ggsave(file.path(OUTPUT_DIR, paste0("fig11_shap_dep_", gsub("#","",pid), ".pdf")),
         p, width = 7, height = 5)
}
cat("  图11完成\n")

# --- 图12: WGCNA树状图 ---
cat("  图12: WGCNA树状图...\n")
pdf(file.path(OUTPUT_DIR, "fig12_wgcna_dendrogram.pdf"), width=12, height=6)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                     "Module", dendroLabels=FALSE, hang=0.03,
                     addGuide=TRUE, guideHang=0.05,
                     main="WGCNA Peptide Dendrogram")
dev.off()

# --- 图13: 模块-疾病关联热图 ---
cat("  图13: 模块-特征热图...\n")
textMatrix <- paste0(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitPvalue, 1), ")")
dim(textMatrix) <- dim(moduleTraitCor)
pdf(file.path(OUTPUT_DIR, "fig13_module_trait_heatmap.pdf"), width=8, height=6)
par(mar=c(6,8,3,3))
labeledHeatmap(Matrix=moduleTraitCor, xLabels=colnames(traits),
               yLabels=rownames(moduleTraitCor),
               ySymbols=rownames(moduleTraitCor),
               colorLabels=FALSE, colors=blueWhiteRed(50),
               textMatrix=textMatrix, setStdMargins=FALSE,
               cex.text=0.7, zlim=c(-1,1),
               main="Module-Trait Relationships")
dev.off()

# --- 图14: 最终组合ROC曲线（4组叠加）---
cat("  图14: ROC曲线...\n")
# 各模型全数据ROC
roc1 <- roc(labels, predict(cv.glmnet(X_cov, labels, family="binomial", alpha=1, nfolds=10),
            X_cov, s="lambda.min", type="response")[,1], quiet=TRUE)
roc2 <- roc(labels, predict(cv.glmnet(X_c6, labels, family="binomial", alpha=1, nfolds=10),
            X_c6, s="lambda.min", type="response")[,1], quiet=TRUE)
roc3 <- roc(labels, as.numeric(pred_panel), quiet=TRUE)
roc4 <- roc(labels, predict(cv.glmnet(X_full, labels, family="binomial", alpha=1, nfolds=10),
            X_full, s="lambda.min", type="response")[,1], quiet=TRUE)

pdf(file.path(OUTPUT_DIR, "fig14_panel_ROC.pdf"), width=7, height=7)
plot(roc1, col="grey60", lwd=1.5, main="ELISA Panel ROC Comparison")
plot(roc2, col="#E8A838", lwd=2, add=TRUE)
plot(roc3, col="#D6604D", lwd=2.5, add=TRUE)
plot(roc4, col="#2166AC", lwd=1.5, lty=2, add=TRUE)
legend("bottomright", legend=c(
  sprintf("Covariates Only AUC=%.3f", auc(roc1)),
  sprintf("Client 6 Peptides AUC=%.3f", auc(roc2)),
  sprintf("%d Peptides AUC=%.3f", nrow(panel), auc(roc3)),
  sprintf("%d Peptides+Cov AUC=%.3f", nrow(panel), auc(roc4))
), col=c("grey60","#E8A838","#D6604D","#2166AC"),
  lwd=c(1.5,2,2.5,1.5), lty=c(1,1,1,2), cex=0.9)
dev.off()

# --- 图15: 混淆矩阵 ---
cat("  图15: 混淆矩阵...\n")
pred_class <- ifelse(as.numeric(pred_panel) >= best_pt$threshold, 1, 0)
cm <- table(Predicted=pred_class, Actual=labels)
cm_df <- as.data.frame(cm)
cm_df$Predicted <- factor(cm_df$Predicted, levels=c(1,0), labels=c("COPD","HC"))
cm_df$Actual <- factor(cm_df$Actual, levels=c(1,0), labels=c("COPD","HC"))
p15 <- ggplot(cm_df, aes(Actual, Predicted, fill=Freq)) +
  geom_tile() + geom_text(aes(label=Freq), size=8) +
  scale_fill_gradient(low="white", high="#D6604D") +
  labs(title=sprintf("Confusion Matrix (%d Peptides, Sens=%.1f%%, Spec=%.1f%%)",
       nrow(panel), best_pt$sensitivity*100, best_pt$specificity*100)) +
  theme_minimal(base_size=13) + theme(legend.position="none")
ggsave(file.path(OUTPUT_DIR, "fig15_confusion_matrix.pdf"), p15, width=5, height=5)

# --- 图16: AUC增量图 ---
cat("  图16: AUC增量图...\n")
auc_df <- data.frame(
  Model = factor(c("Covariates Only","Client 6 Pep","Full Panel","Full Panel+Cov"),
                 levels=c("Covariates Only","Client 6 Pep","Full Panel","Full Panel+Cov")),
  AUC = c(a1[1], a2[1], a3[1], a4[1]),
  SD = c(a1[2], a2[2], a3[2], a4[2])
)
p16 <- ggplot(auc_df, aes(Model, AUC, fill=Model)) +
  geom_col(width=0.6) +
  geom_errorbar(aes(ymin=AUC-SD, ymax=pmin(AUC+SD, 1)), width=0.2) +
  geom_text(aes(label=sprintf("%.3f", AUC)), vjust=-0.5, size=4) +
  scale_fill_manual(values=c("grey60","#E8A838","#D6604D","#2166AC")) +
  ylim(0, 1.1) +
  labs(title="AUC Comparison: Incremental Diagnostic Value of Peptide Panel", y="LASSO CV AUC") +
  theme_minimal(base_size=12) + theme(legend.position="none")
ggsave(file.path(OUTPUT_DIR, "fig16_AUC_increment.pdf"), p16, width=7, height=5)

cat("  可视化完成（16个PDF）。\n\n")


# ==============================================================================
# SECTION 15: 保存与总结
# ==============================================================================

cat("============================================================\n")
cat("分析完成\n")
cat("============================================================\n\n")

cat("=== 差异分析 ===\n")
cat(sprintf("  筛选后肽段: %d (≥10%%阳性率)\n", n_filtered))
cat(sprintf("  Wilcoxon FDR<0.05: %d\n", sum(results$wilcox_fdr<0.05, na.rm=TRUE)))
cat(sprintf("  Fisher FDR<0.05: %d\n", sum(results$fisher_fdr<0.05, na.rm=TRUE)))
cat(sprintf("  候选: Gold=%d Silver=%d Bronze=%d 总=%d\n",
    sum(combined$gold), sum(combined$silver), sum(combined$bronze), sum(combined$candidate)))

cat("\n=== 分类器（纯肽段）===\n")
cat(sprintf("  LASSO: %.3f ± %.3f\n", mean(auc_lasso), sd(auc_lasso)))
cat(sprintf("  XGBoost: %.3f ± %.3f\n", mean(auc_xgb), sd(auc_xgb)))
cat(sprintf("  RandomForest: %.3f ± %.3f\n", mean(auc_rf), sd(auc_rf)))

cat("\n=== 最终组合 ===\n")
cat(sprintf("  肽段数: %d\n", nrow(panel)))
cat(sprintf("  纯肽段AUC: %.3f ± %.3f\n", a3[1], a3[2]))
cat(sprintf("  客户6条AUC: %.3f ± %.3f\n", a2[1], a2[2]))

cat("\n=== 输出文件 ===\n")
cat("  ELISA_optimal_panel.csv       — 最终组合\n")
cat("  differential_results_all.csv  — Wilcoxon+Fisher全部结果\n")
cat("  interaction_results.csv       — 吸烟修饰效应\n")
cat("  gene_aggregation.csv          — 基因水平聚合\n")
cat("  SHAP_importance.csv           — SHAP特征重要性\n")
cat("  classifier_AUCs.csv           — 分类器AUC\n")
cat("  AUC_comparison.csv            — 4组AUC对比\n")
cat("  fig01-fig16 (16个PDF)         — 全流程可视化\n")

#save.image(file.path(OUTPUT_DIR, "PhIPseq_EF_v3.RData"))
cat(sprintf("\n工作空间: %s\n", file.path(OUTPUT_DIR, "PhIPseq_EF_v3.RData")))
cat(sprintf("完成时间: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

# 快速看一下最终panel的完整信息
panel %>% select(Rank, Peptide_ID, GeneName, COPD_pos_rate, HC_pos_rate,
                 wilcox_p, confidence, Selection, is_multi_gene, biomarker_type) %>%
  as.data.frame() %>% print()
#write.csv(panel, file.path(OUTPUT_DIR, "ELISA_optimal_panel.csv"),
#          row.names=FALSE, fileEncoding="UTF-8")
# ============================================================
# 修复SHAP图标签：将56aa序列替换为 GeneName(#PeptideID) 
# ============================================================

# 创建序列→标签的映射
pep_label <- setNames(
  paste0(pep_to_gene[cand_peps], " (", pep_to_id[cand_peps], ")"),
  cand_peps
)

# 替换X_cand的列名
X_cand_labeled <- X_cand
colnames(X_cand_labeled) <- pep_label[colnames(X_cand)]

# 替换shap_values的列名
shap_labeled <- shap_values
n_shap_cols <- ncol(shap_labeled$shap_score)
if (n_shap_cols == length(cand_peps)) {
  colnames(shap_labeled$shap_score) <- pep_label[cand_peps]
} else if (n_shap_cols == length(cand_peps) + 1) {
  colnames(shap_labeled$shap_score) <- c(pep_label[cand_peps], "BIAS")
} else {
  cat("列数不匹配:", n_shap_cols, "vs", length(cand_peps), "\n")
}

# --- 重做图10: SHAP summary ---
cat("重做图10...\n")
shap_long <- shap.prep(shap_contrib = shap_labeled$shap_score,
                       X_train = X_cand_labeled)
pdf(file.path(OUTPUT_DIR, "fig10_shap_summary.pdf"), width=10, height=8)
shap.plot.summary(shap_long)
dev.off()

# --- 重做图11: SHAP dependence (top5) ---
cat("重做图11...\n")
top5_labels <- pep_label[shap_imp$Peptide[1:min(5, nrow(shap_imp))]]

for (lab in top5_labels) {
  pid_clean <- gsub("[#()]", "", regmatches(lab, regexpr("#[0-9]+", lab)))
  p <- shap.plot.dependence(shap_long, x = lab,
                            color_feature = "auto",
                            smooth = FALSE, jitter_width = 0.1, alpha = 0.7) +
    labs(title = paste0("SHAP Dependence: ", lab))
  ggsave(file.path(OUTPUT_DIR, paste0("fig11_shap_dep_", pid_clean, ".pdf")),
         p, width = 7, height = 5)
}

# --- 重做图06: 候选热图（用GeneName标签）---
cat("重做图06...\n")
hm_data <- ef_log2[cand_peps, ]
rownames(hm_data) <- pep_label[cand_peps]
co <- order(design_df$Disease_binary, design_df$Smoking_binary,
            decreasing=TRUE, method="radix")
col_ann <- data.frame(
  Disease = ifelse(design_df$Disease_binary[co]==1, "COPD", "HC"),
  Smoking = ifelse(design_df$Smoking_binary[co]==1, "SM", "NSM"),
  row.names = sample_ids[co])
hm_cap <- pmin(hm_data[, co], quantile(hm_data[hm_data>0], 0.95, na.rm=TRUE))

pdf(file.path(OUTPUT_DIR, "fig06_candidate_heatmap.pdf"),
    width=14, height=max(8, n_cand*0.25))
pheatmap(hm_cap, annotation_col=col_ann,
         annotation_colors=list(Disease=c(COPD="#D6604D",HC="#4393C3"),
                                Smoking=c(SM="#FDB863",NSM="#B2ABD2")),
         cluster_cols=FALSE, show_colnames=FALSE, fontsize_row=7,
         color=colorRampPalette(c("white","#FEE08B","#D73027"))(50),
         main="Candidate Peptides: log2(EF) by Disease x Smoking")
dev.off()

# --- 重做图07: 重点基因热图 ---
cat("重做图07...\n")
top_genes <- gene_agg %>% filter(multi_hit) %>% pull(GeneName)
for (gn in top_genes) {
  gene_peps <- candidates %>% filter(GeneName == gn) %>% pull(Peptide)
  if (length(gene_peps) < 2) next
  hm_g <- ef_log2[gene_peps, ]
  rownames(hm_g) <- pep_label[gene_peps]
  co <- order(design_df$Disease_binary, decreasing=TRUE, method="radix")
  
  pdf(file.path(OUTPUT_DIR, paste0("fig07_gene_", gn, "_heatmap.pdf")),
      width=12, height=max(3, length(gene_peps)*0.8))
  pheatmap(hm_g[, co], annotation_col=col_ann,
           annotation_colors=list(Disease=c(COPD="#D6604D",HC="#4393C3"),
                                  Smoking=c(SM="#FDB863",NSM="#B2ABD2")),
           cluster_cols=FALSE, show_colnames=FALSE, fontsize_row=10,
           color=colorRampPalette(c("white","#FEE08B","#D73027"))(50),
           main=paste0(gn, " - Multi-epitope Heatmap"))
  dev.off()
}

cat("图标签修复完成。\n")
# --- 修复fig06: 只显示top 40候选（按wilcox_p排序）---
cat("修复fig06...\n")
top40 <- candidates %>% arrange(wilcox_p) %>% head(40) %>% pull(Peptide)
hm_data <- ef_log2[top40, ]
rownames(hm_data) <- pep_label[top40]
co <- order(design_df$Disease_binary, design_df$Smoking_binary,
            decreasing=TRUE, method="radix")
col_ann <- data.frame(
  Disease = ifelse(design_df$Disease_binary[co]==1, "COPD", "HC"),
  Smoking = ifelse(design_df$Smoking_binary[co]==1, "SM", "NSM"),
  row.names = sample_ids[co])
hm_cap <- pmin(hm_data[, co], quantile(hm_data[hm_data>0], 0.95, na.rm=TRUE))

pdf(file.path(OUTPUT_DIR, "fig06_candidate_heatmap.pdf"), width=14, height=12)
pheatmap(hm_cap, annotation_col=col_ann,
         annotation_colors=list(Disease=c(COPD="#D6604D",HC="#4393C3"),
                                Smoking=c(SM="#FDB863",NSM="#B2ABD2")),
         cluster_cols=FALSE, show_colnames=FALSE, fontsize_row=8,
         color=colorRampPalette(c("white","#FEE08B","#D73027"))(50),
         main="Top 40 Candidate Peptides: log2(EF)")
dev.off()

# --- 修复fig10: 只显示SHAP top 20 ---
cat("修复fig10...\n")
top20_labels <- pep_label[shap_imp$Peptide[1:20]]
shap_top20 <- shap_long %>% filter(variable %in% top20_labels)

pdf(file.path(OUTPUT_DIR, "fig10_shap_summary.pdf"), width=10, height=8)
shap.plot.summary(shap_top20)
dev.off()

# --- 修复fig11: 确认标签已替换 ---
cat("修复fig11...\n")
top5_labels <- pep_label[shap_imp$Peptide[1:5]]
for (lab in top5_labels) {
  pid_clean <- gsub("[#() ]", "", regmatches(lab, regexpr("#[0-9]+", lab)))
  p <- shap.plot.dependence(shap_long, x = lab,
                            color_feature = "auto",
                            smooth = FALSE, jitter_width = 0.1, alpha = 0.7) +
    labs(title = lab, x = lab)
  ggsave(file.path(OUTPUT_DIR, paste0("fig11_shap_dep_", pid_clean, ".pdf")),
         p, width = 7, height = 5)
}

cat("修复完成。\n")
cat("重做fig06...\n")
top30 <- candidates %>% arrange(wilcox_p) %>% head(30) %>% pull(Peptide)
hm_data <- ef_log2[top30, ]
rownames(hm_data) <- pep_label[top30]
co <- order(design_df$Disease_binary, design_df$Smoking_binary,
            decreasing=TRUE, method="radix")
hm_cap <- pmin(hm_data[, co], quantile(hm_data[hm_data>0], 0.95, na.rm=TRUE))

pdf(file.path(OUTPUT_DIR, "fig06_candidate_heatmap.pdf"), width=12, height=10)
pheatmap(hm_cap, annotation_col=col_ann,
         annotation_colors=list(Disease=c(COPD="#D6604D",HC="#4393C3"),
                                Smoking=c(SM="#FDB863",NSM="#B2ABD2")),
         cluster_cols=FALSE, show_colnames=FALSE, fontsize_row=9,
         color=colorRampPalette(c("white","#FEE08B","#D73027"))(50),
         main="Top 30 Candidate Peptides: log2(EF)")
dev.off()
cat("完成。文件大小:", file.info(file.path(OUTPUT_DIR, "fig06_candidate_heatmap.pdf"))$size, "bytes\n")
# 关闭所有打开的PDF设备
graphics.off()
pdf(file.path(OUTPUT_DIR, "fig06b_candidate_heatmap.pdf"), width=12, height=10)
pheatmap(hm_cap, annotation_col=col_ann,
         annotation_colors=list(Disease=c(COPD="#D6604D",HC="#4393C3"),
                                Smoking=c(SM="#FDB863",NSM="#B2ABD2")),
         cluster_cols=FALSE, show_colnames=FALSE, fontsize_row=9,
         color=colorRampPalette(c("white","#FEE08B","#D73027"))(50),
         main="Top 30 Candidate Peptides: log2(EF)")
dev.off()
# 哪些panel肽段在LASSO中被选中（非零系数）？
fit_final <- cv.glmnet(t(ef_log2[panel_peps, ]), labels, family="binomial", alpha=1, nfolds=10)
lasso_coefs <- coef(fit_final, s="lambda.min")
lasso_nonzero <- rownames(lasso_coefs)[which(lasso_coefs[,1] != 0)]
lasso_nonzero <- lasso_nonzero[lasso_nonzero != "(Intercept)"]

# 哪些panel肽段SHAP > 0？
shap_nonzero <- shap_imp %>% filter(mean_abs_shap > 0) %>% pull(Peptide)

# 交叉：panel中三种方法的支持度
panel_support <- panel %>%
  mutate(
    in_lasso = Peptide %in% lasso_nonzero,
    in_shap = Peptide %in% shap_nonzero,
    n_support = (Selection == "客户已验证") * 3 +  # 客户强制3分
      in_lasso + (Peptide %in% shap_nonzero) + 
      (confidence %in% c("Gold","Silver")) + high_positivity
  )

cat("=== Panel肽段支持度 ===\n")
print(as.data.frame(panel_support %>% 
                      select(Rank, Peptide_ID, GeneName, COPD_pos_rate, confidence, 
                             Selection, in_lasso, in_shap, n_support) %>%
                      arrange(desc(n_support))))
# 精选panel：客户6条 + 被LASSO或SHAP支持的肽段
panel_refined <- panel_support %>%
  filter(Selection == "客户已验证" | in_lasso | in_shap) %>%
  arrange(desc(n_support))

cat("精选后:", nrow(panel_refined), "条\n")
print(as.data.frame(panel_refined %>% 
                      select(Rank, Peptide_ID, GeneName, COPD_pos_rate, confidence, 
                             Selection, in_lasso, in_shap, n_support)))

# 最终精选: n_support >= 2
panel_final <- panel_support %>%
  filter(n_support >= 2) %>%
  arrange(desc(n_support)) %>%
  mutate(Final_Rank = row_number())

cat("n_support >= 2:", nrow(panel_final), "条\n")
write.csv(panel_final, file.path(OUTPUT_DIR, "ELISA_panel_final_11.csv"),
          row.names=FALSE, fileEncoding="UTF-8")

# --- 图06c/08c: 11条精选Panel热图+森林图 ---
cat("  图06c/08c: 11-peptide refined panel...\n")
panel_final_peps <- panel_final$Peptide

make_panel_heatmap(panel_final_peps,
                   "fig06c_panel11_heatmap.pdf",
                   "Refined ELISA Panel (11 Peptides): log2(EF) by Disease x Smoking",
                   fontsize=11)
make_panel_forest(panel_final_peps,
                  "fig08c_panel11_smoking_forest.pdf",
                  "Smoking Subgroup Odds Ratios (11-Peptide Refined Panel)")

cat("Panel热图+森林图完成。\n")
save.image(file.path(OUTPUT_DIR, "PhIPseq_EF_v3.RData"))
