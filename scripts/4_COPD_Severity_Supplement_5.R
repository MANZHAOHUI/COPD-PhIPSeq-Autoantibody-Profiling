################################################################################
#
#  PhIP-Seq COPD严重程度分级 — 补充分析 (Stage 3 Supplement v3)
#  Intra-COPD Severity: Positivity Trend + WGCNA + mRMR + Clinical Integration
#
#  项目编号: LCKY-2024-035
#  作者: Zhaohui (Marvin) Man
#  日期: 2026年3月
#
#  前置条件:
#    必须先运行 COPD_Severity_Final.R，生成:
#      - results_severity/COPD_Severity_Final.RData
#
#  定位: Stage 1 → Stage 2 → Stage 3核心 → 本脚本(Stage 3补充)
#    Stage 1: COPD vs HC biomarker discovery
#      Wilcoxon(连续EF) + Fisher(阳性率) → 双检验Gold/Silver/Bronze
#      → WGCNA模块 → mRMR非冗余选择 → ELISA panel → LASSO/XGBoost/RF + SHAP
#    Stage 2: Clinical Integration (COPD vs HC)
#      M1-M5 × 3分类器(LASSO/XGBoost/RF) → LASSO系数 + SHAP双方法consensus
#    Stage 3核心: Severity分级 (Mild/Moderate/Severe)
#      edgeR GLM(连续EF) → PERMANOVA → CLM → KW/JT → XGBoost/LASSO
#      ★ 缺少: 阳性率维度检验, WGCNA, mRMR, CBC联合, SHAP
#    本脚本: 补全上述缺失，与Stage 1/2方法学对齐
#
#  分析架构（13个Section）:
#    Sec 0:    配置 + 加载Stage 3 RData + 生化数据
#    --- 补全Stage 1/2缺失的分析链 ---
#    Sec 1:    阳性率趋势检验 (Cochran-Armitage) → 与edgeR交集 → 双检验候选
#    Sec 2:    WGCNA共富集网络 (edgeR显著肽段, 识别severity-associated模块)
#    Sec 3:    mRMR非冗余特征选择 (从双检验候选中精选)
#    --- CBC × PhIP-Seq平行预测对比 (复制Stage 2 M1-M4框架) ---
#    Sec 4:    生化数据整合 + 12项核心指标
#    Sec 5:    单变量扫描 (42项CBC/生化 × severity)
#    Sec 6:    M1-M4特征矩阵构建
#    Sec 7:    M1-M4 × LASSO + XGBoost (5折10重复CV)
#    Sec 8:    LASSO系数 + XGBoost SHAP 双方法 feature importance
#    Sec 9:    LASSO-SHAP consensus + 临床-肽段相关性
#    --- 可视化与总结 ---
#    Sec 10:   可视化 (13张图)
#    Sec 11:   Top候选肽段生物学解释 (免疫激活-转折-耗竭模型)
#    Sec 12:   总结与保存
#
#  因果框架:
#    协变量(混杂): Age, Sex, Smoking → 作为协变量调整
#    平行预测变量: CBC/生化 → COPD的结果/中间变量, 不作为协变量
#    核心问题: 自身抗体是否提供超越CBC的独立severity信息?
#
#  参考文献:
#    [1]  Robinson MD et al. Bioinformatics 2010;26(1):139-40. → edgeR
#    [2]  Langfelder P, Horvath S. BMC Bioinformatics 2008;9:559. → WGCNA
#    [3]  De Jay N et al. Bioinformatics 2013;29(18):2365-68. → mRMR
#    [4]  Chen T, Guestrin C. KDD 2016:785-94. → XGBoost
#    [5]  Friedman J et al. J Stat Softw 2010;33(1):1-22. → glmnet
#    [6]  Lundberg SM, Lee SI. NeurIPS 2017. → SHAP
#    [7]  Benjamini Y, Hochberg Y. J R Stat Soc B 1995;57(1):289-300. → FDR
#    [8]  Armitage P. Biometrics 1955;11(3):375-86. → Cochran-Armitage趋势检验
#    [9]  Andreu-Sanchez S et al. Immunity 2023;56(6):1376-92. → WGCNA on PhIP-Seq
#    [10] Vazquez SE et al. eLife 2022;11:e78550. → PhIP-Seq classifier
#    [11] Feghali-Bostwick CA et al. Am J Respir Crit Care Med 2008;177:156-63.
#         → COPD自身抗体, IgG沉积
#    [12] Packard TA et al. Immunol Res 2013;55(1-3):48-57.
#         → COPD自身抗体谱与表型相关
#    [13] 广州呼吸所. Ann Transl Med 2020. → 痰/血清自身抗体分离
#    [14] Liang X et al. Respir Res 2022. → Breg耗竭与COPD severity
#    [15] Kalathil SG et al. Respir Res 2014;15:145. → PD-1+ T细胞耗竭
#
################################################################################


# ==============================================================================
# SECTION 0: 配置与数据加载
# ==============================================================================

cat("============================================================\n")
cat("PhIP-Seq COPD Severity Supplement v3\n")
cat("============================================================\n\n")

# --- 0a: 用户配置 ---
STAGE3_RDATA   <- "results_severity/COPD_Severity_Final.RData"
BIOCHEM_PATH   <- file.path("data", "raw", "biochem_cbc.xlsx")
CASE_INFO_PATH <- file.path("data", "raw", "case_information.xlsx")

OUTPUT_DIR_S <- "results_severity_supplement"
if (!dir.exists(OUTPUT_DIR_S)) dir.create(OUTPUT_DIR_S, recursive = TRUE)

FDR_PRIMARY <- 0.10
FDR_STRICT  <- 0.05

# --- 0b: R包 ---
cat("Sec 0: Loading packages...\n")
cran_mirror <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN"
needed <- c("readxl", "zoo", "dplyr", "tidyr", "ggplot2", "ggrepel",
            "edgeR", "limma", "statmod", "glmnet", "xgboost", "caret", "pROC",
            "WGCNA", "mRMRe", "SHAPforxgboost",
            "pheatmap", "RColorBrewer", "gridExtra", "scales", "tidyverse")
missing <- needed[!sapply(needed, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) {
  bioc_pkgs <- intersect(missing, c("edgeR", "limma"))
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
allowWGCNAThreads(nThreads = 4)

# --- 0c: 加载Stage 3核心结果 ---
cat("  Loading Stage 3 RData...\n")
load(STAGE3_RDATA)

required_objs <- c("ef_filt", "ef_log2_filt", "binary_filt", "sev_df",
                    "res_overall", "consensus", "filtered_peps",
                    "pep_to_gene", "pep_to_id",
                    "idx_mild", "idx_moderate", "idx_severe",
                    "SEVERITY_LEVELS")
for (obj in required_objs) {
  if (!exists(obj)) stop(sprintf("Missing '%s' from Stage 3 RData.", obj))
}

FDR_PRIMARY <- 0.10; FDR_STRICT <- 0.05
copd_ids  <- rownames(sev_df)
n_samples <- nrow(sev_df)
n_peps    <- length(filtered_peps)

cat(sprintf("  %d samples (Mild=%d, Mod=%d, Sev=%d), %d filtered peptides\n",
            n_samples, length(idx_mild), length(idx_moderate), length(idx_severe), n_peps))

# --- 0d: 加载生化数据 ---
cat("  Loading biochemistry/CBC...\n")
biochem_raw <- readxl::read_excel(BIOCHEM_PATH)
biochem_raw[["组"]] <- zoo::na.locf(biochem_raw[["组"]], na.rm = FALSE)
biochem_copd <- biochem_raw[which(biochem_raw[["组"]] == "COPD组"), ]
biochem_copd[["序号"]] <- as.character(biochem_copd[["序号"]])

biochem_colmap <- c(
  "总胆红素（3.4-20.5）"="TBil", "尿素(3.1-9.5)"="BUN",
  "甘油三酯（0-1.7）"="TG", "丙氨酸氨基转移酶(9-50)"="ALT",
  "葡萄糖(3.9-6.1)"="Glucose", "肌酐(57-97)"="Creatinine",
  "天门冬氨酸氨基转移酶(15-40)"="AST", "总胆固醇（0-5.18）"="TC",
  "★总蛋白(65-85）"="TP", "白蛋白/球蛋白（1.2-2.4）"="AGRatio",
  "[晋HR]白蛋白（40-50）"="Albumin",
  "白细胞（3.5-9.5×10^9L）"="WBC", "红细胞（3.8-5.1×10^12L）"="RBC",
  "红细胞平均体积（82-100）"="MCV", "红细胞平均血红蛋白量（27-34）"="MCH",
  "红细胞平均血红蛋白浓度（316-354）"="MCHC", "红细胞压积（35-45）"="HCT",
  "血红蛋白（115-150）"="Hb", "血小板（125-350）"="PLT",
  "单核细胞比率（3-10）"="Mono_pct", "单核细胞数（0.1-0.6）"="Mono_abs",
  "红细胞分布宽度（39-53.9 fL）"="RDW_SD",
  "红细胞分布宽度变异系数（11.9-14.5 %）"="RDW_CV",
  "淋巴细胞比率（20-50 %）"="Lymph_pct",
  "淋巴细胞数（1.1-3.2×10^9L）"="Lymph_abs",
  "平均血小板体积（6.8-13.5 fL）"="MPV",
  "嗜碱细胞比率（0-1 %）"="Baso_pct",
  "嗜碱性粒细胞数（0-0.06×10^9L）"="Baso_abs",
  "嗜酸细胞比率（0.4-8.0 %）"="Eos_pct",
  "嗜酸性粒细胞数（0.02-0.52×10^9L）"="Eos_abs",
  "血小板平均宽度（10-18 fL）"="PDW",
  "血小板压积（0.11-0.28 %）"="PCT_platelet",
  "中性粒细胞比率（40-75 %）"="Neut_pct",
  "中性粒细胞数（1.8-6.3×10^9L）"="Neut_abs",
  "大血小板比率（19.1-47 %）"="PLCR"
)

biochem_df <- data.frame(SampleID = biochem_copd[["序号"]], stringsAsFactors = FALSE)
for (cn in names(biochem_colmap)) {
  if (cn %in% colnames(biochem_copd)) {
    biochem_df[[biochem_colmap[cn]]] <- as.numeric(biochem_copd[[cn]])
  }
}
biochem_df <- biochem_df[match(copd_ids, biochem_df$SampleID), ]
rownames(biochem_df) <- copd_ids
stopifnot(all(biochem_df$SampleID == copd_ids))

# 衍生炎症比值
biochem_df$NLR      <- biochem_df$Neut_abs / pmax(biochem_df$Lymph_abs, 0.01)
biochem_df$PLR      <- biochem_df$PLT / pmax(biochem_df$Lymph_abs, 0.01)
biochem_df$MLR      <- biochem_df$Mono_abs / pmax(biochem_df$Lymph_abs, 0.01)
biochem_df$Eos_Neut <- biochem_df$Eos_abs / pmax(biochem_df$Neut_abs, 0.01)

# 中位数填补
all_clin_cols <- setdiff(colnames(biochem_df), "SampleID")
for (col in all_clin_cols) {
  na_idx <- which(is.na(biochem_df[[col]]))
  if (length(na_idx) > 0) {
    biochem_df[[col]][na_idx] <- median(biochem_df[[col]], na.rm = TRUE)
    cat(sprintf("    %s: %d missing → imputed\n", col, length(na_idx)))
  }
}

# --- 0e: 共用工具 ---
col_severity <- c(Mild = "#4393C3", Moderate = "#FDB863", Severe = "#D6604D")
pattern_colors <- c(Linear_Down = "#2166AC", Linear_Up = "#B2182B",
                     Mild_High = "#4393C3", Moderate_High = "#FDB863",
                     Severe_High = "#D6604D", Other = "grey80")
save_both <- function(p, fn, w = 8, h = 6) {
  ggsave(file.path(OUTPUT_DIR_S, paste0(fn, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUTPUT_DIR_S, paste0(fn, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
}
pep_label <- setNames(paste0(pep_to_gene[filtered_peps], " (", pep_to_id[filtered_peps], ")"),
                       filtered_peps)
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

cat("Sec 0 complete.\n\n")


# ==============================================================================
# SECTION 1: 阳性率趋势检验 (Cochran-Armitage) [8]
#
# Stage 1用Fisher(二分类阳性率差异) + Wilcoxon(连续EF差异)双检验。
# Stage 3核心只有edgeR(连续EF)。本节补充阳性率维度:
# Cochran-Armitage趋势检验 — 有序分类的阳性率趋势 (Fisher的有序扩展)
# 然后与edgeR FDR<0.05取交集 → 双检验候选集
# ==============================================================================

cat("============================================================\n")
cat("Sec 1: Positivity rate trend test (Cochran-Armitage)...\n")
cat("============================================================\n\n")

# 三组阳性率
pos_mild <- rowSums(binary_filt[, idx_mild]) / length(idx_mild)
pos_mod  <- rowSums(binary_filt[, idx_moderate]) / length(idx_moderate)
pos_sev  <- rowSums(binary_filt[, idx_severe]) / length(idx_severe)

# Cochran-Armitage趋势检验
# 每条肽段: 3组 × 2(阳性/阴性)列联表, 检验有序趋势
ca_results <- data.frame(
  Peptide = filtered_peps,
  pos_Mild = pos_mild, pos_Mod = pos_mod, pos_Sev = pos_sev,
  CA_p = NA_real_,
  stringsAsFactors = FALSE
)

for (i in seq_along(filtered_peps)) {
  # 构建3×2表: [阳性数, 阴性数] × [Mild, Moderate, Severe]
  pos_counts <- c(sum(binary_filt[filtered_peps[i], idx_mild]),
                   sum(binary_filt[filtered_peps[i], idx_moderate]),
                   sum(binary_filt[filtered_peps[i], idx_severe]))
  neg_counts <- c(length(idx_mild), length(idx_moderate), length(idx_severe)) - pos_counts
  tab <- rbind(pos_counts, neg_counts)
  # prop.trend.test: 阳性数, 各组总数, 有序分数(1,2,3)
  ca_results$CA_p[i] <- tryCatch(
    prop.trend.test(pos_counts,
                     c(length(idx_mild), length(idx_moderate), length(idx_severe)),
                     score = c(1, 2, 3))$p.value,
    error = function(e) NA
  )
}
ca_results$CA_fdr <- p.adjust(ca_results$CA_p, "BH")

# 趋势方向
ca_results$trend_dir <- ifelse(ca_results$pos_Sev > ca_results$pos_Mild,
                                "Up_with_severity", "Down_with_severity")

n_ca_fdr05 <- sum(ca_results$CA_fdr < FDR_STRICT, na.rm = TRUE)
n_ca_fdr10 <- sum(ca_results$CA_fdr < FDR_PRIMARY, na.rm = TRUE)
n_ca_p05   <- sum(ca_results$CA_p < 0.05, na.rm = TRUE)
cat(sprintf("  Cochran-Armitage: FDR<0.05=%d, FDR<0.10=%d, p<0.05=%d\n",
            n_ca_fdr05, n_ca_fdr10, n_ca_p05))

# 与edgeR取交集 (对齐Stage 1双检验逻辑)
edger_sig_005 <- res_overall$Peptide[which(res_overall$FDR < FDR_STRICT)]
edger_sig_010 <- res_overall$Peptide[which(res_overall$FDR < FDR_PRIMARY)]
ca_sig_005    <- ca_results$Peptide[which(ca_results$CA_fdr < FDR_STRICT)]
ca_sig_010    <- ca_results$Peptide[which(ca_results$CA_fdr < FDR_PRIMARY)]
ca_sig_p05    <- ca_results$Peptide[which(ca_results$CA_p < 0.05)]

# 双检验候选 (对齐Stage 1的Gold/Silver/Bronze)
# Gold:   edgeR FDR<0.05 AND CA FDR<0.05
# Silver: edgeR FDR<0.05 AND CA nominal p<0.05 (FDR未通过但有名义信号)
# Bronze: edgeR FDR<0.05 only (CA无信号)
dual_gold   <- intersect(edger_sig_005, ca_sig_005)
dual_silver <- setdiff(intersect(edger_sig_005, ca_sig_p05), dual_gold)
dual_bronze <- setdiff(edger_sig_005, union(dual_gold, dual_silver))

dual_candidates <- union(dual_gold, union(dual_silver, dual_bronze))

cat(sprintf("\n  双检验候选 (edgeR ∩ Cochran-Armitage):\n"))
cat(sprintf("    Gold (both FDR<0.05):         %d\n", length(dual_gold)))
cat(sprintf("    Silver (edgeR FDR + CA p):    %d\n", length(dual_silver)))
cat(sprintf("    Bronze (edgeR FDR only):      %d\n", length(dual_bronze)))
cat(sprintf("    Total edgeR FDR<0.05:         %d\n", length(edger_sig_005)))

# CA功效评估
if (n_ca_fdr05 == 0) {
  cat("\n  ★ CA趋势检验FDR校正后无显著结果 (与Stage 3核心KW一致)\n")
  cat("    原因: n=50三组(10/13/27), 阳性率差异的非参数检验功效不足\n")
  cat("    edgeR(参数模型)功效远超CA(非参数趋势), 与Stage 3核心结论一致\n")
  cat("    Silver级候选 = edgeR FDR<0.05 ∩ CA名义p<0.05 仍有信号\n")
  cat(sprintf("    → Silver=%d条: 两种维度(EF值+阳性率)都有名义水平证据\n", length(dual_silver)))
}

# 保存
write.csv(ca_results %>% arrange(CA_p),
          file.path(OUTPUT_DIR_S, "cochran_armitage_results.csv"), row.names = FALSE)
cat("Sec 1 complete.\n\n")


# ==============================================================================
# SECTION 2: WGCNA共富集网络 [2,9]
#
# 对齐Stage 1 Sec 10: WGCNA识别肽段共现模块
# 输入: edgeR FDR<0.05显著肽段 (有信号的肽段)
# traits: Severity_num + 协变量
#
# ★ 小样本注意: n=50 vs ~928肽段, 样本/特征比~1:18
#   Stage 1: n=100 vs 92肽段 (比例1:0.92), 完全合理
#   本节: 结果标记为探索性, 模块划分可能不稳定
#   应对措施: 适配minModuleSize, 报告结果时注明局限性
# ==============================================================================

cat("============================================================\n")
cat("Sec 2: WGCNA co-enrichment network...\n")
cat("============================================================\n\n")

# 优先使用双检验候选集(更精简), 否则用edgeR FDR<0.05全集
if (length(dual_gold) >= 50) {
  wgcna_peps <- union(dual_gold, dual_silver)
  wgcna_source <- "dual-test Gold+Silver"
} else if (length(dual_silver) >= 50) {
  wgcna_peps <- dual_silver  # Gold=0时, Silver仍有意义
  wgcna_source <- "dual-test Silver (Gold=0, CA underpowered)"
} else {
  wgcna_peps <- edger_sig_005
  wgcna_source <- "edgeR FDR<0.05 (CA underpowered, fallback)"
}

wgcna_input <- t(ef_log2_filt[wgcna_peps, ])  # 50样本 × N肽段
cat(sprintf("  Input: %d samples × %d peptides (%s)\n",
            nrow(wgcna_input), ncol(wgcna_input), wgcna_source))
cat(sprintf("  ★ Sample/feature ratio: 1:%.1f (EXPLORATORY — interpret with caution)\n",
            ncol(wgcna_input) / nrow(wgcna_input)))

# 质量检查
gsg <- goodSamplesGenes(wgcna_input, verbose = 0)
if (!gsg$allOK) {
  wgcna_input <- wgcna_input[gsg$goodSamples, gsg$goodGenes]
  wgcna_peps <- colnames(wgcna_input)
  cat(sprintf("  After QC: %d samples × %d peptides\n", nrow(wgcna_input), ncol(wgcna_input)))
}

# 软阈值选择
sft <- pickSoftThreshold(wgcna_input, powerVector = 1:20, verbose = 0, networkType = "unsigned")
best_power <- sft$fitIndices$Power[which.max(-sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq)]
if (is.na(best_power) || best_power > 10) best_power <- 2
cat(sprintf("  Soft threshold power: %d\n", best_power))

# 网络构建 (适配小样本: minModuleSize根据肽段数调整)
adaptive_minMod <- ifelse(ncol(wgcna_input) < 200, 3, 5)
net <- blockwiseModules(wgcna_input, power = best_power, TOMType = "unsigned",
                         minModuleSize = adaptive_minMod, mergeCutHeight = 0.25,
                         numericLabels = TRUE, pamRespectsDendro = FALSE,
                         saveTOMs = FALSE, verbose = 0)

moduleLabels <- net$colors
moduleColors <- labels2colors(moduleLabels)
n_modules <- length(unique(moduleLabels)) - 1  # 减去grey/0
cat(sprintf("  Modules: %d (excl. grey)\n", n_modules))
print(table(moduleColors))

# 模块-severity关联
MEs <- net$MEs
traits <- data.frame(
  Severity = sev_df$Severity_num,
  Age = sev_df$Age_z, Sex = sev_df$Sex, Smoking = sev_df$Smoking
)
moduleTraitCor <- cor(MEs, traits, use = "p")
moduleTraitPval <- corPvalueStudent(moduleTraitCor, nrow(wgcna_input))

cat("\n  Severity-associated modules (p<0.1):\n")
sev_modules <- c()
for (i in 1:nrow(moduleTraitCor)) {
  if (!is.na(moduleTraitPval[i, "Severity"]) && moduleTraitPval[i, "Severity"] < 0.1) {
    cat(sprintf("    %s: r=%.3f, p=%.4f\n", rownames(moduleTraitCor)[i],
                moduleTraitCor[i, "Severity"], moduleTraitPval[i, "Severity"]))
    sev_modules <- c(sev_modules, rownames(moduleTraitCor)[i])
  }
}

# Hub肽段 (每模块kME最高的)
kME_all <- signedKME(wgcna_input, MEs)
hub_list <- data.frame()
for (mod in sort(unique(moduleLabels))) {
  if (mod == 0) next
  mod_peps_w <- wgcna_peps[moduleLabels == mod]
  me_col <- paste0("kME", mod)
  if (!me_col %in% colnames(kME_all)) next
  mk <- data.frame(Peptide = mod_peps_w, Module = mod,
                     Module_Color = labels2colors(mod),
                     kME = kME_all[mod_peps_w, me_col],
                     stringsAsFactors = FALSE) %>% arrange(desc(kME))
  hub_list <- rbind(hub_list, head(mk, 1))
}
hub_list$Peptide_ID <- pep_to_id[hub_list$Peptide]
hub_list$GeneName   <- pep_to_gene[hub_list$Peptide]

cat(sprintf("\n  Hub peptides: %d\n", nrow(hub_list)))
print(as.data.frame(hub_list %>% select(Module_Color, Peptide_ID, GeneName, kME)))

write.csv(hub_list, file.path(OUTPUT_DIR_S, "WGCNA_hub_peptides.csv"), row.names = FALSE)
cat("Sec 2 complete.\n\n")


# ==============================================================================
# SECTION 3: mRMR非冗余特征选择 [3]
#
# 对齐Stage 1 Sec 11: 从候选肽段中选非冗余子集
# 输入: edgeR FDR<0.05 ∩ CA p<0.05 的双检验候选 (或edgeR FDR<0.05全集)
# 目标变量: Severity_num (1/2/3)
# ==============================================================================

cat("============================================================\n")
cat("Sec 3: mRMR feature selection...\n")
cat("============================================================\n\n")

# mRMR输入: 与WGCNA一致，优先用双检验候选(Silver), 否则edgeR全集
# 逻辑: Stage 1的mRMR也是从双检验候选中选, 不是从全部差异肽段中选
if (length(dual_silver) >= 50) {
  mrmr_pep_input <- dual_silver
  mrmr_source <- "dual-test Silver"
} else {
  mrmr_pep_input <- edger_sig_005
  mrmr_source <- "edgeR FDR<0.05 (fallback)"
}
mrmr_data <- as.data.frame(t(ef_log2_filt[mrmr_pep_input, ]))
mrmr_data$Severity <- as.ordered(factor(sev_df$Severity_num))

cat(sprintf("  mRMR input: %d samples × %d peptides (%s) + target\n",
            nrow(mrmr_data), ncol(mrmr_data) - 1, mrmr_source))

mrmr_obj <- mRMR.data(data = mrmr_data)
mrmr_filter <- mRMR.classic(data = mrmr_obj, target_indices = ncol(mrmr_data),
                              feature_count = 30)
mrmr_idx <- as.integer(solutions(mrmr_filter)[[1]])
mrmr_peps <- colnames(mrmr_data)[mrmr_idx]
mrmr_peps <- mrmr_peps[mrmr_peps %in% filtered_peps]

cat(sprintf("  mRMR selected: %d non-redundant peptides\n", length(mrmr_peps)))

mrmr_info <- data.frame(
  Peptide = mrmr_peps, mRMR_rank = seq_along(mrmr_peps),
  Peptide_ID = pep_to_id[mrmr_peps], GeneName = pep_to_gene[mrmr_peps],
  stringsAsFactors = FALSE
)
# 标注是否同时在双检验候选和WGCNA hub中
mrmr_info$in_dual_gold   <- mrmr_peps %in% dual_gold
mrmr_info$in_wgcna_hub   <- mrmr_peps %in% hub_list$Peptide
mrmr_info$pattern <- consensus$pattern[match(mrmr_peps, consensus$Peptide)]

cat("  mRMR top 15:\n")
print(as.data.frame(head(mrmr_info, 15)))

write.csv(mrmr_info, file.path(OUTPUT_DIR_S, "mRMR_selected_peptides.csv"), row.names = FALSE)
cat("Sec 3 complete.\n\n")


# ==============================================================================
# SECTION 4: 全部CBC/生化指标 (对齐Stage 2: 不预筛选)
# ==============================================================================

cat("Sec 4: All clinical indicators (aligned with Stage 2)...\n")

# all_clin_cols已在Sec 0定义 (39项: 35原始 + NLR/PLR/MLR/Eos_Neut)
clin_all_scaled <- scale(as.matrix(biochem_df[, all_clin_cols]))

cat(sprintf("  Clinical features: %d (no pre-selection)\n", length(all_clin_cols)))
cat("Sec 4 complete.\n\n")


# ==============================================================================
# SECTION 5: 单变量扫描 (39项 × severity)
# ==============================================================================

cat("Sec 5: Univariate clinical-severity scan...\n")

univar <- do.call(rbind, lapply(all_clin_cols, function(col) {
  x <- biochem_df[[col]]
  kw <- tryCatch(kruskal.test(x ~ sev_df$Severity), error = function(e) list(p.value = NA))
  sp <- tryCatch(cor.test(x, sev_df$Severity_num, method = "spearman", exact = FALSE),
                  error = function(e) list(estimate = NA, p.value = NA))
  data.frame(Indicator = col, KW_p = kw$p.value,
             Sp_rho = as.numeric(sp$estimate), Sp_p = sp$p.value,
             mean_Mild = mean(x[idx_mild], na.rm = TRUE),
             mean_Mod  = mean(x[idx_moderate], na.rm = TRUE),
             mean_Sev  = mean(x[idx_severe], na.rm = TRUE),
             stringsAsFactors = FALSE)
}))
univar$KW_fdr <- p.adjust(univar$KW_p, "BH")
univar <- univar %>% arrange(KW_p)

n_kw_sig <- sum(univar$KW_p < 0.05, na.rm = TRUE)
kw_sig_indicators <- univar$Indicator[which(univar$KW_p < 0.05)]
cat(sprintf("  KW p<0.05: %d/%d\n", n_kw_sig, nrow(univar)))
if (n_kw_sig > 0) {
  cat("  Significant indicators:\n")
  print(as.data.frame(univar %>% filter(KW_p < 0.05) %>% select(Indicator, KW_p, Sp_rho)))
}

write.csv(univar, file.path(OUTPUT_DIR_S, "univariate_clinical_severity.csv"), row.names = FALSE)
cat("Sec 5 complete.\n\n")


# ==============================================================================
# SECTION 6: 分域独立LASSO预筛选 + M1-M4构建
#
# 两步LASSO策略 (Two-step domain-specific LASSO):
#   第一步: 对Clinical(39项)和Peptide(30条)分别独立跑LASSO,
#           各自在自己的域内竞争, 得到非零子集
#   第二步: M4 = Clinical非零 + Peptide非零, 在联合模型中公平竞争
#
# 文献支撑:
#   [A] Chen et al. (Contemporary Clinical Trials 2014):
#       贝叶斯两步LASSO: 第一步group LASSO粗筛, 第二步adaptive LASSO精选
#   [B] Zeng et al. (Sci Rep 2020): Supervised Group LASSO (SGL):
#       对每组分别LASSO确定特征, 再对选出特征联合LASSO
#   [C] Kirpich et al. (PLoS ONE 2018):
#       小样本omics: 应视为筛选研究, 减少特征数量进入下一步
#   [D] Fan et al. (J Comput Graph Stat 2023): VSOLassoBag:
#       高维低样本LASSO易过拟合, 需集成策略选择稳定变量
#
# 设计理由:
#   69特征/50样本直接LASSO → 过度稀疏(仅2个非零)
#   分域后: Clinical 39/50, Peptide 30/50, 维度均可控
#   → Clinical域LASSO选出的是数据驱动的severity-related CBC
#   → Peptide域LASSO选出的是非冗余的severity-related肽段
#   → M4联合后特征数~15-25, LASSO正常工作
# ==============================================================================

cat("============================================================\n")
cat("Sec 6: Domain-specific LASSO pre-selection + M1-M4 construction\n")
cat("============================================================\n\n")

X_cov  <- cbind(Age_z = sev_df$Age_z, Sex = sev_df$Sex, Smoking = sev_df$Smoking)
X_clin <- clin_all_scaled   # 全部39项
X_pep  <- t(ef_log2_filt[mrmr_peps, ])  # 30条mRMR精选

y_sev_factor <- factor(SEVERITY_LEVELS[sev_df$Severity_num], levels = SEVERITY_LEVELS)

# --- 6a: Clinical域LASSO (39项 → 非零子集) ---
cat("  6a: Clinical-domain LASSO (39 features)...\n")
set.seed(42)
lasso_clin <- cv.glmnet(X_clin, y_sev_factor,
                          family = "multinomial", alpha = 1,
                          nfolds = 10, type.measure = "class")
coef_clin <- coef(lasso_clin, s = "lambda.min")
coef_clin_mat <- do.call(cbind, lapply(coef_clin, function(x) as.numeric(x[-1, 1])))
rownames(coef_clin_mat) <- colnames(X_clin)
clin_nonzero <- rownames(coef_clin_mat)[rowSums(coef_clin_mat != 0) > 0]

cat(sprintf("  Clinical LASSO nonzero: %d/%d\n", length(clin_nonzero), ncol(X_clin)))
if (length(clin_nonzero) > 0) {
  clin_abs <- rowMeans(abs(coef_clin_mat[clin_nonzero, , drop = FALSE]))
  cat("  Selected:\n")
  print(data.frame(Feature = clin_nonzero,
                    abs_coef = clin_abs[clin_nonzero]) %>% arrange(desc(abs_coef)))
}

# --- 6b: Peptide域LASSO (30条 → 非零子集) ---
cat("\n  6b: Peptide-domain LASSO (30 features)...\n")
set.seed(42)
lasso_pep <- cv.glmnet(X_pep, y_sev_factor,
                         family = "multinomial", alpha = 1,
                         nfolds = 10, type.measure = "class")
coef_pep <- coef(lasso_pep, s = "lambda.min")
coef_pep_mat <- do.call(cbind, lapply(coef_pep, function(x) as.numeric(x[-1, 1])))
rownames(coef_pep_mat) <- colnames(X_pep)
pep_nonzero <- rownames(coef_pep_mat)[rowSums(coef_pep_mat != 0) > 0]

cat(sprintf("  Peptide LASSO nonzero: %d/%d\n", length(pep_nonzero), ncol(X_pep)))
if (length(pep_nonzero) > 0) {
  pep_abs <- rowMeans(abs(coef_pep_mat[pep_nonzero, , drop = FALSE]))
  pep_nz_info <- data.frame(
    Feature = pep_nonzero,
    GeneName = pep_to_gene[pep_nonzero],
    Peptide_ID = pep_to_id[pep_nonzero],
    abs_coef = pep_abs[pep_nonzero],
    stringsAsFactors = FALSE) %>% arrange(desc(abs_coef))
  cat("  Selected:\n")
  print(pep_nz_info)
}

# --- 6c: 构建M1-M4 ---
# M4 = Clinical非零 + Peptide非零 (两步LASSO精选)
X_clin_sel <- X_clin[, clin_nonzero, drop = FALSE]
X_pep_sel  <- X_pep[, pep_nonzero, drop = FALSE]
X_m4_joint <- cbind(X_clin_sel, X_pep_sel)

models <- list(
  M1_cov   = X_cov,
  M2_clin  = X_clin,       # 全部39项 (评估CBC整体性能)
  M3_pep   = X_pep,         # 全部30条 (评估PhIP-Seq整体性能)
  M4_joint = X_m4_joint     # 两步LASSO精选联合
)

cat(sprintf("\n  M1_cov:   %d features (Age + Sex + Smoking)\n", ncol(X_cov)))
cat(sprintf("  M2_clin:  %d features (all CBC/biochem)\n", ncol(X_clin)))
cat(sprintf("  M3_pep:   %d features (all mRMR peptides)\n", ncol(X_pep)))
cat(sprintf("  M4_joint: %d features (%d Clinical + %d Peptide, two-step LASSO)\n",
            ncol(X_m4_joint), length(clin_nonzero), length(pep_nonzero)))

# 保存域内LASSO结果
write.csv(data.frame(Feature = clin_nonzero,
                      abs_coef = clin_abs[clin_nonzero],
                      Domain = "Clinical"),
          file.path(OUTPUT_DIR_S, "LASSO_clinical_domain_selected.csv"), row.names = FALSE)
write.csv(pep_nz_info, file.path(OUTPUT_DIR_S, "LASSO_peptide_domain_selected.csv"), row.names = FALSE)

cat("Sec 6 complete.\n\n")


# ==============================================================================
# SECTION 7: M1-M4 × LASSO + XGBoost (对齐Stage 2 Sec 4)
#
# 4模型 × 2分类器 = 8个模型, 三分类
# M2/M3: 评估各域整体性能 (39/30特征)
# M4: 两步LASSO精选后的联合模型 (特征数可控)
# 评估: LOOCV + 5折10重复CV
# ==============================================================================

cat("============================================================\n")
cat("Sec 7: M1-M4 × LASSO + XGBoost classification...\n")
cat("============================================================\n\n")

y_label <- sev_df$Severity_num - 1L
class_counts <- as.numeric(table(y_label))
class_wts <- max(class_counts) / class_counts
sample_wts <- as.numeric(class_wts[y_label + 1L])

xgb_params <- list(
  objective = "multi:softprob", num_class = 3L, eval_metric = "mlogloss",
  max_depth = 2, eta = 0.05, subsample = 0.8, colsample_bytree = 0.5,
  min_child_weight = 5, lambda = 2, alpha = 0.5
)

ml_results <- data.frame()
ovr_auc_list <- list()

for (mn in names(models)) {
  X <- models[[mn]]
  n <- nrow(X)
  cat(sprintf("  %s (%d feat)... ", mn, ncol(X)))

  # XGBoost LOOCV
  loo_prob <- matrix(NA, n, 3)
  set.seed(42)
  for (i in 1:n) {
    tri <- setdiff(1:n, i)
    dt <- xgb.DMatrix(X[tri, , drop = FALSE], label = y_label[tri], weight = sample_wts[tri])
    mdl <- xgb.train(xgb_params, dt, nrounds = 200, verbose = 0)
    loo_prob[i, ] <- predict(mdl, xgb.DMatrix(matrix(X[i, ], nrow = 1)))
  }
  loo_acc <- mean((max.col(loo_prob) - 1L) == y_label)

  ovr_aucs <- sapply(0:2, function(k)
    tryCatch(as.numeric(auc(roc(as.numeric(y_label == k), loo_prob[, k + 1], quiet = TRUE))),
             error = function(e) NA))
  names(ovr_aucs) <- c("Mild", "Moderate", "Severe")
  ovr_auc_list[[mn]] <- ovr_aucs

  # LASSO multinomial CV (5折10重复)
  set.seed(42); lacc <- c()
  for (rep in 1:10) {
    folds <- createFolds(factor(y_label), k = 5, list = TRUE)
    for (fi in 1:5) {
      ti <- folds[[fi]]; tri <- setdiff(1:n, ti)
      fit <- tryCatch(
        cv.glmnet(X[tri, , drop = FALSE],
                   factor(SEVERITY_LEVELS[y_label[tri] + 1], levels = SEVERITY_LEVELS),
                   family = "multinomial", alpha = 1, nfolds = 5, type.measure = "class"),
        error = function(e) NULL)
      if (!is.null(fit)) {
        pred <- predict(fit, X[ti, , drop = FALSE], s = "lambda.min", type = "class")
        lacc <- c(lacc, mean(pred == SEVERITY_LEVELS[y_label[ti] + 1]))
      }
    }
  }

  ml_results <- rbind(ml_results, data.frame(
    Model = mn, n_feat = ncol(X), XGB_LOOCV = loo_acc,
    AUC_Mild = ovr_aucs[1], AUC_Mod = ovr_aucs[2], AUC_Sev = ovr_aucs[3],
    AUC_mean = mean(ovr_aucs, na.rm = TRUE),
    LASSO_mean = ifelse(length(lacc) > 0, mean(lacc), NA),
    LASSO_sd = ifelse(length(lacc) > 0, sd(lacc), NA),
    stringsAsFactors = FALSE))

  cat(sprintf("XGB=%.0f%% AUC=%.3f/%.3f/%.3f LASSO=%.0f%%\n",
              loo_acc * 100, ovr_aucs[1], ovr_aucs[2], ovr_aucs[3],
              ifelse(length(lacc) > 0, mean(lacc) * 100, NA)))
}

write.csv(ml_results, file.path(OUTPUT_DIR_S, "M1M4_classification_results.csv"), row.names = FALSE)
cat("Sec 7 complete.\n\n")


# ==============================================================================
# SECTION 8: M4联合模型 — LASSO系数 + XGBoost Gain 双方法 [5,4]
#
# M4已经过两步LASSO精选, 特征数可控 (~15-25)
# 在这个维度下LASSO和Gain都能正常工作
#   8a: LASSO multinomial系数排名 (primary evidence)
#   8b: XGBoost Gain (supportive; SHAP对multi:softprob不兼容)
# ==============================================================================

cat("============================================================\n")
cat("Sec 8: Dual-method feature importance (M4, two-step selected)...\n")
cat("============================================================\n\n")

X_m4 <- models[["M4_joint"]]
m4_features <- colnames(X_m4)
n_m4 <- ncol(X_m4)
cat(sprintf("  M4 features: %d (%d Clinical + %d Peptide)\n",
            n_m4, length(clin_nonzero), length(pep_nonzero)))

# --- 8a: LASSO multinomial系数 (M4联合) ---
cat("\n  8a: LASSO multinomial coefficients (M4 joint)...\n")
set.seed(42)
lasso_m4 <- cv.glmnet(X_m4, factor(SEVERITY_LEVELS[y_label + 1], levels = SEVERITY_LEVELS),
                        family = "multinomial", alpha = 1, nfolds = 10, type.measure = "class")

coef_list_m4 <- coef(lasso_m4, s = "lambda.min")
coef_mat_m4 <- do.call(cbind, lapply(coef_list_m4, function(x) as.numeric(x[-1, 1])))
colnames(coef_mat_m4) <- SEVERITY_LEVELS
rownames(coef_mat_m4) <- m4_features

lasso_df <- data.frame(
  Feature = m4_features,
  abs_coef = rowMeans(abs(coef_mat_m4)),
  nonzero = rowSums(coef_mat_m4 != 0) > 0,
  coef_Mild = coef_mat_m4[, "Mild"],
  coef_Mod = coef_mat_m4[, "Moderate"],
  coef_Sev = coef_mat_m4[, "Severe"],
  Type = ifelse(m4_features %in% all_clin_cols, "Clinical", "Peptide"),
  stringsAsFactors = FALSE
) %>% mutate(
  Label = ifelse(Type == "Clinical", Feature,
                  paste0(pep_to_gene[Feature], " (", pep_to_id[Feature], ")"))
) %>% arrange(desc(abs_coef))

n_nonzero <- sum(lasso_df$nonzero)
n_nonzero_clin <- sum(lasso_df$nonzero & lasso_df$Type == "Clinical")
n_nonzero_pep  <- sum(lasso_df$nonzero & lasso_df$Type == "Peptide")
cat(sprintf("  M4 LASSO nonzero: %d/%d (Clinical=%d, Peptide=%d)\n",
            n_nonzero, n_m4, n_nonzero_clin, n_nonzero_pep))
cat("  LASSO top 15:\n")
print(as.data.frame(head(lasso_df %>% filter(nonzero) %>% select(Label, Type, abs_coef), 15)))

# --- 8b: XGBoost Gain (M4联合) ---
cat("\n  8b: XGBoost Gain (M4 joint)...\n")
set.seed(42)
xgb_m4 <- xgb.train(xgb_params,
  xgb.DMatrix(X_m4, label = y_label, weight = sample_wts),
  nrounds = 200, verbose = 0)

imp_raw <- xgb.importance(model = xgb_m4)
gain_imp <- data.frame(
  Feature = m4_features,
  Gain = imp_raw$Gain[match(m4_features, imp_raw$Feature)],
  stringsAsFactors = FALSE
)
gain_imp$Gain[is.na(gain_imp$Gain)] <- 0
gain_imp$Type <- ifelse(gain_imp$Feature %in% all_clin_cols, "Clinical", "Peptide")
gain_imp$Label <- ifelse(gain_imp$Type == "Clinical", gain_imp$Feature,
                          paste0(pep_to_gene[gain_imp$Feature], " (", pep_to_id[gain_imp$Feature], ")"))
gain_imp <- gain_imp %>% arrange(desc(Gain))

cat("  Gain top 15:\n")
print(as.data.frame(head(gain_imp %>% select(Label, Type, Gain), 15)))

# 各类型对比
cat("\n  Feature type comparison (Gain):\n")
gain_imp %>% group_by(Type) %>%
  summarise(mean_gain = mean(Gain), max_gain = max(Gain),
            n = n(), .groups = "drop") %>%
  arrange(desc(mean_gain)) %>% as.data.frame() %>% print()

write.csv(lasso_df, file.path(OUTPUT_DIR_S, "LASSO_M4_coefficients.csv"), row.names = FALSE)
write.csv(gain_imp, file.path(OUTPUT_DIR_S, "Gain_M4_importance.csv"), row.names = FALSE)
cat("\nSec 8 complete.\n\n")


# ==============================================================================
# SECTION 9: LASSO-Gain consensus + Model Context + 临床-肽段相关性
#
# Consensus设计 (两步LASSO后):
#   M4的特征已经过域内LASSO筛选, Clinical和Peptide在公平维度下竞争
#   → Both = M4 LASSO非零 ∩ Gain top K (K=min(n_m4/2, 15))
#   → 不需要非对称设计, 因为域内LASSO已消除维度不平衡
# ==============================================================================

cat("Sec 9: LASSO-Gain consensus + clinical-peptide correlation...\n")

# Gain top K: 取M4特征数的一半或15, 取较小值
gain_topK <- min(floor(n_m4 / 2), 15)
cat(sprintf("  Gain validation threshold: top %d (of %d M4 features)\n", gain_topK, n_m4))

consensus_imp <- merge(
  lasso_df %>% select(Feature, Label, Type, abs_coef, nonzero),
  gain_imp %>% select(Feature, Gain),
  by = "Feature", all = TRUE
) %>% mutate(
  Label = ifelse(is.na(Label), Feature, Label),
  Type = ifelse(is.na(Type), ifelse(Feature %in% all_clin_cols, "Clinical", "Peptide"), Type),
  abs_coef = replace(abs_coef, is.na(abs_coef), 0),
  Gain = replace(Gain, is.na(Gain), 0),
  nonzero = replace(nonzero, is.na(nonzero), FALSE),
  rank_lasso = rank(-abs_coef, ties.method = "min"),
  rank_gain  = rank(-Gain, ties.method = "min"),
  in_lasso = nonzero,
  in_gain_topK = rank_gain <= gain_topK,
  consensus_tier = case_when(
    in_lasso & in_gain_topK ~ "Both",
    in_lasso                ~ "LASSO_only",
    in_gain_topK            ~ "Gain_only",
    TRUE                    ~ "Neither"
  )
) %>% arrange(desc(consensus_tier == "Both"), -abs_coef)

cat("\n  Dual-method consensus (Both = M4 LASSO nonzero ∩ Gain top K):\n")
both_features <- consensus_imp %>% filter(consensus_tier == "Both")
if (nrow(both_features) > 0) {
  print(as.data.frame(both_features %>%
    select(Label, Type, abs_coef, Gain, rank_lasso, rank_gain)))
} else {
  cat("    (No features met Both criteria)\n")
}

n_both_clin <- sum(both_features$Type == "Clinical")
n_both_pep  <- sum(both_features$Type == "Peptide")
cat(sprintf("\n  Both: %d Clinical + %d Peptide = %d total\n",
            n_both_clin, n_both_pep, nrow(both_features)))
cat(sprintf("  LASSO_only: %d | Gain_only: %d | Neither: %d\n",
            sum(consensus_imp$consensus_tier == "LASSO_only"),
            sum(consensus_imp$consensus_tier == "Gain_only"),
            sum(consensus_imp$consensus_tier == "Neither")))

# Model Performance Context
cat("\n  ┌─────────── Model Performance Context ───────────┐\n")
cat(sprintf("  │ M2 (%2d Clinical):  LOOCV=%2.0f%%, AUC=%.3f       │\n",
            ncol(models[["M2_clin"]]),
            ml_results$XGB_LOOCV[ml_results$Model == "M2_clin"] * 100,
            ml_results$AUC_mean[ml_results$Model == "M2_clin"]))
cat(sprintf("  │ M3 (%2d Peptide):   LOOCV=%2.0f%%, AUC=%.3f       │\n",
            ncol(models[["M3_pep"]]),
            ml_results$XGB_LOOCV[ml_results$Model == "M3_pep"] * 100,
            ml_results$AUC_mean[ml_results$Model == "M3_pep"]))
cat(sprintf("  │ M4 (%2d Selected):  LOOCV=%2.0f%%, AUC=%.3f       │\n",
            ncol(models[["M4_joint"]]),
            ml_results$XGB_LOOCV[ml_results$Model == "M4_joint"] * 100,
            ml_results$AUC_mean[ml_results$Model == "M4_joint"]))
m3_better <- ml_results$XGB_LOOCV[ml_results$Model == "M3_pep"] >
             ml_results$XGB_LOOCV[ml_results$Model == "M2_clin"]
if (m3_better) {
  cat("  │ → PhIP-Seq优于CBC, 自身抗体是主要severity信号 │\n")
} else {
  cat("  │ → CBC与PhIP-Seq performance接近               │\n")
}
cat("  └─────────────────────────────────────────────────┘\n\n")

# 域内LASSO选择汇总
cat("  Domain-specific LASSO selection summary:\n")
cat(sprintf("    Clinical: %d/%d selected by LASSO (step 1)\n",
            length(clin_nonzero), length(all_clin_cols)))
cat(sprintf("    Peptide:  %d/%d selected by LASSO (step 1)\n",
            length(pep_nonzero), length(mrmr_peps)))
cat(sprintf("    M4 joint: %d/%d retained by LASSO (step 2)\n",
            n_nonzero, n_m4))
cat(sprintf("    Both consensus: %d features (%d C + %d P)\n",
            nrow(both_features), n_both_clin, n_both_pep))

# 临床-肽段Spearman相关矩阵
clin_for_cor <- if (length(clin_nonzero) > 0) clin_nonzero else head(univar$Indicator, 5)
pep_for_cor  <- if (length(pep_nonzero) > 0) pep_nonzero else head(mrmr_peps, 10)

cor_mat <- matrix(NA, length(clin_for_cor), length(pep_for_cor),
                   dimnames = list(clin_for_cor,
                                    pep_label[pep_for_cor]))
for (i in seq_along(clin_for_cor)) {
  for (j in seq_along(pep_for_cor)) {
    cor_mat[i, j] <- cor(biochem_df[[clin_for_cor[i]]], ef_log2_filt[pep_for_cor[j], ],
                          method = "spearman", use = "complete.obs")
  }
}

write.csv(consensus_imp, file.path(OUTPUT_DIR_S, "LASSO_Gain_consensus.csv"), row.names = FALSE)
write.csv(as.data.frame(cor_mat), file.path(OUTPUT_DIR_S, "clinical_peptide_correlation.csv"))
cat("Sec 9 complete.\n\n")


# ==============================================================================
# SECTION 10: 可视化 (13张图)
# ==============================================================================

cat("============================================================\n")
cat("Sec 10: Visualization (13 figures)...\n")
cat("============================================================\n\n")

# --- fig1: Cochran-Armitage vs edgeR 双检验对比 ---
cat("  fig1: CA vs edgeR...\n")
fig1_data <- ca_results %>%
  mutate(edgeR_p = res_overall$PValue[match(Peptide, res_overall$Peptide)]) %>%
  filter(!is.na(edgeR_p))
p1 <- ggplot(fig1_data, aes(pmin(-log10(edgeR_p), 20), pmin(-log10(CA_p), 15))) +
  geom_point(alpha = 0.3, size = 0.8, color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "orange") +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "orange") +
  labs(title = "Dual Test: edgeR (continuous EF) vs Cochran-Armitage (positivity rate)",
       subtitle = sprintf("edgeR FDR<0.05=%d | CA FDR<0.05=%d | Both=%d",
                           length(edger_sig_005), n_ca_fdr05, length(dual_gold)),
       x = "-log10(edgeR p)", y = "-log10(CA trend p)") +
  theme_minimal(base_size = 11)
save_both(p1, "fig01_edgeR_vs_CA", w = 9, h = 7)

# --- fig2: WGCNA dendrogram ---
cat("  fig2: WGCNA dendrogram...\n")
graphics.off()
pdf(file.path(OUTPUT_DIR_S, "fig02_WGCNA_dendrogram.pdf"), width = 12, height = 6)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                     "Module", dendroLabels = FALSE, hang = 0.03, addGuide = TRUE,
                     main = "WGCNA: Peptide Co-enrichment Modules (edgeR FDR<0.05)")
dev.off()
png(file.path(OUTPUT_DIR_S, "fig02_WGCNA_dendrogram.png"), width = 12, height = 6, units = "in", res = 300)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                     "Module", dendroLabels = FALSE, hang = 0.03, addGuide = TRUE,
                     main = "WGCNA: Peptide Co-enrichment Modules (edgeR FDR<0.05)")
dev.off()

# --- fig3: Module-trait heatmap ---
cat("  fig3: Module-trait heatmap...\n")
graphics.off()
for (ext in c("pdf", "png")) {
  if (ext == "pdf") pdf(file.path(OUTPUT_DIR_S, "fig03_module_trait.pdf"), 8, 6)
  else png(file.path(OUTPUT_DIR_S, "fig03_module_trait.png"), 8, 6, units = "in", res = 300)
  textMatrix <- paste0(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitPval, 1), ")")
  dim(textMatrix) <- dim(moduleTraitCor)
  labeledHeatmap(Matrix = moduleTraitCor, xLabels = colnames(traits),
                  yLabels = rownames(moduleTraitCor), ySymbols = rownames(moduleTraitCor),
                  colorLabels = FALSE, colors = blueWhiteRed(50),
                  textMatrix = textMatrix, setStdMargins = FALSE,
                  cex.text = 0.6, main = "Module-Trait Relationships")
  dev.off()
}

# --- fig4: mRMR selected peptides pattern ---
cat("  fig4: mRMR peptide patterns...\n")
mrmr_pat <- table(mrmr_info$pattern)
p4 <- ggplot(data.frame(Pattern = names(mrmr_pat), Count = as.numeric(mrmr_pat)),
             aes(reorder(Pattern, Count), Count, fill = Pattern)) +
  geom_col(alpha = 0.8) + coord_flip() +
  scale_fill_manual(values = pattern_colors) +
  labs(title = "mRMR-Selected Peptides: Expression Pattern Distribution",
       subtitle = sprintf("%d non-redundant peptides from edgeR FDR<0.05 (n=%d)",
                           length(mrmr_peps), length(edger_sig_005)),
       x = "", y = "Count") +
  theme_minimal(base_size = 11) + theme(legend.position = "none")
save_both(p4, "fig04_mRMR_patterns", w = 8, h = 5)

# --- fig5: Univariate clinical severity heatmap ---
cat("  fig5: Clinical severity heatmap...\n")
show_ind <- univar %>% filter(KW_p < 0.1) %>% head(25) %>% pull(Indicator)
if (length(show_ind) < 10) show_ind <- head(univar$Indicator, 15)  # fallback
hm_B <- t(scale(as.matrix(biochem_df[, show_ind])))
colnames(hm_B) <- copd_ids
samp_ord <- c(copd_ids[idx_mild], copd_ids[idx_moderate], copd_ids[idx_severe])
ann_col <- data.frame(Severity = sev_df[samp_ord, "Severity"], row.names = samp_ord)
graphics.off()
for (ext in c("pdf", "png")) {
  if (ext == "pdf") pdf(file.path(OUTPUT_DIR_S, "fig05_clinical_heatmap.pdf"), 14, 8)
  else png(file.path(OUTPUT_DIR_S, "fig05_clinical_heatmap.png"), 14, 8, units = "in", res = 300)
  pheatmap(pmin(pmax(hm_B[, samp_ord], -3), 3),
           annotation_col = ann_col, annotation_colors = list(Severity = col_severity),
           cluster_cols = FALSE, cluster_rows = TRUE, show_colnames = FALSE,
           fontsize_row = 9,
           color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(50),
           main = "Clinical Indicators × COPD Severity (z-scored)")
  dev.off()
}

# --- fig6: M1-M4对比 ---
cat("  fig6: M1-M4 comparison...\n")
ml_long <- ml_results %>%
  select(Model, XGB_LOOCV, AUC_mean) %>%
  pivot_longer(-Model, names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = recode(Metric, XGB_LOOCV = "LOOCV Acc", AUC_mean = "Mean OvR AUC"))
p6 <- ggplot(ml_long, aes(reorder(Model, Value), Value, fill = Metric)) +
  geom_col(position = "dodge", width = 0.6, alpha = 0.8) +
  geom_text(aes(label = sprintf("%.1f%%", Value * 100)),
            position = position_dodge(0.6), hjust = -0.1, size = 3) +
  coord_flip(ylim = c(0, 1)) +
  scale_fill_manual(values = c("LOOCV Acc" = "#4393C3", "Mean OvR AUC" = "#D6604D")) +
  labs(title = "Severity Prediction: Covariates vs Clinical vs Peptide vs Joint",
       subtitle = "Does autoantibody provide information beyond routine blood tests?",
       x = "", y = "") +
  theme_minimal(base_size = 11)
save_both(p6, "fig06_M1M4_comparison", w = 10, h = 6)

# --- fig7: Incremental AUC (M2 vs M4) ---
cat("  fig7: Incremental AUC...\n")
auc_cmp <- rbind(
  data.frame(Class = names(ovr_auc_list[["M2_clin"]]),
             AUC = ovr_auc_list[["M2_clin"]], Model = "M2 (Clinical)", stringsAsFactors = FALSE),
  data.frame(Class = names(ovr_auc_list[["M4_joint"]]),
             AUC = ovr_auc_list[["M4_joint"]], Model = "M4 (Joint)", stringsAsFactors = FALSE))
p7 <- ggplot(auc_cmp, aes(Class, AUC, fill = Model)) +
  geom_col(position = "dodge", width = 0.6, alpha = 0.8) +
  geom_text(aes(label = sprintf("%.3f", AUC)), position = position_dodge(0.6), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c("M2 (Clinical)" = "#4393C3", "M4 (Joint)" = "#D6604D")) +
  labs(title = "Incremental AUC: Clinical Alone vs Clinical + PhIP-Seq",
       x = "", y = "AUC") + ylim(0, 1) +
  theme_minimal(base_size = 11)
save_both(p7, "fig07_incremental_AUC", w = 9, h = 6)

# --- fig8: LASSO M4 coefficients ---
cat("  fig8: LASSO coefficients...\n")
lasso_top20 <- head(lasso_df %>% filter(nonzero), 20)
p8 <- ggplot(lasso_top20, aes(reorder(Label, abs_coef), abs_coef, fill = Type)) +
  geom_col(alpha = 0.8, width = 0.7) + coord_flip() +
  scale_fill_manual(values = c(Clinical = "#4393C3", Peptide = "#D6604D")) +
  labs(title = "M4 LASSO Multinomial: Nonzero Coefficients (Top 20)",
       subtitle = "Mean |coef| across severity classes",
       x = "", y = "|Coefficient|") +
  theme_minimal(base_size = 10)
save_both(p8, "fig08_LASSO_coefficients", w = 10, h = 7)

# --- fig9: Gain importance ---
cat("  fig9: Gain importance...\n")
p9 <- ggplot(head(gain_imp, 20), aes(reorder(Label, Gain), Gain, fill = Type)) +
  geom_col(alpha = 0.8, width = 0.7) + coord_flip() +
  scale_fill_manual(values = c(Clinical = "#4393C3", Peptide = "#D6604D")) +
  labs(title = "M4 XGBoost: Gain-Based Feature Importance (Top 20)",
       subtitle = sprintf("M4 = %d features (two-step LASSO selected)", n_m4),
       x = "", y = "Gain") +
  theme_minimal(base_size = 10)
save_both(p9, "fig09_Gain_importance", w = 10, h = 7)

# --- fig10: LASSO vs Gain scatter (two-step LASSO consensus) ---
cat("  fig10: LASSO vs Gain concordance...\n")
fig10_data <- consensus_imp %>% filter(abs_coef > 0 | Gain > 0)
tier_colors <- c(Both = "#2CA02C", LASSO_only = "#4393C3", Gain_only = "#D6604D", Neither = "grey80")
p10 <- ggplot(fig10_data, aes(rank_lasso, rank_gain, color = consensus_tier, shape = Type)) +
  geom_point(size = 2.5, alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = tier_colors, name = "Consensus") +
  scale_shape_manual(values = c(Clinical = 16, Peptide = 17), name = "Type") +
  labs(title = "Two-Step LASSO + Gain Consensus (M4)",
       subtitle = sprintf("Both=%d (%dC+%dP) | M4=%d feat (step1: %dC+%dP) | M3=%.0f%% vs M2=%.0f%%",
                           nrow(both_features), n_both_clin, n_both_pep,
                           n_m4, length(clin_nonzero), length(pep_nonzero),
                           ml_results$XGB_LOOCV[ml_results$Model == "M3_pep"] * 100,
                           ml_results$XGB_LOOCV[ml_results$Model == "M2_clin"] * 100),
       x = "LASSO Rank", y = "Gain Rank") +
  theme_minimal(base_size = 11)
save_both(p10, "fig10_LASSO_Gain_consensus", w = 9, h = 7)

# --- fig11: Clinical-peptide correlation heatmap ---
cat("  fig11: Clinical-peptide correlation...\n")
graphics.off()
for (ext in c("pdf", "png")) {
  if (ext == "pdf") pdf(file.path(OUTPUT_DIR_S, "fig11_clin_pep_corr.pdf"), 12, 6)
  else png(file.path(OUTPUT_DIR_S, "fig11_clin_pep_corr.png"), 12, 6, units = "in", res = 300)
  pheatmap(cor_mat, color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(50),
           breaks = seq(-1, 1, length.out = 51), fontsize_row = 9, fontsize_col = 7,
           main = "Spearman: Core 12 Clinical × mRMR Severity Peptides")
  dev.off()
}

# --- fig12: Top5候选肽段Box Plots (免疫动态三阶段) ---
cat("  fig12: Top 5 candidates (immune dynamics)...\n")
top5_peps <- consensus %>%
  filter(consensus_tier %in% c("Gold", "Silver")) %>%
  arrange(edgeR_p) %>% head(5) %>% pull(Peptide)
if (length(top5_peps) < 5) {
  top5_peps <- consensus %>% arrange(edgeR_p) %>% head(5) %>% pull(Peptide)
}

bplots <- lapply(seq_along(top5_peps), function(j) {
  pep <- top5_peps[j]
  df_b <- data.frame(Severity = sev_df$Severity, log2EF = ef_log2_filt[pep, ])
  pat <- consensus$pattern[consensus$Peptide == pep]
  fdr <- consensus$edgeR_FDR[consensus$Peptide == pep]
  phase <- case_when(
    pat %in% c("Mild_High", "Linear_Down") ~ "Immune Activation",
    pat == "Moderate_High" ~ "Immune Transition",
    pat %in% c("Severe_High", "Linear_Up") ~ "Immune Exhaustion",
    TRUE ~ pat)
  ggplot(df_b, aes(Severity, log2EF, fill = Severity)) +
    geom_boxplot(outlier.size = 0.5, alpha = 0.7) +
    geom_jitter(width = 0.15, size = 1, alpha = 0.5) +
    scale_fill_manual(values = col_severity) +
    labs(title = sprintf("%s (%s)", pep_to_gene[pep], pep_to_id[pep]),
         subtitle = sprintf("%s | %s | FDR=%.1e", pat, phase, fdr),
         y = "log2(EF)", x = "") +
    theme_minimal(base_size = 9) + theme(legend.position = "none")
})
p12 <- gridExtra::grid.arrange(grobs = bplots, ncol = 3)
ggsave(file.path(OUTPUT_DIR_S, "fig12_top5_immune_dynamics.pdf"), p12, width = 15, height = 10)
ggsave(file.path(OUTPUT_DIR_S, "fig12_top5_immune_dynamics.png"), p12, width = 15, height = 10,
       dpi = 300, bg = "white")

# --- fig13: 免疫动态模型概念图 (pattern分布) ---
cat("  fig13: Immune dynamics model...\n")
pat_all <- consensus %>% filter(in_edgeR) %>% pull(pattern) %>% table()
pat_df <- data.frame(Pattern = names(pat_all), Count = as.numeric(pat_all)) %>%
  mutate(Phase = case_when(
    Pattern %in% c("Mild_High", "Linear_Down") ~ "1. Immune Activation\n(轻度最强→递减)",
    Pattern == "Moderate_High" ~ "2. Immune Transition\n(中度达峰→骤降)",
    Pattern %in% c("Severe_High", "Linear_Up") ~ "3. Late Response\n(重度最高/递增)",
    TRUE ~ "Other"),
    Pct = Count / sum(Count) * 100)

p13 <- ggplot(pat_df, aes(reorder(Pattern, -Pct), Pct, fill = Phase)) +
  geom_col(alpha = 0.8) +
  scale_fill_manual(values = c(
    "1. Immune Activation\n(轻度最强→递减)" = "#4393C3",
    "2. Immune Transition\n(中度达峰→骤降)" = "#FDB863",
    "3. Late Response\n(重度最高/递增)" = "#D6604D",
    "Other" = "grey80")) +
  labs(title = "Autoantibody Response Dynamics Across COPD Severity",
       subtitle = sprintf("71%% of significant peptides decline with severity (Activation+Transition)"),
       x = "Expression Pattern", y = "Percentage (%)", fill = "Immune Phase") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_both(p13, "fig13_immune_dynamics_model", w = 10, h = 6)

cat("Sec 10 complete.\n\n")


# ==============================================================================
# SECTION 11: Top候选肽段生物学解释
#
# 在console输出中嵌入免疫激活-转折-耗竭三阶段模型的解释
# 这些文字将直接用于报告的讨论部分
# ==============================================================================

cat("============================================================\n")
cat("Sec 11: Biological interpretation of top candidates\n")
cat("============================================================\n\n")

cat("免疫应答-耗竭动态模型 (Immune Response-Exhaustion Dynamic Model)\n\n")

cat("COPD进展中的自身抗体谱变化不是随严重程度单调变化，而是呈现\n")
cat("三阶段动态过程，与近年COPD免疫学研究一致:\n\n")

cat("阶段1 — 免疫激活期 (Mild_High + Linear_Down, 39%的显著肽段)\n")
cat("  代表肽段: MCTP2 (FDR=5.8e-13), MRPS31 (FDR=4.8e-08), TSGA10IP\n")
cat("  机制: 烟雾/炎症导致肺组织损伤 → 细胞凋亡 → 胞内蛋白暴露\n")
cat("        (线粒体蛋白MRPS31, 跨膜蛋白MCTP2) → 免疫系统识别为新抗原\n")
cat("        → B细胞活化 → 产生高滴度自身抗体\n")
cat("  文献支撑: Feghali-Bostwick 2008 (AJRCCM): IgG沉积在肺泡壁\n")
cat("            Packard 2013 (Immunol Res): 自身抗体谱与表型相关\n\n")

cat("阶段2 — 免疫转折期 (Moderate_High, 32%的显著肽段)\n")
cat("  代表肽段: CEP295 (FDR=1.7e-06), PRR18 (FDR=1.5e-05)\n")
cat("  机制: 中度阶段组织损伤持续加重 → 更多自身抗原暴露 →\n")
cat("        某些抗体(CEP295/PRR18)达到峰值 → 但慢性炎症开始\n")
cat("        消耗免疫系统 → Treg扩增 + PD-1+T细胞耗竭开始\n")
cat("  临床意义: 中度→重度的转折是免疫干预的潜在窗口期\n")
cat("  文献支撑: Kalathil 2014 (Respir Res): PD-1+T细胞功效耗竭\n")
cat("            ERJ 2024 Review: 免疫耗竭是COPD进展核心机制\n\n")

cat("阶段3 — 免疫耗竭期 (重度阶段自身抗体普遍下降)\n")
cat("  证据: TSGA10IP在重度组EF=0 (完全无抗体反应)\n")
cat("        71%的显著肽段随severity升高而下降\n")
cat("  机制: 慢性炎症 → Breg耗竭(CD24hiCD38hi↓) + Treg功能增强\n")
cat("        → 效应T/B细胞功能进行性受损 → 自身抗体产生能力丧失\n")
cat("  文献支撑: Liang 2022 (Respir Res): 最重度COPD的Breg最低\n")
cat("            Kalathil 2014: Treg抑制+PD-1耗竭双重打击\n\n")

cat("临床转化价值:\n")
cat("  (1) Severity监测: CEP295/PRR18高滴度骤降 → 提示从中度向重度进展\n")
cat("  (2) 免疫耗竭评估: 比流式PD-1+T细胞更简便的血清学替代指标\n")
cat("  (3) 治疗窗口: Moderate_High pattern标识免疫转折点\n")
cat("      → 免疫调节治疗(如检查点抑制剂)的最佳干预时机\n\n")

cat("Sec 11 complete.\n\n")


# ==============================================================================
# SECTION 12: 总结与保存
# ==============================================================================

cat("============================================================\n")
cat("FINAL SUMMARY\n")
cat("============================================================\n\n")

cat("=== 阳性率趋势检验 (补全Stage 1双检验) ===\n")
cat(sprintf("  Cochran-Armitage: FDR<0.05=%d, FDR<0.10=%d\n", n_ca_fdr05, n_ca_fdr10))
cat(sprintf("  双检验Gold: %d | Silver: %d | Bronze: %d\n",
            length(dual_gold), length(dual_silver), length(dual_bronze)))

cat("\n=== WGCNA (对齐Stage 1 Sec 10) ===\n")
cat(sprintf("  Modules: %d | Severity-associated (p<0.1): %d\n",
            n_modules, length(sev_modules)))
cat(sprintf("  Hub peptides: %d\n", nrow(hub_list)))

cat("\n=== mRMR (对齐Stage 1 Sec 11) ===\n")
cat(sprintf("  Selected: %d non-redundant peptides from %d candidates\n",
            length(mrmr_peps), length(edger_sig_005)))

cat("\n=== M1-M4 Classification (对齐Stage 2 Sec 4) ===\n")
for (i in 1:nrow(ml_results)) {
  cat(sprintf("  %s: XGB_LOOCV=%.0f%% AUC_mean=%.3f LASSO=%.0f%%\n",
              ml_results$Model[i], ml_results$XGB_LOOCV[i] * 100,
              ml_results$AUC_mean[i],
              ifelse(!is.na(ml_results$LASSO_mean[i]), ml_results$LASSO_mean[i] * 100, NA)))
}

cat("\n=== LASSO-Gain Consensus (两步LASSO + Gain验证) ===\n")
cat(sprintf("  Step 1: Clinical LASSO %d/%d | Peptide LASSO %d/%d\n",
            length(clin_nonzero), length(all_clin_cols),
            length(pep_nonzero), length(mrmr_peps)))
cat(sprintf("  Step 2: M4 LASSO nonzero %d/%d\n", n_nonzero, n_m4))
cat(sprintf("  Both: %d (%d Clinical + %d Peptide)\n",
            nrow(both_features), n_both_clin, n_both_pep))
cat(sprintf("  LASSO_only: %d | Gain_only: %d\n",
            sum(consensus_imp$consensus_tier == "LASSO_only"),
            sum(consensus_imp$consensus_tier == "Gain_only")))

cat("\n=== 局限性 (n=50的影响) ===\n")
cat("  (1) WGCNA: 样本/特征比受限, 标记为探索性\n")
cat("  (2) mRMR: 从116条Silver中选30条, 选择可能不唯一\n")
cat("  (3) 两步LASSO: 域内预筛选减轻维度灾难, 但n=50下结果仍需外部验证\n")
cat("  (4) Gain替代SHAP: 三分类SHAP不兼容, Gain作为辅助验证\n")
cat("  (5) Cochran-Armitage: 10/13/27分组, 阳性率检验功效有限\n")
cat("  (6) 所有发现均需在独立COPD队列中外部验证\n")

cat(sprintf("\n=== Output: %s/ ===\n", OUTPUT_DIR_S))
cat(sprintf("  CSV: %d | Figures: %d\n",
            length(list.files(OUTPUT_DIR_S, pattern = "\\.csv$")),
            length(list.files(OUTPUT_DIR_S, pattern = "\\.pdf$"))))

save.image(file.path(OUTPUT_DIR_S, "COPD_Severity_Supplement_v3.RData"))
cat(sprintf("\nCompleted: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat("============================================================\n")

#补充7个肽段的heapmap
# 7条Consensus肽段 × Severity Heatmap (直接在当前session运行)

both_pep <- c(
  "MAQASRSGSLPPLVIVPPLRAQPGGTGEEQWERSRTGGLRWEVHCWPSGTSGGTPW",  # CCDC142
  "SNILPVHITSLDRADALYQKHAGHTLLQIPMGGKERMAGFPPLVAEDIMLKEGLGA",   # NOA1
  "PPVSESPVLSSVVSSITIPAVVSISTTSPSLQVPTSTSEIVVSSTALYPSVTVSAT",   # WNK1
  "LDKMMVDKDGDVTVTNDGATILSMMDVDHQIAKLMVELSKSQDDEIGDGTTGVVVL",   # CCT5
  "LKTIKKENIQQKAQLDSFVKSMSSLQNDRDRIVGDYQQLEERHLSIILEKDQLIQE",   # GOLGB1
  "ARLTVTRRFSQVLSALGLDEEQLLSEAGKVDREGTPRKPRSHRSMGVRMEHSPQRP",  # TSGA10IP
  "GSQAPARPPKPRPRRTAPEIHHRKPHGPEAALENVDAKIAKLMGEGYAFEEVKRAL"    # CBLB
)

mat_pep <- ef_log2_filt[both_pep, ]
rownames(mat_pep) <- paste0(pep_to_gene[both_pep], " (", pep_to_id[both_pep], ")")

copd_ids <- rownames(sev_df)
samp_ord <- c(copd_ids[idx_mild], copd_ids[idx_moderate], copd_ids[idx_severe])
mat_pep <- mat_pep[, samp_ord]

for (i in 1:nrow(mat_pep)) {
  mat_pep[i, ] <- (mat_pep[i, ] - mean(mat_pep[i, ])) / max(sd(mat_pep[i, ]), 0.001)
}
mat_pep <- pmin(pmax(mat_pep, -3), 3)

ann_col <- data.frame(Severity = sev_df[samp_ord, "Severity"], row.names = samp_ord)
ann_row <- data.frame(
  Pattern = c("Linear_Down", "Mild_High", "Linear_Down", "Linear_Down",
              "Mild_High", "Linear_Down", "Linear_Down"),
  row.names = rownames(mat_pep)
)
ann_colors <- list(
  Severity = c(Mild = "#4393C3", Moderate = "#FDB863", Severe = "#D6604D"),
  Pattern = c(Linear_Down = "#2166AC", Mild_High = "#4393C3")
)

for (ext in c("pdf", "png")) {
  if (ext == "pdf") pdf(file.path(OUTPUT_DIR_S, "fig14_consensus7_heatmap.pdf"), 13, 5)
  else png(file.path(OUTPUT_DIR_S, "fig14_consensus7_heatmap.png"), 13, 5, units = "in", res = 300)
  pheatmap(mat_pep, annotation_col = ann_col, annotation_row = ann_row,
           annotation_colors = ann_colors,
           cluster_cols = FALSE, cluster_rows = TRUE, show_colnames = FALSE,
           fontsize_row = 11, fontsize = 9,
           color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
           breaks = seq(-3, 3, length.out = 101),
           main = "7 Consensus Peptides × COPD Severity (z-scored)",
           gaps_col = c(length(idx_mild), length(idx_mild) + length(idx_moderate)))
  dev.off()
}
cat("fig14 saved.\n")

# 七条肽段在HC,MILD,MODERATE,SEVERE的表达对比
# 加载Stage 1数据 (HC + COPD全部100样本)
load("results_ef/PhIPseq_EF_v3.RData")

# 7条consensus肽段
both_pep <- c(
  "MAQASRSGSLPPLVIVPPLRAQPGGTGEEQWERSRTGGLRWEVHCWPSGTSGGTPW",  # CCDC142
  "SNILPVHITSLDRADALYQKHAGHTLLQIPMGGKERMAGFPPLVAEDIMLKEGLGA",   # NOA1
  "PPVSESPVLSSVVSSITIPAVVSISTTSPSLQVPTSTSEIVVSSTALYPSVTVSAT",   # WNK1
  "LDKMMVDKDGDVTVTNDGATILSMMDVDHQIAKLMVELSKSQDDEIGDGTTGVVVL",   # CCT5
  "LKTIKKENIQQKAQLDSFVKSMSSLQNDRDRIVGDYQQLEERHLSIILEKDQLIQE",   # GOLGB1
  "ARLTVTRRFSQVLSALGLDEEQLLSEAGKVDREGTPRKPRSHRSMGVRMEHSPQRP",  # TSGA10IP
  "GSQAPARPPKPRPRRTAPEIHHRKPHGPEAALENVDAKIAKLMGEGYAFEEVKRAL"    # CBLB
)

# 从Stage 1的ef_log2提取 (100样本)
mat_full <- ef_log2[both_pep, ]
rownames(mat_full) <- paste0(pep_to_gene[both_pep], " (", pep_to_id[both_pep], ")")

# 构建4组排序: HC → Mild → Moderate → Severe
# HC样本ID
hc_ids <- colnames(mat_full)[hc_idx]
# COPD severity需要从Stage 3的sev_df获取
# 重新加载Stage 3数据恢复severity信息
load("results_severity/COPD_Severity_Final.RData")

copd_ids_s3 <- rownames(sev_df)
mild_ids <- copd_ids_s3[idx_mild]
mod_ids  <- copd_ids_s3[idx_moderate]
sev_ids  <- copd_ids_s3[idx_severe]

# 按 HC → Mild → Moderate → Severe 排列
samp_ord <- c(hc_ids, mild_ids, mod_ids, sev_ids)
# 只保留在mat_full列名中存在的
samp_ord <- samp_ord[samp_ord %in% colnames(mat_full)]
mat_ord <- mat_full[, samp_ord]

# z-score标准化 (跨全部100样本)
for (i in 1:nrow(mat_ord)) {
  mat_ord[i, ] <- (mat_ord[i, ] - mean(mat_ord[i, ])) / max(sd(mat_ord[i, ]), 0.001)
}
mat_ord <- pmin(pmax(mat_ord, -3), 3)

# 列注释: 4组
group_label <- c(rep("HC", length(hc_ids)),
                 rep("Mild", length(mild_ids)),
                 rep("Moderate", length(mod_ids)),
                 rep("Severe", length(sev_ids)))
group_label <- group_label[1:ncol(mat_ord)]  # 对齐

ann_col <- data.frame(Group = factor(group_label, levels = c("HC","Mild","Moderate","Severe")),
                      row.names = colnames(mat_ord))

# 行注释
ann_row <- data.frame(
  Pattern = c("Linear_Down", "Mild_High", "Linear_Down", "Linear_Down",
              "Mild_High", "Linear_Down", "Linear_Down"),
  row.names = rownames(mat_ord)
)

ann_colors <- list(
  Group = c(HC = "#66C2A5", Mild = "#4393C3", Moderate = "#FDB863", Severe = "#D6604D"),
  Pattern = c(Linear_Down = "#2166AC", Mild_High = "#4393C3")
)

# 分隔线位置
gaps <- c(length(hc_ids),
          length(hc_ids) + length(mild_ids),
          length(hc_ids) + length(mild_ids) + length(mod_ids))

# 绘图
for (ext in c("pdf", "png")) {
  if (ext == "pdf") pdf(file.path(OUTPUT_DIR_S, "fig15_consensus7_HC_severity.pdf"), 16, 5.5)
  else png(file.path(OUTPUT_DIR_S, "fig15_consensus7_HC_severity.png"), 16, 5.5, units = "in", res = 300)
  pheatmap(mat_ord, annotation_col = ann_col, annotation_row = ann_row,
           annotation_colors = ann_colors,
           cluster_cols = FALSE, cluster_rows = TRUE, show_colnames = FALSE,
           fontsize_row = 11, fontsize = 9,
           color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
           breaks = seq(-3, 3, length.out = 101),
           main = "7 Consensus Peptides: HC → Mild → Moderate → Severe",
           gaps_col = gaps)
  dev.off()
}
cat("fig15 saved.\n")

# 同时打印各组均值，看HC的表达水平
cat("\n=== 各组log2(EF)均值 ===\n")
for (pep in both_pep) {
  gene <- pep_to_gene[pep]
  hc_mean   <- mean(ef_log2[pep, hc_idx])
  mild_mean <- mean(ef_log2[pep, colnames(ef_log2) %in% mild_ids])
  mod_mean  <- mean(ef_log2[pep, colnames(ef_log2) %in% mod_ids])
  sev_mean  <- mean(ef_log2[pep, colnames(ef_log2) %in% sev_ids])
  cat(sprintf("  %s: HC=%.2f → Mild=%.2f → Mod=%.2f → Sev=%.2f\n",
              gene, hc_mean, mild_mean, mod_mean, sev_mean))
}

# ==============================================================================
# 修正版: Stage 2 vs Stage 3 特征多维对比分析脚本
# ==============================================================================

suppressMessages({
  library(tidyverse)
  library(ggpubr)
  library(corrplot)
})

cat("开始重构表型数据与匹配序列...\n")

# 1. 动态重构临床表型数据 (Metadata)
# 把你的四个独立向量拼装成标准的表型数据框
pheno_data <- data.frame(
  SampleID = c(hc_ids, mild_ids, mod_ids, sev_ids),
  Group = c(rep("HC", length(hc_ids)), 
            rep("Mild", length(mild_ids)), 
            rep("Moderate", length(mod_ids)), 
            rep("Severe", length(sev_ids)))
)
# 设定因子的严格顺序，确保画图从左到右是疾病进展
pheno_data$Group <- factor(pheno_data$Group, levels = c("HC", "Mild", "Moderate", "Severe"))

# 2. 定位 Stage 3 的肽段序列与名称
stage3_seqs <- c(
  "MAQASRSGSLPPLVIVPPLRAQPGGTGEEQWERSRTGGLRWEVHCWPSGTSGGTPW",  # CCDC142
  "SNILPVHITSLDRADALYQKHAGHTLLQIPMGGKERMAGFPPLVAEDIMLKEGLGA",   # NOA1
  "PPVSESPVLSSVVSSITIPAVVSISTTSPSLQVPTSTSEIVVSSTALYPSVTVSAT",   # WNK1
  "LDKMMVDKDGDVTVTNDGATILSMMDVDHQIAKLMVELSKSQDDEIGDGTTGVVVL",   # CCT5
  "LKTIKKENIQQKAQLDSFVKSMSSLQNDRDRIVGDYQQLEERHLSIILEKDQLIQE",   # GOLGB1
  "ARLTVTRRFSQVLSALGLDEEQLLSEAGKVDREGTPRKPRSHRSMGVRMEHSPQRP",  # TSGA10IP
  "GSQAPARPPKPRPRRTAPEIHHRKPHGPEAALENVDAKIAKLMGEGYAFEEVKRAL"    # CBLB
)
stage3_names <- c("CCDC142", "NOA1", "WNK1", "CCT5", "GOLGB1", "TSGA10IP", "CBLB")
names(stage3_seqs) <- stage3_names


# 3. 自动反查 Stage 2 的肽段序列 (升级版：使用模糊匹配)
stage2_ids_target <- c("490659", "476496", "476500")

# 使用 grep 进行模糊查找，无视前缀或数据类型差异
match_idx <- grep(paste(stage2_ids_target, collapse="|"), as.character(pep_to_id))
stage2_seqs <- names(pep_to_id)[match_idx]

if(length(stage2_seqs) == 0) {
  stop("【致命错误】使用模糊匹配后，在 pep_to_id 中仍然找不到这3个ID。\n可能当前的 RData 环境中已经被过滤掉了（比如只保留了Stage1的11个）。\n请去 Stage 2 的结果表格里，找到 STMN4 和 QTRT1 对应的长长的氨基酸序列直接发给我！")
} else {
  cat("=> 成功找到 Stage 2 的序列！\n")
  # 提取对应的基因名作为标签
  stage2_names <- paste0(pep_to_gene[stage2_seqs], "_", pep_to_id[stage2_seqs])
  names(stage2_seqs) <- stage2_names
  print(stage2_names)
}

# 提取对应的基因名作为标签
stage2_names <- paste0(pep_to_gene[stage2_seqs], "_", pep_to_id[stage2_seqs])
names(stage2_seqs) <- stage2_names

# 合并两组特征
all_target_seqs <- c(stage3_seqs, stage2_seqs)

# 4. 从你的 ef_log2 矩阵中提取数据 (使用未z-score的原始对数表达量)
valid_seqs <- all_target_seqs[all_target_seqs %in% rownames(ef_log2)]
if(length(valid_seqs) < length(all_target_seqs)) {
  warning("有部分序列未在 ef_log2 中找到。")
}

# 提取表达量并转置
target_expr <- as.data.frame(t(ef_log2[valid_seqs, pheno_data$SampleID]))
# 将列名替换为好读的基因名
colnames(target_expr) <- names(valid_seqs)

# 与表型数据合并用于画图
plot_data <- target_expr %>%
  rownames_to_column("SampleID") %>%
  left_join(pheno_data, by = "SampleID")

cat("数据提取完成，开始绘制图表...\n")

# ------------------------------------------------------------------------------
# 5. 生成结果图表
# ------------------------------------------------------------------------------

# [输出 1] 表达趋势箱线图
plot_data_long <- plot_data %>%
  pivot_longer(cols = all_of(names(valid_seqs)), names_to = "Gene", values_to = "Expression")

trend_plot <- ggboxplot(plot_data_long, x = "Group", y = "Expression",
                        color = "Group", palette = "npg",
                        add = "jitter", facet.by = "Gene", scales = "free_y",
                        ncol = 5, title = "Stage 2 vs Stage 3 肽段表达轨迹比较") +
  stat_compare_means(method = "kruskal.test", label = "p.format", size = 3) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("Result_1_Expression_Trends.pdf", trend_plot, width = 14, height = 8)
cat("=> 已保存: Result_1_Expression_Trends.pdf\n")

# [输出 2 & 3] Spearman 相关性热图与矩阵
res_cor <- cor(target_expr, method = "spearman", use = "pairwise.complete.obs")
res_pval <- cor.mtest(target_expr, conf.level = 0.95, method = "spearman")$p

pdf("Result_2_Correlation_Heatmap.pdf", width = 8, height = 8)
corrplot(res_cor, p.mat = res_pval, method = "color", type = "upper", 
         sig.level = c(0.001, 0.01, 0.05), pch.cex = 0.9,
         insig = "label_sig", pch.col = "white", tl.col = "black", tl.srt = 45)
dev.off()
cat("=> 已保存: Result_2_Correlation_Heatmap.pdf\n")

write.csv(round(res_cor, 3), "Result_3_Correlation_Matrix.csv")
cat("=> 已保存: Result_3_Correlation_Matrix.csv\n")

cat("==============================================================\n")
cat("分析全部完成！请去你的当前目录查看 PDF 和 CSV 文件。\n")
cat("==============================================================\n")

# ==============================================================================
# 补充分析: 4个核心临床生化指标 (TG, TC, HCT, TBil) 在疾病进展中的演变轨迹
# ==============================================================================
cat("\n开始绘制核心临床生化指标演变轨迹...\n")

suppressMessages({
  library(tidyverse)
  library(ggpubr)
})

# 1. 直接从 Sec 0 已经加载的全量数据 biochem_raw 中提取 
target_clin_cols <- c(
  "甘油三酯（0-1.7）" = "TG",
  "总胆固醇（0-5.18）" = "TC",
  "红细胞压积（35-45）" = "HCT",
  "总胆红素（3.4-20.5）" = "TBil"
)

# 提取需要的列并重命名
clin_target_df <- biochem_raw[, c("序号", names(target_clin_cols))]
colnames(clin_target_df) <- c("SampleID", as.character(target_clin_cols))
clin_target_df$SampleID <- as.character(clin_target_df$SampleID)

# 提取纯粹的英文字符串向量
target_names <- as.character(target_clin_cols)

# 【核心修复】：强制将目标列转换为数值型 (消除字符与数值混合的报错)
clin_target_df <- clin_target_df %>%
  mutate(across(all_of(target_names), ~ suppressWarnings(as.numeric(.))))

# 2. 转换数据格式并与 pheno_data 合并
plot_clin_data <- pheno_data %>%
  left_join(clin_target_df, by = "SampleID") %>%
  pivot_longer(cols = all_of(target_names), names_to = "Indicator", values_to = "Value") %>%
  drop_na(Value) 

# 固定分面图的排列顺序
plot_clin_data$Indicator <- factor(plot_clin_data$Indicator, levels = target_names)

# 3. 绘制箱线图
clin_trend_plot <- ggboxplot(plot_clin_data, x = "Group", y = "Value",
                             color = "Group", palette = "jco",
                             add = "jitter", facet.by = "Indicator", scales = "free_y",
                             ncol = 4, title = "Stage 3 核心临床生化指标在疾病进展中的演变轨迹") +
  stat_compare_means(method = "kruskal.test", label = "p.format", size = 3) +
  theme_bw() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(size = 12, face = "bold"),
        strip.background = element_rect(fill = "#EFEFEF"),
        legend.position = "none")

# 4. 保存输出
clin_plot_filename <- file.path(OUTPUT_DIR_S, "Result_5_Clinical_Indicators_Trends.pdf")
ggsave(clin_plot_filename, clin_trend_plot, width = 12, height = 5)

cat("=> 临床生化指标演变图已成功保存:", clin_plot_filename, "\n")
cat("==============================================================\n")
cat("至此，Stage 3 补充分析所有图表与数据均已生成完毕！\n")
cat("==============================================================\n")