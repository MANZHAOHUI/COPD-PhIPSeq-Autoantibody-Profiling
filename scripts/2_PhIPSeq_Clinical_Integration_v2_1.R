################################################################################
#
#  PhIP-Seq × Clinical Data 联合分类器（第二阶段分析）
#  Peptide Panel + Clinical Metadata Integration for COPD Risk Prediction
#
#  项目编号: LCKY-2024-035
#  作者: Zhaohui (Marvin) Man
#  日期: 2026年3月
#
#  前置条件:
#    必须先运行 PhIPSeq_EF_Pipeline_v3.R（第一阶段），生成:
#      - results_ef/PhIPseq_EF_v3.RData
#      - results_ef/ELISA_panel_final_11.csv
#
#  输入数据:
#    (1) 11条精选肽段的EF值（来自第一阶段）
#    (2) 临床元数据: 35项血常规+生化指标（含参考范围）
#    (3) 分组: COPD(50) vs HC(50)
#
#  分析目标:
#    评估肽段+临床指标联合模型相对于单独模型的增量诊断价值
#    确定对COPD分类贡献最大的变量（临床+肽段）
#
#  分析架构（6个Section）:
#    Sec 1: 加载环境与数据
#    Sec 2: 临床指标预处理（连续值+参考范围分类）
#    Sec 3: 特征矩阵构建（4组: 仅临床/仅肽段/联合/仅协变量）
#    Sec 4: 多分类器比较（LASSO/XGBoost/RF，嵌套CV）
#    Sec 5: SHAP解释（winner分类器）
#    Sec 6: 可视化与输出
#
#  肽段组合筛选过程摘要（第一阶段 → 本阶段的输入）:
#    646,540条肽段 → 5,592条（≥10%阳性率, Vazquez eLife 2022标准）
#    → 92个候选（Wilcoxon+Fisher双检验GradeI/II/III + Gold/Silver/Bronze）
#    → 32条组合（客户6条+WGCNA hub+mRMR）
#    → 11条精选（n_support≥2: LASSO非零系数 + SHAP>0 + 双检验置信度 + 阳性率）
#    CV AUC: 客户6条=0.822 → 11条=0.941 → 32条=0.969
#    → 11条是最优性价比（6→11增加0.119, 11→32仅增加0.028）
#
#  参考文献:
#    [1] Vazquez SE et al. eLife 2022;11:e78550.
#        → PhIP-Seq logistic regression classifier
#    [2] Chen T, Guestrin C. KDD 2016.
#        → XGBoost
#    [3] Breiman L. Machine Learning 2001;45(1):5-32.
#        → Random Forest
#    [4] Lundberg SM, Lee SI. NeurIPS 2017.
#        → SHAP
#    [5] Friedman J et al. J Stat Softw 2010;33(1):1-22.
#        → glmnet (LASSO/Elastic Net)
#    [6] Front Med 2025;12:1616712.
#        → LASSO + XGBoost + SHAP for COPD AECOPD prediction using
#          blood test biomarkers (MLR, NLR, PLR, CRP)
#    [7] Sci Rep 2025;15:09439.
#        → XGBoost + SHAP on routine blood + biochemical tests
#          for neurological disease diagnosis (AUC=0.978)
#    [8] BMC Infect Dis 2025;25:12029.
#        → GBM + LASSO + SHAP on CBC for TB diagnosis (AUC=0.831)
#    [9] BMC Public Health 2023;23:17477.
#        → XGBoost on CBC for COVID-19 classification
#
#  关键设计决策:
#    (1) 临床指标保留连续值（不做定性化）
#        理由: 定性化（高/正常/低）丢弃信息量。分类器直接处理连续值，
#        通过SHAP dependence plot可展示"淋巴细胞>X时风险增加"的临床
#        解读效果——兼顾信息量和可解释性。[7]使用52个连续血常规/生化
#        指标直接输入XGBoost达到AUC=0.978。
#
#    (2) Age和Sex作为特征纳入分类器
#        理由: 它们本身是COPD的重要风险因素。在SHAP中如果Age贡献最大，
#        说明当前数据中年龄混杂是主要驱动力——这本身是重要发现。
#        同时提供去除Age/Sex后的纯信号模型对比。
#
#    (3) 分类器选择基于第一阶段结果
#        第一阶段: LASSO(0.958) > RF(0.950) > XGBoost(0.905)
#        LASSO在小样本(n=100)中表现最好且可解释性最强。
#        保留XGBoost用于SHAP解释（SHAP原生支持XGBoost）。
#        保留RF作为稳健性参考。
#
#    (4) 验证策略: 分层5折10重复CV（与第一阶段一致）
#        理由: n=100太小，不适合train/test split（信息损失大）。
#        重复CV提供AUC分布的稳健估计。[8]和[9]均使用类似策略。
#
#    (5) 缺失值处理: TP/AGRatio/Albumin仅50个样本有值（均为COPD组）
#        → 排除这3列（50%缺失且完全与Disease共线）
#
################################################################################


# ==============================================================================
# SECTION 1: 加载环境与数据
# ==============================================================================

cat("============================================================\n")
cat("PhIP-Seq × Clinical 联合分类器\n")
cat("============================================================\n\n")

cat("SECTION 1: 加载数据...\n")

# --- 1a: 加载第一阶段结果 ---
STAGE1_RDATA <- "results_ef/PhIPseq_EF_v3.RData"
if (file.exists(STAGE1_RDATA)) {
  load(STAGE1_RDATA)
  cat("  已加载第一阶段RData\n")
} else {
  stop("未找到第一阶段RData: ", STAGE1_RDATA,
       "\n请先运行PhIPSeq_EF_Pipeline_v3.R")
}

OUTPUT_DIR2 <- "results_clinical"
if (!dir.exists(OUTPUT_DIR2)) dir.create(OUTPUT_DIR2, recursive = TRUE)

# --- 1b: 加载R包 ---
needed <- c("dplyr","ggplot2","ggrepel","glmnet","xgboost","randomForest",
            "pROC","caret","SHAPforxgboost","pheatmap","gridExtra",
            "RColorBrewer","scales","reshape2")
for (pkg in needed) suppressPackageStartupMessages(library(pkg, character.only=TRUE))
select <- dplyr::select; filter <- dplyr::filter

# --- 1c: 精选11条panel ---
panel_11 <- read.csv("results_ef/ELISA_panel_final_11.csv", fileEncoding="UTF-8")
panel_peps_11 <- panel_11$Peptide
cat(sprintf("  精选panel: %d条肽段\n", length(panel_peps_11)))

# --- 1d: 确认EF矩阵和临床数据 ---
stopifnot(exists("ef_log2"), exists("design_df"))
labels <- design_df$Disease_binary
cat(sprintf("  样本: %d (COPD=%d, HC=%d)\n\n", length(labels), sum(labels==1), sum(labels==0)))


# ==============================================================================
# SECTION 2: 临床指标预处理
#
# 35项血常规+生化指标，保留连续值。
# 排除>20%缺失的列（TP, AGRatio, Albumin仅50个样本有值）。
# 参考范围从Excel表头提取，用于SHAP解读阶段（非特征工程）。
#
# 不做定性化（高/正常/低）——原因:
#   [7] Sci Rep 2025: 直接用52个连续血常规/生化指标输入XGBoost,
#       AUC=0.978。定性化会将连续信息压缩为2-3个类别，
#       丢失"淋巴细胞1.5 vs 2.5 vs 3.2"之间的梯度信息。
#   分类器（尤其是树模型）通过分裂点自然处理连续值中的
#   "正常/高/低"边界——无需人工预定义。
#   SHAP dependence plot可以在事后展示每个变量的非线性效应，
#   供临床医生直接解读。
# ==============================================================================

cat("SECTION 2: 临床指标预处理...\n")

# 临床指标列名（从cleaned_metadata_100samples.csv）
clinical_cols <- c("TBil","BUN","TG","ALT","Glucose","Creatinine","AST","TC",
                    "WBC","RBC","MCV","MCH","MCHC","HCT","Hb","PLT",
                    "Mono_pct","Mono_abs","RDW_SD","RDW_CV",
                    "Lymph_pct","Lymph_abs","MPV",
                    "Baso_pct","Baso_abs","Eos_pct","Eos_abs",
                    "PDW","PCT","Neut_pct","Neut_abs","PLCR")

# 排除的列（>20%缺失: TP, AGRatio, Albumin仅COPD组有值）
excluded_cols <- c("TP", "AGRatio", "Albumin")
cat(sprintf("  排除(>20%%缺失): %s\n", paste(excluded_cols, collapse=", ")))

# 提取临床矩阵
clin_available <- intersect(clinical_cols, colnames(design_df))
clin_mat <- as.matrix(design_df[, clin_available])
cat(sprintf("  临床指标: %d项\n", ncol(clin_mat)))

# 检查缺失
na_pct <- colMeans(is.na(clin_mat))
if (any(na_pct > 0)) {
  cat("  缺失情况:\n")
  for (col in names(na_pct)[na_pct > 0]) {
    cat(sprintf("    %s: %.0f%%缺失\n", col, na_pct[col]*100))
  }
  # 中位数填补（仅对少量缺失）
  for (j in 1:ncol(clin_mat)) {
    na_idx <- is.na(clin_mat[, j])
    if (any(na_idx)) {
      clin_mat[na_idx, j] <- median(clin_mat[!na_idx, j])
    }
  }
  cat("  中位数填补完成\n")
}

# 标准化（z-score，供LASSO使用；XGBoost/RF不需要但不影响）
clin_scaled <- scale(clin_mat)

# 参考范围字典（从Excel表头提取，用于SHAP解读）
ref_ranges <- list(
  TBil = c(3.4, 20.5),    BUN = c(3.1, 9.5),     TG = c(0, 1.7),
  ALT = c(9, 50),         Glucose = c(3.9, 6.1),  Creatinine = c(57, 97),
  AST = c(15, 40),        TC = c(0, 5.18),
  WBC = c(3.5, 9.5),      RBC = c(3.8, 5.1),     MCV = c(82, 100),
  MCH = c(27, 34),        MCHC = c(316, 354),     HCT = c(35, 45),
  Hb = c(115, 150),       PLT = c(125, 350),
  Mono_pct = c(3, 10),    Mono_abs = c(0.1, 0.6),
  RDW_SD = c(39, 53.9),   RDW_CV = c(11.9, 14.5),
  Lymph_pct = c(20, 50),  Lymph_abs = c(1.1, 3.2), MPV = c(6.8, 13.5),
  Baso_pct = c(0, 1),     Baso_abs = c(0, 0.06),
  Eos_pct = c(0.4, 8.0),  Eos_abs = c(0.02, 0.52),
  PDW = c(10, 18),        PCT = c(0.11, 0.28),
  Neut_pct = c(40, 75),   Neut_abs = c(1.8, 6.3), PLCR = c(19.1, 47)
)

cat(sprintf("  参考范围: %d项已录入\n\n", length(ref_ranges)))


# ==============================================================================
# SECTION 3: 特征矩阵构建（5组对比）
#
# 5组模型对比，逐步量化每类特征的增量价值:
#   M1: 仅Age+Sex+Smoking（基线，3个特征）
#   M2: 仅临床指标（32个特征，不含Age/Sex/Smoking）
#   M3: 仅肽段（11条log2EF）
#   M4: 临床+肽段（32+11=43个特征）
#   M5: Age+Sex+Smoking+临床+肽段（3+32+11=46个，全模型）
# ==============================================================================

cat("SECTION 3: 特征矩阵构建...\n")

# 肽段特征（连续log2EF）
X_pep <- t(ef_log2[panel_peps_11, ])
colnames(X_pep) <- paste0("pep_", panel_11$Peptide_ID)

# 协变量
X_cov <- cbind(Age = design_df$Age_z,
               Sex = design_df$Sex_binary,
               Smoking = design_df$Smoking_binary)

# 5组特征矩阵
models <- list(
  M1_cov_only   = X_cov,
  M2_clin_only  = clin_scaled,
  M3_pep_only   = X_pep,
  M4_clin_pep   = cbind(clin_scaled, X_pep),
  M5_full       = cbind(X_cov, clin_scaled, X_pep)
)

cat("  特征矩阵:\n")
for (nm in names(models)) {
  cat(sprintf("    %s: %d特征\n", nm, ncol(models[[nm]])))
}
cat("\n")


# ==============================================================================
# SECTION 4: 多分类器比较
#
# 3种分类器 × 5组特征 = 15个模型
# 评估: 分层5折10重复CV
#
# 分类器选择依据（基于第一阶段结果和文献）:
#   LASSO logistic: 第一阶段最佳(AUC=0.958)，小样本稳健
#     [1] Vazquez eLife 2022, [5] Friedman J Stat Softw 2010
#   XGBoost: 非线性交互，SHAP原生支持
#     [2] Chen KDD 2016, [6] Front Med 2025 (COPD AECOPD预测)
#   Random Forest: 稳健baseline，不易过拟合
#     [3] Breiman Machine Learning 2001
#
# 注意: n=100，小样本容易过拟合。
# XGBoost参数保守设置（max_depth=3, eta=0.1, min_child_weight=3）
# 以避免过拟合。[6]在COPD预测中使用类似保守参数。
# ==============================================================================

cat("SECTION 4: 多分类器比较...\n")

set.seed(42)
n_rep <- 10; n_fold <- 5

# 辅助函数
run_cv <- function(X, y, method, n_rep=10, n_fold=5) {
  aucs <- c()
  for (rep in 1:n_rep) {
    folds <- createFolds(factor(y), k=n_fold, list=TRUE)
    for (fi in 1:n_fold) {
      ti <- folds[[fi]]; tri <- setdiff(seq_along(y), ti)
      
      if (method == "LASSO") {
        fit <- cv.glmnet(X[tri,,drop=FALSE], y[tri], family="binomial", alpha=1, nfolds=5)
        pred <- predict(fit, X[ti,,drop=FALSE], s="lambda.min", type="response")[,1]
      } else if (method == "XGBoost") {
        dtrain <- xgb.DMatrix(data=X[tri,,drop=FALSE], label=y[tri])
        dtest <- xgb.DMatrix(data=X[ti,,drop=FALSE], label=y[ti])
        params <- list(objective="binary:logistic", eval_metric="auc",
                       max_depth=3, eta=0.1, subsample=0.8,
                       colsample_bytree=0.8, min_child_weight=3)
        mdl <- xgb.train(params, dtrain, nrounds=100, verbose=0)
        pred <- predict(mdl, dtest)
      } else if (method == "RF") {
        rf <- randomForest(x=X[tri,,drop=FALSE], y=factor(y[tri]),
                            ntree=500, mtry=max(1, floor(sqrt(ncol(X)))),
                            importance=FALSE)
        pred <- predict(rf, X[ti,,drop=FALSE], type="prob")[,2]
      }
      
      aucs <- c(aucs, as.numeric(auc(roc(y[ti], pred, quiet=TRUE))))
    }
  }
  c(mean=mean(aucs), sd=sd(aucs))
}

# 运行15个模型
methods <- c("LASSO", "XGBoost", "RF")
results_grid <- expand.grid(Model=names(models), Classifier=methods,
                             stringsAsFactors=FALSE)
results_grid$AUC_mean <- NA
results_grid$AUC_sd <- NA

cat("  运行15个模型（每个50折CV）...\n")
for (i in 1:nrow(results_grid)) {
  m <- results_grid$Model[i]
  c <- results_grid$Classifier[i]
  cat(sprintf("    %s × %s...", m, c))
  res <- run_cv(models[[m]], labels, c, n_rep, n_fold)
  results_grid$AUC_mean[i] <- res["mean"]
  results_grid$AUC_sd[i] <- res["sd"]
  cat(sprintf(" AUC=%.3f±%.3f\n", res["mean"], res["sd"]))
}

cat("\n  === 完整结果矩阵 ===\n")
results_wide <- results_grid %>%
  mutate(AUC = sprintf("%.3f±%.3f", AUC_mean, AUC_sd)) %>%
  select(Model, Classifier, AUC) %>%
  tidyr::pivot_wider(names_from=Classifier, values_from=AUC)
print(as.data.frame(results_wide))

write.csv(results_grid, file.path(OUTPUT_DIR2, "classifier_grid_results.csv"),
          row.names=FALSE)

# 找出winner
best_idx <- which.max(results_grid$AUC_mean)
winner_model <- results_grid$Model[best_idx]
winner_clf <- results_grid$Classifier[best_idx]
cat(sprintf("\n  Winner: %s × %s (AUC=%.3f)\n\n",
            winner_model, winner_clf, results_grid$AUC_mean[best_idx]))


# ==============================================================================
# SECTION 5: 模型解释（双方法: LASSO系数 + XGBoost SHAP）
#
# 使用M4（临床+肽段，不含Age/Sex/Smoking协变量），
# 以直接反映临床指标和肽段对COPD分类的真实贡献，不被Age主导。
#
# 5a: LASSO系数排名 — 线性模型的特征重要性
#     LASSO是第一阶段和本阶段的最佳分类器，
#     非零系数的绝对值直接反映特征的线性判别贡献。
#     [5] Friedman J Stat Softw 2010 (glmnet)
#
# 5b: XGBoost + SHAP — 非线性模型的特征重要性
#     SHAP原生支持XGBoost，dependence plot展示非线性效应。
#     [4] Lundberg & Lee NeurIPS 2017
#     [6] Front Med 2025: SHAP waterfall plot用于COPD AECOPD预测
#     [7] Sci Rep 2025: SHAP summary+heatmap用于神经疾病诊断
#
# 使用M4而非M5的理由:
#   M5全模型中Age的SHAP=2.09（占总SHAP的~70%），远超所有其他特征，
#   表明当前队列存在显著年龄混杂。M4排除协变量后，
#   SHAP排名才能揭示临床指标和肽段的真实鉴别力。
#   Age主导效应作为重要发现在报告中讨论，但不影响SHAP可视化。
# ==============================================================================

cat("SECTION 5: 模型解释（M4: 临床+肽段）...\n")

X_m4 <- models[["M4_clin_pep"]]
n_features_m4 <- ncol(X_m4)

# --- 5a: LASSO系数排名 ---
cat("  5a: LASSO系数排名...\n")
set.seed(42)
lasso_m4 <- cv.glmnet(X_m4, labels, family="binomial", alpha=1, nfolds=10)

# 提取非零系数
lasso_coefs_m4 <- coef(lasso_m4, s="lambda.min")
# 辅助函数: 肽段Label去重（QTRT1有两条肽段，加Peptide_ID后缀）
make_unique_label <- function(feature, gene, peptide_id) {
  lab <- ifelse(grepl("^pep_", feature),
                gene[match(gsub("pep_", "", feature), peptide_id)],
                feature)
  # 对重复的基因名加上Peptide_ID
  dup <- duplicated(lab) | duplicated(lab, fromLast=TRUE)
  lab[dup] <- paste0(lab[dup], " (", gsub("pep_", "", feature[dup]), ")")
  lab
}

lasso_df <- data.frame(
  Feature = rownames(lasso_coefs_m4)[-1],  # 去掉Intercept
  Coef = as.numeric(lasso_coefs_m4[-1, 1]),
  stringsAsFactors = FALSE
) %>% mutate(
  abs_coef = abs(Coef),
  Type = ifelse(grepl("^pep_", Feature), "Peptide", "Clinical"),
  Label = make_unique_label(Feature, panel_11$GeneName, panel_11$Peptide_ID),
  Direction = ifelse(Coef > 0, "Up_in_COPD", "Down_in_COPD"),
  nonzero = Coef != 0
) %>% arrange(desc(abs_coef))

n_nonzero <- sum(lasso_df$nonzero)
cat(sprintf("  LASSO lambda.min: %.4f\n", lasso_m4$lambda.min))
cat(sprintf("  非零特征: %d / %d\n", n_nonzero, nrow(lasso_df)))
cat("  LASSO Top 15 (非零系数):\n")
print(as.data.frame(lasso_df %>% filter(nonzero) %>% head(15) %>%
                      select(Label, Type, Coef, Direction)))
cat("\n")

write.csv(lasso_df, file.path(OUTPUT_DIR2, "LASSO_M4_coefficients.csv"),
          row.names=FALSE)

# --- 5b: XGBoost + SHAP ---
cat("  5b: XGBoost SHAP (M4)...\n")
dtrain_m4 <- xgb.DMatrix(data=X_m4, label=labels)
params <- list(objective="binary:logistic", eval_metric="auc",
               max_depth=3, eta=0.1, subsample=0.8,
               colsample_bytree=0.8, min_child_weight=3)
xgb_m4 <- xgb.train(params, dtrain_m4, nrounds=100, verbose=0)

shap_m4 <- shap.values(xgb_model=xgb_m4, X_train=X_m4)

# SHAP重要性排名
shap_imp_m4 <- data.frame(
  Feature = colnames(X_m4),
  mean_abs_shap = colMeans(abs(shap_m4$shap_score[, 1:n_features_m4])),
  stringsAsFactors = FALSE
) %>% mutate(
  Type = ifelse(grepl("^pep_", Feature), "Peptide", "Clinical"),
  Label = make_unique_label(Feature, panel_11$GeneName, panel_11$Peptide_ID)
) %>% arrange(desc(mean_abs_shap))

cat("  SHAP Top 20 (M4):\n")
print(as.data.frame(shap_imp_m4 %>% head(20) %>% select(Label, Type, mean_abs_shap)))
cat("\n")

# 各类型的平均SHAP
cat("  各类型平均SHAP:\n")
shap_imp_m4 %>% group_by(Type) %>%
  summarise(mean_shap = mean(mean_abs_shap),
            max_shap = max(mean_abs_shap),
            n_features = n(), .groups="drop") %>%
  arrange(desc(mean_shap)) %>% as.data.frame() %>% print()
cat("\n")

# --- 5c: LASSO vs SHAP一致性分析 ---
cat("  5c: LASSO vs SHAP consistency...\n")
consensus <- merge(
  lasso_df %>% filter(nonzero) %>% select(Feature, Label, Type, abs_coef, Direction),
  shap_imp_m4 %>% select(Feature, mean_abs_shap),
  by="Feature", all=TRUE
) %>% mutate(
  # 补全Label和Type（来自shap_imp_m4中有但lasso_df中没有的特征）
  Label = ifelse(is.na(Label),
                  make_unique_label(Feature, panel_11$GeneName, panel_11$Peptide_ID),
                  Label),
  Type = ifelse(is.na(Type),
                 ifelse(grepl("^pep_", Feature), "Peptide", "Clinical"),
                 Type),
  abs_coef = replace(abs_coef, is.na(abs_coef), 0),
  mean_abs_shap = replace(mean_abs_shap, is.na(mean_abs_shap), 0),
  rank_lasso = rank(-abs_coef, ties.method="min"),
  rank_shap = rank(-mean_abs_shap, ties.method="min"),
  mean_rank = (rank_lasso + rank_shap) / 2,
  in_lasso = abs_coef > 0,
  in_shap_top15 = rank_shap <= 15,
  consensus_tier = case_when(
    in_lasso & in_shap_top15 ~ "Both",
    in_lasso ~ "LASSO only",
    in_shap_top15 ~ "SHAP only",
    TRUE ~ "Neither"
  )
) %>% arrange(mean_rank)

cat("  双方法一致的Top特征:\n")
print(as.data.frame(consensus %>% filter(consensus_tier == "Both") %>%
                      select(Label, Type, abs_coef, mean_abs_shap, rank_lasso, rank_shap)))
cat("\n")

write.csv(shap_imp_m4, file.path(OUTPUT_DIR2, "SHAP_M4_model.csv"),
          row.names=FALSE)
write.csv(consensus, file.path(OUTPUT_DIR2, "LASSO_SHAP_consensus.csv"),
          row.names=FALSE)

# 保留旧变量名的兼容性（Section 6用）
shap_imp_full <- shap_imp_m4
shap_full <- shap_m4
X_full <- X_m4
n_features <- n_features_m4


# ==============================================================================
# SECTION 6: Visualization
#
# ALL labels in English to avoid CJK font issues in PDF output.
# Unique labels for duplicate gene names (e.g., QTRT1 #476496 vs #476500).
# ==============================================================================

cat("SECTION 6: Visualization...\n")

# --- Fig C1: 5x3 AUC Heatmap ---
cat("  C1: AUC heatmap...\n")
auc_mat <- results_grid %>%
  select(Model, Classifier, AUC_mean) %>%
  tidyr::pivot_wider(names_from=Classifier, values_from=AUC_mean) %>%
  tibble::column_to_rownames("Model") %>% as.matrix()

# 行名可读化
rownames(auc_mat) <- c("M1: Covariates only",
                        "M2: Clinical only",
                        "M3: Peptides only",
                        "M4: Clinical + Peptides",
                        "M5: Full model")

pdf(file.path(OUTPUT_DIR2, "figC1_AUC_heatmap.pdf"), width=8, height=5)
pheatmap(auc_mat, display_numbers=TRUE, number_format="%.3f",
         color=colorRampPalette(c("#F7FBFF","#2166AC"))(50),
         cluster_rows=FALSE, cluster_cols=FALSE,
         main="5 Feature Sets x 3 Classifiers: CV AUC Comparison",
         fontsize_number=12)
dev.off()

# --- Fig C2: SHAP Summary (M4, top 20) ---
cat("  C2: SHAP summary (M4)...\n")
# 用唯一Label替换列名
X_full_labeled <- X_full
label_map <- shap_imp_full$Label
names(label_map) <- shap_imp_full$Feature
colnames(X_full_labeled) <- label_map[colnames(X_full)]

shap_full_labeled <- shap_full
shap_score_names <- c(
  label_map[colnames(X_full)],
  if(ncol(shap_full$shap_score) > n_features) "BIAS" else NULL
)
colnames(shap_full_labeled$shap_score) <- shap_score_names

shap_long <- shap.prep(shap_contrib=shap_full_labeled$shap_score,
                        X_train=X_full_labeled)
top20_labels <- shap_imp_full$Label[1:min(20, nrow(shap_imp_full))]
shap_top20 <- shap_long %>% filter(variable %in% top20_labels)

pdf(file.path(OUTPUT_DIR2, "figC2_SHAP_summary_M4.pdf"), width=10, height=8)
shap.plot.summary(shap_top20) +
  labs(title="SHAP Feature Importance (M4: Clinical + Peptides, without Age/Sex/Smoking)")
dev.off()

# --- Fig C3: SHAP by Type (Clinical vs Peptide) ---
cat("  C3: SHAP type comparison...\n")
type_summary <- shap_imp_full %>%
  group_by(Type) %>%
  summarise(total_shap = sum(mean_abs_shap), .groups="drop") %>%
  mutate(pct = total_shap / sum(total_shap) * 100)

pC3 <- ggplot(type_summary, aes(reorder(Type, total_shap), total_shap, fill=Type)) +
  geom_col(width=0.6) +
  geom_text(aes(label=sprintf("%.1f%%", pct)), hjust=-0.1, size=4) +
  scale_fill_manual(values=c("Clinical"="#4393C3", "Peptide"="#D6604D")) +
  coord_flip() +
  labs(title="Clinical vs Peptide: Total SHAP Contribution (M4)",
       x="", y="Total mean |SHAP|") +
  theme_minimal(base_size=12) + theme(legend.position="none")
ggsave(file.path(OUTPUT_DIR2, "figC3_SHAP_type_contribution_M4.pdf"), pC3, width=8, height=4)

# --- Fig C4: SHAP Dependence Plots (top 3 Clinical + top 3 Peptide) ---
# Bug fix: color_feature="auto" can cause row mismatch in SHAPforxgboost.
# Solution: tryCatch with fallback to self-coloring.
cat("  C4: SHAP dependence plots...\n")
top3_clin <- shap_imp_full %>% filter(Type=="Clinical") %>% head(3) %>% pull(Label)
top3_pep  <- shap_imp_full %>% filter(Type=="Peptide") %>% head(3) %>% pull(Label)

for (feat in c(top3_clin, top3_pep)) {
  fn_clean <- gsub("[^A-Za-z0-9]", "_", feat)
  
  p <- tryCatch({
    shap.plot.dependence(shap_long, x=feat, color_feature="auto",
                          smooth=FALSE, jitter_width=0.1, alpha=0.7) +
      labs(title=paste0("SHAP Dependence: ", feat))
  }, error = function(e) {
    cat(sprintf("    [WARN] color_feature='auto' failed for %s, using self-color\n", feat))
    shap.plot.dependence(shap_long, x=feat, color_feature=feat,
                          smooth=FALSE, jitter_width=0.1, alpha=0.7) +
      labs(title=paste0("SHAP Dependence: ", feat))
  })
  
  ggsave(file.path(OUTPUT_DIR2, paste0("figC4_shap_dep_", fn_clean, ".pdf")),
         p, width=7, height=5)
}

# --- Fig C5: AUC Increment Bar (LASSO) ---
cat("  C5: AUC increment bar...\n")
lasso_results <- results_grid %>% filter(Classifier=="LASSO") %>%
  arrange(match(Model, c("M1_cov_only","M2_clin_only","M3_pep_only","M4_clin_pep","M5_full")))

pC5 <- ggplot(lasso_results,
              aes(factor(Model, levels=c("M1_cov_only","M2_clin_only","M3_pep_only","M4_clin_pep","M5_full")),
                  AUC_mean,
                  fill=Model)) +
  geom_col(width=0.6) +
  geom_errorbar(aes(ymin=AUC_mean-AUC_sd, ymax=pmin(AUC_mean+AUC_sd,1)), width=0.2) +
  geom_text(aes(label=sprintf("%.3f", AUC_mean)), vjust=-0.5, size=3.5) +
  scale_fill_manual(values=c("M1_cov_only"="grey60","M2_clin_only"="#4393C3",
                              "M3_pep_only"="#D6604D","M4_clin_pep"="#8B5CF6","M5_full"="#059669")) +
  scale_x_discrete(labels=c("M1: Covariates\n(Age+Sex+Smoking)",
                              "M2: Clinical\n(32 markers)",
                              "M3: Peptides\n(11 peptides)",
                              "M4: Clin+Pep\n(43 features)",
                              "M5: Full\n(46 features)")) +
  ylim(0, 1.1) +
  labs(title="LASSO Classifier: Incremental AUC by Feature Set", y="CV AUC", x="") +
  theme_minimal(base_size=11) + theme(legend.position="none")
ggsave(file.path(OUTPUT_DIR2, "figC5_AUC_increment_lasso.pdf"), pC5, width=9, height=5)

# --- Fig C6: ROC Comparison ---
graphics.off()
cat("  C6: ROC comparison...\n")
pdf(file.path(OUTPUT_DIR2, "figC6_ROC_comparison.pdf"), width=7, height=7)

roc_list <- list()
for (nm in names(models)) {
  X <- models[[nm]]
  fit <- cv.glmnet(X, labels, family="binomial", alpha=1, nfolds=10)
  pred <- predict(fit, X, s="lambda.min", type="response")[,1]
  roc_list[[nm]] <- roc(labels, pred, quiet=TRUE)
}

col_map <- c(M1_cov_only="grey60", M2_clin_only="#4393C3",
              M3_pep_only="#D6604D", M4_clin_pep="#8B5CF6", M5_full="#059669")
lty_map <- c(1,1,1,2,2)

plot(roc_list[["M1_cov_only"]], col=col_map[1], lwd=1.5,
     main="LASSO ROC: 5 Feature Sets Comparison")
for (i in 2:5) {
  plot(roc_list[[names(models)[i]]], col=col_map[i], lwd=ifelse(i>=4,2,1.5),
       lty=lty_map[i], add=TRUE)
}
legend("bottomright",
  legend=sapply(names(models), function(nm)
    sprintf("%s AUC=%.3f", nm, auc(roc_list[[nm]]))),
  col=col_map, lwd=c(1.5,1.5,1.5,2,2), lty=lty_map, cex=0.8)
dev.off()

# --- Fig C7: LASSO Coefficient Ranking (M4) ---
cat("  C7: LASSO coefficient ranking...\n")
lasso_plot_df <- lasso_df %>% filter(nonzero) %>%
  mutate(Label = factor(Label, levels=rev(Label)))  # unique Labels, safe to factor

pC7 <- ggplot(lasso_plot_df, aes(Label, abs_coef, fill=Type)) +
  geom_col(width=0.6) +
  geom_text(aes(label=sprintf("%.3f", Coef)),
            hjust=ifelse(lasso_plot_df$Coef > 0, -0.1, 1.1), size=3) +
  scale_fill_manual(values=c("Clinical"="#4393C3", "Peptide"="#D6604D")) +
  coord_flip() +
  labs(title="LASSO Non-zero Coefficients (M4: Clinical + Peptides)",
       subtitle=sprintf("lambda.min=%.4f, %d/%d non-zero features",
                         lasso_m4$lambda.min, n_nonzero, nrow(lasso_df)),
       x="", y="|LASSO Coefficient|") +
  theme_minimal(base_size=11) + theme(legend.position="bottom")
ggsave(file.path(OUTPUT_DIR2, "figC7_LASSO_coefficients_M4.pdf"), pC7, width=9, height=6)

# --- Fig C8: LASSO vs SHAP Scatter ---
cat("  C8: LASSO vs SHAP consistency...\n")
consensus_plot <- consensus %>% filter(abs_coef > 0 | mean_abs_shap > 0)

pC8 <- ggplot(consensus_plot, aes(abs_coef, mean_abs_shap)) +
  geom_point(aes(color=Type, shape=consensus_tier), size=3, alpha=0.8) +
  ggrepel::geom_text_repel(aes(label=Label), size=2.8, max.overlaps=20) +
  scale_color_manual(values=c("Clinical"="#4393C3", "Peptide"="#D6604D"),
                     na.value="grey50") +
  scale_shape_manual(values=c("Both"=16, "LASSO only"=17, "SHAP only"=15, "Neither"=4),
                     na.value=4) +
  labs(title="LASSO Coefficient vs SHAP Importance (M4)",
       x="|LASSO Coefficient|", y="Mean |SHAP value|",
       color="Feature Type", shape="Method Agreement") +
  theme_minimal(base_size=11)
ggsave(file.path(OUTPUT_DIR2, "figC8_LASSO_vs_SHAP_M4.pdf"), pC8, width=9, height=7)

cat("  Visualization complete.\n\n")


# ==============================================================================
# 总结
# ==============================================================================

cat("============================================================\n")
cat("分析完成\n")
cat("============================================================\n\n")

cat("=== 5×3 模型AUC ===\n")
print(as.data.frame(results_wide))

cat(sprintf("\n=== Winner: %s × %s (AUC=%.3f) ===\n",
            winner_model, winner_clf, results_grid$AUC_mean[best_idx]))

cat("\n=== SHAP Top 5 (M4: 临床+肽段) ===\n")
print(as.data.frame(shap_imp_full %>% head(5) %>% select(Label, Type, mean_abs_shap)))

cat("\n=== LASSO非零系数 Top 5 (M4) ===\n")
print(as.data.frame(lasso_df %>% filter(nonzero) %>% head(5) %>%
                      select(Label, Type, Coef, Direction)))

cat("\n=== LASSO+SHAP双方法一致Top特征 ===\n")
print(as.data.frame(consensus %>% filter(consensus_tier == "Both") %>%
                      select(Label, Type, abs_coef, mean_abs_shap)))

cat("\n=== 输出文件 ===\n")
cat("  classifier_grid_results.csv    — 15个模型AUC\n")
cat("  LASSO_M4_coefficients.csv      — LASSO系数排名（M4）\n")
cat("  SHAP_M4_model.csv              — SHAP重要性（M4）\n")
cat("  LASSO_SHAP_consensus.csv       — 双方法一致性\n")
cat("  figC1: AUC热图\n")
cat("  figC2: SHAP summary (M4)\n")
cat("  figC3: SHAP类型贡献 (M4)\n")
cat("  figC4: SHAP dependence (top临床+肽段)\n")
cat("  figC5: AUC增量柱状图\n")
cat("  figC6: ROC曲线对比\n")
cat("  figC7: LASSO系数排名 (M4)\n")
cat("  figC8: LASSO vs SHAP散点图\n")

save.image(file.path(OUTPUT_DIR2, "clinical_integration.RData"))
cat(sprintf("\n完成: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

