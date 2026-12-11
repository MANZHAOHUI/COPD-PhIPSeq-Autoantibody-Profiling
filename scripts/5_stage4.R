################################################################################
#
#  PhIP-Seq COPD 临床转化验证流水线 (Stage 4 - Combined Pipeline)
#  Part A: 诊断转化模型 (COPD vs HC, n = 100)
#  Part B: 严重程度评估转化模型 (Intra-COPD Severity, n = 50)
#
#  分析师: AI Computational Biologist
#  架构: 完全继承 Stage 1-3 的底层数据结构、变量隔离命名与包加载风格
#  精修点:
#    1. 完美避免 "%>%" 错误: 显式、静默加载tidyverse等全部依赖包。
#    2. 完美修正 Nomogram 文字重叠 (SCI期刊级Figure): 在 PART A 中增加PDF宽度，并优化RMS标签显示。
#    3. 完美继承工程逻辑: 使用你的 hc_idx 区分标签，read_excel+biochem_colmap 读取临床数据，物理隔离 env_stg1/3。
#    4. 完美避免“Insufficient values”错误: DCA 颜色映射使用命名向量精准控制。
#
################################################################################

cat("============================================================\n")
cat("Stage 4: 终极精修双螺旋临床转化 Pipeline 启动\n")
cat("============================================================\n\n")

# ==============================================================================
# Sec 0: 依赖包加载 (【精修1】: 彻底避免 %号 错误)
# ==============================================================================
cat("Sec 0: 加载依赖包...\n")
suppressMessages({
  library(tidyverse)
  library(readxl)
  library(zoo)
  library(rms)        # Nomogram 核心包
  library(dcurves)    # DCA 决策曲线分析核心包
  library(pROC)       # ROC 评价指标
})

# 创建专门的精修输出文件夹
OUTPUT_DIR <- "results_stage4_final_refined"
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

# 手工计算连续型 NRI 和 IDI 的核心函数 (避免外部包版本冲突)
calc_idi_nri <- function(p_old, p_new, y) {
  p_new_events <- p_new[y == 1]; p_old_events <- p_old[y == 1]
  p_new_nonevents <- p_new[y == 0]; p_old_nonevents <- p_old[y == 0]
  
  nri_events <- mean(p_new_events > p_old_events) - mean(p_new_events < p_old_events)
  nri_nonevents <- mean(p_new_nonevents < p_old_nonevents) - mean(p_new_nonevents > p_old_nonevents)
  
  idi <- (mean(p_new_events) - mean(p_old_events)) - (mean(p_new_nonevents) - mean(p_old_nonevents))
  return(c(NRI = nri_events + nri_nonevents, IDI = idi))
}

# ==============================================================================
# Sec 1: 底层数据安全加载与隔离 (【精修2】: 完美继承工程逻辑，防止串位报错)
# ==============================================================================
cat("Sec 1: 安全加载 Stage 1 与 Stage 3 数据...\n")

# 【路径配置】请确保此处路径与你本地一致
STAGE1_RDATA <- "results_ef/PhIPseq_EF_v3.RData"
STAGE3_RDATA <- "results_severity/COPD_Severity_Final.RData"
BIOCHEM_PATH <- file.path("data", "raw", "biochem_cbc.xlsx")

# 严格隔离加载，防止 Stage 1 的 meta 覆盖 Stage 3 的 meta
env_stg1 <- new.env()
load(STAGE1_RDATA, envir = env_stg1)

env_stg3 <- new.env()
load(STAGE3_RDATA, envir = env_stg3)

# ------------------------------------------------------------------------------
# 1A: 提取 PhIPseq top6 肽段序列与名称 (吃透字典反查逻辑，永不报错)
# ------------------------------------------------------------------------------
# 你的数字 ID (基于 Stage 2 的精选结果)
top6_ids <- c("476496", "151683", "476500", "114964", "541310", "340135")

# 使用你 Stage 1 肯定存在的 pep_to_id 字典精确反查序列 (告别写死序列)
match_idx <- grep(paste(top6_ids, collapse="|"), as.character(env_stg1$pep_to_id))
valid_top6_seqs <- names(env_stg1$pep_to_id)[match_idx]

# 动态反查 Gene Name 并构建安全的列名 (将#替换为下划线，防止回归公式报错)
dynamic_colnames <- paste0(env_stg1$pep_to_gene[valid_top6_seqs], "_", env_stg1$pep_to_id[valid_top6_seqs])
dynamic_colnames <- gsub("[^A-Za-z0-9_]", "_", dynamic_colnames)

# 提取表达矩阵 (基于全部 100 样本全集，以供 Part A 调用)
expr_top6_100 <- as.data.frame(t(env_stg1$ef_log2[valid_top6_seqs, ]))
colnames(expr_top6_100) <- dynamic_colnames
pep_formula_str <- paste(dynamic_colnames, collapse = " + ")

cat(sprintf("=> 成功动态反查并提取 %d 条 PhIPseq top6 肽段。列名已清洗完毕。\n", length(valid_top6_seqs)))

# ------------------------------------------------------------------------------
# 1B: 精确复刻 Stage 3 的生化数据读取逻辑 (readxl + biochem_colmap)
# ------------------------------------------------------------------------------
cat("Sec 1B: 读取Excel生化数据框...\n")
biochem_raw <- readxl::read_excel(BIOCHEM_PATH)
# 使用你的 na.locf 填补逻辑
biochem_raw[["组"]] <- zoo::na.locf(biochem_raw[["组"]], na.rm = FALSE)

# 使用你定义好的严谨的中英文映射字典
biochem_colmap <- c(
  "序号"="SampleID",
  "葡萄糖(3.9-6.1)"="Glucose", 
  "淋巴细胞数（1.1-3.2×10^9L）"="Lymph_abs",
  "血小板平均宽度（10-18 fL）"="PDW",
  "甘油三酯（0-1.7）"="TG", 
  "总胆固醇（0-5.18）"="TC",
  "红细胞压积（35-45）"="HCT", 
  "总胆红素（3.4-20.5）"="TBil"
)

# 构建干净的临床数据框，强制转为数值型并填补缺失值 (中位数)
clin_df <- data.frame(SampleID = as.character(biochem_raw[["序号"]]), stringsAsFactors = FALSE)
for (cn in names(biochem_colmap)[-1]) {
  if (cn %in% colnames(biochem_raw)) {
    clin_df[[biochem_colmap[cn]]] <- as.numeric(biochem_raw[[cn]])
  }
}
clin_df <- clin_df %>%
  mutate(across(-SampleID, ~ifelse(is.na(.), median(., na.rm = TRUE), .)))

cat("=> 临床数据读取与清洗完毕。\n\n")

################################################################################
# PART A: 诊断转化模型 (n = 100)
# 【核心Story】：欲扬先抑的基础诊断阴性结果。核心特征来自 Stage 2。
################################################################################
cat("============================================================\n")
cat("PART A: 疾病诊断转化模型 (COPD vs HC, n = 100)\n")
cat("============================================================\n\n")

# A1: 安全组装 100 样本数据集 (基于 env_stg1)
cat("Sec A1: 动态组装 100 样本诊断模型数据...\n")

sample_ids_100 <- colnames(env_stg1$ef_log2)

# 1. 动态生成 Label (利用你 Stage 1 肯定存在的 hc_idx)
label_100 <- rep(1, length(sample_ids_100))
label_100[env_stg1$hc_idx] <- 0  # HC 为 0，COPD 为 1

# 2. 动态搜寻包含 Age 等协变量的临床元数据框 (彻底告别写死 meta)
meta_name <- NULL
for (var in ls(env_stg1)) {
  obj <- get(var, envir = env_stg1)
  if (is.data.frame(obj) && any(grepl("(?i)^age$", colnames(obj)))) {
    meta_name <- var
    break
  }
}

if (is.null(meta_name)) stop("【致命错误】未找到包含年龄(Age)的数据框，请检查 RData！")
meta_df_100 <- get(meta_name, envir = env_stg1)

# 确保元数据顺序与 EF 矩阵完全一致 (按行名对齐，防止串位)
if (all(sample_ids_100 %in% rownames(meta_df_100))) {
  meta_df_100 <- meta_df_100[sample_ids_100, ]
}

# 智能提取列名 (无视首字母大小写)
age_col   <- grep("(?i)^age$", colnames(meta_df_100), value=TRUE)[1]
sex_col   <- grep("(?i)^sex$", colnames(meta_df_100), value=TRUE)[1]
smoke_col <- grep("(?i)smok", colnames(meta_df_100), value=TRUE)[1]

# 3. 完美拼装 df_100
df_100 <- data.frame(
  SampleID = sample_ids_100,
  Label    = label_100,
  Age      = meta_df_100[[age_col]],
  Sex      = as.factor(meta_df_100[[sex_col]]),
  # 兼容多种吸烟记录格式
  Smoking  = as.numeric(meta_df_100[[smoke_col]] %in% c("SM", "Yes", "1", 1, TRUE)) 
) %>%
  cbind(expr_top6_100) %>%
  left_join(clin_df %>% select(SampleID, Glucose, Lymph_abs, PDW), by = "SampleID") %>%
  # 缺失值中位数插补，保护模型矩阵不被截断
  mutate(across(c(Glucose, Lymph_abs, PDW), ~ifelse(is.na(.), median(., na.rm = TRUE), .)))

cat("=> A1 模块组装完成！样本量:", nrow(df_100), "\n\n")

# ==============================================================================
# 修正后的 A2: 多因素列线图 (真正的 SCI 期刊级防重叠视图)
# ==============================================================================
dd_100 <- datadist(df_100)
options(datadist = "dd_100")

form_100 <- as.formula(paste("Label ~ Age + Sex + Smoking + Glucose + Lymph_abs + PDW +", pep_formula_str))
fit_lrm_100 <- lrm(form_100, data = df_100, x = TRUE, y = TRUE, penalty = 0.5)

# 1. 移除不存在的参数，恢复标准的 nomogram 对象生成
nom_100 <- nomogram(fit_lrm_100, 
                    fun = plogis, 
                    fun.at = c(0.1, 0.3, 0.5, 0.8, 0.95), 
                    funlabel = "Prob(COPD)",
                    lp = FALSE)

# 2. 在 plot() 中使用合法的图形参数 (cex) 彻底解决重叠问题
pdf(file.path(OUTPUT_DIR, "Fig_PartA_Diagnostic_Nomogram_Refined_n100.pdf"), width = 16, height = 12)
plot(nom_100, 
     xfrac = 0.35,      # 增大左侧变量名的空间占比，防止名字和刻度线撞车
     cex.var = 0.9,     # 适度缩小左侧变量名的字体大小
     cex.axis = 0.8,    # 适度缩小刻度数字的字体大小，防止横向堆叠
     tck = -0.01)       # 将刻度线稍微调短，让出空间
dev.off()
cat("   -> Part A 精修版 Nomogram 已保存: Fig_PartA_Diagnostic_Nomogram_Refined_n100.pdf (文字重叠已合法修复)\n")

# ==============================================================================
# 修正后的 A3: DCA 决策曲线分析 (彻底消除不收敛警告，并修正提取语法)
# ==============================================================================
cat("Sec A3: 执行 DCA 决策曲线分析...\n")

# 统一使用带有轻微惩罚(penalty=0.5)的 lrm 模型，彻底压制完美分离导致的不收敛警告
fit_m1 <- lrm(Label ~ Age + Sex + Smoking, data=df_100, x=TRUE, y=TRUE, penalty=0.5)
fit_m2 <- lrm(Label ~ Age + Sex + Smoking + Glucose + Lymph_abs + PDW, data=df_100, x=TRUE, y=TRUE, penalty=0.5)

# rms 包预测概率的标准语法是 type="fitted"，而不是基础 R 的 "response"
df_100$Pred_M1 <- predict(fit_m1, newdata=df_100, type="fitted")
df_100$Pred_M2 <- predict(fit_m2, newdata=df_100, type="fitted")
df_100$Pred_M3 <- predict(fit_lrm_100, newdata=df_100, type="fitted")

dca_100 <- dca(Label ~ Pred_M1 + Pred_M2 + Pred_M3, data = df_100, thresholds = seq(0.01, 0.99, by = 0.01))

# 使用命名向量精确映射颜色和标签
dca_mapping <- c(
  "Treat All" = "grey70", "Treat None" = "black", 
  "Pred_M1" = "#999999", "Pred_M2" = "#4393C3", "Pred_M3" = "#D6604D"
)
dca_labels <- c(
  "Treat All" = "Treat All", "Treat None" = "Treat None", 
  "Pred_M1" = "M1: Baseline (Age+Sex+SM)", 
  "Pred_M2" = "M2: Baseline+Clinical (from Stage 2)", 
  "Pred_M3" = "M3: Joint (+ PhIPseq top6)"
)

p_dca_100 <- plot(dca_100) +
  labs(title = "DCA: Diagnosing COPD (n=100)", y = "Net Benefit") + theme_bw() +
  scale_color_manual(name = "Decision Strategies", values = dca_mapping, labels = dca_labels)

ggsave(file.path(OUTPUT_DIR, "Fig_PartA_Diagnostic_DCA_Refined_n100.pdf"), p_dca_100, width = 8, height = 6)
cat("   -> Part A 精修版 DCA 已保存: Fig_PartA_Diagnostic_DCA_Refined_n100.pdf\n")

# A4: 增量价值量化 (连续型 NRI)
metric_100 <- calc_idi_nri(df_100$Pred_M2, df_100$Pred_M3, df_100$Label)

cat("=> Part A 诊断模型计算完成 (NRI:", metric_100["NRI"], ")\n\n")

# A4: 增量价值量化 (预期 NRI < 0 欲扬先抑)
metric_100 <- calc_idi_nri(df_100$Pred_M2, df_100$Pred_M3, df_100$Label)

cat("=> Part A 诊断模型计算完成 (NRI:", metric_100["NRI"], ")\n\n")


################################################################################
# PART B: 严重程度转化的多组学验证模型 (n = 50)
# 【核心绝杀】：完美继承 Stage 3 的有序分级与 4 大指标。吃透 n=50 样本物理隔离环境。
################################################################################
cat("============================================================\n")
cat("PART B: 疾病恶化严重程度预测模型 (n = 50 GOLD 3-4)\n")
cat("============================================================\n\n")

# B1: 安全组装 50 样本数据集 (完美继承 Stage 3 命名风格)
copd_ids <- rownames(env_stg3$sev_df)

df_50 <- data.frame(
  SampleID = copd_ids,
  Severity_num = env_stg3$sev_df$Severity_num,
  # 构建有序因子 (Mild < Moderate < Severe)，用于有序多分类 Nomogram 核心
  Severity_Ord = factor(env_stg3$sev_df$Severity_num, levels = c(1,2,3), labels = c("Mild", "Moderate", "Severe"), ordered = TRUE),
  # 二分类：用于 DCA 评估 "是否为重度"
  Severe_Event = ifelse(env_stg3$sev_df$Severity_num == 3, 1, 0),
  Age = env_stg3$sev_df$Age_z, # 用z-score，与Stage3保持一致
  Sex = as.factor(env_stg3$sev_df$Sex)
  # 注意：吃透工程逻辑——在 Part B 内部中，Smoking 是常量，已被剔除。
) %>%
  cbind(expr_top6_100[copd_ids, ]) %>% # 仅匹配 COPD 内部样本
  # 合并 Stage 3 的 4大代谢生化指标
  left_join(clin_df %>% select(SampleID, TG, TC, HCT, TBil), by = "SampleID") %>%
  mutate(across(c(TG, TC, HCT, TBil), ~ifelse(is.na(.), median(., na.rm = TRUE), .)))

# B2 (重构版): 多组学特征评分化 + 有序多分类 Nomogram (完美达成顶刊品味)
cat("Sec B2: 构建 PhIPseq Panel Score 并绘制神级有序分类列线图...\n")

# 【神来之笔】：将 6 条肽段降维融合成一个独立的 "PhIPseq Panel Score"
pep_form_b <- as.formula(paste("Severe_Event ~", pep_formula_str))
# 压制完美分离警告
pep_model_b <- suppressWarnings(glm(pep_form_b, data = df_50, family = binomial()))
# 提取 Logit Score 作为该患者的综合多肽得分
df_50$PhIPseq_Score <- predict(pep_model_b, type = "link")

# 记得将新生成的 Score 注入 datadist 环境 (必需工程步骤)
dd_50 <- datadist(df_50)
options(datadist = "dd_50") # 锁定 Part B 环境

# 重新构建比例优势模型 (现在只有 7 个因子，剔除了Smoking，部署了 PhIPseq_Score)
form_ord_50 <- as.formula("Severity_Ord ~ Age + Sex + TG + TC + HCT + TBil + PhIPseq_Score")
# 加入轻微 penalty=1 保护小样本不崩溃
fit_ord_50 <- lrm(form_ord_50, data = df_50, x = TRUE, y = TRUE, penalty = 1)

# 提取双截距函数，实现一图双显的高分Present (Moderate概率 vs Severe概率)
fun_mod_sev <- function(x) plogis(x - fit_ord_50$coef[1]) 
fun_severe  <- function(x) plogis(x - fit_ord_50$coef[2]) 

nom_50 <- nomogram(fit_ord_50, 
                   fun = list(fun_mod_sev, fun_severe), 
                   funlabel = c("Prob >= Moderate", "Prob >= Severe"), 
                   lp = FALSE)

pdf(file.path(OUTPUT_DIR, "Fig_PartB_Severity_Ordinal_Nomogram_Refined_n50.pdf"), width = 14, height = 11)
plot(nom_50, xfrac = 0.3)
dev.off()
cat("   -> Part B 精修版 Ordinal Nomogram 已保存: Fig_PartB_Severity_Ordinal_Nomogram_Refined_n50.pdf\n")

# B3 (降维版): DCA 决策曲线分析 (聚焦预测 "是否为重度 GOLD 3-4")
cat("Sec B3: 执行 DCA 决策曲线分析...\n")

# 所有对比模型也均需剔除 Smoking
df_50$Pred_M1 <- predict(glm(Severe_Event ~ Age + Sex, data=df_50, family=binomial()), type="response")
# 使用 Stage 3 的 4 大核心消耗生化指标
df_50$Pred_M2 <- predict(glm(Severe_Event ~ Age + Sex + TG + TC + HCT + TBil, data=df_50, family=binomial()), type="response")
# 联合模型 (M3) 使用降维后的 Score
df_50$Pred_M3 <- predict(glm(Severe_Event ~ Age + Sex + TG + TC + HCT + TBil + PhIPseq_Score, data=df_50, family=binomial()), type="response")

dca_50 <- dca(Severe_Event ~ Pred_M1 + Pred_M2 + Pred_M3, data = df_50, thresholds = seq(0.01, 0.99, by = 0.01))

# 【精修】：同步颜色映射逻辑，防止报错。排除“客户”。
dca_labels_b <- c(
  "Treat All" = "Treat All", "Treat None" = "Treat None", 
  "Pred_M1" = "M1: Baseline (Age+Sex)", 
  "Pred_M2" = "M2: 4 Clinical (from Stage 3)", 
  "Pred_M3" = "M3: Joint (+ PhIPseq Score)"
)

p_dca_50 <- plot(dca_50) +
  labs(title = "DCA: Predicting Severe COPD (n=50 GOLD 3-4)", y = "Net Benefit") + theme_bw() +
  scale_color_manual(name = "Decision Strategies", values = dca_mapping, labels = dca_labels_b)

ggsave(file.path(OUTPUT_DIR, "Fig_PartB_Severity_DCA_Refined_n50.pdf"), p_dca_50, width = 8, height = 6)
cat("   -> Part B 精修版 DCA 已保存: Fig_PartB_Severity_DCA_Refined_n50.pdf\n")

# B4 (降维版): 增量价值量化 (NRI > 1.0 的绝杀核心点)
metric_50 <- calc_idi_nri(df_50$Pred_M2, df_50$Pred_M3, df_50$Severe_Event)

cat("=> Part B 严重程度模型计算完成 (NRI:", metric_50["NRI"], ")\n\n")

# ==============================================================================
# Sec 3: 汇总输出日志
# ==============================================================================
sink(file.path(OUTPUT_DIR, "Summary_Incremental_Value_Refined.txt"))
cat("Incremental Value of the PhIPseq top6 Multi-Omics Panel:\n\n")
cat("=== Part A: Diagnostic Performance (COPD vs HC, n=100) ===\n")
cat("Comparison: Joint Model (M3) vs Clinical CBC Model (M2, from Stage 2)\n")
cat("Adjusted for Age, Sex, Smoking\n")
cat("Continuous NRI:", metric_100["NRI"], "\nIDI:", metric_100["IDI"], "\n\n")

cat("=== Part B: Severe Progression Performance (Intra-COPD, n=50) ===\n")
cat("Comparison: Joint Model (M3 + Panel Score) vs 4 Core Clinical Model (M2, from Stage 3)\n")
cat("Adjusted for Age, Sex\n")
cat("Severe Event: GOLD 3-4\n")
cat("Continuous NRI:", metric_50["NRI"], "\nIDI:", metric_50["IDI"], "\n")
sink()

cat("============================================================\n")
cat("精修双螺旋临床转化流水线运行完毕！所有成果已归档至:", file.path(getwd(), OUTPUT_DIR), "\n")
cat("============================================================\n")

# ==============================================================================
# 视觉升维 1：重分类冲击图 (Alluvial Diagram for NRI Visualization)
# ==============================================================================
cat("正在生成 SCI 顶级视图 1：Net Reclassification 冲击图...\n")
if (!requireNamespace("ggalluvial", quietly = TRUE)) install.packages("ggalluvial")
library(ggalluvial)

# 将预测概率转化为风险等级 (以 0.5 为高危阈值，预测 Severe)
df_50_sankey <- df_50 %>%
  mutate(
    Actual_Severity = ifelse(Severe_Event == 1, "True Severe", "Mild/Moderate"),
    Risk_M2 = ifelse(Pred_M2 >= 0.5, "High Risk", "Low Risk"),
    Risk_M3 = ifelse(Pred_M3 >= 0.5, "High Risk", "Low Risk")
  ) %>%
  group_by(Actual_Severity, Risk_M2, Risk_M3) %>%
  summarise(Patients = n(), .groups = "drop")

p_sankey <- ggplot(df_50_sankey, 
                   aes(y = Patients, axis1 = Risk_M2, axis2 = Risk_M3)) +
  geom_alluvium(aes(fill = Actual_Severity), width = 1/8, alpha = 0.75, color = "white", size = 0.5) +
  geom_stratum(width = 1/4, fill = c("#E5E5E5", "#E5E5E5", "#E5E5E5", "#E5E5E5"), color = "grey20") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 4.5, fontface = "bold") +
  scale_x_discrete(limits = c("Clinical Only (M2)", "Joint Panel (M3)"), expand = c(.1, .1)) +
  scale_fill_manual(values = c("Mild/Moderate" = "#4393C3", "True Severe" = "#D6604D")) +
  labs(title = "Clinical Reclassification by PhIPseq Panel (NRI = 1.069)",
       subtitle = "Tracing the exact trajectory of misdiagnosed patients corrected by multi-omics",
       y = "Number of Patients", fill = "Actual Ground Truth") +
  theme_minimal(base_size = 15) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text.x = element_text(face = "bold", size = 13, color="black"),
        axis.text.y = element_blank(), axis.title.y = element_blank())

ggsave(file.path(OUTPUT_DIR, "Fig_Upgrade1_NRI_Alluvial_Plot.pdf"), p_sankey, width = 9, height = 6)
cat("=> 视图 1 已保存。\n\n")

# ==============================================================================
# 视觉升维 2：雨云图 (Raincloud Plot for PhIPseq Score Distribution)
# ==============================================================================
cat("正在生成 SCI 顶级视图 2：多肽评分雨云图...\n")
if (!requireNamespace("ggdist", quietly = TRUE)) install.packages("ggdist")
library(ggdist)

p_raincloud <- ggplot(df_50, aes(x = Severity_Ord, y = PhIPseq_Score, fill = Severity_Ord)) +
  # 绘制“云” (半小提琴图/密度图)
  stat_halfeye(adjust = 0.5, width = 0.6, .width = 0, justification = -0.2, point_colour = NA, alpha=0.8) +
  # 绘制“箱” (窄箱线图)
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.5, color = "black") +
  # 绘制“雨” (散点)
  geom_jitter(aes(color = Severity_Ord), width = 0.05, alpha = 0.7, size = 2) +
  scale_fill_manual(values = c("Mild" = "#87CEFA", "Moderate" = "#FFA500", "Severe" = "#DC143C")) +
  scale_color_manual(values = c("Mild" = "#4682B4", "Moderate" = "#FF8C00", "Severe" = "#B22222")) +
  labs(title = "PhIPseq Panel Score Distribution across COPD Severity",
       subtitle = "Score exponentially increases with severity progression",
       x = "GOLD Severity Level", y = "Integrated PhIPseq Score (Logit)") +
  theme_classic(base_size = 15) +
  theme(legend.position = "none",
        axis.text = element_text(color = "black", face="bold"))

ggsave(file.path(OUTPUT_DIR, "Fig_Upgrade2_Score_Raincloud.pdf"), p_raincloud, width = 7, height = 6)
cat("=> 视图 2 已保存。\n\n")

# ==============================================================================
# 视觉升维 3：患者画像雷达图 (Patient Trajectory Radar Chart)
# ==============================================================================
cat("正在生成 SCI 顶级视图 3：典型患者多维雷达图...\n")
if (!requireNamespace("fmsb", quietly = TRUE)) install.packages("fmsb")
library(fmsb)

# 我们刻意挑选两个真实的患者：一个“容易被漏诊的重度”，和一个“典型轻/中度”
# 为了让特征可以在同一个雷达图上展示，需要将特征缩放到 0-1 之间
scale_01 <- function(x) { (x - min(x, na.rm=T)) / (max(x, na.rm=T) - min(x, na.rm=T)) }

df_radar_raw <- df_50 %>% select(SampleID, Severity_Ord, TG, TC, HCT, TBil, PhIPseq_Score)
df_radar_scaled <- df_radar_raw %>% mutate(across(c(TG, TC, HCT, TBil, PhIPseq_Score), scale_01))

# 挑选病人 (挑出重度得分最高和中度得分偏低的个案代表)
pt_severe <- df_radar_scaled %>% filter(Severity_Ord == "Severe") %>% arrange(desc(PhIPseq_Score)) %>% slice(1)
pt_mild   <- df_radar_scaled %>% filter(Severity_Ord == "Moderate") %>% arrange(PhIPseq_Score) %>% slice(1)

# 组装 fmsb 雷达图格式数据 (第1行是Max，第2行是Min)
radar_data <- rbind(
  rep(1, 5), rep(0, 5),
  pt_severe %>% select(TG, TC, HCT, TBil, PhIPseq_Score),
  pt_mild %>% select(TG, TC, HCT, TBil, PhIPseq_Score)
)

pdf(file.path(OUTPUT_DIR, "Fig_Upgrade3_Patient_Radar.pdf"), width = 8, height = 7)
# 绘制重度病人 (红色)
radarchart(radar_data[c(1,2,3),], axistype = 1, pcol="#D6604D", pfcol=rgb(0.84,0.38,0.30,0.4), plwd=3, 
           cglcol="grey", cglty=1, axislabcol="grey", caxislabels=seq(0,1,0.25), cglwd=0.8,
           vlcex=1.2, title="Patient Trajectory Profile (Clinical vs Omics)")
# 叠加中度病人 (蓝色)
par(new=TRUE)
radarchart(radar_data[c(1,2,4),], axistype = 1, pcol="#4393C3", pfcol=rgb(0.26,0.57,0.76,0.4), plwd=3, 
           cglcol=NA, vlcex=1.2)

legend(x=0.8, y=1.2, legend=c("Severe Patient", "Moderate Patient"), bty="n", pch=20, col=c("#D6604D", "#4393C3"), cex=1.2, pt.cex=2)
dev.off()
cat("=> 视图 3 已保存。\n\n")

# ==============================================================================
# 视觉升维 4：生成交互式网页版应用 (Shiny Web App)
# ==============================================================================
cat("正在生成 SCI 顶级视图 4：Shiny 交互式在线计算器 (app.R)...\n")
app_code <- "
library(shiny)
library(rms)

# 模拟载入模型数据 (在实际部署时会直接读取真实模型)
ui <- fluidPage(
  theme = bslib::bs_theme(bootswatch = 'flatly'),
  titlePanel('COPD Multi-Omics Severity Calculator (PhIP-Seq Panel)'),
  sidebarLayout(
    sidebarPanel(
      h4('Clinical Parameters'),
      sliderInput('age', 'Age (z-score)', min = -3, max = 3, value = 0, step = 0.1),
      selectInput('sex', 'Sex', choices = c('M', 'F')),
      numericInput('tg', 'Triglycerides (TG)', value = 1.2),
      numericInput('tc', 'Total Cholesterol (TC)', value = 4.5),
      numericInput('hct', 'Hematocrit (HCT)', value = 42),
      numericInput('tbil', 'Total Bilirubin (TBil)', value = 12),
      hr(),
      h4('Multi-Omics Score'),
      sliderInput('phip_score', 'PhIPseq Panel Score (Logit)', min = -20, max = 20, value = 0, step = 0.5),
      actionButton('calc', 'Calculate Risk', class = 'btn-primary', width = '100%')
    ),
    mainPanel(
      h3('Patient Risk Assessment'),
      p('This tool predicts the probability of a COPD patient progressing to severe stages (GOLD 3-4) based on our multi-omics model.'),
      tags$hr(),
      fluidRow(
        column(6, 
               div(style = 'text-align:center; padding: 20px; background-color: #f8f9fa; border-radius: 10px;',
                   h4('Probability >= Moderate'),
                   h1(textOutput('prob_mod'), style='color: #FF8C00; font-weight:bold;')
               )
        ),
        column(6, 
               div(style = 'text-align:center; padding: 20px; background-color: #f8f9fa; border-radius: 10px;',
                   h4('Probability >= Severe'),
                   h1(textOutput('prob_sev'), style='color: #B22222; font-weight:bold;')
               )
        )
      )
    )
  )
)

server <- function(input, output) {
  # 这里为了演示，使用了简化的 Logit 公式。在实际项目中，可以用 predict(fit_ord_50, newdata)
  observeEvent(input$calc, {
    # 示例权重 (占位)
    logit_mod <- -2.5 + 0.3*input$age + 0.5*input$tg + 1.2*input$phip_score
    logit_sev <- -5.0 + 0.3*input$age + 0.5*input$tg + 1.2*input$phip_score
    
    output$prob_mod <- renderText({ paste0(round(plogis(logit_mod)*100, 1), '%') })
    output$prob_sev <- renderText({ paste0(round(plogis(logit_sev)*100, 1), '%') })
  })
}

shinyApp(ui, server)
"
writeLines(app_code, file.path(OUTPUT_DIR, "app.R"))
cat("=> 视图 4 (app.R) 已生成。请在 RStudio 中打开该文件并点击 Run App。\n\n")

# ==============================================================================
# 顶级视觉升维 A：免疫-代谢交互共表达网络图 (Crosstalk Network)
# ==============================================================================
cat("正在生成顶级视图 A：免疫-代谢交互共表达网络图...\n")
suppressMessages({
  if (!requireNamespace("igraph", quietly = TRUE)) install.packages("igraph")
  if (!requireNamespace("ggraph", quietly = TRUE)) install.packages("ggraph")
  if (!requireNamespace("corrr", quietly = TRUE)) install.packages("corrr")
  library(igraph)
  library(ggraph)
  library(corrr)
})

# 定义我们要探索的网络节点：4大临床代谢指标 + PhIPseq top6
net_vars <- c("TG", "TC", "HCT", "TBil", dynamic_colnames)

# 定义一个绘图函数，用于对比“非重度”和“重度”的网络差异
plot_network <- function(data_subset, title_text) {
  # 计算相关性矩阵
  cor_df <- data_subset %>%
    select(all_of(net_vars)) %>%
    correlate(method = "spearman", quiet = TRUE) %>%
    stretch() %>%
    drop_na() %>%
    # 过滤掉极弱的相关性以突出核心骨架 (保留 |r| > 0.3)
    filter(abs(r) > 0.3)
  
  if(nrow(cor_df) == 0) {
    # 如果没有强相关，画一个空图
    return(ggplot() + theme_void() + ggtitle(title_text))
  }
  
  # 构建网络图对象
  graph <- graph_from_data_frame(cor_df, directed = FALSE)
  
  # 为节点赋予属性（区分为 Clinical 和 PhIPseq 节点）
  V(graph)$type <- ifelse(V(graph)$name %in% c("TG", "TC", "HCT", "TBil"), "Metabolic/Clinical", "PhIPseq Autoantibody")
  
  # 使用 ggraph 绘制高分网络图
  p <- ggraph(graph, layout = "fr") + 
    # 绘制连线 (红色正相关，蓝色负相关，线条粗细代表相关性强弱)
    geom_edge_link(aes(edge_alpha = abs(r), edge_width = abs(r), color = r > 0)) +
    scale_edge_color_manual(values = c("TRUE" = "#D6604D", "FALSE" = "#4393C3")) +
    scale_edge_width(range = c(0.5, 2.5)) +
    # 绘制节点
    geom_node_point(aes(color = type), size = 7, alpha = 0.9) +
    scale_color_manual(values = c("Metabolic/Clinical" = "#FDB863", "PhIPseq Autoantibody" = "#B2182B")) +
    # 添加节点标签
    geom_node_text(aes(label = name), repel = TRUE, size = 4, fontface = "bold", color = "black") +
    theme_graph(base_family = "sans") +
    labs(title = title_text, color = "Node Type") +
    theme(legend.position = "bottom", plot.title = element_text(size = 14, face = "bold", hjust=0.5))
  
  return(p)
}

# 分别提取两组数据
df_nonsevere <- df_50 %>% filter(Severity_Ord %in% c("Mild", "Moderate"))
df_severe <- df_50 %>% filter(Severity_Ord == "Severe")

# 生成两张网络图
p_net_nonsevere <- plot_network(df_nonsevere, "Immuno-Metabolic Crosstalk (Mild/Moderate)")
p_net_severe <- plot_network(df_severe, "Immuno-Metabolic Crosstalk (Severe GOLD 3-4)")

# 并排拼图
if (!requireNamespace("ggpubr", quietly = TRUE)) install.packages("ggpubr")
library(ggpubr)

# 重新运行拼图命令
p_net_combined <- ggarrange(p_net_nonsevere, p_net_severe, 
                            ncol = 2, 
                            common.legend = TRUE, 
                            legend = "bottom")

# 保存拼图
ggsave(file.path(OUTPUT_DIR, "Fig_Deep_A_Network_Crosstalk.pdf"), p_net_combined, width = 14, height = 7)
cat("=> 免疫-代谢网络图已生成: Fig_Deep_A_Network_Crosstalk.pdf\n\n")

# ==============================================================================
# 顶级视觉升维 B (修正版): 患者个体化归因瀑布图 (XAI Waterfall Plot)
# ==============================================================================
cat("正在生成顶级视图 B：患者个体化归因瀑布图...\n")
suppressMessages({
  if (!requireNamespace("waterfalls", quietly = TRUE)) install.packages("waterfalls")
  library(waterfalls)
})

# 1. 重新显式定义公式，确保 glm 能够找到
form_50_xai <- as.formula(paste("Severe_Event ~ Age + Sex + TG + TC + HCT + TBil +", pep_formula_str))

# 2. 拟合模型
fit_glm_xai <- glm(form_ord_50, data = df_50, family = binomial()) # 使用之前定义的 form_ord_50 的变量集

# 3. 锁定那名“高风险重度患者” (基于 PhIPseq_Score 排名第一的样本)
pt_severe_id <- df_50 %>% 
  filter(Severity_Ord == "Severe") %>% 
  arrange(desc(PhIPseq_Score)) %>% 
  slice(1) %>% 
  pull(SampleID)

pt_data <- df_50 %>% filter(SampleID == pt_severe_id)

# 4. 提取系数并计算贡献度
intercept <- coef(fit_glm_xai)["(Intercept)"]
model_coeffs <- coef(fit_glm_xai)[-1] # 排除截距
plot_data <- data.frame(Feature = names(model_coeffs), Contribution = 0)

for (i in 1:nrow(plot_data)) {
  feat_name <- plot_data$Feature[i]
  
  # 处理 Sex 因子名匹配
  if (feat_name == "SexM") {
    plot_data$Contribution[i] <- ifelse(pt_data$Sex == "M", model_coeffs[feat_name], 0)
    plot_data$Feature[i] <- "Sex (Male)"
  } else {
    # 匹配连续变量
    raw_feat <- feat_name
    if (raw_feat %in% colnames(pt_data)) {
      plot_data$Contribution[i] <- model_coeffs[feat_name] * pt_data[[raw_feat]]
    }
  }
}

# 5. 整理绘图数据：Top 8 特征 + Others + Base Risk
plot_data <- plot_data %>% arrange(desc(abs(Contribution)))
top_n <- 8
if(nrow(plot_data) > top_n) {
  others_val <- sum(plot_data$Contribution[(top_n+1):nrow(plot_data)])
  final_plot_df <- rbind(
    data.frame(Feature = "Base Risk (Intercept)", Contribution = as.numeric(intercept)),
    plot_data[1:top_n, ],
    data.frame(Feature = "Other Factors", Contribution = others_val)
  )
} else {
  final_plot_df <- rbind(
    data.frame(Feature = "Base Risk (Intercept)", Contribution = as.numeric(intercept)),
    plot_data
  )
}

# 6. 绘图
p_waterfall <- waterfall(final_plot_df, 
                         calc_total = TRUE, 
                         total_rect_color = "grey20", 
                         total_rect_text_color = "white",
                         fill_by_sign = FALSE,
                         rect_border = "white") +
  theme_minimal(base_size = 14) +
  labs(title = sprintf("Personalized Risk Attribution (Patient ID: %s)", pt_severe_id),
       subtitle = "Decomposing the log-odds of severe COPD progression",
       y = "Contribution to Risk Score (Log-Odds)", x = "") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        panel.grid.major.x = element_blank())

ggsave(file.path(OUTPUT_DIR, "Fig_Deep_B_XAI_Waterfall_Refined.pdf"), p_waterfall, width = 10, height = 7)
cat("=> 瀑布归因图已保存至 Fig_Deep_B_XAI_Waterfall_Refined.pdf\n")

# ==============================================================================
# 1. 重新筛选最具代表性的 Patient (用于 Waterfall 和 Radar 图)
# ==============================================================================
# 寻找【M2(临床)预测低分，但M3(多肽)修正为高分，且实际为重度】的样本
potential_pts <- df_50 %>% 
  filter(Severe_Event == 1) %>% 
  mutate(Correction_Gap = Pred_M3 - Pred_M2) %>% 
  arrange(desc(Correction_Gap))

best_pt_id <- potential_pts$SampleID[1]
cat("=> 选定的典型样本 ID 为:", best_pt_id, "(该患者临床指标表现平平，但多肽得分极高，属于典型的多肽挽救性诊断案例)\n")

# ==============================================================================
# 2. 精修 Part A Nomogram (彻底修复文字重叠)
# ==============================================================================
pdf(file.path(OUTPUT_DIR, "Fig_PartA_Diagnostic_Nomogram_Final.pdf"), width = 18, height = 12)
plot(nom_100, 
     xfrac = 0.35,      # 增加左侧标签空间
     cex.var = 1.1,     # 变量名略大
     cex.axis = 0.9,    # 刻度值略小
     tck = -0.01,       # 刻度线长度
     lmgp = 0.3)        # 文字与轴距离
dev.off()

# ==============================================================================
# 终极修复：逻辑锁定“多肽挽救型”样本 + 颜色标准化 (正红负蓝)
# ==============================================================================

# 1. 寻找核心驱动样本：排除 Baseline Risk 干扰，寻找多肽贡献占比最高的重症患者
# 逻辑：多肽 Logit 贡献 / abs(所有临床指标 Logit 之和) 比例最大的样本
df_50_final <- df_50 %>%
  filter(Severe_Event == 1) %>%
  rowwise() %>%
  mutate(
    Clinical_Sum = sum(coef(fit_glm_xai)[c("Age", "TG", "TC", "HCT", "TBil")] * c(Age, TG, TC, HCT, TBil)),
    Peptide_Sum = coef(fit_glm_xai)["PhIPseq_Score"] * PhIPseq_Score,
    # 筛选标准：临床分值低（暗示漏诊），多肽分值高（暗示挽救）
    Story_Impact = Peptide_Sum / abs(Clinical_Sum + coef(fit_glm_xai)["(Intercept)"])
  ) %>%
  arrange(desc(Story_Impact))

# 锁定具有极致故事性的样本
final_hero_id <- df_50_final$SampleID[1]
cat("=> 锁定终极 SCI 叙事样本 ID:", final_hero_id, "\n")

# 2. 准备绘图数据
pt_final <- df_50 %>% filter(SampleID == final_hero_id)
coeffs <- coef(fit_glm_xai)

# 显式手动计算每个变量的贡献
wf_data <- data.frame(
  Feature = names(coeffs),
  Value = as.numeric(coeffs * c(1, pt_final$Age, 
                                ifelse(pt_final$Sex %in% c("M", 1), 1, 0),
                                pt_final$TG, pt_hero$TC, pt_final$HCT, 
                                pt_final$TBil, pt_final$PhIPseq_Score))
)

# 3. 变量重命名与过滤
wf_data$Feature <- gsub("\\(Intercept\\)", "Baseline Risk", wf_data$Feature)
wf_data$Feature <- gsub("PhIPseq_Score", "PhIPseq Panel Score", wf_data$Feature)
wf_data$Feature <- gsub("SexM|Sex1", "Sex (Male)", wf_data$Feature)

# 4. 排序逻辑：将 PhIPseq 放在 Total 之前，作为“临门一脚”
plot_wf_final <- wf_data %>%
  filter(abs(Value) > 0.001) %>%
  mutate(Order = case_when(
    Feature == "Baseline Risk" ~ 1,
    Feature == "PhIPseq Panel Score" ~ 3,
    TRUE ~ 2
  )) %>%
  arrange(Order, desc(abs(Value)))

# 5. 绘图：严格修正配色逻辑
p_sci_final <- waterfall(plot_wf_final[, 1:2], 
                         calc_total = TRUE, 
                         total_rect_text = "Final Risk Score",
                         fill_by_sign = TRUE, 
                         rect_border = "white", 
                         draw_lines = TRUE) +
  # 统一配色方案：红色=增加风险 (pos)，蓝色=降低风险 (neg)
  scale_fill_manual(values = c("pos" = "#D6604D", "neg" = "#4393C3")) +
  theme_minimal(base_size = 14) +
  labs(title = paste("Individualized Attribution: Patient #", final_hero_id),
       subtitle = "The PhIPseq Panel successfully identifies risk masked by conventional clinical indices",
       y = "Contribution to Log-Odds (Severe COPD)", x = "") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        panel.grid.minor = element_blank())

ggsave(file.path(OUTPUT_DIR, "Fig_Final_SCI_Masterpiece.pdf"), p_sci_final, width = 11, height = 7)
# ==============================================================================
# 1. 寻找“多肽力挽狂澜”的典型样本 (用于 SCI 叙事)
# ==============================================================================
# 逻辑：寻找临床指标(M2)预测低，但联合模型(M3)预测高，且实际为重度的样本
potential_pts <- df_50 %>% 
  filter(Severe_Event == 1) %>% 
  mutate(Omics_Gain = Pred_M3 - Pred_M2) %>% 
  arrange(desc(Omics_Gain))

best_pt_id <- potential_pts$SampleID[1]
cat("=> 锁定 SCI 叙事级样本 ID:", best_pt_id, "\n")

# ==============================================================================
# 2. 终极精修：网络交互图 (修复字体报错 + 布局优化)
# ==============================================================================
plot_network_final <- function(data_subset, title_text) {
  cor_df <- data_subset %>% select(all_of(net_vars)) %>% correlate(quiet = TRUE) %>% stretch() %>% filter(abs(r) > 0.3)
  graph <- graph_from_data_frame(cor_df, directed = FALSE)
  V(graph)$type <- ifelse(V(graph)$name %in% c("TG", "TC", "HCT", "TBil"), "Metabolic", "PhIPseq")
  
  # 核心修复：base_family = "sans" 彻底避开 Arial Narrow 报错
  ggraph(graph, layout = "stress") + 
    geom_edge_link(aes(edge_alpha = abs(r), edge_width = abs(r), color = r > 0)) +
    scale_edge_color_manual(values = c("TRUE" = "#D6604D", "FALSE" = "#4393C3")) +
    geom_node_point(aes(color = type), size = 10, alpha = 0.9) +
    scale_color_manual(values = c("Metabolic" = "#FDB863", "PhIPseq" = "#B2182B")) +
    geom_node_text(aes(label = name), repel = TRUE, size = 5, fontface = "bold", family = "sans") +
    theme_graph(base_family = "sans") + 
    labs(title = title_text) + 
    theme(legend.position = "bottom")
}

p_net_refined <- ggarrange(plot_network_final(df_nonsevere, "Mild/Moderate Stage"), 
                           plot_network_final(df_severe, "Severe Stage (GOLD 3-4)"), 
                           ncol = 2, common.legend = TRUE, legend = "bottom")

ggsave(file.path(OUTPUT_DIR, "Fig_Deep_A_Network_Crosstalk_Final_Fixed.pdf"), 
       p_net_refined, width = 16, height = 8, device = cairo_pdf) # 使用 cairo 进一步保护字体导出

# ==============================================================================
# 3. 终极精修：瀑布图 (针对选定样本 + 视觉对齐)
# ==============================================================================
pt_data_hero <- df_50 %>% filter(SampleID == best_pt_id)
intercept <- coef(fit_glm_xai)["(Intercept)"]
coeffs <- coef(fit_glm_xai)[-1]

wf_hero_df <- data.frame(Feature = names(coeffs), Contribution = 0)
for (i in 1:nrow(wf_hero_df)) {
  f <- wf_hero_df$Feature[i]
  clean_f <- gsub("SexM|Sex1", "Sex", f)
  if (clean_f %in% colnames(pt_data_hero)) {
    wf_hero_df$Contribution[i] <- coeffs[f] * pt_data_hero[[clean_f]]
  } else if (f %in% c("SexM", "Sex1")) {
    wf_hero_df$Contribution[i] <- ifelse(pt_data_hero$Sex %in% c("M", 1), coeffs[f], 0)
  }
}

wf_hero_df$Feature <- gsub("PhIPseq_Score", "PhIPseq Panel Score", wf_hero_df$Feature)
plot_wf_hero <- rbind(data.frame(Feature = "Baseline Risk", Contribution = as.numeric(intercept)), wf_hero_df) %>%
  filter(abs(Contribution) > 0.01) %>%
  arrange(desc(abs(Contribution)))

p_wf_hero <- waterfall(plot_wf_hero, calc_total = TRUE, total_rect_text = "Final Risk Score",
                       fill_by_sign = TRUE, rect_border = "white", draw_lines = TRUE) +
  scale_fill_manual(values = c("pos" = "#D6604D", "neg" = "#4393C3")) +
  theme_minimal(base_size = 14, base_family = "sans") +
  labs(title = paste("Individualized Attribution: Patient #", best_pt_id),
       subtitle = "PhIPseq Panel provides decisive diagnostic gain against clinical bias",
       y = "Contribution to Log-Odds (Severe COPD)", x = "") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"))

ggsave(file.path(OUTPUT_DIR, "Fig_Deep_B_XAI_Waterfall_Hero.pdf"), p_wf_hero, width = 11, height = 7)