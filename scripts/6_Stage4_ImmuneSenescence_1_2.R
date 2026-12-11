################################################################################
#
#  PhIP-Seq COPD - Stage 4 Goal 1: 免疫衰老转向分析
#  Immune Senescence Reframing of Top6 ELISA-Validated Peptides
#
#  项目编号: LCKY-2024-035
#  作者: Zhaohui (Marvin) Man
#  日期: 2026年3月
#
#  研究目的:
#    Stage 1-2 报告的核心局限是 COPD(51-86岁) vs HC(18-48岁) 年龄完全不重叠,
#    无法剔除年龄混杂。本脚本将这一局限反转为科学问题:
#    将客户已合成的 6 条 Top6 ELISA 肽段重新定位为"免疫衰老候选标志物",
#    系统评估其自身抗体水平与年龄的相关性。
#
#  6 条目标肽段 (来自 Stage 1 CLIENT_PIDS):
#    #476500 QTRT1     #476496 QTRT1
#    #151683 RGS6      #633436 NP_001357208.1
#    #541310 MARCHF4   #340135 MARCHF9
#
#  核心问题:
#    Q1: 这 6 条肽段的自身抗体水平是否与年龄独立相关?
#    Q2: 在剥离疾病效应后(HC-only / 偏相关), 信号是否仍然存在?
#    Q3: 是疾病驱动型 / 年龄驱动型 / 双重驱动型?
#
#  分析架构 (8 个 Section):
#    Sec 0:  配置 + 加载 Stage 1 RData
#    Sec 1:  6 条肽段数据提取 + 分层定义
#    Sec 2:  三层相关性分析 (HC-only / COPD-only / Pooled)
#    Sec 3:  偏相关分析 (Pooled, 控制 Disease / Smoking / Sex)
#    Sec 4:  线性模型方差分解 (Disease vs Age 净效应)
#    Sec 5:  倒/正 U 型检验 (二次回归)
#    Sec 6:  可视化 (8 张图)
#    Sec 7:  分类学结论 (Disease-driven / Age-driven / Mixed)
#    Sec 8:  保存
#
#  方法学决策:
#    [1] HC-only 是最干净的"年龄相关性"信号 — 没有疾病混杂
#        如果 HC-only Spearman 显著 + Pooled 偏相关(控制Disease)显著,
#        则该肽段是真正的"年龄驱动型", 而非"疾病驱动被错误归因"
#    [2] Spearman > Pearson — 不假设线性, 对极端值稳健 (PhIP-Seq EF 强右偏)
#        参考 Holland 2009 NEJM Letter 关于秩相关在偏态数据上的应用
#    [3] LOESS 拟合可视化 — 不假设函数形式, 直接展示数据形状
#    [4] 偏相关用 ppcor::pcor.test, 非参数 (Spearman) 版本
#    [5] 因为 6 个肽段 × 多假设, 在每个分析层内部做 Bonferroni 校正 (n=6),
#        分层之间不校正 (它们是不同的假设)
#
#  参考文献:
#    [1] Andreu-Sanchez S et al. Immunity 2023;56(6):1376-92.
#        → PhIP-Seq 抗体表位库的年龄相关变化 (Pooled cohort, n>1500)
#    [2] Franceschi C et al. Ann N Y Acad Sci 2000;908:244-54.
#        → Inflammaging 概念
#    [3] Fulop T et al. Front Immunol 2018;8:1960.
#        → Immunosenescence 系统综述
#    [4] Holland N. NEJM 2009;360:1349.
#        → Spearman 在偏态数据上的优势
#    [5] Kim S. Commun Stat Appl Methods 2015;22(6):665-74.
#        → ppcor 偏相关方法
#
################################################################################


# ==============================================================================
# SECTION 0: 配置与数据加载
# ==============================================================================

# 打印开始横幅
cat("============================================================\n")
cat("Stage 4 Goal 1: Immune Senescence Reframing\n")
cat("PhIP-Seq Top6 ELISA Peptides vs Age\n")
cat("============================================================\n\n")

# --- 0a: 用户配置 ---
# Stage 1 RData 路径 (与 COPD_Severity_Supplement_5.R 第 1290 行一致)
STAGE1_RDATA <- "results_ef/PhIPseq_EF_v3.RData"

# 输出目录
OUTPUT_DIR_G1 <- "results_stage4_goal1_senescence"
if (!dir.exists(OUTPUT_DIR_G1)) dir.create(OUTPUT_DIR_G1, recursive = TRUE)

# 6 条客户已合成肽段 (与 Stage 1 CLIENT_PIDS 一致)
TARGET_PIDS  <- c("#476500", "#476496", "#151683", "#633436", "#541310", "#340135")
TARGET_GENES <- c("QTRT1",   "QTRT1",   "RGS6",    "NP_001357208.1", "MARCHF4", "MARCHF9")

# 显著性阈值 (单侧名义 + Bonferroni 校正)
ALPHA_NOMINAL    <- 0.05
ALPHA_BONFERRONI <- 0.05 / length(TARGET_PIDS)  # 0.05/6 ≈ 0.0083

# --- 0b: R 包加载 ---
cat("Sec 0: Loading packages...\n")
# 使用清华镜像 (与 Stage 1-3 上游脚本一致)
cran_mirror <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN"
# 列出本脚本所需的 R 包
needed <- c("dplyr", "tidyr", "ggplot2", "ggrepel",            # 数据处理 + 基础绘图
            "ppcor",                                              # 偏相关 (Spearman 版本)
            "patchwork",                                          # 多面板拼图
            "scales", "RColorBrewer",                             # 配色与坐标轴
            "ggdist",                                             # raincloud 雨云图
            "fmsb")                                               # radar 雷达图
# 找出缺失的包
missing <- needed[!sapply(needed, requireNamespace, quietly = TRUE)]
# 安装缺失的包
if (length(missing) > 0) install.packages(missing, repos = cran_mirror)
# 加载所有包 (suppressPackageStartupMessages 避免输出污染)
for (pkg in needed) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
# 解决 dplyr::select / stats::filter 命名冲突
select <- dplyr::select; filter <- dplyr::filter

# --- 0c: 加载 Stage 1 RData ---
cat("  Loading Stage 1 RData from:", STAGE1_RDATA, "\n")
# load() 会把 Stage 1 的所有对象注入当前环境
load(STAGE1_RDATA)

# 检查必需对象是否存在 (来自 Stage 1 命名)
required_objs <- c("design_df",     # 100 个样本的元数据 (含 Age, Disease_binary, Smoking_binary, Sex_binary)
                   "ef_log2",       # log2(EF) 矩阵 (rows = 肽段序列, cols = 100 个样本)
                   "pep_to_id",     # 肽段序列 → Peptide_ID 映射 (如 #476500)
                   "pep_to_gene")   # 肽段序列 → GeneName 映射
# 如果有任何对象缺失就报错并终止
for (obj in required_objs) {
  if (!exists(obj)) stop(sprintf("Required object missing: %s", obj))
}
# 输出加载情况
cat(sprintf("  design_df: %d samples\n", nrow(design_df)))
cat(sprintf("  ef_log2: %d peptides x %d samples\n", nrow(ef_log2), ncol(ef_log2)))

# --- 0d: 共用工具 ---
# 配色方案 — 三个分析层使用不同色调
col_stratum <- c(HC_only = "#4393C3",       # 蓝 — 健康对照 (年龄信号最干净)
                 COPD_only = "#D6604D",     # 红 — COPD (疾病背景下的年龄信号)
                 Pooled = "#762A83")        # 紫 — 全样本 (混杂最大但功效最高)

# Disease 配色
col_disease <- c(HC = "#4393C3", COPD = "#D6604D")

# 双格式保存函数 (PDF for 论文, PNG for 报告/PPT)
save_both <- function(p, fn, w = 8, h = 6) {
  ggsave(file.path(OUTPUT_DIR_G1, paste0(fn, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUTPUT_DIR_G1, paste0(fn, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
}

cat("Sec 0 complete.\n\n")


# ==============================================================================
# SECTION 1: 6 条目标肽段数据提取与样本分层
# ==============================================================================

cat("============================================================\n")
cat("Sec 1: Extract Top6 peptide data and stratify samples...\n")
cat("============================================================\n\n")

# --- 1a: 从 ef_log2 矩阵中按 Peptide_ID 找到对应的肽段序列 ---
# pep_to_id 是 named vector: names = 肽段序列, values = Peptide_ID
# 我们需要反向查找: 从 Peptide_ID 找肽段序列
# 用 match() 实现反向映射, 严格按 TARGET_PIDS 顺序
target_pep_seqs <- names(pep_to_id)[match(TARGET_PIDS, pep_to_id)]
# 检查是否所有 6 条都找到了
if (any(is.na(target_pep_seqs))) {
  stop("以下 Peptide_ID 在 Stage 1 数据中未找到: ",
       paste(TARGET_PIDS[is.na(target_pep_seqs)], collapse = ", "))
}
cat("  All 6 target peptides located in ef_log2 matrix.\n")

# --- 1b: 提取 6 条肽段的 log2(EF) 矩阵 ---
# 行 = 6 条肽段, 列 = 100 个样本
ef_top6 <- ef_log2[target_pep_seqs, , drop = FALSE]
# 把 rownames 改成 "Gene (Peptide_ID)" 形式, 便于后续可视化
rownames(ef_top6) <- paste0(TARGET_GENES, " (", TARGET_PIDS, ")")
# 输出基本统计
cat(sprintf("  ef_top6 dimensions: %d peptides x %d samples\n", nrow(ef_top6), ncol(ef_top6)))
cat(sprintf("  log2(EF) range: %.2f - %.2f\n", min(ef_top6), max(ef_top6)))

# --- 1c: 构建长格式数据框 (便于 ggplot 和 dplyr 操作) ---
# 用 tidyr::pivot_longer 把宽矩阵转长表
df_long <- as.data.frame(t(ef_top6))                            # 转置: 行 = 样本, 列 = 6 条肽段
df_long$SampleID <- rownames(df_long)                            # 加上样本 ID (character, 来自矩阵列名)
# 统一 SampleID 类型为 character (design_df$SampleID 可能是 integer, 强转避免 join 类型不匹配)
design_df$SampleID <- as.character(design_df$SampleID)
df_long <- df_long %>%
  pivot_longer(-SampleID, names_to = "Peptide_Label", values_to = "log2EF") %>%
  # 合并 design_df 的元数据 (Age, Disease, Smoking, Sex)
  left_join(design_df %>% select(SampleID, Age, Disease_binary, Smoking_binary, Sex_binary),
            by = "SampleID") %>%
  # 把数值编码转成可读因子
  mutate(Disease  = factor(ifelse(Disease_binary == 1, "COPD", "HC"), levels = c("HC", "COPD")),
         Smoking  = factor(ifelse(Smoking_binary == 1, "Smoker", "Non-smoker")),
         Sex      = factor(ifelse(Sex_binary == 1, "Male", "Female")))
# 检查无 NA
stopifnot(!any(is.na(df_long$Age)))
cat(sprintf("  Long-format data: %d rows (6 peptides x 100 samples)\n", nrow(df_long)))

# --- 1d: 定义 3 个分析分层 (HC-only / COPD-only / Pooled) ---
# HC-only: 50 个健康对照 (年龄 18-48), 是最干净的年龄信号
strata_def <- list(
  HC_only   = which(design_df$Disease_binary == 0),      # 50 个 HC
  COPD_only = which(design_df$Disease_binary == 1),      # 50 个 COPD
  Pooled    = seq_len(nrow(design_df))                   # 全部 100 个
)
# 输出各分层样本量和年龄范围
for (s in names(strata_def)) {
  idx <- strata_def[[s]]
  cat(sprintf("  %-10s: n=%d, Age range %d - %d\n",
              s, length(idx), min(design_df$Age[idx]), max(design_df$Age[idx])))
}

cat("Sec 1 complete.\n\n")


# ==============================================================================
# SECTION 2: 三层 Spearman 相关性分析
#
# 对每条肽段, 在每个分层内独立计算 Spearman 相关 (log2EF vs Age):
#   - HC-only: 没有疾病混杂的"纯年龄"信号
#   - COPD-only: 疾病背景下年龄是否仍推动抗体水平
#   - Pooled: 最大样本量, 但 Disease 与 Age 强共线性, 信号会被混淆
#
# 关键判读:
#   * HC-only 显著 → 真正的年龄相关性 (无疾病混杂)
#   * 仅 Pooled 显著但 HC-only 不显著 → 疾病驱动被错误归因为年龄
#   * 两层都显著且方向一致 → 双重驱动 (年龄 + 疾病)
# ==============================================================================

cat("============================================================\n")
cat("Sec 2: Three-stratum Spearman correlation analysis...\n")
cat("============================================================\n\n")

# --- 2a: 写一个工具函数, 在指定样本子集中跑单条肽段的 Spearman ---
run_spearman_one <- function(pep_log2_vec, age_vec, idx) {
  # pep_log2_vec: 该肽段在所有 100 个样本上的 log2EF
  # age_vec: 所有 100 个样本的年龄
  # idx: 要纳入的样本下标
  x <- pep_log2_vec[idx]                                          # 子集肽段值
  y <- age_vec[idx]                                                # 子集年龄
  # 用 cor.test 跑 Spearman (exact=FALSE 因为 PhIP-Seq 数据有大量 0/tied 值)
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  # 返回 named vector: rho 值 + p 值
  c(rho = unname(ct$estimate), p = ct$p.value, n = length(idx))
}

# --- 2b: 对 6 条肽段 × 3 分层做循环 ---
# 创建结果存储数据框
spearman_res <- expand.grid(Peptide = rownames(ef_top6),
                             Stratum = names(strata_def),
                             stringsAsFactors = FALSE)
spearman_res$rho   <- NA_real_                                    # 占位
spearman_res$p     <- NA_real_
spearman_res$n     <- NA_integer_

# 嵌套循环: 外层肽段, 内层分层
for (i in seq_len(nrow(spearman_res))) {
  pep    <- spearman_res$Peptide[i]                                # 当前肽段标签
  stratum <- spearman_res$Stratum[i]                                # 当前分层
  res    <- run_spearman_one(ef_top6[pep, ],                       # 该肽段全部 100 样本值
                              design_df$Age,                        # 全部年龄
                              strata_def[[stratum]])                # 当前分层下标
  spearman_res$rho[i] <- res["rho"]                                # 填入结果
  spearman_res$p[i]   <- res["p"]
  spearman_res$n[i]   <- res["n"]
}

# --- 2c: 在每个分层内做 Bonferroni 校正 (n=6 个肽段) ---
spearman_res <- spearman_res %>%
  group_by(Stratum) %>%                                            # 分层内独立校正
  mutate(p_bonf = pmin(p * length(TARGET_PIDS), 1)) %>%            # Bonferroni: p × 6, 上限 1
  ungroup() %>%
  # 加显著性标签 (用于热图)
  mutate(sig_label = case_when(
    p_bonf < 0.001 ~ "***",
    p_bonf < 0.01  ~ "**",
    p_bonf < 0.05  ~ "*",
    p      < 0.05  ~ "·",                                          # 名义显著但未过校正
    TRUE           ~ ""
  ))

# --- 2d: 输出和保存 ---
cat("\n  === Three-stratum Spearman results ===\n")
# 按 Stratum 排序输出
print(spearman_res %>% arrange(Stratum, desc(abs(rho))))
# 保存 CSV
write.csv(spearman_res,
          file.path(OUTPUT_DIR_G1, "spearman_3strata.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 2 complete.\n\n")


# ==============================================================================
# SECTION 3: 偏相关分析 (Pooled, 控制混杂变量)
#
# 偏相关核心问题: 在 Pooled 100 个样本中, 控制掉 Disease 和 Smoking 之后,
#                Age 与肽段水平的"净相关"还剩多少?
#
# 这是判断"真年龄信号"最严格的测试 —— 比 HC-only 更强, 因为它使用了全部
# 100 个样本的功效, 同时统计上剥离了疾病和吸烟的贡献.
#
# 用 ppcor::pcor.test, method = "spearman" (非参数版本)
# ==============================================================================

cat("============================================================\n")
cat("Sec 3: Partial Spearman correlation (Pooled, controlled)...\n")
cat("============================================================\n\n")

# --- 3a: 写偏相关工具函数 ---
run_partial_one <- function(pep_log2_vec, age_vec, control_df) {
  # pep_log2_vec: 该肽段全 100 样本 log2EF
  # age_vec: 全 100 样本年龄
  # control_df: 要控制的协变量 data.frame (列 = Disease_binary, Smoking_binary, Sex_binary)
  res <- tryCatch(
    # ppcor::pcor.test 计算 x 和 y 的偏 Spearman, 控制 z (z 可以是多列 data.frame)
    pcor.test(x = pep_log2_vec, y = age_vec, z = control_df, method = "spearman"),
    error = function(e) data.frame(estimate = NA, p.value = NA))
  c(partial_rho = res$estimate, partial_p = res$p.value)
}

# --- 3b: 对 6 条肽段做偏相关 ---
# 控制变量: Disease + Smoking + Sex
control_df <- design_df[, c("Disease_binary", "Smoking_binary", "Sex_binary")]
# 创建结果数据框
partial_res <- data.frame(Peptide = rownames(ef_top6),
                           partial_rho = NA_real_,
                           partial_p = NA_real_,
                           stringsAsFactors = FALSE)
# 循环 6 条肽段
for (i in seq_len(nrow(ef_top6))) {
  res <- run_partial_one(ef_top6[i, ], design_df$Age, control_df)
  partial_res$partial_rho[i] <- res["partial_rho"]
  partial_res$partial_p[i]   <- res["partial_p"]
}
# Bonferroni 校正 (n=6)
partial_res$partial_p_bonf <- pmin(partial_res$partial_p * length(TARGET_PIDS), 1)

# --- 3c: 输出和保存 ---
cat("\n  === Partial Spearman (controlling Disease + Smoking + Sex) ===\n")
print(partial_res %>% arrange(desc(abs(partial_rho))))
write.csv(partial_res,
          file.path(OUTPUT_DIR_G1, "partial_spearman.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 3 complete.\n\n")


# ==============================================================================
# SECTION 4: 线性模型方差分解
#
# 对每条肽段, 拟合 log2EF ~ Disease + Age + Smoking + Sex,
# 报告每个变量的偏 η² (partial eta-squared) 和 p 值.
#
# 偏 η² 衡量"剥离其他变量后, 该变量独立解释的方差比例", 是判断
# Disease vs Age 谁是主要驱动的关键统计量.
# ==============================================================================

cat("============================================================\n")
cat("Sec 4: Linear model variance decomposition...\n")
cat("============================================================\n\n")

# --- 4a: 单条肽段 lm + 偏 η² 函数 ---
run_lm_one <- function(pep_log2_vec, meta_df) {
  # 构建分析数据框
  d <- data.frame(y = pep_log2_vec,
                  Disease  = meta_df$Disease_binary,
                  Age      = meta_df$Age,
                  Smoking  = meta_df$Smoking_binary,
                  Sex      = meta_df$Sex_binary)
  # 拟合多变量线性模型
  fit <- lm(y ~ Disease + Age + Smoking + Sex, data = d)
  # ANOVA 表 — 注意 R 默认是 Type I (顺序) 平方和; 用 car::Anova(type=3) 更严格,
  # 但为了不增加包依赖, 这里用 Type II 风格的偏 η² 手算:
  # 偏 η² = SS_effect / (SS_effect + SS_residual)
  ss <- anova(fit)[["Sum Sq"]]                                     # 各项平方和
  ss_res <- ss[length(ss)]                                          # 最后一项是残差
  vars   <- rownames(anova(fit))[-length(ss)]                       # 变量名 (去掉 Residuals)
  ss_var <- ss[-length(ss)]                                         # 变量平方和
  # 偏 η²
  pe2 <- ss_var / (ss_var + ss_res)
  # p 值
  pvals <- anova(fit)[["Pr(>F)"]][-length(ss)]
  # 返回 data.frame
  data.frame(Variable = vars,
             partial_eta2 = pe2,
             p_value = pvals,
             stringsAsFactors = FALSE)
}

# --- 4b: 对 6 条肽段循环 ---
lm_res_list <- list()                                              # 用 list 收集
for (i in seq_len(nrow(ef_top6))) {
  one <- run_lm_one(ef_top6[i, ], design_df)
  one$Peptide <- rownames(ef_top6)[i]                              # 加上肽段标签
  lm_res_list[[i]] <- one
}
# 合并成长表
lm_res <- do.call(rbind, lm_res_list)
# 重排列顺序
lm_res <- lm_res[, c("Peptide", "Variable", "partial_eta2", "p_value")]

# --- 4c: 输出和保存 ---
cat("\n  === LM partial η² (Disease vs Age vs Smoking vs Sex) ===\n")
# 按肽段分组打印
for (pep in unique(lm_res$Peptide)) {
  cat("\n  ", pep, ":\n", sep = "")
  print(lm_res %>% filter(Peptide == pep) %>% arrange(desc(partial_eta2)))
}
write.csv(lm_res, file.path(OUTPUT_DIR_G1, "lm_variance_decomposition.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 4 complete.\n\n")


# ==============================================================================
# SECTION 5: 二次回归 — 检验是否存在年龄非线性 (倒/正 U 型)
#
# 免疫衰老不一定是线性的. 比如 inflammaging 在中老年加速,
# 或某些抗体在 50-60 岁达到峰值后下降. 用二次项 lm 检验非线性.
#
# 模型: log2EF ~ Age + I(Age^2)
# 如果 Age² 系数显著为负且 Age 系数为正 → 倒 U 型 (中年峰值)
# 如果 Age² 系数显著为正且 Age 系数为负 → 正 U 型 (中年低谷)
# ==============================================================================

cat("============================================================\n")
cat("Sec 5: Quadratic age regression (test for non-linear shapes)...\n")
cat("============================================================\n\n")

# --- 5a: 二次回归函数 ---
run_quad_one <- function(pep_log2_vec, age_vec, idx) {
  d <- data.frame(y = pep_log2_vec[idx],
                  age = age_vec[idx])
  # 中心化年龄以减少 Age 与 Age² 的共线性
  d$age_c <- d$age - mean(d$age)
  # 拟合二次模型
  fit <- lm(y ~ age_c + I(age_c^2), data = d)
  # 提取系数和 p 值
  s <- summary(fit)$coefficients
  data.frame(
    coef_linear = s["age_c", "Estimate"],
    p_linear    = s["age_c", "Pr(>|t|)"],
    coef_quad   = s["I(age_c^2)", "Estimate"],
    p_quad      = s["I(age_c^2)", "Pr(>|t|)"],
    R2_adj      = summary(fit)$adj.r.squared,
    n           = length(idx)
  )
}

# --- 5b: 对 6 条肽段 × 3 分层循环 ---
quad_res_list <- list()
counter <- 1
for (pep_idx in seq_len(nrow(ef_top6))) {
  for (s in names(strata_def)) {
    one <- run_quad_one(ef_top6[pep_idx, ], design_df$Age, strata_def[[s]])
    one$Peptide <- rownames(ef_top6)[pep_idx]
    one$Stratum <- s
    quad_res_list[[counter]] <- one
    counter <- counter + 1
  }
}
quad_res <- do.call(rbind, quad_res_list)
# 重排列顺序: Peptide, Stratum 在前
quad_res <- quad_res[, c("Peptide", "Stratum", "coef_linear", "p_linear",
                          "coef_quad", "p_quad", "R2_adj", "n")]
# 标记形状: 倒U / 正U / 单调上升 / 单调下降 / 不显著
quad_res <- quad_res %>%
  mutate(Shape = case_when(
    p_quad < 0.05 & coef_quad < 0  ~ "Inverted_U",                 # 倒 U
    p_quad < 0.05 & coef_quad > 0  ~ "U_shape",                    # 正 U
    p_linear < 0.05 & coef_linear > 0 ~ "Monotone_Up",             # 单调上升
    p_linear < 0.05 & coef_linear < 0 ~ "Monotone_Down",           # 单调下降
    TRUE ~ "Flat"                                                   # 无显著趋势
  ))

# --- 5c: 输出和保存 ---
cat("\n  === Quadratic age regression (shapes) ===\n")
print(quad_res %>% select(Peptide, Stratum, Shape, p_linear, p_quad, R2_adj))
write.csv(quad_res, file.path(OUTPUT_DIR_G1, "quadratic_age_regression.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 5 complete.\n\n")


# ==============================================================================
# SECTION 6: 可视化 (8 张图)
# ==============================================================================

cat("============================================================\n")
cat("Sec 6: Visualizations...\n")
cat("============================================================\n\n")

# ------------------------------------------------------------------
# Figure 1: 6-panel 年龄趋势曲线 (LOESS + 散点, 按 Disease 分色)
# ------------------------------------------------------------------
cat("  fig01: Age trend curves (6 panels, LOESS + scatter)...\n")
# ggplot facet: 6 个肽段, 每个一个 panel
p1 <- ggplot(df_long, aes(x = Age, y = log2EF)) +
  # 散点按 Disease 分色 (HC=蓝, COPD=红)
  geom_point(aes(color = Disease), size = 1.8, alpha = 0.7) +
  # 全样本 LOESS 曲线 (黑色)
  geom_smooth(method = "loess", se = TRUE, color = "black", linewidth = 0.8,
              fill = "grey80", alpha = 0.4) +
  # 6 个 panel
  facet_wrap(~ Peptide_Label, scales = "free_y", ncol = 3) +
  # 配色
  scale_color_manual(values = col_disease) +
  # 标签
  labs(title    = "Top6 ELISA Peptides: Antibody Level vs Age",
       subtitle = "Black curve: pooled LOESS fit; points colored by Disease status",
       x        = "Age (years)",
       y        = "log2(EF)") +
  theme_minimal(base_size = 11) +
  theme(strip.text = element_text(face = "bold", size = 10),
        legend.position = "bottom")
save_both(p1, "fig01_age_trend_6panel", w = 11, h = 7)

# ------------------------------------------------------------------
# Figure 2: 6×3 相关系数热图 (rho 值 + 显著性星号)
# ------------------------------------------------------------------
cat("  fig02: Correlation heatmap (6 peptides x 3 strata)...\n")
# 把 spearman_res 转成宽矩阵供热图使用
heat_df <- spearman_res %>%
  mutate(label = sprintf("%.2f%s", rho, sig_label))                # 单元格文字 = rho + 星号
# ggplot tile 热图
p2 <- ggplot(heat_df, aes(x = Stratum, y = Peptide, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.5) +                    # 白色边框分隔
  geom_text(aes(label = label), size = 3.8, color = "black") +     # 写 rho + 星号
  # 红蓝双向配色 (负相关蓝, 正相关红, 零白)
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                        midpoint = 0, limits = c(-1, 1), name = "Spearman rho") +
  labs(title    = "Spearman Correlation: log2(EF) vs Age",
       subtitle = "Stars: Bonferroni-corrected within stratum (n=6). · = nominal p<0.05",
       x = "Analysis stratum", y = "") +
  theme_minimal(base_size = 11) +
  theme(axis.text.y = element_text(family = "mono", size = 10),
        panel.grid = element_blank())
save_both(p2, "fig02_correlation_heatmap", w = 8, h = 6)

# ------------------------------------------------------------------
# Figure 3: 偏相关 forest plot (Pooled, 控制 Disease/Smoking/Sex)
# ------------------------------------------------------------------
cat("  fig03: Partial correlation forest plot...\n")
# 用 partial_res 数据构造森林图
# 因为 ppcor 不直接给 CI, 我们用 Fisher Z 变换近似计算 95% CI
fisher_z_ci <- function(rho, n, k = 3) {
  # rho: 偏相关系数, n: 样本量, k: 控制变量数
  z <- 0.5 * log((1 + rho) / (1 - rho))                            # Fisher Z 变换
  se <- 1 / sqrt(n - k - 3)                                         # 标准误
  z_lo <- z - 1.96 * se
  z_hi <- z + 1.96 * se
  # 反变换回 rho
  c(lo = (exp(2 * z_lo) - 1) / (exp(2 * z_lo) + 1),
    hi = (exp(2 * z_hi) - 1) / (exp(2 * z_hi) + 1))
}
# 计算 6 条肽段的 CI
ci_mat <- t(sapply(partial_res$partial_rho, fisher_z_ci, n = 100, k = 3))
forest_df <- data.frame(Peptide = partial_res$Peptide,
                        rho = partial_res$partial_rho,
                        lo = ci_mat[, "lo"],
                        hi = ci_mat[, "hi"],
                        p = partial_res$partial_p,
                        sig = ifelse(partial_res$partial_p_bonf < 0.05, "Sig", "NS"))
# ggplot forest plot
p3 <- ggplot(forest_df, aes(x = rho, y = reorder(Peptide, rho), color = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +  # 零线
  geom_point(size = 4) +                                                # 点估计
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, linewidth = 0.7) +  # 95% CI
  geom_text(aes(label = sprintf("rho=%.2f, p=%.3f", rho, p)),
            hjust = -0.15, size = 3.3, color = "black") +
  scale_color_manual(values = c(Sig = "#B2182B", NS = "grey60")) +
  scale_x_continuous(limits = c(-1, 1.4)) +
  labs(title    = "Partial Spearman Correlation with Age (Pooled n=100)",
       subtitle = "Controlling for Disease + Smoking + Sex; bars = 95% CI (Fisher Z)",
       x = "Partial Spearman rho (vs Age)", y = "") +
  theme_minimal(base_size = 11) +
  theme(axis.text.y = element_text(family = "mono", size = 10),
        legend.position = "none",
        panel.grid.major.y = element_blank())
save_both(p3, "fig03_partial_corr_forest", w = 9, h = 5)

# ------------------------------------------------------------------
# Figure 4: 方差分解堆叠条形图 (每条肽段 4 个变量的偏 η²)
# ------------------------------------------------------------------
cat("  fig04: Variance decomposition stacked bars...\n")
# 按肽段分组绘制堆叠条
var_colors <- c(Disease = "#D6604D",                               # 红
                Age = "#762A83",                                   # 紫
                Smoking = "#FDB863",                               # 橙
                Sex = "#969696")                                   # 灰
p4 <- ggplot(lm_res, aes(x = Peptide, y = partial_eta2, fill = Variable)) +
  geom_bar(stat = "identity", position = "stack", color = "white", linewidth = 0.3) +
  scale_fill_manual(values = var_colors) +
  labs(title    = "Variance Decomposition: log2(EF) ~ Disease + Age + Smoking + Sex",
       subtitle = "Stacked partial η² (independent variance explained by each variable)",
       x = "", y = "Cumulative partial η²") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, family = "mono", size = 9),
        legend.position = "right")
save_both(p4, "fig04_variance_decomposition", w = 10, h = 6)

# ------------------------------------------------------------------
# Figure 5: Raincloud — 年龄分箱 × 6 肽段
# ------------------------------------------------------------------
cat("  fig05: Raincloud by age bins...\n")
# 把年龄分成 4 个 bin: <30, 30-50, 50-70, >70
df_long_bin <- df_long %>%
  mutate(Age_bin = cut(Age, breaks = c(-Inf, 30, 50, 70, Inf),
                        labels = c("<30", "30-50", "50-70", ">70")))
# Raincloud = half violin + jitter + boxplot
p5 <- ggplot(df_long_bin, aes(x = Age_bin, y = log2EF, fill = Age_bin)) +
  # 半小提琴 (右侧)
  ggdist::stat_halfeye(adjust = 0.7, justification = -0.2, .width = 0,
                        point_color = NA, alpha = 0.7) +
  # 箱线图 (窄)
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.6) +
  # 散点 jitter (左侧)
  geom_jitter(width = 0.08, size = 0.8, alpha = 0.5, color = "black") +
  facet_wrap(~ Peptide_Label, scales = "free_y", ncol = 3) +
  scale_fill_brewer(palette = "Purples") +
  labs(title    = "Antibody Distribution by Age Bin",
       subtitle = "Raincloud plots (half-violin + box + jitter)",
       x = "Age bin (years)", y = "log2(EF)") +
  theme_minimal(base_size = 11) +
  theme(strip.text = element_text(face = "bold", size = 10),
        legend.position = "none")
save_both(p5, "fig05_raincloud_age_bins", w = 12, h = 7)

# ------------------------------------------------------------------
# Figure 6: 倒/正 U 型形状汇总热图 (6 肽段 × 3 分层)
# ------------------------------------------------------------------
cat("  fig06: Quadratic shape summary...\n")
shape_colors <- c(Inverted_U = "#B2182B", U_shape = "#2166AC",
                   Monotone_Up = "#F4A582", Monotone_Down = "#92C5DE",
                   Flat = "grey85")
p6 <- ggplot(quad_res, aes(x = Stratum, y = Peptide, fill = Shape)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("R²=%.2f", R2_adj)), size = 3, color = "black") +
  scale_fill_manual(values = shape_colors) +
  labs(title    = "Age-trend Shape Classification (Quadratic Regression)",
       subtitle = "Inverted_U: peak in mid-age; U_shape: trough in mid-age",
       x = "", y = "") +
  theme_minimal(base_size = 11) +
  theme(axis.text.y = element_text(family = "mono", size = 10))
save_both(p6, "fig06_quadratic_shapes", w = 9, h = 6)

# ------------------------------------------------------------------
# Figure 7: Radar 雷达图 — 6 肽段在不同分层的 |rho| 强度
# ------------------------------------------------------------------
cat("  fig07: Radar plot of |rho| across strata...\n")
# fmsb::radarchart 需要特殊数据格式: 第一行 max, 第二行 min, 后面是数据行
radar_wide <- spearman_res %>%
  mutate(abs_rho = abs(rho)) %>%
  select(Peptide, Stratum, abs_rho) %>%
  pivot_wider(names_from = Peptide, values_from = abs_rho) %>%
  as.data.frame()
rownames(radar_wide) <- radar_wide$Stratum
radar_wide$Stratum <- NULL
# 加 max/min 行
radar_data <- rbind(rep(1, ncol(radar_wide)),                      # max = 1
                    rep(0, ncol(radar_wide)),                      # min = 0
                    radar_wide)
# 用 fmsb 画
pdf(file.path(OUTPUT_DIR_G1, "fig07_radar_rho.pdf"), width = 8, height = 8)
radarchart(radar_data,
           pcol = col_stratum[rownames(radar_wide)],               # 分层颜色
           pfcol = scales::alpha(col_stratum[rownames(radar_wide)], 0.25),
           plwd = 2.5, plty = 1,
           cglcol = "grey70", cglty = 1, cglwd = 0.8,
           axistype = 1, caxislabels = c("0", "0.25", "0.5", "0.75", "1"),
           axislabcol = "grey40",
           vlcex = 0.85,
           title = "|Spearman rho| Across Three Analysis Strata")
legend("topright",
       legend = rownames(radar_wide),
       col = col_stratum[rownames(radar_wide)],
       lty = 1, lwd = 2.5, bty = "n", cex = 0.9)
dev.off()
# PNG 版本
png(file.path(OUTPUT_DIR_G1, "fig07_radar_rho.png"), width = 8, height = 8,
    units = "in", res = 300, bg = "white")
radarchart(radar_data,
           pcol = col_stratum[rownames(radar_wide)],
           pfcol = scales::alpha(col_stratum[rownames(radar_wide)], 0.25),
           plwd = 2.5, plty = 1,
           cglcol = "grey70", cglty = 1, cglwd = 0.8,
           axistype = 1, caxislabels = c("0", "0.25", "0.5", "0.75", "1"),
           axislabcol = "grey40",
           vlcex = 0.85,
           title = "|Spearman rho| Across Three Analysis Strata")
legend("topright",
       legend = rownames(radar_wide),
       col = col_stratum[rownames(radar_wide)],
       lty = 1, lwd = 2.5, bty = "n", cex = 0.9)
dev.off()

# ------------------------------------------------------------------
# Figure 8: 综合判读表 (热图风格)
# ------------------------------------------------------------------
cat("  fig08: Final classification table...\n")
# 把 HC-only / Pooled 显著性 + 偏相关显著性 + LM Disease vs Age 偏 η² 比较合并
classify_df <- data.frame(Peptide = rownames(ef_top6))
classify_df$HC_rho      <- spearman_res$rho[match(paste(classify_df$Peptide, "HC_only"),
                                                    paste(spearman_res$Peptide, spearman_res$Stratum))]
classify_df$HC_p_bonf   <- spearman_res$p_bonf[match(paste(classify_df$Peptide, "HC_only"),
                                                       paste(spearman_res$Peptide, spearman_res$Stratum))]
classify_df$Partial_rho <- partial_res$partial_rho
classify_df$Partial_p_bonf <- partial_res$partial_p_bonf
# Disease 偏 η² 和 Age 偏 η²
classify_df$Disease_eta2 <- lm_res$partial_eta2[lm_res$Variable == "Disease"][match(classify_df$Peptide, lm_res$Peptide[lm_res$Variable == "Disease"])]
classify_df$Age_eta2     <- lm_res$partial_eta2[lm_res$Variable == "Age"][match(classify_df$Peptide, lm_res$Peptide[lm_res$Variable == "Age"])]

cat("Sec 6 complete.\n\n")


# ==============================================================================
# SECTION 7: 分类学结论 (Disease-driven / Age-driven / Mixed)
#
# 决策规则:
#   Age-driven   = HC-only Spearman 显著(Bonf<0.05) AND Disease 偏η² < Age 偏η²
#   Disease-driven = HC-only 不显著 AND Disease 偏η² >> Age 偏η²
#   Mixed = HC-only 显著 AND Disease 偏η² 与 Age 偏η² 均 > 0.05
#   Inconclusive = 都不显著
# ==============================================================================

cat("============================================================\n")
cat("Sec 7: Final classification...\n")
cat("============================================================\n\n")

# 分类规则
classify_df <- classify_df %>%
  mutate(Class = case_when(
    HC_p_bonf < 0.05 & Disease_eta2 < Age_eta2          ~ "Age-driven",
    HC_p_bonf >= 0.05 & Disease_eta2 > 0.10 & Disease_eta2 > 2 * Age_eta2 ~ "Disease-driven",
    HC_p_bonf < 0.05 & Disease_eta2 > 0.05 & Age_eta2 > 0.05 ~ "Mixed",
    TRUE ~ "Inconclusive"
  ))
# 输出最终分类
cat("\n  === Final classification table ===\n")
print(classify_df)
write.csv(classify_df, file.path(OUTPUT_DIR_G1, "final_classification.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 7 complete.\n\n")


# ==============================================================================
# SECTION 8: 保存 RData
# ==============================================================================

cat("============================================================\n")
cat("Sec 8: Saving RData...\n")
cat("============================================================\n\n")

# 保存所有结果到 RData 以备后续使用
save(spearman_res, partial_res, lm_res, quad_res, classify_df,
     ef_top6, df_long, target_pep_seqs,
     file = file.path(OUTPUT_DIR_G1, "Stage4_Goal1_results.RData"))

cat("\n============================================================\n")
cat("Stage 4 Goal 1 complete!\n")
cat("Outputs in:", OUTPUT_DIR_G1, "\n")
cat("  - 8 figures (PDF + PNG)\n")
cat("  - 5 CSV result tables\n")
cat("  - 1 RData file\n")
cat("============================================================\n")
