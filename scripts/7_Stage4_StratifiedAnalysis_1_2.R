################################################################################
#
#  PhIP-Seq COPD - Stage 4 Goal 2: 50vs50 数据的年龄/吸烟分层分析
#  Stratified Analysis: Age & Smoking Effects on the Full Peptide Library
#
#  项目编号: LCKY-2024-035
#  作者: Zhaohui (Marvin) Man
#  日期: 2026年3月
#
#  研究目的:
#    在已有 50vs50 数据中, 设计 Age 和 Smoking 的分层, 系统评估每条肽段的
#    抗体水平由 Disease / Age / Smoking 中的哪个变量主导. 这是对 Stage 1
#    "差异分析未校正混杂"局限的方法学补救.
#
#  与 Goal 1 的区别:
#    - Goal 1: 6 条 Top6 肽段的"深度"分析 (相关 + 偏相关 + 二次回归)
#    - Goal 2: 全部 5,592 条预筛选肽段的"广度"扫描 (方差分解 + 分类)
#
#  核心问题:
#    Q1: 5,592 条预筛选肽段中, 多少是 Disease-driven? Age-driven? Smoking-driven?
#    Q2: 整体肽段谱的方差分配 (PERMANOVA): 三个变量各解释多少 R²?
#    Q3: Stage 1 报告的 Gold/Silver/Bronze 候选, 在剥离年龄后还剩几个真信号?
#    Q4: 吸烟 × 疾病是否有交互效应? (吸烟 COPD 与吸烟 HC 的肽段差异)
#
#  分析架构 (8 个 Section):
#    Sec 0: 配置 + 加载 Stage 1 RData
#    Sec 1: PERMANOVA 整体方差分解 (vegan::adonis2)
#    Sec 2: 全肽段单变量 LM 方差分解 (5,592 条)
#    Sec 3: 全肽段三类驱动分类 (Disease / Age / Smoking / Mixed / None)
#    Sec 4: 偏相关扫描 (Pooled, 控制其他变量)
#    Sec 5: Smoking × Disease 交互分析 (2×2 分层 Fisher OR)
#    Sec 6: 与 Stage 1 Gold/Silver 候选交叉验证
#    Sec 7: 可视化 (10 张图)
#    Sec 8: 保存
#
#  方法学决策:
#    [1] PERMANOVA (Bray-Curtis 距离, 来自 log2EF 矩阵): 整体谱的方差分解,
#        这是肽段组学领域的标准做法
#        参考 Anderson 2001 Austral Ecol; Andreu-Sanchez 2023 Immunity 也用
#    [2] 单条肽段 lm + 偏 η²: 与 Goal 1 一致, 便于跨目标比较
#    [3] 分类规则的阈值 (η² 0.05 / 0.10) 来自 Cohen 1988 的小/中/大效应惯例
#    [4] 偏相关扫描用 Spearman 版本以匹配 Goal 1
#    [5] Smoking × Disease 交互: 用 lm(log2EF ~ Disease * Smoking) 看交互项 p
#
#  参考文献:
#    [1] Anderson MJ. Austral Ecol 2001;26:32-46.
#        → PERMANOVA 方差分析框架
#    [2] Oksanen J et al. vegan: Community Ecology Package. R package.
#        → adonis2 实现
#    [3] Andreu-Sanchez S et al. Immunity 2023;56(6):1376-92.
#        → PhIP-Seq 中的 PERMANOVA 应用
#    [4] Cohen J. Statistical Power Analysis. 1988.
#        → 偏 η² 效应量阈值惯例
#    [5] Lakens D. Front Psychol 2013;4:863.
#        → 偏 η² 计算与解读
#
################################################################################


# ==============================================================================
# SECTION 0: 配置与数据加载
# ==============================================================================

cat("============================================================\n")
cat("Stage 4 Goal 2: Stratified Analysis (Age / Smoking / Disease)\n")
cat("Full peptide library scan on 50vs50 data\n")
cat("============================================================\n\n")

# --- 0a: 配置 ---
STAGE1_RDATA <- "results_ef/PhIPseq_EF_v3.RData"                   # Stage 1 RData
OUTPUT_DIR_G2 <- "results_stage4_goal2_stratified"
if (!dir.exists(OUTPUT_DIR_G2)) dir.create(OUTPUT_DIR_G2, recursive = TRUE)

# 效应量阈值 (Cohen 1988 惯例)
ETA2_SMALL  <- 0.01                                                 # 小效应
ETA2_MEDIUM <- 0.06                                                 # 中效应
ETA2_LARGE  <- 0.14                                                 # 大效应

# 显著性
ALPHA_FDR <- 0.05

# --- 0b: R 包 ---
cat("Sec 0: Loading packages...\n")
cran_mirror <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN"
needed <- c("dplyr", "tidyr", "ggplot2", "ggrepel",                # 基础
            "vegan",                                                  # PERMANOVA (adonis2)
            "ppcor",                                                  # 偏相关
            "patchwork",                                              # 拼图
            "ggalluvial",                                             # alluvial 流图
            "scales", "RColorBrewer",                                 # 配色
            "pheatmap")                                               # 热图
missing <- needed[!sapply(needed, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) install.packages(missing, repos = cran_mirror)
for (pkg in needed) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
select <- dplyr::select; filter <- dplyr::filter

# --- 0c: 加载 Stage 1 RData ---
cat("  Loading Stage 1 RData from:", STAGE1_RDATA, "\n")
load(STAGE1_RDATA)

# 检查必需对象
required_objs <- c("design_df", "ef_log2", "binary_mat",
                   "pep_to_id", "pep_to_gene")
for (obj in required_objs) {
  if (!exists(obj)) stop(sprintf("Required object missing: %s", obj))
}

# 加载 Stage 1 的预筛选肽段集 (5,592 条)
# Stage 1 脚本中 Section 4 创建了 keep_idx 和过滤后的矩阵; 
# 它们应该存在于 RData 中
if (!exists("keep_idx")) {
  # 如果 keep_idx 不存在, 手动重建 (按 Stage 1 的标准: 至少 10% 阳性率)
  cat("  keep_idx not found; rebuilding from binary_mat (≥10% positivity)...\n")
  pos_copd <- rowSums(binary_mat[, design_df$Disease_binary == 1])
  pos_hc   <- rowSums(binary_mat[, design_df$Disease_binary == 0])
  keep_idx <- which(pos_copd >= 5 | pos_hc >= 5)
}
cat(sprintf("  Pre-filtered peptides: %d\n", length(keep_idx)))

# 统一 SampleID 类型为 character (避免 left_join 时与矩阵列名类型不匹配)
design_df$SampleID <- as.character(design_df$SampleID)

# 提取过滤后的矩阵
ef_log2_keep <- ef_log2[keep_idx, , drop = FALSE]
binary_keep  <- binary_mat[keep_idx, , drop = FALSE]
n_peps <- nrow(ef_log2_keep)
cat(sprintf("  ef_log2_keep: %d peptides x %d samples\n", n_peps, ncol(ef_log2_keep)))

# --- 0d: 共用工具 ---
# 5 类驱动配色
col_driver <- c(Disease_only = "#D6604D",                          # 红 — 纯疾病
                Age_only     = "#762A83",                          # 紫 — 纯年龄
                Smoking_only = "#FDB863",                          # 橙 — 纯吸烟
                Mixed        = "#5AAE61",                          # 绿 — 混合
                None         = "grey80")                           # 灰 — 无显著

save_both <- function(p, fn, w = 8, h = 6) {
  ggsave(file.path(OUTPUT_DIR_G2, paste0(fn, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUTPUT_DIR_G2, paste0(fn, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
}

cat("Sec 0 complete.\n\n")


# ==============================================================================
# SECTION 1: PERMANOVA 整体方差分解
#
# 用 vegan::adonis2 在整个肽段谱 (5,592 条) 上做多变量方差分解.
# 这告诉我们: 三个变量 (Disease/Age/Smoking) 各自解释了肽段谱整体方差的多少.
# 与单条肽段分析相比, PERMANOVA 给出的是"整体谱级"的视角, 不受单点噪声影响.
# ==============================================================================

cat("============================================================\n")
cat("Sec 1: PERMANOVA on full peptide library...\n")
cat("============================================================\n\n")

# --- 1a: 准备数据 ---
# adonis2 期望"样本 × 特征"的矩阵 (与肽段方向相反, 转置一下)
ef_t <- t(ef_log2_keep)                                            # 100 x 5,592

# 准备元数据
meta <- design_df %>%
  mutate(Disease  = factor(ifelse(Disease_binary == 1, "COPD", "HC")),
         Smoking  = factor(ifelse(Smoking_binary == 1, "Smoker", "Nonsmoker")),
         Sex      = factor(ifelse(Sex_binary == 1, "M", "F")))

# --- 1b: PERMANOVA (Bray-Curtis 距离) ---
# 因为 log2EF 可能有 0, 用 Bray-Curtis 之前先平移 (加 0.001 避免全 0 行)
cat("  Computing Bray-Curtis distance matrix...\n")
ef_t_shift <- ef_t + 0.001                                          # 极小常数避免 0 距离
dist_bc <- vegan::vegdist(ef_t_shift, method = "bray")              # Bray-Curtis 距离

# 跑 PERMANOVA — 顺序: Disease → Age → Smoking → Sex
# 这个顺序很重要, 因为 adonis2 默认 Type I 平方和 (顺序拟合)
# Type II 在新版 vegan 中通过 by="margin" 提供
cat("  Running adonis2 (by='margin' for Type II)...\n")
set.seed(42)
permanova_res <- vegan::adonis2(dist_bc ~ Disease + Age + Smoking + Sex,
                                  data = meta,
                                  permutations = 999,
                                  by = "margin")
print(permanova_res)
# 提取 R² 用于后续可视化
permanova_df <- as.data.frame(permanova_res) %>%
  tibble::rownames_to_column("Variable") %>%
  filter(Variable %in% c("Disease", "Age", "Smoking", "Sex"))
write.csv(permanova_df, file.path(OUTPUT_DIR_G2, "permanova_results.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 1 complete.\n\n")


# ==============================================================================
# SECTION 2: 全肽段单变量 LM 方差分解
#
# 对 5,592 条肽段每一条都拟合 lm(log2EF ~ Disease + Age + Smoking + Sex),
# 提取 4 个变量的偏 η² 和 p 值. 这是"广度"扫描的核心步骤.
# ==============================================================================

cat("============================================================\n")
cat("Sec 2: Per-peptide LM variance decomposition...\n")
cat("============================================================\n\n")

# --- 2a: 单条肽段 LM 函数 ---
lm_one_peptide <- function(y_vec, meta_df) {
  d <- data.frame(y = y_vec,
                  Disease  = meta_df$Disease_binary,
                  Age      = meta_df$Age,
                  Smoking  = meta_df$Smoking_binary,
                  Sex      = meta_df$Sex_binary)
  fit <- lm(y ~ Disease + Age + Smoking + Sex, data = d)
  ss     <- anova(fit)[["Sum Sq"]]
  ss_res <- ss[length(ss)]
  ss_var <- ss[-length(ss)]
  pe2    <- ss_var / (ss_var + ss_res)                             # 偏 eta^2
  pvals  <- anova(fit)[["Pr(>F)"]][-length(ss)]
  c(eta2_Disease = pe2[1], eta2_Age = pe2[2],
    eta2_Smoking = pe2[3], eta2_Sex = pe2[4],
    p_Disease = pvals[1], p_Age = pvals[2],
    p_Smoking = pvals[3], p_Sex = pvals[4])
}

# --- 2b: 对 5,592 条肽段循环 ---
# 这一步可能慢 (几秒到几十秒, 取决于 CPU)
cat(sprintf("  Running LM on %d peptides... (this may take 30-60s)\n", n_peps))
t0 <- Sys.time()
# apply 跨行 (每行一条肽段)
lm_mat <- t(apply(ef_log2_keep, 1, lm_one_peptide, meta_df = design_df))
t1 <- Sys.time()
cat(sprintf("  LM scan done in %.1f seconds.\n", as.numeric(t1 - t0, units = "secs")))

# 转成数据框
lm_df <- as.data.frame(lm_mat)
lm_df$Peptide <- rownames(ef_log2_keep)
lm_df$Peptide_ID <- pep_to_id[lm_df$Peptide]
lm_df$GeneName   <- pep_to_gene[lm_df$Peptide]

# --- 2c: 多重比较校正 (BH FDR, 对每个变量独立) ---
for (v in c("Disease", "Age", "Smoking", "Sex")) {
  pcol <- paste0("p_", v)
  fcol <- paste0("fdr_", v)
  lm_df[[fcol]] <- p.adjust(lm_df[[pcol]], method = "BH")
}

# 保存全表 (5,592 行)
write.csv(lm_df, file.path(OUTPUT_DIR_G2, "lm_per_peptide_full.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
cat(sprintf("  Full LM table saved (%d peptides x %d columns).\n",
            nrow(lm_df), ncol(lm_df)))

cat("Sec 2 complete.\n\n")


# ==============================================================================
# SECTION 3: 全肽段三类驱动分类
#
# 决策规则 (按优先级判定):
#   Disease_only: fdr_Disease<0.05 & eta2_Disease>0.06 & 其他三个 fdr>=0.05
#   Age_only    : fdr_Age<0.05     & eta2_Age>0.06     & 其他三个 fdr>=0.05
#   Smoking_only: fdr_Smoking<0.05 & eta2_Smoking>0.06 & 其他三个 fdr>=0.05
#   Mixed       : 任意两个或以上变量 fdr<0.05 且 eta2>0.06
#   None        : 所有变量 fdr>=0.05 或 eta2<0.06
# ==============================================================================

cat("============================================================\n")
cat("Sec 3: Driver classification for 5,592 peptides...\n")
cat("============================================================\n\n")

# 显著性 + 中效应布尔列
lm_df <- lm_df %>%
  mutate(
    sig_Disease = fdr_Disease < ALPHA_FDR & eta2_Disease > ETA2_MEDIUM,
    sig_Age     = fdr_Age     < ALPHA_FDR & eta2_Age     > ETA2_MEDIUM,
    sig_Smoking = fdr_Smoking < ALPHA_FDR & eta2_Smoking > ETA2_MEDIUM,
    sig_Sex     = fdr_Sex     < ALPHA_FDR & eta2_Sex     > ETA2_MEDIUM,
    n_sig = sig_Disease + sig_Age + sig_Smoking + sig_Sex
  )

# 分类
lm_df <- lm_df %>%
  mutate(Driver = case_when(
    n_sig == 0 ~ "None",
    n_sig == 1 & sig_Disease ~ "Disease_only",
    n_sig == 1 & sig_Age     ~ "Age_only",
    n_sig == 1 & sig_Smoking ~ "Smoking_only",
    n_sig == 1 & sig_Sex     ~ "Sex_only",                          # 罕见, 单独标注
    n_sig >= 2 ~ "Mixed",
    TRUE ~ "Other"
  ))

# 统计每类的数量
driver_counts <- lm_df %>% count(Driver) %>% arrange(desc(n))
cat("\n  === Driver classification summary ===\n")
print(driver_counts)
write.csv(driver_counts, file.path(OUTPUT_DIR_G2, "driver_counts.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# 保存每个类别的肽段子集 (供后续注释)
for (drv in c("Disease_only", "Age_only", "Smoking_only", "Mixed")) {
  sub <- lm_df %>% filter(Driver == drv) %>% arrange(desc(eta2_Disease + eta2_Age + eta2_Smoking))
  write.csv(sub, file.path(OUTPUT_DIR_G2, paste0("driver_", drv, ".csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

cat("Sec 3 complete.\n\n")


# ==============================================================================
# SECTION 4: 偏相关扫描 (全肽段 × Age, 控制 Disease+Smoking+Sex)
#
# 这是验证 Age_only 类肽段的"真年龄信号"的关键步骤.
# 对每条 Age_only 肽段 (按 Sec 3 分类), 用 Pooled 100 样本做偏 Spearman.
# 因为偏相关计算较慢, 只对 Age_only + Mixed 子集运行.
# ==============================================================================

cat("============================================================\n")
cat("Sec 4: Partial Spearman scan for Age signals...\n")
cat("============================================================\n\n")

# --- 4a: 选出需要计算偏相关的肽段子集 ---
peps_for_partial <- lm_df %>%
  filter(Driver %in% c("Age_only", "Mixed") | sig_Age) %>%
  pull(Peptide)
cat(sprintf("  %d peptides selected for partial Spearman scan.\n", length(peps_for_partial)))

# --- 4b: 偏相关函数 ---
control_df <- design_df[, c("Disease_binary", "Smoking_binary", "Sex_binary")]
partial_spearman_one <- function(y_vec, age_vec, control_df) {
  res <- tryCatch(pcor.test(y_vec, age_vec, control_df, method = "spearman"),
                   error = function(e) data.frame(estimate = NA, p.value = NA))
  c(rho = res$estimate, p = res$p.value)
}

# --- 4c: 循环 ---
if (length(peps_for_partial) > 0) {
  cat("  Running partial Spearman... (may take 1-2 min)\n")
  partial_mat <- t(sapply(peps_for_partial, function(p) {
    partial_spearman_one(ef_log2_keep[p, ], design_df$Age, control_df)
  }))
  partial_scan <- data.frame(
    Peptide = peps_for_partial,
    Peptide_ID = pep_to_id[peps_for_partial],
    GeneName = pep_to_gene[peps_for_partial],
    partial_rho = partial_mat[, "rho"],
    partial_p = partial_mat[, "p"]
  )
  partial_scan$partial_fdr <- p.adjust(partial_scan$partial_p, method = "BH")
  partial_scan <- partial_scan %>% arrange(partial_fdr)
  
  cat("\n  === Top 20 by partial Spearman with Age ===\n")
  print(head(partial_scan, 20))
  write.csv(partial_scan, file.path(OUTPUT_DIR_G2, "partial_spearman_scan.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
} else {
  cat("  No peptides selected; skipping.\n")
  partial_scan <- data.frame()
}

cat("Sec 4 complete.\n\n")


# ==============================================================================
# SECTION 5: Smoking × Disease 交互效应分析
#
# 用 lm(log2EF ~ Disease * Smoking) 检验交互项.
# 显著的交互效应意味着 "吸烟在 COPD 和 HC 中对该肽段的影响不同".
# 这与 Stage 1 报告的 Smoking_modified 标志物概念一致, 但更严格 (LM 而非 Fisher).
# ==============================================================================

cat("============================================================\n")
cat("Sec 5: Disease x Smoking interaction analysis...\n")
cat("============================================================\n\n")

# --- 5a: 交互模型函数 ---
interaction_one <- function(y_vec, meta_df) {
  d <- data.frame(y = y_vec,
                  Disease = meta_df$Disease_binary,
                  Smoking = meta_df$Smoking_binary,
                  Age = meta_df$Age)
  # 模型含交互项 + Age 调整
  fit <- lm(y ~ Disease * Smoking + Age, data = d)
  s <- summary(fit)$coefficients
  # 提取交互项 (Disease:Smoking)
  if ("Disease:Smoking" %in% rownames(s)) {
    c(coef_int = s["Disease:Smoking", "Estimate"],
      p_int    = s["Disease:Smoking", "Pr(>|t|)"])
  } else {
    c(coef_int = NA, p_int = NA)
  }
}

# --- 5b: 全肽段循环 ---
cat("  Scanning interactions on all 5,592 peptides...\n")
t0 <- Sys.time()
int_mat <- t(apply(ef_log2_keep, 1, interaction_one, meta_df = design_df))
t1 <- Sys.time()
cat(sprintf("  Interaction scan done in %.1f seconds.\n", as.numeric(t1 - t0, units = "secs")))

int_df <- data.frame(
  Peptide = rownames(ef_log2_keep),
  Peptide_ID = pep_to_id[rownames(ef_log2_keep)],
  GeneName = pep_to_gene[rownames(ef_log2_keep)],
  coef_int = int_mat[, "coef_int"],
  p_int = int_mat[, "p_int"]
)
int_df$fdr_int <- p.adjust(int_df$p_int, method = "BH")
int_df <- int_df %>% arrange(p_int)

cat(sprintf("\n  Significant interactions (FDR<0.05): %d peptides\n",
            sum(int_df$fdr_int < 0.05, na.rm = TRUE)))
cat("  Top 10:\n")
print(head(int_df, 10))
write.csv(int_df, file.path(OUTPUT_DIR_G2, "interaction_disease_smoking.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 5 complete.\n\n")


# ==============================================================================
# SECTION 6: 与 Stage 1 Gold/Silver 候选交叉验证
#
# 如果 Stage 1 RData 中存在差异分析结果对象 (如 res_diff 或 panel),
# 把 Stage 1 鉴定的候选肽段拉过来, 看它们在本脚本的方差分解中归属哪一类.
# 这是回答"Stage 1 报告的标志物中, 多少在剥离年龄后还是真信号"的关键.
# ==============================================================================

cat("============================================================\n")
cat("Sec 6: Cross-validate against Stage 1 Gold/Silver candidates...\n")
cat("============================================================\n\n")

# 尝试加载 Stage 1 候选 (对象名可能是 grade_df, res_diff 之一)
stage1_candidates <- NULL
for (obj_name in c("grade_df", "res_diff", "diff_results", "panel_final", "panel")) {
  if (exists(obj_name)) {
    stage1_candidates <- get(obj_name)
    cat(sprintf("  Found Stage 1 candidates object: %s (%d rows)\n",
                obj_name, nrow(stage1_candidates)))
    break
  }
}

if (!is.null(stage1_candidates)) {
  # 找到 Peptide_ID 列
  pid_col <- intersect(c("Peptide_ID", "Peptide", "peptide", "PID"),
                        colnames(stage1_candidates))
  if (length(pid_col) > 0) {
    pid_col <- pid_col[1]
    # 找到分级列
    grade_col <- intersect(c("confidence", "grade", "Grade", "Confidence"),
                            colnames(stage1_candidates))
    
    # 把候选合并到 lm_df
    s1_pids <- as.character(stage1_candidates[[pid_col]])
    cross_df <- lm_df %>%
      filter(Peptide_ID %in% s1_pids) %>%
      select(Peptide_ID, GeneName, Driver,
             eta2_Disease, eta2_Age, eta2_Smoking,
             fdr_Disease, fdr_Age, fdr_Smoking)
    
    # 加 Stage 1 的分级信息
    if (length(grade_col) > 0) {
      cross_df$Stage1_Grade <- stage1_candidates[[grade_col[1]]][match(cross_df$Peptide_ID, s1_pids)]
    }
    
    cat("\n  === Cross-validation: Stage 1 candidates by current Driver class ===\n")
    print(cross_df %>% count(Driver) %>% arrange(desc(n)))
    write.csv(cross_df, file.path(OUTPUT_DIR_G2, "stage1_candidates_revisited.csv"),
              row.names = FALSE, fileEncoding = "UTF-8")
  } else {
    cat("  Could not identify Peptide_ID column; skipping.\n")
  }
} else {
  cat("  No Stage 1 candidate object found; skipping cross-validation.\n")
  cross_df <- NULL
}

cat("Sec 6 complete.\n\n")


# ==============================================================================
# SECTION 7: 可视化 (10 张图)
# ==============================================================================

cat("============================================================\n")
cat("Sec 7: Visualizations...\n")
cat("============================================================\n\n")

# ------------------------------------------------------------------
# Figure 1: PERMANOVA 方差分解条形图
# ------------------------------------------------------------------
cat("  fig01: PERMANOVA R² bar plot...\n")
p1 <- ggplot(permanova_df, aes(x = reorder(Variable, R2), y = R2, fill = Variable)) +
  geom_bar(stat = "identity", color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("R²=%.3f\np=%.3f", R2, `Pr(>F)`)),
            vjust = -0.3, size = 3.5, lineheight = 0.85) +
  scale_fill_manual(values = c(Disease = "#D6604D", Age = "#762A83",
                                 Smoking = "#FDB863", Sex = "#969696")) +
  labs(title    = "PERMANOVA: Variance in Peptide Library Explained by Each Factor",
       subtitle = sprintf("Bray-Curtis distance, 999 permutations, n=%d peptides x %d samples",
                          n_peps, ncol(ef_log2_keep)),
       x = "", y = "R² (proportion of variance explained)") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none")
save_both(p1, "fig01_permanova_R2", w = 8, h = 5)

# ------------------------------------------------------------------
# Figure 2: 5,592 肽段的 Driver 分类瀑布图
# ------------------------------------------------------------------
cat("  fig02: Driver classification waterfall...\n")
# 排序: None 在底, Mixed 次之, 然后 Disease/Age/Smoking
driver_order <- c("None", "Mixed", "Disease_only", "Age_only", "Smoking_only", "Sex_only")
driver_counts$Driver <- factor(driver_counts$Driver, levels = driver_order)
driver_counts <- driver_counts %>% arrange(Driver)
# 计算累积位置 (用于瀑布)
driver_counts$cum <- cumsum(driver_counts$n)
driver_counts$lo  <- c(0, head(driver_counts$cum, -1))
driver_counts$mid <- (driver_counts$cum + driver_counts$lo) / 2
driver_counts$pct <- driver_counts$n / sum(driver_counts$n) * 100

# 配色 (映射到现有 col_driver)
driver_pal <- c(None = "grey80", Mixed = "#5AAE61",
                Disease_only = "#D6604D", Age_only = "#762A83",
                Smoking_only = "#FDB863", Sex_only = "#969696")

p2 <- ggplot(driver_counts, aes(x = "", y = n, fill = Driver)) +
  geom_bar(stat = "identity", width = 0.6, color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%s\nn=%d (%.1f%%)", Driver, n, pct)),
            position = position_stack(vjust = 0.5), size = 3, color = "white",
            fontface = "bold") +
  scale_fill_manual(values = driver_pal) +
  coord_flip() +
  labs(title    = "Peptide Library Driver Classification",
       subtitle = sprintf("All %d pre-filtered peptides; medium effect threshold eta^2>%.2f",
                          n_peps, ETA2_MEDIUM),
       x = "", y = "Number of peptides") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none",
        panel.grid.major.y = element_blank())
save_both(p2, "fig02_driver_waterfall", w = 11, h = 4)

# ------------------------------------------------------------------
# Figure 3: 4 个变量偏 η² 的 boxplot (按 Driver 分组)
# ------------------------------------------------------------------
cat("  fig03: Eta² boxplots by Driver class...\n")
eta_long <- lm_df %>%
  select(Peptide, Driver, starts_with("eta2_")) %>%
  pivot_longer(starts_with("eta2_"), names_to = "Variable", values_to = "eta2") %>%
  mutate(Variable = gsub("eta2_", "", Variable))

p3 <- ggplot(eta_long, aes(x = Variable, y = eta2, fill = Variable)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85) +
  geom_hline(yintercept = ETA2_MEDIUM, linetype = "dashed", color = "red") +
  scale_fill_manual(values = c(Disease = "#D6604D", Age = "#762A83",
                                 Smoking = "#FDB863", Sex = "#969696")) +
  labs(title    = "Distribution of Partial eta^2 Across Peptides",
       subtitle = sprintf("Red dashed line = medium effect threshold (eta^2>%.2f)", ETA2_MEDIUM),
       x = "", y = "Partial eta^2") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none")
save_both(p3, "fig03_eta2_boxplot", w = 8, h = 5)

# ------------------------------------------------------------------
# Figure 4: Disease vs Age 偏 η² 散点 (识别"被混淆"的 Stage 1 候选)
# ------------------------------------------------------------------
cat("  fig04: Disease vs Age scatter...\n")
p4 <- ggplot(lm_df, aes(x = eta2_Age, y = eta2_Disease, color = Driver)) +
  geom_point(alpha = 0.5, size = 1.2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = ETA2_MEDIUM, linetype = "dotted", color = "grey50") +
  geom_hline(yintercept = ETA2_MEDIUM, linetype = "dotted", color = "grey50") +
  scale_color_manual(values = driver_pal) +
  labs(title    = "Disease vs Age eta^2: Identifying Confounded Signals",
       subtitle = "Points above dashed line = Disease > Age; right of vertical = strong Age",
       x = "Partial eta^2 for Age",
       y = "Partial eta^2 for Disease") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "right")
save_both(p4, "fig04_disease_vs_age_scatter", w = 9, h = 7)

# ------------------------------------------------------------------
# Figure 5: Smoking × Disease 交互火山图
# ------------------------------------------------------------------
cat("  fig05: Interaction volcano...\n")
p5 <- ggplot(int_df, aes(x = coef_int, y = -log10(p_int), color = fdr_int < 0.05)) +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c(`TRUE` = "#D6604D", `FALSE` = "grey70"),
                      name = "FDR<0.05") +
  labs(title    = "Disease × Smoking Interaction Volcano",
       subtitle = sprintf("%d peptides with significant interaction (FDR<0.05)",
                          sum(int_df$fdr_int < 0.05, na.rm = TRUE)),
       x = "Interaction coefficient", y = "-log10(p)") +
  theme_minimal(base_size = 11)
save_both(p5, "fig05_interaction_volcano", w = 9, h = 6)

# ------------------------------------------------------------------
# Figure 6: Top Age-driven 肽段的年龄趋势 (LOESS 多面板)
# ------------------------------------------------------------------
cat("  fig06: Top Age-driven peptides trend...\n")
top_age <- lm_df %>% filter(Driver == "Age_only") %>%
  arrange(desc(eta2_Age)) %>% head(9)
if (nrow(top_age) > 0) {
  top_age_long <- ef_log2_keep[top_age$Peptide, , drop = FALSE] %>%
    t() %>% as.data.frame() %>%
    mutate(SampleID = rownames(.)) %>%
    pivot_longer(-SampleID, names_to = "Peptide", values_to = "log2EF") %>%
    left_join(design_df %>% select(SampleID, Age, Disease_binary), by = "SampleID") %>%
    mutate(Disease = ifelse(Disease_binary == 1, "COPD", "HC"),
           Label = paste0(pep_to_gene[Peptide], " (", pep_to_id[Peptide], ")"))
  
  p6 <- ggplot(top_age_long, aes(x = Age, y = log2EF)) +
    geom_point(aes(color = Disease), size = 1.5, alpha = 0.7) +
    geom_smooth(method = "loess", color = "black", fill = "grey80", linewidth = 0.7) +
    facet_wrap(~ Label, scales = "free_y", ncol = 3) +
    scale_color_manual(values = c(HC = "#4393C3", COPD = "#D6604D")) +
    labs(title = "Top 9 Age-Driven Peptides: log2(EF) vs Age",
         subtitle = "Driver class = Age_only, ranked by partial eta^2 for Age",
         x = "Age (years)", y = "log2(EF)") +
    theme_minimal(base_size = 10) +
    theme(strip.text = element_text(size = 8, face = "bold"),
          legend.position = "bottom")
  save_both(p6, "fig06_top_age_driven_trend", w = 11, h = 8)
}

# ------------------------------------------------------------------
# Figure 7: Alluvial — Stage 1 候选在 Driver 类别中的分布
# ------------------------------------------------------------------
if (!is.null(cross_df) && nrow(cross_df) > 0 && "Stage1_Grade" %in% colnames(cross_df)) {
  cat("  fig07: Alluvial of Stage 1 candidates by new Driver class...\n")
  alluv_df <- cross_df %>%
    count(Stage1_Grade, Driver) %>%
    filter(!is.na(Stage1_Grade))
  
  p7 <- ggplot(alluv_df,
                aes(axis1 = Stage1_Grade, axis2 = Driver, y = n)) +
    ggalluvial::geom_alluvium(aes(fill = Driver), width = 0.3, alpha = 0.75) +
    ggalluvial::geom_stratum(width = 0.3, fill = "grey90", color = "grey30") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.3) +
    scale_x_continuous(breaks = 1:2,
                        labels = c("Stage 1 Grade", "Stage 4 Driver"),
                        expand = c(0.1, 0.1)) +
    scale_fill_manual(values = driver_pal) +
    labs(title    = "Stage 1 Candidates Reclassified by Stage 4 Driver Analysis",
         subtitle = "Where do the original Gold/Silver/Bronze peptides land after age-controlling?",
         y = "Number of peptides") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "right")
  save_both(p7, "fig07_alluvial_stage1_revisited", w = 10, h = 6)
}

# ------------------------------------------------------------------
# Figure 8: Top Disease-only 肽段 (剥离年龄后仍是真信号) 热图
# ------------------------------------------------------------------
cat("  fig08: Top Disease-only peptides heatmap...\n")
top_dis <- lm_df %>% filter(Driver == "Disease_only") %>%
  arrange(desc(eta2_Disease)) %>% head(20)
if (nrow(top_dis) > 0) {
  hm_data <- ef_log2_keep[top_dis$Peptide, ]
  rownames(hm_data) <- paste0(top_dis$GeneName, " (", top_dis$Peptide_ID, ")")
  
  ann_col <- data.frame(
    Disease = factor(ifelse(design_df$Disease_binary == 1, "COPD", "HC")),
    Age_bin = cut(design_df$Age, breaks = c(0, 40, 60, 100), labels = c("<40", "40-60", ">60")),
    Smoking = factor(ifelse(design_df$Smoking_binary == 1, "Smoker", "NS")),
    row.names = colnames(hm_data)
  )
  ann_colors <- list(
    Disease = c(HC = "#4393C3", COPD = "#D6604D"),
    Age_bin = c(`<40` = "#FEE0D2", `40-60` = "#FC9272", `>60` = "#DE2D26"),
    Smoking = c(NS = "white", Smoker = "grey50")
  )
  
  pheatmap(hm_data,
           annotation_col = ann_col, annotation_colors = ann_colors,
           cluster_rows = TRUE, cluster_cols = TRUE,
           show_colnames = FALSE,
           color = colorRampPalette(c("white", "#D6604D"))(50),
           main = "Top 20 Disease-only Peptides (eta^2 for Disease >> eta^2 for Age)",
           fontsize_row = 8,
           filename = file.path(OUTPUT_DIR_G2, "fig08_disease_only_heatmap.pdf"),
           width = 11, height = 7)
  pheatmap(hm_data,
           annotation_col = ann_col, annotation_colors = ann_colors,
           cluster_rows = TRUE, cluster_cols = TRUE,
           show_colnames = FALSE,
           color = colorRampPalette(c("white", "#D6604D"))(50),
           main = "Top 20 Disease-only Peptides (eta^2 for Disease >> eta^2 for Age)",
           fontsize_row = 8,
           filename = file.path(OUTPUT_DIR_G2, "fig08_disease_only_heatmap.png"),
           width = 11, height = 7)
}

# ------------------------------------------------------------------
# Figure 9: Top Smoking-driven 肽段 forest plot
# ------------------------------------------------------------------
cat("  fig09: Top Smoking-driven peptides forest...\n")
top_smk <- lm_df %>% filter(sig_Smoking) %>%
  arrange(desc(eta2_Smoking)) %>% head(15)
if (nrow(top_smk) > 0) {
  top_smk$Label <- paste0(top_smk$GeneName, " (", top_smk$Peptide_ID, ")")
  p9 <- ggplot(top_smk, aes(x = eta2_Smoking, y = reorder(Label, eta2_Smoking))) +
    geom_segment(aes(x = 0, xend = eta2_Smoking, yend = reorder(Label, eta2_Smoking)),
                  color = "#FDB863", linewidth = 1.2) +
    geom_point(size = 4, color = "#B7660B") +
    geom_text(aes(label = sprintf("FDR=%.3f", fdr_Smoking)),
              hjust = -0.15, size = 3, color = "black") +
    scale_x_continuous(limits = c(0, max(top_smk$eta2_Smoking) * 1.4)) +
    labs(title = "Top 15 Smoking-Driven Peptides",
         x = "Partial eta^2 for Smoking", y = "") +
    theme_minimal(base_size = 11) +
    theme(axis.text.y = element_text(family = "mono", size = 9))
  save_both(p9, "fig09_smoking_driven_forest", w = 10, h = 7)
}

# ------------------------------------------------------------------
# Figure 10: 综合气泡图 — Disease/Age/Smoking 三轴的 -log10(FDR) 叠加
# ------------------------------------------------------------------
cat("  fig10: Triangular bubble overview...\n")
# 选 Driver != None 的肽段
non_none <- lm_df %>% filter(Driver != "None")
p10 <- ggplot(non_none, aes(x = -log10(fdr_Disease), y = -log10(fdr_Age),
                              size = -log10(fdr_Smoking), color = Driver)) +
  geom_point(alpha = 0.55) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  scale_color_manual(values = driver_pal) +
  scale_size_continuous(range = c(1, 6), name = "-log10(FDR_Smk)") +
  labs(title    = "Triple-Variable Significance Map",
       subtitle = "X: -log10(FDR Disease); Y: -log10(FDR Age); Size: -log10(FDR Smoking)",
       x = "-log10(FDR for Disease)",
       y = "-log10(FDR for Age)") +
  theme_minimal(base_size = 11)
save_both(p10, "fig10_triangular_bubble", w = 10, h = 7)

cat("Sec 7 complete.\n\n")


# ==============================================================================
# SECTION 8: 保存
# ==============================================================================

cat("============================================================\n")
cat("Sec 8: Saving RData...\n")
cat("============================================================\n\n")

save(permanova_res, permanova_df, lm_df, driver_counts,
     partial_scan, int_df, cross_df,
     ef_log2_keep, keep_idx,
     file = file.path(OUTPUT_DIR_G2, "Stage4_Goal2_results.RData"))

cat("\n============================================================\n")
cat("Stage 4 Goal 2 complete!\n")
cat("Outputs in:", OUTPUT_DIR_G2, "\n")
cat("  - 10 figures (PDF + PNG)\n")
cat("  - 7+ CSV result tables\n")
cat("  - 1 RData file\n")
cat("============================================================\n")

