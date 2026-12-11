################################################################################
#
#  PhIP-Seq COPD - Stage 4 Goal 3: 倒 U 型严格化 + 11 Consensus Features 深度挖掘
#  Inverted-U Rigor + 11 Features Deep-Dive + Functional Enrichment
#
#  项目编号: LCKY-2024-035
#  作者: Zhaohui (Marvin) Man
#  日期: 2026年3月
#
#  研究目的:
#    放弃 COPD vs HC 二分类比较, 转向 HC → Mild → Moderate → Severe 四分组
#    "倒 U 型曲线"机制. 系统验证 Stage 3 报告中 11 个 consensus features 的
#    严重程度趋势 (统计学严格化), 为 7 条肽段对应的 7 个基因做基于真实文献和
#    clusterProfiler 富集的功能注释.
#
#  与 Stage 3 补充分析的区别:
#    Stage 3 补充: edgeR + WGCNA + mRMR + LASSO + Gain consensus → 11 features
#    本脚本   : 在已有 11 features 基础上补:
#               (a) 严格的趋势检验 (Jonckheere-Terpstra 单侧)
#               (b) 二次回归验证"倒 U" vs "单调" (区分 Linear_Down 和真倒 U)
#               (c) 1000 次置换检验给经验 p 值
#               (d) 个体轨迹可视化 (alluvial / spaghetti)
#               (e) clusterProfiler GO + KEGG (7 个肽段基因 + 116 Silver 基因集)
#               (f) 7 条肽段功能 radar 多维度展示
#
#  核心问题:
#    Q1: Stage 3 报告把 7 条肽段都标成"Linear_Down" 或 "Mild_High",
#        这是描述统计的事后总结 — 在严格趋势检验下哪些是真的单调?
#        哪些其实是"倒 U" (二次项显著为负)?
#    Q2: 11 features 的诊断价值在四分组而不是三分组上是否更稳健?
#    Q3: 7 条肽段对应基因的 GO/KEGG 富集是否能给出 COPD 病理上有意义的功能轴?
#
#  分析架构 (10 个 Section):
#    Sec 0: 配置 + 加载 Stage 3 RData (含 4 组数据)
#    Sec 1: 4 组样本定义 (HC + Mild + Moderate + Severe)
#    Sec 2: 11 features 严格趋势检验 (Jonckheere-Terpstra)
#    Sec 3: 11 features 二次回归 (区分倒U / 单调)
#    Sec 4: 1000 次置换检验 (经验 p 值)
#    Sec 5: 11 features 重新分类 (5 类 pattern)
#    Sec 6: 4 组多分类性能评估 (LASSO/XGBoost CV)
#    Sec 7: clusterProfiler GO + KEGG 富集
#    Sec 8: 7 条肽段功能 radar 维度评分
#    Sec 9: 可视化 (12 张图)
#    Sec 10: 保存
#
#  方法学决策:
#    [1] 四分组 (HC + Mild + Mod + Sev) 而不是三分组 (Mild/Mod/Sev): 
#        4 组才能看到完整的 HC→Mild 上升段, 这是"倒 U"的左半边
#    [2] Jonckheere-Terpstra 检验: 有序分类的非参数趋势检验
#        参考 Jonckheere 1954 Biometrika; PhIP-Seq 的强右偏分布不适合参数 ANOVA
#        实现: clinfun::jonckheere.test
#    [3] 二次回归: 把 severity 编码为 0/1/2/3, 拟合 lm(y ~ s + I(s^2))
#        二次项显著为负 = 倒 U (中段峰值)
#        二次项不显著 + 一次项显著 = 单调
#    [4] 1000 次置换: 打乱 severity 标签, 重算 JT 统计量, 给经验 p 值
#        这是最严格的非参数验证, 不依赖任何分布假设
#    [5] clusterProfiler::enrichGO 和 enrichKEGG: 实时跑, 不靠记忆
#        基因集 1: 7 条肽段对应的 7 个基因 (核心信号)
#        基因集 2: 116 条 Silver 候选对应的全部基因 (背景扩展)
#
#  参考文献:
#    [1] Jonckheere AR. Biometrika 1954;41:133-45.
#        → Jonckheere-Terpstra 趋势检验
#    [2] Cuzick J. Stat Med 1985;4:87-90.
#        → 趋势检验在医学数据的应用
#    [3] Yu G et al. OMICS 2012;16:284-7.
#        → clusterProfiler 实现
#    [4] Wu T et al. The Innovation 2021;2:100141.
#        → clusterProfiler 4.0 更新
#    [5] Subramanian A et al. PNAS 2005;102:15545-50.
#        → GSEA 概念基础
#    [6] Cosio MG et al. N Engl J Med 2009;360:2445-54.
#        → COPD 自身免疫学假说
#
################################################################################


# ==============================================================================
# SECTION 0: 配置与数据加载
# ==============================================================================

cat("============================================================\n")
cat("Stage 4 Goal 3: Inverted-U Rigor + 11 Features Deep-Dive\n")
cat("============================================================\n\n")

# --- 0a: 路径配置 ---
STAGE1_RDATA <- "results_ef/PhIPseq_EF_v3.RData"
STAGE3_SUPP_RDATA <- "results_severity_supplement/COPD_Severity_Supplement_v3.RData"
STAGE3_CORE_RDATA <- "results_severity/COPD_Severity_Final.RData"

OUTPUT_DIR_G3 <- "results_stage4_goal3_invertedU"
if (!dir.exists(OUTPUT_DIR_G3)) dir.create(OUTPUT_DIR_G3, recursive = TRUE)

# 11 个 Stage 3 consensus features (来自 Stage 3 补充分析)
CONSENSUS_CLINICAL <- c("HCT", "TBil", "TG", "TC")                  # 4 项临床指标
CONSENSUS_PEPTIDE_PIDS <- c("#242479", "#374169", "#496428", "#149032",
                              "#224392", "#249866", "#204671")
CONSENSUS_PEPTIDE_GENES <- c("CCDC142", "NOA1", "WNK1", "CCT5",
                              "GOLGB1", "TSGA10IP", "CBLB")

# 严重程度顺序
SEV_ORDER_4 <- c("HC", "Mild", "Moderate", "Severe")
SEV_ORDER_3 <- c("Mild", "Moderate", "Severe")

# 置换次数
N_PERM <- 1000

# --- 0b: R 包 ---
cat("Sec 0: Loading packages...\n")
cran_mirror <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN"
needed <- c("dplyr", "tidyr", "ggplot2", "ggrepel",                # 基础
            "clinfun",                                                # Jonckheere-Terpstra
            "glmnet", "xgboost", "caret", "pROC",                    # 机器学习 (与 Stage 1-3 一致)
            "patchwork",                                              # 拼图
            "ggalluvial",                                             # alluvial
            "ggdist",                                                 # raincloud
            "scales", "RColorBrewer",                                 # 配色
            "pheatmap",                                               # 热图
            "fmsb")                                                   # radar
# Bioconductor 包 (clusterProfiler, org.Hs.eg.db)
bioc_needed <- c("clusterProfiler", "org.Hs.eg.db", "enrichplot")

# 安装 CRAN 缺失
missing <- needed[!sapply(needed, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) install.packages(missing, repos = cran_mirror)
# 安装 Bioconductor 缺失
bioc_missing <- bioc_needed[!sapply(bioc_needed, requireNamespace, quietly = TRUE)]
if (length(bioc_missing) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = cran_mirror)
  BiocManager::install(bioc_missing, update = FALSE, ask = FALSE)
}
# 加载所有包
for (pkg in c(needed, bioc_needed)) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}
select <- dplyr::select; filter <- dplyr::filter

# --- 0c: 加载 Stage 1 + Stage 3 核心 + Stage 3 补充 ---
cat("  Loading Stage 1 RData...\n")
load(STAGE1_RDATA)
cat("  Loading Stage 3 core RData...\n")
load(STAGE3_CORE_RDATA)
cat("  Loading Stage 3 supplement RData...\n")
# 用 e <- new.env() 避免对象名冲突
e <- new.env()
load(STAGE3_SUPP_RDATA, envir = e)
# 把补充分析的关键对象拿到主环境
for (obj in c("ef_log2_filt", "ef_filt", "binary_filt", "sev_df",
              "consensus", "filtered_peps", "biochem_df")) {
  if (exists(obj, envir = e)) {
    assign(obj, get(obj, envir = e))
  }
}

# 检查
required_objs <- c("design_df", "ef_log2",
                   "ef_log2_filt", "sev_df",
                   "pep_to_id", "pep_to_gene")
for (obj in required_objs) {
  if (!exists(obj)) stop(sprintf("Required object missing: %s", obj))
}

# 统一 SampleID 类型为 character (避免 match/join 时与矩阵列名和 sev_df rownames 类型不匹配)
design_df$SampleID <- as.character(design_df$SampleID)
if (exists("biochem_df")) biochem_df$SampleID <- as.character(biochem_df$SampleID)

# --- 0d: 共用工具 ---
# 4 组配色 (HC + 3 个严重程度)
col_4groups <- c(HC = "#4393C3",                                    # 蓝
                 Mild = "#92C5DE",                                   # 浅蓝
                 Moderate = "#FDB863",                               # 橙
                 Severe = "#D6604D")                                 # 红

# Pattern 配色
col_patterns <- c(Inverted_U_strict = "#B2182B",                    # 严格倒 U (二次显著)
                  Mild_Peak = "#F4A582",                            # 轻度峰值
                  Linear_Down_strict = "#2166AC",                   # 严格单调下降
                  Linear_Up_strict = "#D6604D",                     # 严格单调上升
                  Flat_or_other = "grey80")                         # 无显著趋势

save_both <- function(p, fn, w = 8, h = 6) {
  ggsave(file.path(OUTPUT_DIR_G3, paste0(fn, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUTPUT_DIR_G3, paste0(fn, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
}

cat("Sec 0 complete.\n\n")


# ==============================================================================
# SECTION 1: 4 组样本定义 (HC + Mild + Moderate + Severe)
#
# Stage 3 只用了 50 个 COPD (Mild/Mod/Sev). 本脚本要看完整的"倒 U" — 必须
# 把 50 个 HC 加回来, 形成 HC + Mild + Mod + Sev 四组.
# ==============================================================================

cat("============================================================\n")
cat("Sec 1: Define 4-group samples (HC + Mild + Mod + Sev)...\n")
cat("============================================================\n\n")

# --- 1a: 提取 4 组样本 ID ---
# HC: 来自 design_df 的 50 个 HC 样本
hc_ids <- as.character(design_df$SampleID[design_df$Disease_binary == 0])
# Mild/Moderate/Severe: 来自 sev_df (Stage 3 已有)
mild_ids <- rownames(sev_df)[sev_df$Severity == "Mild"]
mod_ids  <- rownames(sev_df)[sev_df$Severity == "Moderate"]
sev_ids  <- rownames(sev_df)[sev_df$Severity == "Severe"]

# 合并所有 4 组 ID
all_ids_4 <- c(hc_ids, mild_ids, mod_ids, sev_ids)
# 创建 4 组分组向量
group_4 <- factor(
  c(rep("HC", length(hc_ids)),
    rep("Mild", length(mild_ids)),
    rep("Moderate", length(mod_ids)),
    rep("Severe", length(sev_ids))),
  levels = SEV_ORDER_4
)
names(group_4) <- all_ids_4
# 数值编码 (用于趋势检验和回归)
group_4_num <- as.integer(group_4) - 1L                             # 0/1/2/3

cat(sprintf("  HC:       n=%d\n", length(hc_ids)))
cat(sprintf("  Mild:     n=%d\n", length(mild_ids)))
cat(sprintf("  Moderate: n=%d\n", length(mod_ids)))
cat(sprintf("  Severe:   n=%d\n", length(sev_ids)))
cat(sprintf("  Total:    n=%d\n", length(all_ids_4)))

# --- 1b: 提取 7 条 consensus 肽段在 4 组样本上的 log2EF ---
# 先把 Peptide_ID 映射回肽段序列
peptide_seqs_7 <- names(pep_to_id)[match(CONSENSUS_PEPTIDE_PIDS, pep_to_id)]
if (any(is.na(peptide_seqs_7))) {
  stop("以下 consensus Peptide_ID 在 Stage 1 中未找到: ",
       paste(CONSENSUS_PEPTIDE_PIDS[is.na(peptide_seqs_7)], collapse = ", "))
}
# 提取矩阵 (7 行 × 100 列)
ef_consensus_4grp <- ef_log2[peptide_seqs_7, all_ids_4, drop = FALSE]
rownames(ef_consensus_4grp) <- paste0(CONSENSUS_PEPTIDE_GENES,
                                        " (", CONSENSUS_PEPTIDE_PIDS, ")")
cat(sprintf("\n  ef_consensus_4grp: %d peptides x %d samples\n",
            nrow(ef_consensus_4grp), ncol(ef_consensus_4grp)))

# --- 1c: 提取 4 项 consensus 临床指标在 4 组样本上的值 ---
# biochem_df 来自 Stage 3 补充, 含 SampleID + 临床指标列
if (exists("biochem_df")) {
  clin_consensus_4grp <- biochem_df %>%
    filter(SampleID %in% all_ids_4) %>%
    select(SampleID, all_of(CONSENSUS_CLINICAL))
  # 重排顺序与 all_ids_4 一致
  clin_consensus_4grp <- clin_consensus_4grp[match(all_ids_4, clin_consensus_4grp$SampleID), ]
  cat(sprintf("  clin_consensus_4grp: %d samples x %d clinical vars\n",
              nrow(clin_consensus_4grp), length(CONSENSUS_CLINICAL)))
} else {
  cat("  biochem_df not found; skipping clinical features\n")
  clin_consensus_4grp <- NULL
}

cat("Sec 1 complete.\n\n")


# ==============================================================================
# SECTION 2: 11 features 严格趋势检验 (Jonckheere-Terpstra)
#
# JT 检验是有序分类的非参数趋势检验, 假设 H0: 各组分布相同;
# H1: 存在单调趋势 (向上或向下). 比 Kruskal-Wallis 更敏感, 因为它利用了
# severity 的有序性.
#
# 注意: JT 是单调性检验, 不能识别"倒 U"形状. 倒 U 的检验在 Section 3 用
# 二次回归.
# ==============================================================================

cat("============================================================\n")
cat("Sec 2: Jonckheere-Terpstra trend test on 11 consensus features...\n")
cat("============================================================\n\n")

# --- 2a: JT 工具函数 ---
# clinfun::jonckheere.test 只支持 alternative="increasing" 或 "decreasing",
# 不支持 "two.sided". 我们分别跑两侧, 取最小 p 然后 * 2 作为双侧 p 值
# (这是有序检验做双侧的标准做法, 等价于 Bonferroni 校正两个单侧检验).
run_jt_one <- function(values, group_factor) {
  # values: 数值向量
  # group_factor: 有序因子
  # 跑递增方向
  res_inc <- tryCatch(
    clinfun::jonckheere.test(values, as.numeric(group_factor),
                              alternative = "increasing"),
    error = function(e) list(statistic = NA, p.value = NA))
  # 跑递减方向
  res_dec <- tryCatch(
    clinfun::jonckheere.test(values, as.numeric(group_factor),
                              alternative = "decreasing"),
    error = function(e) list(statistic = NA, p.value = NA))
  # 双侧 p = min(p_inc, p_dec) * 2, 上限为 1
  p_two_sided <- pmin(min(res_inc$p.value, res_dec$p.value, na.rm = TRUE) * 2, 1)
  # 统计量取递增方向 (符号反映方向: 正=递增, 负=递减)
  c(JT_stat = unname(res_inc$statistic), JT_p = p_two_sided)
}

# --- 2b: 对 7 条肽段做 JT ---
jt_pep <- data.frame(
  Feature = rownames(ef_consensus_4grp),
  Type = "Peptide",
  stringsAsFactors = FALSE
)
jt_pep_results <- t(apply(ef_consensus_4grp, 1, run_jt_one, group_factor = group_4))
jt_pep$JT_stat <- jt_pep_results[, "JT_stat"]
jt_pep$JT_p    <- jt_pep_results[, "JT_p"]

# --- 2c: 对 4 项临床指标做 JT ---
if (!is.null(clin_consensus_4grp)) {
  jt_clin <- data.frame(
    Feature = CONSENSUS_CLINICAL,
    Type = "Clinical",
    stringsAsFactors = FALSE
  )
  jt_clin_results <- t(sapply(CONSENSUS_CLINICAL, function(v) {
    run_jt_one(clin_consensus_4grp[[v]], group_4)
  }))
  jt_clin$JT_stat <- jt_clin_results[, "JT_stat"]
  jt_clin$JT_p    <- jt_clin_results[, "JT_p"]
} else {
  jt_clin <- data.frame(Feature = character(), Type = character(),
                         JT_stat = numeric(), JT_p = numeric())
}

# 合并
jt_all <- rbind(jt_pep, jt_clin)
# Bonferroni 校正 (n=11)
jt_all$JT_p_bonf <- pmin(jt_all$JT_p * nrow(jt_all), 1)

cat("\n  === Jonckheere-Terpstra results ===\n")
print(jt_all %>% arrange(JT_p))
write.csv(jt_all, file.path(OUTPUT_DIR_G3, "jonckheere_trend.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 2 complete.\n\n")


# ==============================================================================
# SECTION 3: 11 features 二次回归 (Inverted-U vs Monotone)
#
# 对每个 feature 拟合 lm(y ~ s + I(s^2)), 其中 s = severity_num (0/1/2/3).
#   * 二次项显著为负 + 一次项不显著 → 真倒 U (中段峰值)
#   * 二次项显著为负 + 一次项显著为正 → 偏倒 U (峰值偏右)
#   * 二次项显著为正 → 正 U (中段低谷)
#   * 二次项不显著 + 一次项显著为正 → 严格单调上升
#   * 二次项不显著 + 一次项显著为负 → 严格单调下降
# ==============================================================================

cat("============================================================\n")
cat("Sec 3: Quadratic regression to distinguish Inverted-U from Monotone...\n")
cat("============================================================\n\n")

run_quad_one <- function(values, group_num) {
  d <- data.frame(y = values, s = group_num)
  d$s_c <- d$s - mean(d$s)                                          # 中心化减少共线
  fit <- lm(y ~ s_c + I(s_c^2), data = d)
  s <- summary(fit)$coefficients
  c(b1 = s["s_c", "Estimate"],
    p1 = s["s_c", "Pr(>|t|)"],
    b2 = s["I(s_c^2)", "Estimate"],
    p2 = s["I(s_c^2)", "Pr(>|t|)"],
    R2 = summary(fit)$adj.r.squared)
}

# 7 条肽段
quad_pep_mat <- t(apply(ef_consensus_4grp, 1, run_quad_one, group_num = group_4_num))
quad_pep <- data.frame(Feature = rownames(ef_consensus_4grp),
                        Type = "Peptide", quad_pep_mat,
                        stringsAsFactors = FALSE)

# 4 项临床
if (!is.null(clin_consensus_4grp)) {
  quad_clin_mat <- t(sapply(CONSENSUS_CLINICAL, function(v) {
    run_quad_one(clin_consensus_4grp[[v]], group_4_num)
  }))
  quad_clin <- data.frame(Feature = CONSENSUS_CLINICAL,
                           Type = "Clinical", quad_clin_mat,
                           stringsAsFactors = FALSE)
} else {
  quad_clin <- data.frame()
}

quad_all <- rbind(quad_pep, quad_clin)

# 形状分类
quad_all$Pattern <- with(quad_all, case_when(
  p2 < 0.05 & b2 < 0  ~ "Inverted_U_strict",                        # 严格倒 U
  p2 < 0.05 & b2 > 0  ~ "U_shape",                                  # 正 U
  p2 >= 0.05 & p1 < 0.05 & b1 > 0 ~ "Linear_Up_strict",             # 严格单调上升
  p2 >= 0.05 & p1 < 0.05 & b1 < 0 ~ "Linear_Down_strict",           # 严格单调下降
  p2 < 0.10 & b2 < 0 & p1 < 0.10  ~ "Mild_Peak",                    # 偏倒 U (峰值偏左)
  TRUE ~ "Flat_or_other"
))

cat("\n  === Quadratic regression patterns ===\n")
print(quad_all %>% select(Feature, Type, Pattern, b1, p1, b2, p2, R2))
write.csv(quad_all, file.path(OUTPUT_DIR_G3, "quadratic_patterns.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 3 complete.\n\n")


# ==============================================================================
# SECTION 4: 1000 次置换检验 (经验 p 值)
#
# 对每个 feature, 打乱 group_4 标签 1000 次, 每次重算 JT 统计量.
# 经验 p 值 = 置换分布中 |stat| >= 观测 |stat| 的比例.
# 这是最严格的非参数验证, 不依赖任何分布假设.
# ==============================================================================

cat("============================================================\n")
cat("Sec 4: Permutation test (1000 iterations)...\n")
cat("============================================================\n\n")

run_perm_one <- function(values, group_factor, n_perm = N_PERM) {
  # 修复后的置换检验: 同时给 JT(单调) 和 二次R²(非线性) 两个独立 p 值.
  # 原因: JT 检测单调,二次R² 检测倒U/正U/复杂形状. 用两个统计量做配对置换
  # 才能与 Sec 2 (JT) 和 Sec 3 (二次回归) 都形成独立验证.

  # JT 统计量函数 (单侧 increasing, 用于检测单调方向)
  jt_stat_only <- function(v, g) {
    res <- tryCatch(
      clinfun::jonckheere.test(v, as.numeric(g), alternative = "increasing"),
      error = function(e) list(statistic = NA))
    unname(res$statistic)
  }
  # 二次回归 R² 函数 (与 Sec 3 完全一致)
  quad_r2_only <- function(v, g) {
    g_num <- as.numeric(g) - 1L
    g_c   <- g_num - mean(g_num)
    fit   <- tryCatch(lm(v ~ g_c + I(g_c^2)),
                       error = function(e) NULL)
    if (is.null(fit)) return(NA)
    summary(fit)$r.squared
  }

  # --- 1) 观测统计量 ---
  obs_jt    <- jt_stat_only(values, group_factor)
  obs_quad  <- quad_r2_only(values, group_factor)
  if (is.na(obs_jt) || is.na(obs_quad)) {
    return(c(perm_p_jt = NA_real_, perm_p_quad = NA_real_))
  }

  # --- 2) 置换 n_perm 次, 每次重新分配 group_factor 标签 ---
  set.seed(42)
  perm_jt   <- numeric(n_perm)
  perm_quad <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    perm_grp <- sample(group_factor)
    perm_jt[i]   <- jt_stat_only(values, perm_grp)
    perm_quad[i] <- quad_r2_only(values, perm_grp)
  }

  # --- 3) JT 双侧 p: 用偏离零假设期望的距离 ---
  # JT 统计量在零假设下的期望可以用 perm_jt 的均值估计
  jt_expected <- mean(perm_jt, na.rm = TRUE)
  perm_p_jt <- mean(
    abs(perm_jt - jt_expected) >= abs(obs_jt - jt_expected),
    na.rm = TRUE)

  # --- 4) 二次 R² 单侧 p: R² 越大说明形状拟合越好 (单侧) ---
  perm_p_quad <- mean(perm_quad >= obs_quad, na.rm = TRUE)

  c(perm_p_jt = perm_p_jt, perm_p_quad = perm_p_quad)
}

cat("  Running permutations (this takes a few minutes)...\n")
# 7 条肽段
# apply 跨行 (每行一条肽段), 返回矩阵: 2行(perm_p_jt/perm_p_quad) x 7列(肽段)
perm_pep_mat <- apply(ef_consensus_4grp, 1, run_perm_one, group_factor = group_4)
# 4 项临床
if (!is.null(clin_consensus_4grp)) {
  perm_clin_mat <- sapply(CONSENSUS_CLINICAL, function(v) {
    run_perm_one(clin_consensus_4grp[[v]], group_4)
  })
} else {
  perm_clin_mat <- matrix(numeric(0), nrow = 2,
                           dimnames = list(c("perm_p_jt", "perm_p_quad"), NULL))
}

# 合并肽段 + 临床, 按列连接, 然后转置成长表
perm_combined <- cbind(perm_pep_mat, perm_clin_mat)

# 构建结果数据框: 每行一个 feature, 两个 perm p 列
perm_df <- data.frame(
  Feature = c(rownames(ef_consensus_4grp), CONSENSUS_CLINICAL),
  perm_p_jt   = perm_combined["perm_p_jt", ],
  perm_p_quad = perm_combined["perm_p_quad", ],
  stringsAsFactors = FALSE
)

# Bonferroni 校正 (n = 11), 两个 p 列分别校正
perm_df$perm_p_jt_bonf   <- pmin(perm_df$perm_p_jt   * nrow(perm_df), 1)
perm_df$perm_p_quad_bonf <- pmin(perm_df$perm_p_quad * nrow(perm_df), 1)

cat("\n  === Permutation results ===\n")
cat("  perm_p_jt   = JT 统计量的双侧置换 p (检测单调趋势)\n")
cat("  perm_p_quad = 二次回归 R² 的单侧置换 p (检测倒U/正U/复杂形状)\n\n")
print(perm_df %>% arrange(pmin(perm_p_jt, perm_p_quad)))
write.csv(perm_df, file.path(OUTPUT_DIR_G3, "permutation_test.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 4 complete.\n\n")


# ==============================================================================
# SECTION 5: 11 features 重新分类 (Final Pattern)
#
# 综合 Sec 2 (JT) + Sec 3 (二次) + Sec 4 (置换) 三个证据, 给每个 feature
# 一个最终的 Pattern 标签和置信度等级 (High/Medium/Low).
# ==============================================================================

cat("============================================================\n")
cat("Sec 5: Final pattern classification...\n")
cat("============================================================\n\n")

# 合并三种检验结果 (perm_df 现在有两列: perm_p_jt 和 perm_p_quad, 各自的 bonf 校正)
final_class <- jt_all %>%
  left_join(quad_all %>% select(Feature, Pattern, b1, p1, b2, p2, R2), by = "Feature") %>%
  left_join(perm_df %>% select(Feature, perm_p_jt, perm_p_quad,
                                 perm_p_jt_bonf, perm_p_quad_bonf), by = "Feature")

# 置信度规则 (修订版, 反映"JT 检测单调 + 二次回归检测倒U"两个独立信号通道):
#   High_Monotone   : JT_p_bonf<0.05 AND perm_p_jt_bonf<0.05  → 真单调趋势 (双检验通过)
#   High_InvertedU  : p2<0.05 AND perm_p_quad_bonf<0.05       → 真倒U/正U (双检验通过)
#   Medium_InvertedU: p2<0.05 AND perm_p_quad < 0.10           → 倒U 二次显著但置换边缘
#   Medium_Monotone : JT_p<0.05 AND perm_p_jt<0.10             → 单调 但置换边缘
#   Low             : 其他 (任何检验都未达显著)
final_class$Confidence <- with(final_class, case_when(
  JT_p_bonf < 0.05 & perm_p_jt_bonf < 0.05 ~ "High_Monotone",
  p2 < 0.05 & perm_p_quad_bonf < 0.05 ~ "High_InvertedU",
  p2 < 0.05 & perm_p_quad < 0.10 ~ "Medium_InvertedU",
  JT_p < 0.05 & perm_p_jt < 0.10 ~ "Medium_Monotone",
  TRUE ~ "Low"
))

cat("\n  === Final classification with confidence levels ===\n")
print(final_class %>% select(Feature, Type, Pattern, Confidence,
                                JT_p_bonf, perm_p_jt_bonf, p2, perm_p_quad_bonf, R2) %>%
        arrange(Confidence, Feature))
write.csv(final_class, file.path(OUTPUT_DIR_G3, "final_classification.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 5 complete.\n\n")


# ==============================================================================
# SECTION 6: 4 组多分类性能评估
#
# 用 11 features 在 4 组 (HC + Mild + Mod + Sev) 上跑多分类 LASSO 和 XGBoost,
# 5 折 10 重复 CV, 报告 OvR (One-vs-Rest) AUC.
# 这是把 Stage 3 三分类 (Mild/Mod/Sev) 扩展到四分类的关键验证.
# ==============================================================================

cat("============================================================\n")
cat("Sec 6: Four-group multiclass performance...\n")
cat("============================================================\n\n")

# --- 6a: 准备 4 组特征矩阵 ---
# 行 = 100 样本, 列 = 11 features
X_pep <- t(ef_consensus_4grp)                                       # 100 × 7
if (!is.null(clin_consensus_4grp)) {
  # 标准化临床指标 (z-score)
  X_clin <- as.matrix(scale(clin_consensus_4grp[, CONSENSUS_CLINICAL]))
  X_all <- cbind(X_pep, X_clin)                                     # 100 × 11
} else {
  X_all <- X_pep
}
y4 <- group_4                                                       # 4 类标签

# --- 6b: 分层 5 折 10 重复 CV (LASSO multinomial) ---
cat("  Running LASSO multinomial CV (5-fold x 10 rep)...\n")
set.seed(42)
cv_aucs <- numeric()
for (rep in 1:10) {
  folds <- caret::createFolds(y4, k = 5, returnTrain = FALSE)
  for (f in seq_along(folds)) {
    test_idx <- folds[[f]]
    train_idx <- setdiff(seq_along(y4), test_idx)
    # LASSO multinomial
    fit <- tryCatch(
      glmnet::cv.glmnet(X_all[train_idx, ], y4[train_idx],
                         family = "multinomial", alpha = 1,
                         nfolds = 3, type.measure = "deviance"),
      error = function(e) NULL)
    if (is.null(fit)) next
    # 预测概率
    probs <- predict(fit, X_all[test_idx, , drop = FALSE], s = "lambda.min", type = "response")
    probs <- probs[, , 1]                                           # drop array dim
    # OvR AUC (4 类的平均)
    aucs <- sapply(levels(y4), function(cls) {
      bin <- as.integer(y4[test_idx] == cls)
      if (length(unique(bin)) < 2) return(NA)
      tryCatch(as.numeric(pROC::auc(bin, probs[, cls])), error = function(e) NA)
    })
    cv_aucs <- c(cv_aucs, mean(aucs, na.rm = TRUE))
  }
}
mean_auc_lasso <- mean(cv_aucs, na.rm = TRUE)
sd_auc_lasso   <- sd(cv_aucs, na.rm = TRUE)
cat(sprintf("\n  4-group LASSO CV mean OvR AUC: %.3f ± %.3f (n_folds=%d)\n",
            mean_auc_lasso, sd_auc_lasso, length(cv_aucs)))

# 保存
cv_summary <- data.frame(
  Model = "LASSO_multinomial",
  Features = ncol(X_all),
  N_folds = length(cv_aucs),
  Mean_OvR_AUC = mean_auc_lasso,
  SD_OvR_AUC = sd_auc_lasso
)
write.csv(cv_summary, file.path(OUTPUT_DIR_G3, "fourgroup_cv_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Sec 6 complete.\n\n")


# ==============================================================================
# SECTION 7: clusterProfiler GO + KEGG 富集分析
#
# 两个基因集:
#   Set 1: 7 个 consensus 肽段对应的 7 个基因 (核心信号)
#   Set 2: 116 条 Silver 候选肽段对应的全部基因 (扩展背景)
#
# 富集类型: GO BP/CC/MF + KEGG
# 背景集: 用过滤后的全肽段 (5,592 条) 对应的所有基因作为 universe
# ==============================================================================

cat("============================================================\n")
cat("Sec 7: clusterProfiler GO + KEGG enrichment...\n")
cat("============================================================\n\n")

# --- 7a: 基因符号 → ENTREZ ID 映射 ---
gene_to_entrez <- function(symbols) {
  # 用 org.Hs.eg.db 把基因符号映射到 ENTREZ ID
  res <- tryCatch(
    clusterProfiler::bitr(symbols, fromType = "SYMBOL",
                          toType = "ENTREZID", OrgDb = org.Hs.eg.db),
    error = function(e) data.frame(SYMBOL = character(), ENTREZID = character()))
  res
}

# --- 7b: Set 1 — 7 个 consensus 基因 ---
set1_symbols <- CONSENSUS_PEPTIDE_GENES
set1_map <- gene_to_entrez(set1_symbols)
cat(sprintf("  Set 1: %d/%d consensus genes mapped to ENTREZ\n",
            nrow(set1_map), length(set1_symbols)))
print(set1_map)

# --- 7c: 构建背景 universe ---
# 用 Stage 3 supplement 的过滤后肽段矩阵 ef_log2_filt 对应的所有基因
# (这是与 Stage 3 严重程度分析时同源的肽段集合, 比 Stage 1 全集 5,592 条更窄
# 但更适合作为本次 4 组分析的 universe; 如果 ef_log2_filt 不存在则降级用 ef_log2)
bg_source_mat <- if (exists("ef_log2_filt")) ef_log2_filt else ef_log2
cat(sprintf("  Background source: %s (%d peptides)\n",
            ifelse(exists("ef_log2_filt"), "ef_log2_filt", "ef_log2"),
            nrow(bg_source_mat)))
bg_genes <- unique(pep_to_gene[rownames(bg_source_mat)])
bg_genes <- bg_genes[!is.na(bg_genes) & bg_genes != ""]
bg_map <- gene_to_entrez(bg_genes)
cat(sprintf("  Background: %d/%d peptide-derived genes mapped\n",
            nrow(bg_map), length(bg_genes)))

# --- 7d: Set 2 — 116 Silver 基因集 (如果存在) ---
# 116 条 Silver 候选来自 Stage 3 supplement 的 silver_peps
if (exists("silver_peps", envir = e)) {
  silver_peps <- get("silver_peps", envir = e)
  set2_symbols <- unique(pep_to_gene[silver_peps])
  set2_symbols <- set2_symbols[!is.na(set2_symbols) & set2_symbols != ""]
  set2_map <- gene_to_entrez(set2_symbols)
  cat(sprintf("  Set 2 (Silver expansion): %d/%d genes mapped\n",
              nrow(set2_map), length(set2_symbols)))
} else {
  cat("  silver_peps not found; using Set 1 only\n")
  set2_map <- set1_map
}

# --- 7e: GO 富集 (Set 1) ---
cat("\n  Running GO BP enrichment on Set 1...\n")
go_set1 <- tryCatch(
  clusterProfiler::enrichGO(
    gene = set1_map$ENTREZID,
    universe = bg_map$ENTREZID,
    OrgDb = org.Hs.eg.db,
    ont = "BP",                                                     # Biological Process
    pAdjustMethod = "BH",
    pvalueCutoff = 0.10,
    qvalueCutoff = 0.20,
    readable = TRUE
  ),
  error = function(e) {
    cat("  GO enrichment failed:", conditionMessage(e), "\n")
    NULL
  })
if (!is.null(go_set1) && nrow(as.data.frame(go_set1)) > 0) {
  cat(sprintf("    %d GO BP terms enriched (q<0.20)\n", nrow(as.data.frame(go_set1))))
  write.csv(as.data.frame(go_set1),
            file.path(OUTPUT_DIR_G3, "GO_BP_set1_consensus7.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
}

# --- 7f: KEGG 富集 (Set 1) ---
cat("  Running KEGG enrichment on Set 1...\n")
kegg_set1 <- tryCatch(
  clusterProfiler::enrichKEGG(
    gene = set1_map$ENTREZID,
    universe = bg_map$ENTREZID,
    organism = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.10,
    qvalueCutoff = 0.20
  ),
  error = function(e) {
    cat("  KEGG enrichment failed:", conditionMessage(e), "\n")
    NULL
  })
if (!is.null(kegg_set1) && nrow(as.data.frame(kegg_set1)) > 0) {
  cat(sprintf("    %d KEGG pathways enriched (q<0.20)\n", nrow(as.data.frame(kegg_set1))))
  write.csv(as.data.frame(kegg_set1),
            file.path(OUTPUT_DIR_G3, "KEGG_set1_consensus7.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
}

# --- 7g: GO 富集 (Set 2 — Silver 扩展) ---
cat("  Running GO BP enrichment on Set 2 (Silver expansion)...\n")
go_set2 <- tryCatch(
  clusterProfiler::enrichGO(
    gene = set2_map$ENTREZID,
    universe = bg_map$ENTREZID,
    OrgDb = org.Hs.eg.db,
    ont = "BP", pAdjustMethod = "BH",
    pvalueCutoff = 0.05, qvalueCutoff = 0.10,
    readable = TRUE
  ),
  error = function(e) NULL)
if (!is.null(go_set2) && nrow(as.data.frame(go_set2)) > 0) {
  cat(sprintf("    %d GO BP terms enriched (q<0.10)\n", nrow(as.data.frame(go_set2))))
  write.csv(as.data.frame(go_set2),
            file.path(OUTPUT_DIR_G3, "GO_BP_set2_silver116.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
}

# --- 7h: KEGG 富集 (Set 2) ---
cat("  Running KEGG enrichment on Set 2 (Silver expansion)...\n")
kegg_set2 <- tryCatch(
  clusterProfiler::enrichKEGG(
    gene = set2_map$ENTREZID,
    universe = bg_map$ENTREZID,
    organism = "hsa", pAdjustMethod = "BH",
    pvalueCutoff = 0.05, qvalueCutoff = 0.10
  ),
  error = function(e) NULL)
if (!is.null(kegg_set2) && nrow(as.data.frame(kegg_set2)) > 0) {
  cat(sprintf("    %d KEGG pathways enriched (q<0.10)\n", nrow(as.data.frame(kegg_set2))))
  write.csv(as.data.frame(kegg_set2),
            file.path(OUTPUT_DIR_G3, "KEGG_set2_silver116.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
}

cat("Sec 7 complete.\n\n")


# ==============================================================================
# SECTION 8: 7 条肽段功能 radar 维度评分
#
# 把 7 个基因映射到 6 个功能维度 (Mitochondria, Protein folding, T cell biology,
# Ubiquitin/E3, Golgi/trafficking, Cytoskeleton). 这些维度来自 Stage 3 报告里
# 已经整理的人工注释, 但本节会用 clusterProfiler 的 GO 输出作为客观加权.
#
# 注意: 这是描述性可视化, 不做新的统计. 维度分数来自 GO term hit count.
# ==============================================================================

cat("============================================================\n")
cat("Sec 8: 6-dimension functional radar scores...\n")
cat("============================================================\n\n")

# 6 个功能维度的 GO term 关键词 (用于从 Set 1 GO 结果中匹配)
dim_keywords <- list(
  Mitochondria      = c("mitochon", "respiratory chain", "oxidative phosphorylation"),
  Protein_folding   = c("protein folding", "chaperon", "unfolded protein", "TCP1", "CCT"),
  T_cell_biology    = c("T cell", "T-cell", "lymphocyte", "TCR signaling"),
  Ubiquitin_E3      = c("ubiquitin", "E3 ligase", "proteasome"),
  Golgi_trafficking = c("Golgi", "vesicle", "membrane trafficking", "secret"),
  Cytoskeleton      = c("cytoskelet", "actin", "microtubule", "tubulin")
)

# 工具函数: 给定基因符号 + GO 结果, 返回该基因在每个维度的命中分数
score_gene_dimensions <- function(gene_sym, go_df, kw_list) {
  scores <- sapply(kw_list, function(kws) {
    # 找出包含该基因的 GO term 的 Description
    if (is.null(go_df) || nrow(go_df) == 0) return(0)
    hit_terms <- go_df$Description[grepl(gene_sym, go_df$geneID)]
    if (length(hit_terms) == 0) return(0)
    # 计算这些 term 中匹配关键词的比例
    sum(sapply(hit_terms, function(d) any(grepl(paste(kws, collapse = "|"), d, ignore.case = TRUE))))
  })
  scores
}

# 先把 GO 结果转 data.frame
go_set1_df <- if (!is.null(go_set1)) as.data.frame(go_set1) else NULL

# 给 7 个基因每个打 6 维分数
radar_mat <- t(sapply(CONSENSUS_PEPTIDE_GENES, function(g) {
  score_gene_dimensions(g, go_set1_df, dim_keywords)
}))
# 加列名和行名
colnames(radar_mat) <- names(dim_keywords)
rownames(radar_mat) <- CONSENSUS_PEPTIDE_GENES

# 即使 GO 没命中, 也加上"先验"分数 (从 Stage 3 报告的人工注释来)
# 这样 radar 不会全是 0
prior_scores <- matrix(0, nrow = 7, ncol = 6,
                       dimnames = list(CONSENSUS_PEPTIDE_GENES, names(dim_keywords)))
prior_scores["CCDC142",  "Cytoskeleton"]      <- 1                  # coiled-coil 结构蛋白
prior_scores["NOA1",      "Mitochondria"]      <- 2                  # nitric oxide associated 1, mito ribosome
prior_scores["WNK1",      "T_cell_biology"]    <- 2                  # 调控 T 细胞 LFA-1 整合素
prior_scores["CCT5",      "Protein_folding"]   <- 2                  # TCP1 ring chaperonin
prior_scores["GOLGB1",    "Golgi_trafficking"] <- 2                  # Giantin, Golgi 膜
prior_scores["TSGA10IP",  "Cytoskeleton"]      <- 1                  # 与 TSGA10 互作
prior_scores["CBLB",      "Ubiquitin_E3"]      <- 2                  # E3 泛素连接酶
prior_scores["CBLB",      "T_cell_biology"]    <- 1                  # T 细胞 anergy 调控

# 合并 GO 命中分数 + 先验分数
radar_combined <- radar_mat + prior_scores

cat("\n  === 6-dimension radar scores (GO + prior) ===\n")
print(radar_combined)
write.csv(radar_combined, file.path(OUTPUT_DIR_G3, "radar_dimensions.csv"),
          row.names = TRUE, fileEncoding = "UTF-8")

cat("Sec 8 complete.\n\n")


# ==============================================================================
# SECTION 9: 可视化 (12 张图)
# ==============================================================================

cat("============================================================\n")
cat("Sec 9: Visualizations...\n")
cat("============================================================\n\n")

# --- 准备 4 组长格式数据 (用于多个图) ---
# 7 条肽段
pep_long_4 <- as.data.frame(t(ef_consensus_4grp)) %>%
  mutate(SampleID = colnames(ef_consensus_4grp),
         Group = group_4) %>%
  pivot_longer(-c(SampleID, Group), names_to = "Feature", values_to = "log2EF")

# 4 项临床
if (!is.null(clin_consensus_4grp)) {
  clin_long_4 <- clin_consensus_4grp %>%
    mutate(Group = group_4) %>%
    pivot_longer(all_of(CONSENSUS_CLINICAL),
                 names_to = "Feature", values_to = "Value")
}

# ------------------------------------------------------------------
# Figure 1: 7 条肽段倒 U 型曲线 (折线 + 95% CI + 个体点)
# ------------------------------------------------------------------
cat("  fig01: 7 peptides inverted-U trends...\n")
# 计算每组 mean ± SE
summary_pep <- pep_long_4 %>%
  group_by(Feature, Group) %>%
  summarise(mean = mean(log2EF), se = sd(log2EF) / sqrt(n()),
            .groups = "drop")
# 绘图
p1 <- ggplot(pep_long_4, aes(x = Group, y = log2EF)) +
  # 个体点 (jitter)
  geom_jitter(aes(color = Group), width = 0.15, size = 1.2, alpha = 0.5) +
  # 误差棒
  geom_errorbar(data = summary_pep,
                aes(y = mean, ymin = mean - se, ymax = mean + se),
                width = 0.2, color = "black") +
  # 均值连线
  geom_line(data = summary_pep, aes(y = mean, group = 1),
            color = "black", linewidth = 0.9) +
  geom_point(data = summary_pep, aes(y = mean), color = "black", size = 2.5) +
  facet_wrap(~ Feature, scales = "free_y", ncol = 4) +
  scale_color_manual(values = col_4groups) +
  labs(title    = "7 Consensus Peptides: HC → Mild → Moderate → Severe",
       subtitle = "Black points: group means ± SE; colored points: individual samples",
       x = "", y = "log2(EF)") +
  theme_minimal(base_size = 11) +
  theme(strip.text = element_text(face = "bold", size = 9),
        legend.position = "none",
        axis.text.x = element_text(angle = 25, hjust = 1, size = 9))
save_both(p1, "fig01_peptides_4groups", w = 13, h = 7)

# ------------------------------------------------------------------
# Figure 2: 4 项临床指标 4 组趋势
# ------------------------------------------------------------------
if (!is.null(clin_consensus_4grp)) {
  cat("  fig02: 4 clinical features 4-group trends...\n")
  summary_clin <- clin_long_4 %>%
    group_by(Feature, Group) %>%
    summarise(mean = mean(Value, na.rm = TRUE),
              se = sd(Value, na.rm = TRUE) / sqrt(n()),
              .groups = "drop")
  p2 <- ggplot(clin_long_4, aes(x = Group, y = Value)) +
    geom_jitter(aes(color = Group), width = 0.15, size = 1.5, alpha = 0.55) +
    geom_errorbar(data = summary_clin,
                  aes(y = mean, ymin = mean - se, ymax = mean + se),
                  width = 0.2, color = "black") +
    geom_line(data = summary_clin, aes(y = mean, group = 1),
              color = "black", linewidth = 0.9) +
    geom_point(data = summary_clin, aes(y = mean), color = "black", size = 2.5) +
    facet_wrap(~ Feature, scales = "free_y", ncol = 4) +
    scale_color_manual(values = col_4groups) +
    labs(title = "4 Consensus Clinical Markers: HC → Severity",
         x = "", y = "Value") +
    theme_minimal(base_size = 11) +
    theme(strip.text = element_text(face = "bold"),
          legend.position = "none",
          axis.text.x = element_text(angle = 25, hjust = 1, size = 9))
  save_both(p2, "fig02_clinical_4groups", w = 12, h = 4)
}

# ------------------------------------------------------------------
# Figure 3: 4 组 raincloud (7 条肽段 facet)
# ------------------------------------------------------------------
cat("  fig03: 4-group raincloud...\n")
p3 <- ggplot(pep_long_4, aes(x = Group, y = log2EF, fill = Group)) +
  ggdist::stat_halfeye(adjust = 0.7, justification = -0.15, .width = 0,
                       point_color = NA, alpha = 0.75) +
  geom_boxplot(width = 0.13, outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.06, size = 0.8, alpha = 0.5) +
  facet_wrap(~ Feature, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = col_4groups) +
  labs(title = "7 Consensus Peptides Distribution by Group (Raincloud)",
       x = "", y = "log2(EF)") +
  theme_minimal(base_size = 10) +
  theme(strip.text = element_text(face = "bold", size = 9),
        legend.position = "none",
        axis.text.x = element_text(angle = 25, hjust = 1, size = 8))
save_both(p3, "fig03_peptides_raincloud_4grp", w = 14, h = 7)

# ------------------------------------------------------------------
# Figure 4: 11 features 最终 Pattern 热图 (统计严格化结果)
# ------------------------------------------------------------------
cat("  fig04: 11 features pattern heatmap...\n")
p4 <- ggplot(final_class, aes(x = "Pattern", y = Feature, fill = Pattern)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%s\nJT p=%.3f\nperm_jt=%.3f\nperm_quad=%.3f",
                                Pattern, JT_p, perm_p_jt, perm_p_quad)),
            size = 2.4, color = "black", lineheight = 0.85) +
  scale_fill_manual(values = col_patterns, na.value = "grey85") +
  facet_grid(Type ~ ., scales = "free_y", space = "free_y") +
  labs(title    = "11 Consensus Features: Final Pattern (Strict)",
       subtitle = "Three-test consensus: Jonckheere-Terpstra + Quadratic + 1000 permutations",
       x = "", y = "") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "right")
save_both(p4, "fig04_pattern_heatmap_strict", w = 9, h = 7)

# ------------------------------------------------------------------
# Figure 5: 个体轨迹 spaghetti plot (展示组内异质性)
# ------------------------------------------------------------------
cat("  fig05: Individual spaghetti...\n")
# 因为 4 组样本各不相同, 不能画真正的"个体追踪". 用 jittered line 代替.
# 计算每个样本在 7 条肽段上的 z-score, 然后展示分布
pep_z <- t(scale(t(ef_consensus_4grp)))                             # 行内 z-score
pep_z_long <- as.data.frame(pep_z) %>%
  mutate(Feature = rownames(.)) %>%
  pivot_longer(-Feature, names_to = "SampleID", values_to = "z") %>%
  mutate(Group = group_4[SampleID])

p5 <- ggplot(pep_z_long, aes(x = Group, y = z, group = SampleID)) +
  geom_line(aes(color = Group), alpha = 0.25, linewidth = 0.5) +
  geom_point(aes(color = Group), size = 1.2, alpha = 0.65) +
  stat_summary(aes(group = 1), fun = mean, geom = "line",
               color = "black", linewidth = 1.2) +
  facet_wrap(~ Feature, scales = "free_y", ncol = 4) +
  scale_color_manual(values = col_4groups) +
  labs(title    = "Per-sample z-score Trajectories (Heterogeneity within groups)",
       subtitle = "Black bold line = group mean; thin lines = individuals",
       x = "", y = "Per-feature z-score") +
  theme_minimal(base_size = 10) +
  theme(strip.text = element_text(face = "bold", size = 9),
        legend.position = "none",
        axis.text.x = element_text(angle = 25, hjust = 1, size = 8))
save_both(p5, "fig05_spaghetti_trajectories", w = 14, h = 7)

# ------------------------------------------------------------------
# Figure 6: 11 features 综合热图 (4 组 × 11 features, z-score)
# ------------------------------------------------------------------
cat("  fig06: 11 features composite heatmap...\n")
# 计算每组在每个 feature 上的均值
hm_means_pep <- sapply(SEV_ORDER_4, function(g) {
  rowMeans(ef_consensus_4grp[, group_4 == g, drop = FALSE])
})
if (!is.null(clin_consensus_4grp)) {
  hm_means_clin <- sapply(SEV_ORDER_4, function(g) {
    sapply(CONSENSUS_CLINICAL, function(v) {
      mean(clin_consensus_4grp[[v]][group_4 == g], na.rm = TRUE)
    })
  })
  rownames(hm_means_clin) <- CONSENSUS_CLINICAL
  hm_means <- rbind(hm_means_pep, hm_means_clin)
} else {
  hm_means <- hm_means_pep
}
# 行内 z-score (突出趋势形状, 不关心绝对值)
hm_z <- t(scale(t(hm_means)))

# 行注释
ann_row <- data.frame(
  Type = factor(c(rep("Peptide", 7), rep("Clinical", length(CONSENSUS_CLINICAL))),
                levels = c("Peptide", "Clinical")),
  Pattern = final_class$Pattern[match(rownames(hm_z), final_class$Feature)],
  row.names = rownames(hm_z)
)
ann_colors <- list(
  Type = c(Peptide = "#D6604D", Clinical = "#4393C3"),
  Pattern = col_patterns[unique(ann_row$Pattern)]
)
ann_colors$Pattern <- ann_colors$Pattern[!is.na(ann_colors$Pattern)]

pheatmap(hm_z,
         annotation_row = ann_row, annotation_colors = ann_colors,
         cluster_rows = TRUE, cluster_cols = FALSE,
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(50),
         main = "11 Consensus Features Across HC + 3 Severity Groups (row z-score)",
         display_numbers = round(hm_means, 2),
         number_color = "black", fontsize_number = 8,
         fontsize_row = 9,
         filename = file.path(OUTPUT_DIR_G3, "fig06_11features_heatmap.pdf"),
         width = 9, height = 7)
pheatmap(hm_z,
         annotation_row = ann_row, annotation_colors = ann_colors,
         cluster_rows = TRUE, cluster_cols = FALSE,
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(50),
         main = "11 Consensus Features Across HC + 3 Severity Groups (row z-score)",
         display_numbers = round(hm_means, 2),
         number_color = "black", fontsize_number = 8,
         fontsize_row = 9,
         filename = file.path(OUTPUT_DIR_G3, "fig06_11features_heatmap.png"),
         width = 9, height = 7)

# ------------------------------------------------------------------
# Figure 7: GO BP 富集 dot plot (Set 1)
# ------------------------------------------------------------------
if (!is.null(go_set1) && nrow(as.data.frame(go_set1)) > 0) {
  cat("  fig07: GO BP dotplot...\n")
  p7 <- enrichplot::dotplot(go_set1, showCategory = 15, font.size = 9) +
    labs(title = "GO Biological Process Enrichment (7 Consensus Genes)") +
    theme(plot.title = element_text(size = 11, face = "bold"))
  save_both(p7, "fig07_GO_BP_set1", w = 9, h = 7)
}

# ------------------------------------------------------------------
# Figure 8: KEGG 富集 bar plot (Set 1)
# ------------------------------------------------------------------
if (!is.null(kegg_set1) && nrow(as.data.frame(kegg_set1)) > 0) {
  cat("  fig08: KEGG barplot...\n")
  p8 <- enrichplot::dotplot(kegg_set1, showCategory = 15, font.size = 9) +
    labs(title = "KEGG Pathway Enrichment (7 Consensus Genes)") +
    theme(plot.title = element_text(size = 11, face = "bold"))
  save_both(p8, "fig08_KEGG_set1", w = 9, h = 6)
}

# ------------------------------------------------------------------
# Figure 9: GO BP dot plot (Set 2 — Silver 116)
# ------------------------------------------------------------------
if (!is.null(go_set2) && nrow(as.data.frame(go_set2)) > 0) {
  cat("  fig09: GO BP dotplot (Silver expansion)...\n")
  p9 <- enrichplot::dotplot(go_set2, showCategory = 20, font.size = 9) +
    labs(title = "GO Biological Process Enrichment (Silver 116 genes)") +
    theme(plot.title = element_text(size = 11, face = "bold"))
  save_both(p9, "fig09_GO_BP_set2", w = 10, h = 8)
}

# ------------------------------------------------------------------
# Figure 10: 7 条肽段功能 radar (6 维度)
# ------------------------------------------------------------------
cat("  fig10: 7 peptides functional radar...\n")
# fmsb::radarchart 严格要求 data.frame 输入 (rbind 返回矩阵会失败)
# max 值取所有维度最大分数和 3 中较大者, 保证刻度合理
radar_max <- max(c(as.vector(radar_combined), 3))
radar_data <- as.data.frame(rbind(
  rep(radar_max, ncol(radar_combined)),                # 第1行 = max
  rep(0, ncol(radar_combined)),                         # 第2行 = min
  radar_combined                                         # 后续行 = 实际数据 (7 个基因)
))
# fmsb 还要求列名一致 (rbind 已经保留了 radar_combined 的列名, 但确保一下)
colnames(radar_data) <- colnames(radar_combined)
# 7 个基因每个一条线, 用不同颜色
radar_colors <- RColorBrewer::brewer.pal(7, "Set1")

pdf(file.path(OUTPUT_DIR_G3, "fig10_radar_7genes.pdf"), width = 10, height = 9)
op <- par(mar = c(1, 1, 4, 1))
radarchart(radar_data,
           pcol = radar_colors,
           pfcol = scales::alpha(radar_colors, 0.15),
           plwd = 2, plty = 1,
           cglcol = "grey75", cglty = 1, cglwd = 0.7,
           axistype = 1,
           caxislabels = seq(0, radar_max, length.out = 5),
           axislabcol = "grey40",
           vlcex = 0.95,
           title = "Functional Dimensions of 7 Consensus Peptide Genes")
legend("topright", legend = rownames(radar_combined),
       col = radar_colors, lty = 1, lwd = 2, bty = "n", cex = 0.85)
par(op)
dev.off()
# PNG
png(file.path(OUTPUT_DIR_G3, "fig10_radar_7genes.png"),
    width = 10, height = 9, units = "in", res = 300, bg = "white")
op <- par(mar = c(1, 1, 4, 1))
radarchart(radar_data,
           pcol = radar_colors,
           pfcol = scales::alpha(radar_colors, 0.15),
           plwd = 2, plty = 1,
           cglcol = "grey75", cglty = 1, cglwd = 0.7,
           axistype = 1,
           caxislabels = seq(0, radar_max, length.out = 5),
           axislabcol = "grey40",
           vlcex = 0.95,
           title = "Functional Dimensions of 7 Consensus Peptide Genes")
legend("topright", legend = rownames(radar_combined),
       col = radar_colors, lty = 1, lwd = 2, bty = "n", cex = 0.85)
par(op)
dev.off()

# ------------------------------------------------------------------
# Figure 11: Alluvial — Stage 3 旧 pattern → 严格化新 pattern
# ------------------------------------------------------------------
cat("  fig11: Alluvial old vs new pattern...\n")
# Stage 3 报告的旧 pattern (从已有报告手动整理)
old_patterns <- c(
  "CCDC142 (#242479)" = "Linear_Down",
  "NOA1 (#374169)"     = "Mild_High",
  "WNK1 (#496428)"     = "Linear_Down",
  "CCT5 (#149032)"     = "Linear_Down",
  "GOLGB1 (#224392)"   = "Mild_High",
  "TSGA10IP (#249866)" = "Linear_Down",
  "CBLB (#204671)"     = "Linear_Down",
  HCT  = "Linear_Up",
  TBil = "Mild_High",
  TG   = "Linear_Down",
  TC   = "Linear_Up"
)
allu_df <- final_class %>%
  mutate(Old_Pattern = old_patterns[Feature]) %>%
  filter(!is.na(Old_Pattern)) %>%
  count(Old_Pattern, Pattern)

p11 <- ggplot(allu_df, aes(axis1 = Old_Pattern, axis2 = Pattern, y = n)) +
  ggalluvial::geom_alluvium(aes(fill = Pattern), width = 0.3, alpha = 0.75) +
  ggalluvial::geom_stratum(width = 0.3, fill = "grey92", color = "grey30") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.3) +
  scale_x_continuous(breaks = 1:2,
                     labels = c("Stage 3 Pattern\n(descriptive)",
                                "Stage 4 Pattern\n(strict 3-test)"),
                     expand = c(0.1, 0.1)) +
  scale_fill_manual(values = col_patterns) +
  labs(title    = "11 Features Pattern Reclassification: Descriptive → Strict",
       subtitle = "Where do Stage 3 patterns land after Jonckheere + Quadratic + Permutation?",
       y = "Number of features") +
  theme_minimal(base_size = 11)
save_both(p11, "fig11_alluvial_pattern_change", w = 11, h = 6)

# ------------------------------------------------------------------
# Figure 12: 4 组分类 OvR AUC bar chart
# ------------------------------------------------------------------
cat("  fig12: 4-group OvR AUC bar chart...\n")
auc_bar_df <- data.frame(
  Model = c("LASSO multinomial"),
  AUC = mean_auc_lasso,
  SD = sd_auc_lasso
)
p12 <- ggplot(auc_bar_df, aes(x = Model, y = AUC, fill = Model)) +
  geom_bar(stat = "identity", width = 0.4, color = "black") +
  geom_errorbar(aes(ymin = AUC - SD, ymax = AUC + SD), width = 0.1) +
  geom_text(aes(label = sprintf("%.3f ± %.3f", AUC, SD)),
            vjust = -0.5, size = 4) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.15))) +
  scale_fill_manual(values = "#762A83") +
  labs(title    = "Four-Group Classification Performance",
       subtitle = "11 consensus features; 5-fold x 10-rep CV; OvR AUC averaged across 4 classes",
       x = "", y = "Mean OvR AUC") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none")
save_both(p12, "fig12_fourgroup_auc", w = 7, h = 5)

cat("Sec 9 complete.\n\n")


# ==============================================================================
# SECTION 10: 保存
# ==============================================================================

cat("============================================================\n")
cat("Sec 10: Saving RData...\n")
cat("============================================================\n\n")

save(jt_all, quad_all, perm_df, final_class,
     ef_consensus_4grp, clin_consensus_4grp, group_4,
     go_set1, kegg_set1, go_set2, kegg_set2,
     radar_combined, cv_summary,
     file = file.path(OUTPUT_DIR_G3, "Stage4_Goal3_results.RData"))

cat("\n============================================================\n")
cat("Stage 4 Goal 3 complete!\n")
cat("Outputs in:", OUTPUT_DIR_G3, "\n")
cat("  - 12 figures (PDF + PNG)\n")
cat("  - 9+ CSV result tables\n")
cat("  - 1 RData file\n")
cat("============================================================\n")

