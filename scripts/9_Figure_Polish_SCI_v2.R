################################################################################
#
#  PhIP-Seq COPD SCI 论文 — Figure Polish Script v2 (Publication-Ready)
#  项目编号: LCKY-2024-035
#  分析师: Zhaohui (Marvin) Man
#  日期: 2026年5月
#
#  ★ 完全不依赖任何 .RData 文件 ★
#  所有数据从原始 CSV/Excel + 之前 pipeline 保存的中间结果 CSV 重建。
#
#  修复/改进清单:
#    [FIX-1] fig02_clinical_4groups HC 缺失 — biochem_df 原只读了 "COPD组",
#            遗漏了 "吸烟组" + "不吸烟组" (合并为 HC, n=50)。
#            现从 CLINICAL_META_PATH Excel 读取全部 100 行。
#    [FIX-2] fig09_GO_BP_set2 文字重叠 — str_wrap 自动换行 + 增大图高。
#    [NEW-1] 4 项临床变量 Raincloud 图 (HC+Mild+Moderate+Severe)。
#    [FONT]  所有面板 base_size 10→14; pheatmap fontsize 10→14;
#            radar vlcex 1.1→1.4; DPI 300→600。
#
#  输入文件 (用户路径, 按需调整):
#    1. EF_POSITIVE_PATH — 原始 PhIP-Seq EF CSV (全库 ~56k 肽段 × 100 样本)
#    2. CLINICAL_META_PATH — 生化血常规 Excel (100 行, 3 组: COPD/吸烟/不吸烟)
#    3. CASE_INFO_PATH — 科研病例信息表 (含 COPD 50 样本 GOLD 分级)
#    4. results_stage4_goal3_invertedU/ — DeepDive 脚本保存的 CSV 中间结果
#
#  输出目录: results_figure_polish_v2/ (新建)
#
################################################################################


# ╔════════════════════════════════════════════════════════════════════════════╗
# ║  SECTION 0: 配置与加载                                                    ║
# ╚════════════════════════════════════════════════════════════════════════════╝

cat("============================================================\n")
cat("  PhIP-Seq COPD Figure Polish v2 — SCI Publication-Ready\n")
cat("  NO .RData dependency — rebuilds from source files\n")
cat("============================================================\n\n")

# ── 0a: 路径配置 ─────────────────────────────────────────────────────────────
DATA_BASE <- file.path("data", "raw")

EF_POSITIVE_PATH <- file.path(
  DATA_BASE,
  "EF_positive.csv"
)
CLINICAL_META_PATH <- file.path(
  DATA_BASE,
  "biochem_cbc.xlsx"
)
CASE_INFO_PATH <- file.path(DATA_BASE, "case_information.xlsx")

# 之前 pipeline 保存的中间结果目录
GOAL3_DIR <- "results_stage4_goal3_invertedU"

# ── 0b: 输出目录 (新建) ─────────────────────────────────────────────────────
OUTPUT_DIR <- "results_figure_polish_v2"
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

# ── 0c: 常量定义 ────────────────────────────────────────────────────────────
CONSENSUS_CLINICAL      <- c("HCT", "TBil", "TG", "TC")
CONSENSUS_PEPTIDE_PIDS  <- c("#242479","#374169","#496428","#149032",
                             "#224392","#249866","#204671")
CONSENSUS_PEPTIDE_GENES <- c("CCDC142","NOA1","WNK1","CCT5",
                             "GOLGB1","TSGA10IP","CBLB")
SEV_ORDER_4 <- c("HC", "Mild", "Moderate", "Severe")

# 4 组配色 (与 DeepDive 一致)
col_4groups <- c(HC = "#4393C3", Mild = "#92C5DE",
                 Moderate = "#FDB863", Severe = "#D6604D")
# Pattern 配色
col_patterns <- c(Inverted_U_strict = "#B2182B",  Mild_Peak = "#F4A582",
                  Linear_Down_strict = "#2166AC",  Linear_Up_strict = "#D6604D",
                  Flat_or_other = "grey80")

# ── 0d: R 包 ────────────────────────────────────────────────────────────────
cat("Loading packages...\n")
cran_mirror <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN"
pkgs <- c("readxl","zoo","data.table","dplyr","tidyr","stringr",
          "ggplot2","ggdist","scales","RColorBrewer","pheatmap","fmsb")
miss <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(miss) > 0) install.packages(miss, repos = cran_mirror)
for (p in pkgs) suppressPackageStartupMessages(library(p, character.only = TRUE))
select <- dplyr::select; filter <- dplyr::filter

# ── 0e: 通用工具 ────────────────────────────────────────────────────────────
save_both <- function(p, fn, w = 8, h = 6) {
  ggsave(file.path(OUTPUT_DIR, paste0(fn, ".pdf")), p,
         width = w, height = h, device = cairo_pdf)
  ggsave(file.path(OUTPUT_DIR, paste0(fn, ".png")), p,
         width = w, height = h, dpi = 600, bg = "white")
  cat(sprintf("  ✓ %s (.pdf + .png, %gx%g in, 600 dpi)\n", fn, w, h))
}

cat("  Done.\n\n")


# ╔════════════════════════════════════════════════════════════════════════════╗
# ║  SECTION 1: 从源文件重建全部数据                                            ║
# ╚════════════════════════════════════════════════════════════════════════════╝

cat("============================================================\n")
cat("SECTION 1: Rebuilding data from source files (no .RData)\n")
cat("============================================================\n\n")


# ── 1a: EF 矩阵 ─────────────────────────────────────────────────────────────
cat("[1a] Reading EF matrix from original CSV...\n")
stopifnot(file.exists(EF_POSITIVE_PATH))

ef_raw <- data.table::fread(EF_POSITIVE_PATH, header = TRUE)
pep_seqs    <- ef_raw[[1]]                             # 肽段序列 (行名)
pep_to_id   <- setNames(as.character(ef_raw[[2]]), pep_seqs)  # seq → "#xxxxx"
pep_to_gene <- setNames(as.character(ef_raw[[3]]), pep_seqs)  # seq → gene name
ef_mat      <- as.matrix(ef_raw[, 4:103])              # 列 4-103 = 样本 1-100
if (is.character(ef_mat[1, 1])) {
  ef_mat <- apply(ef_mat, 2, function(x) as.numeric(trimws(x)))
}
rownames(ef_mat) <- pep_seqs
colnames(ef_mat) <- as.character(1:100)
ef_log2 <- log2(pmax(ef_mat, 1))                      # log2 变换, EF=1 → 0
cat(sprintf("     %d peptides × %d samples\n", nrow(ef_mat), ncol(ef_mat)))


# ── 1b: 临床数据 (★ 修复 HC 缺失) ──────────────────────────────────────────
cat("\n[1b] Reading clinical Excel — ALL 100 samples (fixing HC bug)...\n")
cat("     Bug root cause: Supplement_5.R line 136 only kept 组=='COPD组'\n")
cat("     Fix: read all rows; 吸烟组 + 不吸烟组 → HC\n")
stopifnot(file.exists(CLINICAL_META_PATH))

biochem_raw <- readxl::read_excel(CLINICAL_META_PATH)
biochem_raw[["组"]] <- zoo::na.locf(biochem_raw[["组"]], na.rm = FALSE)

# 列名映射 (完全复制自 Supplement_5.R, 保证一致性)
biochem_colmap <- c(
  "总胆红素（3.4-20.5）"="TBil",   "尿素(3.1-9.5)"="BUN",
  "甘油三酯（0-1.7）"="TG",        "丙氨酸氨基转移酶(9-50)"="ALT",
  "葡萄糖(3.9-6.1)"="Glucose",     "肌酐(57-97)"="Creatinine",
  "天门冬氨酸氨基转移酶(15-40)"="AST", "总胆固醇（0-5.18）"="TC",
  "★总蛋白(65-85）"="TP",          "白蛋白/球蛋白（1.2-2.4）"="AGRatio",
  "[晋HR]白蛋白（40-50）"="Albumin",
  "白细胞（3.5-9.5×10^9L）"="WBC", "红细胞（3.8-5.1×10^12L）"="RBC",
  "红细胞平均体积（82-100）"="MCV", "红细胞平均血红蛋白量（27-34）"="MCH",
  "红细胞平均血红蛋白浓度（316-354）"="MCHC",
  "红细胞压积（35-45）"="HCT",      "血红蛋白（115-150）"="Hb",
  "血小板（125-350）"="PLT",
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

# ★ 读取全部 100 行
biochem_all <- data.frame(
  SampleID  = as.character(biochem_raw[["序号"]]),
  Group_raw = as.character(biochem_raw[["组"]]),
  stringsAsFactors = FALSE
)
for (cn in names(biochem_colmap)) {
  if (cn %in% colnames(biochem_raw)) {
    biochem_all[[ biochem_colmap[cn] ]] <- as.numeric(biochem_raw[[cn]])
  }
}
biochem_all$Disease <- ifelse(biochem_all$Group_raw == "COPD组", "COPD", "HC")

# 中位数填补 NA
for (col in intersect(as.character(biochem_colmap), colnames(biochem_all))) {
  na_idx <- which(is.na(biochem_all[[col]]))
  if (length(na_idx) > 0) {
    biochem_all[[col]][na_idx] <- median(biochem_all[[col]], na.rm = TRUE)
    cat(sprintf("     %s: %d NAs → median imputed\n", col, length(na_idx)))
  }
}

# 验证
n_copd <- sum(biochem_all$Disease == "COPD")
n_hc   <- sum(biochem_all$Disease == "HC")
cat(sprintf("     COPD: %d,  HC (吸烟组+不吸烟组): %d,  Total: %d\n",
            n_copd, n_hc, nrow(biochem_all)))
stopifnot(n_copd == 50 && n_hc == 50)

# 检验 4 项 consensus 临床变量在 HC 中的完整性
for (v in CONSENSUS_CLINICAL) {
  hc_non_na <- sum(!is.na(biochem_all[[v]][biochem_all$Disease == "HC"]))
  cat(sprintf("     HC %s: %d/50 non-missing\n", v, hc_non_na))
}


# ── 1c: 严重程度分组 (COPD 50 样本 → Mild/Moderate/Severe) ──────────────────
# 逻辑完全复制自 COPD_Severity_Final.R Sec 2 (lines 81-88, 137-171)
cat("\n[1c] Loading COPD severity assignment...\n")

hc_ids   <- biochem_all$SampleID[biochem_all$Disease == "HC"]
copd_ids <- biochem_all$SampleID[biochem_all$Disease == "COPD"]

# SEVERITY_MAP: 与 COPD_Severity_Final.R 完全一致 (lines 81-88)
# 注意顺序: 极重度/中重度 必须在 重度/中度 之前匹配, 否则子串匹配出错
SEVERITY_MAP <- c(
  "轻度"   = "Mild",
  "中度"   = "Moderate",
  "中重度" = "Moderate",
  "中重"   = "Moderate",
  "重度"   = "Severe",
  "极重度" = "Severe"
)

severity_loaded <- FALSE

# 策略 1: 从 科研病例信息表.xlsx 读取 (与 COPD_Severity_Final.R 相同)
if (file.exists(CASE_INFO_PATH)) {
  cat("     Reading: 科研病例信息表.xlsx...\n")
  case_info <- tryCatch(readxl::read_excel(CASE_INFO_PATH), error = function(e) NULL)
  if (!is.null(case_info)) {
    case_ids <- as.character(case_info[["序号"]])

    # 严重程度短关键词在 Excel 第 18 列 (R 1-indexed), 列名为单引号 "'"
    # 包含: 轻度/中度/中重度/中重/重度/极重度
    # 方法: 逐列扫描, 找到包含这些关键词的列
    sev_keywords <- names(SEVERITY_MAP)
    sev_col_idx <- NA
    for (ci in seq_len(ncol(case_info))) {
      col_vals <- as.character(case_info[[ci]])
      col_vals <- col_vals[!is.na(col_vals)]
      if (length(col_vals) > 0 && any(col_vals %in% sev_keywords)) {
        sev_col_idx <- ci
        break
      }
    }

    if (!is.na(sev_col_idx)) {
      sev_raw <- trimws(as.character(case_info[[sev_col_idx]]))
      cat(sprintf("     Found severity keywords in column %d: '%s'\n",
                  sev_col_idx, colnames(case_info)[sev_col_idx]))

      # 直接映射 (与 COPD_Severity_Final.R line 150 一致)
      sev_mapped <- SEVERITY_MAP[sev_raw]

      # 对于未能直接映射的 (长文本), 用子串检索 (长→短优先)
      unmapped <- which(is.na(sev_mapped))
      if (length(unmapped) > 0) {
        search_order <- c("极重度","中重度","中重","重度","中度","轻度")
        for (i in unmapped) {
          for (kw in search_order) {
            if (grepl(kw, sev_raw[i], fixed = TRUE)) {
              sev_mapped[i] <- SEVERITY_MAP[kw]
              break
            }
          }
        }
      }

      sev_df <- data.frame(
        SampleID = case_ids,
        Severity = unname(sev_mapped),
        stringsAsFactors = FALSE
      )
      sev_df <- sev_df[!is.na(sev_df$Severity), ]
      sev_df$SampleID <- as.character(sev_df$SampleID)

      if (nrow(sev_df) >= 45) {
        severity_loaded <- TRUE
        cat(sprintf("     ✓ Severity loaded: Mild=%d, Mod=%d, Sev=%d (expect 10/13/27)\n",
                    sum(sev_df$Severity == "Mild"),
                    sum(sev_df$Severity == "Moderate"),
                    sum(sev_df$Severity == "Severe")))
      }
    }
  }
}

# 策略 2: 从之前保存的 CSV 读取
if (!severity_loaded) {
  for (sp in c("severity_mapping.csv",
               "results_severity/severity_mapping.csv",
               file.path(GOAL3_DIR, "severity_mapping.csv"))) {
    if (file.exists(sp)) {
      sev_df <- read.csv(sp, stringsAsFactors = FALSE)
      sev_df$SampleID <- as.character(sev_df$SampleID)
      if ("Severity" %in% colnames(sev_df) && nrow(sev_df) >= 40) {
        severity_loaded <- TRUE
        cat(sprintf("     ✓ Loaded from %s\n", sp))
        break
      }
    }
  }
}

if (!severity_loaded) {
  stop("Severity mapping failed. Ensure CASE_INFO_PATH is correct.")
}

# 保存一份 severity_mapping.csv 到输出目录 (方便以后复用, 不再需要读 case_info)
write.csv(sev_df[, c("SampleID", "Severity")],
          file.path(OUTPUT_DIR, "severity_mapping.csv"),
          row.names = FALSE)
cat("     Saved severity_mapping.csv to output dir (reusable backup)\n")


# ── 1d: 构建 4 组向量和数据矩阵 ─────────────────────────────────────────────
cat("\n[1d] Building 4-group structures...\n")

mild_ids <- sev_df$SampleID[sev_df$Severity == "Mild"]
mod_ids  <- sev_df$SampleID[sev_df$Severity == "Moderate"]
sev_ids  <- sev_df$SampleID[sev_df$Severity == "Severe"]

all_ids_4 <- c(hc_ids, mild_ids, mod_ids, sev_ids)
group_4 <- factor(
  c(rep("HC", length(hc_ids)),
    rep("Mild", length(mild_ids)),
    rep("Moderate", length(mod_ids)),
    rep("Severe", length(sev_ids))),
  levels = SEV_ORDER_4
)
names(group_4) <- all_ids_4

cat(sprintf("     HC=%d  Mild=%d  Mod=%d  Sev=%d  Total=%d\n",
            length(hc_ids), length(mild_ids), length(mod_ids),
            length(sev_ids), length(all_ids_4)))

# 验证
if (length(mild_ids) + length(mod_ids) + length(sev_ids) < 45)
  warning("COPD severity match < 45/50; check SampleID format")
if (length(hc_ids) != 50)
  warning("HC count ≠ 50")


# ── 1e: 7 条 consensus 肽段 EF 矩阵 (4 组) ──────────────────────────────────
cat("\n[1e] Extracting 7 consensus peptides...\n")

peptide_seqs_7 <- names(pep_to_id)[match(CONSENSUS_PEPTIDE_PIDS, pep_to_id)]
if (any(is.na(peptide_seqs_7)))
  stop("Peptide IDs not found: ", paste(CONSENSUS_PEPTIDE_PIDS[is.na(peptide_seqs_7)]))

ef_consensus_4grp <- ef_log2[peptide_seqs_7, all_ids_4, drop = FALSE]
rownames(ef_consensus_4grp) <- paste0(CONSENSUS_PEPTIDE_GENES,
                                       " (", CONSENSUS_PEPTIDE_PIDS, ")")
cat(sprintf("     ef_consensus_4grp: %d × %d\n",
            nrow(ef_consensus_4grp), ncol(ef_consensus_4grp)))


# ── 1f: 4 项 consensus 临床指标 (4 组, ★含 HC) ──────────────────────────────
cat("\n[1f] Extracting 4 consensus clinical vars (ALL 100 samples)...\n")

clin_consensus_4grp <- biochem_all[match(all_ids_4, biochem_all$SampleID),
                                   c("SampleID", CONSENSUS_CLINICAL)]
stopifnot(nrow(clin_consensus_4grp) == length(all_ids_4))

n_hc_clin <- sum(!is.na(clin_consensus_4grp$HCT[
  clin_consensus_4grp$SampleID %in% hc_ids]))
cat(sprintf("     HC samples with HCT data: %d/50 ★\n", n_hc_clin))
if (n_hc_clin < 40) stop("HC clinical data still missing after fix!")


# ── 1g: 构建长格式数据 ──────────────────────────────────────────────────────
cat("\n[1g] Building long-format data...\n")

pep_long_4 <- as.data.frame(t(ef_consensus_4grp)) %>%
  mutate(SampleID = colnames(ef_consensus_4grp),
         Group = group_4[colnames(ef_consensus_4grp)]) %>%
  pivot_longer(-c(SampleID, Group), names_to = "Feature", values_to = "log2EF")

clin_long_4 <- clin_consensus_4grp %>%
  mutate(Group = group_4[SampleID]) %>%
  pivot_longer(all_of(CONSENSUS_CLINICAL),
               names_to = "Feature", values_to = "Value")

cat(sprintf("     pep_long_4:  %d rows\n", nrow(pep_long_4)))
cat(sprintf("     clin_long_4: %d rows (HC rows: %d ★)\n",
            nrow(clin_long_4), sum(clin_long_4$Group == "HC")))

cat("\n  Section 1 complete.\n\n")


# ╔════════════════════════════════════════════════════════════════════════════╗
# ║  SECTION 2: 读取中间结果 CSV                                               ║
# ╚════════════════════════════════════════════════════════════════════════════╝

cat("============================================================\n")
cat("SECTION 2: Loading intermediate result CSVs...\n")
cat("============================================================\n\n")

load_csv <- function(path, label) {
  if (file.exists(path)) {
    df <- read.csv(path, stringsAsFactors = FALSE)
    cat(sprintf("  ✓ %s: %d rows\n", label, nrow(df)))
    return(df)
  }
  cat(sprintf("  ✗ %s NOT FOUND at: %s\n", label, path))
  return(NULL)
}

final_class  <- load_csv(file.path(GOAL3_DIR, "final_classification.csv"),
                         "final_classification")
radar_df     <- load_csv(file.path(GOAL3_DIR, "radar_dimensions.csv"),
                         "radar_dimensions")
go_set1_df   <- load_csv(file.path(GOAL3_DIR, "GO_BP_set1_consensus7.csv"),
                         "GO_BP set1")
go_set2_df   <- load_csv(file.path(GOAL3_DIR, "GO_BP_set2_silver116.csv"),
                         "GO_BP set2")
kegg_set1_df <- load_csv(file.path(GOAL3_DIR, "KEGG_set1_consensus7.csv"),
                         "KEGG set1")

if (!is.null(radar_df)) {
  radar_combined <- as.matrix(radar_df[, -1, drop = FALSE])
  rownames(radar_combined) <- radar_df[, 1]
}

cat("\n  Section 2 complete.\n\n")


# ╔════════════════════════════════════════════════════════════════════════════╗
# ║  SECTION 3: SCI Publication Theme                                         ║
# ╚════════════════════════════════════════════════════════════════════════════╝

# 设计理念:
#   论文双栏宽 ~7 in。我们生成 14-15 in 宽的图, 缩放比 ~0.5。
#   base_size=14 缩放后 ~7 pt, 恰好满足 SCI 最低可读标准。
#   strip.text 和 axis.title 用 bold 确保缩放后仍清晰。

BS <- 14  # base size — 核心参数

theme_sci <- function(base = BS) {
  theme_minimal(base_size = base) %+replace%
    theme(
      text             = element_text(family = "sans"),
      strip.text       = element_text(face = "bold", size = base,
                                      margin = margin(b = 4, t = 4)),
      strip.background = element_rect(fill = "grey95", color = NA),
      axis.title       = element_text(size = base, face = "bold"),
      axis.text        = element_text(size = base - 2, color = "grey20"),
      axis.text.x      = element_text(angle = 30, hjust = 1, size = base - 2),
      plot.title        = element_text(size = base + 2, face = "bold", hjust = 0),
      plot.subtitle     = element_text(size = base - 1, color = "grey40"),
      legend.text       = element_text(size = base - 2),
      legend.title      = element_text(size = base - 1, face = "bold"),
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(color = "grey90", linewidth = 0.3)
    )
}


# ╔════════════════════════════════════════════════════════════════════════════╗
# ║  SECTION 4: Figure 3 Panels (a–g) — Enlarged Labels                      ║
# ╚════════════════════════════════════════════════════════════════════════════╝

cat("============================================================\n")
cat("SECTION 4: Figure 3 panels with enlarged labels\n")
cat("============================================================\n\n")


# ── Panel a: 7 Peptides Trend (Mean ± SE) ────────────────────────────────────
cat("[Panel a] Peptide trends...\n")
summary_pep <- pep_long_4 %>%
  group_by(Feature, Group) %>%
  summarise(mean = mean(log2EF), se = sd(log2EF) / sqrt(n()), .groups = "drop")

pa <- ggplot(pep_long_4, aes(x = Group, y = log2EF)) +
  geom_jitter(aes(color = Group), width = 0.15, size = 1.5, alpha = 0.5) +
  geom_errorbar(data = summary_pep,
                aes(y = mean, ymin = mean - se, ymax = mean + se),
                width = 0.22, color = "black", linewidth = 0.7) +
  geom_line(data = summary_pep, aes(y = mean, group = 1),
            color = "black", linewidth = 1.0) +
  geom_point(data = summary_pep, aes(y = mean), color = "black", size = 3) +
  facet_wrap(~ Feature, scales = "free_y", ncol = 4) +
  scale_color_manual(values = col_4groups) +
  labs(title = "7 Consensus Peptides: HC \u2192 Mild \u2192 Moderate \u2192 Severe",
       subtitle = "Black: group mean \u00B1 SE; colored: individual samples",
       x = NULL, y = "log2(EF)") +
  theme_sci() + theme(legend.position = "none")

save_both(pa, "Fig3a_trends_v2", w = 14, h = 8)


# ── Panel b: 7 Peptides Raincloud ────────────────────────────────────────────
cat("[Panel b] Peptide raincloud...\n")
pb <- ggplot(pep_long_4, aes(x = Group, y = log2EF, fill = Group)) +
  ggdist::stat_halfeye(adjust = 0.7, justification = -0.15, .width = 0,
                       point_color = NA, alpha = 0.75) +
  geom_boxplot(width = 0.13, outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.06, size = 1.0, alpha = 0.5) +
  facet_wrap(~ Feature, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = col_4groups) +
  labs(title = "7 Consensus Peptides Distribution by Group (Raincloud)",
       x = NULL, y = "log2(EF)") +
  theme_sci() + theme(legend.position = "none")

save_both(pb, "Fig3b_raincloud_v2", w = 15, h = 8)


# ── Panel c: Heatmap (7 peptides × 100 samples) ─────────────────────────────
cat("[Panel c] Heatmap...\n")
samp_order <- names(sort(group_4))  # HC → Mild → Mod → Sev
col_ann <- data.frame(
  Group = factor(group_4[samp_order], levels = SEV_ORDER_4),
  row.names = samp_order
)

ann_colors_hm <- list(
  Group = c(HC = "#66C2A5", Mild = "#4393C3", Moderate = "#FDB863", Severe = "#D6604D")
)

# Row annotation (pattern, if available)
ann_row_hm <- NA
if (!is.null(final_class)) {
  ann_row_tmp <- data.frame(
    Pattern = final_class$Pattern[match(rownames(ef_consensus_4grp), final_class$Feature)],
    row.names = rownames(ef_consensus_4grp)
  )
  if (!all(is.na(ann_row_tmp$Pattern))) {
    ann_row_hm <- ann_row_tmp
    vp <- col_patterns[unique(na.omit(ann_row_tmp$Pattern))]
    ann_colors_hm$Pattern <- vp[!is.na(vp)]
  }
}

hm_z <- t(scale(t(ef_consensus_4grp[, samp_order])))

for (ext in c("pdf", "png")) {
  pheatmap(hm_z,
           annotation_col = col_ann,
           annotation_row = if (is.data.frame(ann_row_hm)) ann_row_hm else NA,
           annotation_colors = ann_colors_hm,
           cluster_cols = FALSE, cluster_rows = TRUE,
           show_colnames = FALSE,
           color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(50),
           fontsize = 14, fontsize_row = 14,
           main = "7 Consensus Peptides: HC \u2192 Mild \u2192 Moderate \u2192 Severe",
           filename = file.path(OUTPUT_DIR, paste0("Fig3c_heatmap_v2.", ext)),
           width = 15, height = 7)
}
cat("  ✓ Fig3c_heatmap_v2 (.pdf + .png)\n")


# ── Panel d: 11 Features Pattern Heatmap ─────────────────────────────────────
if (!is.null(final_class)) {
  cat("[Panel d] Pattern heatmap...\n")
  pd <- ggplot(final_class, aes(x = "Pattern", y = Feature, fill = Pattern)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%s\nJT p=%.3f\nperm_jt=%.3f\nperm_quad=%.3f",
                                  Pattern, JT_p, perm_p_jt, perm_p_quad)),
              size = 3.5, color = "black", lineheight = 0.85) +
    scale_fill_manual(values = col_patterns, na.value = "grey85") +
    facet_grid(Type ~ ., scales = "free_y", space = "free_y") +
    labs(title = "11 Consensus Features: Final Pattern (Strict)",
         subtitle = "Jonckheere-Terpstra + Quadratic + 1000 permutations",
         x = NULL, y = NULL) +
    theme_sci() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.position = "right")
  save_both(pd, "Fig3d_pattern_v2", w = 10, h = 8)
}


# ── Custom dotplot function (replaces enrichplot::dotplot) ───────────────────
# Advantage: full control over label wrapping, no S4 enrichResult dependency
make_dotplot <- function(enrich_df, n_show = 15, title_str = "",
                         wrap_width = 35, dot_range = c(3, 8)) {
  df <- head(enrich_df[order(enrich_df$p.adjust), ], n_show)

  # Parse GeneRatio "2/7" → numeric 0.286
  if ("GeneRatio" %in% colnames(df) && is.character(df$GeneRatio[1])) {
    parts <- strsplit(df$GeneRatio, "/")
    df$GR <- sapply(parts, function(x) as.numeric(x[1]) / as.numeric(x[2]))
  } else if ("GeneRatio" %in% colnames(df)) {
    df$GR <- as.numeric(df$GeneRatio)
  } else {
    df$GR <- df$Count / max(df$Count, 1)
  }

  # Wrap long GO/KEGG descriptions
  df$Desc <- stringr::str_wrap(df$Description, width = wrap_width)
  df$Desc <- factor(df$Desc, levels = rev(df$Desc[order(df$GR)]))

  ggplot(df, aes(x = GR, y = Desc, size = Count, color = p.adjust)) +
    geom_point() +
    scale_color_gradient(low = "#8B0000", high = "#D4A0A0",
                         name = "p.adjust",
                         labels = function(x) format(x, digits = 3)) +
    scale_size_continuous(name = "Count", range = dot_range) +
    labs(title = title_str, x = "GeneRatio", y = NULL) +
    theme_sci() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
          axis.text.y = element_text(size = BS - 1, lineheight = 0.9))
}


# ── Panel e: GO BP Set 1 (7 genes) ──────────────────────────────────────────
if (!is.null(go_set1_df) && nrow(go_set1_df) > 0) {
  cat("[Panel e] GO BP set1 dotplot...\n")
  pe <- make_dotplot(go_set1_df, n_show = 15,
                     title_str = "GO Biological Process (7 Consensus Genes)")
  save_both(pe, "Fig3e_GO_BP_set1_v2", w = 11, h = 9)
}


# ── Panel f: KEGG Set 1 (7 genes) ───────────────────────────────────────────
if (!is.null(kegg_set1_df) && nrow(kegg_set1_df) > 0) {
  cat("[Panel f] KEGG set1 dotplot...\n")
  pf <- make_dotplot(kegg_set1_df, n_show = 15,
                     title_str = "KEGG Pathway Enrichment (7 Consensus Genes)")
  save_both(pf, "Fig3f_KEGG_set1_v2", w = 11, h = 8)
}


# ── Panel g: Radar (7 genes × 6 dimensions) ─────────────────────────────────
if (exists("radar_combined") && !is.null(radar_combined)) {
  cat("[Panel g] Radar...\n")
  radar_max  <- max(c(as.vector(radar_combined), 3))
  radar_data <- as.data.frame(rbind(
    rep(radar_max, ncol(radar_combined)),
    rep(0, ncol(radar_combined)),
    radar_combined
  ))
  colnames(radar_data) <- colnames(radar_combined)
  rc <- RColorBrewer::brewer.pal(7, "Set1")

  for (ext_info in list(
    list(fn = "Fig3g_radar_v2.pdf", dev_open = function() pdf(file.path(OUTPUT_DIR, "Fig3g_radar_v2.pdf"), width = 11, height = 10)),
    list(fn = "Fig3g_radar_v2.png", dev_open = function() png(file.path(OUTPUT_DIR, "Fig3g_radar_v2.png"), width = 11, height = 10, units = "in", res = 600, bg = "white"))
  )) {
    ext_info$dev_open()
    op <- par(mar = c(1, 2, 4, 2))
    radarchart(radar_data,
               pcol = rc, pfcol = scales::alpha(rc, 0.15),
               plwd = 2.5, plty = 1,
               cglcol = "grey75", cglty = 1, cglwd = 0.8,
               axistype = 1,
               caxislabels = seq(0, radar_max, length.out = 5),
               axislabcol = "grey40",
               vlcex = 1.4, calcex = 1.1,
               title = "Functional Dimensions of 7 Consensus Peptide Genes")
    legend("topright", legend = rownames(radar_combined),
           col = rc, lty = 1, lwd = 2.5, bty = "n", cex = 1.2)
    par(op); dev.off()
  }
  cat("  ✓ Fig3g_radar_v2 (.pdf + .png)\n")
}


cat("\n  Section 4 complete.\n\n")


# ╔════════════════════════════════════════════════════════════════════════════╗
# ║  SECTION 5: Clinical Plots — HC-FIXED + New Raincloud                     ║
# ╚════════════════════════════════════════════════════════════════════════════╝

cat("============================================================\n")
cat("SECTION 5: Clinical plots (HC-FIXED + new raincloud)\n")
cat("============================================================\n\n")


# ── 5a: Clinical 4-Group Trend (FIXED: HC included) ─────────────────────────
cat("[5a] Clinical 4-group trend (FIXED)...\n")

summary_clin <- clin_long_4 %>%
  group_by(Feature, Group) %>%
  summarise(mean = mean(Value, na.rm = TRUE),
            se = sd(Value, na.rm = TRUE) / sqrt(sum(!is.na(Value))),
            .groups = "drop")

p_clin_trend <- ggplot(clin_long_4, aes(x = Group, y = Value)) +
  geom_jitter(aes(color = Group), width = 0.15, size = 1.8, alpha = 0.55) +
  geom_errorbar(data = summary_clin,
                aes(y = mean, ymin = mean - se, ymax = mean + se),
                width = 0.22, color = "black", linewidth = 0.7) +
  geom_line(data = summary_clin, aes(y = mean, group = 1),
            color = "black", linewidth = 1.0) +
  geom_point(data = summary_clin, aes(y = mean), color = "black", size = 3) +
  facet_wrap(~ Feature, scales = "free_y", ncol = 4) +
  scale_color_manual(values = col_4groups) +
  labs(title = "4 Consensus Clinical Markers: HC \u2192 Mild \u2192 Moderate \u2192 Severe",
       subtitle = "HC = smoking + non-smoking controls (n=50); COPD by GOLD severity",
       x = NULL, y = "Value") +
  theme_sci() + theme(legend.position = "none")

save_both(p_clin_trend, "Fig_clinical_4groups_FIXED", w = 14, h = 5.5)


# ── 5b: Clinical Raincloud (NEW) ────────────────────────────────────────────
cat("[5b] Clinical raincloud (NEW)...\n")

p_clin_rain <- ggplot(clin_long_4, aes(x = Group, y = Value, fill = Group)) +
  ggdist::stat_halfeye(adjust = 0.7, justification = -0.15, .width = 0,
                       point_color = NA, alpha = 0.75) +
  geom_boxplot(width = 0.13, outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.06, size = 1.2, alpha = 0.5) +
  facet_wrap(~ Feature, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = col_4groups) +
  labs(title = "4 Consensus Clinical Markers: Distribution by Group (Raincloud)",
       subtitle = "HC = smoking + non-smoking controls (n=50)",
       x = NULL, y = "Value") +
  theme_sci() + theme(legend.position = "none")

save_both(p_clin_rain, "Fig_clinical_raincloud_NEW", w = 15, h = 6)


cat("\n  Section 5 complete.\n\n")


# ╔════════════════════════════════════════════════════════════════════════════╗
# ║  SECTION 6: GO BP Set 2 — Text Overlap Fix [FIX-2]                       ║
# ╚════════════════════════════════════════════════════════════════════════════╝

cat("============================================================\n")
cat("SECTION 6: GO BP set2 text overlap fix\n")
cat("============================================================\n\n")

if (!is.null(go_set2_df) && nrow(go_set2_df) > 0) {
  cat("[6] GO BP set2 (Silver 116)...\n")

  df2 <- head(go_set2_df[order(go_set2_df$p.adjust), ], 20)

  # Parse GeneRatio
  if (is.character(df2$GeneRatio[1])) {
    parts <- strsplit(df2$GeneRatio, "/")
    df2$GR <- sapply(parts, function(x) as.numeric(x[1]) / as.numeric(x[2]))
  } else {
    df2$GR <- as.numeric(df2$GeneRatio)
  }

  # ★ FIX: str_wrap prevents text overlap by wrapping at 38 chars
  df2$Desc <- stringr::str_wrap(df2$Description, width = 38)
  df2$Desc <- factor(df2$Desc, levels = rev(df2$Desc[order(df2$GR)]))

  p_go2 <- ggplot(df2, aes(x = GR, y = Desc, size = Count, color = p.adjust)) +
    geom_point() +
    scale_color_gradient(low = "#8B0000", high = "#D4A0A0", name = "p.adjust",
                         labels = function(x) format(x, digits = 3)) +
    scale_size_continuous(name = "Count", range = c(3, 9)) +
    labs(title = "GO Biological Process Enrichment (Silver 116 Genes)",
         x = "GeneRatio", y = NULL) +
    theme_sci() +
    theme(
      axis.text.y = element_text(size = BS - 2, lineheight = 0.85),
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      plot.margin = margin(t = 10, r = 15, b = 10, l = 5)
    )

  # ★ FIX: increased height 8→12 inches for 20 terms
  save_both(p_go2, "Fig_GO_BP_set2_FIXED", w = 12, h = 12)
} else {
  cat("  Skipped: GO BP set2 CSV not found\n")
}

cat("\n  Section 6 complete.\n\n")


# ╔════════════════════════════════════════════════════════════════════════════╗
# ║  SECTION 7: Summary                                                       ║
# ╚════════════════════════════════════════════════════════════════════════════╝

cat("╔════════════════════════════════════════════════════════════╗\n")
cat("║  ALL FIGURES SAVED TO:", OUTPUT_DIR, "             ║\n")
cat("╚════════════════════════════════════════════════════════════╝\n\n")

cat("Figure 3 panels (enlarged labels, base_size 10→14, DPI 300→600):\n")
cat("  Fig3a_trends_v2          — 7 peptides mean±SE trend line\n")
cat("  Fig3b_raincloud_v2       — 7 peptides raincloud distribution\n")
cat("  Fig3c_heatmap_v2         — 7 peptides per-sample z-score heatmap\n")
cat("  Fig3d_pattern_v2         — 11 features JT/quadratic/permutation pattern\n")
cat("  Fig3e_GO_BP_set1_v2      — GO BP dotplot (7 consensus genes)\n")
cat("  Fig3f_KEGG_set1_v2       — KEGG dotplot (7 consensus genes)\n")
cat("  Fig3g_radar_v2           — 6-dimension functional radar\n")
cat("\n")
cat("Clinical plots (★ HC-FIXED):\n")
cat("  Fig_clinical_4groups_FIXED  — 4 clinical trend (HC n=50 INCLUDED)\n")
cat("  Fig_clinical_raincloud_NEW  — 4 clinical raincloud (NEW)\n")
cat("\n")
cat("Supplementary (★ text overlap fixed):\n")
cat("  Fig_GO_BP_set2_FIXED       — GO BP set2 Silver 116 genes\n")
cat("\n")
cat("Change log vs previous Figure3_SCI_Reformat.R:\n")
cat("  [FONT]  base_size 10 → 14 (all ggplots)\n")
cat("  [FONT]  pheatmap fontsize 10 → 14\n")
cat("  [FONT]  radar vlcex 1.1 → 1.4, legend cex 1.0 → 1.2\n")
cat("  [FONT]  DPI 300 → 600\n")
cat("  [FIX-1] HC clinical data included (was missing in Supplement_5 biochem_df)\n")
cat("  [FIX-2] GO BP set2 labels: str_wrap(width=38) + height 8→12 in\n")
cat("  [NEW-1] Clinical raincloud plot added\n")
cat("  [ARCH]  No .RData dependency — all data from CSV/Excel source files\n")
cat("\n")
cat("  Assemble panels in PowerPoint / Illustrator / Inkscape.\n")
cat("============================================================\n")

