# =============================================================================
# 10_revision_prepare_participants.R
# Builds the de-identified participant table used by all revision analyses.
# Source files (restricted, individual-level; not distributed):
#   data/raw/biochem_cbc.xlsx        haematology / biochemistry, one row per participant
#   data/raw/case_information.xlsx   clinical case sheet of the 50 COPD patients
#   data/raw/sample_sheet.xlsx       PhIP-Seq sample sheet (two plates, biobank registration dates)
#   data/raw/Supplementary Table 1 (original).xlsx   GOLD grade used in the manuscript
# Outputs:
#   data/derived/participants.csv, data/derived/clinical32.csv
#   results_revision/cohort_summary.csv (aggregate counts quoted in the manuscript)
# No names, hospital numbers or dates are written to the derived files.
# =============================================================================
suppressMessages({library(readxl); library(data.table)})
source(file.path("scripts", "00_revision_common.R"))
make_dir(DIR_DERIVED); make_dir(DIR_REV)
## The source spreadsheets are in Chinese; the keywords below are matched as UTF-8 text.
if (!isTRUE(l10n_info()[["UTF-8"]])) stop("Run this script in a UTF-8 locale (default in R >= 4.2 on Windows 10 or later; on Linux or macOS set LC_ALL to a UTF-8 locale).")

## ---- 1. haematology / biochemistry table: defines the participant order ----
b <- as.data.frame(read_excel(need_file(file.path(DIR_RAW, "biochem_cbc.xlsx")), .name_repair = "minimal"))
grp <- as.character(b[[1]]); for (i in seq_along(grp)) if (is.na(grp[i]) && i > 1) grp[i] <- grp[i - 1]   # merged group cells
d <- data.frame(SampleID = as.character(b[[2]]), stringsAsFactors = FALSE)
stopifnot(nrow(d) == 100, !anyDuplicated(d$SampleID))
is_copd <- grepl("COPD", grp)
d$Group    <- ifelse(is_copd, "COPD", "HC")
d$Disease  <- as.integer(is_copd)
d$Sex_male <- as.integer(as.character(b[[3]]) == "男")            # "male" in the source table
d$Age      <- as.numeric(b[[4]])
hc_smoker  <- !is_copd & !grepl("不", grp)                         # HC group label without the negation character = smokers
d$Smoking  <- ifelse(is_copd, NA_integer_, as.integer(hc_smoker))

## 32 analytes (columns 5-39 hold 35 analytes; total protein, A/G ratio and albumin are not part of the 32)
clin_names <- c("TBil", "BUN", "TG", "ALT", "Glucose", "Creatinine", "AST", "TC", "TP", "AGRatio", "Albumin",
                "WBC", "RBC", "MCV", "MCH", "MCHC", "HCT", "Hb", "PLT", "Mono_pct", "Mono_abs", "RDW_SD", "RDW_CV",
                "Lymph_pct", "Lymph_abs", "MPV", "Baso_pct", "Baso_abs", "Eos_pct", "Eos_abs", "PDW", "PCT",
                "Neut_pct", "Neut_abs", "PLCR")
C <- as.data.frame(b[, 5:39]); names(C) <- clin_names
C <- as.data.frame(lapply(C, function(x) suppressWarnings(as.numeric(as.character(x)))))
C32 <- C[, setdiff(clin_names, c("TP", "AGRatio", "Albumin"))]
stopifnot(ncol(C32) == 32)

## ---- 2. clinical case sheet (COPD patients) --------------------------------
ci <- as.data.frame(read_excel(need_file(file.path(DIR_RAW, "case_information.xlsx")), .name_repair = "minimal"))
ci <- ci[!is.na(suppressWarnings(as.numeric(ci[[1]]))), ]
stopifnot(nrow(ci) == 50)
m <- match(d$SampleID, as.character(as.numeric(ci[[1]])))            # case-sheet number = PhIP-Seq sample number
stopifnot(all(!is.na(m[is_copd])), all(is.na(m[!is_copd])))
txt <- function(k) trimws(as.character(ci[[k]]))[m]
num <- function(v) suppressWarnings(as.numeric(gsub("[^0-9.]", "", as.character(v))))
smk_txt <- txt(7)
d$Smoking[is_copd] <- as.integer(!(smk_txt[is_copd] %in% c("不吸烟", "无吸烟史", "无")))
d$AECOPD <- ifelse(is_copd, as.integer(txt(13) == "是"), NA_integer_)
idx_raw <- txt(8)
d$Smoking_index_recorded <- ifelse(is_copd, idx_raw, NA)             # as recorded (may contain ">" or be missing)
d$Smoking_index <- ifelse(is_copd, ifelse(d$Smoking == 0, 0, num(idx_raw)), NA)
d$Pathogen_detected <- ifelse(is_copd, as.integer(!(txt(14) %in% c("无", "-", "", NA))), NA_integer_)
d$CRP <- ifelse(is_copd, num(ci[[36]][m]), NA)
tx <- as.character(ci[[37]])[m]                                       # free-text treatment record
d$Systemic_steroid <- ifelse(is_copd, as.integer(grepl("甲泼尼龙|甲强龙|泼尼松|地塞米松|氢化可的松", tx)), NA_integer_)
d$Inhaled_steroid  <- ifelse(is_copd, as.integer(grepl("布地奈德|布地格福|氟替卡松|倍氯米松|信必可|舒利迭|全再乐", tx)), NA_integer_)
## spirometry: post-bronchodilator FEV1/FVC (numeric column) and FEV1 % predicted (parsed from the free-text report)
d$FEV1_FVC <- ifelse(is_copd, as.numeric(ci[[16]])[m], NA)
pft <- gsub("\\s+", "", as.character(ci[[15]]))
pats <- c("FEV1%pred[为]?([0-9.]+)%", "FEV1/预计值([0-9.]+)[%％]", "FEV1占预计值的?([0-9.]+)%", "FEV1%预计值为([0-9.]+)%",
          "FEV1为预计值的([0-9.]+)%", "FEV1[：:]?[0-9.]+L[（(]([0-9.]+)%[）)]", "FEV1占预计值的([0-9.]+)%")
fev <- rep(NA_real_, length(pft))
for (p in pats) {
  mm <- regmatches(pft, regexec(p, pft)); v <- sapply(mm, function(x) if (length(x) > 1) as.numeric(x[2]) else NA)
  fev[is.na(fev)] <- v[is.na(fev)]
}
d$FEV1_pct_pred <- ifelse(is_copd, fev[m], NA)

## ---- 3. GOLD grade and severity group as used in the manuscript ------------
s1 <- as.data.frame(suppressMessages(read_excel(need_file(file.path(DIR_RAW, "Supplementary Table 1 (original).xlsx")))))
s1 <- s1[!is.na(s1$Disease), ]; stopifnot(nrow(s1) == 100)
k <- match(d$SampleID, as.character(s1$ID)); stopifnot(!anyNA(k))
stopifnot(all(s1$Age[k] == d$Age), all((s1$Sex[k] == "Male") == (d$Sex_male == 1)), all((s1$Disease[k] == "COPD") == is_copd))
d$GOLD_grade <- suppressWarnings(as.integer(s1[["GOLD Grade"]][k]))
d$Severity <- ifelse(!is_copd, "HC", ifelse(d$GOLD_grade == 1, "Mild", ifelse(d$GOLD_grade == 2, "Moderate", "Severe")))
d$GOLD_from_FEV1 <- as.integer(as.character(cut(d$FEV1_pct_pred, c(-Inf, 30, 50, 80, Inf), right = FALSE, labels = c(4, 3, 2, 1))))

## ---- 4. plate and collection period from the sample sheet ------------------
f <- need_file(file.path(DIR_RAW, "sample_sheet.xlsx")); ss <- data.frame()
sheets <- excel_sheets(f); stopifnot(length(sheets) == 2)
for (j in seq_along(sheets)) {
  s <- as.data.frame(read_excel(f, sheet = sheets[j], .name_repair = "minimal"))
  ss <- rbind(ss, data.frame(plate = j, id = as.character(s[[2]]), date_raw = as.character(s[[6]])))
}
stopifnot(nrow(ss) == 100, !anyDuplicated(ss$id), all(ss$id %in% d$SampleID))
parse_date <- function(x) {
  x <- trimws(x); out <- as.Date(rep(NA, length(x)))
  for (i in seq_along(x)) {
    v <- x[i]; if (is.na(v)) next
    if (grepl("^[0-9]{8}$", v)) { out[i] <- as.Date(v, "%Y%m%d")
    } else if (grepl("^[0-9]{5}$", v)) { out[i] <- as.Date(as.numeric(v), origin = "1899-12-30")
    } else { p <- as.integer(strsplit(v, "[./-]")[[1]]); if (length(p) == 3) { if (p[1] < 100) p[1] <- 2000 + p[1]; out[i] <- as.Date(sprintf("%04d-%02d-%02d", p[1], p[2], p[3])) } }
  }
  out
}
ss$date <- parse_date(ss$date_raw); stopifnot(!anyNA(ss$date))
ms <- match(d$SampleID, ss$id)
d$Plate <- ss$plate[ms]
reg_date <- ss$date[ms]                                               # used for the aggregate summary only; not written out

## ---- 5. write derived inputs ------------------------------------------------
fwrite(d, file.path(DIR_DERIVED, "participants.csv"), na = "NA")
fwrite(cbind(SampleID = d$SampleID, C32), file.path(DIR_DERIVED, "clinical32.csv"), na = "NA")

## ---- 6. aggregate cohort facts quoted in the manuscript --------------------
co <- d$Disease == 1; hc <- !co
miss <- colSums(is.na(C32)); miss <- miss[miss > 0]
agree <- d$GOLD_from_FEV1[co] == d$GOLD_grade[co]
sm <- data.frame(Item = character(), Value = character())
add <- function(i, v) sm[nrow(sm) + 1, ] <<- list(i, as.character(v))
add("Age COPD, mean (SD), range", sprintf("%.1f (%.1f), %g-%g", mean(d$Age[co]), sd(d$Age[co]), min(d$Age[co]), max(d$Age[co])))
add("Age HC, mean (SD), range", sprintf("%.1f (%.1f), %g-%g", mean(d$Age[hc]), sd(d$Age[hc]), min(d$Age[hc]), max(d$Age[hc])))
add("Male, COPD / HC", sprintf("%d / %d; chi-square p = %.3f", sum(d$Sex_male[co]), sum(d$Sex_male[hc]), chisq.test(table(d$Disease, d$Sex_male))$p.value))
add("Ever-smokers, COPD / HC", sprintf("%d / %d", sum(d$Smoking[co]), sum(d$Smoking[hc])))
add("Severity groups (Mild / Moderate / Severe)", paste(table(factor(d$Severity[co], c("Mild", "Moderate", "Severe"))), collapse = " / "))
add("GOLD grade 1 / 2 / 3 / 4", paste(table(d$GOLD_grade[co]), collapse = " / "))
add("Sampled during acute exacerbation / stable", sprintf("%d / %d", sum(d$AECOPD[co] == 1), sum(d$AECOPD[co] == 0)))
add("Smoking index recorded (numeric) among smoking patients", sprintf("%d of %d", sum(!is.na(d$Smoking_index[co & d$Smoking == 1])), sum(co & d$Smoking == 1)))
add("Smoking patients with smoking index < 400 cigarette-years", sum(d$Smoking_index[co & d$Smoking == 1] < 400, na.rm = TRUE))
add("Smoking HC younger than 30 years", sum(d$Age[hc & d$Smoking == 1] < 30))
add("FEV1 % predicted retrievable", sprintf("%d of 50", sum(!is.na(d$FEV1_pct_pred[co]))))
add("Recorded grade equals grade from FEV1 % predicted / differs by one grade", sprintf("%d / %d", sum(agree, na.rm = TRUE), sum(abs(d$GOLD_from_FEV1[co] - d$GOLD_grade[co]) == 1, na.rm = TRUE)))
add("Patients with post-bronchodilator FEV1/FVC >= 0.70 (sample IDs)", paste(d$SampleID[co & d$FEV1_FVC >= 0.70], collapse = ", "))
add("Age by severity group, mean (SD)", paste(sapply(c("Mild", "Moderate", "Severe"), function(s) sprintf("%s %.1f (%.1f)", s, mean(d$Age[d$Severity == s]), sd(d$Age[d$Severity == s]))), collapse = "; "))
sv <- factor(d$Severity[co], c("Mild", "Moderate", "Severe"))
add("Across severity groups: age Kruskal-Wallis p; sex Fisher p; smoking Fisher p", sprintf("%.3f; %.2f; %.2f", kruskal.test(d$Age[co] ~ sv)$p.value, fisher.test(table(sv, d$Sex_male[co]))$p.value, fisher.test(table(sv, d$Smoking[co]))$p.value))
add("Plate 1: COPD / HC; plate 2: COPD / HC", paste(sprintf("%d / %d", table(d$Plate, d$Disease)[, "1"], table(d$Plate, d$Disease)[, "0"]), collapse = "; "))
add("Registration (collection) period, HC", paste(format(range(reg_date[hc]), "%Y-%m"), collapse = " to "))
add("Registration (collection) period, COPD", paste(format(range(reg_date[co]), "%Y-%m"), collapse = " to "))
add("COPD samples registered in 2021 / 2022 / 2023", paste(table(format(reg_date[co], "%Y")), collapse = " / "))
add("Missing analyte values (of 3,200)", sprintf("%d (COPD %d, HC %d)", sum(is.na(C32)), sum(is.na(C32[co, ])), sum(is.na(C32[hc, ]))))
add("Missing values by analyte", paste(sprintf("%s %d", names(miss), miss), collapse = "; "))
add("Treatment record mentions systemic / inhaled corticosteroid (keyword search)", sprintf("%d / %d", sum(d$Systemic_steroid[co]), sum(d$Inhaled_steroid[co])))
add("Pathogen detected", sum(d$Pathogen_detected[co]))
write_table(sm, "cohort_summary")
print(sm, row.names = FALSE, right = FALSE)
