# =============================================================================
# 00_revision_common.R
# Shared paths and helpers for the revision analyses (scripts 10-20).
# Run every script from the repository root, for example:
#     Rscript scripts/12_revision_differential_fdr_tiers.R
# Inputs that contain individual-level data (data/raw, data/derived) are not
# distributed with the repository (see README, "Data availability").
# =============================================================================
DIR_RAW     <- file.path("data", "raw")        # restricted source files
DIR_DERIVED <- file.path("data", "derived")    # de-identified analysis inputs written by scripts 10-11
DIR_ORIG    <- "results"                       # aggregate outputs of the original pipeline (scripts 1-9)
DIR_REV     <- "results_revision"              # outputs of the revision analyses

make_dir <- function(p) {
  if (!dir.exists(p)) {
    ok <- dir.create(p, recursive = TRUE)
    if (!ok) stop("Cannot create directory: ", normalizePath(p, mustWork = FALSE))
  }
  invisible(p)
}
need_file <- function(p) {
  if (!file.exists(p)) stop("Required input not found: ", normalizePath(p, mustWork = FALSE))
  p
}
write_table <- function(x, name) {
  make_dir(DIR_REV)
  f <- file.path(DIR_REV, paste0(name, ".csv"))
  data.table::fwrite(x, f, na = "NA")
  cat("written:", f, " (", nrow(x), "rows )\n")
}

# ---- participants (100 rows, fixed order used by all resampling) -------------
load_participants <- function() {
  d <- data.table::fread(need_file(file.path(DIR_DERIVED, "participants.csv")), colClasses = c(SampleID = "character"))
  d <- as.data.frame(d)
  stopifnot(nrow(d) == 100, sum(d$Disease == 1) == 50, !anyDuplicated(d$SampleID))
  d
}
# ---- clinical matrix: 32 analytes, missing values kept as NA -----------------
load_clinical32 <- function(d) {
  x <- data.table::fread(need_file(file.path(DIR_DERIVED, "clinical32.csv")), colClasses = c(SampleID = "character"))
  stopifnot(identical(x$SampleID, d$SampleID))
  C <- as.matrix(x[, -1]); rownames(C) <- x$SampleID
  stopifnot(ncol(C) == 32)
  C
}
# ---- EF superset (peptides positive in >= 4 of 100 samples) ------------------
load_ef_superset <- function(d) {
  sup <- data.table::fread(need_file(file.path(DIR_DERIVED, "EF_superset_pos4.csv")), header = TRUE, check.names = FALSE)
  E <- as.matrix(sup[, d$SampleID, with = FALSE]); rownames(E) <- sup$Peptide
  stopifnot(!anyNA(E))
  list(E = E, L = log2(pmax(E, 1)), B = (E > 1) * 1,
       pid = stats::setNames(sup$Peptide_ID, sup$Peptide), gene = stats::setNames(sup$GeneName, sup$Peptide))
}
# ---- analysis set: positive in >= 10% of the samples of at least one group ---
load_ef_analysis_set <- function(d) {
  s <- load_ef_superset(d); co <- d$Disease == 1
  keep <- rowSums(s$B[, co]) >= 5 | rowSums(s$B[, !co]) >= 5
  out <- list(E = s$E[keep, ], L = s$L[keep, ], B = s$B[keep, ], pid = s$pid[keep], gene = s$gene[keep])
  stopifnot(nrow(out$E) == 5592)
  out
}
# identifiers used throughout
PANEL11 <- c("#476496", "#151683", "#633436", "#476500", "#541310", "#340135", "#490659", "#619532", "#291556", "#44421", "#446525")
CONSENSUS7 <- c("#242479", "#374169", "#496428", "#149032", "#224392", "#249866", "#204671")
CONSENSUS7_GENES <- c("CCDC142", "NOA1", "WNK1", "CCT5", "GOLGB1", "TSGA10IP", "CBLB")
TABLE1_16 <- c("#476496", "#476500", "#151683", "#645334", "#490659", "#633436", "#619532", "#151682", "#291556", "#446525",
               "#389820", "#541310", "#340135", "#490662", "#306252", "#4949")
