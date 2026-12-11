# =============================================================================
# 11_revision_prepare_ef.R
# Derives the EF inputs of the revision analyses from the full enrichment-fold
# matrix delivered by the sequencing provider (646,540 peptides x 100 samples;
# negative peptides carry EF = 1).
# Source (restricted): data/raw/EF_positive.csv, data/raw/QC_result.csv
# Outputs: data/derived/EF_superset_pos4.csv   peptides positive in >= 4 of 100 samples
#          data/derived/EF_known_antigens.csv  all library peptides of eight reported COPD autoantigens
#          data/derived/read_totals.csv        total reads per sample
#          data/derived/positive_peptides_per_sample.csv
#          results_revision/library_summary.csv
# Run after 10_revision_prepare_participants.R (group labels are needed for the
# comparison of positive peptide counts).
# =============================================================================
suppressMessages(library(data.table))
source(file.path("scripts", "00_revision_common.R"))
make_dir(DIR_DERIVED)
ef <- fread(need_file(file.path(DIR_RAW, "EF_positive.csv")), header = TRUE, check.names = FALSE)
ids <- as.character(1:100); stopifnot(all(ids %in% names(ef)))
X <- as.matrix(ef[, ids, with = FALSE]); stopifnot(!anyNA(X), min(X) >= 1)
npos <- rowSums(X > 1)
fwrite(ef[npos >= 4], file.path(DIR_DERIVED, "EF_superset_pos4.csv"))
KNOWN <- c("ELN", "KRT18", "KRT19", "LTF", "HSPA5", "CRYAB", "BPI", "ACAN")
fwrite(ef[GeneName %in% KNOWN], file.path(DIR_DERIVED, "EF_known_antigens.csv"))
qc <- fread(need_file(file.path(DIR_RAW, "QC_result.csv")))
fwrite(data.table(SampleID = as.character(qc$sample), total_reads = qc$total_count), file.path(DIR_DERIVED, "read_totals.csv"))
pos_per_sample <- colSums(X > 1)
d <- load_participants(); stopifnot(setequal(d$SampleID, names(pos_per_sample))); pos_per_sample <- pos_per_sample[d$SampleID]
fwrite(data.table(SampleID = d$SampleID, Group = d$Group, Positive_peptides = as.integer(pos_per_sample)), file.path(DIR_DERIVED, "positive_peptides_per_sample.csv"))
med <- function(x) sprintf("%g (%g-%g)", median(x), min(x), max(x))
co <- d$Disease == 1
write_table(data.frame(Item = c("Peptides in the library", "Peptides positive in at least one sample", "Peptides positive in >= 4 of 100 samples",
                                "Positive peptides per sample, median (range)", "Positive peptides per sample, COPD, median (range)",
                                "Positive peptides per sample, HC, median (range)", "Positive peptides per sample, COPD vs HC, Wilcoxon rank-sum p",
                                "Samples with fewer than 750,000 reads"),
                       Value = c(nrow(ef), sum(npos >= 1), sum(npos >= 4), med(pos_per_sample), med(pos_per_sample[co]), med(pos_per_sample[!co]),
                                 sprintf("%.2f", wilcox.test(pos_per_sample[co], pos_per_sample[!co])$p.value), sum(qc$total_count < 750000))),
            "library_summary")
