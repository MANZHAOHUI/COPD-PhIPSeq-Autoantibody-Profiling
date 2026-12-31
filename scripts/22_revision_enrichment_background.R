# =============================================================================
# 22_revision_enrichment_background.R
#   Sensitivity of the enrichment of the COPD-associated gene set (Supplementary Figure 2;
#   Supplementary Tables 4 and 5) to the choice of background (Reviewer 1 comment 8,
#   Reviewer 2 comment 2).
#   S11e GO-BP and S11f KEGG, each term under three references:
#     (1) genome-wide annotation (the analysis shown in Supplementary Figure 2);
#     (2) genes represented by library peptides as the background universe;
#     (3) random gene sets of the same size, drawn in proportion to the number of
#         library peptides per gene (accounts for long proteins contributing more peptides).
#   The script also documents the backgrounds of the seven-gene enrichment (Tables S11c, S11d).
# Inputs : data/raw/EF_positive.csv                       library peptides (Peptide_ID, GeneName)
#          data/raw/Supplementary Table 3.xlsx            the 4,452 peptides flagged in the primary screen
#          data/raw/Supplementary Table 4.xlsx, 5.xlsx    enrichment tables of the manuscript (reproduction check)
#          data/derived/participants.csv, EF_superset_pos4.csv   (scripts 10, 11)
#          results/GO_BP_set1_consensus7.csv, results/KEGG_set1_consensus7.csv   (script 8)
# Network: KEGG pathway annotation is downloaded from rest.kegg.jp by clusterProfiler::enrichKEGG.
# Run from the repository root:  Rscript scripts/22_revision_enrichment_background.R
# =============================================================================
suppressMessages({library(data.table); library(readxl); library(Matrix); library(clusterProfiler); library(org.Hs.eg.db)})
source(file.path("scripts", "00_revision_common.R"))
N_DRAWS <- 100000L; SEED <- 42L; CHUNK <- 500L
cat(R.version.string, "| clusterProfiler", as.character(packageVersion("clusterProfiler")), "| org.Hs.eg.db", as.character(packageVersion("org.Hs.eg.db")),
    "| Matrix", as.character(packageVersion("Matrix")), "| data.table", as.character(packageVersion("data.table")), "\n")
kegg_info <- function() { con <- url("https://rest.kegg.jp/info/pathway"); on.exit(close(con)); trimws(grep("Last update", readLines(con, warn = FALSE), value = TRUE)[1]) }
kegg_release <- paste0("KEGG pathway maps, ", sub("^Last", "last", kegg_info()), "; retrieved ", format(Sys.Date(), "%Y/%m/%d"))
stopifnot(grepl("last update [0-9]{4}/[0-9]{2}/[0-9]{2}", kegg_release)); cat(kegg_release, "\n")

## ---- library and flagged peptides -----------------------------------------------
lib <- fread(need_file(file.path(DIR_RAW, "EF_positive.csv")), header = TRUE, select = c("Peptide_ID", "GeneName"))
s3 <- as.data.table(suppressMessages(read_excel(need_file(file.path(DIR_RAW, "Supplementary Table 3.xlsx")))))[, .(Peptide_ID, GeneName)]
stopifnot(nrow(s3) == 4452, !anyDuplicated(lib$Peptide_ID), all(s3$Peptide_ID %in% lib$Peptide_ID), all(lib[match(s3$Peptide_ID, Peptide_ID), GeneName] == s3$GeneName))
lib[, flagged := Peptide_ID %in% s3$Peptide_ID]
sym <- sort(unique(lib$GeneName)); symIdx <- match(lib$GeneName, sym)
fl_sym <- sort(unique(symIdx[lib$flagged])); npep <- tabulate(symIdx, length(sym))
map_all <- suppressMessages(suppressWarnings(bitr(sym, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)))
lib_ent <- unique(map_all$ENTREZID); fl_ent <- unique(map_all$ENTREZID[map_all$SYMBOL %in% sym[fl_sym]])
is_fl <- seq_along(sym) %in% fl_sym
cat(sprintf("library: %d peptides, %d gene symbols (%d mapped to Entrez); flagged: %d peptides, %d gene symbols (%d mapped)\n",
            nrow(lib), length(sym), uniqueN(map_all$SYMBOL), sum(lib$flagged), length(fl_sym), sum(sym[fl_sym] %in% map_all$SYMBOL)))
pv <- format.pval(wilcox.test(npep[is_fl], npep[!is_fl])$p.value, digits = 2, eps = 2.2e-16)
pv <- if (startsWith(pv, "<")) paste("p <", sub("^<", "", pv)) else paste("p =", pv)
cat(sprintf("library peptides per gene: all genes median %g; genes with a flagged peptide median %g (IQR %g-%g); other genes median %g (IQR %g-%g); Wilcoxon %s\n",
            median(npep), median(npep[is_fl]), quantile(npep[is_fl], .25), quantile(npep[is_fl], .75), median(npep[!is_fl]), quantile(npep[!is_fl], .25), quantile(npep[!is_fl], .75), pv))

## ---- (1) genome-wide and (2) library background ---------------------------------
ego <- function(universe = NULL) enrichGO(fl_ent, universe = universe, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)
ekg <- function(universe = NULL) enrichKEGG(fl_ent, universe = universe, organism = "hsa", pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1)
go_gw <- ego(); go_lib <- ego(lib_ent); kg_gw <- suppressMessages(ekg()); kg_lib <- suppressMessages(ekg(lib_ent))
g1 <- as.data.table(as.data.frame(go_gw)); g2 <- as.data.table(as.data.frame(go_lib)); k1 <- as.data.table(as.data.frame(kg_gw)); k2 <- as.data.table(as.data.frame(kg_lib))
# reproduction of the manuscript tables
t4 <- as.data.table(suppressMessages(read_excel(need_file(file.path(DIR_RAW, "Supplementary Table 4.xlsx")))))[ONTOLOGY == "BP"]
m4 <- merge(t4[, .(ID, Count0 = as.integer(Count), Bg0 = BgRatio, padj0 = as.numeric(p.adjust))], g1[, .(ID, Count, BgRatio, p.adjust)], by = "ID")
stopifnot(nrow(m4) == nrow(t4), all(m4$Count0 == m4$Count), all(m4$Bg0 == m4$BgRatio), max(abs(m4$padj0 - m4$p.adjust)) < 1e-10)
cat(sprintf("Supplementary Table 4 (GO-BP, %d terms) reproduced: identical counts and background ratios; max abs difference of adjusted p %.1e\n", nrow(t4), max(abs(m4$padj0 - m4$p.adjust))))
t5 <- as.data.table(suppressMessages(read_excel(need_file(file.path(DIR_RAW, "Supplementary Table 5.xlsx")))))
cat(sprintf("Supplementary Table 5 (KEGG): GeneRatio %s, BgRatio %s, %d pathways with adjusted p < 0.05; current KEGG release: GeneRatio %s, BgRatio %s, %d pathways with adjusted p < 0.05\n",
            t5$GeneRatio[1], t5$BgRatio[1], sum(as.numeric(t5$p.adjust) < 0.05), k1$GeneRatio[1], k1[ID == t5$ID[1], BgRatio], sum(k1$p.adjust < 0.05)))

## ---- (3) random gene sets matched for the number of library peptides per gene ----
# Each random set holds as many library gene symbols as the flagged set. Genes are drawn without
# replacement with probability proportional to their number of library peptides (successive sampling,
# implemented with exponential keys), i.e. as if library peptides were drawn at random until the
# same number of genes was reached.
ent <- sort(lib_ent)
S2E <- sparseMatrix(i = match(map_all$SYMBOL, sym), j = match(map_all$ENTREZID, ent), x = 1, dims = c(length(sym), length(ent)))
member <- function(gs) { gs <- lapply(gs, function(v) v[v %in% ent]); sparseMatrix(i = match(unlist(gs), ent), j = rep(seq_along(gs), lengths(gs)), x = 1, dims = c(length(ent), length(gs)), dimnames = list(NULL, names(gs))) }
M <- list(GO = member(go_gw@geneSets[g1$ID]), KEGG = member(kg_gw@geneSets[k1$ID]))
term_counts <- function(sets) {
  G <- sparseMatrix(i = rep(seq_along(sets), lengths(sets)), j = unlist(sets), x = 1, dims = c(length(sets), length(sym)))
  E <- G %*% S2E; E@x[] <- 1
  lapply(M, function(m) as.matrix(E %*% m))
}
obs <- lapply(term_counts(list(fl_sym)), function(x) x[1, ])
stopifnot(all(obs$GO[g1$ID] == g1$Count), all(obs$KEGG[k1$ID] == k1$Count))
set.seed(SEED); n_g <- length(fl_sym)
acc <- lapply(M, function(m) list(ge = numeric(ncol(m)), s = numeric(ncol(m)), ss = numeric(ncol(m))))
t0 <- Sys.time()
for (b0 in seq(1L, N_DRAWS, by = CHUNK)) {
  nb <- min(CHUNK, N_DRAWS - b0 + 1L)
  cnt <- term_counts(lapply(seq_len(nb), function(i) order(rexp(length(sym)) / npep)[seq_len(n_g)]))
  for (db in names(M)) { x <- cnt[[db]]; acc[[db]]$ge <- acc[[db]]$ge + colSums(sweep(x, 2, obs[[db]], ">=")); acc[[db]]$s <- acc[[db]]$s + colSums(x); acc[[db]]$ss <- acc[[db]]$ss + colSums(x^2) }
  if ((b0 + nb - 1L) %% 20000L == 0L) cat(sprintf("  %d draws, %.0f s\n", b0 + nb - 1L, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
matched <- lapply(names(M), function(db) { a <- acc[[db]]; mu <- a$s / N_DRAWS
  d <- data.table(ID = colnames(M[[db]]), Expected = mu, SD = sqrt(pmax(a$ss / N_DRAWS - mu^2, 0)), Empirical_p = (a$ge + 1) / (N_DRAWS + 1))
  d[, Empirical_p_adj := p.adjust(Empirical_p, "BH")]; d })
names(matched) <- names(M)

## ---- tables ----------------------------------------------------------------------
build <- function(a, b, mt) {
  x <- merge(a[, .(ID, Description, Genes_in_input = Count, Genome_wide_background_ratio = BgRatio, Genome_wide_fold_enrichment = FoldEnrichment, Genome_wide_p = pvalue, Genome_wide_p_adj = p.adjust)],
             b[, .(ID, Library_background_ratio = BgRatio, Library_fold_enrichment = FoldEnrichment, Library_p = pvalue, Library_p_adj = p.adjust)], by = "ID", all.x = TRUE)
  x <- merge(x, mt[, .(ID, Matched_expected_genes = Expected, Matched_SD = SD, Matched_empirical_p = Empirical_p, Matched_p_adj = Empirical_p_adj)], by = "ID", all.x = TRUE)
  x[, Matched_observed_to_expected := Genes_in_input / Matched_expected_genes]
  setcolorder(x, c(names(x)[1:11], "Matched_expected_genes", "Matched_SD", "Matched_observed_to_expected", "Matched_empirical_p", "Matched_p_adj"))
  x[order(Genome_wide_p)]
}
full <- list(GO = build(g1, g2, matched$GO), KEGG = build(k1, k2, matched$KEGG))
make_dir(DIR_REV)
fwrite(full$GO, file.path(DIR_REV, "enrichment_background_GO_all_terms.csv")); fwrite(full$KEGG, file.path(DIR_REV, "enrichment_background_KEGG_all_pathways.csv"))
fmt <- function(x) x[, .(ID, Description, Genes_in_input,
  `Genome-wide background: background ratio` = Genome_wide_background_ratio, `Genome-wide background: fold enrichment` = round(Genome_wide_fold_enrichment, 2), `Genome-wide background: adjusted p` = signif(Genome_wide_p_adj, 3),
  `Library genes as background: background ratio` = Library_background_ratio, `Library genes as background: fold enrichment` = round(Library_fold_enrichment, 2), `Library genes as background: adjusted p` = signif(Library_p_adj, 3),
  `Peptide-number-matched random gene sets: expected genes` = round(Matched_expected_genes, 1), `Peptide-number-matched random gene sets: observed/expected` = round(Matched_observed_to_expected, 2),
  `Peptide-number-matched random gene sets: empirical p` = signif(Matched_empirical_p, 3), `Peptide-number-matched random gene sets: adjusted p` = signif(Matched_p_adj, 3))]
gw_sig <- function(x) x[Genome_wide_p_adj < 0.05]      # the terms reported as significant in the genome-wide analysis
write_table(fmt(gw_sig(full$GO)), "S11e_enrichment_background_GO")
write_table(fmt(gw_sig(full$KEGG)), "S11f_enrichment_background_KEGG")

## ---- summary of the numbers quoted in the manuscript -------------------------------
cnt <- function(x, lib_tab) { s <- x[Genome_wide_p_adj < 0.05]
  c(nrow(x), nrow(s), sum(s$Library_p_adj < 0.05, na.rm = TRUE), sum(is.na(s$Library_p_adj)), sum(lib_tab$p.adjust < 0.05), sum(s$Matched_p_adj < 0.05), sum(s$Matched_empirical_p < 0.05),
    sum(x$Matched_p_adj < 0.05), sum(x$Matched_empirical_p < 0.05), round(100 * mean(x$Matched_empirical_p < 0.05), 1), signif(min(x$Matched_p_adj), 2)) }
lab <- c("tested with the genome-wide background", "adjusted p < 0.05 with the genome-wide background", "of these, adjusted p < 0.05 with the library background", "of these, not tested with the library background",
         "adjusted p < 0.05 among all tested with the library background", "genome-wide significant, adjusted p < 0.05 against matched random gene sets", "genome-wide significant, unadjusted empirical p < 0.05 against matched random gene sets",
         "all tested, adjusted p < 0.05 against matched random gene sets", "all tested, unadjusted empirical p < 0.05 against matched random gene sets", "all tested, unadjusted empirical p < 0.05 (%)", "smallest adjusted p against matched random gene sets")
S <- rbind(
  data.table(Item = c("Library peptides", "Library gene symbols", "Library gene symbols mapped to Entrez", "Flagged peptides", "Flagged gene symbols", "Flagged gene symbols mapped to Entrez",
                      "Library peptides per gene, genes with a flagged peptide (median)", "Library peptides per gene, other genes (median)", "Random gene sets", "Seed", "KEGG release"),
             Value = c(nrow(lib), length(sym), uniqueN(map_all$SYMBOL), sum(lib$flagged), length(fl_sym), sum(sym[fl_sym] %in% map_all$SYMBOL), median(npep[is_fl]), median(npep[!is_fl]), N_DRAWS, SEED, kegg_release)),
  data.table(Item = paste("GO-BP terms:", lab), Value = as.character(cnt(full$GO, g2))),
  data.table(Item = paste("KEGG pathways:", lab), Value = as.character(cnt(full$KEGG, k2))))
write_table(S, "enrichment_background_summary")
for (i in seq_len(nrow(S))) cat(sprintf("  %-110s %s\n", S$Item[i], S$Value[i]))
show <- function(x, ids) print(x[ID %in% ids, .(ID, Description = substr(Description, 1, 48), Genes_in_input, gw_FE = round(Genome_wide_fold_enrichment, 2), gw_padj = signif(Genome_wide_p_adj, 2), lib_FE = round(Library_fold_enrichment, 2),
                                                 lib_padj = signif(Library_p_adj, 2), expected = round(Matched_expected_genes, 1), obs_exp = round(Matched_observed_to_expected, 2), emp_p = signif(Matched_empirical_p, 2), emp_padj = signif(Matched_p_adj, 2))])
cat("\nTerms named in the manuscript:\n")
show(full$GO, c("GO:0051056", "GO:0007015", "GO:0007264", "GO:1902903", "GO:0045197", "GO:0007269", "GO:0099643"))
show(full$KEGG, c("hsa04820", "hsa04814", "hsa00310", "hsa03430", "hsa04974"))
cat("\nThe five GO-BP terms and KEGG pathways with the smallest empirical p against the matched random gene sets:\n")
show(full$GO, full$GO[order(Matched_empirical_p)][1:5, ID]); show(full$KEGG, full$KEGG[order(Matched_empirical_p)][1:5, ID])
cat("\nKEGG pathways with adjusted p < 0.05 with the library background:", paste(full$KEGG[Library_p_adj < 0.05, Description], collapse = "; "), "\n")

## ---- backgrounds of the seven-gene enrichment (Tables S11c, S11d) -------------------
e7 <- map_all$ENTREZID[match(CONSENSUS7_GENES, map_all$SYMBOL)]; stopifnot(!anyNA(e7))
g7 <- fread(need_file(file.path(DIR_ORIG, "GO_BP_set1_consensus7.csv"))); k7 <- fread(need_file(file.path(DIR_ORIG, "KEGG_set1_consensus7.csv")), colClasses = c(geneID = "character"))
go7 <- as.data.table(as.data.frame(enrichGO(e7, universe = lib_ent, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.10, qvalueCutoff = 0.20, readable = TRUE)))
mm <- merge(g7[, .(ID, Bg0 = BgRatio, padj0 = p.adjust)], go7[, .(ID, BgRatio, p.adjust)], by = "ID")
stopifnot(nrow(go7) == nrow(g7), nrow(mm) == nrow(g7), all(mm$Bg0 == mm$BgRatio), max(abs(mm$padj0 - mm$p.adjust)) < 1e-10)
cat(sprintf("\nSeven genes, GO-BP: the original output (%d terms, background %s) is reproduced exactly with the genes of all library peptides as background\n", nrow(g7), sub(".*/", "", g7$BgRatio[1])))
d <- load_participants(); sup <- load_ef_superset(d)
sev_genes <- unique(sup$gene[rowSums(sup$B[, d$Disease == 1]) >= 5])
u_sev <- unique(map_all$ENTREZID[map_all$SYMBOL %in% sev_genes])
k7run <- function(u) as.data.table(as.data.frame(suppressMessages(enrichKEGG(e7, universe = u, organism = "hsa", pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1))))
ka <- k7run(u_sev); kb <- k7run(lib_ent)
K7 <- merge(merge(k7[, .(ID, Description, Original_background_ratio = BgRatio, Original_p_adj = signif(p.adjust, 3))],
                  ka[, .(ID, Severity_set_background_ratio = BgRatio, Severity_set_p_adj = signif(p.adjust, 3))], by = "ID", all = TRUE),
            kb[, .(ID, Library_background_ratio = BgRatio, Library_p_adj = signif(p.adjust, 3), Gene = geneID)], by = "ID", all = TRUE)
print(K7)
stopifnot(nrow(K7) == nrow(k7), all(sub("/.*", "", K7$Original_background_ratio) == sub("/.*", "", K7$Severity_set_background_ratio)))
cat(sprintf("Seven genes, KEGG: peptides positive in >= 5 of the 50 patients: %d peptides, %d genes; pathway sizes identical to the original output for all %d pathways; background %s (original output) vs %s (current KEGG release)\n",
            sum(rowSums(sup$B[, d$Disease == 1]) >= 5), length(sev_genes), nrow(k7), sub(".*/", "", k7$BgRatio[1]), sub(".*/", "", ka$BgRatio[1])))
cat(sprintf("Seven genes, KEGG adjusted p: original output %s; severity-set background, current release %s; library background, current release %s\n",
            paste(signif(range(k7$p.adjust), 3), collapse = "-"), paste(signif(range(ka$p.adjust), 3), collapse = "-"), paste(signif(range(kb$p.adjust), 3), collapse = "-")))
write_table(K7, "enrichment_background_seven_genes_KEGG")
# the same seven genes with the two backgrounds exchanged
go7run <- function(u) as.data.table(as.data.frame(enrichGO(e7, universe = u, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)))
ga <- go7run(lib_ent); gb <- go7run(u_sev)
row7 <- function(analysis, background, r) data.table(Analysis = analysis, Background = background, Background_genes_annotated = as.integer(sub(".*/", "", r$BgRatio[1])), Input_genes_annotated = as.integer(sub(".*/", "", r$GeneRatio[1])),
  Terms_tested = nrow(r), Terms_with_p_adj_below_0.05 = sum(r$p.adjust < 0.05), Smallest_p_adj = signif(min(r$p.adjust), 3), Largest_p_adj_of_the_terms_reported = NA_real_)
G7 <- rbind(row7("GO-BP", "Genes of all library peptides (analysis reported in the manuscript)", ga), row7("GO-BP", "Genes of the peptides retained in the severity analysis", gb),
            row7("KEGG", "Genes of the peptides retained in the severity analysis (background of the analysis reported in the manuscript; current KEGG annotation)", ka), row7("KEGG", "Genes of all library peptides (current KEGG annotation)", kb))
G7$Largest_p_adj_of_the_terms_reported <- c(NA, NA, signif(max(ka[ID %in% k7$ID, p.adjust]), 3), signif(max(kb[ID %in% k7$ID, p.adjust]), 3))
stopifnot(G7$Terms_with_p_adj_below_0.05[1] == sum(g7$p.adjust < 0.05))
write_table(G7, "enrichment_background_seven_genes")
print(G7)
