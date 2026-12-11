# =============================================================================
# 17_revision_severity_nested_classification.R
# Three-class severity classification (Mild / Moderate / Severe) within COPD with
# fully nested resampling (Reviewer 1 comment 4, Reviewer 2 comment 3).
# Multinomial elastic net (alpha = 0.5); stratified 5-fold cross-validation repeated
# 20 times; positivity filter (>= 4 positive training patients), median imputation,
# standardisation and lambda tuning inside the training folds; label-permutation
# test (200 permutations) for the balanced accuracy.
# Outputs: results_revision/S10d_nested_severity.csv, S10f_confusion.csv
# Runtime: about 25 minutes.
# =============================================================================
suppressMessages({library(data.table); library(glmnet); library(caret)})
source(file.path("scripts", "00_revision_common.R"))
d <- load_participants(); cop <- d$Disease == 1; ic <- which(cop)
sup <- load_ef_superset(d); Ls <- sup$L; Bs <- sup$B
C <- load_clinical32(d)
sev <- factor(d$Severity[cop], levels = c("Mild", "Moderate", "Severe")); n <- 50
Lc <- Ls[, ic]; Bc <- Bs[, ic]; Cc <- C[ic, ]; cov <- cbind(Age = d$Age[ic], Sex = d$Sex_male[ic], Smk = d$Smoking[ic])
bacc <- function(y, p) mean(sapply(levels(y), function(l) mean(p[y == l] == l)))
prep <- function(M, tr, te) {
  A <- M[tr, , drop = FALSE]; Bm <- M[te, , drop = FALSE]
  for (j in seq_len(ncol(M))) { m <- median(A[, j], na.rm = TRUE); A[is.na(A[, j]), j] <- m; Bm[is.na(Bm[, j]), j] <- m }
  mu <- colMeans(A); s <- apply(A, 2, sd); s[s == 0] <- 1
  list(tr = sweep(sweep(A, 2, mu), 2, s, "/"), te = sweep(sweep(Bm, 2, mu), 2, s, "/"))
}
feat <- function(set, tr, te) {
  if (set == "cov") return(prep(cov, tr, te))
  cl <- prep(Cc, tr, te); if (set == "clin") return(cl)
  keep <- rowSums(Bc[, tr]) >= 4 & rowSums(Bc[, tr]) <= length(tr) - 1
  pe <- list(tr = t(Lc[keep, tr]), te = t(Lc[keep, te])); if (set == "pep") return(pe)
  list(tr = cbind(cl$tr, pe$tr), te = cbind(cl$te, pe$te))
}
cvpred <- function(y, set) {
  folds <- createFolds(y, k = 5); pr <- factor(rep(NA, n), levels = levels(y))
  for (te in folds) {
    tr <- setdiff(1:n, te); X <- feat(set, tr, te); ytr <- y[tr]; fid <- integer(length(tr))
    for (l in levels(y)) fid[ytr == l] <- sample(rep(1:4, length.out = sum(ytr == l)))
    pr[te] <- tryCatch({
      f <- cv.glmnet(X$tr, ytr, family = "multinomial", alpha = 0.5, foldid = fid, type.measure = "deviance")
      as.character(predict(f, X$te, s = "lambda.min", type = "class"))
    }, error = function(e) names(which.max(table(ytr))))
  }
  pr
}
set.seed(42)
sets <- c(cov = "Age, sex, smoking", clin = "Clinical indices (32)", pep = "Peptides (positivity filter and selection within training folds)", comb = "Peptides + clinical indices")
G <- list(); CM <- list(); t0 <- Sys.time()
for (s in names(sets)) {
  ba <- c(); acc <- c(); cm <- matrix(0, 3, 3, dimnames = list(levels(sev), levels(sev)))
  for (r in 1:20) { p <- cvpred(sev, s); ba <- c(ba, bacc(sev, p)); acc <- c(acc, mean(p == sev)); cm <- cm + table(sev, p) }
  nul <- replicate(200, { ys <- sample(sev); bacc(ys, cvpred(ys, s)) })
  G[[s]] <- c(bacc_mean = mean(ba), bacc_lo = unname(quantile(ba, .025)), bacc_hi = unname(quantile(ba, .975)), acc_mean = mean(acc),
              null_mean = mean(nul), perm_p = (sum(nul >= mean(ba)) + 1) / 201)
  CM[[s]] <- cm / 20
  cat(sprintf("%s done (%.1f min): %s\n", s, as.numeric(difftime(Sys.time(), t0, units = "mins")), paste(names(G[[s]]), round(G[[s]], 3), collapse = " ")))
}
g <- function(k) sapply(G, `[`, k)
S10d <- data.frame(Feature_set = unname(sets), Balanced_accuracy_mean = round(g("bacc_mean"), 3),
  Balanced_accuracy_2.5_to_97.5_percentile = sprintf("%.3f–%.3f", g("bacc_lo"), g("bacc_hi")), Accuracy_mean = round(g("acc_mean"), 3),
  Permutation_null_mean = round(g("null_mean"), 3), Permutation_p = signif(g("perm_p"), 2))
S10f <- do.call(rbind, lapply(names(sets), function(k) { m <- CM[[k]]
  data.frame(Feature_set = sets[[k]], True_class = rownames(m), `Predicted Mild (mean n)` = round(m[, 1], 2), `Predicted Moderate (mean n)` = round(m[, 2], 2),
             `Predicted Severe (mean n)` = round(m[, 3], 2), `n in class` = round(rowSums(m)), `Sensitivity (recall)` = round(diag(m) / rowSums(m), 3), check.names = FALSE) }))
write_table(S10d, "S10d_nested_severity"); write_table(S10f, "S10f_confusion")
print(S10d, row.names = FALSE); print(S10f, row.names = FALSE)
