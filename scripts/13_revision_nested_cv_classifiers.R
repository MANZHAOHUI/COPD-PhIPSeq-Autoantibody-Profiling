# =============================================================================
# 13_revision_nested_cv_classifiers.R
# COPD-versus-HC classifiers with fully nested cross-validation
# (Reviewer 1 comment 3, Reviewer 2 comment 3, Reviewer 3 comment 2).
#
# Every data-dependent step of the original pipeline (scripts 1-2) is repeated
# inside each outer training fold; the held-out fold is used for prediction only:
#   positivity filter (>= 10% positive in either group) -> Wilcoxon + Fisher (BH)
#   -> Gold/Silver/Bronze candidates -> top-6 + WGCNA hubs + mRMR(20) panel
#   -> n_support (3 x top-6 + LASSO non-zero + SHAP > 0 + Gold/Silver + COPD positivity >= 20%) >= 2
#   -> LASSO (cv.glmnet, lambda.min).
# Clinical indices: median imputation and standardisation from the training fold only.
# A sensitivity analysis uses only peptides that are FDR-significant within the
# training fold (Reviewer 1 comment 8).
# Outputs: results_revision/S6a_nested_cv.csv, S6b_panel_stability.csv, S6c_details.csv,
#          nested_cv_fold_auc.csv
# Runtime: about 20 minutes on two cores.
# =============================================================================
suppressMessages({library(glmnet); library(caret); library(pROC); library(xgboost)
  library(SHAPforxgboost); library(WGCNA); library(mRMRe); library(data.table)})
options(stringsAsFactors = FALSE); disableWGCNAThreads()
source(file.path("scripts", "00_revision_common.R"))
d <- load_participants(); y <- d$Disease
sup <- load_ef_superset(d); Esup <- sup$E; Lsup <- sup$L; Bsup <- sup$B
C <- load_clinical32(d)
p11 <- names(sup$pid)[match(PANEL11, sup$pid)]; stopifnot(!anyNA(p11))   # original 11-peptide panel (peptide sequences)

fit_lasso <- function(Xtr, ytr, Xte, nf = 5) {
  f <- cv.glmnet(Xtr, ytr, family = "binomial", alpha = 1, nfolds = nf)
  as.numeric(predict(f, Xte, s = "lambda.min", type = "response"))
}
prep_clin <- function(tr, te) {           # median imputation + z-score, parameters from the training fold only
  Ct <- C[tr, , drop = FALSE]; Ce <- C[te, , drop = FALSE]
  for (j in seq_len(ncol(C))) { med <- median(Ct[, j], na.rm = TRUE); Ct[is.na(Ct[, j]), j] <- med; Ce[is.na(Ce[, j]), j] <- med }
  mu <- colMeans(Ct); s <- apply(Ct, 2, sd); s[s == 0] <- 1
  list(tr = sweep(sweep(Ct, 2, mu), 2, s, "/"), te = sweep(sweep(Ce, 2, mu), 2, s, "/"))
}
xgb_params <- list(objective = "binary:logistic", eval_metric = "auc", max_depth = 3, eta = 0.1,
                   subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 3)

select_panel <- function(tr) {
  ytr <- y[tr]; ci <- ytr == 1; hi <- ytr == 0
  Etr <- Esup[, tr]; Btr <- Bsup[, tr]; Ltr <- Lsup[, tr]
  thr_c <- ceiling(0.10 * sum(ci)); thr_h <- ceiling(0.10 * sum(hi))
  keep <- rowSums(Btr[, ci]) >= thr_c | rowSums(Btr[, hi]) >= thr_h
  Etr <- Etr[keep, ]; Btr <- Btr[keep, ]; Ltr <- Ltr[keep, ]
  wp <- apply(Etr, 1, function(x) wilcox.test(x[ci], x[hi], exact = FALSE)$p.value)
  nc1 <- rowSums(Btr[, ci]); nh1 <- rowSums(Btr[, hi]); nc <- sum(ci); nh <- sum(hi)
  fr <- t(mapply(function(a, b) { f <- fisher.test(matrix(c(a, nc - a, b, nh - b), 2)); c(f$p.value, f$estimate) }, nc1, nh1))
  fp <- fr[, 1]; OR <- fr[, 2]
  wf <- p.adjust(wp, "BH"); ff <- p.adjust(fp, "BH")
  gold <- wf < 0.05 & ff < 0.05
  silver <- !gold & ((wf < 0.05 & fp < 0.05) | (ff < 0.05 & wp < 0.05))
  bronze <- !gold & !silver & (wp < 0.01 | fp < 0.01) & OR > 2
  cand <- rownames(Etr)[gold | silver | bronze]
  if (length(cand) < 3) cand <- rownames(Etr)[order(wp)][1:10]
  conf_gs <- setNames((gold | silver)[match(cand, rownames(Etr))], cand)
  highpos <- setNames((nc1 / nc >= 0.20)[match(cand, rownames(Etr))], cand)
  top6 <- cand[order(wp[cand])][1:min(6, length(cand))]
  X <- t(Ltr[cand, , drop = FALSE])
  hubs <- character(0)                    # WGCNA hub peptide of every module
  try({
    sft <- suppressWarnings(pickSoftThreshold(X, powerVector = 1:20, verbose = 0, networkType = "unsigned"))
    pw <- sft$fitIndices$Power[which.max(-sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq)]
    if (is.na(pw) || pw > 10) pw <- 2
    net <- blockwiseModules(X, power = pw, TOMType = "unsigned", minModuleSize = 3, mergeCutHeight = 0.25,
                            numericLabels = TRUE, pamRespectsDendro = FALSE, saveTOMs = FALSE, verbose = 0)
    kME <- signedKME(X, net$MEs)
    for (mod in setdiff(sort(unique(net$colors)), 0)) {
      mp <- colnames(X)[net$colors == mod]; col <- paste0("kME", mod)
      if (col %in% colnames(kME)) hubs <- c(hubs, mp[which.max(kME[mp, col])])
    }
  }, silent = TRUE)
  mr <- character(0)                      # mRMR (20 features)
  try({
    mi <- as.data.frame(X); mi$Disease <- as.ordered(factor(ytr))
    mo <- mRMR.classic(data = mRMR.data(data = mi), target_indices = ncol(mi), feature_count = min(20, ncol(X)))
    mr <- colnames(mi)[as.integer(solutions(mo)[[1]])]
  }, silent = TRUE)
  panel <- unique(c(top6, hubs, mr))
  fl <- cv.glmnet(t(Ltr[panel, , drop = FALSE]), ytr, family = "binomial", alpha = 1, nfolds = 10)
  cf <- coef(fl, s = "lambda.min"); nz <- setdiff(rownames(cf)[cf[, 1] != 0], "(Intercept)")
  m_all <- xgb.train(xgb_params, xgb.DMatrix(X, label = ytr), nrounds = 100, verbose = 0)
  sv <- shap.values(xgb_model = m_all, X_train = X)$mean_shap_score
  shap_nz <- names(sv)[sv > 0]
  ns <- (panel %in% top6) * 3 + (panel %in% nz) + (panel %in% shap_nz) + conf_gs[panel] + highpos[panel]
  list(sel = panel[ns >= 2], n_cand = length(cand), n_panel = length(panel), n_filt = sum(keep))
}

## ---- outer loop: stratified 5-fold cross-validation repeated 10 times -------
set.seed(42)
n_rep <- 10; n_fold <- 5
oof <- list(pep = matrix(NA, 100, n_rep), clin = matrix(NA, 100, n_rep), comb = matrix(NA, 100, n_rep), fixed11 = matrix(NA, 100, n_rep))
fold_auc <- data.frame(); fold_id <- matrix(NA_integer_, 100, n_rep); sel_log <- list()
auc1 <- function(yy, p) as.numeric(auc(roc(yy, p, quiet = TRUE, levels = c(0, 1), direction = "<")))   # fixed direction
t0 <- Sys.time()
for (r in 1:n_rep) {
  folds <- createFolds(factor(y), k = n_fold, list = TRUE)
  for (fi in 1:n_fold) {
    te <- folds[[fi]]; tr <- setdiff(1:100, te); fold_id[te, r] <- fi
    s <- select_panel(tr); sel_log[[length(sel_log) + 1]] <- s
    Xp_tr <- t(Lsup[s$sel, tr, drop = FALSE]); Xp_te <- t(Lsup[s$sel, te, drop = FALSE])
    if (ncol(Xp_tr) < 2) { Xp_tr <- cbind(Xp_tr, 0); Xp_te <- cbind(Xp_te, 0) }
    cl <- prep_clin(tr, te)
    pp <- fit_lasso(Xp_tr, y[tr], Xp_te)
    pc <- fit_lasso(cl$tr, y[tr], cl$te)
    pb <- fit_lasso(cbind(cl$tr, Xp_tr), y[tr], cbind(cl$te, Xp_te))
    pf <- fit_lasso(t(Lsup[p11, tr]), y[tr], t(Lsup[p11, te]))        # reference only: panel fixed on all 100 samples (not nested)
    oof$pep[te, r] <- pp; oof$clin[te, r] <- pc; oof$comb[te, r] <- pb; oof$fixed11[te, r] <- pf
    fold_auc <- rbind(fold_auc, data.frame(rep = r, fold = fi, n_sel = length(s$sel), n_cand = s$n_cand,
      pep = auc1(y[te], pp), clin = auc1(y[te], pc), comb = auc1(y[te], pb), fixed11 = auc1(y[te], pf)))
  }
  cat(sprintf("repeat %d done (%.1f min)\n", r, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

## ---- sensitivity analysis: FDR-significant peptides only (same folds) -------
set.seed(42)
oof_fdr <- matrix(NA, 100, n_rep); log_fdr <- data.frame()
for (r in 1:n_rep) for (fi in 1:n_fold) {
  te <- which(fold_id[, r] == fi); tr <- setdiff(1:100, te); ytr <- y[tr]; ci <- ytr == 1; hi <- ytr == 0
  Etr <- Esup[, tr]; Btr <- Bsup[, tr]
  keep <- rowSums(Btr[, ci]) >= ceiling(0.10 * sum(ci)) | rowSums(Btr[, hi]) >= ceiling(0.10 * sum(hi))
  Etr <- Etr[keep, ]; Btr <- Btr[keep, ]
  wp <- apply(Etr, 1, function(x) wilcox.test(x[ci], x[hi], exact = FALSE)$p.value)
  nc1 <- rowSums(Btr[, ci]); nh1 <- rowSums(Btr[, hi]); nc <- sum(ci); nh <- sum(hi)
  fp <- mapply(function(a, b) fisher.test(matrix(c(a, nc - a, b, nh - b), 2))$p.value, nc1, nh1)
  sig <- p.adjust(wp, "BH") < 0.05 | p.adjust(fp, "BH") < 0.05
  nsig <- sum(sig); sel <- rownames(Etr)[sig]
  if (nsig < 2) sel <- rownames(Etr)[order(wp)][1:2]                 # glmnet needs at least two predictors
  f <- cv.glmnet(t(Lsup[sel, tr, drop = FALSE]), ytr, family = "binomial", alpha = 1, nfolds = 5)
  p <- as.numeric(predict(f, t(Lsup[sel, te, drop = FALSE]), s = "lambda.min", type = "response")); oof_fdr[te, r] <- p
  log_fdr <- rbind(log_fdr, data.frame(rep = r, fold = fi, n_fdr = nsig, auc = auc1(y[te], p)))
}

## ---- summary tables ----------------------------------------------------------
grid <- fread(need_file(file.path(DIR_ORIG, "classifier_grid_results.csv")))       # original (non-nested) cross-validation
orig <- function(m) { r <- grid[Model == m & Classifier == "LASSO"]; sprintf("%.3f ± %.3f", r$AUC_mean, r$AUC_sd) }
pool <- function(M) { r <- roc(y, rowMeans(M), levels = c(0, 1), direction = "<", quiet = TRUE); ci <- ci.auc(r, method = "delong"); c(as.numeric(auc(r)), ci[1], ci[3]) }
rows <- list(c("Covariates only (age, sex, smoking)", 3, orig("M1_cov_only"), "not applicable (no feature selection)", "1.000 (1.000–1.000)"))
map <- c(clin = "M2_clin_only", pep = "M3_pep_only", comb = "M4_clin_pep")
lab <- c(clin = "M1: 32 clinical indices", pep = "M2: 11-peptide panel", comb = "M3: M1 + M2 (43 features)")
for (k in c("clin", "pep", "comb")) {
  pl <- pool(oof[[k]])
  rows[[length(rows) + 1]] <- c(lab[k], c(clin = 32, pep = 11, comb = 43)[k], orig(map[k]),
    sprintf("%.3f ± %.3f", mean(fold_auc[[k]]), sd(fold_auc[[k]])), sprintf("%.3f (%.3f–%.3f)", pl[1], pl[2], pl[3]))
}
S6a <- as.data.frame(do.call(rbind, rows))
names(S6a) <- c("Model", "Features (n)", "LASSO AUC, features selected on the full dataset (mean ± SD of 50 folds)",
                "LASSO AUC, fully nested (mean ± SD of 50 folds)", "Pooled out-of-fold AUC, fully nested (95% CI, DeLong)")
rr <- function(k) roc(y, rowMeans(oof[[k]]), levels = c(0, 1), direction = "<", quiet = TRUE)
dl <- roc.test(rr("comb"), rr("clin"), method = "delong", paired = TRUE); dl2 <- roc.test(rr("comb"), rr("pep"), method = "delong", paired = TRUE)
freq <- sapply(p11, function(p) sum(sapply(sel_log, function(s) p %in% s$sel)))
S6b <- data.frame(Peptide_ID = PANEL11, Gene = sup$gene[p11], Selected_in_n_of_50_nested_folds = as.integer(freq))
S6b <- S6b[order(-S6b$Selected_in_n_of_50_nested_folds, S6b$Gene), ]
pf <- pool(oof_fdr)
S6c <- data.frame(Item = c("Number of peptides entering the candidate pool per fold, median (range)",
    "Number of peptides in the nested panel per fold, median (range)",
    "Paired DeLong test, M3 vs M1 (pooled out-of-fold predictions), p",
    "Paired DeLong test, M3 vs M2 (pooled out-of-fold predictions), p",
    "Sensitivity analysis, LASSO built only from peptides that were FDR-significant within the training fold: per-fold AUC (mean ± SD of 50 folds)",
    "Sensitivity analysis (FDR-significant peptides only): pooled out-of-fold AUC (95% CI, DeLong)",
    "Sensitivity analysis: number of FDR-significant peptides per training fold, median (range)",
    "Sensitivity analysis: training folds with fewer than two FDR-significant peptides (the two peptides with the smallest Wilcoxon p were used)"),
  Value = c(sprintf("%g (%g–%g)", median(fold_auc$n_cand), min(fold_auc$n_cand), max(fold_auc$n_cand)),
    sprintf("%g (%g–%g)", median(fold_auc$n_sel), min(fold_auc$n_sel), max(fold_auc$n_sel)),
    signif(dl$p.value, 2), signif(dl2$p.value, 2),
    sprintf("%.3f ± %.3f", mean(log_fdr$auc), sd(log_fdr$auc)), sprintf("%.3f (%.3f–%.3f)", pf[1], pf[2], pf[3]),
    sprintf("%g (%g–%g)", median(log_fdr$n_fdr), min(log_fdr$n_fdr), max(log_fdr$n_fdr)), sprintf("%d of 50", sum(log_fdr$n_fdr < 2))))
write_table(S6a, "S6a_nested_cv"); write_table(S6b, "S6b_panel_stability"); write_table(S6c, "S6c_details")
write_table(cbind(fold_auc, fdr_only = log_fdr$auc, n_fdr = log_fdr$n_fdr), "nested_cv_fold_auc")
print(S6a, row.names = FALSE); print(S6b, row.names = FALSE); print(S6c, row.names = FALSE)
cat("total time:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
