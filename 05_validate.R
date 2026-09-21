# 05_validate.R -- cross-cohort validation of subtype robustness
source("F:/independent projects/cancer/esophagul cancer/study_3_EC/scripts/utils.R")
base <- "F:/independent projects/cancer/esophagul cancer"
outdir <- file.path(base, "study_3_EC/outputs")
rdata <- file.path(outdir, "rdata"); figdir <- file.path(outdir, "figures"); tbl <- file.path(outdir, "tables")

S2 <- readRDS(file.path(rdata, "S2_features.rds"))
S3 <- readRDS(file.path(rdata, "S3_cluster.rds"))
S4 <- readRDS(file.path(rdata, "S4_pathways.rds"))
feat_mat <- S2$feat_mat
subtype <- S3$subtype
meta_tumor <- S3$meta_tumor
samples <- colnames(feat_mat)
levs <- levels(factor(subtype))
stopifnot(all(colnames(feat_mat) == meta_tumor$sample))
cat("Discovery tumors:", length(samples), "\n"); flush.console()

# split: discovery = GSE23400 tumors; held-out = GSE77861 + GSE20347 tumors
disc_mask  <- meta_tumor$dataset == "GSE23400"
hold_mask  <- !disc_mask
cat("Discovery (GSE23400) tumors:", sum(disc_mask), " Held-out tumors:", sum(hold_mask), "\n"); flush.console()

# ---- derive centroids from discovery (GSE23400) tumors, per subtype ----
centroids <- list()
for (s in levs) {
  idx <- disc_mask & subtype == s
  centroids[[s]] <- rowMeans(feat_mat[, idx, drop = FALSE])
}
# ---- classify held-out by correlation-based nearest centroid ----
hold_samples <- samples[hold_mask]
cor_mat <- matrix(NA, nrow = length(levs), ncol = length(hold_samples),
                  dimnames = list(levs, hold_samples))
for (j in seq_along(hold_samples)) {
  v <- feat_mat[, hold_samples[j]]
  for (s in levs) cor_mat[s, j] <- cor(v, centroids[[s]])
}
best <- apply(cor_mat, 2, which.max)
sec <- apply(cor_mat, 2, function(x) order(x, decreasing = TRUE)[2])
assigned <- levs[best]
conf_best <- cor_mat[cbind(best, seq_along(hold_samples))]
conf_sec  <- cor_mat[cbind(sec,  seq_along(hold_samples))]
margin <- conf_best - conf_sec
# flag ambiguous if margin below threshold
AMB_TH <- 0.05
ambiguous <- margin < AMB_TH
val_df <- data.frame(
  sample = hold_samples,
  dataset = meta_tumor$dataset[hold_mask],
  assigned_subtype = assigned,
  cor_best = round(conf_best, 4),
  cor_second = round(conf_sec, 4),
  margin = round(margin, 4),
  confidence = ifelse(ambiguous, "AMBIGUOUS", "confident"),
  stringsAsFactors = FALSE
)
write.csv(val_df, file.path(tbl, "S5_validation_assignments.csv"), row.names = FALSE)
cat("Held-out assignment:\n"); print(table(assigned, val_df$dataset))
cat(sprintf("Ambiguous assignments (margin < %.2f): %d of %d\n", AMB_TH, sum(ambiguous), length(hold_samples)))

# ---- does held-out reproduce pathway/immune pattern of discovery subtype? ----
ss_h <- S4$ss_h; ss_imm <- S4$ss_imm
# discovery mean per subtype (Hallmark)
disc_mean_h <- t(apply(ss_h, 1, function(r) sapply(levs, function(s) mean(r[disc_mask & subtype == s]))))
colnames(disc_mean_h) <- levs
# held-out mean per assigned subtype
hold_mean_h <- t(apply(ss_h, 1, function(r) sapply(levs, function(s) {
  m <- hold_mask & assigned == s
  if (sum(m) == 0) NA else mean(r[m])
})))
colnames(hold_mean_h) <- levs
# concordance: correlation of subtype mean Hallmark profiles (discovery vs held-out)
hmk_concord <- sapply(levs, function(s) cor(disc_mean_h[, s], hold_mean_h[, s], use = "complete.obs"))
# immune summary: mean of top immune sets per subtype (use KW-significant sets from step 4 output)
imm_sig <- read.csv(file.path(tbl, "S4_immune_kruskal.csv"))
top_imm_sets <- head(imm_sig$immune_set[order(imm_sig$fdr)], 50)
if (length(top_imm_sets) > 0) {
  ssi <- ss_imm[top_imm_sets, , drop = FALSE]
  disc_mean_i <- t(apply(ssi, 1, function(r) sapply(levs, function(s) mean(r[disc_mask & subtype == s]))))
  hold_mean_i <- t(apply(ssi, 1, function(r) sapply(levs, function(s) {
    m <- hold_mask & assigned == s; if (sum(m) == 0) NA else mean(r[m])
  })))
  imm_concord <- sapply(levs, function(s) cor(disc_mean_i[, s], hold_mean_i[, s], use = "complete.obs"))
} else imm_concord <- rep(NA, length(levs))
concord_tab <- data.frame(subtype = levs,
                          hallmark_profile_correlation = round(hmk_concord, 3),
                          immune_profile_correlation = round(imm_concord, 3))
write.csv(concord_tab, file.path(tbl, "S5_validation_concordance.csv"), row.names = FALSE)
cat("Held-out vs discovery pathway/immune profile concordance (per subtype):\n"); print(concord_tab)

# ---- figure: validation correlation heatmap (held-out tumors x centroids) ----
ann_h <- data.frame(Assigned = assigned, Dataset = meta_tumor$dataset[hold_mask],
                    Confidence = ifelse(ambiguous, "Ambiguous", "Confident"),
                    row.names = hold_samples)
p <- pheatmap::pheatmap(cor_mat, cluster_rows = TRUE, cluster_cols = TRUE,
                        annotation_col = ann_h, main = "Held-out tumor -> centroid correlation",
                        fontsize = 8)
save_png(file.path(figdir, "S5_validation_correlation.png"), 7, 8); print(p); close_fig()

# confidence plot
p2 <- ggplot(val_df, aes(x = assigned_subtype, y = margin, fill = confidence)) +
  geom_boxplot() + geom_jitter(width = 0.2) + theme_bw() +
  labs(title = "Held-out assignment confidence (best - second best centroid correlation)",
       y = "correlation margin")
save_png(file.path(figdir, "S5_validation_confidence.png"), 7, 5); print(p2); close_fig()

# concordance bar
cd <- reshape2::melt(concord_tab, id.vars = "subtype", variable.name = "profile", value.name = "correlation")
p3 <- ggplot(cd, aes(x = subtype, y = correlation, fill = profile)) +
  geom_bar(stat = "identity", position = "dodge") + theme_bw() +
  labs(title = "Held-out reproduces discovery pathway/immune profile?", y = "correlation (disc vs held-out mean)")
save_png(file.path(figdir, "S5_validation_concordance.png"), 7, 5); print(p3); close_fig()

saveRDS(list(val_df = val_df, cor_mat = cor_mat, concord_tab = concord_tab,
             disc_mean_h = disc_mean_h, hold_mean_h = hold_mean_h,
             ambiguous = ambiguous, amb_th = AMB_TH),
       file.path(rdata, "S5_validation.rds"))
cat("Step 5 done.\n"); flush.console()
