# 06_external_validation.R -- external validation of the 3 subtypes using one
# independent present dataset (GSE20347, 17 tumors) held out, with centroids
# trained on the remaining two datasets (GSE23400 + GSE77861 = 60 tumors).
source("F:/independent projects/cancer/esophagul cancer/study_3_EC/scripts/utils.R")
base <- "F:/independent projects/cancer/esophagul cancer"
outdir <- file.path(base, "study_3_EC/outputs")
rdata <- file.path(outdir, "rdata"); figdir <- file.path(outdir, "figures"); tbl <- file.path(outdir, "tables")

S2 <- readRDS(file.path(rdata, "S2_features.rds"))
S3 <- readRDS(file.path(rdata, "S3_cluster.rds"))
S4 <- readRDS(file.path(rdata, "S4_pathways.rds"))
feat_mat <- S2$feat_mat            # 936 features x 77 tumors
subtype  <- S3$subtype             # factor, 77
meta_tumor <- S3$meta_tumor        # sample, dataset, group, subtype
levs <- levels(factor(subtype))
stopifnot(all(colnames(feat_mat) == meta_tumor$sample))

# ---- define external validation cohort = one present dataset ----
EXT <- "GSE20347"
disc_mask <- meta_tumor$dataset %in% c("GSE23400", "GSE77861")   # 60 tumors
hold_mask <- meta_tumor$dataset == EXT                           # 17 tumors
cat("Discovery tumors:", sum(disc_mask), "  Held-out (", EXT, "):", sum(hold_mask), "\n")

# ---- centroids from discovery set ----
centroids <- list()
for (s in levs) {
  idx <- disc_mask & (subtype == s)
  centroids[[s]] <- rowMeans(feat_mat[, idx, drop = FALSE])
}

# ---- classify held-out by Pearson correlation to centroids ----
hold_samples <- meta_tumor$sample[hold_mask]
cor_mat <- matrix(NA, nrow = length(levs), ncol = sum(hold_mask),
                  dimnames = list(levs, hold_samples))
for (s in levs) {
  for (j in which(hold_mask)) {
    cor_mat[s, meta_tumor$sample[j]] <- cor(feat_mat[, j], centroids[[s]])
  }
}
best <- apply(cor_mat, 2, which.max)
sec  <- apply(cor_mat, 2, function(x) order(x, decreasing = TRUE)[2])
assigned <- factor(levs[best], levels = levs)
margin <- apply(cor_mat, 2, function(x) { o <- sort(x, decreasing = TRUE); o[1] - o[2] })
val_df <- data.frame(
  sample = hold_samples,
  dataset = EXT,
  assigned_subtype = assigned,
  best_corr = round(as.numeric(cor_mat[cbind(best, seq_along(hold_samples))]), 3),
  second_corr = round(as.numeric(cor_mat[cbind(sec, seq_along(hold_samples))]), 3),
  margin = round(margin, 3),
  stringsAsFactors = FALSE)
val_df$ambiguous <- margin < 0.05
write.csv(val_df, file.path(tbl, "S6_external_validation.csv"), row.names = FALSE)
cat("External validation assignments (", EXT, "):\n", sep = ""); print(val_df)
cat("Ambiguous (margin < 0.05):", sum(val_df$ambiguous), "of", nrow(val_df), "\n")

# ---- figure 1: correlation heatmap ----
library(reshape2); library(ggplot2)
cm <- melt(cor_mat); colnames(cm) <- c("centroid", "sample", "cor")
cm$assigned <- factor(levs[best], levels = levs)[match(cm$sample, hold_samples)]
p <- ggplot(cm, aes(x = sample, y = centroid, fill = cor)) +
  geom_tile() +
  scale_fill_gradient2(midpoint = 0, low = "blue", mid = "white", high = "red",
                       name = "Pearson r") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, size = 6, hjust = 1),
        axis.text.y = element_text(size = 10)) +
  labs(title = paste0(EXT, " (external cohort) correlation to discovery centroids"),
       x = "Held-out tumor", y = "Subtype centroid")
save_png(file.path(figdir, "S6_external_correlation.png"), 9, 4); print(p); close_fig()

# ---- figure 2: assignment confidence ----
p2 <- ggplot(val_df, aes(x = assigned_subtype, y = margin, fill = assigned_subtype)) +
  geom_boxplot(alpha = 0.7) + theme_bw() +
  labs(title = paste0(EXT, " assignment confidence (correlation margin to centroid)"),
       y = "best - second correlation", x = "Assigned subtype")
save_png(file.path(figdir, "S6_external_confidence.png"), 7, 5); print(p2); close_fig()

# ---- concordance: discovery mean vs held-out mean ssGSEA profile per subtype ----
ss_h <- S4$ss_h      # 50 Hallmark sets x 77
ss_imm <- S4$ss_imm  # 5190 immune sets x 77
concord <- data.frame()
for (s in levs) {
  di <- disc_mask & (subtype == s)
  hi <- assigned == s
  if (sum(hi) == 0) next
  dm_h <- rowMeans(ss_h[, di, drop = FALSE]); hm_h <- rowMeans(ss_h[, hi, drop = FALSE])
  dm_i <- rowMeans(ss_imm[, di, drop = FALSE]); hm_i <- rowMeans(ss_imm[, hi, drop = FALSE])
  concord <- rbind(concord, data.frame(
    subtype = s,
    n_heldout = sum(hi),
    hallmark_pearson = round(cor(dm_h, hm_h), 3),
    immune_pearson = round(cor(dm_i, hm_i), 3)))
}
write.csv(concord, file.path(tbl, "S6_external_concordance.csv"), row.names = FALSE)
cat("External concordance (discovery vs ", EXT, "):\n", sep = ""); print(concord)

saveRDS(list(val_df = val_df, cor_mat = cor_mat, concord = concord,
             discovery_n = sum(disc_mask), heldout_n = sum(hold_mask), ext = EXT),
        file.path(rdata, "S6_external_validation.rds"))
cat("Step 6 (external validation) done.\n"); flush.console()
