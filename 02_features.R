# 02_features.R -- select intrinsic subtyping features (vary among tumors, not tumor/normal proxies)
source("F:/independent projects/cancer/esophagul cancer/study_3_EC/scripts/utils.R")
base <- "F:/independent projects/cancer/esophagul cancer"
outdir <- file.path(base, "study_3_EC/outputs")
rdata <- file.path(outdir, "rdata"); figdir <- file.path(outdir, "figures"); tbl <- file.path(outdir, "tables")

S1 <- readRDS(file.path(rdata, "S1_assembled.rds"))
mat_tumor  <- S1$mat_tumor;   meta_tumor  <- S1$meta_tumor
mat_normal <- S1$mat_normal;  meta_normal <- S1$meta_normal
mat_bc     <- S1$mat_bc;      meta        <- S1$meta
genes <- S1$genes
stopifnot(ncol(mat_tumor) == 77)

# ---- (a) variance among tumors ----
tumor_mad  <- apply(mat_tumor, 1, mad)
tumor_var <- apply(mat_tumor, 1, var)

# ---- (b) tumor-vs-normal axis from full cohort (normal reference panel defines it) ----
# PCA on all 154 samples -> PC1 captures the dominant tumor/normal separation
pca_all <- prcomp(t(mat_bc[order(tumor_mad, decreasing = TRUE)[1:1000], ]), scale. = TRUE)
tn_score <- pca_all$x[, 1]            # tumor/normal axis score, length 154
names(tn_score) <- colnames(mat_bc)
tn_score_tumor <- tn_score[meta$group == "Tumor"]

# correlation of each gene's among-tumor profile with the tumor/normal axis
tn_axis_corr <- apply(mat_tumor, 1, function(v) cor(v, tn_score_tumor))

# fraction of each gene's total variance explained by tumor/normal group (154 samples)
grp <- meta$group
tn_r2 <- sapply(seq_len(nrow(mat_bc)), function(i) {
  m <- lm(mat_bc[i, ] ~ as.factor(grp)); summary(m)$r.squared
})
names(tn_r2) <- rownames(mat_bc)

# ---- (c) feature selection ----
N_SELECT <- 1200
top_var_genes <- names(sort(tumor_mad, decreasing = TRUE))[1:N_SELECT]
top_idx <- which(genes %in% top_var_genes)

# exclusion rule: gene is a tumor/normal proxy if its among-tumor variation tracks the
# tumor/normal axis (|corr|>=0.5) OR its total variance is predominantly tumor/normal-driven (R2>=0.5)
CORR_TH <- 0.5; R2_TH <- 0.5
exclude <- (abs(tn_axis_corr[top_idx]) >= CORR_TH) | (tn_r2[top_idx] >= R2_TH)
feat_genes <- genes[top_idx[!exclude]]
cat(sprintf("Top %d by tumor MAD; excluded %d as tumor/normal proxies; surviving features = %d\n",
            N_SELECT, sum(exclude), length(feat_genes)))

excl_reason <- rep("selected", length(top_idx))
excl_reason[top_idx %in% top_idx[abs(tn_axis_corr[top_idx]) >= CORR_TH]] <-
  paste0("high_corr_with_TNaxis(>=", CORR_TH, ")")
excl_reason[top_idx %in% top_idx[tn_r2[top_idx] >= R2_TH]] <-
  paste0("high_TN_R2(>=", R2_TH, ")")

feat_df <- data.frame(
  gene = genes[top_idx],
  tumor_mad = tumor_mad[top_idx],
  tumor_var = tumor_var[top_idx],
  tn_axis_corr = round(tn_axis_corr[top_idx], 4),
  tn_R2 = round(tn_r2[top_idx], 4),
  selected = !exclude,
  exclusion_reason = excl_reason,
  stringsAsFactors = FALSE
)
write.csv(feat_df, file.path(tbl, "S2_subtyping_features.csv"), row.names = FALSE)

# feature matrix for clustering
feat_mat <- mat_tumor[feat_genes, , drop = FALSE]   # genes x 77 tumors
saveRDS(list(feat_genes = feat_genes, feat_mat = feat_mat,
             meta_tumor = meta_tumor, tumor_mad = tumor_mad, tumor_var = tumor_var,
             tn_axis_corr = tn_axis_corr, tn_r2 = tn_r2,
             feat_df = feat_df, params = list(N_SELECT = N_SELECT, CORR_TH = CORR_TH, R2_TH = R2_TH)),
       file.path(rdata, "S2_features.rds"))

# ---- figure: selection scatter ----
dfp <- feat_df
dfp$status <- ifelse(dfp$selected, "selected", "excluded")
p <- ggplot(dfp, aes(tumor_mad, abs(tn_axis_corr), color = status)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c(selected = "#1b9e77", excluded = "#d95f02")) +
  theme_bw() + labs(x = "Tumor-only MAD", y = "|correlation with tumor/normal axis|",
                    title = "Feature selection (variance among tumors vs tumor/normal proxy)")
save_png(file.path(figdir, "S2_feature_selection.png"), 8, 6); print(p); close_fig()
cat("Saved S2_features.rds and S2_subtyping_features.csv\n")
