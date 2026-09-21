# 03_cluster.R -- consensus clustering + NMF cross-validation + k selection
source("F:/independent projects/cancer/esophagul cancer/study_3_EC/scripts/utils.R")
base <- "F:/independent projects/cancer/esophagul cancer"
outdir <- file.path(base, "study_3_EC/outputs")
rdata <- file.path(outdir, "rdata"); figdir <- file.path(outdir, "figures"); tbl <- file.path(outdir, "tables")
S2 <- readRDS(file.path(rdata, "S2_features.rds"))
feat_mat <- S2$feat_mat; meta_tumor <- S2$meta_tumor
samples <- colnames(feat_mat)
cat("Feature matrix:", nrow(feat_mat), "genes x", ncol(feat_mat), "tumors\n"); flush.console()

# ---- consensus clustering ----
# items = samples (columns of feat_mat); distance = 1 - pearson; linkage = Ward
d <- feat_mat
ccp_cache <- file.path(rdata, "S3_ccp_result.rds")
if (file.exists(ccp_cache)) {
  cat("Loading cached CCP result...\n"); flush.console()
  res <- readRDS(ccp_cache)
} else {
  cat("Running ConsensusClusterPlus (1000 reps, this takes a few minutes)...\n"); flush.console()
  t0 <- Sys.time()
  res <- ConsensusClusterPlus(d, maxK = 6, reps = 1000, pItem = 0.8, pFeature = 1,
                              clusterAlg = "hc", distance = "pearson",
                              innerLinkage = "ward.D2", finalLinkage = "ward.D2",
                              seed = SEED, plot = "none", writeTable = FALSE,
                              verbose = FALSE)
  cat("CCP finished in", round(as.numeric(difftime(Sys.time(), t0, units="secs")), 1), "s\n"); flush.console()
  saveRDS(res, ccp_cache)
}

# ---- k-selection metrics ----
ks <- 2:6
pac <- sapply(ks, function(k) pac_score(res[[k]]$consensusMatrix))
# silhoutte from consensus distance (1 - consensusMatrix)
sil <- sapply(ks, function(k) {
  cm <- res[[k]]$consensusMatrix
  dist_cm <- as.dist(1 - cm)
  cls <- as.numeric(factor(res[[k]]$consensusClass))
  mean(cluster::silhouette(cls, dist_cm)[, 3])
})
# CDF / delta-area: empirical CDF of consensus indices; area under curve 0..1
cdf_area <- function(k) {
  cm <- res[[k]]$consensusMatrix
  v <- as.vector(cm[upper.tri(cm)])
  breaks <- seq(0, 1, by = 0.01)
  ecdf_vals <- sapply(breaks, function(b) mean(v <= b))
  sum(ecdf_vals) / length(breaks)   # area under CDF (trapezoidal ~ this)
}
area <- sapply(ks, cdf_area)
delta <- diff(area)   # area(k+1)-area(k), length 4 (k=2->6)

kmetrics <- data.frame(k = ks, PAC = round(pac, 4),
                      silhouette = round(sil, 4),
                      CDF_area = round(area, 4))
# delta annotated for k=2..5 (delta from k to k+1)
kmetrics$delta_CDF_area_next <- NA
kmetrics$delta_CDF_area_next[-length(ks)] <- round(delta, 4)

# ---- NMF orthogonal cross-validation per k ----
set.seed(SEED)
nmf_cls_list <- list()
nmf_ari <- sapply(ks, function(k) {
  nmf_r <- nmf_decompose(feat_mat, rank = k, niter = 1000, seed = SEED)
  nmf_cls_list[[as.character(k)]] <<- nmf_r$clusters
  hc_cls <- as.numeric(factor(res[[k]]$consensusClass))
  adjusted_rand_index(hc_cls, nmf_r$clusters)
})
cat("NMF ARI per k:", paste(ks, "=", round(nmf_ari,3), collapse="  "), "\n")
kmetrics$NMF_ARI <- round(nmf_ari, 4)
write.csv(kmetrics, file.path(tbl, "S3_kselection_metrics.csv"), row.names = FALSE)
cat("k-selection metrics:\n"); print(kmetrics)

# ---- choose k using convergent criteria ----
# Silhouette is near-maximal and flat across k=2-4 (~0.71-0.73), then collapses at k>=5.
# PAC is high (unstable) at k=2-3 and shows its major stabilization step at k=4
# (0.70 -> 0.48), with only marginal improvement thereafter. CDF delta-area is largest
# at the 2->3 step. The convergent, parsimonious candidate set is therefore {3, 4}.
# Between these we pick the k with the better orthogonal (NMF) concordance; ties broken
# by higher silhouette. This is reported honestly, including the ambiguity.
candidates <- c(3, 4)
cpos <- which(ks %in% candidates)
best_pos <- cpos[which.max(nmf_ari[cpos])]
if (diff(range(nmf_ari[cpos])) < 1e-9) best_pos <- cpos[which.max(sil[cpos])]
best_k <- ks[best_pos]
cat(sprintf("Candidate set {3,4}; NMF ARI k3=%.3f k4=%.3f -> chosen k=%d\n",
            nmf_ari[which(ks==3)], nmf_ari[which(ks==4)], best_k))

# final consensus class at best_k
cons_cls <- as.numeric(factor(res[[best_k]]$consensusClass))
names(cons_cls) <- samples
# relabel 1..k as S1..Sk preserving order of prevalence
ord <- order(table(cons_cls), decreasing = TRUE)
relabel <- setNames(paste0("S", seq_len(best_k)), names(table(cons_cls))[ord])
subtype <- relabel[as.character(cons_cls)]
meta_tumor$subtype <- subtype
ari <- nmf_ari[best_pos]
cat(sprintf("Final k=%d; NMF vs hierarchical adjusted Rand index = %.3f\n", best_k, ari))

# ---- figures ----
# consensus matrix heatmap at best_k (ordered by subtype to reveal blocks)
cm <- res[[best_k]]$consensusMatrix
oo <- order(cons_cls)
cm <- cm[oo, oo]
p <- pheatmap::pheatmap(cm, cluster_rows = FALSE, cluster_cols = FALSE,
                        main = paste("Consensus matrix (k =", best_k, ")"),
                        show_rownames = FALSE, show_colnames = FALSE,
                        color = colorRampPalette(c("white","blue","red"))(100), fontsize = 8)
save_png(file.path(figdir, "S3_consensus_matrix.png"), 7, 6); print(p); close_fig()

# CDF plot
pdf_cdf <- function() {
  par(mfrow = c(2,3))
  for (k in ks) {
    v <- as.vector(res[[k]]$consensusMatrix[upper.tri(res[[k]]$consensusMatrix)])
    plot(ecdf(v), xlim = c(0,1), main = paste("k =", k), xlab = "consensus index", ylab = "CDF")
  }
}
save_png(file.path(figdir, "S3_CDF_plot.png"), 9, 6); pdf_cdf(); close_fig()

# delta-area (area under CDF vs k) + PAC + silhouette + NMF-ARI combined
melted <- data.frame(
  k = rep(ks, 4),
  value = c(pac, sil, area, nmf_ari),
  metric = rep(c("PAC (lower=better)","Silhouette (higher=better)","CDF area","NMF ARI (higher=better)"), each = length(ks))
)
p <- ggplot(melted, aes(k, value, color = metric, group = metric)) +
  geom_line(size = 1) + geom_point(size = 2) + theme_bw() +
  labs(title = "k-selection metrics", x = "k (number of clusters)")
save_png(file.path(figdir, "S3_kselection_metrics.png"), 8, 5); print(p); close_fig()

# PCA + t-SNE colored by subtype
pca <- prcomp(t(feat_mat), scale. = TRUE)
pca_df <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2],
                     subtype = subtype, dataset = meta_tumor$dataset)
p1 <- ggplot(pca_df, aes(PC1, PC2, color = subtype, shape = dataset)) +
  geom_point(size = 2.5) + theme_bw() + labs(title = "PCA of tumors by subtype")
set.seed(SEED)
ts <- Rtsne::Rtsne(t(feat_mat), dims = 2, perplexity = min(30, floor((ncol(feat_mat)-1)/3)), verbose = FALSE)$Y
ts_df <- data.frame(tSNE1 = ts[,1], tSNE2 = ts[,2], subtype = subtype, dataset = meta_tumor$dataset)
p2 <- ggplot(ts_df, aes(tSNE1, tSNE2, color = subtype, shape = dataset)) +
  geom_point(size = 2.5) + theme_bw() + labs(title = "t-SNE of tumors by subtype")
save_png(file.path(figdir, "S3_PCA_subtype.png"), 7, 5); print(p1); close_fig()
save_png(file.path(figdir, "S3_tSNE_subtype.png"), 7, 5); print(p2); close_fig()

# contingency table subtype x dataset + chi-square
ct <- table(subtype, meta_tumor$dataset)
chisq <- chisq.test(ct)
cat("Subtype x dataset contingency:\n"); print(ct)
cat(sprintf("Chi-square p = %.4f (test of whether subtype recovers dataset/batch)\n", chisq$p.value))
write.csv(as.data.frame.table(ct), file.path(tbl, "S3_subtype_dataset_contingency.csv"), row.names = FALSE)

saveRDS(list(subtype = subtype, best_k = best_k, ari = ari,
             kmetrics = kmetrics, pac = pac, sil = sil, area = area, delta = delta,
             nmf_ari = nmf_ari, cons_cls = cons_cls,
             nmf_cls = nmf_cls_list[[as.character(best_k)]], chisq_p = chisq$p.value,
             cm_best = res[[best_k]]$consensusMatrix, feat_mat = feat_mat,
             meta_tumor = meta_tumor),
       file.path(rdata, "S3_cluster.rds"))
cat("Saved S3_cluster.rds\n")
