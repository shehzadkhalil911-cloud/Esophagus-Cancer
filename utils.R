# utils.R -- shared helpers for Study 3 ESCC subtyping
# Reproducibility seed (documented in session_info.txt / RESULTS_SUMMARY.md)
SEED <- 20260825
set.seed(SEED)

suppressMessages({
  library(limma)
  library(sva)
  library(ConsensusClusterPlus)
  library(GSVA)
  library(clusterProfiler)
  library(msigdbr)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(pheatmap)
  library(Rtsne)
  library(reshape2)
  library(stats)
  library(cluster)
})

# ---- figure helper: 300 DPI PNG ----
save_png <- function(path, width.in = 8, height.in = 6) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  grDevices::png(path, width = width.in, height = height.in, units = "in", res = 300, type = "cairo")
}
close_fig <- function() grDevices::dev.off()

# ---- adjusted Rand index (Hubert & Arabie 1985) ----
adjusted_rand_index <- function(c1, c2) {
  c1 <- as.integer(factor(c1)); c2 <- as.integer(factor(c2))
  n <- length(c1)
  tab <- table(c1, c2)
  a <- sum(choose(tab, 2))
  b <- sum(choose(rowSums(tab), 2)) - a
  c <- sum(choose(colSums(tab), 2)) - a
  d <- choose(n, 2) - a - b - c
  denom <- (a + b) * (a + c) + (c + d) * (b + d)
  if (denom == 0) return(0)
  (a * d - b * c) / denom
}

# ---- simple NMF via multiplicative updates (for orthogonal cross-validation) ----
nmf_decompose <- function(X, rank, niter = 500, seed = SEED) {
  # X: genes (rows) x samples (cols), non-negative
  set.seed(seed)
  g <- nrow(X); s <- ncol(X)
  Xn <- X - min(X) + 1e-3   # shift to non-negative
  W <- matrix(runif(g * rank), g, rank)
  H <- matrix(runif(rank * s), rank, s)
  for (it in seq_len(niter)) {
    # update H
    num <- t(W) %*% Xn
    den <- t(W) %*% W %*% H + 1e-9
    H <- H * (num / den)
    # update W
    num2 <- Xn %*% t(H)
    den2 <- W %*% H %*% t(H) + 1e-9
    W <- W * (num2 / den2)
  }
  # cluster samples by max H column
  cls <- apply(H, 2, which.max)
  list(W = W, H = H, clusters = cls)
}

# ---- PAC: proportion of ambiguous clustering (range 0.1-0.9) ----
pac_score <- function(consensus_matrix) {
  cm <- consensus_matrix
  cm[lower.tri(cm)] <- NA
  v <- as.vector(cm)
  v <- v[!is.na(v)]
  mean(v > 0.1 & v < 0.9)
}

# ---- variance explained by batch via linear model on top PCs ----
batch_pca_r2 <- function(mat, batch, ntop = 500) {
  # mat: genes x samples (batch-corrected or not); batch: factor length ncol
  mad <- apply(mat, 1, mad)
  top <- order(mad, decreasing = TRUE)[seq_len(min(ntop, nrow(mat)))]
  pca <- prcomp(t(mat[top, ]), scale. = TRUE)
  ev <- pca$sdev^2 / sum(pca$sdev^2)
  pc12 <- pca$x[, 1:2, drop = FALSE]
  r2 <- sapply(1:2, function(i) {
    m <- lm(pc12[, i] ~ as.factor(batch))
    summary(m)$r.squared
  })
  list(ev = ev, r2_pc1 = r2[1], r2_pc2 = r2[2])
}
